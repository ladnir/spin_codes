#!/usr/bin/env python3
"""Generate one-lane Turbo SPIN forward and transpose kernels for x86-64 ELF.

The default is the measured Peach schedule, packet prefetches at 36 and
12 epochs plus coefficient prefetches at 16 epochs. The large streaming kernel
omits the 36-epoch packet hints. Alternate schedules are for
experiments. The allocator rejects combinations requiring spills.

Forward System V ABI: rdi = 64-byte aligned packet buffer, rsi = direct-layout forwardUpdates,
rdx = number of 64-record epochs. Each epoch has 16 packets and nine
packed update matrices. With --stream-output, rcx points to a separate
64-byte aligned output plane. The caller fences before consuming output.
No scratch, calls, or stack accesses.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import re
from random import Random

MASKS = [0xcc, 0xf0, 0x33, 0x0f, 0xc0]
STATE = tuple(range(6))  # all six vectors use interleaved byte order
# Input positions to the feedback matrix, matching feedbackBlock in RouteFast.
COORD = list(range(8, 22)) + [3]


def constants(header):
    text = Path(header).read_text()
    section = text.split(" feedback{{")[1].split("}}")[0]
    rows = [int(x, 16) for x in re.findall(r'0x[\da-fA-F]+', section)]
    if len(rows) != 22 or rows[:8] != [1, 2, 4, 0x128008, 16, 32, 64, 128]:
        raise ValueError("unexpected affine feedback block")
    if any(x & 0xf7 for x in rows[8:]):
        raise ValueError("unexpected quadratic feedback block")
    table = {'basis': bytes.fromhex('8040201008040201')*8}
    for i in (0, 1):
        table['direct'+str(i)] = bytes(16*c+8*i+b for b in range(8) for c in range(8))
        table['pack'+str(i)] = bytes(16*(7-c)+8*i+b for b in range(8) for c in range(8))
        table['unpack'+str(i)] = bytes(8*b+4*i+c for c in range(4) for b in range(16))
    for g in (1, 2):
        for i in (0, 1):
            m = sum(((rows[8*g+r] >> col) & 1) << (8*r+c)
                    for r in range(min(8, 22-8*g))
                    for c, col in enumerate(COORD[8*i:8*i+8]))
            table[f'h{g}{i}'] = m.to_bytes(8, 'little') * 8
    return table


class Loop:
    """Build a straight-line expression graph in the requested evaluation order."""
    def __init__(self, opt):
        self.opt = opt
        self.compact = opt.compact and opt.circuit==1 and not opt.early
        self.pair23 = self.compact and opt.order.startswith('23')
        self.ops = []
        self.state = STATE+tuple(range(-opt.carry*2,0))
        self.pin = {'basis': 31}
        for i, name in enumerate(('unpack0','unpack1','pack0','pack1')[:opt.pin]):
            self.pin[name] = 30-i
        self.build()

    def op(self, kind, *uses, imm=None):
        v = len(self.ops) + len(STATE)
        self.ops.append((v, kind, uses, imm))
        return v

    def const(self, name):
        return name if name in self.pin else self.op('const', imm=name)

    def xor(self, *args):
        return self.op('xor' if len(args)==2 else 'xor3', *args)

    def sh(self, x, y, control):
        return self.op('shuf', x, y, imm=control)

    def splat(self, x, lane):
        return self.sh(x, x, lane*0x55)

    def fold(self, x, control, mask):
        return self.op('masked', x, self.sh(x,x,control), imm=mask)

    def perm(self, a, b, name):
        return self.op('perm', a, self.const(name), b)

    def transpose(self, a, b, c, d):
        r = []
        for k in (0x44, 0xee):
            u, v = self.sh(a,b,k), self.sh(c,d,k)
            r.extend([self.sh(u,v,0x88), self.sh(u,v,0xdd)])
        return r

    def half(self, a, b):
        return self.xor(self.sh(a,b,0x44),self.sh(a,b,0xee))

    def pack(self, a, b):
        return [self.op('gf', 'basis', self.perm(a,b,'pack'+str(i))) for i in (0,1)]

    def unpack(self, a, b):
        return [self.perm(a,b,'unpack'+str(i)) for i in (0,1)]

    def pack_state(self):
        # Each output pair already has the byte order needed for the next
        # update. Transpose it directly, independently of output evaluation.
        # The transpose table keeps canonical bit order for the other
        # backends. Reverse each qword before the state transpose there.
        self.before = [self.op('gf', 'basis', self.op('reverse', r) if self.opt.reverse else r)
                       for r in STATE]

    def product(self, g):
        sides = [[], []]
        for k in range(3):
            m = self.op('row', imm=3*g+k)
            for i in (0,1):
                sides[i].append(self.op('gf',m,self.before[2*k+i]))
        return [self.xor(*side) for side in sides]

    def terms(self):
        w0,w1 = self.unpack(0,1)
        u, v = (-2,-1) if self.opt.carry else self.unpack(2,3)
        a = self.xor(w1,u)
        self.d1, self.d2, self.d4, self.d8 = self.transpose(w1,a,self.xor(w1,v),self.xor(a,v))
        self.d0 = self.fold(self.fold(w0,0xa0,0xcc),0x44,0xf0)
        c,d = (-4,-3) if self.opt.carry==2 else self.unpack(4,5)
        self.d3,self.d5,self.d6,self.d9 = [self.splat(c,k) for k in range(4)]
        self.d10,self.d12 = self.splat(d,0), self.splat(d,1)

    def quartet(self, q):
        x = self.xor
        if q==3 and self.pair23:
            # Reuse the contribution from quartet 2 before its last use.
            t,u,v = self.q2
            a,b,c = x(t,self.d4,self.d12), x(u,self.d5), x(v,self.d6)
        elif q==3:
            a = x(x(self.d0,self.d4,self.d8),self.d12)
            b,c = x(self.d1,self.d5,self.d9), x(self.d2,self.d6,self.d10)
        elif q==2:
            a,b,c = x(self.d0,self.d8),x(self.d1,self.d9),x(self.d2,self.d10)
        elif q==1:
            a,b,c = x(self.d0,self.d4),x(self.d1,self.d5),x(self.d2,self.d6)
        else:
            a,b,c = self.d0,self.d1,self.d2
        if q==2 and self.pair23:
            self.q2 = a,b,c
        def store(k, v):
            self.op('store',v,imm=4*q+k)
        # Every feedback contribution uses the raw value read before its store.
        if self.compact:
            # Keep only p3 live across all four stores. Fold other raw
            # reads into the XORs. The scheduler tracks [rdi+offset] as a
            # dependency so every read precedes the corresponding store.
            def add(k,*values):
                return self.op('mem' if len(values)==1 else 'mem3', *values, imm=4*q+k)
            p3 = self.op('load',imm=4*q+3)
            g1,g2 = add(1,p3),add(2,p3)
            g0 = add(0,self.op('load',imm=4*q+2),g1)
            store(0,add(0,a))
            store(1,add(1,a,b))
            store(2,add(2,a,c))
            store(3,x(p3,self.d3,x(a,b,c)))
            return g0,g1,g2,p3
        p0,p1,p2,p3 = [self.op('load',imm=4*q+k) for k in range(4)]
        g1,g2 = x(p1,p3), x(p2,p3)
        if self.opt.early:
            store(0,x(p0,a))
        g0 = x(p0,p2,g1)
        if not self.opt.early:
            store(0,x(p0,a))
        if self.opt.circuit==0:
            e = x(a,b)
            store(1,x(p1,e))
            store(2,x(p2,a,c))
            store(3,x(p3,x(e,c,self.d3)))
        else:
            store(1,x(p1,a,b))
            store(2,x(p2,a,c))
            store(3,x(p3,self.d3,x(a,b,c)))
        return g0,g1,g2,p3

    def feedback(self, q):
        x, sh = self.xor, self.sh
        a,b,c,d = [q[k] for k in range(4)]
        h = [None]*13
        for k in range(4):
            cd = self.cd[k] if self.pair23 else x(c[k],d[k])
            h[k] = x(a[k],b[k],cd)
            if k<3:
                h[k+4] = x(b[k],d[k])
                h[k+8] = cd
        h[12] = d[0]
        low = self.fold(self.fold(h[0],0xf5,0x33),0xee,0x0f)
        v0,v1,v2,v3 = self.transpose(h[1],h[2],h[4],h[8])
        odd,upper = x(v1,v3),x(v2,v3)
        total = x(v0,v2,odd)
        ab,cd = self.half(h[3],h[5]),self.half(h[6],h[9])
        quad = x(sh(ab,cd,0x88),sh(ab,cd,0xdd))
        pair = self.half(h[10],h[12])
        both = x(pair,sh(pair,pair,0xb1))
        # H reads only three lanes of the tail. Combine lanes 0 and
        # 2 of both with lane 3 of low in a single shuffle. The unused
        # sixteenth feedback coordinate has zero weight in both H blocks.
        tail = sh(both,low,0xf8)
        extra = x(upper,self.splat(quad,1),self.splat(tail,0))
        word0 = self.op('masked',low,extra,imm=0xc0)
        return word0,total,odd,upper,quad,tail

    def build(self):
        if self.opt.pack==0:
            self.pack_state()
        self.terms()
        if self.opt.pack==1:
            self.pack_state()
        groups = {}
        products = {}
        for i,k in enumerate(self.opt.order):
            groups[int(k)] = self.quartet(int(k))
            if self.pair23 and i==1:
                # Retire quartet 2 before loading quartets 1 and 0.
                self.cd = [self.xor(c,d) for c,d in zip(groups[2],groups[3])]
            if self.opt.pack==2 and i==0:
                self.pack_state()
            if i < self.opt.overlap:
                g = int(self.opt.products[i])
                products[g] = self.product(g)
        if self.opt.pack==3:
            self.pack_state()
        w0,w1,odd,upper,quad,tail = self.feedback(groups)
        self.result = [None]*6
        for k in self.opt.finish:
            g = int(k)
            if g == 0:
                if g not in products:
                    products[g] = self.product(g)
                # Interleave only the independent affine feedback. Keep
                # unpacking off the path from one state product to the next.
                self.result[:2] = [self.xor(p,self.perm(w0,w1,'direct'+str(i)))
                                   for i,p in enumerate(products[g])]
                continue
            if not hasattr(self,'quadratic'):
                self.quadratic = self.pack(odd,upper)+self.pack(quad,tail)
            if g not in products:
                products[g] = self.product(g)
            side = [[],[]]
            for j in range(2):
                m = self.const(f'h{g}{j}')
                for z in range(2):
                    side[z].append(self.op('gf',m,self.quadratic[2*j+z]))
            for z in range(2):
                self.result[2*g+z] = self.xor(products[g][z],*side[z])

        if self.opt.carry==2:
            self.result.extend(self.unpack(*self.result[4:6]))
        if self.opt.carry:
            self.result.extend(self.unpack(*self.result[2:4]))

    def allocate(self):
        """Last-use allocation, including destructive AVX-512 operands."""
        left = Counter(x for _,_,args,_ in self.ops for x in args)
        left.update(self.result)
        regs = dict(zip(self.state, range(len(self.state))))
        regs.update(self.pin)
        free = set(range(32))-set(regs.values())
        # Put the last product of each quadratic update in the destination
        # register when available. Its final ternary XOR can overwrite it.
        prefer = {args[2]: self.result.index(out)
                  for out,kind,args,_ in self.ops
                  if self.compact and kind=='xor3' and out in self.result}
        code = []
        def z(r):
            return f'zmm{r}'
        def copy(dst,src):
            if dst!=src:
                code.append(f'vmovdqa64 {z(dst)}, {z(src)}')
        def mask(v):
            return '{k%d}' % (MASKS.index(v)+1)
        for out,kind,args,imm in self.ops:
            rr = [regs[v] for v in args]
            for v in args:
                left[v] -= 1
                if left[v]==0 and v not in self.pin:
                    free.add(regs.pop(v))
            if kind=='store':
                if self.opt.stream_output:
                    # Reserve two prefetched lines per epoch for cached stores
                    # to reduce pressure on the streaming write path.
                    op = 'vmovdqa64' if imm < 2 else 'vmovntdq'
                    code.append(f'{op} [rcx+{64*imm}], {z(rr[0])}')
                else:
                    code.append(f'vmovdqa64 [rdi+{64*imm}], {z(rr[0])}')
                continue
            if not free:
                raise OverflowError(f'register pressure at {out} {kind}')
            target = self.result.index(out) if out in self.result else prefer.get(out)
            destructive = {'mem3':(0,1),'xor3':(0,1,2),'masked':(0,),'perm':(1,0)}.get(kind,())
            # A destructive op can consume any of its legal dying operands.
            reuse = [i for i in destructive if rr[i] in free]
            if reuse:
                idx = next((i for i in reuse if rr[i]==target),reuse[0])
                dst = rr[idx]
            else:
                dst = target if target in free else max(free)
                if destructive:
                    # No input may be overwritten. Use an unused register,
                    # even when a different, non-destructive input just died.
                    choices = free-set(rr)
                    if not choices:
                        raise OverflowError('no copy register')
                    dst = target if target in choices else max(choices)
                    idx = destructive[0]
                    copy(dst,rr[idx])
            free.remove(dst)
            regs[out] = dst
            d = z(dst)
            r = [z(t) for t in rr]
            if kind=='xor':
                inst = f'vpxorq {d}, {r[0]}, {r[1]}'
            elif kind=='xor3':
                other = [val for k,val in enumerate(r) if k!=idx]
                inst = f'vpternlogq {d}, {other[0]}, {other[1]}, 0x96'
            elif kind=='perm':
                inst = (f'vpermi2b {d}, {r[0]}, {r[2]}' if idx==1 else
                        f'vpermt2b {d}, {r[1]}, {r[2]}')
            elif kind=='shuf':
                inst = f'vshufi32x4 {d}, {r[0]}, {r[1]}, {imm}'
            elif kind=='masked':
                inst = f'vpxorq {d}{mask(imm)}, {d}, {r[1]}'
            elif kind=='reverse':
                inst = f'vpshufb {d}, {r[0]}, [rip+.Lrev]'
            elif kind=='gf':
                inst = f'vgf2p8affineqb {d}, {r[0]}, {r[1]}, 0'
            elif kind=='mem':
                inst = f'vpxorq {d}, {r[0]}, [rdi+{64*imm}]'
            elif kind=='mem3':
                inst = f'vpternlogq {d}, {r[1-idx]}, [rdi+{64*imm}], 0x96'
            elif kind=='load':
                inst = f'vmovdqa64 {d}, [rdi+{64*imm}]'
            elif kind=='row':
                inst = f'vpbroadcastq {d}, [rsi+{8*imm}]'
            elif kind=='const':
                inst = f'vmovdqa64 {d}, [rip+.L{imm}]'
            else:
                raise ValueError(kind)
            code.append(inst)
        assert set(regs)==set(self.pin)|set(self.result)
        # Parallel assignment closes the loop. Save a cycle in a free register.
        moves = {i:regs[v] for i,v in enumerate(self.result) if i!=regs[v]}
        while moves:
            safe = moves.keys()-set(moves.values())
            if safe:
                dest = min(safe)
                copy(dest,moves.pop(dest))
            else:
                dest = min(moves)
                tmp = max(free-set(range(len(self.state))))
                copy(tmp,moves[dest])
                moves[dest] = tmp
        return code


def schedule(code, mode, seed, *, latency_scale=4):
    """Reorder physical instructions with RAW, WAR, WAW and packet dependencies."""
    if not mode:
        return code
    last, readers, deps = {}, defaultdict(set), []
    latency = []
    true_deps = []
    for i,line in enumerate(code):
        op, operands = line.split(' ',1)
        dst = operands.split(',')[0]
        reg = re.findall(r'zmm\d+|\[(?:rdi|rcx|rsp)\+\d+\]',line)
        writes = reg[0]
        reads = reg[1:]
        if op in ('vpermi2b','vpermt2b','vpternlogq') or ('{k' in dst and '{z}' not in dst):
            reads.append(writes)
        true_deps.append({last[x] for x in reads if x in last})
        need = {last[x] for x in reads+[writes] if x in last}
        need.update(readers[writes])
        deps.append(need)
        for x in reads:
            readers[x].add(i)
        readers[writes].clear()
        last[writes] = i
        latency.append(5 if '[' in line else 4 if op.startswith(('vperm','vgf')) else
                       3 if op.startswith('vshuf') else 1)
    succ = [set() for _ in code]
    for i,parents in enumerate(deps):
        for k in parents:
            succ[k].add(i)
    def cost(i,j):
        return latency[i] if mode>=0 or i in true_deps[j] else 0
    path = [0]*len(code)
    for i in reversed(range(len(code))):
        path[i] = max((path[k]+cost(i,k) for k in succ[i]),default=0)
    rnd = Random(seed)
    jitter = [rnd.random()*seed**0.5 for _ in code]
    ready = {i for i,req in enumerate(deps) if not req}
    when = [0]*len(code)
    result = []
    tick = 0
    while ready:
        tick = max(tick,min(when[i] for i in ready))
        i = max((i for i in ready if when[i]<=tick),
                key=lambda i:(path[i]-abs(mode)*i/100+jitter[i],-i))
        ready.remove(i)
        result.append(code[i])
        for k in succ[i]:
            deps[k].remove(i)
            when[k] = max(when[k],tick+cost(i,k)*latency_scale)
            if not deps[k]:
                ready.add(k)
        tick += 1
    assert len(result)==len(code)
    return result


def render(opt, header):
    table = constants(header)
    loop = Loop(opt)
    ins = schedule(loop.allocate(),opt.schedule,opt.seed)
    if opt.reverse:
        from generate_reverse import render as reverse
        prefix = ins
        if opt.reverse in ('Split', 'Banked', 'FeedCached') and not opt.cpp and opt.schedule == 0:
            # In the cached phase, issue the first packet store early and
            # prioritize true data dependencies. Keep the compact schedule
            # for the streaming tail. Both close on the same carry registers.
            cfg = argparse.Namespace(**vars(opt))
            cfg.early = 1
            first = Loop(cfg)
            assert first.state == loop.state and first.pin == loop.pin
            prefix = schedule(first.allocate(), -1, opt.seed)
        return reverse(opt.reverse, opt.cpp, table, loop, MASKS, ins, prefix, opt.masm)
    symbol = 'spin_inner_near' if opt.near_only else 'spin_inner_asm'
    if opt.stream_output:
        symbol = 'spin_inner_stream'
    lines = ['.intel_syntax noprefix','.text','.p2align 6',f'.globl {symbol}',
             f'.hidden {symbol}',f'.type {symbol}, @function',f'{symbol}:',
             '    test rdx, rdx','    jz .Ldone']
    body_start = len(lines)
    for i,val in enumerate(MASKS,1):
        lines.extend([f'    mov eax, {val}',f'    kmovw k{i}, eax'])
    for name,n in loop.pin.items():
        lines.append(f'    vmovdqa64 zmm{n}, [rip+.L{name}]')
    # Zero carry makes the first epoch an identity. The table has one row
    # per epoch, including the last, whose outgoing carry is discarded.
    for i in range(len(loop.state)):
        lines.append(f'    vpxord zmm{i}, zmm{i}, zmm{i}')
    lines.extend(['.p2align 6','.Lepoch:'])
    if opt.stream_output:
        lines.extend(['    cmp rdx, 2', '    lea r11, [rcx+2048]', '    cmovbe r11, rcx',
                      '    prefetchw [r11]', '    prefetchw [r11+64]'])
    fetch = [f'{opt.prefetch} [rdi+{opt.ahead*1024+64*k}]' for k in range(0,16,opt.step)]
    if opt.spread:
        # The final few iterations clamp lookahead to the current epoch.
        lines.extend([f'    lea r8, [rdi+{1024*opt.ahead}]',f'    cmp rdx, {opt.ahead}',
                      '    cmovbe r8, rdi'])
        # A packet epoch consumes 16 lines and one 72-byte coefficient row.
        far, coeff = (0 if opt.near_only else 36), 16
        # One bound covers the coefficient and any far packet prefetch.
        if far:
            lines.append(f'    lea r9, [rdi+{far*1024}]')
        lines.append(f'    cmp rdx, {max(coeff, far)}')
        if far:
            lines.append('    cmovbe r9, rdi')
        lines.extend([f'    lea r10, [rsi+{coeff*72}]',
                      '    cmovbe r10, rsi', '    prefetcht0 [r10]'])
        # Space the L1 request four vector instructions after its L2 hint.
        hints = []
        for i in range(len(fetch)):
            pos = i*opt.spread*opt.step
            offset = i*64*opt.step
            if far:
                hints.append((pos, f'prefetcht1 [r9+{offset}]'))
            hints.append((pos+4, f'{opt.prefetch} [r8+{offset}]'))
        for pos, hint in reversed(sorted(hints)):
            ins.insert(pos, hint)
    else:
        lines.extend([f'    cmp rdx, {opt.ahead}','    jbe .Lbody'])
        lines.extend('    '+op for op in fetch)
        lines.extend(['    prefetcht0 [rsi+72]','.Lbody:'])
    if opt.cpp:
        from intrinsics import inner
        return inner(table, loop, ins, MASKS, opt.ahead, far, coeff, symbol, opt.stream_output)
    lines.extend('    '+line for line in ins)
    if opt.stream_output:
        lines.append('    add rcx, 1024')
    lines.extend(['    add rdi, 1024','    add rsi, 72','    dec rdx',
                  '    jnz .Lepoch'])
    if opt.masm:
        from win64 import emit
        return emit(symbol, table, lines[body_start:], 4 if opt.stream_output else 3, count='rdx')
    lines.extend(['    vzeroupper','.Ldone:','    ret',
                  f'.size {symbol}, .-{symbol}', '.section .rodata','.p2align 6'])
    for name,data in table.items():
        lines.extend([f'.L{name}:','    .byte '+','.join(map(str,data))])
    lines.append('.section .note.GNU-stack,"",@progbits')
    return '\n'.join(lines)+'\n'


def options(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order', default='2301')
    parser.add_argument('--products', default='120')
    parser.add_argument('--finish', default='012')
    parser.add_argument('--pack', type=int, choices=range(4), default=2)
    parser.add_argument('--pin', type=int, choices=range(5), default=0)
    parser.add_argument('--compact', type=int, choices=(0,1), default=1,
                        help='fold packet loads into the default output circuit')
    parser.add_argument('--overlap', type=int, choices=range(4), default=0)
    parser.add_argument('--circuit', type=int, choices=range(2), default=1)
    parser.add_argument('--schedule', type=int, default=0)
    parser.add_argument('--carry',type=int,choices=(0,1,2),default=0)
    parser.add_argument('--early',type=int,choices=(0,1),default=0)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--spread',type=int,choices=range(16),default=14)
    parser.add_argument('--ahead', type=int, choices=range(1,17), default=12)
    parser.add_argument('--step', type=int, choices=(1,2,4), default=1)
    parser.add_argument('--prefetch', choices=('prefetcht0','prefetcht1','prefetchw'), default='prefetcht0')
    here = Path(__file__).resolve().parent
    parser.add_argument('--header', default=here.parent/'src/certified22/productionMap.h')
    parser.add_argument('--output',type=Path)
    target = parser.add_mutually_exclusive_group()
    target.add_argument('--cpp', action='store_true', help='emit C++ AVX-512 intrinsics')
    target.add_argument('--masm', action='store_true', help='emit Windows x64 assembly')
    parser.add_argument('--near-only', action='store_true',
                        help='emit the large streaming kernel without far packet hints')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--stream-output', action='store_true',
                      help='read routed scratch and stream to a separate output plane')
    mode.add_argument('--reverse', choices=('Dense', 'Split', 'Stream', 'Banked', 'FeedCached', 'FeedStream'),
                        help='emit a reverse inner kernel with routed output')
    opt = parser.parse_args(argv)
    if (opt.cpp or opt.near_only) and not opt.spread:
        parser.error('--cpp and --near-only require a nonzero --spread')
    if sorted(opt.order)!=list('0123') or any(sorted(k)!=list('012') for k in (opt.products,opt.finish)):
        parser.error('expected permutations of 0123 and 012')
    if opt.overlap and opt.pack==3:
        parser.error('overlap needs earlier state packing')
    return opt


if __name__=='__main__':
    config = options()
    try:
        source = render(config,config.header)
    except OverflowError as error:
        raise SystemExit(f'No spill-free allocation for this schedule: {error}')
    if config.output:
        config.output.write_bytes(source.encode('ascii'))
    else:
        print(source,end='')
