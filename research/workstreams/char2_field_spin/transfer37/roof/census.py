#!/usr/bin/env python3
"""Hot instruction census of Peach v5 from objdump -dC -Mintel --no-show-raw-insn.
Counts explicit operands of source-trip-count weighted bodies, not cache traffic.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
from typing import NamedTuple


class Ins(NamedTuple):
    pc: int
    op: str
    args: str

    def target(self):
        return int(self.args.split()[0], 16)


def require(ok, what):
    if not ok:
        raise ValueError(what)


def parse(text):
    funcs = {}
    for line in text.splitlines():
        h = re.match(r'^([0-9a-f]+) <(.*)>:$', line)
        if h:
            body = []
            funcs[int(h[1],16)] = h[2], body
            continue
        t = re.match(r'^\s*([0-9a-f]+):\s+(\S+)\s*(.*)$', line)
        if t:
            require(not re.fullmatch('[0-9a-f]{2}', t[2]), 'use --no-show-raw-insn')
            body.append(Ins(int(t[1],16), t[2], t[3].split('#')[0].split(' <')[0].strip()))
    return funcs


def loops(body):
    ix = {i.pc:j for j,i in enumerate(body)}
    return [(ix[i.target()], j+1) for j,i in enumerate(body)
            if i.op=='jne' and i.target() in ix and i.target()<i.pc]


def live(body, loop):
    # Architectural liveness. VEX/EVEX widths alias and writes clear upper lanes.
    live = set()
    counts = []
    while True:
        old = live.copy()
        counts.clear()
        for i in reversed(body):
            dst, _, rest = i.args.partition(',')
            reg = r'\b[xyz]mm(\d+)'
            write = set(re.findall(reg, dst))
            read = set(re.findall(reg, rest))
            if i.op.startswith(('vpternlog', 'vpermi2', 'vpermt2')) or ('{k' in dst and '{z}' not in dst):
                read |= write
            if i.op.startswith('vpxor') and len(set(rest.split(',')))==1 and '{k' not in dst:
                read.clear()
            live = (live-write) | read
            counts.append(len(live))
        if not loop or old==live:
            return dict(max_live=max(counts), mean_live=round(sum(counts)/len(counts),2),
                        live_in=sorted(map(int,live)))


PTR = dict(BYTE=1, WORD=2, DWORD=4, QWORD=8, XMMWORD=16, YMMWORD=32, ZMMWORD=64)


def census(body):
    c = Counter()
    for i in body:
        op, a = i.op, i.args
        c['instructions'] += 1
        if op.startswith('prefetch'):
            c['prefetch'] += 1
        elif '[' in a and op not in ('lea', 'nop', 'cs', 'data16'):
            mem = re.search(r'([A-Z]+) (?:PTR|BCST) \[([^\]]+)\]', a)
            require(mem is not None, i)
            n = PTR[mem[1]]
            direction = 'load' if ',' in a[:mem.start()] or op in ('cmp','test') else 'store'
            require(direction=='load' or op.startswith(('vmov','mov')), i)
            c[direction+'s'] += 1
            c[direction+'_bytes'] += n
            if 'rsp' in mem[2]:
                c['rsp_'+direction+'_bytes'] += n
            if 'rip' in mem[2]:
                c['rip_'+direction+'_bytes'] += n
            if op.startswith('vmovnt'):
                c['nt_bytes'] += n
        if op.startswith('vgf2p8mul'):
            c['gf_mul'] += 1
        elif op.startswith('vgf2p8affine'):
            c['gf_affine'] += 1
        elif op.startswith('vpxor'):
            c['xor'] += 1
        elif op.startswith('vpternlog'):
            c['ternary'] += 1
        elif op.startswith(('vpshuf','vshuf','vperm','vinsert','vpunpck')):
            c[('insert' if op.startswith('vinsert') else 'shuffle')] += 1
        elif 'broadcast' in op:
            c['broadcast'] += 1
        elif op.startswith('vmov') and '[' not in a:
            c['vector_reg_move'] += 1
        elif op.startswith('v') and not op.startswith(('vmov','vzeroupper')):
            c['other_vector'] += 1
    return c


def analyze(funcs, k, tile):
    require(k>=8192 and k%8192==0, 'expected K divisible by 8192')
    pieces = {}
    totals = {'outer':Counter(), 'inner':Counter()}
    ops = {'outer':Counter(), 'inner':Counter()}

    def find(name):
        candidates = [body for sym,body in funcs.values() if name in sym and '.cold' not in sym]
        require(len(candidates)==1, f'need exactly one {name}')
        return candidates[0]

    def add(stage, name, body, repeat, loop=False):
        require(all(i.op not in ('jmp','jne','ret') for i in body[:-1]), name)
        stats = census(body)
        opcounts = Counter(i.op for i in body)
        for aggregate, counts in [(totals[stage],stats), (ops[stage],opcounts)]:
            aggregate.update({key:v*repeat for key,v in counts.items()})
        pieces[name] = dict(first=hex(body[0].pc), last=hex(body[-1].pc), repeat=repeat,
                            per_body=stats, opcodes=opcounts, **live(body,loop))
        return stats

    # One pair of cosets per 512 inputs. Identify the actual clones reached by
    # the tiled streaming outer instead of assuming symbol order or addresses.
    forward = find(f'::hdgroup::forward<4u, true, {tile}u>(')
    for off in (0,32):
        name = f'::hdgroup::coset<4u, {off}u, true>('
        callees = [funcs[i.target()][1] for i in forward if i.op=='call'
                   and name in funcs[i.target()][0]]
        require(len(callees)==1, f'expected one {name}')
        coset = callees[0]
        (a,b),(c,d) = loops(coset)
        require(b<=c, 'overlapping coset loops')
        copy = coset[a:b]
        mixer = coset[c:d]
        rows = k//128
        data = add('outer',f'copy{off}',copy,rows,True)
        require(data['load_bytes']==data['store_bytes']==2048, 'unexpected row copy')
        (top,) = [i.target() for i in copy if i.op=='call']

        def prefix(pc, width, position):
            sym, body = funcs[pc]
            require(f'::hdgroup::rsPrefix<{width}u, {position}u>' in sym, sym)
            end = next(j for j,i in enumerate(body) if i.op in ('ret','jmp'))
            body = body[:end+1]
            add('outer',f'prefix{width}_{position}',body,rows)
            if width==32:
                first,second = [i.target() for i in body if i.op in ('call','jmp')]
                prefix(first,16,position)
                prefix(second,16,position+16)
            else:
                require(body[-1].op=='ret' and all(i.op!='call' for i in body),sym)
        prefix(top,32,off)
        data = add('outer',f'mix{off}',mixer,k//32,True)
        require(data['nt_bytes']==512, 'expected 8 streaming lines per mixer')
    scan = find('peach::scan<true>(')
    ((a,b),) = loops(scan)
    epoch = scan[a:b]
    stats = add('inner','epoch',epoch,k//32,True)
    require(stats['nt_bytes']==1024 and stats['insert']==48, 'expected 64-record epoch')
    require(totals['outer']['nt_bytes']==totals['inner']['nt_bytes']==32*k, 'output volume')
    return dict(k=k,tile=tile,blocks=pieces,totals=totals,opcodes=ops,
                epoch_stack=[f'{i.pc:x} {i.op} {i.args}' for i in epoch if '[rsp' in i.args])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('asm',type=Path)
    p.add_argument('--tile',type=int,choices=(32,64),default=32)
    p.add_argument('--k',type=int,default=1<<20)
    p.add_argument('--json',action='store_true')
    args = p.parse_args()
    report = analyze(parse(args.asm.read_text()), args.k,args.tile)
    if args.json:
        print(json.dumps(report,indent=2))
        return
    print(f'K={args.k}, tile={args.tile}, streaming scratch and result')
    print('Per executed body, excluding outer driver, coset setup/teardown, scan region loop, '
          'and implicit stack operands. Prefix includes its own control instructions.')
    keys = ['instructions','gf_mul','gf_affine','xor','ternary','shuffle','insert',
            'broadcast','vector_reg_move','load_bytes','store_bytes','prefetch']
    print('block first last repeats peak_live', *keys)
    for name, block in report['blocks'].items():
        print(name,block['first'],block['last'],block['repeat'],block['max_live'],
              *(block['per_body'][q] for q in keys))
    print('Weighted totals per 512 input records')
    for stage,counts in report['totals'].items():
        print(stage, ' '.join(f'{q}={v*512/args.k:g}' for q,v in sorted(counts.items())))
    print('Explicit stack accesses in one scan epoch (candidate spills and reloads)')
    for line in report['epoch_stack']:
        print(line)


if __name__=='__main__':
    main()
