"""Generate a 64-record s22 epoch using the two halves of each YMM register.

For pair j the low half evaluates at 2*j, and the high half at 2*j+1.
The same subset sums on the input pairs give the feedback monomials.
Only the memory accessors change when traversing the epochs in reverse.
"""
from collections import defaultdict, deque
import re
from generate_inner import constants, COORD


def read_masks(header):
    text = header.read_text()
    masks = [int(s, 16) for s in re.findall(r'0x[\da-fA-F]+', text.split(' masks{{')[1].split('}}')[0])]
    if sorted(masks) != [i for i in range(64) if bin(i).count('1') <= 2]:
        raise ValueError('expected the complete degree-two s22 basis')
    return masks


class Epoch:
    """A straight-line schedule with 12 incoming and 12 outgoing byte planes.

    Integer operands name vector values. Values 0..11 are the incoming state,
    later values are instruction results, and strings name constant tables.
    """
    def __init__(self, header):
        self.masks = read_masks(header)
        tables = constants(header)
        self.data = {k: v[:8][::-1]*4 for k,v in tables.items() if k.startswith('h')}
        self.data.update(basis=bytes.fromhex('8040201008040201')*4,
                         reverse=bytes(i ^ 7 for i in range(16))*2,
                         order=bytes(7-i//2+8*(i%2) for i in range(16))*2)
        self.ops = []
        self.p = [list(range(k,k+4)) for k in (0,4,8)]
        self.build()

    def op(self, inst, *args, imm=None):
        dst = len(self.ops)+12
        self.ops.append((dst, inst, args, imm))
        return dst

    def xor(self, a, b, *rest):
        r = self.op('vpxor', a, b)
        for c in rest:
            r = self.op('vpxor', r, c)
        return r

    def join(self, a, b):
        if a[0] == b[0]:
            return self.op('vpermq', a[0], imm=0x44+0xa*a[1]+0xa0*b[1])
        return self.op('vperm2i128', a[0], b[0], imm=32+a[1]+16*b[1])

    def flip(self, v):
        return self.op('vgf2p8affineqb', 'basis', v, imm=0)

    def zip(self, a, b, width):
        return [self.op('vpunpck'+half+width, a,b) for half in 'lh']

    def pack(self, a,b,c,d):
        dc = self.zip(d,c,'bw')
        ba = self.zip(b,a,'bw')
        lo,hi = (self.zip(x,y,'wd') for x,y in zip(dc,ba))
        out = []
        for x,y in zip(lo,hi):
            odd = self.join((x,1),(y,1))
            even = self.join((x,0),(y,0))
            out.extend(self.flip(v) for v in self.zip(odd,even,'bw'))
        return out

    def unpack(self, p):
        a,b,c,d = [self.op('vpshufb', self.flip(v), 'order') for v in p]
        out = []
        for x,y in zip(self.zip(a,b,'wd'), self.zip(c,d,'wd')):
            out.extend(self.op('vpermq', v, imm=0xd8) for v in self.zip(x,y,'dq'))
        return out

    def product(self, g):
        def coeff(k):
            m = self.op('vpbroadcastq', imm=3*g+k)
            return self.op('vpshufb', m, 'reverse')
        a = [coeff(k) for k in range(3)]
        return [self.xor(*(self.op('vgf2p8affineqb', v,m,imm=0) for v,m in zip(col,a)))
                for col in zip(*self.p)]

    def build(self):
        # Split every monomial into its even and odd evaluations.
        w = sum((self.unpack(p) for p in self.p), [])
        def coord(mask):
            j = self.masks.index(mask)
            return w[j//2],j%2
        values = {}
        def weight(i, m=0):
            if bin(m).count('1') == 2:
                i = 0
            if (i,m) in values:
                return values[i,m]
            if i:
                rest = i & (i-1)
                r = self.xor(weight(rest,m), weight(rest,m|(i-rest)))
            else:
                a = coord(2*m)
                # An adjacent (even, odd) coefficient pair (a,b) evaluates
                # to (a,a^b). Keep the low lane and add (0,a).
                if a[1] == 0 and self.masks[self.masks.index(2*m)+1] == 2*m+1:
                    r = self.xor(a[0], self.op('vperm2i128', a[0], a[0], imm=8))
                elif 2*m+1 in self.masks:
                    b,j = coord(2*m+1)
                    r = self.xor(self.join(a,a),self.op('vperm2i128', b,b,imm=8+16*j))
                else:
                    r = self.join(a,a)
            values[i,m] = r
            return r

        # Retire a subtree of raw inputs at each packet boundary.
        sums = {}
        for i in range(0,32,2):
            a,b = weight(i),weight(i+1)
            x = sums[i,1,0] = self.op('load',imm=i)
            y = sums[i+1,1,0] = self.op('load',imm=i+1)
            self.op('store', self.xor(a,x),self.xor(b,y),imm=i//2)
            size = 2
            while (i+2) % size == 0:
                start,half = i+2-size,size//2
                for m in range(half):
                    if bin(m).count('1') > 2:
                        continue
                    upper = sums[start+half,half,m]
                    sums[start,size,m] = self.xor(sums[start,half,m],upper)
                    sums[start,size,m+half] = upper
                size *= 2
        memo = {}
        def mono(j):
            if j not in memo:
                mask = self.masks[j]
                v = sums[0,32,mask//2]
                if mask & 1:
                    memo[j] = v,1
                else:
                    memo[j] = self.xor(v,self.op('vpermq',v,imm=0x4e)),0
            return memo[j]
        def pairs(indices):
            out = []
            for i,j in zip(indices[::2],indices[1::2]):
                mi,mj = self.masks[i],self.masks[j]
                # Two full sums need only two lane joins and one XOR.
                # Keep shared terms available for the leading feedback row.
                if (mi|mj)&1 == 0 and i not in extra_terms and j not in extra_terms:
                    x,y = sums[0,32,mi//2],sums[0,32,mj//2]
                    out.append(self.xor(self.join((x,0),(y,0)),self.join((x,1),(y,1))))
                else:
                    out.append(self.join(mono(i),mono(j)))
            return out
        extra_terms = (15,17,20)
        if any(self.masks[j]&1 for j in extra_terms):
            raise ValueError('expected full sums in the leading feedback row')
        f = pairs(list(range(8)))
        extra = self.xor(*(mono(j)[0] for j in extra_terms))
        f[1] = self.xor(f[1], self.op('vpblendd',self.op('zero'),extra,imm=0xf0))
        q0 = self.pack(*pairs(COORD[:8]))
        q1 = self.pack(*pairs(COORD[8:]+[0]))
        self.result = [None]*12
        for g in (2,1,0):
            prod = self.product(g)
            if g:
                for i in range(4):
                    a = self.op('vgf2p8affineqb',q0[i],f'h{g}0',imm=0)
                    b = self.op('vgf2p8affineqb',q1[i],f'h{g}1',imm=0)
                    prod[i] = self.xor(prod[i],a,b)
            else:
                prod = [self.xor(x,y) for x,y in zip(prod,self.pack(*f))]
            self.result[g*4:g*4+4] = prod


def allocate_epoch(epoch):
    """Return each operation with its preceding moves, sources and destination.

    Moves carry the SSA value, memory slot (or constant label) and register.
    A folded source has no register. Slots 0..11 back the incoming state
    until all products are evaluated, then receive the next state.
    """
    # Linear allocation with farthest-next-use eviction. The last operand
    # can usually consume a spill slot directly, saving a register and move.
    ops = list(epoch.ops)
    for slot,v in enumerate(epoch.result):
        ops.append((None,'commit',(v,),slot))
    future = defaultdict(deque)
    for pos,(_,_,args,_) in enumerate(ops):
        for v in set(args):
            future[v].append(pos)
    schedule = []
    reg = {}
    slots = {i:i for i in range(12)}
    def location(v):
        return v if isinstance(v, str) else slots[v]
    high = 12
    def allocate(avoid):
        nonlocal high
        if len(reg)<16:
            return next(r for r in range(16) if r not in reg.values())
        drop = max((v for v in reg if v not in avoid),key=lambda v:future[v][0])
        r = reg.pop(drop)
        if drop not in slots and isinstance(drop,int):
            slot = next(i for i in range(12,high+1) if i not in slots.values())
            slots[drop] = slot
            high = max(high,slot+1)
            moves.append(('save', drop, slot, r))
        return r

    for op in ops:
        dst,inst,args,imm = op
        moves = []
        r = None
        if inst=='vpxor' and args[1] in reg and args[0] not in reg:
            args = args[::-1]
        src = []
        for j,v in enumerate(args):
            if v not in reg:
                # The incoming planes have fixed stack slots. Folding them
                # into the transpose leaves registers free for its results.
                fold = len(future[v])==1 or isinstance(v,str) or (v<12 and inst=='vgf2p8affineqb')
                if (j==1 and inst!='store' or inst=='vpermq') and fold:
                    moves.append(('fold', v, location(v), None))
                    src.append(None)
                    continue
                reg[v] = allocate(args)
                moves.append(('read', v, location(v), reg[v]))
            src.append(reg[v])
        dead = []
        retired = []
        for v in dict.fromkeys(args):
            future[v].popleft()
            if not future[v]:
                if v in reg:
                    dead.append(reg.pop(v))
                retired.append(v)
        # A spill to make room for the destination must not overwrite
        # a folded source before this instruction reads it.
        if inst not in ('commit','store') and future[dst]:
            r = dead[0] if dead else allocate(())
        for v in retired:
            slots.pop(v,None)

        if r is not None:
            reg[dst] = r
        schedule.append((op, moves, src, r))
    return schedule, high
