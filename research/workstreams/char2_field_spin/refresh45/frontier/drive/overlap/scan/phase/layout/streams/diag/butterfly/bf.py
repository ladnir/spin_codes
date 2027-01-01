"""Emit spill-free GFNI refresh schedules from the checked diagonal scan."""
import re,sys
from pathlib import Path
from collections import Counter
src=Path('candidate.S').read_text()
ro,code=src.split('.text',1)
print(ro)
head,right=code.split('\n5:\n')
right,tail=right.split(' mov eax,ebx\n and eax,511')
tail=' mov eax,ebx\n and eax,511'+tail
original=right.splitlines()
def extra(x):
    return x.startswith((' prefetch',' movzx',' vinserti32x4')) or '[rdi+' in x
core=[x for x in original if not extra(x)]
start=core.index(' vmovdqa64 zmm18, [rip+wordsel+0]')
end=core.index(' vgf2p8mulb zmm16, zmm10, [r9+3840]')
assert end-start==58 and len(core)==end+24+58
C=[[0,234,93,183,121,147,36,206],[0,0,153,153,224,224,121,121],
   [0,0,0,0,83,83,83,83],[183]*8,[215]*4+[132]*4,
   [227,227,122,122,3,3,154,154],[253,23,160,74,132,110,217,51]]
# Compare qword broadcasts with aligned vector operands. Limit the
# constant pool to the distinct scalars actually in the network.
constants=sorted({x for row in C for x in row if x})
def tables():
    print('.balign 64\nfm:')
    for i in constants:
        print((ro.split("M:\n")[1].splitlines()[i]+'\n')*8,end='')
    print('fb:')
    for i in constants:print(f'.fill 64,1,{i}')
def select(seq):
    h=op('h')
    if not h:return seq
    out=[]
    for line in seq:
        m=re.match(r' vgf2p8affineqb zmm(\d+), zmm(\d+), QWORD PTR \[rip\+M\+(\d+)\]',line)
        if m:
            d,b,off=map(int,m.groups())
            c=off//8
            k=constants.index(c)*64
            if op('min',1)<=sum(r.count(c) for r in C)<=op('max',16):
                if h==1:line=f' vgf2p8affineqb zmm{d}, zmm{b}, [rip+fm+{k}], 0'
                if h==2:line=f' vgf2p8mulb zmm{d}, zmm{b}, [rip+fb+{k}]'

        out.append(line)
    return out
def op(key,d=0):
    return next((int(x[len(key):]) for x in label.split('_') if re.fullmatch(key+r'\d+',x)),d)
def xor(a,b):
    return f' vpxord zmm{a}, zmm{a}, zmm{b}'
def tri(a,b,c):
    return f' vpternlogd zmm{a}, zmm{b}, zmm{c}, 0x96'
def aff(d,b,k):
    return f' vgf2p8affineqb zmm{d}, zmm{b}, QWORD PTR [rip+M+{8*k}]{{1to8}}, 0'
def flip():
    seq=[]
    for g in range(0,16,4):
        p,q,r,s=range(g,g+4)
        if op('t')==1:
            v=[(16,p,q,68),(q,p,q,238),(p,r,s,68),(s,r,s,238),
               (r,q,s,136),(s,q,s,221),(q,16,p,221),(p,16,p,136)]
        elif op('t')==2:
            v=[(16,p,q,68),(17,r,s,68),(q,p,q,238),(s,r,s,238),
               (p,16,17,136),(r,q,s,136),(s,q,s,221),(q,16,17,221)]
        else:
            v=[(16,p,q,68),(17,p,q,238),(18,r,s,68),(19,r,s,238),
               (p,16,18,136),(q,16,18,221),(r,17,19,136),(s,17,19,221)]
        seq.extend(f' vshufi32x4 zmm{i}, zmm{j}, zmm{k}, {hex(imm)}' for i,j,k,imm in v)
    return seq

# Pending XOR operands must remain live until the next level consumes them.
# Registers 16:23 are safe until the first two gathers start, then 16:19
# plus the unused third slot 28:31 up to the first D2 boundary.
pool=[16,17,18,19,28,29,30,31]
def layer(stage,order,shift,pending,save,width,g=None):
    rows=[]
    for first in range(0,len(order),width):
        part=order[first:first+width]
        t={}
        if stage<3:
            for a in part:
                b=a+shift
                rows.append(tri(b,a,pending.pop(b)) if b in pending else f' vpxord zmm{b}, zmm{a}, zmm{b}')
        free=[x for x in pool if x not in pending.values()]
        for a in part:
            b=a+shift
            i=(a//(2*shift))*shift+a%shift
            const=C[stage][i] if g is None else -1
            if not const:continue
            t[a]=free.pop(0)
            if stage==3:rows.append(f' vpxord zmm{t[a]}, zmm{a}, zmm{b}')
        for a in part:
            if a not in t:continue
            b=a+shift
            i=(a//(2*shift))*shift+a%shift
            if g is None:rows.append(aff(t[a],t[a] if stage==3 else b,C[stage][i]))
            else:rows.append(f' vgf2p8mulb zmm{t[a]}, zmm{b}, [r9+{64*(48+8*g+i)}]')
        for a in part:
            if a not in t:continue
            b=a+shift
            if stage<=3 and a in save:
                pending[a]=t[a]
                if stage==3:pending[b]=t[a]
            else:
                parallel=stage>3 and b not in save and a not in pending and (op('r')>>(stage-4))&1
                if parallel:rows.append(tri(b,a,t[a]))
                rows.append(tri(a,pending.pop(a),t[a]) if a in pending else xor(a,t[a]))
                if stage==3:rows.append(xor(b,t[a]))
                if stage>3:
                    if b in save:pending[b]=a
                    elif not parallel:rows.append(xor(b,a))
    return rows

def inverse(mask,w):
    # Finish independent quartets as soon as the two adjacent D1
    # pairs are ready. No deferred register may escape a group.
    advance={}
    rows=[]
    e=op('e')
    for k in range(4):
        g=k*4
        part=flip()[g*2:g*2+8]
        if e>=16:
            pending={}
            part+=layer(0,[g,g+2],1,pending,{g+2} if mask&1 else set(),w)
            part+=layer(1,[g,g+1],2,pending,{g,g+1} if mask&2 and k%2 else set(),w)
            if k%2:part+=layer(2,list(range(g-4,g)),4,pending,set(),w)
            assert not pending
            assert all(not re.search(r'zmm(28|29|30|31)\b',s) for s in part)
        if (e>>k)&1:advance[k]=part
        else:rows+=part
        if e>=16 and k%2 and k in advance:assert k-1 in advance
    return advance,rows
def network():
    pending={}
    w=op('w',4)
    mask=op('m')
    advance,rows=inverse(mask,w)
    for j,shift in enumerate((1,2,4,8,4,2,1)):
        if op('e')>=16 and j<3:continue
        order=[i for i in range(16) if not i&shift]
        if j in (5,6) and pending:
            # Consume saved second outputs before overwriting the first.
            order.sort(key=lambda a:a not in pending)
        save=set()
        if mask>>j&1:
            if j<2:save={i for i in order if i&(2*shift)}
            if j==3:save=set(range(4))
            if j in (4,5):save={i+shift for i in order if not i&(shift//2)}
        rows+=layer(j,order,shift,pending,save,op('c' if j==3 else 'i' if j<3 else 'o',w))
    assert not pending
    rows+=flip()
    for g in (0,8):
        save={g+2,g+6} if mask&64 else set()
        for j in (1,0):
            shift=1<<j
            order=[i for i in range(g,g+8) if not i&shift]
            if j==0 and pending:order.sort(key=lambda a:a not in pending)
            rows+=layer(7,order,shift,pending,save if j else set(),op('v',min(w,4)),j)
        assert not pending
        if g==0:split=len(rows)
        e=end if g else start
        rows+=core[e+(24 if g else 0):e+(24 if g else 0)+58]
    return rows,split,advance

def arrange(seq,split):
    # Preserve issue order for all original prefetches, route decodes
    # and dependent insert chains. Pin the last gather after all uses of
    # its registers by keeping it in the final four-wide levels.
    result=[]
    k=0
    for x in original:
        if not extra(x):
            k+=1
            continue
        i=k if k<32 else (32+round((k-32)*(split-32)/(start-32)) if k<start-24 else k+split-start)
        assert 0<=i<=len(seq)
        result.append((i,x))
    if op('g'):
        # Keep the third gather in place and preserve the hint positions.
        left=[x for i,x in result if 'prefetch' not in x][:64]
        assert len(left)==64 and sum('movzx' in x for x in left)==32
        rest=[(i,x) for i,x in result if x not in left]
        order=list(range(8))
        if op('order')==1:order=[0,2,1,3,4,6,5,7]
        if op('order')==2:order=[0,2,4,6,1,3,5,7]
        for j,b in enumerate(order):
            pos=op('l',48)+j*op('g')
            assert pos<split-12
            for k in range(8):
                rest.append((max(0,pos-op('d',1)) if k<4 else pos,left[8*b+k]))
        result=sorted(rest,key=lambda p:p[0])
    if op('z'):
        # Even after the register pool shrinks, the last gather can
        # start anywhere from the last pair of levels through D2.
        tmp=[x for i,x in result if 'prefetch' not in x][-32:]
        assert sum('movzx' in x for x in tmp)==16
        out=[(i,x) for i,x in result if x not in tmp]
        for k,x in enumerate(tmp):
            j=split-4+op('u')+op('z')*(k//4)
            assert j<=len(seq)
            out.append((j,x))
        result=sorted(out,key=lambda p:p[0])
    for i,x in reversed(result):seq.insert(i,x)
    return seq

def pre():
    s=head
    # Fold the second component of each D1 pair into the inverse
    # butterfly difference, and the second low output into level 1.
    for k in range(8):
        a=2*k
        b=a+1
        if op('p')&1:
            x=20+4*((k+1)%3)+1 if k<7 else 16
            l=xor(b,x)
            r=xor(b,a)
            assert s.count(l+'\n')==s.count(r+'\n')==1
            s=s.replace(l+'\n','').replace(r+'\n',tri(b,x,a)+'\n')
        if k%2 and op('p')&2:
            l=xor(a,17)
            r=xor(a,a-2)
            assert s.count(l+'\n')==s.count(r+'\n')==1
            s=s.replace(l+'\n','').replace(r+'\n',tri(a,17,a-2)+'\n')
    return s

def cache(seq):
    # Cache a group of equal affine matrices in one spare vector.
    # Refuse to borrow any register live on entry or touched by the group.
    live=set(range(16))|set(range(20,32))
    busy=[]
    for row in reversed(seq):
        ids=list(map(int,re.findall(r'[xz]mm(\d+)',row)))
        busy.append(live|set(ids))
        if ids:
            d=ids.pop(0)
            live.discard(d)
            if 'vpternlog' in row:ids.append(d)
        live.update(ids)
    busy.reverse()
    uses={}
    for k,row in enumerate(seq):
        m=re.search(r'QWORD PTR \[rip\+M\+(\d+)\]\{1to8\}',row)
        if m:uses.setdefault(m[0],[]).append(k)
    loads=[]
    for matrix,off in uses.items():
        while off:
            k=off[0]
            n=min(op('cap',8),len(off))
            while n>=op('min',2):
                free=set(pool).difference(*busy[k:off[n-1]+1])
                if free:break
                n-=1
            if n<op('min',2):
                off.pop(0)
                continue
            reg=max(free)
            start=k
            while start and k-start<op('ahead') and reg not in busy[start-1]:start-=1
            loads.append((start,f' vpbroadcastq zmm{reg}, '+matrix.split('{')[0]))
            for j in off[:n]:seq[j]=seq[j].replace(matrix,f'zmm{reg}')
            for j in range(start,off[n-1]+1):busy[j].add(reg)
            off=off[n:]
    for k,x in sorted(loads,reverse=True):seq.insert(k,x)
    return seq

def model(name,body,prefix):
    entry=set(range(16))|set(range(20,32))
    live=entry.copy()
    hist=Counter()
    dest=0
    reg=re.compile(r'[xz]mm(\d+)')
    rows=(prefix.split('\n1:\n')[1]+'\n'.join(body)).splitlines()
    for x in reversed(rows):
        ids=list(map(int,reg.findall(x)))
        if ids and not x.startswith(' vmovntdq'):
            d=ids.pop(0)
            dest+=1
            live.discard(d)
            if 'vpternlog' in x:ids.append(d)
        live.update(ids)
        hist[len(live)]+=1
    assert live==entry and max(hist)<=32
    # Count the logical butterfly and transposes, excluding the two
    # diagonal groups and route traffic.
    arithmetic=[x for x in body if not extra(x)]
    ix=arithmetic.index(' vmovdqa64 zmm18, [rip+wordsel+0]')
    b=arithmetic[:ix]+arithmetic[ix+58:-58]
    b+=[x for group in advance.values() for x in group]
    m=Counter(x.split()[0] for x in b)
    print(name,'peak',max(hist),'mean',round(sum(x*h for x,h in hist.items())/len(rows),3),
          'full',hist[32],'writes',dest,'butterfly',len(b),'ternary',m['vpternlogd'],file=sys.stderr)
    return b
release=sys.argv[1]=='release'
labels=sys.argv[2:] if release else sys.argv[1:]
if any(re.search(r'(^|_)h[12]',x) for x in labels):tables()
defs=[];cases=[]
for n,label in enumerate(labels):
    prefix=pre()
    seq,split,advance=network()
    for k,part in advance.items():
        marker=xor(4*k+1,17)+'\n'
        assert prefix.count(marker)==1
        prefix=prefix.replace(marker,marker+'\n'.join(part)+'\n')
    if label=='ref':
        # Register names can differ at zero constant butterflies.
        body=original
        name='diag_scan'
    else:
        body=arrange(select(seq),split)
        if op("reuse"):body=cache(body)
        name='refresh_scan' if release else f'scan_{n}'
        print('.text'+prefix.replace('diag_scan',name).rstrip()+'\n5:\n'+'\n'.join(body)+'\n'+tail.replace('diag_scan',name).rstrip())
        defs.append(f'extern "C" Hand {name};')
    model(label,body,prefix)
    cases.append(f'case {n}:return run<{name}>(c,counts,setup);')
if not release:
    defs.append('constexpr int nc='+str(len(labels))+';\nconst char* names[]={'+','.join('"'+x+'"' for x in labels)+'};')
    Path('cases.inc').write_text('\n'.join(cases)+'\n')
    Path('variants.h').write_text('\n'.join(defs)+'\n')
