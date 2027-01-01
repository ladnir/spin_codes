"""Reschedule only the K20 scan. Hold the producer at coset_timing ID 3."""
from pathlib import Path
import re,sys
from itertools import product
if not __debug__:raise RuntimeError('assertions required')
source=Path('../confirm/gen_j1.S').read_text()
pre,body=source[source.index('.p2align 6\n.globl joint1'):].split('.LscanBatch:\n')
body,post=body.split('.Llast:\n')
body=body.splitlines()
demand=lambda s:'[rdi+' in s and s.startswith('v')
index=lambda s:s.startswith('movzx') and int(s.split('+')[1][:-1])<128
loads=[s for s in body if demand(s)]
assert len(loads)==64
def offset(i):return 32*(i//16)+8*(i%4)+2*(i//4%4)
def chain(i):return i//16*4+i%4

def packet(start,width,skew):
    # Keep the first eight carried indices fixed. Skew the start of the
    # next chain by skew lanes. Width limits the number in each wave.
    order=list(range(start))
    for base in range(start//16*4,16,width):
        def rank(i):
            k=chain(i)-base
            return ((i//4%4)*4+k*skew,k)
        order+=sorted((i for i in range(start,64) if base<=chain(i)<base+width),key=rank)
    assert sorted(order)==list(range(64))
    return order
def assign(order):
    out=[]
    j=0
    k=8
    assert order[:8]==list(range(8))
    for s in body:
        if demand(s):
            dest=loads[order[j]]
            s=dest[:dest.index('[')]+s[s.index('['):s.index(']')+1]+dest[dest.index(']')+1:]
            j+=1
        elif index(s):
            s=s.split('+')[0]+'+'+str(offset(order[k]))+']'
            k+=1
        out.append(s)
    assert j==k==64
    return out
def distribute(s,order,begin,span,chunk):
    # Leave both hint blocks and the eight carried route reads in place.
    a=next(i for i,t in enumerate(s) if demand(t))
    b=next(i for i,t in enumerate(s) if t.startswith('movzx') and not index(t))
    block=s[a:b]
    mem=[t for t in block if demand(t) or index(t)]
    math=[t for t in block if not demand(t) and not index(t)]
    assert len(mem)==120 and len(math)>=90
    ready={}
    for j,t in enumerate(mem):
        if demand(t) and t.endswith(',3'):
            ready[int(t.split('zmm')[1].split(',')[0])]=j+1
    assert len(ready)==16
    out=[]
    h=0
    for j,t in enumerate(mem):
        if j>=begin and (j-begin)%chunk==0:
            n=span*(j-begin)//(len(mem)-begin-1)
            while h<min(n,len(math)):
                if any(ready.get(int(v),0)>j for v in re.findall(r'zmm(\d+)',math[h])):break
                out.append(math[h])
                h+=1
        out.append(t)
    return s[:a]+out+math[h:]+s[b:]
def early(s,count,lead,grain):
    # The last region iteration is peeled. Prime at region entry and
    # consume the carried vectors there too, with no beyond-row access.
    a=next(j for j,t in enumerate(s) if demand(t))
    take=s[a:a+count]
    assert all(index(t) or demand(t) for t in take)
    prime=pre.replace('cmp rdx,r10\nje','\n'.join(take)+'\ncmp rdx,r10\nje')
    peeled=post.splitlines()
    b=next(j for j,t in enumerate(peeled) if demand(t))
    assert peeled[b:b+count]==take
    del peeled[b:b+count]
    del s[a:a+count]
    end=s.index('add r13,1024')
    assert not any('prefetch' in t for t in s[end-lead:end])
    for j in reversed(range(0,count,grain)):
        at=end-lead+lead*j//count if grain<count else end-lead
        for t in reversed(take[j:j+grain]):
            if index(t):t=t.split('+')[0]+'+'+str(128+int(t.split('+')[1][:-1]))+']'
            s.insert(at,t)
    return prime,s,'\n'.join(peeled)+'\n'
def halves(s,mask,instant):
    # The prefix of the scan owns z14..17 only between load packets.
    # In the last group all four are free again after store +0x80.
    result=[]
    j=0
    joins=[]
    for line in s:
        if demand(line):
            group,lane=j//16,j//4%4
            if mask>>group&1:
                d=int(re.search(r'mm(\d+)',line)[1])
                t=14+j%4
                src=line.split('XMMWORD PTR ')[1].split(']')[0]+']'
                if lane==1:line=line.replace('zmm','ymm')
                if lane==2:line=f'vmovdqa32 xmm{t},XMMWORD PTR {src}'
                if lane==3:
                    line=f'vinserti32x4 ymm{t},ymm{t},XMMWORD PTR {src},1'
                    joins.append(f'vinserti64x4 zmm{d},zmm{d},ymm{t},1')
            j+=1
        result.append(line)
        if joins and (instant or j%16==0):
            result.extend(joins)
            joins=[]
    assert not joins
    return result
def rotate(s,count,start,stop,grain):
    # Carry an unfinished refresh, instead of pulling scratch uses through
    # the branch. z0:15 are disjoint from the first 32 demands (z22:29).
    assert 0<count<=64 and 0<=start<=stop<=64 and count%grain==0
    end=s.index('add r13,1024')
    tail=s[end-count:end]
    assert not any('[rcx' in l for l in tail)
    del s[end-count:end]
    first=next(i for i,l in enumerate(s) if demand(l))
    assert all(demand(l) or index(l) for l in s[first:first+stop])
    for j in reversed(range(0,count,grain)):
        at=first+start+(stop-start)*j//max(1,count-grain)
        s[at:at]=tail[j:j+grain]
    # Prime zero only once. Complete each preceding refresh, including
    # on entry to the peeled iteration and across region boundaries.
    init=''.join(f'vpxord zmm{i},zmm{i},zmm{i}\n' for i in range(4,16))
    prime=pre.replace('.LscanRegion:\n',init+'.LscanRegion:\n')
    peel=post.splitlines()
    end=peel.index('add r13,1024')
    assert peel[end-count:end]==tail
    del peel[end-count:end]
    flush=peel.index('    sfence')
    peel[flush:flush]=tail
    return prime,s,'\n'.join(tail+peel)+'\n'
def generate(cfg):
    order=packet(*cfg[:3])
    s=assign(order)
    first,last=pre,post
    if len(cfg)>3 and cfg[3]:s=distribute(s,order,*cfg[3:6])
    if len(cfg)>6 and cfg[6]:first,s,last=early(s,*cfg[6:9])
    if len(cfg)>9 and cfg[9]:s=halves(s,*cfg[9:11])
    if len(cfg)>11:first,s,last=rotate(s,*cfg[11:15])
    if cfg==control:assert s==body
    # First coset must be ready at the arithmetic boundary.
    return first+'.LscanBatch:\n'+'\n'.join(s)+'\n.Llast:\n'+last
control=(16,4,0)
phase=sys.argv[1]
if phase=='width':
    plans=[(16,n,j) for n,j in product((1,2,3,4,6,8,12),(0,1,2,3,4))]
    plans+=[(8,n,j) for n,j in product((4,6,8,10,12),(0,1,2))]
elif phase=='spread':
    plans=[control+(begin,span,chunk) for begin,span,chunk in product((24,60,88),(16,32,56,88),(1,4,8))]
elif phase=='carry':
    plans=[control+(0,0,0,k,lead,g) for k in (4,12,20,28,36,44,60)
           for lead,g in [(0,k),(30,k),(76,k),(42,4),(96,4)]]
elif phase=='joint':
    plans=[p+timing for p in (control,(8,6,1),(16,6,0),(16,8,0),(16,12,0),(16,12,2),(8,8,1))
           for timing in ((60,16,1),(88,32,1),(88,56,4),(76,35,2),(92,44,2))]
elif phase=='halves':
    plans=[control+(0,0,0,0,0,0,mask,i) for mask,i in product(range(1,16),range(2))]
elif phase=='rotate':
    plans=[control+(0,)*8+(k,a,b,g) for k in (4,8,16,24,32,48,64)
           for a,b,g in [(0,64,1),(0,64,4),(0,32,2),(32,64,2),(16,56,1)]]
elif phase=='refine':
    plans=[(16,8,0,a,b,2) for a,b in product((64,68,72,76,80,84,88),(24,30,35,40,48))]
elif phase=='local':
    plans=[control+(76,35,2)]+[control+(a,b,2) for a,b in product((68,72,74,76,78,80,84),(28,32,35,38,42))]
elif phase=='confirmrun':
    plans=[(16,8,0,76,35,2),control+(76,35,2),(16,8,0),
           control+(24,88,8),(8,8,1,88,32,1),
           control+(0,)*6+(2,0),control+(0,)*8+(8,32,64,2),
           control+(0,0,0,4,76,4)]
elif phase=='validate':
    plans=[control+(76,35,2),control+(80,32,2),control+(76,42,2)]
else:raise ValueError(phase)
# Distinct schedules only. Never move an unfinished first quartet past first use.
unique={}
for cfg in [control]+plans:
    order=packet(*cfg[:3])
    if max(order.index(i) for i in range(16))>=48:continue
    if len(unique)==36:break
    unique.setdefault(generate(cfg),cfg)
n=len(unique)
print(n,'variants')
assert n<=36
def save(f,x):Path(f).write_text('\n'.join(x)+'\n')
save('lanes.S',['.intel_syntax noprefix']+['.text\n'+s.replace('joint1','lane'+str(i)).replace('.L',f'.L{i}_') for i,s in enumerate(unique)])
save('layout.txt',[str(i)+' '+' '.join(map(str,p)) for i,p in enumerate(unique.values())])
save('cases.inc',[f'GO({i});' for i in range(n)])
line=Path('../confirm/map.inc').read_text().splitlines()[1]
save('map.inc',[line.replace('KERNEL(1,',f'KERNEL({i},').replace('joint1',f'lane{i}') for i in range(n)])
src=Path('../check/bench.cpp').read_text().replace('using K=Kernel<1>;','using K=Kernel<id>;')
src=re.sub(r'    if constexpr\(id\)feed<id>.*','    feed<3>(p,input,tmp);',src)
assert src.count('feed<3>')==1
Path('bench.cpp').write_text(src)
