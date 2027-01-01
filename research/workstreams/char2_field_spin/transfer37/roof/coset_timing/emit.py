"""Specialize the two phases of the pinned 8 KiB producer independently."""
from pathlib import Path
from itertools import product
import re,sys
if not __debug__:raise RuntimeError('assertions required')
base=Path('../test/pipe.S').read_text()
header=base[:base.index('.globl produceTile1')]
def original(idx):
    name='produceTile'+str(idx)
    return base[base.index('.globl '+name+'\n'):base.index('.size '+name+',')]+f'.size {name},.-{name}\n'
def reschedule(p,width,bias):
    # Keep the 16 prefix data names in place. Rotate temporary products
    # over width independent registers after all 8 streaming stores.
    if not width:return p
    cut=next(i for i,s in enumerate(p) if s.startswith('vmovdqa64 [rbx'))
    ops=p[16:cut]
    regs=[16,17,26,27,0,1,2,3,9,10,11,12][:width]
    temp={}
    count=0
    edges=[{} for _ in ops]
    latency=[]
    last={}
    readers={}
    for i,line in enumerate(ops):
        gf=line.startswith('vgf')
        if gf:
            dst=int(line.split()[1].split(',')[0][3:])
            assert dst in (16,17)
            temp[dst]=regs[count%width]
            count+=1
        line=re.sub(r'\bzmm(16|17)\b',lambda m:'zmm'+str(temp[int(m[1])]),line)
        ops[i]=line
        d,*sources=map(int,re.findall(r'zmm(\d+)',line))
        if line.startswith('vptern'):sources.append(d)
        latency.append(4 if gf else 1)
        for r in sources:
            if r in last:edges[i][last[r]]=latency[last[r]]
        if d in last:edges[i].setdefault(last[d],0)
        for j in readers.get(d,[]):edges[i].setdefault(j,0)
        for r in sources:readers.setdefault(r,set()).add(i)
        readers[d]=set()
        last[d]=i
    rank=latency.copy()
    for j in reversed(range(len(ops))):
        for i,l in edges[j].items():rank[i]=max(rank[i],rank[j]+l)
    todo=set(range(len(ops)))
    result=[]
    at={}
    tick=0
    while todo:
        ready=[i for i in todo if edges[i].keys()<=at.keys()]
        t={i:max([tick]+[at[j]+2*l for j,l in edges[i].items()]) for i in ready}
        tick=min(t.values())
        # Two abstract half-cycle slots. GFNI at most once per cycle.
        avail=[i for i in ready if t[i]==tick]
        i=max(avail,key=lambda i:(rank[i]+bias*(latency[i]>1),-i))
        at[i]=tick
        todo.remove(i)
        result.append(ops[i])
        tick+=1
        if latency[i]>1:
            for j in todo:
                if latency[j]>1:edges[j][i]=max(1,edges[j].get(i,0))
    return p[:16]+result+p[cut:]
def drain(p,group):
    if not group:return p
    cut=next(i for i,s in enumerate(p) if s.startswith('vmovdqa64 [rbx'))
    stores=p[cut:cut+16]
    assert all(s.startswith('vmovdqa64 [rbx') for s in stores)
    todo={}
    for j in range(0,16,abs(group)):
        batch=stores[j:j+abs(group)]
        regs={s.split(',')[1] for s in batch}
        # Store once every output in this group has been defined.
        t=max(i for i,l in enumerate(p[:cut]) if l.split()[1].split(',')[0] in regs)
        todo.setdefault(t,[]).extend(batch)
    if group<0:
        return p[:cut]+[s for i in sorted(todo) for s in todo[i]]+p[cut+16:]
    ans=[]
    for i,s in enumerate(p[:cut]):ans.extend([s]+todo.get(i,[]))
    return ans+p[cut+16:]
def pair(lines,mode):
    # The first pair still owns z0:3,9:12. Put the four next products in
    # z13:16 until the folded XORs read them. The second key packet is ready.
    a=next(i for i,s in enumerate(lines) if s.startswith('vmovntdq'))
    b=next(i for i in range(a+9,len(lines)) if lines[i].startswith('vbroadcasti32x4'))
    nt=lines[a:a+9]
    hints=lines[a+9:b]
    m=lines[b:b+9]
    assert nt[-1].startswith('lea rsi') and m[-1].startswith('expand2')
    more=lines[b+9:]
    for j in range(4):
        assert m[j+2].startswith('vgf2p8mulb zmm'+str(j)+',')
        m[j+2]=m[j+2].replace('zmm'+str(j)+',','zmm'+str(13+j)+',',1)
        more[j]=more[j].replace(', zmm'+str(j)+',',', zmm'+str(13+j)+',')
    options=[nt+hints+m,m[:2]+nt+hints+m[2:],m[:6]+nt+hints+m[6:],m+nt+hints,
             nt[:4]+hints+m+nt[4:],m[:2]+nt[:4]+m[2:]+nt[4:]+hints,
             hints+m+nt,hints+nt+m,hints+m[:2]+nt+m[2:],hints+m[:6]+nt+m[6:],
             hints+m[:2]+nt[:4]+m[2:]+nt[4:],hints[:4]+m[:2]+hints[4:]+m[2:]+nt,
             hints[:4]+m+nt+hints[4:]]
    return lines[:a]+options[mode]+more
def schedule(lines,cfg):
    if len(cfg)>5 and cfg[5]:lines=pair(lines,cfg[5])
    delay=cfg[0]
    a=next(i for i,s in enumerate(lines) if '[r14+' in s)
    nt=lines[a+16:a+25]
    assert len(nt)==9 and nt[-1].startswith('lea rsi') and all(x.startswith('vmovntdq') for x in nt[:-1])
    p=lines[a:a+16]+lines[a+25:]
    assert all('[r14+' in x for x in p[:16])
    if len(cfg)>2:
        assert delay<=16
        p=reschedule(p,*cfg[2:4])
    if len(cfg)>1:p=drain(p,cfg[1])
    return lines[:a]+p[:delay]+nt+p[delay:]
def kernel(idx,plan):
    s=original(3)
    for side,cfg in zip([0,32],plan):
        marker='.LproduceTile3z'+str(side)
        a=s.index(marker+':\n')+len(marker)+2
        b=s.index('dec ebp\njne '+marker,a)
        body=s[a:b].splitlines()
        body=schedule(body,cfg)
        if len(cfg)>4 and cfg[4]:
            # Four carried data names, loaded from the next double-pair.
            assert cfg[2]<=8
            i=next(j for j,l in enumerate(body) if l.startswith('vmovdqu64 zmm9,'))
            first=body[i:i+4]
            assert first[-1].startswith('vmovdqu64 zmm12,')
            del body[i:i+4]
            step=128 if side==0 else 1024
            at=next(j for j,l in enumerate(body) if l.startswith('vmovdqa64 [rbx'))
            at-=cfg[4]-1
            assert at>max(j for j,l in enumerate(body) if l.startswith('vmovntdq'))
            # Last lookahead wraps to the first valid addresses. It is discarded.
            body[at:at]=[f'lea r10,[r11+{step}]','cmp ebp,1','cmove r10,r13']+[l.replace('r11','r10') for l in first]
            s=s[:a]+'\n'.join(body)+'\n'+s[b:]
            label='mov ebp,8\n.p2align 5\n'+marker
            s=s.replace(label,'\n'.join(first)+'\n'+label)
        else:s=s[:a]+'\n'.join(body)+'\n'+s[b:]
    if idx==1:assert s==original(3)
    return s.replace('produceTile3','produceTile'+str(idx))
common=((16,),(16,))
phase=sys.argv[1]
if phase=='grid':
    plans=[((a,),(b,)) for a,b in product((0,8,12,16,18,22,30),(0,8,12,16,20))]
elif phase=='drain':
    plans=[((16,a),(8,b)) for a,b in product((0,1,2,4,8,-4),(0,1,2,4,-4))]
elif phase=='order':
    plans=[((16,0,a,0),(16,0,b,0)) for a,b in product((0,2,4,6,8,12),(0,2,4,8,12)) if a+b]
    plans+=[((16,0,w,t),(16,0,w,t)) for w,t in product((4,8),(-4,4))]
elif phase=='carry':
    plans=[((16,0,0,0,a),(16,0,0,0,b)) for a,b in product((0,1,9,17,25,41,61),(0,1,9,17,33)) if a+b]
elif phase=='pair':
    plans=[((16,0,0,0,0,a),(16,0,0,0,0,b)) for a,b in product(range(7),range(6)) if a!=4 and a+b and (a,b)!=(6,5)]
elif phase=='combine':
    plans=[((16,0,0,0,a,b),(16,)) for a,b in product((0,17),(6,7,8,9,10,11,12))]
    plans+=[((16,0,w,0,0,6),(d,0,k,0,0,j)) for w,d,k,j in product((0,4,8),(8,16),(0,2),(0,3)) if (w or k or j) and not (w==4 and k==0 and j==3)]
elif phase=='check':
    plans=[((16,),(8,))]+[((16,0,w,0,a,b),(16,)) for w,a,b in
           [(0,0,6),(0,0,8),(0,17,6),(8,0,6),(0,0,7)]]
else:raise ValueError(phase)
plans=[common]+[p for p in plans if p!=common]
assert len(plans)<=35 and len(set(plans))==len(plans)
def save(path,lines):Path(path).write_text('\n'.join(lines)+'\n')
ids=range(1,len(plans)+1)
save('pipe.S',[header]+['.p2align 6\n'+kernel(i,p) for i,p in zip(ids,plans)]+['.section .note.GNU-stack,"",@progbits'])
save('layout.txt',['0 original']+[str(i)+' '+' '.join(','.join(map(str,c)) for c in p) for i,p in zip(ids,plans)])
save('trips.txt',['8 8']*len(plans))
save('cases.inc',[f'GO({i});' for i in range(len(plans)+1)])
save('decl.h',['template<int> struct PlanAsm;']+[f'extern "C" Produce produceTile{i}; template<> struct PlanAsm<{i}>{{ static constexpr auto fn=&produceTile{i}; static constexpr int bytes=8192; }};' for i in ids])

