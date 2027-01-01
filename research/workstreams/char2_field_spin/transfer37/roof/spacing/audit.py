"""Trace linked route-to-lane operands over the loop boundary. Model burst density."""
from pathlib import Path
from statistics import mean,median
import re,census as c
if not __debug__:raise RuntimeError('assertions required')
fs=dict(c.parse(Path('asm.txt').read_text()).values())
regs=dict(zip('eax ebx r14d r15d r8d r12d ebp r11d'.split(),'rax rbx r14 r15 r8 r12 rbp r11'.split()))
vectors=[22,23,24,25,26,27,28,29,8,9,10,11,18,19,20,21]
def trace(f,a,b):
    r={}
    events={}
    hints=[]
    loads=[]
    n=0
    pending={}
    # Logical epoch counts, one prologue, three steady iterations and one peel.
    stream=f[:a]+f[a:b]*3+f[b:c.loops(f)[-1][1]]
    for j,i in enumerate(stream):
        op,s=i.op,i.args
        if op=='add' and s=='rdx,0x80':n+=1
        if op=='movzx':
            m=re.fullmatch(r'(\w+),WORD PTR \[rdx(?:\+(0x\w+))?\]',s)
            r[regs[m[1]]]=n*128+int(m[2] or '0',0),j
        if op=='vinserti64x4':
            dst,old,half,number=s.split(',')
            assert dst==old and int(number,0)==1
            assert pending.pop(int(half[3:]))==(n,int(dst[3:]),3)
        if '[rdi+' in s and op not in ('lea','nop'):
            reg=re.search(r'\[rdi\+(\w+)\*8\]',s)[1]
            idx,t=r[reg]
            if op.startswith('prefetch'):
                hints.append(idx)
                continue
            d=int(re.match(r'[xyz]mm(\d+)',s)[1])
            lane=0 if op=='vmovdqa32' else int(s.split(',')[-1],0)
            assert (op=='vmovdqa32' or op=='vinserti32x4' and s.split(',')[0]==s.split(',')[1])
            if d in range(14,18):
                true=vectors[idx%128//8]
                assert d==14+vectors.index(true)%4 and lane in (0,1)
                if lane:assert pending[d]==(idx//128,true,2)
                else:assert d not in pending
                pending[d]=(idx//128,true,lane+2)
                lane+=2
                d=true
            key=(idx//128,d,lane)
            assert idx%128==8*vectors.index(d)+2*lane and key not in events
            events[key]=j
            loads.append((idx//128,t,j))
    assert n==4 and len(events)==256 and not pending
    assert sorted(hints)==[128*k+i for k in (1,2,3) for i in (0,2,8,10,16,18,24,26)]
    gaps=[]
    for k in range(4):
        for v in vectors:
            pos=[events[k,v,l] for l in range(4)]
            assert pos==sorted(pos)
            if k==1:gaps.extend(y-x for x,y in zip(pos,pos[1:]))
    return gaps,median(j-t for k,t,j in loads if k==1)
def burst(seq,w):
    return max(sum((seq*2)[i:i+w]) for i in range(len(seq)))
print('id insn peak live_in live_mean reads loadB storeB hints gap_min median max avg decode_med load64 load128 scratch64 scratch128 dst128')
for line in Path('layout.txt').read_text().splitlines():
    idx=line.split()[0]
    f=fs['lane'+idx]
    a,b=c.loops(f)[0]
    loop=f[a:b]
    m=c.census(loop)
    assert m['store_bytes']==1024 and m['insert']==48 and m['prefetch']==26
    assert not any('rsp' in i.args for i in loop)
    g,d=trace(f,a,b)
    live=c.live(loop,True)
    rd=[c.census([i])['loads'] for i in loop]
    sc=[int('[rdi+' in i.args and i.op.startswith('v')) for i in loop]
    dest=[int(bool(re.match('[xyz]mm[0-9]+,',i.args))) for i in loop]
    print(idx,len(loop),live['max_live'],len(live['live_in']),live['mean_live'],sum(rd),
          m['load_bytes'],m['store_bytes'],m['prefetch'],min(g),median(g),max(g),round(mean(g),2),
          d,burst(rd,64),burst(rd,128),burst(sc,64),burst(sc,128),burst(dest,128))
