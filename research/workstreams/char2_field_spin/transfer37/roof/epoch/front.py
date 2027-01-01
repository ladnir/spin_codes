"""Separate prefetch phase, partial waves, and same-epoch route spacing."""
from epoch import route,rewrite,bind,emitloops,head,step,exitcode,loop,emit
from balance import interleave
from pathlib import Path
import re

def front(name,times=(0,0,10,23),carry=0,hint=None,span=0,peel=True):
    # carry counts pairs of instructions in the scalar/vector stream,
    # incl. odd half-waves that keep four scalar addresses across the edge.
    dest=[*range(22,30),*range(8,12),*range(18,22)]
    core=rewrite(dest)[16:]
    current=route(dest,0,'wave')
    future=route(dest,128,'wave')
    assert len(current)==32 and 0<=carry<=16
    assert all(0<=t<=d for t,d in zip(times,[0,29,61,101]))
    for k in reversed(range(4)):
        chunk=current[max(8*k,carry):8*k+8]
        core[times[k]:times[k]]=[s for group in chunk for s in group]
    seed=[s for g in current[:carry] for s in g]
    pf=loop[:16]
    assert all(l.startswith('prefetcht1') for l in pf)
    assert span<=110
    steady=interleave(core,future[:carry],len(core)-span,len(core))
    if hint is not None:
        assert hint>=span and hint<=110
        seed=pf+seed
        ahead=[l.replace('[r13+', '[r13+1024+') for l in pf]
        i=len(core)-hint
        steady[i:i]=ahead
        body=core
    else:
        steady=pf+steady
        body=pf+core
    if peel:emitloops(name,seed,steady,body)
    else:
        assert not carry and hint is None
        text='\n'.join([head,'.p2align 5','.LscanBatch:',*steady,step,
                        'cmp rdx,r10','jne .LscanBatch',exitcode])
        Path('gen_'+name+'.S').write_text(text.replace('s17',name))

def build():
    syms=['s17','s19']
    def add(*args):
        name='spipe'+str(len(syms))
        syms.append(name)
        print(name,*args)
        front(name,*args)
    best=(0,0,10,23)
    add(best)
    for t in [(0,0,0,0),(0,0,0,10),(0,0,0,23),(0,0,6,18),best,
              (0,0,10,30),(0,0,16,32),(0,0,20,40),(0,5,10,23),(0,10,20,30)]:
        add(t,0,None,0,False)
    for c in (1,2,4,8,16):
        for hint,span in [(None,96),(110,96),(None,0),(0,0)]:
            add(best,c,hint,span)
    add(best,0,110)
    add(best,0,0)
    bind(syms+['s17'])
if __name__=='__main__':build()
