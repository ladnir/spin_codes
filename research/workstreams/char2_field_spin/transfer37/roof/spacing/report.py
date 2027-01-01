"""Verify every run, aggregate pass medians within each seed and compare matched seeds."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import subprocess,sys
if not __debug__:raise RuntimeError('assertions required')
d={}
data=defaultdict(dict)
passes={}
checks=timed=0
def med(v):return tuple(map(median,zip(*v)))
def show(*xs):print(*(round(x,6) if isinstance(x,float) else x for x in xs))
for suite in 'width spread carry joint halves rotate refine check standalone fresh repeat local verify2 time2 planes2'.split():
    path=Path(suite if suite in ('width','spread','carry','joint','halves','rotate','refine','local') else 'validate' if suite.endswith('2') else 'confirmrun')
    verify=subprocess.check_output([sys.executable,'-B','verify.py',suite],cwd=path)
    assert verify==(path/(suite+'.txt')).read_bytes()
    for l in (path/(suite+'.log')).read_text().splitlines():
        if l.startswith('args '):
            seed=int(l.split()[2])
            continue
        tag,k,p,*x=l.split(',')
        if tag=='time':
            timed+=1
            continue
        assert tag in ('hash','check')
        checks+=tag=='check'
        key=seed,1 if tag=='check' else int(p)
        assert d.setdefault(key,x[-1])==x[-1]
    for l in verify.decode().splitlines()[:-1]:
        name,k,seed,p,e,i,t,*v=l.split()
        assert k=='20' and name==suite
        bucket=data[suite,int(e),int(i),int(t)]
        assert int(seed) not in bucket
        if suite in ('standalone','fresh','repeat','time2','planes2'):
            assert v[5]=='passes'
            passes[suite,int(seed),int(i)]=[float(q) for q in v[6:]]
        bucket[int(seed)]=tuple(map(float,v[:5]))
show('checks',checks,'time rows',timed)
for (seed,p),h in sorted(d.items()):show('digest',seed,p,h)
show('suite group id stage full_ms cycles/input a b c | by seed | paired delta vs 0')
for (suite,e,i,t),v in sorted(data.items()):
    if suite in ('width','spread','carry','joint','halves','rotate','refine','local'):
        if t!=2:continue
        assert sorted(v)==[113]
    else:assert sorted(v)==[271,577,1297]
    j=0 if e==2 else 1
    base=data[suite,e,0,t]
    show(suite,e,i,t,*med(v.values()),'|',*(v[s][j] for s in sorted(v)),'|',
         median(v[s][j]-base[s][j] for s in v))
show('suite id paired_pass_wins total_passes median_ms_delta vs 0 using rounded pass medians')
for tag in ('standalone','repeat','fresh','time2','planes2'):
    for i in sorted({k for s,p,k in passes if s==tag and k!=0}):
        diffs=[]
        for seed in (271,577,1297):
            control=passes[tag,seed,0]
            other=passes[tag,seed,i]
            assert len(control)==len(other)
            diffs.extend(a-b for a,b in zip(other,control))
        show('pairing',tag,i,sum(x<0 for x in diffs),len(diffs),median(diffs))
