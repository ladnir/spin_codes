"""Run from the experiment root. Re-verify the complete matrix for every build."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys,subprocess

if not __debug__:raise RuntimeError('Enable assertions')
screens='grid route phase weave delivery shift pilot split'.split()
digests={}
dense=timed=0
def show(*xs):print(*(round(x,6) if isinstance(x,float) else x for x in xs))
def med(xs):return tuple(map(median,zip(*xs)))
data=defaultdict(dict)
launches=[]
for s in screens+['confirm','planes','repeat','stability']:
    d=Path(s if s in screens else 'confirm')
    checked=subprocess.check_output([sys.executable,'-B','verify.py',s],cwd=d)
    assert checked==(d/(s+'.txt')).read_bytes()
    for line in (d/(s+'.log')).read_text().splitlines():
        if line.startswith('args '):seed=int(line.split()[2]);continue
        tag,n,i,*tail=line.split(',')
        if tag=='time':timed+=1;continue
        assert tag in ('check','hash')
        dense+=tag=='check'
        key=seed,1 if tag=='check' else int(i)
        assert digests.setdefault(key,tail[-1])==tail[-1]
    for l in checked.decode().splitlines()[:-1]:
        name,k,seed,p,e,i,t,*fields=l.split()
        assert name==s and k=='20'
        if s=='stability':
            if t=='2':
                if i=='0':launches.append((int(e),[]))
                assert int(i)==len(launches[-1][1])
                launches[-1][1].append(tuple(map(float,fields[1:5])))
            continue
        data[s,int(e),int(i),int(t)][int(seed)]=tuple(map(float,fields[:5]))
    if s in screens:
        pairs=[(v[113][1],i) for (a,e,i,t),v in data.items() if a==s and t==2]
        assert len(pairs)==36
        best,i=min(pairs)
        show('screen',s,'control',dict((i,x) for x,i in pairs)[0],'best',best,(d/'layout.txt').read_text().splitlines()[i])
print('dense',dense,'timing rows',timed,'hash groups',len(digests))
for (seed,p),v in sorted(digests.items()):print('digest',seed,p,v)
print('suite event id phase ms cpi a b c | by seed | paired change vs control')
for (s,e,i,t),v in sorted(data.items()):
    if s in screens or (e!=2 and t==0) or (t==1 and e!=3):continue
    seeds=sorted(v)
    assert seeds==[271,577,1297]
    j=0 if e==2 else 1
    base=data[s,e,0,t]
    show(s,e,i,t,*med(v.values()),'|',*(v[a][j] for a in seeds),'|',
         median(v[a][j]-base[a][j] for a in seeds))
print('stability launch group cycles 0..3 | events 0 | events 1')
for j,(e,v) in enumerate(launches):
    assert len(v)==4
    show('stability',j,e,*(u[0] for u in v),'|',*v[0][1:],'|',*v[1][1:])
