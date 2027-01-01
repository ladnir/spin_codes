"""Run at the root of the extracted record after verifying its manifest."""
from collections import defaultdict
from pathlib import Path
from statistics import median

if not __debug__:raise RuntimeError('Enable assertions')
screens='lead phase lanes pins indexed timing combo carry'.split()
digests={}
dense=timed=0
for suite in screens+['cache','final','planes','repeat']:
    d=Path('final' if suite in ('planes','repeat') else suite)
    for line in (d/(suite+'.log')).read_text().splitlines():
        if line.startswith('args '):
            seed=int(line.split()[2])
            continue
        tag,k,v,*tail=line.split(',')
        if tag=='time':
            timed+=1
            continue
        assert tag in ('check','hash')
        dense+=tag=='check'
        key=int(k),seed,1 if tag=='check' else int(v)
        assert digests.setdefault(key,tail[-1])==tail[-1],key
print('dense',dense,'time rows',timed,'digest groups',len(digests))
def med(rows):return tuple(map(median,zip(*rows)))
def show(*xs):print(*(round(x,5) if isinstance(x,float) else x for x in xs))
def table(path):
    for row in Path(path).read_text().splitlines()[:-1]:
        name,*x=row.split()
        yield (name,*map(int,x[:6])),tuple(map(float,x[6:11]))
print('screen, best inner cycles, id, control')
for s in screens:
    data={i:r[1] for (_,lg,seed,p,e,i,t),r in table(s+'/summary.txt') if t==2}
    show(s,*min((v,i) for i,v in data.items()),data[0])
data=defaultdict(list)
for path in ['final/all.txt','cache/summary.txt']:
    for (s,lg,seed,p,e,i,t),row in table(path):
        data[s,lg,p,e,i,t].append(row)
print('suite lg planes group id phase ms cycles a b c (median over seeds)')
for key,rows in sorted(data.items()):
    s,lg,p,e,i,t=key
    if e==2 or t==2 or (t==1 and e==4):
        show(*key,*med(rows))
raw=defaultdict(list)
lines=Path('hot/hot.log').read_text().splitlines()
assert lines.pop()=='verified' and len(lines)==2448
for line in lines:
    n,i,p,e,j,*values=map(int,line.split())
    batch=raw[n,i,e,p]
    assert j==len(batch) and len(values)==4
    batch.append(tuple(v/(1<<20) for v in values))
print('replay regions id group cycles a b c')
for n in (4,64,256):
    for i in (0,2,3,4):
        for e in (4,3,6):
            passes=[raw[n,i,e,p] for p in range(4)]
            assert all(len(x)==17 for x in passes)
            show(n,i,e,*med(map(med,passes)))
