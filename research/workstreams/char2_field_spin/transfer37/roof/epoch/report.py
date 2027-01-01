"""Run in the result root after the per-build verify.py checks."""
from pathlib import Path
from collections import defaultdict
groups={}
checks=rows=0
for phase,logs in [('screen',['screen']),('balance',['balance','diagnose']),
                   ('front',['front']),('tune',['tune','hold','cached','cachehold'])]:
    for log in logs:
        for line in (Path(phase)/(log+'.log')).read_text().splitlines():
            if line.startswith('args '):
                seed=int(line.split()[2])
                continue
            kind,*args=line.split(',')
            v=list(map(int,args))
            if kind=='time':
                rows+=1
                continue
            if kind=='check':
                checks+=1
                planes=1
            else:
                assert kind=='hash'
                planes=v[1]
            key=(v[0],seed,planes)
            assert groups.setdefault(key,v[-1])==v[-1],(log,key)
print('dense',checks,'timing',rows,'digest groups',len(groups))
data=defaultdict(dict)
for line in Path('tune/all.txt').read_text().splitlines():
    a=line.split()
    if a[0] in ('hold','cached','cachehold'):
        stage,lg,seed,planes,event,vid,phase=a[:7]
        data[stage,int(lg),int(seed),int(planes),int(vid)][int(event),int(phase)]=list(map(float,a[7:12]))
def get(r,g,p,i):
    return r.get((g,p),[None]*5)[i]
print('suite logK seed planes id ms c/input outer inner FPreg FPsched LDQ DRAM L2 demand swpf hwpf MAB')
for key,r in sorted(data.items()):
    fields=[get(r,2,0,i) for i in (0,1)]+[get(r,4,1,1)]+[get(r,4,2,i) for i in (1,2,3)]
    fields += [get(r,g,2,i) for g,i in [(3,2),(6,2),(6,3),(7,2),(7,3),(7,4),(1,2)]]
    print(*key,*['-' if f is None else f'{f:.5f}' for f in fields])
