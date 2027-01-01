"""Cross-check digests across binaries. Phase counter columns are per input."""
from collections import defaultdict
from pathlib import Path
from math import gcd
groups={}
checks=rows=0
for phase in ('screen','stride','issue','lead','tune'):
    for log in [phase]+(['hold','fresh','cached'] if phase=='tune' else []):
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
def read(path):
    data=defaultdict(dict)
    for line in Path(path).read_text().splitlines():
        if line.startswith('dense '):continue
        stage,lg,seed,planes,event,vid,phase,*a=line.split()
        data[stage,int(lg),int(seed),int(planes),int(vid)][int(event),int(phase)]=list(map(float,a[:5]))
    return data
def get(r,g,p,i):
    return r.get((g,p),[None]*5)[i]
print('suite logK seed planes id ms c/input inst outer inner WCB FPreg FPsched LDQ STQ demand inDemand L2 inL2')
for key,r in sorted(read('tune/all.txt').items()):
    fields=[get(r,2,0,i) for i in range(3)]+[get(r,4 if key[0]=='cached' else 1,p,1) for p in (1,2)]
    fields += [get(r,g,p,i) for g,p,i in [(1,1,3),(4,1,2),(4,1,3),(3,1,2),(3,1,3),(7,1,2),(7,2,2),(6,1,3),(6,2,3)]]
    print(*key,*['-' if f is None else f'{f:.5f}' for f in fields])
print('stride_id pad_lines page_offsets ms outer inner WCB')
pad=[int(l.split()[4]) for l in Path('stride/layout.txt').read_text().splitlines()]
for key,r in sorted(read('stride/summary.txt').items()):
    i=key[-1]
    print(i,pad[i],64//gcd(64,pad[i]),get(r,2,0,0),get(r,1,1,1),get(r,1,2,1),get(r,1,1,3))
