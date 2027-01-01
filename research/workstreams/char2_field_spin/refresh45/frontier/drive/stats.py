from statistics import median as med
from collections import defaultdict
import sys
d=defaultdict(list)
seeds=[]
names=[]
for line in open(sys.argv[1]):
    if line.startswith('checked'):continue
    kind,n,s,*r=line.split()
    if n not in names:names.append(n)
    if s not in seeds:seeds.append(s)
    if kind=='time':d[n,s].append(float(r[1]))
    else:
        p=r[0]
        d[n,p,'cy'].append(float(r[2]))
        for k,v in zip(r[3::2],r[4::2]):d[n,p,k].append(float(v))
keys=sys.argv[2:] or ['cy','loadq','fpreg','dram_fills']
print('name total [seeds] | producer / scan',*keys)
for n in names:
    t=[med(d[n,s]) for s in seeds if d[n,s]]
    print(n, round(med(t),4) if t else '-',*[round(v,3) for v in t],end='')
    for p in '01':
        for k in keys:
            if d[n,p,k]:print(' %.3f'%med(d[n,p,k]),end='')
        print(' |',end='')
    print()
