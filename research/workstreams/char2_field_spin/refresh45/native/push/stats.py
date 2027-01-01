import sys
from collections import defaultdict
from statistics import median
d=defaultdict(list)
tags={}
for row in open(sys.argv[1]):
    if not row.startswith('sample '):continue
    _,s,m,i,k,t,p,v=row.split()
    assert tags.setdefault((s,i),v)==v
    d[int(k),int(s),int(m)].append((float(t),float(p),float(t)-float(p)))
for k in sorted(set(x[0] for x in d)):
    vals=[]
    for s in sorted(set(x[1] for x in d)):
        vals.append([median(x[i] for x in d[k,s,int(i>0)]) for i in range(3)])
    print(k,*(round(median(x),4) for x in zip(*vals)),[round(v[0],3) for v in vals])
assert d
