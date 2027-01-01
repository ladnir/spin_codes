from collections import defaultdict
from statistics import median
import sys
d=defaultdict(list)
tags={}
seeds=[]
for row in open(sys.argv[1]):
    if row.startswith('checked'):
        _,seed,dense=row.split()
        assert int(dense)==1
        seeds.append(seed)
        continue
    _,s,m,o,i,k,ms,tag=row.split()
    assert tags.setdefault((s,i),tag)==tag
    d[m,k,s,o].append(float(ms))
assert len(seeds)==len(set(seeds))>=3
for m in '01':
    for k in '01':
        vals=[]
        for s in seeds:
            for o in '01':
                v=d[m,k,s,o]
                assert len(v)==32
                vals.append(median(v))
        if k=='0':old=vals
        print(m,k,round(median(vals),5),[round(v,3) for v in vals],round(1-median(vals)/median(old),4))
