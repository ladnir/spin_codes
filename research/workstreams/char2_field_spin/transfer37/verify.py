"""Verify the full final.in matrix and summarize each pass independently."""
from collections import defaultdict
from statistics import median
from pathlib import Path
import sys

if not __debug__: raise RuntimeError('Run with assertions enabled')
cases = Path(__file__).with_name("final.in").read_text().splitlines()
lines = Path(sys.argv[1]).read_text().splitlines()
assert [s[5:] for s in lines if s.startswith("args ")] == cases
known = {16:3247681676804178350,17:16024318241879736976,
         18:16234699767184726799,20:1603529367092712608}
checks = {}
expected = set()
for line in cases:
    b,seed,f,n,r,order,start = line.split()
    ids = [int(x,36) for x in order]
    k = 1<<int(b)
    p = (1<<25)//k if int(f) else 1
    for v in ids:
        if int(n)==0: checks[k,v] = None
        else:
            for j in range(int(start),int(start)+int(r)):
                expected.add((k,p,j,v,int(n)))
digest={}
timings=defaultdict(dict)
for line in lines:
    row=line.split(',')
    if row[0]=='check':
        k,v,h=map(int,row[1:])
        assert (k,v) in checks and checks[k,v] is None
        assert h==known.get(k.bit_length()-1,h)
        checks[k,v]=h
    elif row[0]=='run':
        k,p,j,v,n=map(int,row[1:6])
        expected.remove((k,p,j,v,n))
        hashes=tuple(map(int,row[9:]))
        assert digest.setdefault((k,p),hashes)==hashes
        if p==1: assert checks[k,v]==hashes[0]
        assert 0<float(row[7])<=float(row[6])<=float(row[8])
        timings[k,p,v][j]=float(row[6])
assert not expected and all(x is not None for x in checks.values())
print('Dense comparisons',len(checks),'timed batches',sum(map(len,timings.values())))
print('K planes id median_ms relative_to_control passes_ms')
for (k,p,v),data in sorted(timings.items()):
    middle=median(data.values())
    ratio=median(timings[k,p,0].values())/middle
    print(k,p,v,round(middle,4),round(ratio,3),*(round(t,3) for t in data.values()))
