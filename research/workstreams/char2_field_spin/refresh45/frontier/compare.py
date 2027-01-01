"""Check matched output tags against validated runs and aggregate timings."""
from collections import defaultdict
from statistics import median
from pathlib import Path

def compare(read,log="match.log"):
    tags={}
    def put(s,i,k,x):
        assert tags.setdefault((s,i,k),x)==x
    for line in read("control.txt"):
        s,i,ms,x=line.split()
        put(s,i,0,x)
    for k,path in enumerate(["second.512_64.log","second.512_128.log","large/same/log"],1):
        for line in read(path):
            if line.startswith('sample '):
                _,s,m,i,v,ms,part,x=line.split()
                put(s,i,k,x)
    data=defaultdict(list)
    seen=set()
    for line in read(log):
        order,s,i,j,ms,x=line.split()
        k=int(j)
        key=order,s,i,k
        assert key not in seen
        seen.add(key)
        if int(i)<[23,31,31,21][k]:assert tags[s,i,k]==x
        put(s,i,k,x)
        data[order,s,k].append(float(ms))
    assert len(seen)==768
    for k in range(4):
        v=[]
        for order in ('0','1'):
            for seed in ('113','271','577'):
                points=data[order,seed,k]
                assert len(points)==32
                v.append(median(points))
        if k==0:base=v
        print(k,*("%.4f"%x for x in v),"median %.5f ratio %.4f paired %.4f"%(median(v),median(v)/median(base),median(x/y for x,y in zip(v,base))))
if __name__=="__main__":
    import sys
    for log in sys.argv[1:] or ["match.log"]:
        print(log)
        compare(lambda path:Path(path).read_text().splitlines(),log)
