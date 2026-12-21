from pathlib import Path
from statistics import median
import sys, json
def read(f):
    lines=f.read_text().splitlines()
    if not lines or lines[-1]!='verified':return
    cfg=json.loads(lines[0])
    k,r,t,c,m,p=f.stem.split('-')
    assert cfg['K']==int(k) and cfg['noise']=='stationary'
    ping=[float(x.split()[1]) for x in lines if x.startswith('ping ')]
    times=[[float(i) for i in x.split()[1:]] for x in lines if x.startswith('wall ')]
    assert len(ping)==5 and all(len(x)==5 and x[0]>=max(x[1],x[2]) for x in times)
    assert min(ping)>=int(r)/1000-0.01
    return (int(k),int(r),int(t),int(c),m),int(p),[median(ping)]+[median(y) for y in zip(*times)],len(times)

def groups(folder):
    d={}
    for f in sorted(Path(folder).glob('*.log')):
        row=read(f)
        if row:
            key,p,a,n=row
            d.setdefault(key,[]).append(a)
    return d
if __name__=='__main__':
    d=groups(sys.argv[1])
    for key in sorted(set(q[:4] for q in d)):
        print(*key[1:],*(m+'='+','.join(f'{median(i):.3f}' for i in list(zip(*d[(*key,m)]))[1:3]) for m in ('old','await','buf') if (*key,m) in d))

