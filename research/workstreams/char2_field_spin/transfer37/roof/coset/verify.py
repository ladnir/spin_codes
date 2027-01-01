"""Audit the complete run matrix. Time rows report ms or cycles per input."""
from statistics import median
from collections import defaultdict
from pathlib import Path
import sys

if not __debug__:raise RuntimeError('Enable assertions')
digests={}
known={17:16024318241879736976,20:1603529367092712608}
checked=timed=0
def verify(name,matrix):
    global checked,timed
    lines=iter(Path(name+'.log').read_text().splitlines())
    for args in Path(matrix+'.in').read_text().splitlines():
        assert next(lines)=='args '+args
        lg,seed,fresh,reps,passes,event,order=args.split()
        lg,seed,fresh,reps,passes,event=map(int,[lg,seed,fresh,reps,passes,event])
        k=1<<lg
        planes=(1<<25)//k if fresh else 1
        key=(k,seed,planes)
        data=defaultdict(list)
        for j in range(passes):
            seq=order[::-1] if j%2 else order
            skip=j//2%len(seq)
            for code in seq[skip:]+seq[:skip]:
                v=int(code,36)
                if not reps:
                    tag,size,idx,mem,h=next(lines).split(',')
                    rows=k//128+(4 if v<10 else 0)
                    extent=rows*16*(128 if v in (4,9,11,13) else 256)
                    assert tag=='check' and (int(size),int(idx),int(mem))==(k,v,extent)
                    checked+=1
                else:
                    values=defaultdict(list)
                    for r in range(reps):
                        for phase in range(1 if event==2 else 5):
                            row=next(lines).split(',')
                            assert row[0]=='time' and list(map(int,row[1:8]))==[k,planes,v,j,r,event,phase]
                            ns,cy,a,b,c=map(int,row[8:])
                            assert ns>0 and cy>0
                            divisor=k*planes
                            assert cy<1e10
                            values[phase].append((ns*1e-6,cy/divisor,a/divisor,b/divisor,c/divisor))
                            timed+=1
                    for phase,rows in values.items():
                        data[v,phase].append(tuple(map(median,zip(*rows))))
                    tag,size,p,idx,h=next(lines).split(',')
                    assert tag=='hash' and (int(size),int(p),int(idx))==(k,planes,v)
                assert digests.setdefault(key,int(h))==int(h)
                if seed==113 and not fresh and lg in known: assert known[lg]==int(h)
        for (v,t),samples in sorted(data.items()):
            summary=list(map(median,zip(*samples)))
            print(name,lg,seed,planes,event,v,t,*(round(x,6) for x in summary),'passes',
                  *(round(s[0 if event==2 else 1],5) for s in samples))
    assert not list(lines)

if __name__=='__main__':
    for name in sys.argv[1:]:
        verify(name,name if Path(name+'.in').exists() else 'access')
    print('dense',checked,'time rows',timed,'digest groups',len(digests))
