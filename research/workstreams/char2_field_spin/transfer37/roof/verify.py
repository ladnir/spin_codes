"""Verify every argument, check, timing row and digest across all campaigns."""
from pathlib import Path
from statistics import median
from collections import defaultdict
import csv,sys
known={16:3247681676804178350,17:16024318241879736976,
       18:16234699767184726799,20:1603529367092712608}
known_fresh={17:17452141730793357789,20:16995440576703137205}
digest={}
dense=timings=0
def verify(name,plan):
    global dense,timings
    lines=iter(Path(name+'.log').read_text().splitlines())
    data=defaultdict(lambda:defaultdict(list))
    for line in Path(plan+'.in').read_text().splitlines():
        assert next(lines)=='args '+line
        lg,seed,fresh,reps,passes,group,seq=line.split()
        lg,seed,fresh,reps,passes,group=map(int,[lg,seed,fresh,reps,passes,group])
        k=1<<lg
        planes=(1<<25)//k if fresh else 1
        def check(v):
            key=lg,seed,planes
            assert digest.setdefault(key,v)==v,(name,line)
            if seed==113:assert v==(known_fresh if fresh else known).get(lg,v)
        for j in range(passes):
            order=seq[::-1] if j%2 else seq
            skip=j//2%len(order)
            for x in order[skip:]+order[:skip]:
                i=int(x,36)
                if not reps:
                    tag,size,idx,h=next(lines).split(',')
                    assert tag=='check' and int(size)==k and int(idx)==i
                    check(int(h));dense+=1
                    continue
                rep=1 if fresh else max(1,65536//k)
                for r in range(reps):
                    for phase in ('T' if group==2 else 'OI'):
                        fields=next(lines).split(',')
                        assert fields[:9]==['time',str(k),str(planes),str(i),str(j),str(r),str(group),phase,str(rep)]
                        ns,cycles,v1,v2,v3=map(int,fields[9:])
                        assert ns>0 and cycles>0
                        data[lg,planes,phase,group,i][j].append((ns/rep/1e6,cycles/(k*planes*rep),
                            v1/cycles,v2/cycles,v3/cycles))
                        timings+=1
                if i<11:
                    tag,size,p,idx,h=next(lines).split(',')
                    assert tag=='digest' and tuple(map(int,[size,p,idx]))==(k,planes,i)
                    check(int(h))
    assert not list(lines)
    out={}
    for key,passes in data.items():
        values=[list(map(median,zip(*rows))) for rows in passes.values()]
        out[key]=list(map(median,zip(*values)))
        if name in ('roof','hold','pilot'):
            lg,p,phase,g,i=key
            if g in [2,4]:
                print(name,lg,p,phase,i,*[round(z,5) for z in out[key]],'passes',
                    *(round(v[int(phase!='T')],5) for v in values))
    return out

if __name__=='__main__':
    if not __debug__:sys.exit('enable assertions')
    for name in ['pilot','roof','hold']:verify(name,name)
    for plan,variants in [('test','burst pf1 pf2 pf4 pf8 pf16'),('train','linear front front2 front1 next next2 next3 next4'),
                          ('tune','hand '+' '.join(map(str,range(18))))]:
        for name in variants.split():
            data=verify(name,plan)
            print(name,*[f'{lg}{phase}{i}={row[1]:.4f}' for (lg,p,phase,g,i),row in data.items() if g==4])
    for name in ['linear','wave21','wave22','wave23','wave24','wave25']:
        verify('measure-'+name,'wave')
    print('dense',dense,'time rows',timings,'distinct outputs',len(digest))
