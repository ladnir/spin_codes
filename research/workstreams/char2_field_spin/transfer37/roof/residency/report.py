"""Check matrices and aggregate counter rows by pass then seed."""
from pathlib import Path
from statistics import median
from collections import defaultdict
import sys
if not __debug__:raise RuntimeError('Assertions required')
N=1<<20
def med(xs):return tuple(map(median,zip(*xs)))
def show(*xs):print(*(round(x,6) if isinstance(x,float) else x for x in xs))
def parse(job):
    lines=iter(Path(job+'.log').read_text().splitlines())
    d={};checks={};total=0
    for args in Path(job+'.in').read_text().splitlines():
        assert next(lines)=='args '+args
        seed,kind,passes,reps,groups=args.split()
        seed,kind,passes,reps=map(int,[seed,kind,passes,reps])
        _,s,k,h=next(lines).split()
        assert int(s)==seed and int(k)==kind
        assert checks.setdefault(seed,h)==h
        cases=[];matched=set()
        count={'after':9,'window':16}.get(job,[10,8,17,24][kind])
        for i in range(count):
            tag,num,*values,digest=next(lines).split()
            assert tag=='case' and int(num)==i
            case=tuple(map(int,values))
            if kind==1:matched.add(digest)
            elif case[:3]==(256,256,256):assert digest==h
            cases.append(case)
        assert len(matched)==(kind==1) and len(set(cases))==len(cases)
        samples=defaultdict(list)
        for p in range(passes):
            for ev in groups:
                e=int(ev)
                ids=list(range(len(cases)))
                if p%2:ids.reverse()
                shift=(seed+p//2*5+e*3)%len(cases)
                for i in ids[shift:]+ids[:shift]:
                    vals=[]
                    for j in range(reps):
                        tag,*xx=next(lines).split()
                        x=list(map(int,xx))
                        assert tag=='t' and x[:4]==[p,e,i,j] and len(x)==8 and x[4]>0
                        vals.append(tuple(y/N for y in x[4:]));total+=1
                    samples[cases[i],e].append(med(vals))
        assert next(lines)=='verified'
        for (case,e),vs in samples.items():
            assert len(vs)==passes
            key=kind,*case,e,seed
            assert key not in d
            d[key]=med(vs)
    assert not list(lines)
    print(job,total,'checked timing rows',len(d),'cells')
    return d
for job in sys.argv[1:]:
    d=parse(job)
    pooled=defaultdict(list)
    for key,val in sorted(d.items()):pooled[key[:-1]].append(val)
    print('kind scratch route refresh chunk mask event cycles a b c | cycles per seed')
    for key,vals in pooled.items():show(*key,*med(vals),'|',*(v[0] for v in vals))
    seeds=sorted({k[-1] for k in d})
    if job=='window':
        for size in (2,4,8):
            for e in (3,6):
                rows=[]
                for seed in seeds:
                    a,b,c,z,t=(d[2,256,256,256,size,m,e,seed][0] for m in (0,1,2,3,7))
                    rows.append((a-b,a-c,a-z,b-z,c-z,z-t,a-t))
                show('savings',size,e,*med(rows))
        continue
    for kind in (0,1,2):
        if not any(k[0]==kind for k in d):continue
        for n in ([4] if job=='after' else [4,16] if kind==2 else [256]):
            for e in ((3,6) if job=='after' else (3,4,6)):
                values=[]
                for seed in seeds:
                    def get(m):
                        axes=[4 if m&b else 256 for b in (1,2,4)]
                        case=(256,256,256,n,m) if kind==2 else (*axes,n,0)
                        return d[kind,*case,e,seed][0]
                    # Average marginal savings over all 6 orders of making the three arrays hot.
                    parts=[sum((get(m)-get(m|b))*(2 if m in (0,7-b) else 1)/6
                               for m in range(8) if not m&b) for b in (1,2,4)]
                    assert abs(sum(parts)-get(0)+get(7))<1e-10
                    values.append((get(0)-get(7),*parts,get(0)-get(1),get(0)-get(2),get(0)-get(4)))
                show('delta',kind,n,e,*med(values))
