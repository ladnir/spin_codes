"""Run from the experiment root. Check complete logs before summarizing."""
from collections import defaultdict
from pathlib import Path
from statistics import median

if not __debug__:raise RuntimeError('Enable assertions')
def med(rows):return tuple(map(median,zip(*rows)))
def show(*fields):print(*(round(x,6) if isinstance(x,float) else x for x in fields))
data=defaultdict(dict)
digests={}
dense_ids=set()
checks=times=rows=0
for phase,names in [('trial','smoke first'),('sweep','second'),('tune','third fresh confirm'),('cost','cost')]:
    for tag in names.split():
        at=Path(phase,tag)
        lines=iter(at.with_suffix('.log').read_text().splitlines())
        for args in at.with_suffix('.in').read_text().splitlines():
            assert next(lines)=='args '+args
            *head,ids=args.split()
            seed,planes,reps,passes,event=map(int,head)
            n=planes<<20
            if not reps:
                dense=[]
                for i in range(planes):
                    key,k,h=next(lines).split()
                    assert key=='dense' and int(k)==i
                    if i==0:assert digests.setdefault((seed,1),h)==h
                    dense.append(h)
                assert len(set(dense))==planes
            series=defaultdict(list)
            for p in range(passes):
                order=ids[::-1] if p%2 else ids
                r=(p//2)%len(order)
                for symbol in order[r:]+order[:r]:
                    idx=ord(symbol)-ord('A')+36 if symbol.isupper() else int(symbol,36)
                    samples=defaultdict(list)
                    for rep in range(reps):
                        times+=1
                        core=[0]*4
                        for stage in ([4] if event==2 else range(5)):
                            label,*raw=next(lines).split()
                            assert label=='t'
                            a,b,c,d,ns,*counters=map(int,raw)
                            assert [a,b,c,d]==[p,idx,rep,stage] and len(counters)==4
                            assert ns>0 and (stage not in (1,2,4) or counters[0]>0)
                            samples[stage].append((ns/1e6,*(x/n for x in counters)))
                            if stage in (1,2):core=[a+b for a,b in zip(core,counters)]
                            rows+=1
                        if tag=='cost':samples[5].append((ns/1e6,*(x/n for x in core)))
                    for stage,v in samples.items():series[idx,stage].append(med(v))
                    key,a,b,h=next(lines).split()
                    assert key=='hash' and [int(a),int(b)]==[p,idx]
                    assert digests.setdefault((seed,planes),h)==h
                    if not reps:
                        checks+=1
                        dense_ids.add(idx)
            for (idx,stage),v in series.items():
                assert len(v)==passes
                k=tag,event,idx,stage
                assert seed not in data[k]
                data[k][seed]=med(v)
        assert next(lines,None) is None
assert dense_ids==set(range(38))
show('dense sweeps',checks,'timed sweeps',times,'stage rows',rows)
for (seed,p),h in sorted(digests.items()):show('digest',seed,p,h)
show('suite event id stage whole_ms cyc/input a b c | whole_ms or stage cycles by seed | paired delta vs 0')
for (tag,e,i,t),v in sorted(data.items()):
    if tag in ('confirm','fresh','cost'):assert sorted(v)==[271,577,1297]
    if t in (0,3) and i not in (2,3,32,36,37):continue
    j=0 if t==4 else 1
    control=data[tag,e,0,t]
    show(tag,e,i,t,*med(v.values()),'|',*(v[s][j] for s in sorted(v)),'|',
         median(v[s][j]-control[s][j] for s in v))
