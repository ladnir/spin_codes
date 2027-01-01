"""Validate the uninterrupted original encodes and separate startup from sustained use."""
from pathlib import Path
from collections import defaultdict
from statistics import median
if not __debug__:raise RuntimeError('Assertions required')
def med(rows):return tuple(map(median,zip(*rows)))
def show(*xs):print(*(round(x,6) if isinstance(x,float) else x for x in xs))
lines=iter(Path('steady.log').read_text().splitlines())
hashes={int(s):h for tag,s,k,h in (l.split() for l in Path('main.log').read_text().splitlines() if l.startswith('dense '))}
data=defaultdict(list)
count=0
for args in Path('steady.in').read_text().splitlines():
    assert next(lines)=='args '+args
    seed,passes,reps,groups=args.split()
    seed=int(seed)
    assert next(lines)==f'dense {seed} {hashes[seed]}'
    for p in range(int(passes)):
        for e in map(int,groups):
            masks=[0,2,4,6,1,3,5,7,8]
            if p%2:masks.reverse()
            off=(p//2*4+seed+e)%len(masks)
            for m in masks[off:]+masks[:off]:
                seq=[]
                for j in range(int(reps)):
                    row=list(map(int,next(lines).split()))
                    assert len(row)==10 and row[:4]==[p,e,m,j] and min(row[4:7])>0
                    seq.append(tuple(x/(1<<20) for x in row[4:]+[sum(row[4:7])]))
                    count+=1
                for a,b in [(0,4),(4,15),(15,32),(32,65)]:
                    data[e,m,a,seed].append(med(seq[a:b]))
    assert next(lines)=='verified'
assert not list(lines)
print(count,'timing rows')
pooled=defaultdict(list)
for key,vals in sorted(data.items()):pooled[key[:-1]].append(med(vals))
print('group mask start outer touch inner a b c sum | inner per seed')
for key,vals in pooled.items():
    show(*key,*med(vals),'|',*(x[2] for x in vals))
