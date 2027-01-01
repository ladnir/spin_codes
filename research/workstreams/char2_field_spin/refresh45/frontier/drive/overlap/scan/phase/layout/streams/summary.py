from pathlib import Path
from statistics import median
from collections import defaultdict

for f in ('c1/log','repeat.log','unseen.log'):
    rows=[l.split() for l in Path(f).read_text().splitlines() if l.startswith('ms ')]
    for m in '01':
        a=sorted(float(r[6]) for r in rows if r[2]==m and r[5]=='1')
        print(f,m,'count',len(a),'median',round(median(a),5),'p95',a[(len(a)*95+99)//100-1],
              'max',max(a),'below 3.4',sum(x<3.4 for x in a),'below 3.5',sum(x<3.5 for x in a))
old={}
for f in ('original.log','batch.log'):
    rows=[l.split() for l in Path(f).read_text().splitlines() if l.startswith('pmc ')]
    for phase in '01':
        groups=defaultdict(list)
        for r in rows:
            if r[3]==phase:groups[r[1]].append(float(r[5]))
        assert len(groups)==16 and all(len(g)==48 for g in groups.values())
        a=[x for g in groups.values() for x in g]
        b=[median(g) for g in groups.values()]
        print(f,phase,'count',len(a),'median',median(a),'position range',min(b),max(b),'slow',sum(x>9.5 for x in a))
        if f=='original.log':old[phase]=groups
        else:print('phase',phase,'faster placements',sum(median(groups[g])<median(old[phase][g]) for g in groups))
