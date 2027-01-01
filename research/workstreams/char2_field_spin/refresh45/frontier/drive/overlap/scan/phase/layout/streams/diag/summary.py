from pathlib import Path
from statistics import median


for f in ('c2/log','repeat.log','unseen.log'):
    rows=[l.split() for l in Path(f).read_text().splitlines() if l.startswith('ms ')]
    for m in '01':
        a=sorted(float(r[6]) for r in rows if r[2]==m and r[5]=='1')
        parent=sorted(float(r[6]) for r in rows if r[2]==m and r[5]=='0')
        print(f,m,'control median',round(median(parent),5),'control p95',parent[(len(a)*95+99)//100-1],'min',min(a),'count',len(a),'median',round(median(a),5),'p95',a[(len(a)*95+99)//100-1],
              'max',max(a),'below 3.4',sum(x<3.4 for x in a),'below 3.5',sum(x<3.5 for x in a))
