from pathlib import Path
from statistics import median
from collections import defaultdict
def scan(f):
    g=defaultdict(list)
    ev=defaultdict(list)
    for line in Path(f+'.log').read_text().splitlines():
        r=line.split()
        if r[0]=='pmc' and r[3]=='1':
            g[r[1]].append(float(r[5]))
            for k,x in zip(r[6::2],r[7::2]):ev[k].append(float(x))
    assert len(g)==16 and all(len(x)==32 for x in g.values())
    return {k:median(x) for k,x in g.items()},[round(median(ev[e]),4) for e in ('fpreg','fpsched','loadq')]
allpos={}
for r in Path('labels').read_text().splitlines():
    name=r.split()[0]
    p,e=scan(name)
    allpos[name]=p
    a=list(p.values())
    print(name,'min/median/max',*[round(x,4) for x in (min(a),median(a),max(a))],'fpreg fpsched loadq',*e)
for x,y in [('orig','control'),('orig','narrow'),('orig','fused'),('orig','fast'),('orig','lighter'),('control','fused'),('fused','fast'),('lighter','fast')]:
    d=[t-allpos[y][i] for i,t in allpos[x].items()]
    print(x,'to',y,'wins',sum(x>0 for x in d),'median saved',round(median(d),5))
