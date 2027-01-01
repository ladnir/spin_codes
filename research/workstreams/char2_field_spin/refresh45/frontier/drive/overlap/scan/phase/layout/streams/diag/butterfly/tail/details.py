from analyze import *
from pathlib import Path
from statistics import correlation

for run in (1,7,10,11,13,14,15):
    a=list(read(f's{run}/log'))
    b=sorted([x for x in a if x['g']<6],key=lambda x:x['ms'])
    print(run,report([x for x in a if x['g']==9]))
    for lo,hi in [(0,50),(93,97),(95,100)]:
        c=b[len(b)*lo//100:len(b)*hi//100]
        print(lo,hi,len(c),sum(x['cs']>0 for x in c),fmt(c,'P S res Pcy Scy',mean))
    for g in ([0,1,2] if run>=13 else [0]):
        t=[x for x in b if x['g']==g]
        for c in (t[:len(t)//2],t[9*len(t)//10:]):
            print(g,len(c),fmt(c,'Pcy Scy Px Py Pz Sy Sz'))
        if g==0:
            print('corr storeq/Pcy loadq/Scy',*(round(correlation(*cols(t,k)),3) for k in ['Px Pcy','Sy Scy']))
    if run>=13:
        for i in range(8):
            u=[x for x in a if x['i']==i]
            print(i,u[0]['seed'],fmt([x for x in u if x['g']==9],'ms',p),
                  fmt([x for x in u if x['g']==0],'Pcy Scy Px Pz Sy Sz'))
for mode in '01':
    both=[]
    for f in ('c1/log','repeat.log','unseen.log'):
        a=[l.split() for l in Path(f).read_text().splitlines() if l.startswith('ms ')]
        both.extend(r for r in a if r[2]==mode)
    for v in '01':
        print('pool',mode,v,report([dict(ms=float(r[6])) for r in both if r[5]==v]))
