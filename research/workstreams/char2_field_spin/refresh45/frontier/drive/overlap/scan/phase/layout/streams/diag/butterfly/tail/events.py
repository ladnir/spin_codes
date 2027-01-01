from analyze import *
a=list(read(sys.argv[1]))
for g in range(6):
 b=[x for x in a if x['g']==g]
 if b:
    print(g,fmt(b,'P0cy P1cy P0x P1x P0y P1y P0z P1z S0cy S1cy S0x S1x S0y S1y S0z S1z'))
for x in a:
 if x['g']<6:
    for k in ['P','S']:x[k+'wall']=x[k]-x[k+'cy']*1048.576/4.5
b=sorted([x for x in a if x['g']<6],key=lambda x:x['ms'])
for c in [b[:len(b)//2],b[int(len(b)*.93):int(len(b)*.97)],b[int(len(b)*.95):]]:
 print(len(c),sum(x['cs']>0 for x in c),fmt(c,'P S Pcy Scy Pwall Swall',mean))
for sw in [0,1]:
 c=[x for x in b if bool(x['cs'])==bool(sw)]
 if c:print(sw,report(c))
