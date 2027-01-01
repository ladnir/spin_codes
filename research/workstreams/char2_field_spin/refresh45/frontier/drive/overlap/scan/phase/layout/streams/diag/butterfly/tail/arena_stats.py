from analyze import *
for path in sys.argv[1:]:
    a=list(read(path+'/log'))
    for i in range(3):
        u=[x for x in a if x['i']%3==i]
        print(i,report([x for x in u if x['g']==9]))
        b=sorted([x for x in u if x['g']==0],key=lambda x:x['ms'])
        print('all',fmt(b,'Pcy Scy Px Pz Sy Sz'),'slow',fmt(b[len(b)*9//10:],'Pcy Scy Px Pz Sy Sz'))
        print('block p95',*(fmt([x for x in u if x['g']==9 and x['i']==j],'ms',p)
                               for j in sorted({x['i'] for x in u})))
