from analyze import *
path=sys.argv[1]
a=list(read(path+'/log'))
names=open(path+'/args').read().split()
names=names[names.index('ref'):]
print('label median_p95 P0 P1 scan P0e P1e P0y P1y P0z P1z')
for i,name in enumerate(names):
 b=[x for x in a if x['i']==i]
 print(name,fmt(b,'ms'),fmt(b,'ms',p),fmt(b,'P0cy P1cy Scy P0x P1x P0y P1y P0z P1z'))
