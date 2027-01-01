from statistics import median as m,mean
import sys,math
def p(a,q=95):
    return sorted(a)[math.ceil(q*len(a)/100)-1]
def read(f):
    for line in open(f):
        x=list(map(int,line.split()))
        i,seed,g,r,elapsed,cs,pf=x[:7]
        d=dict(i=i,seed=seed,g=g,r=r,ms=elapsed/1e6,cs=cs,pf=pf)
        if g!=9:
            for j,k in enumerate(('P0','S0','P1','S1')):
                d[k]=x[7+5*j]/1000
                for v in range(4):d[k+['cy','x','y','z'][v]]=x[8+5*j+v]/1048576
            for s in ('P','S'):
                for v in ('','cy','x','y','z'):d[s+v]=d[s+'0'+v]+d[s+'1'+v] if v else sum(x[7+5*j]/1000 for j in ([0,2] if s=='P' else [1,3]))
            d['res']=elapsed/1000-d['P']-d['S']
        yield d
def cols(a,keys):
    return [[x[k] for x in a] for k in keys.split()]
def fmt(a,keys,fn=m):
    return ' '.join('%.4f'%fn(col) for col in cols(a,keys))
def report(a):
    v=cols(a,'ms')[0]
    return f'{len(v)} {m(v):.4f} {p(v):.4f} {p(v,99):.4f} {max(v):.4f} <3.4 {sum(x<3.4 for x in v)}'
def detail(a):
    print('wall',report(a),'switches',sum(d['cs'] for d in a),'faults',sum(d['pf'] for d in a))
    b=sorted(a,key=lambda x:x['ms'])
    print('medians ms P S res Pcy Scy P0us S0us P1us S1us')
    for lo,hi in [(0,50),(90,95),(95,100)]:
        c=b[int(len(b)*lo/100):int(len(b)*hi/100)]
        print(lo,hi,fmt(c,'ms P S res Pcy Scy P0 S0 P1 S1'))
    c=b[int(.95*len(b)):]
    print('means upper 5% minus bottom 50% us',*[round(mean(x)-mean(y),2) for x,y in zip(cols(c,'P S res'),cols(b[:len(b)//2],'P S res'))])
if __name__=='__main__':
    a=list(read(sys.argv[1]))
    for i in sorted(set(x['i'] for x in a)):
        b=[x for x in a if x['i']==i]
        c=[x for x in b if x['g']<6]
        print(i,b[0]['seed'],report([x for x in b if x['g']==9]),'phase',fmt(c,'P S Pcy Scy res'))
    print('raw',report([x for x in a if x['g']==9]))
    b=[x for x in a if x['g']<6]
    detail(b)
    for g in range(6):
        c=sorted([x for x in b if x['g']==g],key=lambda x:x['ms'])
        if not c:continue
        for k in (0,90):
            print(g,k,fmt(c[:len(c)//2] if not k else c[int(.9*len(c)):],'ms Pcy Scy Px Py Pz Sx Sy Sz'))
    for r in range(3):
        c=[x for x in a if x['g']==7 and x['r']%8==r]
        if c:print('shock',r,fmt(c,'ms Pcy Scy Px Py Pz Sx Sy Sz'))
