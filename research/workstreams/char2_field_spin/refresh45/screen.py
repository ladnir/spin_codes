"""Float proposal search on factored packet bounds. No certificates."""
import sys
from math import comb, log2
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
N=1<<21

def logpow(M,exp):
    a,b,c,d=M
    while exp>1:
        s=np.logaddexp2(a,d)
        a,b,c,d=np.logaddexp2(2*a,b+c),b+s,c+s,np.logaddexp2(2*d,b+c)
        exp//=2
    return np.logaddexp2(a,b)

def rows(bits,length,h):
    q=float(2**bits)
    j=np.arange(length+1,dtype=float)
    c=j[:,None]
    count=np.array([[comb(i,k) for i in range(length+1)] for k in range(length+1)])
    quiet=count*q**(-c-np.minimum(h,j-c))
    flat=count*q**(-np.minimum(h,c))
    def block(ell):
        z=2**(-ell)
        p=z**np.maximum(0,j-c)*(1-z)**c
        t=(z+(1-z)/q)**j
        k=(p*quiet).sum(axis=0)
        f=(p*flat).sum(axis=0)[::-1]*t
        ret=np.minimum(t,k+z**np.maximum(0,length-h+1-j))
        return np.log2(np.stack([k,t,ret,f]))
    return block

def screen(r,outer=512,bits=32,L=8,h=4,m=16,delta=.45,regional=False,init=None):
    R=N//outer
    width=m*L
    state=m*h
    assert 0<r<R and width&(width-1)==0 and R%width==0
    b=rows(bits,L,h)
    groups=log2(comb(R,r))
    binlog=np.array([log2(comb(L,i)) for i in range(L+1)])
    j=np.arange(L+1)
    cost=outer*r*(bits-.5*log2(2**bits-1))-log2(2**bits-1)
    def obj(v):
        ell,alpha,x=v
        if not (0<ell<50 and .0005<alpha<=1):return 1e20
        p=groups+alpha*(cost+ell*int(delta*N))
        coeff=binlog+b(ell)*alpha+j*x
        if regional==2:
            return exact_region(coeff,p,x,alpha)
        if regional:
            if abs(x-log2(r/(R-r)))>3 or state*bits*alpha>750:return 1e20
            polys=[]
            for line in coeff:
                w=np.exp2(line)
                k=w
                for _ in range(m-1):k=np.convolve(k,w)
                polys.append(k)
            a,bb,c,d=polys
            bb[0]=c[0]=0
            c*=2**(-alpha*bits*state)
            conv=lambda x,y:np.convolve(x,y)[:r+1]
            scale=0
            for _ in range((R//width).bit_length()-1):
                bc=conv(bb,c)
                a,bb,c,d=conv(a,a)+bc,conv(bb,a+d),conv(c,a+d),conv(d,d)+bc
                peak=max(map(max,(a,bb,c,d)))
                a,bb,c,d=(y/peak for y in (a,bb,c,d))
                scale=scale*2+log2(peak)
            with np.errstate(divide='ignore'):
                vals=np.log2([a[r],bb[r],c[r],d[r]])+scale
            if not np.isfinite(vals).all():return 1e20
            return p+logpow(vals,outer)-outer*(groups+r*x)
        vals=logsumexp(coeff*np.log(2),axis=1)/np.log(2)*m
        for i in (1,2):
            if vals[i]<60:vals[i]=log2(max(1.e-260,np.expm1(vals[i]*np.log(2))))
        vals[2]-=alpha*bits*state
        return p+logpow(vals,N//width)-outer*(groups+r*x)
    def exact_region(coeff,p,x,alpha):
        # Tilted FFT screening only, tested against direct convolution for proposals
        if abs(x-log2(r/(R-r)))>3 or state*bits*alpha>700:return 1e20
        u,v,w,y=np.fft.rfft(np.exp2(coeff),n=R+2)**m
        peak=max(u[0].real,v[0].real,w[0].real,y[0].real)
        a,bb,c,d=u/peak,(v-1)/peak,((w-1)/peak)*2**(-alpha*bits*state),y/peak
        scale=log2(peak)
        for _ in range((R//width).bit_length()-1):
            bc=bb*c
            a,bb,c,d=a*a+bc,bb*(a+d),c*(a+d),d*d+bc
            peak=max(u[0].real for u in (a,bb,c,d))
            a,bb,c,d=(y/peak for y in (a,bb,c,d))
            scale=scale*2+log2(peak)
        dist=np.fft.irfft([a,bb,c,d])
        peak=np.max(dist,axis=1)
        if not (dist[:,r]>1.e-9*peak).all():return 1e20
        vals=np.log2(dist[:,r])+scale
        return p+logpow(vals,outer)-outer*(groups+r*x)
    best=None
    for ell,alpha,x in (init or [(bits*r/R*i,a,log2(r/(R-r))+a*bits*.6) for i,a in ((1,.035),(1.03,.061),(.9,.01))]):
        iv=np.array([ell,alpha,x])
        if regional==2:
            aa=min(.24,max(8/r,.016, .046*r/R))
            iv=np.array([bits*r/R,aa,log2(r/(R-r))+aa*bits*(.5 if r>160 else 0.05)])
        ell,alpha,x=iv
        sim=np.vstack((iv,iv+np.diag([.2*ell,.2*alpha,.2])))
        fit=minimize(obj,iv,method='Nelder-Mead',options=dict(initial_simplex=sim,maxiter=107))
        if best is None or fit.fun<best.fun:best=fit
        if regional==2:break
    if not np.isfinite(best.fun) or best.fun>=1e19:
        print(r,"no stable FLOAT proposal")
        return None
    print(r,'%.2f'%best.fun,*('%.8g'%v for v in best.x),flush=True)
    return best.x

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts',type=int,nargs='+')
    parser.add_argument('--old-geometry',action='store_true',help='256 regions, 16 state and 64 outputs, still using the full-field comparison')
    parser.add_argument('--length',type=int,choices=[4,8],default=4)
    parser.add_argument('--mode',choices=['global','direct','fft'],default='fft')
    args=parser.parse_args()
    mode=['global','direct','fft'].index(args.mode)
    print("FLOAT only: active count, log2 estimate, -log2 z, alpha, log2 tilt")
    for r in args.counts:
        if args.old_geometry:
            screen(r,outer=256,L=16,h=4,m=4,regional=mode)
        else:
            screen(r,L=args.length,h=args.length//2,m=128//args.length,regional=mode)
