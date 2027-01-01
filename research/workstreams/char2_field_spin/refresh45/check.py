"""Directed whole-code check. No floating-point tests of the distance bound."""
from math import comb
import sys
import flint
from flint import arb as A, arb_poly as Poly, ctx
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

q=2**32
N=2**21
D=N*45//100
O=512
R=N//O
L=int(sys.argv[1]) if __name__=="__main__" and len(sys.argv)>1 else 8
assert L in (4,8)
h,m=L//2,128//L
width,state=L*m,h*m
assert R%width==0 and N==R*O
def square(v):
    a,b,c,d=v
    s=a+d
    bc=b*c
    return a*a+bc,b*s,c*s,d*d+bc

def mpow(v,n):
    assert n>0 and n&(n-1)==0
    for _ in range(n.bit_length()-1):
        v=square(v)
    return v

def matrix(z,alpha):
    t=z+(1-z)/q
    rows=[[] for _ in range(4)]
    def flat(l):
        return sum(comb(l,i)*z**(l-i)*(1-z)**i/q**min(h,i) for i in range(l+1))
    for l in range(L+1):
        k=sum(comb(l,i)*z**(l-i)*(1-z)**i/q**(i+min(h,l-i)) for i in range(l+1))
        T=t**l
        j=T.min(k+z**max(0,L-h+1-l))
        for row,item in zip(rows,(k,T,j,T*flat(L-l))):
            assert item>0
            row.append(comb(L,l)*item**alpha)
    a,b,c,d=(Poly(row)**m for row in rows)
    # Offdiagonal impossible with empty mask
    b[0]=0
    c[0]=0
    den=q**state-1
    return a,b*(A(den)/(q-1)**state)**alpha,c*(1/A(den))**alpha,d*(A(q**state)/(q-1)**state)**alpha

def bound(ell,alpha,lo,hi):
    assert 0<alpha<=1 and ell>0 and 1<=lo<=hi<=R
    z=A(2)**(-ell)
    mat=mpow(matrix(z,alpha),R//width)
    assert all(len(p)==R+1 for p in mat)
    beta=(A(q)**O/(q-1)**(O//2))**alpha
    price=(1/(A(q-1)*z**D))**alpha
    pref=price*beta**lo
    count=comb(R,lo)
    for r in range(lo,hi+1):
        region=tuple(x[r]/count for x in mat)
        vals=mpow(region,O)
        ans=pref*count*(vals[0]+vals[1])
        assert ans>0 and ans.is_finite()
        yield r,ans
        pref*=beta
        count=count*(R-r)//(r+1)

def dense(r):
    z=A(D)/((N-D)*(q-1))
    return (1+(q-1)*z)**N/z**D/(q-1)**(r*(O//2)+1)

def bits(x): return float(x.log()/A(2).log())
def hints():
    r=1
    while r<3950:
        yield r
        r+=max(1,r//(50 if L==4 and 420<=r<=1450 else 14))
    yield 3950

def verify(prec):
    ctx.prec=prec
    print('flint',flint.__version__,'precision',prec,'N',N,'O',O,'inner',L,h,m,'distance >',D)
    # The last classes are also covered by some regional witnesses.
    tail=3950
    upper=[A(1)]*tail
    n=0
    for r in hints():
        ell=A(r)/128
        alpha=min(A(1)/2,max(A(8)/r,A(17)/1000,A(r+400)/100000))
        n+=1
        if L==4:
            alpha=min(A(23)/100,max(A(8)/r,A(157)/10000,A(r+400)/100000))
            if 500<=r<=1200:ell=ell*127/128
        for i,w in bound(ell,alpha,max(1,r-r//10-1),min(tail-1,r+r//10+1)):
            if w<upper[i]: upper[i]=w
    total=dense(tail)
    print('witnesses',n,'tail',tail,'log2 dense',bits(total))
    missing=[i for i in range(1,tail) if not upper[i]*2**140<1]
    print('missing at -140',len(missing),missing[:12],missing[-12:])
    print('largest log2 by range')
    for a,b in [(1,1),(2,31),(32,255),(256,1023),(1024,2047),(2048,tail-1)]:
        worst=max(range(a,b+1),key=lambda i:bits(upper[i]))
        print(a,b,worst,round(bits(upper[worst]),4))
    total+=sum(upper[1:])
    print('union',total.str(12),'log2',bits(total))
    target={8:390,4:169}[L]
    if not total*2**target<1:
        raise RuntimeError('Bound did not close')
    print('PASS < 2^-'+str(target))

if __name__=='__main__': verify(int(sys.argv[2]) if len(sys.argv)>2 else 160)
