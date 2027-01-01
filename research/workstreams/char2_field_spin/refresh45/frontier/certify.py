"""Independent arithmetic for the half-rate scan. Positive upper bounds only."""
from decimal import Decimal as Dec, ROUND_CEILING, getcontext
from fractions import Fraction as F
from math import comb, isqrt
import sys
from flint import fmpz_poly as P

Q=1<<16
N=1<<21
O,W,bp=map(int,sys.argv[1:4])
assert O in (256,512) and W in (64,128) and 0<bp<5000
G=N//O
D=bp*N//10000
H=W//2
B=20
S=1<<B
U=1<<144
getcontext().prec=50
getcontext().rounding=ROUND_CEILING
getcontext().Emax=10**8
getcontext().Emin=-10**8

def divup(n,d): return (n+d-1)//d

def power(v,k,unit=U):
    """Upper bound for unit * v^(k/2^B) via ceiling square roots."""
    n,d=v.numerator,v.denominator
    assert 0<k<=S and n>0
    scale=max(unit,1<<max(0,d.bit_length()-n.bit_length()+90))
    x=divup(n*scale,d)
    if k==S: return divup(x*unit,scale)
    y=scale
    for bit in range(B):
        y=1+isqrt(y*(x if k&(1<<bit) else scale)-1)
    return divup(y*unit,scale)

def moment(n,k,z):
    """MDS exact support distribution via inclusion-exclusion."""
    total=0
    weight=0
    for w in range(n+1):
        v=comb(n,w)*sum((-1)**i*comb(w,i)*Q**max(0,k-n+w-i) for i in range(w+1))
        assert v>=0
        total+=v
        weight+=v*z**w
    assert total==Q**k
    return weight/total

def region(center,stop,z,k,L,h):
    m=W//L
    assert m*h==H and m*L==W
    # Any positive integer tilt works. For each degree it cancels in the result.
    adj=round(256*2**(8*k/S)) if center*4096>=300*G else 256
    u,v=center*adj,max(1,256*(G-center))
    rows=[[] for i in range(4)]
    live=Q**H-1
    prec=240+divup(16*H*k,S)
    unit=1<<prec
    for j in range(L+1):
        rank=min(h,j)
        a=moment(j,j-rank,z)/Q**rank
        b=(z+(1-z)/Q)**j
        c=min(b,a+z**max(L-h+1-j,0))
        e=b*moment(L-j,min(h,L-j),z)
        for row,value in zip(rows,[a,b,c,e]):
            row.append(power(value,k)*comb(L,j)*u**j*v**(L-j))
    polys=[P(row).pow_trunc(m,stop+1) for row in rows]
    polys[1][0]=polys[2][0]=0
    factors=[1,F(live,(Q-1)**H),F(1,live),F(Q**H,(Q-1)**H)]
    mat=[p*power(f,k,unit) for p,f in zip(polys,factors)]
    denom=U**m*unit
    exponent=0
    for step in range((G//W).bit_length()):
        # Drop a common power of two, rounding each coefficient upward.
        shift=max(0,max(a.height_bits() for a in mat)-prec)
        if shift:
            mat=[P([((int(v)-1)>>shift)+1 for v in a.coeffs()]) for a in mat]
        exponent=exponent*2+shift
        if (1<<step)==G//W:break
        a,b,c,e=mat
        prod=lambda x,y:x.mul_low(y,stop+1)
        mix=prod(b,c)
        mat=prod(a,a)+mix,prod(a,b)+prod(b,e),prod(c,a)+prod(e,c),prod(e,e)+mix
    return mat,ipow(Dec(2),exponent)*ipow(Dec(1)/denom,G//W),u,v

def ipow(x,k):
    result=Dec(1)
    while k:
        if k&1:result*=x
        x=x*x
        k>>=1
    return result

def run(center,start,stop):
    t=center*4096/G
    z=F(power(F(1,2**center),16*S//G),U)
    k=int(S*min(.48,max(16/t,.032,(t+400)/50000)))
    if W==64:k=int(S*min(.48,max(14/t,.04,(t+400)/40000)))
    if O==256:k=min(k, max(int(.6*S) if t<3 else 0,int(S*max(12/t,.031,(t+400)/50000))))
    if O==256 and t<3:k=int(.64*S)
    if 450<=t<=1400:
        z=F(power(F(1,2**center),16*S//G*127//128),U)
    if (O,W)==(256,64):
        k=int(S*min(.64,max(.043,4.2/t+.024,.026+t/40000)))
        if 50<t<1500:
            z=F(power(F(1,2**center),16*S//G*(261 if t<500 else 259)//256),U)
    if t>=3970:z=F(7,9*(Q-1))
    assert 0<z<1
    mat,scale,u,v=region(center,stop,z,k,4,2)
    choose=comb(G,start)
    price=ipow(Dec(power(1/z,k))/U,D)*Dec(power(F(1,Q-1),k))/U
    beta=Dec(power(F(Q**O,(Q-1)**(O//2)),k))/U
    pref=price*ipow(beta,start)
    ratio=scale/choose*ipow(Dec(1)/u,start)*ipow(Dec(1)/v,G-start)
    for r in range(start,stop+1):
        a,b,c,e=(ratio*int(p[r]) for p in mat)
        assert min(a,b,c,e)>0
        for _ in range(O.bit_length()-1):
            a,b,c,e=a*a+b*c,a*b+b*e,c*a+e*c,c*b+e*e
        yield r,(a+b)*choose*pref, k/S
        pref*=beta
        if r<stop:
            ratio=ratio*v*(r+1)/(u*(G-r))
            choose=choose*(G-r)//(r+1)


def lg(v):return float(v.ln()/Dec(2).ln())

def replay():
    upper=[Dec(1)]*(G+1)
    center=1
    while True:
        lo=max(1,center-center//16-1)
        hi=min(G,center+center//16+1)
        for r,p,k in run(center,lo,hi):
            upper[r]=min(upper[r],p)
        if center==G:break
        t=center*4096/G
        grid=48 if 350<=t<=1600 else 18
        if (O,W)==(256,64) and 190<=t<=550:grid=144
        center=min(G,center+max(1,center//grid))
    total=sum(upper[1:],Dec(0))
    print("O W bp D",O,W,bp,D,"union",total,"log2 display",lg(total))
    print("worst",[(r,round(lg(upper[r]),2)) for r in sorted(range(1,G+1),key=upper.__getitem__,reverse=True)[:5]])
    if total*2**128>=1:raise RuntimeError("insufficient margin")
    print("PASS < 2^-128")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Keep assertions enabled")
    if len(sys.argv)>4:
        for r in (1,2,5,15,25,40,100,200,350,550,750,950,1150,1400,1700,2200,2600,3100,3600,4000):
            r=r*G//4096 if r>5 else r
            _,p,k=next(run(r,r,r))
            print(r,round(lg(p)),round(bp-10000*(128+lg(p))/(k*16*r/G*N),1))
    else:replay()
