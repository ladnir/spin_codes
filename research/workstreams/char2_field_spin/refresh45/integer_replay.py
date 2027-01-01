"""Independent arithmetic for the half-rate scan. Positive upper bounds only."""
from decimal import Decimal as Dec, ROUND_CEILING, getcontext
from fractions import Fraction as F
from math import comb, isqrt
import sys
from flint import fmpz_poly as P

Q=1<<32
G=4096
N=512*G
D=9*N//20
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
    m=128//L
    assert m*h==64 and m*L==128
    # Any positive integer tilt works. For each degree it cancels in the result.
    adj=round(256*2**(16*k/S)) if center>=300 else 256
    u,v=center*adj,256*(G-center)
    rows=[[] for i in range(4)]
    live=Q**64-1
    prec=240+divup(2048*k,S)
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
    factors=[1,F(live,(Q-1)**64),F(1,live),F(Q**64,(Q-1)**64)]
    mat=[p*power(f,k,unit) for p,f in zip(polys,factors)]
    denom=U**m*unit
    exponent=0
    for step in range(6):
        # Drop a common power of two, rounding each coefficient upward.
        shift=max(0,max(a.height_bits() for a in mat)-prec)
        if shift:
            mat=[P([((int(v)-1)>>shift)+1 for v in a.coeffs()]) for a in mat]
        exponent=exponent*2+shift
        if step==5:break
        a,b,c,e=mat
        prod=lambda x,y:x.mul_low(y,stop+1)
        mix=prod(b,c)
        mat=prod(a,a)+mix,prod(a,b)+prod(b,e),prod(c,a)+prod(e,c),prod(e,e)+mix
    return mat,ipow(Dec(2),exponent)*ipow(Dec(1)/denom,32),u,v

def ipow(x,k):
    result=Dec(1)
    while k:
        if k&1:result*=x
        x=x*x
        k>>=1
    return result

def run(center,start,stop,L,h):
    # Independent dyadics. z approximates the suggested value from above.
    z=F(power(F(1,2**center),S//128),U)
    k=min(S//2,max(8*S//center,17*S//1000,(center+400)*S//100000))
    if L==4:
        k=min(23*S//100,max(8*S//center,157*S//10000,(center+400)*S//100000))
        if 500<=center<=1200:
            z=F(power(F(1,2**center),127*S//16384),U)
    mat,scale,u,v=region(center,stop,z,k,L,h)
    choose=comb(G,start)
    price=ipow(Dec(power(1/z,k))/U,D)*Dec(power(F(1,Q-1),k))/U
    beta=Dec(power(F(Q**512,(Q-1)**256),k))/U
    pref=price*ipow(beta,start)
    ratio=scale/choose*ipow(Dec(1)/u,start)*ipow(Dec(1)/v,G-start)
    for r in range(start,stop+1):
        a,b,c,e=(ratio*int(p[r]) for p in mat)
        assert min(a,b,c,e)>0
        for _ in range(9):
            a,b,c,e=a*a+b*c,a*b+b*e,c*a+e*c,c*b+e*e
        yield r,(a+b)*choose*pref
        pref*=beta
        if r<stop:
            ratio=ratio*v*(r+1)/(u*(G-r))
            choose=choose*(G-r)//(r+1)

def replay(L):
    # Each support of weight <=D has at most Q^D assignments.
    cut=3950
    tail=ipow(Dec(2),N+32*D)*ipow(Dec(1)/(Q-1),256*cut+1)
    upper=[Dec(1)]*cut
    center=1
    while True:
        lo=max(1,center-center//13-1)
        hi=min(cut-1,center+center//13+1)
        for r,p in run(center,lo,hi,L,L//2):
            upper[r]=min(upper[r],p)
        if center==cut:break
        center=min(cut,center+max(1,center//(48 if L==4 and 450<=center<=1400 else 16)))
    total=sum(upper[1:],tail)
    print("L",L,"worst",sorted(range(1,cut),key=upper.__getitem__,reverse=True)[:5])
    print("union",total,"log2 display",float(total.ln()/Dec(2).ln()))
    target={8:390,4:169}[L]
    if total*2**target>=1:raise RuntimeError("insufficient margin")
    print("PASS < 2^-"+str(target))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Keep assertions enabled")
    replay(int(sys.argv[1]) if len(sys.argv)>1 else 8)
