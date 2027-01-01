"""Exhaustive GF(8) check of the packet inequalities. One RS[4,2] block."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import comb

if not __debug__:raise RuntimeError('Keep assertions enabled')
q=8
E=range(q)
nonzero=range(1,q)
vectors=list(product(E,repeat=2))

def times(a,b):
    s=0
    for i in range(3):
        if b>>i&1:s^=a
        a=(a<<1)^(11 if a>=4 else 0)
    return s

def mix(a,b,c):
    t=times(c,a^b)
    return a^t,b^t

def emit(a,b):
    return a,b,*mix(a,b,2)

def refresh(y,c):
    a,b=y
    out=Counter()
    for u,v in product(nonzero,repeat=2):
        w,x=mix(times(a,u),times(b,v),c)
        for i,j in product(nonzero,repeat=2):
            out[times(w,i),times(x,j)]+=1
    return out

def changed(y,x):
    a,b=mix(x[2],x[3],2)
    return y[0]^x[0]^a,y[1]^x[1]^b

def test():
    cap=(q-1)**2
    for y in vectors[1:]:
        hist=refresh(y,3)
        assert sum(hist.values())==(q-1)**4 and not hist[0,0]
        assert max(hist.values())<=cap
    # Deliberately replace H by identity to ensure the test detects the loss.
    assert max(refresh((0,1),0).values())>cap
    words=[emit(*y) for y in vectors]
    for mask in range(16):
        l=mask.bit_count()
        counts=[Counter() for _ in range(4)]
        for x in product(*(E if mask>>i&1 else [0] for i in range(4))):
            for y,w in zip(vectors,words):
                nxt=changed(y,x)
                weight=sum(u!=v for u,v in zip(x,w))
                counts[2*int(y!=(0,0))+int(nxt!=(0,0))][weight]+=1
        for z in [F(1,4),F(3,4)]:
            t=z+(1-z)/q
            f=lambda n:sum(comb(n,i)*z**(n-i)*(1-z)**i/q**min(i,2) for i in range(n+1))
            k=sum(comb(l,i)*z**(l-i)*(1-z)**i/q**(i+min(l-i,2)) for i in range(l+1))
            j=min(t**l,k+z**max(0,3-l))
            a,b,c,d=(sum(z**i*v for i,v in hist.items())/q**l for hist in counts)
            assert a==k and a+b==t**l and c<=j
            assert a+b+c+d==q**2*t**l*f(4-l)
            if not l:assert b==c==0
    print('PASS GF(8), 63 refresh inputs, identity negative control, 16 masks, 2 marks')
if __name__=='__main__': test()
