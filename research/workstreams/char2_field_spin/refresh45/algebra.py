"""Exact small checks for the byte-field factorizations. No random fixtures."""
from itertools import product
if not __debug__: raise RuntimeError("Keep assertions enabled")

def aes(a,b):
    t=0
    while b:
        if b&1: t^=a
        a=(a<<1)^(0x11b if a>=128 else 0)
        b>>=1
    return t

E=range(256)
M=[[aes(a,b) for b in E] for a in E]
def scale(a,x):
    return sum(M[a][(x>>(8*i))&255]<<(8*i) for i in range(4))

# t^4 = t^2 + 6t + 1
def mul(x,y):
    w=0
    for i in range(4):
        w^=scale(y&255,x)
        x=((x<<8)&0xffffffff)^scale(x>>24,0x010601)
        y>>=8
    return w

def power(x,k):
    ans=1
    while k:
        if k&1:ans=mul(ans,x)
        k>>=1
        x=mul(x,x)
    return ans

def inv(x):
    assert x in E and x
    return power(x,254)

def test_packing():
    t=256
    # Frobenius^2(t)-t is a nonzero constant, hence no linear or quadratic factor.
    delta=power(t,65536)^t
    assert 0<delta<256 and power(t,1<<32)==t
    P=[1,t,t*t,t*t*t]
    U=[scale(inv(6),v) for v in [0x01000106,0x10001,t,1]]
    def trace(x):
        ans=0
        for i in range(4):
            ans^=x
            x=power(x,256)
        assert ans==M[6][x>>24]
        return ans
    assert all(trace(mul(p,u))==(i==j) for i,p in enumerate(P) for j,u in enumerate(U))
    def apply(x,B):
        y=0
        for i,b in enumerate(B):
            y^=scale((x>>(8*i))&255,b)
        return y
    for src,dst,n in [(P,U,7),(U,P,9)]:
        # Product table determines the prepared bytes and the shuffle masks.
        table=[mul(i,j) for i in src for j in src]
        unique=list(dict.fromkeys(table))
        assert len(unique)<=n
        index=[[unique.index(table[i*4+(i+r)%4]) for i in range(4)] for r in range(4)]
        for a in P:
            data=[trace(mul(a,x)) for x in unique]
            for x in P:
                y=0
                for r,i in product(range(4),repeat=2):
                    y^=M[data[index[r][i]]][(x>>(8*((i+r)%4)))&255]<<(8*i)
                assert apply(y,dst)==mul(a,apply(x,src))
        print('packed bytes',len(unique),'rotation masks',index)
    print('quartic Frobenius difference',hex(delta),'dual pairing and both products pass')

def test_outer():
    # GF(2^16) roots of y^2+y=a for a in E. Take w^2+w=0x20.
    base={M[x][x]^x:x for x in E}
    assert len(base)==128 and 0x20 not in base
    assert set(base)|{a^0x20 for a in base}==set(E)
    def L(x):
        y=M[x][x]
        return M[y][y]^M[0x7f][y]^M[0x6c][x]
    assert set(map(L,E))==set(range(64))
    u,v=0x24,0x93
    assert {x for x in E if not L(x)}=={0,u,v,u^v}
    assert M[inv(u)][v]==0xfb
    def basis(t):
        x=M[t][inv(u)]
        w=M[M[t][t]^M[u][t]][inv(M[v][v]^M[u][v])]
        return [1,x,w,M[x][w]]
    for t in E:
        for i in range(4):
            p,q,r,s=[int(j==i) for j in range(4)]
            _,x,w,_=basis(t)
            a,b=p^M[w][r],q^M[w][s]
            lo=a^M[x][b]
            hi=a^r^M[x^0xfb][b^s]
            assert [lo,lo^b,hi,hi^b^s]==[basis(t^e)[i] for e in (0,u,v,u^v)]
    print('512 outer nodes, 64 quotient nodes, fixed butterflies pass')

def test_inner():
    for n in (4,8):
        # Systematic Lagrange evaluation at nodes 0,...,n-1.
        rows=[]
        for x in range(n):
            row=[]
            for i in range(n//2):
                p=1
                for j in range(n//2):
                    if i!=j:p=M[p][M[x^j][inv(i^j)]]
                row.append(p)
            rows.append(row)
        if n==4:assert rows==[[1,0],[0,1],[3,2],[2,3]]
        for i,j in product(range(n//2),repeat=2):
            a=0
            for r in rows:a^=M[r[i]][r[j]]
            assert a==0
        print('RS length',n,'Gram zero')

if __name__=='__main__':
    test_outer()
    test_inner()
    test_packing()
