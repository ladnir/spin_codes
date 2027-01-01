"""Independent interval replay for the two 512-region candidates.
Adapted from ../audit/rs4.py. Closed enumerators and untruncated Arb polynomials.
"""
import sys
from fractions import Fraction
from math import comb

from flint import arb, arb_mat, arb_poly, ctx


Q = 1 << 16
R = 4096
N = 512 * R
W = int(sys.argv[1])
H = W//2
M = W//4
P = R//W
D = N*{128:4380,64:4310}[W]//10000


def marks(z):
    # A nonzero affine polynomial vanishes at exactly one field point.
    # The shortened dimension-one code has full support.
    t = (1 + (Q - 1) * z) / Q
    full = (1 + (Q - 1) * (4 * z**3 + (Q - 3) * z**4)) / Q**2
    three = (1 + (Q - 1) * (3 * z**2 + (Q - 2) * z**3)) / Q**2
    quiet = [arb(1), arb(1)/Q, arb(1)/Q**2,
             (1 + (Q - 1)*z**3)/Q**3, full/Q**2]
    any_out = [t**j for j in range(5)]
    back = [arb(1), t.min(arb(1)/Q + z**2), (t**2).min(arb(1)/Q**2 + z),
            t**3, t**4]
    live = [full, t*three, t**4, t**4, t**4]
    return quiet, any_out, back, live


def packet(z, alpha):
    denom = Q**H - 1
    factors = [arb(1), arb(denom)/(Q-1)**H, arb(1)/denom, (arb(Q)/(Q-1))**H]
    entries = []
    for i, values in enumerate(marks(z)):
        block = arb_poly([c * x**alpha for c, x in zip([1, 4, 6, 4, 1], values)])
        p = block**M * (factors[i]**alpha)
        if i in (1, 2):
            p[0] = 0
        entries.append(p)
    return entries[:2], entries[2:]


def region(z, alpha):
    mat = packet(z, alpha)
    for _ in range(P.bit_length()-1):
        mat = [[sum(a*b for a, b in zip(row, col)) for col in zip(*mat)] for row in mat]
    return mat


def singleton(z, alpha):
    # One occupied packet is uniform over the P possible slots.
    quiet, out, back, live = marks(z)
    d = Q**H - 1
    refresh = arb(Q**H)/(Q-1)**H
    empty = arb_mat([[1, 0], [0, (refresh*live[0]**M)**alpha]])
    occupied = arb_mat([[quiet[1]**alpha, (out[1]*d/(Q-1)**H)**alpha],
                        [(back[1]/d)**alpha, (refresh*live[1]*live[0]**(M-1))**alpha]])
    return sum((empty**j * occupied * empty**(P-1-j) for j in range(P)),
               arb_mat(2, 2)) / P


def witnesses():
    c = 1
    while True:
        a = max(Fraction(16,c), Fraction(32,1000), Fraction(c+400,50000))
        if W==64:
            a = max(Fraction(14,c), Fraction(4,100), Fraction(c+400,40000))
        a = min(a,Fraction(12,25))
        z = arb(2)**(-arb(c)*(127 if 450<=c<=1400 else 128)/32768)
        if c>=3960:
            z = arb(7)/(9*(Q-1))
        assert 0 < z < 1 and 0 < a <= 1
        yield c, z, arb(a.numerator)/a.denominator
        if c==R:break
        c=min(R,c+max(1,c//(52 if 340<=c<=1640 else 19)))


def log2(x):
    return (x.log()/arb(2).log()).str(14)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    beta = arb(Q)**512 / (Q-1)**256
    upper = {}
    choose = [1]
    for r in range(1, R+1):
        choose.append(choose[-1]*(R-r+1)//r)
    assert choose[-1] == comb(R, R)
    for n, (center, z, alpha) in enumerate(witnesses(), 1):
        h = region(z, alpha)
        if center == 1:
            direct = singleton(z, alpha)
            assert all(direct[i, j].overlaps(h[i][j][1]/R)
                       for i in range(2) for j in range(2))
            pair = direct**512 * arb_mat([[1], [1]])
            first = R * pair[0, 0] * (beta / (Q-1) / z**D)**alpha
            assert 0 < first and first * 2**128 < 1
            print("direct singleton log2", log2(first), flush=True)
        for r in range(max(1, center-center//10-1), min(R+1, center+center//10+2)):
            if r in upper and upper[r] < arb(2)**-300:
                continue
            mat = arb_mat([[p[r] for p in row] for row in h])
            pair = mat**512 * arb_mat([[1], [1]])
            # One binomial for the group set cancels a mask denominator.
            w = pair[0, 0] * (beta**r / ((Q-1)*z**D))**alpha / arb(choose[r])**511
            assert w.is_finite() and w > 0
            if r not in upper or w < upper[r]:
                upper[r] = w
    assert set(upper) == set(range(1, R+1))
    assert upper[1].overlaps(first)
    total = sum(upper.values())
    assert total * 2**128 < 1
    print("W",W,"D",D,n,"centers",len(upper),"counts")
    print("log2 full",log2(upper[R]),"log2 total",log2(total),"PASS")


if __name__=="__main__":main()
