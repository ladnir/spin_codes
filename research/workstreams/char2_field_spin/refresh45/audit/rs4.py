"""RS[4,2] numerical cross-check. Run with python -B audit/rs4.py.

Reuses python-flint but imports neither checker. Closed weight enumerators
replace the local mark sums. Matrix powers use ordinary row-column products.
The singleton case also has a direct average over the 32 packet locations.
"""
from fractions import Fraction
from math import comb

from flint import arb, arb_mat, arb_poly, ctx


Q = 1 << 32
R = 4096
N = 512 * R
D = 943718
CUT = 3950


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
    denom = Q**64 - 1
    factors = [arb(1), arb(denom)/(Q-1)**64, arb(1)/denom, (arb(Q)/(Q-1))**64]
    entries = []
    for i, values in enumerate(marks(z)):
        block = arb_poly([c * x**alpha for c, x in zip([1, 4, 6, 4, 1], values)])
        p = block**32 * (factors[i]**alpha)
        if i in (1, 2):
            p[0] = 0
        entries.append(p)
    return entries[:2], entries[2:]


def region(z, alpha):
    mat = packet(z, alpha)
    for _ in range(5):
        mat = [[sum(a*b for a, b in zip(row, col)) for col in zip(*mat)] for row in mat]
    return mat


def singleton(z, alpha):
    # Divide out 128 within-packet choices. Average over the remaining 32.
    quiet, out, back, live = marks(z)
    d = Q**64 - 1
    refresh = arb(Q**64)/(Q-1)**64
    empty = arb_mat([[1, 0], [0, (refresh*live[0]**32)**alpha]])
    occupied = arb_mat([[quiet[1]**alpha, (out[1]*d/(Q-1)**64)**alpha],
                        [(back[1]/d)**alpha, (refresh*live[1]*live[0]**31)**alpha]])
    return sum((empty**j * occupied * empty**(31-j) for j in range(32)),
               arb_mat(2, 2)) / 32


def witnesses():
    center = 1
    while True:
        alpha = min(Fraction(23, 100), max(Fraction(8, center), Fraction(157, 10000),
                                           Fraction(center + 400, 100000)))
        z = arb(2)**(-arb(center)*(127 if 500 <= center <= 1200 else 128)/16384)
        assert 0 < alpha <= 1 and 0 < z < 1
        yield center, z, arb(alpha.numerator)/alpha.denominator
        if center == CUT:
            return
        step = max(1, center//(50 if 420 <= center <= 1450 else 14))
        center = min(CUT, center + step)


def log2(x):
    return (x.log()/arb(2).log()).str(14)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    assert 20*D < 9*N < 20*(D+1)
    beta = arb(Q)**512 / (Q-1)**256
    dense = arb(2)**(N+32*D) / arb(Q-1)**(256*CUT+1)
    assert 0 < dense < arb(2)**-5000
    upper = {}
    choose = [1]
    for r in range(1, CUT):
        choose.append(choose[-1]*(R-r+1)//r)
    assert choose[-1] == comb(R, CUT-1)
    for n, (center, z, alpha) in enumerate(witnesses(), 1):
        h = region(z, alpha)
        if center == 1:
            direct = singleton(z, alpha)
            assert all(direct[i, j].overlaps(h[i][j][1]/R)
                       for i in range(2) for j in range(2))
            pair = direct**512 * arb_mat([[1], [1]])
            first = R * pair[0, 0] * (beta / (Q-1) / z**D)**alpha
            assert 0 < first and first * 2**169 < 1 < first * 2**170
            print("direct singleton log2", log2(first), flush=True)
        for r in range(max(1, center-center//10-1), min(CUT, center+center//10+2)):
            if r in upper and upper[r] < arb(2)**-300:
                continue
            mat = arb_mat([[p[r] for p in row] for row in h])
            pair = mat**512 * arb_mat([[1], [1]])
            # One binomial for the group set cancels a mask denominator.
            w = pair[0, 0] * (beta**r / ((Q-1)*z**D))**alpha / arb(choose[r])**511
            assert w.is_finite() and w > 0
            if r not in upper or w < upper[r]:
                upper[r] = w
    assert set(upper) == set(range(1, CUT))
    assert upper[1].overlaps(first)
    rest = sum(upper[r] for r in range(2, CUT))
    total = upper[1] + rest + dense
    assert all(upper[r] < upper[1] for r in range(2, CUT))
    assert total * 2**169 < 1
    print(n, "centers,", len(upper), "sparse counts")
    print("log2 other sparse", log2(rest), "dense", log2(dense))
    print("log2 total", log2(total), "PASS")


if __name__ == "__main__":
    main()
