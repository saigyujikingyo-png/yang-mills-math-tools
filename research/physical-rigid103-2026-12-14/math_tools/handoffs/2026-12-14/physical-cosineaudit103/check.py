"""Read-only checks for the cosine audit. Standard library, all tests rational."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
from random import Random


DIGESTS = {
    "idemaudit103/CUBE.md": "82c727511f7f27758f3f67b1f085f5c3cd8de9210506bd6967bbb839c39ba689",
    "idemaudit103/RESOLVENT.md": "6945b8532258b32a524be76efaceb2f1d0f6e5d940b2eb5d3550b0eedf9bf993",
    "idemaudit103/WILSON.md": "3b1307c71671f389bb9c57e0384d408fcf8874861ec1025eb8535742e7538cea",
    "idemaudit103/SHORT.md": "e56aa9d72ebc5a3a9cc6b06cad9faeaaf1545839695534e3de1756fa839e8ec7",
    "flataudit103/TRIANGLE.md": "a88788de8e49fe8f0e089285e618239b57378ce8319468f4a09a8c56b16ddf53",
    "horizon103/TRIANGLE.md": "f092207df61342e8a2fdf835769bbd7830793abb4901c15431100478287e8ccd",
    "horizon103/RESOLVENT.md": "50d0e51aff36d72b1802417378982faba4e5e128d317206599de89bf7f4e2597",
    "horizon103/CHOWLA.md": "ba64ed6390d1595d4130d51e662c5f948e0f8f96142216393d2ab8dae71ec41f",
}
C = Q(1, 4_000_000)


def audit_versions():
    root = Path(__file__).resolve().parent.parent
    changed = []
    for stem, digest in DIGESTS.items():
        path = root / ("physical-" + stem)
        if not path.exists() or sha256(path.read_bytes()).hexdigest() != digest:
            changed.append(stem)
    print("reviewed digests", len(DIGESTS), "changed or missing", changed)


def constants():
    # Lower bounds for exp at rational arguments certify all log comparisons.
    def lower_exp(x):
        return sum(x**k / factorial(k) for k in range(91))
    p = Q(15, 8)
    b = (2 - p) * (p - 1) / 2
    a = p*p / (p-1)
    assert b == Q(7, 128) == (2-p)**2 / (a * (2/p) * (2/p-1))
    d = 4*b / (3 * (4-p))
    L = 2*(p+2) / d
    assert d == Q(7, 204) and L == Q(1581, 7)
    assert lower_exp(Q(7, 10)) > 2
    assert 4 * L * 16 * Q(7, 10) * (a-1) == Q(1068756, 35) < 32000
    assert 3**15 * 32000**8 < 1_500_000**7
    assert Q(3, 2) * 1_500_000 == (1501-1)**2
    assert 6*9 < 8**2
    assert Q(9, 10) * Q(511, 512) >= Q(8, 9)
    assert 400 < 511
    assert lower_exp(Q(220, 9)-2) > 512/C
    assert 495/C == 1_980_000_000 < Q(2000**3, 4)
    assert 2*(1/C+2000)**2 == 32_032_008_000_000
    assert lower_exp(Q(220-10, 9)) > 576*4/C
    assert lower_exp(Q(250-10, 9)) > 576/C
    assert Q(729, 16) == Q(9, 4)*Q(81, 4)
    assert Q(1980) == Q(9, 4)*880
    assert 48*C*250*62500 == Q(375, 2)
    assert Q(9, 4)*(64+Q(375, 2)) < Q(9, 4)*256 == 576
    # Horizon's signed real, Gaussian and gamma comparisons.
    assert Q(2, 3)*Q(1, 8)**2*Q(8, 25)**2 >= Q(1, 1000)
    assert Q(49, 8)*32/4 == (Q(3, 16)*32+1)**2
    assert 19**2*2*196 < (2*196-14)**2
    assert Q(11, 10)**15 < (100*Q(1, 10)*Q(3, 20))**4
    assert 8*2**8 < 3**7
    assert 3**7 * 20480**4 < 7_300_000**3
    assert 1000**7 * 256000**4 < (2*10**14)**3
    print("constant checks passed, including both Gaussian and exponential routes")


def differences():
    for k in range(2, 22, 2):
        base = [5**j for j in range(k)]
        c = Counter(a-b for a, b in product(base, repeat=2) if a != b)
        assert len(c) == k*(k-1) and set(c.values()) == {1}
        assert Counter(a % 8 for a in base) == {1: k//2, 5: k//2}
        counts = Counter(sum(xs) for xs in product(base, repeat=4))
        assert max(counts.values()) <= 24
        moment = sum(n*n for n in counts.values())
        assert moment <= 24*k**4
        assert len(c)**3*192 >= k*k*moment
    print("integer differences and exact eighth moments, even k from 2 to 20")


def mean(x):
    return sum(x, Q(0))/len(x)


def inner(x, y):
    return mean([a*b for a, b in zip(x, y)])


def conv(x, y):
    m = len(x)
    return [sum(a*y[(i-j) % m] for j, a in enumerate(x))/m for i in range(m)]


def vec(x, y, alpha=1):
    return [a+alpha*b for a, b in zip(x, y)]


def positive_approximation():
    # The cyclic model tests only algebraic steps, never the circle support lemma.
    # P_h(x) = h 1_{h|x} is a convolution projector. For coprime a,b,
    # P_a+P_b-2 corresponds to all their distinct nonzero characters.
    rng = Random(510103)
    signed = tests = 0
    for r, s in ((2, 3), (3, 4), (3, 5), (4, 5), (5, 6)):
        m = r*s
        f = [Q(r*(i % r == 0)+s*(i % s == 0)-2) for i in range(m)]
        assert conv(f, f) == f and mean(f) == 0 and inner(f, f) == r+s-2
        for j in range(12):
            vals = [Q(rng.randrange(0, 19), 8) for _ in range(m)]
            u = [max(Q(0), f[i]-Q(j, 5)) + (vals[min(i, m-i)] if j % 2 else 0)
                 for i in range(m)]
            b = vec(u, f, -1)
            sigma2 = inner(b, b)
            signed += int(min(b) < 0 < max(b))
            p_b = conv(f, b)
            reflection = vec(p_b, vec(p_b, b, -1))
            assert inner(reflection, reflection) == sigma2
            defect = vec(conv(u, u), u, -1)
            assert defect == vec(reflection, conv(b, b))
            h = [Q(rng.randrange(-16, 17), 4) for _ in range(m)]
            a0 = conv(f, [h[i]-h[-i] for i in range(m)])
            a = [v if abs(v) > Q(j, 4) else Q(0) for v in a0]
            z = [v/max(t, abs(v)) if v else Q(0) for t, v in zip(u, a)]
            x = [t*w for t, w in zip(u, z)]
            y = [2*v*w-t*w*w for v, t, w in zip(a, u, z)]
            assert sum(a) == 0 and min(y) >= 0
            assert inner(x, x) <= 2*inner(x, vec(a, conv(u, a), -1))+inner(y, defect)
            # Check the signed b term before squaring away its remaining root.
            absa = list(map(abs, a))
            absb = list(map(abs, b))
            mixed = abs(inner(x, conv(b, a)))
            assert mixed <= inner(absa, conv(u, absb))
            rest = max(Q(0), mixed - mean(absa)*sigma2)
            assert rest**2 <= inner(a, a)*sigma2
            rest = max(Q(0), inner(y, defect)-2*mean(absa)*sigma2)
            assert rest**2 <= 4*inner(a, a)*sigma2
            tests += 1
    assert signed > 0
    print("exact cyclic algebra", tests, "including genuinely signed errors", signed)


def mm(x, y):
    yt = list(zip(*y))
    return [[sum(a*b for a, b in zip(row, col)) for col in yt] for row in x]


def ip(x, y):
    return sum(a*b for row, col in zip(x, y) for a, b in zip(row, col))


def abspt(x):
    return [list(map(abs, row)) for row in x]


def split():
    # A nonnegative Walsh convolution with a high spectral part J
    # that changes sign as a pointwise kernel. A need not commute with R.
    rng = Random(937)
    n = 8
    w = [Q(1), Q(3, 4), Q(1, 2)]
    h = [[(-1)**((a&b).bit_count()) for b in range(n)] for a in range(n)]
    lam = [Q(5, 2)+sum(t*row[1 << k] for k, t in enumerate(w)) for row in h]
    def spectral(v):
        return [[sum(x*y*z for x, y, z in zip(row, col, v))/n
                 for col in h] for row in h]
    r = spectral(lam)
    assert min(map(min, r)) >= 0 and min(lam) > 0
    j = spectral([x-1 if x > 2 else Q(0) for x in lam])
    assert min(map(min, j)) < 0
    p = ip(j, j)
    assert p == sum((x-1)**2 for x in lam if x > 2)
    for _ in range(48):
        t = [[Q(rng.randrange(-7, 8), 5) for _ in h] for _ in h]
        a = [[x-y for x, y in zip(row, col)] for row, col in zip(t, zip(*t))]
        x = [[min(v, max(-v, u)) for v, u in zip(row, row_a)]
             for row, row_a in zip(r, a)]
        assert mm(a, r) != mm(r, a)
        cost = ip(r, mm(abspt(j), abspt(a)))
        assert cost == ip(mm(abspt(j), r), abspt(a))
        assert abs(ip(x, mm(j, a))) <= cost
        op_upper = max(map(sum, abspt(a)))
        assert max(Q(0), cost-op_upper*p)**2 <= 4*p*ip(a, a)
    print("exact noncommuting high-block tests", 48, "min pointwise J", min(map(min, j)))


def short_window():
    # L=2000 log 2, D=e^(9L/5). Bound all omitted positive modes by m^2>=m.
    two = Q(2)
    d = two**3600
    def heat(power):
        x = two**(-power)
        return 1+d*x, 1+d*x*(1+2*x/(1-x))
    z0, z1, z2, z3 = [heat(x) for x in (2000, 2500, 3000, 4000)]
    q_low = z0[0] - z1[1]**2/z2[0]
    q_high = z0[1] - z1[0]**2/z2[1]
    rel_low, rel_high = q_low/z0[1], q_high/z0[0]
    assert two**(-601) < rel_low <= rel_high < two**(-599)
    u_low = q_low*(z1[0]/z2[1])**4
    u_high = q_high*(z1[1]/z2[0])**4
    assert two**(3*999) < 4*u_low <= 4*u_high < two**(3*1002)
    # Drop the positive log in the old B, use log 2 < 1 in the new.
    assert two**(3*661) < two**(2*999)/10000
    assert two**(2*501) > two**1002*(1+1002)/62500
    assert 576*two**661/C**2 * rel_low > two**100
    assert 1152*two**501/C**2 * rel_high < two**(-40)
    assert 1-z2[1]**2/(z0[0]*z3[0]) > Q(99, 100)
    print("L=2000 log 2. Relative upper bounds: old > 2^100, new < 2^-40.")
    print("Long-window centered ratio > 99/100.")


if __name__ == "__main__":
    audit_versions()
    constants()
    differences()
    positive_approximation()
    split()
    short_window()

