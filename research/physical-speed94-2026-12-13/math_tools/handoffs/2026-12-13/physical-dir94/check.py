"""Offline arithmetic checks only. Run with python3 -B check.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, prod


def tilted_windows():
    def margin(w, t):
        v = [w[i] * t**i for i in range(len(w))]
        c = [sum(x * y for x, y in zip(v, v[d:])) for d in range(len(w))]
        assert all(x >= y for x, y in zip(c, c[1:]))
        return sum(x * t**i for i, x in enumerate(v)) - c[0] + 2*t*c[1]/(1+t*t)

    count = 0
    for n, z in product(range(2, 13), [Q(1, 5), Q(1, 2), Q(2, 3), Q(4, 5)]):
        p, q, rho = 1/(1+z*z), z*z/(1+z*z), z/(1+z*z)
        w = [(i-(n+1)*((p/q)**i-1)/((p/q)**(n+1)-1))/(p-q) for i in range(n+2)]
        assert w[0] == w[-1] == 0
        for i in range(1, n+1):
            assert w[i] > 1 and w[i]-p*w[i-1]-q*w[i+1] == 1
            assert w[i]*z**i - rho*(w[i-1]*z**(i-1)+w[i+1]*z**(i+1)) == z**i
        t = (1+z)/2
        r = t*t
        s = sum(r**i*w[i]*w[i+1] for i in range(1, n))
        assert margin(w, t) == (1-r)*(p*r-q)*s/(1+r) > 0
        assert margin(w, z) == margin(w, Q(1)) == 0
        assert margin([(x+y)/2 for x, y in zip(w, w[::-1])], Q(1)) > 0
        count += 1
    print(f"D18-D24  tilted windows, Gaussian eigenvectors and strict margins  {count} cases")


def small_bridges():
    def table(q, a, end):
        t = [[0, 0], [0, 0]]
        for i, j in product(range(q), repeat=2):
            t[int(i != 0)][int(j != 0)] += a**((i == 0)+(i == j)+(j == end))
        (x, y), (z, w) = t
        return Q((x*w-y*z)**2, (x+y)*(z+w)*(x+z)*(y+w))

    for a, end in product(range(2, 30), range(2)):
        z = Q(a-1, a+1)
        assert table(2, a, end) == (z/(1+z*z))**2
    lam = table(3, 11, 0)
    assert lam == Q(1430, 2829)**2 and (lam-Q(1, 4))*(1-lam) > 0
    for x in range(8):
        mid = [y for y in range(8) if (y-x) % 8 in (0, 1, 7)
               and (x+2-y) % 8 in (0, 1, 7)]
        assert mid == [(x+1) % 8]
    print("D7,D15   binary bridges exact, ternary correlation 1430/2829 > 1/2, frozen 8-cycle")


def localization():
    for x, y, z in product(range(-3, 4), repeat=3):
        v = (x, y, z, -x-y-z)
        assert 2*sum(v[i]*v[j] for i in range(4) for j in range(i)) == -sum(u*u for u in v)
        assert x*sum(v[1:]) == -x*x
    for d, expected in [(1, (Q(1, 6), Q(1, 30), Q(1, 3))),
                        (4, (Q(1, 12), Q(1, 96), Q(2, 3)))]:
        # s = 1-2*distance_to_boundary has density d*s**(d-1).
        s2, s4 = Q(d, d+2), Q(d, d+4)
        assert ((1-s2)/4, (1-2*s2+s4)/16, s2) == expected
    print("D27-D38  Gauss corner sign, slab and box integrals exact")


def torsion():
    def atan(inv, n):
        return sum(Q((-1)**i, (2*i+1)*inv**(2*i+1)) for i in range(n))

    pi_lo = 16*atan(5, 20) - 4*atan(239, 21)
    pi_hi = 16*atan(5, 21) - 4*atan(239, 20)
    assert 3 < pi_lo < pi_hi < 4
    n, scale = 99, 10**30
    total = terms = 0
    for v in combinations_with_replacement(range(1, n+1, 2), 4):
        mult = 24 // prod(factorial(k) for k in Counter(v).values())
        total += mult * (scale // (prod(v)**2 * sum(i*i for i in v)))
        terms += mult
    assert terms == 50**4
    t_lo = Q(8**4 * total, scale) / pi_hi**10
    t_hi = Q(8**4 * (total+terms), scale) / pi_lo**10 + 32/(3*pi_lo**4*n**3)
    lo, hi = 1/(16*t_hi), 1/(16*t_lo)
    assert Q("4.72070") < lo < hi < Q("4.72076")
    assert 4*pi_lo**2*(60*t_lo-Q(3, 4)) > Q("1.32")**2
    low_int, high_int = lo*10**8 // 1, hi*10**8 // 1 + 1
    print(f"D44      {low_int}/10^8 < box threshold < {high_int}/10^8, mass factor > 1.32 at kappa=5")


def coefficients():
    c = Q(7, 120)
    rho = (15+18*c)*c*c / (1-18*c+48*c*c)
    assert rho == Q(5243, 10880) < Q(1, 2)
    for d in (Q(2), 2/(1-6*c)):
        s = 12/(1-6*c)-d
        a, b = (12*c+2*c*c*s)/(1-2*c*c*d), Q(3, 2)*c*c*s/(1-2*c*c*d)
        assert 0 < a < 1 and b/(1-a) <= rho
    for x, q, j in product([Q(1, 20), Q(2), Q(150)], [Q(1), Q(1, 10)], range(2, 9)):
        r = 1/(1+q*x)
        assert x*(r**(2*j-2)-r**(2*j)) >= 2*q*x*x*r**(2*j)
        assert r**j-r**(j+1) <= q*x*r**(2*((j+1)//2))
    print(f"D66-D77  Wilson c=7/120 gives rho <= {rho}, resolvent inequalities exact")


def harmonics():
    for bound in range(1, 60):
        w = Counter(i*j for i in range(1, bound+1) for j in range(1, bound+1))
        collisions = sum(x*x for x in w.values())
        assert collisions == sum(bound*gcd(i, j)//max(i, j)
                                 for i, j in product(range(1, bound+1), repeat=2))
        assert len(w) * collisions >= bound**4
    for m in range(2, 10):
        labels = [1 + factorial(m)*(100+i) for i in range(m)]
        assert all(i == j or gcd(i, j) == 1 for i, j in product(labels, repeat=2))
    print("D78-D89  product multiplicities through 59, coprime frequency groups through 9")


def sparse_rows():
    # Four separated spin insertions on a binary Wilson ring, z = 9/10.
    # Each chosen slot carries the full eighth difference divided by 2**8.
    d = 96
    r = 4*d
    w = [9**s * 10**(r-s) + 9**(r-s) * 10**s for s in range(r+1)]
    alpha = factorial(8) * Q(4, d)**8
    assert 0 < alpha < 1
    for mask in range(1, 16):
        k = mask.bit_count()
        numer = 0
        for shifts in product(*(range(9) if mask & (1 << i) else [0] for i in range(4))):
            s = 2*d + shifts[1] - shifts[0] + shifts[3] - shifts[2]
            numer += w[s] * prod((-1)**l * comb(8, l) for l in shifts)
        exact = Q(numer, w[0] * 2**(8*k))
        assert 0 < abs(exact) < alpha**k
    print("D110     binary Wilson ring, all 15 nonempty eighth-difference masks exact")


def odd_powers():
    # Homogeneous tests of (D117) and (D118). Oddness is essential at L=-U.
    for m in range(1, 12):
        for u in range(1, 32):
            for l in range(-u, u+1):
                if m % 2:
                    assert 2**(m-1)*(u**m-l**m) >= (u-l)**m
                if l >= 0:
                    assert u**m-l**m >= (u-l)**m
                if m % 2 == 0 and l == -u:
                    assert u**m-l**m == 0 < (u-l)**m
    print("D117-D118  powers through 11, even-power sign failure checked")


def projected_powers():
    # Exact four-shift Fourier projection. Markov averaging is a mixture of shifts.
    v = [Q(x, 4) for x in (3, -2, 0, 1)]
    a = [(2*x+v[(i+1) % 4])/3 for i, x in enumerate(v)]

    def spectrum(f, m):
        c = [sum(x*f[(i+y) % 4] for i, x in enumerate(f))/4 for y in range(4)]
        return [sum(x**m*(1, 0, -1, 0)[k*y % 4] for y, x in enumerate(c))/4
                for k in range(4)]

    b, bp = spectrum(v, 1), spectrum(a, 1)
    d = [x-y for x, y in zip(b, bp)]
    assert min(d) >= 0
    for m in (2, 4):
        direct = [Q(0)] * 4
        conv = [[Q(0)] * 4 for _ in range(3)]
        for loc in product(range(4), repeat=m):
            col = [prod(v[(i+y) % 4] for i in loc) for y in range(4)]
            direct = [x+y/4**m for x, y in zip(direct, spectrum(col, 1))]
            for z, dst in zip((b, bp, d), conv):
                dst[sum(loc) % 4] += prod(z[i] for i in loc)
        assert direct == spectrum(v, m) == conv[0]
        assert all(x >= y+z for x, y, z in zip(*conv))
    print("D122,D128  exact Fourier projections and convolution bounds on four shifts")

    first = (0, 3, 6, 9)
    def matched(second):
        points = first + second
        return all(any(i != j and (x-y) % 12 in (0, 1, 11)
                       for j, y in enumerate(points)) for i, x in enumerate(points))
    count = sum(matched(row) for row in product(range(12), repeat=4))
    assert count == factorial(4)*3**4
    print(f"D131     separated coordinates, {count} matching ordered rows on a 12-cycle")


if __name__ == "__main__":
    tilted_windows()
    small_bridges()
    localization()
    torsion()
    coefficients()
    harmonics()
    sparse_rows()
    odd_powers()
    projected_powers()
    print("PASS     arithmetic only, no production-measure gap test")
