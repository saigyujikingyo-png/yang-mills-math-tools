"""Exact checks for the diagonal pairing. Standard library, no file writes."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product


def add(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def bernstein(a, j, m):
    # Power coefficients of a((j+t)/m), then degree-n Bernstein ordinates.
    n = len(a) - 1
    c = [sum(Q(a[i] * comb(i, k) * j ** (i-k), m**i)
             for i in range(k, n+1)) for k in range(n+1)]
    return [sum(c[k] * Q(comb(i, k), comb(n, k)) for k in range(i+1))
            for i in range(n+1)]


def check_slope():
    prev, u = [1], [0, 2]
    for _ in range(2, 12):
        prev, u = u, add([0] + [2*x for x in u], [-x for x in prev])
    lower = min(min(bernstein(add(u, [3]), j, 32)) for j in range(32))
    assert lower > 0
    assert 1 - Q(12*3, 44) == Q(2, 11)
    assert 1 - Q(8, 22) >= Q(2, 11)
    assert (Q(1, 4)-Q(1, 8))/(1-Q(1, 8)) == Q(1, 7)
    return lower


def norm2(p):
    return sum(x*x for x in p)


def moment(p, x):
    return sum(c * x**i for i, c in enumerate(p))


def toeplitz(p, x):
    return sum(a*b*x**abs(i-j) for i, a in enumerate(p)
               for j, b in enumerate(p))


def theta(w):
    return [(-x, -t, c) for t, x, c in w]


def pair(w, z, s, u):
    return sum(a*b*s**abs(t-t1)*u**abs(x-x1)
               for t, x, a in w for t1, x1, b in z)


def check_positions():
    count = 0
    for d in range(8):
        q = [Q(1)]
        for i in range(d):
            q = mul(q, [-Q((i+1) % 5, 4), Q(1)])
        a = mul(q, [1, -1])
        assert norm2(a) >= 2*norm2(q)
        for s in (Q(0), Q(1, 5), Q(5, 7), Q(1)):
            for p in (q, a):
                assert 0 <= toeplitz(p, s) <= norm2(p)
        for k, s, u in product((1, 2, 5), (Q(1, 3), Q(4, 5)), (Q(2, 7), Q(3, 4))):
            # A separable covariance tests algebra only, not diagonal positivity.
            R = [(i, x, c*sign) for i, c in enumerate(a)
                 for x, sign in ((0, 1), (k, -1))]
            T = [(i, -d, c) for i, c in enumerate(q)]
            assert min(t+x for t, x, _ in R) == max(t+x for t, x, _ in T) == 0
            assert max(t for t, _, _ in theta(R)) == 0
            assert pair(R, T, s, u) == u**d*(1-u**k)*toeplitz(a, s)/2
            cross = sum(c*b*u**abs(x+j) for x, c in ((0, 1), (k, -1))
                        for j, b in enumerate(a))
            assert pair(R, theta(R), s, u) == moment(a, s)*(1-s**k)*cross
            count += 1
    return count


def check_constants():
    g, n = Q(1, 36), Q(319, 4)
    assert g/(n-g) == Q(1, 2870)
    assert n + Q(25, 4) == 86
    assert (Q(1, 6)-Q(3, 44))**2 == Q(169, 17424)
    assert (g-Q(9, 44**2))/86 > Q(1, 3800)
    h = Q(2, 11)**2 / (2*7*36)
    assert h == Q(1, 15246)
    L = 1 + Q(144, 44)
    assert L == Q(47, 11)
    M = 2*222**12
    assert M >= 74+1+Q(3**12*74**12+1, 44)
    N = 12*L**2 + M**2 * sum(
        Q(16**j * (factorial(48)//factorial(48-j))**2,
          factorial(j)*2**(j-2)) for j in range(2, 49))
    assert 0 < h/(N-h) < 1
    for rho in (g/(n-g), (g-Q(9, 44**2))/86, h/(N-h)):
        for d in (0, 1, 2, 5):
            assert 1/sum(rho**(-4*i) for i in range(d+1)) >= (1-rho**4)*rho**(4*d)
    return len(str(N.numerator)), len(str(N.denominator))


def check_contrast():
    s = Q(2, 3)
    w, z = [(1, 0, 1), (0, 1, -1)], [(1, -1, 1)]
    det = pair(w, theta(w), s, s)*pair(z, theta(z), s, s)-pair(w, theta(z), s, s)**2
    assert det == -(s-s**3)**2 < 0
    return det


if __name__ == "__main__":
    print("U11+3 Bernstein lower", check_slope())
    print("pairing checks", check_positions())
    print("all-beta N numerator and denominator digits", check_constants())
    print("separable covariance diagonal minor", check_contrast())
