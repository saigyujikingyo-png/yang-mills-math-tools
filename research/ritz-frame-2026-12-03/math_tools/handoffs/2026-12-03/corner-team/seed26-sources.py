"""Exact checks for the diagonal moment and finite box bounds. No data writes."""
from fractions import Fraction as Q
from math import comb
from itertools import product


A = Q(45, 44) ** 2
EPS = Q(1, 44)
DB = Q(1, 22**2)
CB = 1 + ((1 + Q(4, 2))**4 - 1) / 4
assert CB == 21 and DB == 4 * EPS**2
e = (DB / 2)**2 / CB
tau = e**2 / (4 * A**2)


def lower(ell, d):
    return Q(27, 2) * A * tau**(2 * (ell + d + 1)) / 4**d


def floor_pair(ell, degree):
    res = 1 / sum(Q(comb(2*d, d)) / lower(ell, d)
                  for d in range(degree + 1))
    return res, res / (4 * A * (degree + 1))


def check():
    print("a*, e*, tau =", A, e, tau)
    for ell, (ab, rel) in enumerate(((621, 495), (216, 172), (753, 600))):
        lam, eta = floor_pair(ell, 2)
        assert lam > ab * Q(1, 10)**(95 + 30*ell + ell//2)
        assert eta > rel * Q(1, 10)**(96 + 30*ell + ell//2)
        print("ell =", ell, "absolute, relative =", float(lam), float(eta))
    count = 0
    for j in range(31):
        x = Q(j, 30)
        assert Q(32, 27) - (1-x)*(1+x)**2 == (x-Q(1, 3))**2 * (x+Q(5, 3))
    for i, j in product(range(-5, 6), repeat=2):
        x, y = Q(i, 5), Q(j, 5)
        t = y*y
        r2 = x*x + t
        assert (1-x*x+t)**2 + 4*x*x*t == 4*t + (1-r2)**2
        for ell, d in product(range(4), range(5)):
            n = ell + d + 1
            m = Q(d+1, 7)
            lhs = (4*t + (1-r2)**2) * r2**ell
            for k in range(d):
                lhs *= (x-Q(k+1, d+1))**2 + t
            assert lhs >= 4*t**n
            rem = (t-m)**2 * sum((n-1-k)*m**(n-2-k)*t**k
                                  for k in range(n-1))
            assert t**n - m**n - n*m**(n-1)*(t-m) == rem >= 0
            assert 4*(1+m)**2 * comb(n, 2) <= 8*n*(n-1)
            count += 1
    # Exact flat spectrum counterexample and residual cost at finite width.
    for q in (Q(1, 3), Q(1, 2), Q(2, 3)):
        C = lambda t, x: q**(abs(t)+abs(x))
        K = lambda a, b: C(a[0]+b[1], a[1]+b[0])
        u, w, r = (1, 0), (0, 1), (1, -1)
        norm = K(u,u) + K(w,w) - K(u,w) - K(w,u)
        assert norm*K(r,r) - (K(u,r)-K(w,r))**2 == -(q-q**3)**2 < 0
    for ell, d in product(range(12), repeat=2):
        n = ell + d + 1
        cost = 8 * (2**ell * 5**d + n*(n-1))
        gamma = 2*A*tau**n / cost
        assert 4*A*tau**n - cost*gamma == 2*A*tau**n
        assert (4*A*tau**n)**2 / (4**d * Q(32, 27)*A) == lower(ell, d)
    print(count, "SOS/Jensen cases, 144 cost identities, 3 flat controls")


if __name__ == "__main__":
    check()
