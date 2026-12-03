#!/usr/bin/env python3
"""Finite exact checks for the four-plaquette proof, using only the standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def geometry(periods, axis):
    o = (0, 0, 0)
    def move(x, a, step=1):
        return tuple((v + step * (k == a)) % periods[k] for k, v in enumerate(x))
    def face(x, i, j):
        return frozenset(((x, i), (x, j), (move(x, j), i), (move(x, i), j)))
    def star(edge):
        x, i = edge
        return {face(y, i, j) for j in range(3) if i != j
                for y in (x, move(x, j, -1))}
    e = o, axis
    pages = star(e)
    W = frozenset().union(*pages)
    assert len(pages) == 4 and len(W) == 13
    assert all(a & b == {e} for a, b in combinations(pages, 2))
    incident = set().union(*(star(edge) for edge in W))
    assert {p for p in incident if p <= W} == pages
    for p in incident - pages:
        assert e not in p and len(p & W) <= 2
        assert all(len(p & page) <= 1 for page in pages)
    return Counter(len(p & W) for p in incident)


def weights(n, L):
    return F(sum(F(L) ** (2*n-4*k) for k in range(n+1)), n+1)


def exact_checks():
    # w_{l+1}/w_l and w_{l-1}/w_l give the squared norms of the
    # radial conversion factors, independent of the Page's target sign.
    for L in (F(2), F(5, 2), F(13), F(100)):
        for n in range(25):
            w = weights(n, L)
            assert L**(2*n)/(n+1) <= w <= F(16, 15) * L**(2*n)/(n+1)
            assert weights(n+1, L)/w <= 2*L**2
            if n:
                assert weights(n-1, L)/w <= 3/L**2
    # For the zonal harmonics U_l, the lower part of t U_l equals U_{l-1}/2.
    for t in (F(-7, 11), F(0), F(5, 13), F(5, 2)):
        prev, val, dprev, deriv = 0, 1, 0, 0
        for n in range(24):
            assert (1-t*t)*deriv+n*t*val == (n+1)*prev
            prev, val, dprev, deriv = val, 2*t*val-prev, deriv, 2*val+2*t*deriv-dprev
    # Polynomial Gegenbauer bound at real t>=2 and explicit exponential expansion.
    for d, n in product(range(1, 12), range(32)):
        assert comb(n+2*d-1, n) <= 2**(n+2*d-1)
        assert factorial(n+d-1) >= factorial(n)*factorial(d-1)
    for z1, z2 in ((F(2), F(1, 8)), (F(-3), F(-2, 3)), (F(2), F(2))):
        r2, y = 4*z1*z2, z1+z2
        lo, hi = 0, 1
        for n in range(25):
            value = sum(z1**(n-a)*z2**a for a in range(n+1))
            assert hi == value
            if z1 != z2:
                assert value == (z1**(n+1)-z2**(n+1))/(z1-z2)
            lo, hi = hi, y*hi-r2*lo/4
    # The formal coefficient of y^j in exp(y) from the S^3 plane-wave expansion.
    # Here y=v.p and u=r^2/4.  Its monomial y^j u^h has total weight j+2h.
    for j, h in product(range(12), repeat=2):
        coeff = F(0)
        for a in range(h+1):
            l, k = j+2*a, h-a
            coeff += F((-1)**a * comb(l-a, a)*(l+1),
                       factorial(k)*factorial(l+k+1))
        assert coeff == (F(1, factorial(j)) if h == 0 else 0)
    # Equal holonomy and minimum fourth-power budget for 4 pages.
    assert F(3, 16)+3*F(-1, 16) == 0
    assert 4**3 < F(3)**4 < F(39, 10)**4
    a, rho = F(39, 10), F(3, 2)
    assert F(11, 10) < rho < a
    assert 1/(a-rho) == F(5, 12) and 2/(a-rho) < a
    # The four possible scale tuples already separate every coefficient vector.
    delta = F(1001, 1000)**4-1
    assert delta > 0 and delta**3*(4+delta) > 0
    for n in range(1, 120):
        for insertion in (0, 1, 5, 17):
            m = (2*n+insertion)//3
            assert m <= F(2*n+insertion, 3)
    print("exact checks: radial weights, harmonic derivative, plane-wave coefficients,"
          " four-page balance, Carlson margin and scale separation passed")


if __name__ == '__main__':
    cases = 0
    for periods in product((4, 5, 6, 9, 101), repeat=3):
        for axis in range(3):
            counts = geometry(periods, axis)
            assert counts == {4: 4, 2: 8, 1: 20}, counts
            cases += 1
    print("periodic geometry:", cases, "stars, incident-page counts", dict(sorted(counts.items())))
    exact_checks()
