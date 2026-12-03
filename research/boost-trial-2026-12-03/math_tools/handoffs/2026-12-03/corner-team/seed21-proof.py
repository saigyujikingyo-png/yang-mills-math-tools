#!/usr/bin/env python3
"""Read-only checks for seed21-proof.md. No sampling, chain or input files."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
import mpmath as mp

mp.mp.dps = 62
M = mp.mpf


def cells(L):
    def face(start, u, v):
        a = list(start)
        edges = set()
        for step in (u, v, -u, -v):
            i = abs(step) - 1
            if step < 0:
                a[i] = (a[i] - 1) % L
            edges.add((tuple(a), i))
            if step > 0:
                a[i] = (a[i] + 1) % L
        assert tuple(a) == start and len(edges) == 4
        return frozenset(edges)

    o = (0, 0, 0)
    t, u = face(o, 1, 3), face(o, 2, 3)
    B, C = face(o, 1, -2), face(o, 1, -3)
    W = B | C
    e = (o, 0)
    assert B & C == W & (t | u) == {e}
    assert len(W) == len(t | u) == 7 and e not in u
    inner = {face(a, i, j) for a in product(range(L), repeat=3)
             for i, j in combinations((1, 2, 3), 2) if face(a, i, j) <= W}
    assert inner == {B, C}
    return len(W | t | u)


def exact():
    assert all(cells(L) == 13 for L in range(4, 9))
    # Operators are controlled by (l+d+1)!/(l+1)! <= 2^(l+d+1) d!.
    for l, d in product(range(35), repeat=2):
        assert factorial(l+d+1) <= 2**(l+d+1)*factorial(d)*factorial(l+1)
    # Exponent of n in the successive term ratio in the interpolated bound.
    for theta in (Q(0), Q(1, 5), Q(249, 1000), Q(1, 4), Q(3, 10)):
        assert (4*theta-1 < 0) == (theta < Q(1, 4))
    # In units 2^(-1/4) L each shared edge costs 2 and each private edge 1.
    assert Q(3, 16) + 3*Q(-1, 16) == 0
    assert 2+6 == 4*2 and Q(1, 8)*(2+6)*2 == 2
    # |1+R|^2=2+2 Re R; Re R > 1/2 makes |1+R|^4 > 9 > 8.
    assert 2**3 < (2+2*Q(1, 2))**2 < 2**4
    print("exact: periods 4..8, 13 edges, 2 complete side faces, factorial and type bounds")


def b(l, beta):
    return 2 * mp.besseli(l+1, beta) / beta


def normal(l, beta):
    return l + beta * mp.besseli(l+2, beta) / mp.besseli(l+1, beta)


def gegen(n, d, x):
    v, w = M(1), 2*d*x
    if not n:
        return v
    for i in range(2, n+1):
        v, w = w, (2*(i+d-1)*x*w - (i+2*d-2)*v)/i
    return w


def local(beta):
    # K^{-1} t K from spectral ratios vs. the normal and tangential derivatives.
    err = []
    for l in range(23):
        high = (l+3 + normal(l+1, beta))/beta
        err.append(abs(high - b(l, beta)/b(l+1, beta)))
        if l:
            low = (1-l + normal(l-1, beta))/beta
            err.append(abs(low - b(l, beta)/b(l-1, beta)))
    # Positive p = 1 + U_1/4 + U_2/8. The harmonic coefficients of pG
    # are obtained using only the derivative side above.
    coeff = [M(1), M(1)/4, M(1)/8]
    pg = [M(0)]*4
    for l, c in enumerate(coeff):
        pg[l+1] += c*(l+3 + normal(l+1, beta))/(2*beta)
        if l:
            pg[l-1] += c*(1-l + normal(l-1, beta))/(2*beta)
    for j in range(-8, 9):
        y = M(j)/8
        def K(v):
            return sum(c*b(l, beta)*gegen(l, 1, y) for l, c in enumerate(v))
        err.append(abs(K(pg)/K(coeff)-y))
    # N_beta exp(a t) agrees with a t exp(a t) at a=beta only.
    for l in range(10):
        err.append(abs(normal(l, beta)*b(l, beta)
                       - beta*mp.diff(lambda z: b(l, z), beta)))
    detuned = abs(normal(0, beta) - normal(0, 2*beta))
    assert max(err) < M("1e-54") and detuned > M(".1")
    print("beta", beta, "max harmonic/pullback/resonance error", mp.nstr(max(err), 5),
          "detuned l=0 difference", mp.nstr(detuned, 9))


def angular():
    # Direct integral vs. the order-interpolated Bessel derivative in (20).
    a, beta = M("4.4"), M("2.299188")
    coeff = (M(1), M(1)/3, -M(2)/5)
    def phi(nu, d):
        return sum(c*mp.diff(lambda z: z**(-d)*mp.besseli(nu, z), a, k)
                   for k, c in enumerate(coeff))
    err = []
    for n, j in ((0, 0), (3, 0), (2, 1), (1, 3), (6, 2), (7, 4)):
        d = j+1
        nu = n+d
        c = 2**d * mp.sqrt(mp.pi)*mp.gamma(d+M(".5"))*mp.rf(2*d, n)/factorial(n)
        def integrand(th):
            t = mp.cos(th)
            s = sum(v*t**k for k, v in enumerate(coeff))
            return mp.exp(a*t)*s*mp.sin(th)**(2*d)*gegen(n, d, t)
        val = mp.quad(integrand, [0, mp.pi/2, mp.pi])
        err.append(abs(val - c*phi(nu, d)))
        def A(v):
            return (beta/a)**v * phi(v, d) / mp.besseli(v, beta)
        err.append(abs(A(nu) - (beta/a)**(2*nu)*A(-nu)))
    # Entire-in-order identity for the resonant pair (s,r)=(1,beta*t).
    for nu in (mp.mpc("1.3", ".7"), mp.mpc("-3.1", "1.2"), M(12)):
        d = 1
        F = lambda z: z**(-d)*mp.besseli(nu, z)
        lhs = mp.besseli(nu, beta)*beta*mp.diff(F, beta)
        rhs = (beta*mp.diff(lambda z: mp.besseli(nu, z), beta)
               - mp.besseli(nu, beta))*F(beta)
        err.append(abs(lhs-rhs))
    assert max(err) < M("1e-50")
    print("angular and order reflection max error", mp.nstr(max(err), 5))


if __name__ == "__main__":
    exact()
    for value in ("2.299188", "2.510363"):
        local(M(value))
    angular()

