"""Finite independent checks for seed4-explore.md. No Wilson sampling or file output."""
from fractions import Fraction as F
from itertools import product
from math import comb, log
import numpy as np


def amgm():
    lam = [F(1), F(3, 4), F(2, 3), F(1, 2)]
    n, r, m = 32, 2, 4
    mats = [np.array([[F((a * j + i * i + 3 * i + j + a) % 7 - 3, 4)
                       for j in range(4)] for i in range(4)], dtype=object)
            for a in range(1, 6)]
    tr = lambda k: sum(x**k for x in lam)
    op = lambda k: np.diag([x**k for x in lam])
    avg = lambda z: sum(z) / len(mats)
    mat = lambda h: avg(b @ op(h) @ b.T for b in mats)
    kk = lambda h: np.trace(mat(h) @ mat(n - 4*r - h)) / tr(n)
    def direct(h):
        b = F(0)
        for x, y in product(mats, repeat=2):
            u = x.T @ y
            b += sum(lam[i]**h * lam[j]**(n-4*r-h) * u[i, j]**2
                     for i, j in product(range(4), repeat=2))
        return b / (len(mats)**2 * tr(n))
    h0, h1 = n//2 - 2*r, n//4 - 2*r
    for h in (h0, h1, n - 4*r - h1):
        assert kk(h) == direct(h)
    assert kk(h0) <= kk(h1) == kk(n - 4*r - h1)
    f = avg(np.trace(op(n - 4*r) @ (b.T @ b) @ (b.T @ b)) for b in mats) / tr(n)
    d = avg(np.trace(op(n - 2*r - m//2) @ b.T @ op(m//2) @ b) for b in mats) / tr(n)
    x = tr(2*m) * tr(2*n - 2*m) / tr(n)**2
    assert d**4 <= f * kk(h0) * x
    print("exact trace K0,Kquarter,chord fraction", *(float(v) for v in
          (kk(h0), kk(h1), d**4 / (f * kk(h0) * x))))


def forest():
    for k, size in [(1, 16), (2, 8), (3, 5), (4, 4)]:
        n = 2*k
        hist = [0] * size
        for seq in product(range(size), repeat=n):
            iso = max(min(abs(x - y) for j, y in enumerate(seq) if i != j)
                      for i, x in enumerate(seq))
            hist[iso] += 1
        # Any no-isolate graph has a spanning forest with at least k edges.
        # Fix k of its edges. They must form a forest too.
        for r in range(size):
            assert sum(hist[:r+1]) <= comb(comb(n, 2), k) * size**k * (2*r + 1)**k
        print("forest k, sites, no-isolation probability at r=0", k, size, hist[0]/size**n)


def spins(n):
    return np.asarray(list(product((-1., 1.), repeat=n)))


def row(n, beta):
    s = spins(n)
    a = (s * np.roll(s, 1, axis=1)).sum(axis=1)
    return np.exp(beta*(s@s.T + .5*(a[:, None] + a[None, :])))


def perm(n, h):
    return np.roll((spins(n) + 1)/2, h, axis=1).astype(int) @ (2**np.arange(n-1, -1, -1))


def twisted(a, idx):
    return np.sum(a[np.arange(len(a)), idx])


def torus():
    power = np.linalg.matrix_power
    err = 0.
    for beta, n in product((.08, .31, .63), (4, 6, 8)):
        s = spins(n)
        k = np.exp(beta * s @ (s + np.roll(s, -1, axis=1)).T)
        d = power(k@k.T, n//2)
        z0 = np.trace(power(row(n, beta), n))
        zd = twisted(d, perm(n, n//2))
        zu = np.trace(d)
        err = max(err, abs(zd/z0 - 1))
        assert zu >= z0*(1-1e-12)
        if n == 4:
            v = power(row(2*n, beta), n//2)
            zr = twisted(v, perm(2*n, n//2))
            err = max(err, abs(zr/zu - 1))
            assert np.trace(v) >= zu*(1-1e-12)
        if n % 4 == 0:
            z = lambda a, b: np.trace(power(row(min(a, b), beta), max(a, b)))
            yx = (4*log(z(3*n, n//2)) + 2*log(z(n, n//4)) +
                  log(z(n, n//2)) - 7*log(z0)) / 8
            assert log(zu/z0) <= log(z(n*2, n//2)/z0) + 1e-11 <= yx + 2e-11
            print("Ising beta,N,log(U/Z),log(Yx)", beta, n, log(zu/z0), yx)
    assert err < 2e-11
    print("max diagonal/axis relative discrepancy", err)


def geometry():
    # The sparse blocks use p=4D with D odd. No division by three of N is needed.
    for d in (3, 5, 11, 19):
        p = 4*d
        assert 2*p - p//2 == 3*p//2
        assert p//2 - p//4 == p//4
        for h in (F(1, 4), F(3, 4)):
            x = h.numerator
            # Coordinates in units N/4. Select a primitive t=1 temporal period.
            u, v = (1, 0) if x == 1 else (-1, 1)
            assert u*x + 4*v == 1
            shift = u*x - 4*v
            assert shift == (1 if x == 1 else -7)
            assert 8*x == abs(x*(-4)-4*x)
    # Tunable partition line Z(n,m)=exp(an m+b(n+m)+c).
    f = lambda n, m: n*m*F(17, 8) + F(5, 7)*(n+m) + F(13, 9)
    assert f(F(1, 4),1) + f(F(7, 4),1) == 2*f(1,1)
    y = (4*f(3,F(1,2)) + 2*f(1,F(1,4)) + f(1,F(1,2)) - 7*f(1,1))/8
    assert y == F(5, 7)*F(1, 2)
    print("separately affine line log(Yx) / perimeter coefficient", float(y/F(5,7)))


if __name__ == "__main__":
    amgm()
    forest()
    torus()
    geometry()
