"""Exact formal Gaussian coefficient checks and finite-lattice diagnostics for stage 69."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, exp, log
from random import Random
import numpy as np


def require(x):
    if not x:
        raise ArithmeticError("stage 69 finite check failed")


def plus(*args):
    out = {}
    for poly in args:
        for k, v in poly.items():
            out[k] = out.get(k, F(0)) + v
    return {k: v for k, v in out.items() if v}


def scale(x, p):
    return {k: F(x)*v for k, v in p.items()}


def mul(*args):
    out = {(): F(1)}
    for p in args:
        acc = {}
        for a, x in out.items():
            for b, y in p.items():
                k = tuple(sorted(a+b))
                acc[k] = acc.get(k, F(0)) + x*y
        out = acc
    return out


def shift(p, v, r):
    # Pull back under x -> x+t v(x), extract t^r without differentiating v.
    out = {}
    for k, x in p.items():
        for J in combinations(range(len(k)), r):
            keep = tuple(a for j, a in enumerate(k) if j not in J)
            out = plus(out, mul({keep: x}, *(v[k[j]] for j in J)))
    return out


def mean(p):
    return sum((x*prod(prod(range(1, k.count(a), 2)) for a in set(k))
                for k, x in p.items() if all(k.count(a) % 2 == 0 for a in set(k))), F(0))


def trial():
    random = Random(69321)
    def terms(deg):
        return plus(*({tuple(sorted(random.randrange(4) for _ in range(deg))):
                     F(random.randint(-5, 5), random.randint(2, 9))} for _ in range(5)))
    rejected = 0
    for _ in range(48):
        P = {k: F(random.randrange(1, 8), 7) for k in combinations(range(4), 3)}
        U = plus(terms(2), terms(4))
        A3 = plus(terms(3), terms(5))
        A4 = plus(terms(4), terms(6))
        v = [{k[:-1]: x for k, x in P.items() if k[-1] == i} for i in range(4)]
        P2 = mul(P, P)
        c1 = mean(U) + mean(P2)/2
        c2 = (mean(A4)+mean(mul(P, A3))+mean(mul(U, U))/2
              + mean(mul(P2, U))/2+mean(mul(P2, P2))/24-c1*c1/2)
        Q = plus(U, shift(P, v, 1), *(scale(F(-1, 2), mul(w, w)) for w in v))
        require(c1 == mean(Q))
        cB = mean(plus(A4, shift(A3, v, 1), shift(U, v, 2), shift(P, v, 3)))
        require(c2 == cB+(mean(mul(Q, Q))-c1*c1)/2)
        rejected += (c2 != cB)
    require(rejected == 48)
    print("formal changes of variables: 48 exact, rejected without connected variance", rejected)


def u1_exact():
    sites = list(product((0, 1), repeat=4))
    faces = list(combinations(range(4), 2))
    # On two sites the nonzero forward differences have modulus two.
    a = {}
    for p in sites[1:]:
        curl = [[int(j == r)*p[i]-int(i == r)*p[j] for r in range(4)] for i,j in faces]
        for i, j in product(range(6), repeat=2):
            a[p, i, j] = F(sum(x*y for x,y in zip(curl[i], curl[j])), sum(p))
    moments = [F(0), F(0)]
    for x, i, j in product(sites, range(6), range(6)):
        value = sum(a[p,i,j]*(-1)**sum(s*t for s,t in zip(p,x)) for p in sites[1:])/16
        if i == j and not any(x):
            require(value == F(15,32))
        moments[0] += value**2
        moments[1] += value**4
    require(moments[0] == F(45,16))
    print("U(1), 2^4 exact curvature square and fourth sums per site", *moments)
    return float(moments[1])


def u1_fft(L):
    dims = (L,)*4
    grid = np.ogrid[tuple(slice(0,L) for _ in dims)]
    p = [(np.exp((2j*np.pi/L)*k)-1) for k in grid]
    k = sum(np.abs(x)**2 for x in p)
    k[(0,)*4] = 1
    faces = list(combinations(range(4), 2))
    s2 = 0.
    s4 = 0.
    for i,j in faces:
        for v,w in faces:
            z = ((j==w)*p[i]*p[v].conj()-(j==v)*p[i]*p[w].conj()
                 -(i==w)*p[j]*p[v].conj()+(i==v)*p[j]*p[w].conj())
            u = np.fft.ifftn(z/k)
            require(np.max(abs(u.imag)) < 1.e-13)
            s2 += np.sum(u.real**2)
            s4 += np.sum(u.real**4)
    require(abs(s2 - 3*(1-L**(-4))) < 3.e-12)
    w = (1-L**(-4))/2
    c2 = -6*15*w**3/720+(72*w*w*s2+24*s4)/(2*576)
    print(f"U(1), L={L}, finite Gaussian c2={c2:.12g}")
    require(w**3/4+w**4/8 <= c2+1.e-14 and c2 <= 3*w**3/8+1.e-14)
    return s4


def spectral():
    # One exactly solvable periodic lattice in any of its four time directions.
    dims = (5, 6, 7, 8)
    grid = np.ogrid[tuple(slice(0,n) for n in dims)]
    w = [np.sin(np.pi*k/n)**2 for k,n in zip(grid, dims)]
    t = 4*sum(w)
    det = np.sum(np.log(t[t>0]))
    for j,l in enumerate(dims):
        space = sum(u for i,u in enumerate(w) if i != j)
        omega = 2*np.arcsinh(np.sqrt(space[space>0]))
        value = 2*log(l)+np.sum(l*omega+2*np.log(-np.expm1(-l*omega)))
        require(abs(value-det)<2.e-10)
    for D in (101, 10001, 1000001):
        for r in (.25, .5, 1.25):
            for s in (.1, 1., 4.):
                value = 1+(exp(r*s)-1)/D
                require(1 < value <= 1+150/D)
                require(r > 0)
    print("four axes on 5 x 6 x 7 x 8, determinant",format(det, ".12g"))
    print("positive transfer family with 3 distinct outlier slopes: 27 comparisons")


if __name__ == "__main__":
    trial()
    r = u1_exact()
    require(abs(r-u1_fft(2)) < 3.e-14)
    for side in (4, 8, 12, 16):
        u1_fft(side)
    spectral()
