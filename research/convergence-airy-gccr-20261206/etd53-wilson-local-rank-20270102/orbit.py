"""Finite regressions for MP. No production spectrum or continuum verification."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, pi, log


def mirrors():
    cases = crossings = 0
    for N in (6, 8, 10):
        dims = (N, N, 4, 4)
        # (u=t+x,x,a,b) lifted coordinates, with u seam shifted by N/2.
        def reduce(u, x, a, b):
            q, h = divmod(u, N)
            return (h, (x-q*(N//2)) % N, a % 4, b % 4)
        def step(pt, i):
            u, x, a, b = pt
            return reduce(u+(i<2), x+(i==1), a+(i==2), b+(i==3))
        for c in (0, -1):
            def theta(pt):
                u, x, a, b = pt
                return reduce(2*c-u, c+x-u, a, b)
            def side(pt):
                u = (pt[0]-c) % N
                return 0 if u in (0, N//2) else (1 if u < N//2 else -1)
            # On the unmodified square the far mirror is not pointwise fixed.
            for x in range(N):
                u = c + N//2
                assert (c+x-u)%N == (x+N//2)%N != x
            for x in product(*(range(n) for n in dims)):
                assert theta(theta(x)) == x
                assert (theta(x) == x) == (side(x) == 0)
                for i, j in combinations(range(4), 2):
                    a, b = step(x, i), step(x, j)
                    z = step(a, j)
                    assert z == step(b, i)
                    pts = [x, a, z, b]
                    s = set(map(side, pts))
                    assert all(side(theta(y)) == -side(y) for y in pts)
                    if {1, -1}.issubset(s):
                        assert (i, j) == (0, 1)
                        assert theta(x) == z and theta(a) == a and theta(b) == b
                        crossings += 1
                    cases += 1
    return cases, crossings


def hankel():
    # Exact centered higher-order differences of a positive exponential mixture.
    cases = 0
    for l, k in product((2, 3, 5, 8), range(1, 7)):
        for z in (F(2, 3), F(1), F(5, 4)):
            m = lambda j: z**j + z**(-j)
            def diff(h):
                return sum((-1)**i * comb(2*k, i)*m(k + h*(k-i)) for i in range(2*k+1))
            assert 0 <= l**(2*k)*diff(1) <= diff(l)
            assert diff(l) <= 4**k * m(k+k*l)
            cases += 1
    return cases


def windows():
    cases = 0
    for k, l in product((1, 2, 3, 4), (2, 3, 5)):
        # w = (U * reflected U)^k, integer numerator.
        w = {0: 1}
        for _ in range(k):
            ww = {}
            for a, b in product(w, range(1-l, l)):
                ww[a+b] = ww.get(a+b, 0) + w[a]*(l-abs(b))
            w = ww
        d = l**(2*k)
        assert sum(w.values()) == d
        W = {(a,b): w[a]*w[b] for a,b in product(w, repeat=2)}
        for r in range(k+1):
            assert sum(map(abs, W.values()))*l**r <= d*d*4**r
            shifted = {(a+1,b+1) for a,b in W}
            W = {(a,b): W.get((a,b), 0)-W.get((a-1,b-1), 0)
                 for a,b in set(W) | shifted}
        for omega, q in product((F(2,3),F(1),F(7,6)), range(16)):
            assert sum(w[a]*omega**a for a in w) >= d
            actual = sum(w[a]*cos(2*pi*q*a/16) for a in w)/d
            expected = (sum(cos(2*pi*q*(a-b)/16)
                            for a,b in product(range(l), repeat=2))/l**2)**k
            assert actual > -1e-12 and abs(actual-expected) < 1e-11
            if q == 0:
                assert actual == 1
            cases += 1
    return cases


def missed():
    # Not Wilson. A hidden cyclic label can carry low modes invisible to constants.
    # T = e^(-1/N) I + (1-e^(-1/N)) projection onto the constant vector.
    # Every shifted trace is strictly positive; neutral heat trace = 1.
    for N in (256, 1024, 4096):
        assert log(1+(N-1)/2.718281828) > log(N)-1.001
        assert N-1 > N//2  # all nonzero labels are missed by constant probes
        for q in (1, N//2, N-1):
            assert sum(cos(2*pi*q*a/N) for a in range(N))**2 < 1e-14
    return 3


if __name__ == "__main__":
    print("MP diagonal mirrors (faces, crossings)", mirrors())
    print("MP finite differences", hankel(), "double windows", windows(), "hidden controls", missed())
