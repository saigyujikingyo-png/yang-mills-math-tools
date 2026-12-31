"""Check LC2 support, non-abelian ring identity, and LC4–5 scalar recurrence."""
from math import ceil, sqrt
import numpy as np

from pathlib import Path
from runpy import run_path

_q = run_path(str(Path(__file__).with_name("radial.py")))
prod, conj, norm2, unit = (_q[k] for k in ("prod", "conj", "norm2", "unit"))

rng = np.random.default_rng(287292)


def ring():
    # The three rectangles between radii r and floor(r/2).
    m, width = 46, 13
    j, t = unit((2,m+1,2*m+1,width))
    def P(a, t0, t1, direction, forward=True):
        data = j[:a,t0+m] if direction == "j" else t[a,t0+m:t1+m]
        return prod(data) if forward else prod(conj(data[::-1]))
    def R(u, v, p, q):
        assert u < v and p < q
        return prod((prod(j[u:v,p+m]), P(v,p,q,"t"),
                     prod(conj(j[u:v,q+m][::-1])),P(u,p,q,"t",False)))
    def path(v):
        return prod((P(v,-v,0,"j"), P(v,-v,v,"t"), P(v,v,0,"j",False)))
    def D(q):
        return np.sqrt(norm2(q-np.array([1,0,0,0])))
    n = 0
    for r in range(2,m+1):
        v = r//2
        N = np.sqrt(norm2(P(0,-r,r,"t")-path(r)))
        W = np.sqrt(norm2(P(0,-v,v,"t")-path(v)))
        D1 = D(R(0,r,-r,-v))
        D2 = D(R(v,r,-v,v))
        D3 = D(R(0,r,v,r))
        assert (N <= W+D1+D2+D3+1e-12).all()
        assert np.max(np.abs(N-D(R(0,r,-r,r)))) < 1e-12
        # Check each intermediate replacement, so the orientation matters.
        b = P(0,-r,-v,"t")
        e = P(0,v,r,"t")
        y = prod((b,P(r,-v,0,"j"),P(r,-v,r,"t"),P(r,r,0,"j",False)))
        z = prod((b,P(r,-v,0,"j"),P(r,-v,v,"t"),P(r,v,0,"j",False),e))
        for left, right, dist in ((path(r),y,D1),(y,z,D3),(z,prod((b,path(v),e)),D2)):
            assert np.max(np.abs(np.sqrt(norm2(left-right))-dist)) < 1e-12
        n += 3*width
    return n


def support():
    arc_sizes = n = 0
    points = set()
    for s in (1, 2, 4, 8, 16):
        w = ceil(sqrt(s))
        for r in range(8*s, 9*s+1):
            if s>1:
                assert 8*(s//2) <= r//2 <= 9*(s//2)
            P = {(j,t) for j in range(r+1) for t in (-r,r)}
            P.update((r,t) for t in range(-r,r+1))
            assert len(P) == 4*r+1
            assert points.isdisjoint(P)
            points.update(P)
            arc_sizes += len(P)
            assert all(max(abs(t), j)==r for j,t in P)
            for step in (12*s, 20*s):
                assert step*(2*w+1) <= 100*s**1.5
                assert step*(2*w+4*r/w) <= 800*s**1.5
                n += 1
    return arc_sizes,n


def tails():
    n = 0
    for _ in range(100):
        m = rng.integers(6,120)
        Z = np.abs(rng.standard_normal(size=m))
        T = Z.copy()
        for l in range(1,m):
            T[l] += T[l-1]/2
        H = (T*T)[::-1].cumsum()[::-1]
        K = (Z*Z)[::-1].cumsum()[::-1]
        for s in range(m):
            weights = 0.5**np.arange(s+1)
            bound = 2*(K[s::-1]@weights+K[0]*0.5**s)
            assert H[s] <= bound + 1e-10
            expected = 2**(np.arange(s+1, dtype=float)/2)
            assert expected@weights + 0.5**(s/2) <= 1/(1-2**(-0.5)) + 1e-12
            n += 1
    return n


if __name__ == "__main__":
    assert __debug__
    print("seed", 287292, "and quaternion utility seed", 287290)
    print("ring replacements", ring())
    print("arc vertices and variance scales", support())
    print("weighted dyadic recurrences", tails())
