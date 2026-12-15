"""Nonuniform finite tables for LK2--LK8. Python integers except where marked."""
from itertools import product
from math import prod
from random import Random
from pathlib import Path
import runpy


def pair(N, rng):
    q = [[rng.randrange(0, 10) for _ in range(N)] for _ in range(N)]
    m = {(a, b): q[a][b]+q[b][a] for a, b in product(range(N), repeat=2)}
    p = [sum(m[a,b] for b in range(N)) for a in range(N)]
    z = sum(p)
    assert z
    d = {(a,b): z*v - p[a]*p[b] for (a,b),v in m.items()}
    return m, p, d, z


def laws(seed, N):
    rng = Random(seed)
    m, p, d, z = pair(N,rng)
    words = tuple(d)
    rows = tuple(range(N))
    f = [rng.choice([-1,1]) for _ in rows]
    s = {b: sum(d[a,b]*f[a] for a in rows) for b in rows}
    g = [(s[b] > 0) - (s[b] < 0) for b in rows]
    fc = [z*x-sum(p[a]*f[a] for a in rows) for x in f]
    assert sum(t*u for t,u in zip(p,fc)) == 0
    # LK2 before taking a square, scale z^2.
    h = {(a,b): rng.randrange(-1,2) for a,b in words}
    value = sum(m[a,b]*m[c,e]*(h[a,b]+h[c,e]-h[a,e]-h[c,b])
                for (a,b),(c,e) in product(words,repeat=2))
    assert value == 2*sum(d[w]*h[w] for w in words)
    k = {w: rng.randrange(-3,4) for w in words}
    # Rearranged two-copy Z scaled by z^4. Test all three residual types.
    Z = {(a,c,b,e): z*z*m[a,b]*m[c,e]-p[a]*p[b]*p[c]*p[e]
         for (a,b),(c,e) in product(words,repeat=2)}
    assert sum(v*fc[a]*g[c]*g[b]*fc[e] for (a,c,b,e),v in Z.items()) == (
        z*sum(abs(t) for t in s.values()))**2
    left = sum(v*h[a,c]*g[b]*fc[e] for (a,c,b,e),v in Z.items())
    assert left == z*z*sum(m[a,b]*g[b]*h[a,c]*d[c,e]*f[e] for a,c,b,e in Z)
    right = sum(v*fc[a]*g[c]*k[b,e] for (a,c,b,e),v in Z.items())
    assert right == z*z*sum(m[c,e]*g[c]*k[b,e]*d[a,b]*f[a] for a,c,b,e in Z)
    both = sum(v*h[a,c]*k[b,e] for (a,c,b,e),v in Z.items())
    assert both == sum((z*d[a,b]*m[c,e]+p[a]*p[b]*d[c,e])*h[a,c]*k[b,e]
                       for a,c,b,e in Z)
    # LK6 for input d scaled by z^2. Raise both sides to the sixth power.
    l = sum(map(abs,d.values()))
    costs = [sum(abs(sum(d[a,b]*h[a,c] for a in rows)) for b in rows) for c in rows]
    measured = sum(abs(sum(d[a,b]*d[c,e]*h[a,c] for a,c in words)) for b,e in words)
    star6 = sum(abs(d[c,e])*costs[c]**6 for c,e in words)
    assert measured**6 <= l**5 * star6
    assert all(sum(abs(d[c,e]) for e in rows) <= 2*p[c]*z for c in rows)
    return int(bool(l))


def telescope(seed):
    rng = Random(seed)
    coords = list(product(range(2),repeat=6))
    matrices = []
    # A0,A1 and B1,B2 projections overlap the single slots.
    for subset in [(0,2),(3,5)]+[(i,) for i in range(6)]:
        n = 2**len(subset)
        v = [1] + [rng.randrange(-2,3) for _ in range(n-1)]
        h = [1] + [0]*(n-1)
        for i in range(n):
            for j in range(n):
                q = int(i==j) - v[i]*h[j]
                assert q == sum((int(i==k)-v[i]*h[k])*(int(k==j)-v[k]*h[j]) for k in range(n))
        matrices.append((subset,v,h))

    def apply(op,x):
        subset,v,h = op
        out = {}
        for w in coords:
            key = list(w)
            a = 0
            for i in subset:
                a = 2*a+w[i]
                key[i] = 0
            out[w] = x[w]-v[a]*x[tuple(key)]
        return out

    _,_,d,_ = pair(2,rng)
    x = {w:prod(d[w[i],w[i+1]] for i in (0,2,4)) for w in coords}
    y = x.copy()
    for M in matrices[::-1]:
        y = apply(M,y)
    saved = y.copy()
    for b,M in enumerate(matrices):
        u = apply(M,x)
        u = {w:x[w]-u[w] for w in coords}
        for N in matrices[:b][::-1]:
            u = apply(N,u)
        saved = {w:saved[w]+u[w] for w in coords}
    assert saved == x
    return len(coords)


def main():
    count = sum(laws(1946+j, n) for n in (2,3,4,5) for j in range(300))
    assert count > 1100
    tests = sum(telescope(2900+i) for i in range(87))
    # LK7 all entries use common denominator 100.
    n = 0
    for r, x in product(range(201), range(201)):
        # x denotes l, r bounds the remainder. In the second case test
        # l^7 <= 64((l^3-r)/l^(11/6))^6 after clearing denominators.
        if x**3 <= 20000*r:
            assert x**7 <= 32*r*100**6
        else:
            assert x**18 <= 64*(x**3-10000*r)**6
        n += 1
    print("LK2--8, nonzero tables / 1200, telescoped cells, scalar tests:", count, tests, n)


if __name__ == "__main__":
    main()

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    runpy.run_path(str(here/"collision.py"),run_name="__main__")
    for name in ("thick","test","direct"):
        runpy.run_path(str(here.parent/("physical-"+name+"124")/"check.py"),run_name="__main__")
