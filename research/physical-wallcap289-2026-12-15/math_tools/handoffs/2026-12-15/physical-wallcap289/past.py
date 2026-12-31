"""Finite checks for WA4–12. Only elementary arithmetic and deterministic sampling."""
from collections import defaultdict
from math import ceil, log2, sqrt
from random import Random

seed = 287291
rng = Random(seed)


def cover():
    # Small surrogate shells. Each row is an actual axial step and transverse edge.
    # Compare a single residue class at a time to keep memory modest.
    n = 0
    for s in [4, 8, 16]:
        js = list(range(s//2, s+1))
        ts = list(range(-s//2, s//2+1))
        rs = range(8*s, 9*s+1)
        for b in (1, s//2):
            # (1) Horizontal strips. After cancelling t multiplicity, retain every r.
            for j in js:
                for residue in range(b):
                    seen = set()
                    for r in rs:
                        for i in range(residue, s, b):
                            for u in range(j):
                                for y in range(i, i+b):
                                    key = (u, -r, y)
                                    assert key not in seen
                                    seen.add(key)
                    n += len(seen)
            # (2) Vertical strips. Fix r. Group by t and residue.
            r = 8*s
            for t in ts:
                for residue in range(b):
                    seen = set()
                    for j in js:
                        for i in range(residue, s, b):
                            for u in range(-r, t):
                                for y in range(i, i+b):
                                    key = (j, u, y)
                                    assert key not in seen
                                    seen.add(key)
                    n += len(seen)
            assert sum(1 for _ in ts) <= len(rs)
    return n


def ordered_paths():
    edges = exchanges = 0
    for _ in range(3600):
        s = 2**rng.randrange(7, 17)
        h = s//64
        j = rng.randrange(s//2-2, 2*s+3)
        t = rng.randrange(-5*s-10, 5*s+11)
        r = rng.randrange(8*s, 9*s+1)
        r2 = rng.randrange(16*s, 18*s+1)
        segments = []
        for m in range(int(log2(h))):
            d = 2**m
            for axis in range(4):
                segments.append((axis, rng.randrange(2*d), d))
        disp = [sum(b for ax, b, _ in segments if ax == a) for a in range(4)]
        assert max(disp) < 2*h
        jp, tp = j-disp[0], t-disp[1]
        assert 3*jp >= s and tp >= -r and -r2 < -r
        # The carrier edge at (j,t) can use horizontal links with lower j.
        assert jp-1 < j
        # Its last vertical leg starts strictly earlier at the same j, if used.
        assert (jp < j) or (tp-1 < t)
        edges += r+jp+(tp+r)+sum(disp)
        # Sort the path backwards. The suffix is merged by axis.
        suffix = [0]*4
        for ax, length, d in reversed(segments):
            assert length < 2*d
            for other in range(ax):
                if length and suffix[other]:
                    assert length*suffix[other] < 4*d*h
                    exchanges += 1
            suffix[ax] += length
        assert suffix == disp
        for shift in (1, 2*h):
            for q in (14*s, 18*s):
                assert 12*s <= q-shift <= q <= 20*s
        # Comparison rectangles between adjacent scales stay off the root.
        assert 8*s <= r <= r2 <= 18*s
    return edges, exchanges


def colours():
    # All relevant rectangles live in the normal shell [s/4, 20s].
    # With period seven, copies at different scales have disjoint normal radii.
    families = defaultdict(list)
    for m in range(7, 80):
        s = 2**m
        families[m % 7].append((s//4, 20*s))
    n = 0
    for f in families.values():
        for i, (a, b) in enumerate(f):
            for c, d in f[i+1:]:
                assert b < c or d < a
                n += 1
    return n


def scalar():
    # WA4 extreme points and WA7 -> WA8 via separate summation orders.
    n = 0
    for _ in range(150):
        weights = [rng.random() for _ in range(180)]
        v = [abs(rng.gauss(0,1)) for _ in weights]
        assert sum(x*y for x,y in zip(weights,v)) <= sum(sorted(v,reverse=True)[:ceil(sum(weights))])
        m = rng.randrange(12, 90)
        L = 1 << m
        M = L/m
        X = defaultdict(float)
        for nu in range(7, m+1):
            z = [rng.random() for _ in range(nu, m+1)]
            mass = sum(z)
            for p, u in enumerate(z, start=nu):
                d = 2**(p-nu)
                X[p,d] = M / sqrt(d) + u / mass * L / 4**nu
                n += 1
        val = sum(sum(sqrt(X[p, 2**k]) for k in range(0, p-6))**2 for p in range(7, m+1))
        assert val < L * (1/(1-2**(-0.25)) + 1/64)**2
    return n


if __name__ == "__main__":
    assert __debug__
    print("seed", seed)
    print("strip rows", cover())
    print("ordered path edges and suffix exchanges", ordered_paths())
    print("disjoint shell pairs", colours())
    print("two-index scalar cells", scalar())
