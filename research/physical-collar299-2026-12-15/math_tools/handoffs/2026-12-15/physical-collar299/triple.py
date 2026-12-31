"""Check the cuts in Triple.md on a compressed periodic cubical mesh.

Each coordinate keeps all interval endpoints that the proof uses. A
subdivision adds interior vertices. The fourth direction is translation
invariant, so one copy of each positive time edge suffices.
"""
from collections import Counter
from functools import lru_cache
from itertools import product


def verify(M, refine):
    alpha = 4
    delta = 12 * alpha
    w, d = 128 * alpha, 32 * alpha
    n = M * w
    a, c, s = (j * alpha for j in (2, 4, 6))
    p, R, h, q = (j * alpha for j in (3, 5, 6, 8))
    widths = [w, n - w, s, a, 2*q]
    left, rad = 2, 1
    points = [set([0]) for _ in range(3)]

    def mark(axis, *locs):
        points[axis].update(v % n for v in locs)

    x, y, z = 0, 1, 2
    for sign, end in [(1, 0), (-1, w)]:
        for length in (0, a, c, s, delta, s-alpha, s+alpha):
            mark(x, end+sign*length)
        mark(x, end-alpha, end+alpha)
        mark(y, end, end-alpha, end+alpha, end+sign*delta)
    for length in (0, d, alpha, p, p-alpha, p+alpha, R, h, q,
                   q-alpha, q+alpha):
        mark(z, length, -length)
    for width in widths:
        mark(x, width, left, width-left)
    for station in (-alpha, 0, alpha):
        mark(y, station, station-rad, station+rad)
    if refine:
        for coords in points:
            old = sorted(coords) + [n]
            coords.update((u+v)//2 for u,v in zip(old,old[1:]) if v-u > 1)
    pts = [sorted(axis) for axis in points]
    # Four orientations, then x,y,z in lexicographic order. All set
    # operations below use bit sets. Each one-axis predicate is repeated
    # over all transverse coordinates without constructing a 4-D volume.
    sizes = (4, *(len(v) for v in pts))
    volume = sizes[1]*sizes[2]*sizes[3]
    ALL = (1 << (4*volume))-1

    @lru_cache(None)
    def seg(axis, start, stop):
        """Entire edge support lies in forward arc [start, stop]."""
        assert start % n in points[axis] and stop % n in points[axis]
        assert 0 <= stop-start < n
        lower = 1
        for size in sizes[axis+2:]:
            lower *= size
        stride = len(pts[axis])*lower
        cycles = ((1 << volume)-1)//((1 << stride)-1)
        result = 0
        vals = pts[axis]
        for direction in range(4):
            row = 0
            for j, v in enumerate(vals):
                length = ((vals[(j+1)%len(vals)]-v) % n
                          if direction == axis else 0)
                if (v-start)%n+length <= stop-start:
                    row |= ((1 << lower)-1) << (j*lower)
            result |= (row*cycles) << (direction*volume)
        return result

    def wall(axis, *locs):
        result = 0
        for v in locs:
            result |= seg(axis, v, v)
        return result

    def disjoint(*sets):
        mask = 0
        for edges in sets:
            assert not edges & mask
            mask |= edges
        return mask

    tally = Counter()

    def rectangle(u, lo, hi, v, mid, r, chosen, condition, opponent, phase):
        """Verify T3 including all time and boundary edge conventions."""
        side = wall(u, lo, hi) & seg(v, mid-r, mid+r)
        caps = wall(v, mid-r, mid+r) & seg(u, lo, hi) & ~side
        inner = seg(u, lo, hi) & seg(v, mid-r, mid+r) & ~(side | caps)
        centre = wall(v, mid) & inner
        disjoint(chosen, condition, opponent)
        assert side and caps and chosen and opponent
        assert not side & ~condition
        assert not chosen & ~centre
        assert not condition & inner & ~centre
        assert not opponent & inner
        tally[phase, hi-lo, r] += 1

    def group(u, bounds, v, centres, variables, given, opponent, phase):
        used = 0
        for start, stop in bounds:
            for station in centres:
                part = variables & wall(v, station) & seg(u, start, stop)
                rectangle(u, start, stop, v, station, alpha, part,
                          given | used, opponent, phase)
                used = disjoint(part, used)
        assert used == variables

    X = wall(x, 0, w)
    Y = wall(y, 0, w)
    H = X & seg(y, 0, w) | Y & seg(x, 0, w)
    column = seg(x, 0, w) & seg(y, 0, w) & ~H
    assert not column & (X | Y)
    away = seg(x, delta, w-delta) | seg(y, delta, w-delta)
    U = column & away & wall(z, 0)
    B = column & away & wall(z, -d, d)
    assert column & ~away & wall(z, 0)
    G = Y & seg(x, c, w-c)
    D = Y & ~(G | X)
    Xb = X & seg(z, h, n-h)
    Xa = X & ~Xb
    K = Xb | G
    Z = Y & seg(z, -R, R)
    E = Z & ~G
    W = (U & seg(x, a, w-a)) | (wall(x, a, w-a) & seg(z, -alpha, alpha))
    V = U & ~W
    assert disjoint(Xa, Xb, G, D) == X | Y
    disjoint(W, V, B, X, G)
    assert E & W and not E & ~(Xa | D)
    assert Z & (K | E) == Z
    assert W | V == W | U

    # Linear identities of log marginal densities in T5 and T6.
    formal = Counter()

    def add(multiplier, A, B, C):
        disjoint(A, B, C)
        for block, sign in [(A|B|C, 1), (C, 1), (A|C, -1), (B|C, -1)]:
            formal[block] += sign*multiplier

    add(1, U, B, X | Y)
    add(-1, D, B, X | G | U)
    add(-1, V, B, X | G | W)
    add(-1, Xa, B, K | W)
    add(-1, W, B, K)
    add(1, Xa | D, B, K)
    add(1, W & ~U, B, X | G | U)
    assert not any(formal.values())
    formal.clear()
    add(1, W, B, K)
    add(-1, Xa | D, B, K)
    add(-1, W & ~E, B, K | E)
    add(1, E & ~W, B, K | W)
    add(1, (Xa | D) & ~E, B, K | E)
    assert not any(formal.values())

    arcs = [(0, w), (w, n)]
    Din = D & seg(x, 0, w)
    Px = wall(x, s, w-s) & ~G
    group(y, arcs, x, (s, w-s), Px, X | G, Din, "T5.1a")
    group(x, [(0,s), (w-s,w)], y, (0,w), Din, X | G | Px,
          (U | B) & ~Px, "T5.1b")
    group(x, [(0,a), (w-a,w)], z, (0,), V, X | G | W, B, "T5.2")
    Pz = wall(z, -q, q) & ~Xb
    group(x, arcs, z, (-q,q), Pz, Xb, Xa, "T5.3a")
    group(z, [(-q,q)], x, (0,w), Xa, Xb | Pz, (W | G | B) & ~Pz, "T5.3b")
    Pp = wall(z, -p, p) & ~Z
    assert not (W & ~E) & ~seg(z, -p, p)
    assert not ((K | E | B) & ~Z) & ~seg(z, R, n-R)
    group(y, arcs, z, (-p,p), Pp, Z, W & ~E, "T6")
    by_width = Counter()
    for (phase, width, radius), count in tally.items():
        assert radius == alpha
        by_width[width] += count
    assert by_width == Counter({w: 6, n-w: 6, s: 4, a: 2, 2*q: 2})

    for width in widths:
        Hf = wall(x, 0, width)
        Hs = Hf & seg(y, -alpha, alpha)
        sides = [(0, left), (width-left, width)]
        strips = {}

        def pieces(station):
            raw = seg(x, 0, width) & wall(y, station) & ~Hf
            helper = wall(x, left, width-left) & seg(y, station-rad, station+rad)
            keep = raw & seg(x, left, width-left) | helper
            for lo, hi in sides:
                strips[station, lo] = raw & seg(x, lo, hi) & ~keep
            assert disjoint(keep, *(strips[station,lo] for lo,hi in sides)) == raw | helper
            return raw, keep

        _, U0 = pieces(0)
        Jm, Um = pieces(-alpha)
        Jp, Up = pieces(alpha)
        given = Hs | U0
        for lo, hi in sides:
            A = strips[0,lo]
            rectangle(x, lo, hi, y, 0, rad, A, given, Jm | Jp, "T7")
            given |= A
        given = Hf | Um | Up
        for station, (lo,hi) in product([-alpha,alpha], sides):
            A = strips[station,lo]
            rectangle(x, lo, hi, y, station, rad, A, given, U0, "T7")
            given |= A
        assert not (U0 | Um | Up) & ~seg(x, left, width-left)
        assert not U0 & ~seg(y, -rad, rad)
        assert not (Um | Up) & ~seg(y, alpha-rad, n-alpha+rad)
    assert tally["T7",left,rad] == 6*len(widths)
    print(f"M={M} refine={int(refine)} edges={4*volume} T5+T6 identities=2"
          f" T3 in T1={sum(by_width.values())} T3 in T7={tally['T7',left,rad]}"
          " OK")


if __name__ == "__main__":
    for mesh in [4, 8]:
        for subdivision in [False, True]:
            verify(mesh, subdivision)
