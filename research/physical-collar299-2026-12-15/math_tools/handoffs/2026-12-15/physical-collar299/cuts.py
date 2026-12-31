"""Check Angle.md on original-edge records on a compressed periodic cubical mesh.

Each coordinate keeps all interval endpoints that the proof uses. A
subdivision adds interior vertices. The fourth direction is translation
invariant, so one copy of each positive time edge suffices.
"""
from collections import Counter
from functools import lru_cache
from itertools import product

# Bit-set mesh and the marginal-log test adapted from triple.py.


def verify(M, refine, depth, mixed):
    alpha = 4
    delta = (10 if mixed else 12) * alpha
    radius = depth
    w, d = 128 * alpha, 32 * alpha
    n = M * w
    a, c, s = (j * alpha for j in (2, 4, 6))
    p, R, h, q = (j * alpha for j in (5, 7, 8, 10))
    points = [set([0]) for _ in range(3)]

    def mark(axis, *locs):
        points[axis].update(v % n for v in locs)

    x, y, z = 0, 1, 2
    for sign, end in [(1, 0), (-1, w)]:
        for length in (0, a, c, s, delta, s-alpha, s+alpha):
            mark(x, end+sign*length)
        mark(x, end-alpha, end+alpha)
        mark(y, end, end-alpha, end+alpha, end+sign*delta)
    for length in (0, d, alpha, 2*alpha, 3*alpha, p, p-alpha, p+alpha, R, h, q,
                   q-alpha, q+alpha):
        mark(z, length, -length)
    for station in (-d, 0, d):
        mark(z, station-radius, station+radius)
    if mixed:
        for width in [10*alpha, 11*alpha, 12*alpha]:
            for axis in (x,y):
                mark(axis, width, w-width)
        for station in (-d,0,d):
            for rr in (2,4):
                mark(z, station-rr, station+rr)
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

    # DLR partition by complete side walls and both transverse caps.
    def tube(lo_x, hi_x, lo_y, hi_y, station, radius):
        cross = seg(x, lo_x, hi_x) & seg(y, lo_y, hi_y)
        sides_xy = cross & (wall(x, lo_x, hi_x) | wall(y, lo_y, hi_y))
        sides = sides_xy & seg(z, station-radius, station+radius)
        private = cross & ~sides_xy
        mid = private & wall(z, station)
        ends = private & wall(z, station-radius, station+radius)
        inside = private & seg(z, station-radius, station+radius) & ~ends
        assert mid and sides and ends
        disjoint(inside, sides, ends)
        return mid, sides, ends, inside

    augmented, tubes, corners = {}, {}, {}
    for location, station in enumerate((-d, 0, d)):
        raw = column & wall(z, station)
        extra, pieces = 0, 0
        for j, corner in enumerate(product([0,1], repeat=2)):
            length = delta + ((location+j)%3)*alpha if mixed else delta
            rr = 6-depth if mixed and (j+location)%2 else radius
            spans = [(0,length),(w-length,w)]
            box = tuple(spans[u] for u in corner)
            data = tube(*box[0], *box[1], station, rr)
            tubes[station, box] = data
            pieces = disjoint(pieces, data[0])
            extra |= data[1] & ~H
        if not mixed:
            assert raw & ~away == pieces
        kept = (raw & ~pieces) | extra
        assert disjoint(kept, pieces) == raw | extra
        assert not kept & ~away
        assert not kept & (X|Y)
        augmented[station] = kept
        corners[station] = pieces

    U = augmented[0]
    B = disjoint(augmented[-d], augmented[d])
    Cn = disjoint(corners[-d], corners[d])
    for stations, given, opp in [([0], H|U, B|Cn), ([-d,d], H|B, U)]:
        for (station, _), (mid, side, end, inside) in tubes.items():
            if station not in stations:
                continue
            disjoint(given, mid, opp)
            assert not side & ~given
            assert not (given|opp) & inside
            given |= mid
            tally["cube",0,0] += 1
    assert tally["cube",0,0] == 12
    G = Y & seg(x, c, w-c)
    D = Y & ~(G | X)
    Xb = X & seg(z, h, n-h)
    Xa = X & ~Xb
    K = Xb | G
    Z = Y & seg(z, -R, R)
    E = Z & ~G
    W = (U & seg(x, a, w-a)) | (wall(x, a, w-a) & seg(z, -3*alpha, 3*alpha))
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

    previous = 0
    for lo, hi in [(0,a),(w-a,w)]:
        inside = seg(x,lo,hi) & seg(z,-2*alpha,2*alpha)
        side = inside & wall(x,lo,hi)
        sep = inside & wall(z,-2*alpha,2*alpha) & ~side
        inside &= ~(sep|side)
        given = X|G|W|previous
        part = V & seg(x,lo,hi)
        assert part and not part & ~inside
        assert not side & ~given and not (given|B) & inside
        group(x,[(lo,hi)],z,(-2*alpha,2*alpha),sep,given,part,"A.2")
        previous = disjoint(previous, part)
    assert previous == V
    Pz = wall(z, -q, q) & ~Xb
    group(x, arcs, z, (-q,q), Pz, Xb, Xa, "T5.3a")
    group(z, [(-q,q)], x, (0,w), Xa, Xb | Pz, (W | G | B) & ~Pz, "T5.3b")
    Pp = wall(z, -p, p) & ~Z
    assert not (W & ~E) & ~seg(z, -p, p)
    assert not ((K | E | B) & ~Z) & ~seg(z, R, n-R)
    group(y, arcs, z, (-p,p), Pp, Z, W & ~E, "T6")
    by_width = Counter()
    for (phase, width, radius), count in tally.items():
        if phase == "cube":
            continue
        assert radius == alpha
        by_width[width] += count
    assert by_width == Counter({w: 6, n-w: 6, s: 4, a: 4, 2*q: 2})


    print(f"M={M} subdivision={int(refine)} r/alpha={depth/alpha} mixed={int(mixed)}"
          f" edges={4*volume} identities=2 Q=12 R={sum(by_width.values())} OK")


if __name__ == "__main__":
    for data in product((4,8),(False,True),(2,4),(False,True)):
        verify(*data)
