"""Integer checks for the variable partitions and the stepped Wilson walls."""
from itertools import product
from random import Random


def circle_gaps(points, n):
    seq = sorted(points)
    return [b - a for a, b in zip(seq, seq[1:] + [seq[0] + n])]


def partitions():
    """All winding-one partitions on eight sites and all cost supports."""
    n, m = 8, 2
    paths = []
    for mask in range(1, 1 << n):
        points = [i for i in range(n) if mask >> i & 1]
        gaps = circle_gaps(points, n)
        if max(gaps) <= m:
            paths.append(sum(1 << (m * x + g - 1) for x, g in zip(points, gaps)))
    best, count = n * m, 0
    for hot in range(1 << (n * m)):
        if all(hot & p for p in paths):
            count += 1
            best = min(best, hot.bit_count())
    assert best == m * (m + 1) // 2
    # Pair lengths j and m-j. Starting phases give each directed edge once
    # per role, also when both lengths agree.
    pairs = 0
    for m in range(1, 33):
        n = 4 * m
        cut = {(x, g) for x in range(n) for g in range(1, m+1) if x + g >= n}
        assert len(cut) == m * (m + 1) // 2
        for j in range(1, m + 1):
            first, second = [], []
            for phase in range(m):
                p = [(x, j) for x in range(phase, n, m)]
                q = [((x + j) % n, m - j) for x, _ in p] if j < m else []
                assert sum(g for _, g in p + q) == n
                assert len(cut.intersection(p + q)) == 1
                first.extend(p)
                second.extend(q)
                pairs += 1
            assert sorted(first) == [(x, j) for x in range(n)]
            if j < m:
                assert sorted(second) == [(x, m - j) for x in range(n)]
    print(f"x: {len(paths)} partitions, {count} hitting sets, minimum {best}, "
          f"{pairs} phased cut checks")


def phases():
    """The y circle has period w, not one. Check both costs of SO13."""
    n, r = 8, 2
    pairs = [(x, y) for x in range(n) for y in range(x+1, n)
             if r <= y-x <= n-r]
    # sigma=3, alpha=1/3. A cheap phase has both costs <=1.
    samples, best = 0, n
    for values in product(((1, 1), (1, 4), (4, 1), (4, 4)), repeat=n):
        if any(values[x][1] + values[y][1] + min(values[x][0], values[y][0]) <= 3
               for x, y in pairs):
            continue
        samples += 1
        cheap = [x for x, (u, v) in enumerate(values) if u <= 1 and v <= 1]
        assert not cheap or max(circle_gaps(cheap, n)) > n-r
        best = min(best, n - len(cheap))
    assert best == n - r
    # Dyadic slots of width w/8, r=w/4. Test all endpoint choices.
    w = 8
    centers = (0, 5, 10, 16, 21, 26)
    slots = 0
    for shifts in product((0, 1), repeat=len(centers)):
        gaps = circle_gaps([x+s for x, s in zip(centers, shifts)], 4*w)
        assert min(gaps) >= w // 4 and max(gaps) <= w
        slots += 1
    print(f"y,z: {samples} active cost tables, minimum {best} forced phases, "
          f"{slots} slot endpoint choices")


def net_selection():
    """SO14 selection, including a short closing gap and deletion."""
    # Radius=w/3=4 in lattice units. Candidate points are on the coarser
    # 3-lattice, so minimum and maximum gaps need separate checks.
    n, w, r = 48, 12, 4
    count, largest = 0, 0
    for mask in range(1, 1 << 16):
        pts = [3*i for i in range(16) if mask >> i & 1]
        gaps = circle_gaps(pts, n)
        if max(gaps) > w-r:
            continue
        count += 1
        i = (gaps.index(max(gaps)) + 1) % len(pts)
        lifted = pts[i:] + [x+n for x in pts[:i]]
        chosen = [lifted[0]]
        for x in lifted[1:]:
            if x - chosen[-1] >= r:
                chosen.append(x)
        if chosen[0] + n - chosen[-1] < r:
            chosen.pop()
        while True:
            gaps = circle_gaps(chosen, n)
            assert min(gaps) >= r and max(gaps) <= w
            drop = next((i for i, g in enumerate(gaps) if gaps[i-1]+g <= w), None)
            if drop is None:
                break
            chosen.pop(drop)
        assert len(chosen) <= 2*(n//w)-1
        largest = max(largest, len(chosen))
    print(f"last axis: {count} dense circular sets, largest retained net {largest}")


# The projected tangential supports have three kinds. V represents the two
# remaining directions through a vertex, H and K the two planar edge types.
V, H, K = 0, 1, 2
W, M = 64, 4
N, D = W*M, W//4
COUNT = N // D


def line(x, y, x1, y1):
    assert x == x1 or y == y1
    lo, hi = sorted((x, x1))
    bot, top = sorted((y, y1))
    if y == y1:
        return ({(H, u % N, y % N) for u in range(lo, hi)}
                | {(V, u % N, y % N) for u in range(lo, hi+1)})
    return ({(K, x % N, v % N) for v in range(bot, top)}
            | {(V, x % N, v % N) for v in range(bot, top+1)})


def support(records, axis):
    normal = H if axis == 1 else K
    result = set()
    for record in records:
        result.add(record[axis])
        if record[0] == normal:
            result.add((record[axis] + 1) % N)
    return result


def cells(walls):
    """Glue unit squares across every non-wall edge on the xy torus."""
    labels = {}
    sizes = []
    for x, y in product(range(N), repeat=2):
        if (x, y) in labels:
            continue
        group = len(sizes)
        coords = set(), set()
        pending = [(x, y)]
        while pending:
            u, v = pending.pop()
            if (u, v) in labels:
                assert labels[u, v] == group
                continue
            labels[u, v] = group
            coords[0].add(u)
            coords[1].add(v)
            a, b = (u + 1) % N, (v + 1) % N
            if (K, u, v) not in walls:
                pending.append(((u - 1) % N, v))
            if (K, a, v) not in walls:
                pending.append((a, v))
            if (H, u, v) not in walls:
                pending.append((u, (v - 1) % N))
            if (H, u, b) not in walls:
                pending.append((u, b))
        sizes.append(tuple(N - max(circle_gaps(row, N)) + 1 for row in coords))
    assert len(sizes) == (COUNT // 2)**2 and max(map(max, sizes)) <= W
    # All private links touching a plaquette belong to one cell. Check all
    # six orientations using the projection under the full z,t product.
    for x, y in product(range(N), repeat=2):
        a, b = (x - 1) % N, (y - 1) % N
        if (H, x, y) not in walls:
            assert labels[x, y] == labels[x, b]
        if (K, x, y) not in walls:
            assert labels[x, y] == labels[a, y]
        if (V, x, y) not in walls:
            assert labels[x, y] == labels[a, y] == labels[x, b] == labels[a, b]
        for edge, end in (((H, x, y), (V, (x+1) % N, y)),
                          ((K, x, y), (V, x, (y+1) % N))):
            if edge in walls:
                assert (V, x, y) in walls and end in walls
    return len(sizes)


def bent(mode):
    rng = Random(326 + mode)

    def choose(lo, hi, side):
        if mode == 0:
            return (lo, hi)[side]
        if mode == 1:
            return (hi, lo)[side]
        return rng.randint(lo, hi)

    # One x and y coordinate and a private choice of width for each contact.
    points = {}
    for i, j, s in product(range(COUNT), range(COUNT), range(2)):
        points[i, j, s] = (choose(-4, 4, s), choose(2, 6, s), choose(9, 11, s))

    def contact(i, j, s):
        dx, dy, a = points[i % COUNT, j % COUNT, s]
        return i*D+dx, j*D+s*(D//2)+dy, a

    def first_wall(parity):
        result = set()
        for i, j, s in product(range(parity, COUNT, 2), range(COUNT), range(2)):
            x, _, _ = contact(i, j, s)
            next_x, _, _ = contact(i, j+s, 1-s)
            y = j*D + s*(D//2)
            result |= line(x, y, x, y+D//2)
            result |= line(x, y+D//2, next_x, y+D//2)
        return result

    old = [first_wall(0), first_wall(1)]
    assert support(old[0], 1).isdisjoint(support(old[1], 1))
    total = rects = 0
    for parity, base in enumerate(old):
        full, inner = [set(), set()], [set(), set()]
        private, trials = set(), []
        for i, j in product(range(parity, COUNT, 2), range(COUNT)):
            h, mid = j % 2, (i+1)*D
            xl, yl, al = contact(i, j, 0)
            xr, yr, ar = contact(i+2, j, 1)
            assert xl+al < mid < xr-ar
            elbow = line(mid, yl, mid, yr)
            full[h] |= line(xl, yl, mid, yl) | elbow | line(mid, yr, xr, yr)
            inner[h] |= line(xl+al, yl, mid, yl) | elbow | line(mid, yr, xr-ar, yr)
            for x, y, a, sign in [(xl, yl, al, 1), (xr, yr, ar, -1)]:
                end = x + sign*a
                outer_z = line(x, y-1, x, y+1)
                inner_z = line(end, y-1, end, y+1)
                assert outer_z <= base
                inner[h] |= inner_z
                sides = outer_z | inner_z
                center = line(x, y, end, y) - sides
                assert private.isdisjoint(center)
                private |= center
                # No previously read support is inside this open prism.
                whole = set()
                for t in range(min(x, end), max(x, end)+1):
                    whole |= line(t, y-1, t, y+1)
                for v in range(y-1, y+2):
                    whole |= line(x, v, end, v)
                ends = line(x, y-1, end, y-1) | line(x, y+1, end, y+1)
                trials.append((center, whole - sides - ends))
        assert support(base, 1).isdisjoint(support(inner[0] | inner[1], 1))
        assert support(inner[0], 2).isdisjoint(support(inner[1], 2))
        public = base | inner[0] | inner[1]
        assert private.isdisjoint(public) and full[0] | full[1] <= public | private
        for center, interior in trials:
            assert public.isdisjoint(interior)
            assert interior & private == center
            rects += 1
        for group in full:
            total += cells(base | group)
    return total, rects


if __name__ == "__main__":
    partitions()
    phases()
    net_selection()
    checks = [bent(case) for case in range(4)]
    nc, nr = map(sum, zip(*checks))
    print(f"bent grids: {len(checks)*4} subdivisions, {nc} cells, "
          f"{nr} local separators, {len(checks)*4*6*N*N} plaquette projections")
