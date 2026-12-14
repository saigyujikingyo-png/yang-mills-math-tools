"""Exact finite regression tests for the algebra in README.md.

Read-only.  The S3 examples are finite checks, not the Lie group limit.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import comb, isqrt
from pathlib import Path
import re


# Permutations act on column vectors, with p*q applying q first.
GROUP = list(permutations(range(3)))
G = range(len(GROUP))
IDENTITY = GROUP.index((0, 1, 2))
MUL = [[GROUP.index(tuple(p[j] for j in q)) for q in GROUP] for p in GROUP]
INV = [row.index(IDENTITY) for row in MUL]
REP = [[[int(p[j] == i) for j in range(3)] for i in range(3)] for p in GROUP]


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def trace_product(a, b):
    return sum(x * b[j][i] for i, row in enumerate(a) for j, x in enumerate(row))


def combine(*terms):
    n = len(terms[0][1])
    return [[sum(c * a[i][j] for c, a in terms) for j in range(n)] for i in range(n)]


def weighted_rep(counts):
    return combine(*[(count, REP[g]) for g, count in enumerate(counts)])


def test_partial_projector():
    # One transverse chain of two links and three vertices. P averages the
    # full gauge orbit. PB averages the middle vertex only. Both are scaled.
    states = list(product(G, repeat=2))
    idx = {a: i for i, a in enumerate(states)}
    n = len(states)
    m = len(GROUP)
    assert any(MUL[p][q] != MUL[q][p] for p, q in states)
    for p, q in states:
        assert matmul(REP[p], REP[q]) == REP[MUL[p][q]]
    path = [MUL[p][q] for p, q in states]
    p_all = [[1] * n for _ in states]
    p_mid = [[int(a == b) for a in path] for b in path]
    kernel = [[(1 + 2 * (x == u)) * (1 + 2 * (y == v))
               for u, v in states] for x, y in states]
    for proj, d in ((p_mid, m), (p_all, n)):
        assert matmul(proj, proj) == combine((d, proj))
        assert matmul(proj, kernel) == matmul(kernel, proj)
    assert matmul(p_mid, p_all) == combine((m, p_all))

    powers = [None, kernel]
    for _ in range(6):
        powers.append(matmul(powers[-1], kernel))

    def twisted_trace(mat, g):
        a, b, c = g
        return sum(mat[i][idx[MUL[MUL[a][x]][INV[b]], MUL[MUL[b][y]][INV[c]]]]
                   for i, (x, y) in enumerate(states))

    partial = full = None
    tests = mismatches = 0
    for length in (3, 4, 5, 6, 7):
        top = powers[length]
        ratio = F(n * trace_product(top, p_mid), m * trace_product(top, p_all))
        pinned = sum(twisted_trace(top, (IDENTITY, b, IDENTITY)) for b in G)
        unpinned = sum(twisted_trace(top, g) for g in product(G, repeat=3))
        assert ratio == F(m * m * pinned, unpinned) >= 1
        for steps in range(1, length):
            # The same real endpoint observable at repeated steps.
            diagonal = [2 if GROUP[u][0] == 0 else 3 for u in path]
            tilted = [[diagonal[i] * v * (6 // diagonal[j]) for j, v in enumerate(row)]
                      for i, row in enumerate(kernel)]
            assert matmul(p_mid, tilted) == matmul(tilted, p_mid)
            t_mid = matmul(matmul(p_mid, tilted), p_mid)
            t_full = matmul(matmul(p_all, tilted), p_all)
            if steps == 1:
                raw, partial, full = tilted, t_mid, t_full
            else:
                raw = matmul(raw, tilted)
                partial = matmul(partial, t_mid)
                full = matmul(full, t_full)
            suffix = matmul(p_all, powers[length - steps])
            value = trace_product(raw, suffix)
            assert trace_product(partial, suffix) == value * m ** (2 * steps)
            # The full Gauss projection in the middle loses the open path.
            if trace_product(full, suffix) != value * n ** (2 * steps):
                mismatches += 1
            tests += 1
    assert mismatches > 0
    return tests, mismatches


def test_moving_projectors():
    # Three directed intervals, each leaving a different endpoint pair.
    # Endpoints do not meet at adjacent times between different intervals.
    from random import Random
    rng = Random(103)
    states = list(product(G, repeat=2))
    idx = {a: i for i, a in enumerate(states)}
    mat = [[(1+2*(a == x))*(1+2*(b == y)) for a, b in states] for x, y in states]
    one = [IDENTITY]*3

    def path(x, u, v):
        assert 0 <= u < v <= 2
        return x[u] if v == u+1 else MUL[x[0]][x[1]]

    def gauge(x, g):
        return tuple(MUL[MUL[g[a]][x[a]]][INV[g[a+1]]] for a in range(2))

    def potential(g):
        return 2 if GROUP[g][0] == 0 else 3

    def plain(x, a):
        return tuple(mat[idx[x[j]]][idx[gauge(x[(j+1) % len(x)], a[j])]]
                     for j in range(len(x)))

    def observed(x, a, intervals):
        values = []
        for i, end, u, v in intervals:
            left = right = IDENTITY
            for j in range(i, end):
                left = MUL[left][a[j][u]]
                right = MUL[right][a[j][v]]
            y = path(x[end], u, v)
            values.append((path(x[i], u, v), MUL[MUL[left][y]][INV[right]]))
        return values

    @lru_cache(maxsize=None)
    def step(ends):
        # Scale by |G|^(3-|ends|) and by 6 for the conjugated kernel.
        proj = [[0] * len(states) for _ in states]
        for g in product(G, repeat=3):
            if any(g[v] != IDENTITY for v in ends):
                continue
            for row, x in enumerate(states):
                proj[row][idx[gauge(x, g)]] += 1
        tilt = [potential(path(x, *ends)) if ends else 2 for x in states]
        kernel = [[tilt[i]*val*(6//tilt[j]) for j, val in enumerate(r)]
                  for i, r in enumerate(mat)]
        bare = matmul(mat, proj)
        active = matmul(kernel, proj)
        scale = len(GROUP)**(3 - len(ends))
        assert active == matmul(proj, kernel)
        assert matmul(proj, active) == combine((scale, active))
        return bare, active, scale

    def ordered(mats):
        value = mats[0]
        for x in mats[1:]:
            value = matmul(value, x)
        return sum(row[i] for i, row in enumerate(value))

    changes = traces = 0
    for length in (8, 9, 11):
        intervals = [(0, 2, 0, 1), (3, 5, 1, 2), (6, length-1, 0, 2)]
        ends = [()] * length
        for start, stop, u, v in intervals:
            for j in range(start, stop):
                ends[j] = (u, v)
        data = list(map(step, ends))
        scale = 1
        for _, _, d in data:
            scale *= d
        bare = F(ordered([d[0] for d in data]), scale)
        fixed = F(ordered([step(())[0]]*length), step(())[2]**length)
        assert bare == fixed
        tilted = F(ordered([d[1] for d in data]), scale * 6**length)
        assert tilted > bare
        traces += 1

        for _ in range(100):
            x = [rng.choice(states) for _ in range(length)]
            a = [tuple(rng.choice(G) for _ in range(3)) for _ in range(length)]
            g = [one.copy() for _ in range(length)]
            for start, stop, u, v in intervals:
                for j in range(start, stop):
                    for w in (u, v):
                        g[j+1][w] = MUL[g[j][w]][a[j][w]]
            x1 = [gauge(x[j], g[j]) for j in range(length)]
            a1 = [tuple(MUL[MUL[g[j][w]][a[j][w]]][INV[g[(j+1) % length][w]]]
                        for w in range(3)) for j in range(length)]
            assert all(a1[j][w] == IDENTITY for j in range(length) for w in ends[j])
            assert observed(x, a, intervals) == observed(x1, a1, intervals)
            assert plain(x, a) == plain(x1, a1)
            changes += 1
    return changes, traces


def test_half_kernel():
    # g(z) = w*z. Compare log Gaussian integrals at both relative signs.
    tests = 0
    for beta, i, j, w, sign, other in product((1, 3, 11), range(-3, 4), range(-3, 4),
                                                range(-4, 5), (-1, 1), (-1, 1)):
        x, y = F(i, 3), F(j, 5)
        exponent = (-beta * (x*x + y*y) / 2 + w * (sign*x + other*y)
                    - F(w*w, 2*beta)
                    + (beta*(x+y) - F(sign + other, 2)*w)**2 / (2*beta))
        goal = beta*x*y
        if sign != other:
            goal += sign*w*(x-y) - F(w*w, 2*beta)
        assert exponent == goal
        tests += 1
    return tests


def move(x, axis, length):
    return tuple(v + (length if i == axis else 0) for i, v in enumerate(x))


def test_detours():
    cases = 0
    for radius in range(1, 100):
        d = isqrt(radius - 1) + 1
        for width in sorted({1, radius, (radius + 1) // 2}):
            counts = Counter()
            for j in range(1, d + 1):
                x = (0, 0, 0)
                local = set()
                for axis, steps in ((2, j), (1, width), (2, -j)):
                    for _ in range(abs(steps)):
                        y = move(x, axis, 1 if steps > 0 else -1)
                        edge = (min(x, y), axis)
                        assert edge not in local
                        local.add(edge)
                        counts[edge] += 1
                        x = y
                assert x == (0, width, 0)
            energy = F(sum(n*n for n in counts.values()), d*d)
            assert energy == F(width, d) + 2 * sum(F(j*j, d*d) for j in range(1, d + 1))
            assert energy >= 1 and energy**2 <= 25*radius
            assert (d*width)**2 <= 4*radius**3
            cases += 1
    return cases


# A reproducible noncommuting assignment on the infinite cubic lattice.
def link(x, axis):
    a, b, c = x
    return ((a * b + 17 * a + 5 * b * c + 3 * c + 23 * axis
             + (c * a - b + axis) ** 2) % len(GROUP))


@lru_cache(maxsize=120000)
def segment(x, axis, length):
    val = IDENTITY
    for _ in range(abs(length)):
        if length > 0:
            u = link(x, axis)
            x = move(x, axis, 1)
        else:
            x = move(x, axis, -1)
            u = INV[link(x, axis)]
        val = MUL[val][u]
    return x, val


def transport(x, runs):
    val = IDENTITY
    for axis, length in runs:
        x, u = segment(x, axis, length)
        val = MUL[val][u]
    return x, val


def check_swaps(origin, runs):
    endpoint, first = transport(origin, runs)
    assert endpoint == origin
    swaps = 0
    # A rectification step changes a loop by a conjugated rectangle.
    runs = list(runs)
    for end in range(len(runs) - 1, 0, -1):
        for i in range(end):
            if runs[i][0] <= runs[i + 1][0]:
                continue
            base, prefix = transport(origin, runs[:i])
            pair = runs[i:i+2]
            corner, old = transport(base, pair)
            new_corner, new = transport(base, pair[::-1])
            assert corner == new_corner
            rectangle = MUL[old][INV[new]]
            lifted = MUL[MUL[prefix][rectangle]][INV[prefix]]
            runs[i:i+2] = pair[::-1]
            endpoint, after = transport(origin, runs)
            assert endpoint == origin and first == MUL[lifted][after]
            first = after
            swaps += 1
    assert first == IDENTITY
    return swaps


def coordinate_runs(x, y):
    return [(a, y[a] - x[a]) for a in range(3) if y[a] != x[a]]


def corners(x, shift, depth):
    return [tuple(s + ((a - s) // (2**j)) * (2**j) for s, a in zip(shift, x))
            for j in range(depth + 1)]


def anchor_runs(c, anchor):
    return [run for x, y in zip(c, c[1:] + [anchor]) for run in coordinate_runs(x, y)]


def test_shared_shift():
    cases = swaps = identities = disagreements = 0
    for depth in range(1, 5):
        h = 2**depth
        n = h**3
        x = (-3, 2, 1)
        anchors = [tuple((v // h + side) * h for v in x) for side in (0, 1)]
        for axis, step in product(range(3), (-1, 1)):
            y, edge = segment(x, axis, step)
            first_hits = Counter()
            corner_x, corner_y = Counter(), Counter()
            # Five matrix sums are stored as multiplicities of S3 elements.
            accum = [[[0] * len(GROUP) for _ in range(5)] for _ in anchors]
            for counter, shift in enumerate(product(range(h), repeat=3)):
                cx, cy = corners(x, shift, depth), corners(y, shift, depth)
                assert cx[0] == x and cy[0] == y
                corner_x[cx[-1]] += 1
                corner_y[cy[-1]] += 1
                met = next((j for j in range(1, depth+1) if cx[j] == cy[j]), None)
                first_hits[met] += 1
                if met is not None:
                    assert cx[met:] == cy[met:]
                common = None
                for i, anchor in enumerate(anchors):
                    rx, ry = anchor_runs(cx, anchor), anchor_runs(cy, anchor)
                    a, tx = transport(x, rx)
                    b, ty = transport(y, ry)
                    assert a == b == anchor
                    ety = MUL[edge][ty]
                    correction = MUL[tx][INV[ety]] if met is not None else IDENTITY
                    if common is not None:
                        assert correction == common
                    common = correction
                    vals = (tx, ety, correction, MUL[correction][ety],
                            tx if met is None else ety)
                    for row, val in zip(accum[i], vals):
                        row[val] += 1
                    if counter % max(1, n // 32) == 0:
                        cycle = rx + [(a, -l) for a, l in reversed(ry)] + [(axis, -step)]
                        swaps += check_swaps(x, cycle)
                cases += 1
            assert first_hits[None] == h*h
            for j in range(1, depth + 1):
                assert first_hits[j] == n // (2**j)
            independent = sum(v * corner_y[k] for k, v in corner_x.items())
            assert independent == (h-1)*h*h
            assert independent < (n - h*h) * n
            for record in accum:
                tx, ety, r, rety, unmatched = map(weighted_rep, record)
                # Identity (13), clearing n^2. unmatched - ety sums the
                # discrepancy only over non-coalescent paths.
                lhs = combine((n, tx), (-1, matmul(r, ety)))
                correction = combine((1, r), (-n, REP[IDENTITY]))
                cov = combine((n, rety), (-n, ety), (-1, matmul(correction, ety)))
                rhs = combine((1, cov), (n, unmatched), (-n, ety))
                assert lhs == rhs
                disagreements += int(lhs != cov)
                identities += 1
    assert disagreements > 0
    return cases, swaps, identities, disagreements


def test_multiscale_detours():
    tests = decorated = 0
    for b in range(7):
        d = 2**b
        for m in (4*d, 4*d+1, 7*d+11):
            counts = Counter()
            for j in range(d):
                left = []
                for i in range(b):
                    y = j // (2**(b-i))
                    y_next = j // (2**(b-i-1))
                    left += [(0, y), (1, y_next-y), (0, 2**i-y)]
                right = [(a, n if a == 0 else -n) for a, n in reversed(left)]
                route = left + [(0, m-2*(d-1))] + right
                assert sum(abs(n) for a, n in route) == m+2*j
                assert transport((0, 0, 0), left)[0] == (d-1, j, 0)
                anchor = (5, -13, j-1)
                x = anchor
                local = set()
                decomposed = []
                for idx, (axis, n) in enumerate(route):
                    if axis == 0 and n:
                        height = x[1]-anchor[1]
                        if idx != len(left):
                            lev = min(idx, len(route)-1-idx) // 3
                            assert n <= 2**lev and 0 <= height <= 2**(lev+1)
                        decomposed += [(1, height), (0, n), (1, -height)]
                        decorated += int(height > 0)
                    for _ in range(abs(n)):
                        dest = move(x, axis, 1 if n > 0 else -1)
                        edge = (min(x, dest), axis)
                        assert edge not in local
                        local.add(edge)
                        # Record in nonrandom local coordinates (anchor varies).
                        origin, direction = edge
                        counts[(tuple(a-c for a, c in zip(origin, anchor)), direction)] += 1
                        x = dest
                assert x == move(anchor, 0, m)
                assert transport(anchor, route) == transport(anchor, decomposed)
                tests += 1
            energy = F(sum(v*v for v in counts.values()), d*d)
            assert 1 <= energy <= 6*b+F(m, d)
    # sqrt(1/2) < 3/4 and exp(2) > 1 + 2 + 2 + 4/3.
    assert F(1, 2) < F(3, 4)**2
    assert 2 + F(8, 32)/(1-F(3, 4)) <= 3 < (1+2+2+F(4, 3))/2
    return tests, decorated


def test_scalars():
    trials = negative = switches = 0
    for den in range(2, 101):
        for num in range(1, den):
            x = F(num, den)  # x = exp(-D/2)
            delta = min(F(1, 4), x*x)
            assert delta <= x/2 <= x/(1+x)
            assert x*x + delta*(1 - x*x) <= x
            negative += int(x*x + delta > x)
            trials += 1
    assert negative > 0
    for p, m, x in product((F(1, 2), F(1, 7), F(1, 83)), range(2, 13),
                             (F(1, 4), F(2, 3), F(21, 22))):
        mass = [F(1, 2)*comb(m, i)*p**i*(1-p)**(m-i) for i in range(m+1)]
        mass[0] += F(1, 2)
        assert sum(mass) == 1
        first = sum(i*q for i, q in enumerate(mass))
        second = sum(i*i*q for i, q in enumerate(mass))
        laplace = sum(x**i*q for i, q in enumerate(mass))
        assert first == m*p/2 and second <= (1+m*p)*first
        assert laplace == (1+(1-p+p*x)**m)/2 >= F(1, 2)
        for others in range(m):
            hit = mass[others+1]*(others+1)
            miss = mass[others]*(m-others)
            assert hit / (hit+miss) <= p
        switches += 1
    return trials, negative, switches


def test_exclusion():
    """Dependent overlap windows. A common latent bit couples all sites."""
    checks = 0
    for n in range(4, 10):
        total = 2*10**n
        p = F(1, 25)
        p_large = F(1, 5)
        masses = []
        for bits in range(2**n):
            weight = 0
            for latent in (0, 1):
                factor = 1
                for j in range(n):
                    numer = 1 + ((j+latent) % 2)
                    factor *= numer if bits & (1 << j) else 10-numer
                weight += factor
            bad = sum((1 << j) for j in range(n)
                      if bits & (1 << j) and bits & (1 << ((j+1) % n)))
            masses.append((bits, bad, weight))
        assert sum(w for _, _, w in masses) == total
        # Verify the unconditioned-on-neighbors input of (25) even at
        # each exact value of the outside bits.
        for j in range(n):
            off = (2**n-1) ^ ((1 << j) | (1 << ((j+1) % n)))
            outside, event = Counter(), Counter()
            for bits, bad, weight in masses:
                outside[bits & off] += weight
                if bad & (1 << j):
                    event[bits & off] += weight
            for key, den in outside.items():
                assert F(event[key], den) <= p
                checks += 1
        for exclude in range(2**n):
            full = 0
            single = [0]*n
            overlap = [0]*n
            for bits, bad, weight in masses:
                if exclude & bad:
                    continue
                full += weight
                for j in range(n):
                    if bits & (1 << j):
                        single[j] += weight
                    if bad & (1 << j):
                        overlap[j] += weight
            assert F(full, total) >= (1-2*p)**exclude.bit_count()
            for j in range(n):
                assert F(overlap[j], full) <= 2*p
                assert F(single[j], full) <= 2*p_large
                checks += 1
    return checks


def test_rate_functions():
    # Normalize the minimizer u_* to 1, so A = 1/3 and C_* = 4/3.
    rate = lambda u: F(1, 3)/(u**3)
    phi = lambda u: u+rate(u)
    grid = [F(i, 12) for i in range(1, 97)]
    taus = [F(i, 12) for i in range(-48, 97)]
    result = []
    checks = 0
    for tau in taus:
        score = min(rate(u)+max(0, u-tau) for u in grid)
        branch = F(4, 3)-tau if tau <= 1 else rate(tau)
        assert score == branch
        if result:
            assert result[-1] > score
        result.append(score)
        checks += len(grid)
    for boundary in grid:
        v = rate(boundary)
        typical = min(phi(u) for u in grid if rate(u) <= v)
        assert typical == (F(4, 3) if v >= F(1, 3) else v+boundary)
        for large_root in grid[12:]:
            w = phi(large_root)
            d = max(large_root, w-v)
            assert (d > large_root) == (v < rate(large_root))
            assert (typical > w) == (v < rate(large_root))
            x = d+F(1, 31)
            assert phi(x) > w and v+phi(x)-w > rate(x)
            x = (1+large_root)/2
            assert w-x > rate(x)
            if d > large_root:
                x = (d+large_root)/2
                assert x+v < w and rate(x) > v
            checks += 1
    return checks


def test_trace_and_tilts():
    # Quadratic logarithm of (1-e^(-ct))/(ct) around zero.
    def quadratic(c):
        linear = -c/2
        second = c*c/6
        return second - linear*linear/2

    coefficient = quadratic(F(33, 2)) - (quadratic(F(1)) + quadratic(F(32)))/2
    assert coefficient == -F(961, 96) and -6*coefficient == F(961, 16)

    # Nonproduct tilts of a Bernoulli table. After conditioning on all
    # other sites, the one-site lower bound loses at most a factor of 3.
    tilts = 0
    for m, p, x in product(range(2, 14), (F(1, 2), F(1, 7)), (F(1, 2), F(99, 100))):
        mass = [comb(m, i)*p**i*(1-p)**(m-i)*(1+i % 3) for i in range(m+1)]
        for others in range(m):
            hit = mass[others+1]*(others+1)
            miss = mass[others]*(m-others)
            assert hit / (hit+miss) >= p/3
        assert sum(v*x**i for i, v in enumerate(mass)) <= sum(mass)*(1-(1-x)*p/3)**m
        tilts += 1
    return tilts


def test_rooted_walks():
    # Count translated starting points of each closed word on mixed-parity
    # three-tori. Cyclic root changes preserve the total visit count, and
    # the segment upper bound follows by a union over the segment starts.
    cases = root_changes = 0
    for lengths in ((3, 4, 5), (4, 4, 4)):
        for n in range(2, 7):
            for word in product(range(6), repeat=n):
                x = (0, 0, 0)
                path = [x]
                for edge in word:
                    x = move(x, edge // 2, 1 if edge % 2 else -1)
                    path.append(x)
                if any(a % l for a, l in zip(x, lengths)):
                    continue
                positions = path[:-1]
                for width in (1, 2):
                    cube = list(product(range(width), repeat=3))

                    def roots(segment):
                        return {tuple((b-v) % l for b, v, l in zip(y, p, lengths))
                                for p in segment for y in cube}

                    all_roots = roots(positions)
                    step = min(width**2, n//2)
                    covered = set()
                    for j in range(0, n, step):
                        covered |= roots(positions[j:j+step])
                    assert all_roots == covered
                    for origin in positions:
                        relative = [tuple(a-b for a, b in zip(p, origin)) for p in positions]
                        assert len(roots(relative)) == len(all_roots)
                        root_changes += 1
                    cases += 1
    return cases, root_changes


def test_text():
    source = Path(__file__).with_name("README.md")
    text = source.read_text(encoding="utf-8")
    assert text.count(r"\(") == text.count(r"\)")
    assert text.count(r"\[") == text.count(r"\]")
    assert list(map(int, re.findall(r"\\tag\{(\d+)\}", text))) == list(range(1, 34))
    assert re.findall(r"\\tag\{(\d+[a-z])\}", text) == ["9a", "18a", "18b", "18c", "18d"]
    return len(text.splitlines())


if __name__ == "__main__":
    print("README lines and equation tags", test_text(), 38)
    print("moving projector gauge changes and traces", *test_moving_projectors())
    print("partial projection traces, full-projection mismatches", *test_partial_projector())
    print("Gaussian linear half-kernel sign checks", test_half_kernel())
    print("detour flow checks", test_detours())
    print("multiscale detours and nonzero rectangle strips", *test_multiscale_detours())
    print("shifts, rectangular swaps, covariance identities, unmatched corrections",
          *test_shared_shift())
    print("small-D checks, omitted-factor failures, switch laws", *test_scalars())
    print("dependent window exclusion checks", test_exclusion())
    print("Laplace, typical-trace and lower-tail branch checks", test_rate_functions())
    print("quadratic trace coefficient 961/16, nonproduct tilts", test_trace_and_tilts())
    print("closed walks with windows and changes of root", *test_rooted_walks())
    print("physical-lifeend103 exact checks passed")
