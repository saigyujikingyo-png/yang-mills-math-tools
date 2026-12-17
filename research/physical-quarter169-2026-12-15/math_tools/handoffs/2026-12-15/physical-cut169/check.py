#!/usr/bin/env python3
"""Offline finite audits for the cut 169 notes. Standard library, no writes."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import asinh, comb, cos, factorial, pi, prod, sin
from pathlib import Path
from random import Random
import argparse
import subprocess

checks = Counter()
rng = Random(169)


def verify(group, cond):
    if not cond:
        raise AssertionError((group, checks[group]))
    checks[group] += 1


@lru_cache(None)
def moment(n):
    if n & 1:
        return F(0)
    return F(comb(n, n // 2), (n // 2 + 1) * 2**n)


def sphere_mean(p):
    return sum(a * moment(i) for i, a in enumerate(p))


def plus(p, q, scale=1):
    out = list(p) + [0] * max(0, len(q) - len(p))
    for i, a in enumerate(q):
        out[i] += scale * a
    return out


def times(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


@lru_cache(None)
def char(n):
    if n == 0:
        return (1,)
    if n == 1:
        return (0, 2)
    return tuple(plus([0] + [2 * a for a in char(n - 1)], char(n - 2), -1))


def trunc_density(a, deg):
    p, dp = [], []
    for i in range(deg + 1):
        p = plus(p, [comb(i, j) for j in range(i + 1)], F(a**i, factorial(i)))
        if i:
            dp = plus(dp, [comb(i, j) for j in range(i + 1)],
                      F(a**(i - 1), factorial(i - 1)))
    z = sphere_mean(p)
    dz = sphere_mean(dp)
    return [v / z for v in p], [(b * z - dz * v) / z**2 for v, b in zip(p, dp)]


def coefficients(p):
    return [sphere_mean(times(p, char(n))) for n in range(len(p))]


def convolve(p, q):
    out = []
    for n, (x, y) in enumerate(zip(coefficients(p), coefficients(q))):
        out = plus(out, char(n), F(x * y, n + 1))
    return out


def test_sphere():
    for i in range(13):
        for j in range(13):
            verify("sphere", sphere_mean(times(char(i), char(j))) == (i == j))
    for beta, a in ((1, 1), (1, 6), (2, 7), (2, 12)):
        degree = 104
        p, dp = trunc_density(a, degree)
        # e^{a(1+t)} approximation has relative error bounded by the
        # exponential series tail after division by the full exponential.
        error = F((2 * a) ** (degree + 1), factorial(degree + 1))
        verify("sphere", 0 < error < F(1, 10**18))
        verify("sphere", sphere_mean(p) == 1 and sphere_mean(dp) == 0)
        for n in range(1, 15):
            coefficient = sphere_mean(times(char(n), p)) / (n + 1)
            upper = coefficient + 2 * error
            verify("sphere", 0 < coefficient and
                   upper * (1 + F(n * (n + 2), 12 * beta + F(4, 3))) < 1)
            # u <= exp(-asinh(1/(4 beta))) iff u^2 + u/(2 beta) <= 1.
            verify("sphere", upper**2 + upper / (2 * beta) < 1)
        t, t2 = sphere_mean([0] + p), sphere_mean([0, 0] + p)
        dt = sphere_mean([0] + dp)
        verify("sphere", abs(3 * t - a * (1 - t2)) <= (10 + 4 * a) * error)
        verify("sphere", abs(dt - t2 + t**2) <= 100 * error)
        verify("sphere", 0 < dt < t2)
    # Low-degree positive SU(2) polynomial kernels, normalized only after
    # multiplying incoming messages. These are finite exact audits.
    pa, _ = trunc_density(2, 6)
    pb, _ = trunc_density(1, 5)
    pc = [a * (-1)**j for j, a in enumerate(pb)]
    for p, r in ((pa, pb), (pb, pc), (pc, pa)):
        branch = times(p, convolve(p, r))
        root = convolve([a / sphere_mean(branch) for a in branch], r)
        reverse = convolve(p, r)
        joint = convolve(root, reverse)
        verify("sphere", sphere_mean(joint) == 1)
        for sign in (-1, 1):
            at = sum(a * sign**j for j, a in enumerate(joint))
            direct = sphere_mean(times(root, [a * sign**j for j, a in enumerate(reverse)]))
            verify("sphere", direct == at)
        def amplifier(poly):
            return sum((i + 1) * abs(x) for i, x in enumerate(coefficients(poly)) if i)
        verify("sphere", amplifier(joint) <= amplifier(root) * amplifier(reverse))


# Q8 elements use 0,1,2,3 for 1,i,j,k and +4 for their negatives.
def mul(a, b):
    x, y = a % 4, b % 4
    neg = (a >= 4) ^ (b >= 4)
    if x and y:
        neg ^= (x == y or (x, y) in {(2, 1), (3, 2), (1, 3)})
    return (x ^ y) + 4 * int(neg)


def inv(a):
    return a ^ (4 if a % 4 else 0)


def observed(a, u, b):
    return mul(mul(a, u), inv(b))


def density_for_obs(a, y, b, law):
    return law[mul(mul(inv(a), y), b)]


def test_q8():
    group = range(8)
    for a, b, c in product(group, repeat=3):
        verify("Q8", mul(mul(a, b), c) == mul(a, mul(b, c)))
        verify("Q8", density_for_obs(a, observed(a, b, c), c, list(group)) == b)
    for _ in range(13):
        laws = [[rng.randrange(2, 15) for _ in group] for _ in range(6)]
        obs = [rng.choice(group) for _ in laws]
        root = rng.choice(group)
        # Four free sites. Each pair of root and child has two pin inputs.
        # Switch the location of a noiseless observation.
        z = rng.choice(group)
        laws[0 if _ % 2 else 1] = [int(u == z) for u in group]

        def edge(j, a, b):
            return density_for_obs(a, obs[j], b, laws[j])

        def msg(k):
            return [edge(k + 2, a, 0) *
                    sum(edge(k, a, b) * edge(k + 1, b, 0) for b in group)
                    for a in group]

        m, n = msg(0), msg(3)
        pred, brute = [0] * 8, [0] * 8
        for a, b in product(group, repeat=2):
            pred[observed(a, root, b)] += m[a] * n[b]
        for a, b, c, d in product(group, repeat=4):
            brute[observed(a, root, c)] += (edge(0, a, b) * edge(1, b, 0) *
                                            edge(2, a, 0) * edge(3, c, d) *
                                            edge(4, d, 0) * edge(5, c, 0))
        verify("Q8", brute == pred and sum(pred) == sum(m) * sum(n))
        def amp(x):
            return max(abs(F(8 * t, sum(x)) - 1) for t in x)
        verify("Q8", amp(pred) <= amp(m) * amp(n))
        verify("Q8", amp(pred) <= min(amp(m), amp(n)))


def test_adaptive():
    # Randomized observations with a value-dependent stopping rule.
    # Verify the conditional chi^2 product, without an extra leaf count.
    for rep in range(31):
        frontier = [(F(1), F(1), F(1), 0)]
        leaves = []
        while frontier:
            p, q, cost, depth = frontier.pop()
            if depth == 7 or (depth and rng.randrange(5) == 0):
                leaves.append((p, q, cost))
                continue
            a, b = (F(rng.randrange(7, 14), 20) for _ in range(2))
            factor = a * a / b + (1 - a)**2 / (1 - b)
            s = max(abs(2 * a - 1), abs(2 * b - 1))
            verify("adaptive", factor <= 1 + 4 * s**2 / (1 - s))
            for x, y in ((a, b), (1 - a, 1 - b)):
                frontier.append((p * x, q * y, cost * factor, depth + 1))
        verify("adaptive", sum(p * p / q / c for p, q, c in leaves) == 1)
        verify("adaptive", sum(p * p / q for p, q, c in leaves) <=
               max(c for p, q, c in leaves))
        verify("adaptive", sum(abs(p - q) for p, q, c in leaves)**2 <=
               sum((p - q)**2 / q for p, q, c in leaves))


def leaf_terms(edges, pins, root):
    # Terminal expansion uses newly touched neighbours simultaneously.
    all_ids = set(range(len(edges)))
    states = [({root}, set())]
    terms = {}
    while states:
        selected, skipped = states.pop()
        deg = Counter(x for i in selected for x in edges[i])
        free = sorted(x for x in deg if x not in pins and deg[x] == 1)
        if not free:
            key = frozenset(selected)
            verify("leaf", key not in terms)
            terms[key] = selected | skipped
            continue
        incident = sorted(i for i in all_ids - selected - skipped if free[0] in edges[i])
        for size in range(1, len(incident) + 1):
            for chosen in combinations(incident, size):
                states.append((selected | set(chosen), skipped | (set(incident) - set(chosen))))
    return terms


def test_leaf():
    graphs = [
        [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)],
        [(0, 0), (0, 1), (1, 2), (1, 2), (2, 3), (3, 4)],
        [(0, 1), (1, 2), (1, 3), (2, 3), (3, 4), (4, 0)],
        [(0, 1), (1, 2), (1, 3), (2, 4)],
    ]
    for graph_id, edges in enumerate(graphs):
        n = len(edges)
        for pins in (set(), {0}, {0, 4}):
            terms = [leaf_terms(edges, pins, i) for i in range(n)]
            if graph_id == 0 and not pins:
                verify("leaf", frozenset(range(7)) in terms[3])
            if graph_id == 3:
                verify("leaf", bool(terms[0]) == (pins == {0, 4}))
            # Invariant Z2 characters give a complete finite-group basis.
            # Direct product differentiation versus the pruned expansion.
            for mask in range(1 << n):
                support = {i for i in range(n) if mask >> i & 1}
                counts = Counter(x for i in support for x in edges[i])
                if any(d % 2 and v not in pins for v, d in counts.items()):
                    continue
                for i in range(n):
                    mult = sum(1 for s, u in terms[i].items()
                               if s <= support and not (u - s) & support)
                    verify("leaf", mult == (i in support))
            # Check the actual inner products, not just their support.
            nv = max(Counter(x for e in edges for x in e).values())
            A = [[0] * n for _ in range(n)]
            for i, tab in enumerate(terms):
                for s, u in tab.items():
                    verify("leaf", len(u) <= 2 * nv * len(s))
                    for j in u:
                        A[i][j] += 2**len(u) * 8**(n - len(s))
            vec = [i + 1 for i in range(n)]
            verify("leaf", sum(vec[i] * vec[j] * A[i][j] * A[j][i]
                               for i, j in product(range(n), repeat=2))
                   <= sum((vec[i] * a)**2 for i in range(n) for a in A[i]))
            flat = [(i, s, u) for i, tab in enumerate(terms) for s, u in tab.items()]
            for (i, s, u), (j, t, v) in combinations(flat, 2):
                if i in v and j in u:
                    continue
                # p=1+y/8. L_s L_t p tested by the two signs per edge.
                # Multiplying out separates the full product integral.
                exact = prod(sum(F(y**((k in s) + (k in t)), 1) *
                                 (8 + y)**(1 - (k in u) - (k in v))
                                 if not (k in u and k in v)
                                 else F(y**((k in s) + (k in t)), 8 + y)
                                 for y in (-1, 1)) for k in range(n))
                verify("leaf", exact == 0)



def distances(adj, start, blocked=None):
    d = {start: 0}
    pending = deque([start])
    while pending:
        x = pending.popleft()
        for y in adj[x]:
            if y not in d and blocked != frozenset((x, y)):
                d[y] = d[x] + 1
                pending.append(y)
    return d


def test_radii():
    for rep in range(240):
        vertices = list(range(13))
        edges = [e for e in combinations(vertices, 2) if rng.randrange(10) == 0]
        pins = set(rng.sample(vertices, rep % 4))
        graph = defaultdict(set)
        for x, y in edges:
            graph[x].add(y)
            graph[y].add(x)
        g = min([10] + [1 + distances(graph, x, frozenset((x, y))).get(y, 100)
                        for x, y in edges] +
                [distances(graph, a).get(b, 100) for a, b in combinations(pins, 2)])
        if g < 4:
            continue
        R = (g - 2) // 2
        for x, y in edges:
            sides = [distances(graph, z, frozenset((x, y))) for z in (x, y)]
            r = [min([R] + [d.get(p, 100) for p in pins]) for d in sides]
            verify("radii", max(r) == R)
            balls = [{v for v in d if d[v] <= t} for d, t in zip(sides, r)]
            verify("radii", balls[0].isdisjoint(balls[1]))
            for d, t, ball in zip(sides, r, balls):
                full = {v for v in ball if d[v] < t}
                verify("radii", pins.isdisjoint(full))
                if t:
                    n_edges = sum(1 for a, b in edges if (a, b) != (x, y)
                                  and (a in full or b in full))
                    verify("radii", n_edges == len(ball) - 1)


def test_embedding():
    # Cubic Petersen graph. Independent check using actual lattice paths.
    original = [(i, (i + 1) % 5) for i in range(5)]
    original += [(i + 5, (i + 2) % 5 + 5) for i in range(5)]
    original += [(i, i + 5) for i in range(5)]
    ports = {i: iter((-1, 0, 1)) for i in range(10)}
    used = set()
    rows = 60
    lengths = []
    center = {(10 * i, 0, 0) for i in range(10)}
    graph = defaultdict(set)
    for j, endpoints in enumerate(original, 1):
        paths = []
        for i in endpoints:
            dx = next(ports[i])
            x, y = 10 * i + dx, int(not dx)
            path = [(10 * i, 0, 0)] + [(x, y, z) for z in range(j + 1)]
            path += [(x, l, j) for l in range(y + 1, rows + 1)]
            paths.append(path)
        a, b = paths
        left, right = a[-1][0], b[-1][0]
        step = 1 if left < right else -1
        mid = [(l, rows, j) for l in range(left + step, right, step)]
        full = a + mid + b[::-1]
        lengths.append(len(full) - 1)
        verify("embedding", not set(full[1:-1]) & (used | center))
        verify("embedding", len(full) == len(set(full)))
        used.update(full[1:-1])
        for p, q in zip(full, full[1:]):
            verify("embedding", sum(abs(x - y) for x, y in zip(p, q)) == 1)
            graph[p].add(q)
            graph[q].add(p)
    verify("embedding", all(len(graph[v]) == (3 if v in center else 2) for v in graph))
    girth = min(1 + distances(graph, p, frozenset((p, q)))[q]
                for p in center for q in graph[p])
    verify("embedding", 5 * min(lengths) <= girth <= 5 * max(lengths))
    verify("embedding", max(lengths) < 2 * min(lengths))
    print("Petersen lattice  V=%d, girth=%d, chain lengths=%d..%d" %
          (len(graph), girth, min(lengths), max(lengths)))


def plus_axis(x, i, delta, length):
    return tuple((v + (delta if i == j else 0)) % length for j, v in enumerate(x))


def test_mesh():
    for length, r in ((16, 4), (16, 5), (16, 6)):
        k, b = divmod(length, r)
        classes = [tuple(i + j * r for j in range(k)) for i in range(r)]
        classes += [(k * r + i,) for i in range(b)]
        verify("mesh", sorted(x for cl in classes for x in cl) == list(range(length)))
        meshes = []
        raw = set()
        for choice in product(classes, repeat=3):
            grid, D = set(), set()
            for z in product(*choice):
                for i, cl in enumerate(choice):
                    end = cl[(cl.index(z[i]) + 1) % len(cl)]
                    size = (end - z[i]) % length or length
                    verify("mesh", size >= r)
                    for t in range(size):
                        e = (plus_axis(z, i, t, length), i)
                        grid.add(e)
                        if 0 < t < size - 1:
                            D.add(e)
            raw.update(grid)
            # A plaquette has only one private edge. All temporal or
            # off-slice spatial neighbours are absent from this grid.
            faces = set()
            for z, i in D:
                for j in range(3):
                    if j == i:
                        continue
                    for origin in (z, plus_axis(z, j, -1, length)):
                        p = (origin, min(i, j), max(i, j))
                        if p in faces:
                            raise AssertionError(("cofacial", p))
                        faces.add(p)
            verify("mesh", len(faces) == 4 * len(D))
            meshes.append(grid)
        verify("mesh", len(raw) == 3 * length**3)
        for g, h in combinations(meshes, 2):
            verify("mesh", len({i for z, i in g & h}) <= 1)
        print("L=%d, r=%d, meshes=%d, spatial edges on one slice=%d" %
              (length, r, len(meshes), len(raw)))


def solve(A, b):
    a = [list(map(F, row)) + [F(y)] for row, y in zip(A, b)]
    n = len(a)
    for i in range(n):
        pivot = a[i][i]
        if pivot <= 0:
            raise AssertionError("not positive definite")
        a[i] = [x / pivot for x in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def test_capacity():
    # Exact massive Gaussian test of the capacity dual on a periodic
    # transverse 2D section. The test does not assume a Wilson mass.
    for L in (4, 5):
        sites = list(product(range(L), repeat=2))
        data = {v: {plus_axis(v, i, t, L) for i in range(2) for t in (-1, 1)}
                for v in sites}
        for pins in [{(0, 0)}, {(0, 0), (2, 1)}, {v for v in sites if v[1] == 0}]:
            for s in (1, 8, 63):
                free = [v for v in sites if v not in pins]
                A = [[(1 + 72 * s if i == j else -18 * s if i in data[j] else 0)
                      for j in free] for i in free]
                h = dict(zip(free, solve(A, [1] * len(free))))
                true = sum(h.values()) / len(sites)
                verify("capacity", 0 < true < 1)
                # Independent charge calculation on all sites. First solve
                # the potential due to each single pin. Then equalize the
                # potential at the pins and normalize the charges.
                M = [[(1 + 72 * s if a == b else -18 * s if a in data[b] else 0)
                      for b in sites] for a in sites]
                pin_list = sorted(pins)
                cols = [solve(M, [int(v == y) for v in sites]) for y in pin_list]
                kernel = [[col[sites.index(x)] for col in cols] for x in pin_list]
                charge = solve(kernel, [1] * len(pin_list))
                total = sum(charge)
                verify("capacity", min(charge) >= 1 and true == 1 - total / len(sites))
                for pos, v in enumerate(sites):
                    verify("capacity", sum(z * col[pos] for z, col in zip(charge, cols)) ==
                           1 - h.get(v, 0))
                if s == 1:
                    D = [[(4 if i == j else -1 if i in data[j] else 0)
                          for j in free] for i in free]
                    torsion = solve(D, [1] * len(free))
                    # Lift to 4D by repeating in two free coordinates.
                    R = F(sum(torsion), len(sites)**2)
                Rs = F(len(sites), total) - 1
                X = F(s, L**2)
                verify("capacity", R / (18 * X + F(1, 16)) <= Rs <= R / (18 * X))

                def ratio(z):
                    energy = sum(x**2 for x in z.values())
                    energy += 18 * s * sum((z.get(v, 0) - z.get(plus_axis(v, i, 1, L), 0))**2
                                           for i in range(2) for v in sites)
                    return F(sum(z.values())**2, energy * len(sites))

                verify("capacity", true == ratio(h))
                for _ in range(12):
                    v = {u: h[u] + F(rng.randrange(-3, 4), 64) for u in h}
                    verify("capacity", ratio(v) <= true)


def test_layers():
    for J in range(3, 12):
        widths = [6 + (2**j + j - 1) // j for j in range(1, J + 1)]
        d = sum(widths) + J
        bits = [d - 1 - sum(widths[:j]) for j in range(J)]
        centres = [sum(1 << b for j, b in enumerate(bits) if i >> j & 1)
                   for i in range(1 << J)]
        # For every dyadic scale, verify the ordered prefix clusters and
        # count directed near pairs by a sweep. All distances are integer.
        centres.sort()
        length = 1 << d
        verify("layers", len(set(centres)) == 2**J)
        for level, width in enumerate(widths, 1):
            step = 2**(J - level)
            gap = 1 << bits[level - 1]
            chunks = [centres[i:i+step] for i in range(0, 2**J, step)]
            starts = [part[0] for part in chunks]
            verify("layers", min([starts[i+1] - v for i, v in enumerate(starts[:-1])]
                   + [length + starts[0] - starts[-1]]) >= gap)
            verify("layers", max(part[-1] - part[0] for part in chunks) * 32 <= gap)
            for h in range(width):
                r = gap >> h
                verify("layers", all(part[-1] - part[0] <= r for part in chunks))
                ring = [x - length for x in centres] + centres + [x + length for x in centres]
                left, right = 0, 0
                count = 0
                for x in centres:
                    while ring[left] < x - r:
                        left += 1
                    while right < len(ring) and ring[right] <= x + r:
                        right += 1
                    count += right - left
                verify("layers", len(centres) * step <= count <= 4 * len(centres) * step)
        verify("layers", sum(F(w, 2**j) for j, w in enumerate(widths, 1)) >=
               sum(F(1, j) for j in range(1, J + 1)))


def test_entropy():
    # The weighted conjugation identity, with the exact truncation
    # residual k' - a k retained before taking the spherical mean.
    for a in (1, 8, 12):
        N = 32
        k = []
        for i in range(N + 1):
            k = plus(k, [comb(i, j) for j in range(i+1)], F(a**i, factorial(i)))
        residue = [-F(a**(N+1) * comb(N, j), factorial(N)) for j in range(N+1)]
        dk = [j * k[j] for j in range(1, N + 1)]
        verify("entropy", plus(dk, k, -a) == residue)
        for _ in range(21):
            g = [rng.randrange(-3, 5) for j in range(6)]
            dg = [j * g[j] for j in range(1, len(g))]
            grad = plus(dg, g, F(a, 2))
            left = sphere_mean(times(times(grad, grad), times(k, [1, 0, -1])))
            right = sphere_mean(times(times(dg, dg), times(k, [1, 0, -1])))
            pot = [-F(a*a, 4), F(3*a, 2), F(a*a, 4)]
            right += sphere_mean(times(times(g, g), times(k, pot)))
            correction = -F(a, 2) * sphere_mean(times(times(g, g), times(residue, [1, 0, -1])))
            verify("entropy", left == right + correction)
        if a >= 8:
            for x in (F(-1), F(1, 2)):
                verify("entropy", F(3*a, 2)*x - F(a*a, 4)*(1-x*x) <= -F(3*a, 4))


def test_pair():
    # Four states on one copy: the first bit is conserved by K, the
    # second may refresh. P conditions on the sum of the first bits
    # and keeps both second bits. This is a surrogate, not a gauge law.
    states = list(product(range(2), repeat=2))
    pairs = list(product(states, repeat=2))
    labels = list(range(3))
    prob = {(a, b): F(1 + a, 6) for a, b in states}
    weight = {(x, y): prob[x] * prob[y] for x, y in pairs}
    p = {j: sum(prob[x] for x in states if sum(x) == j) for j in labels}

    def K(v):
        return {i: sum(v[j] for j in pairs
                       if i[0][0] == j[0][0] and i[1][0] == j[1][0])/4
                for i in pairs}

    def P(v):
        def same(i, j):
            return (i[0][1] == j[0][1] and i[1][1] == j[1][1] and
                    i[0][0] + i[1][0] == j[0][0] + j[1][0])
        return {i: sum(weight[j] * v[j] for j in pairs if same(i, j)) /
                   sum(weight[j] for j in pairs if same(i, j)) for i in pairs}

    def T(v):
        return K(P(K(v)))

    def dot(a, b):
        return sum(weight[i] * a[i] * b[i] for i in pairs)

    for eps in (F(1, 64), F(1, 5), F(4, 5)):
        sm = {(x, j): (1 - eps)*int(sum(x) == j) + eps*p[j]
              for x in states for j in labels}
        error = sum(prob[x]*abs(int(sum(x) == j) - sm[x, j]) for x in states for j in labels)
        verify("pair", error == 2*eps*(1-sum(u*u for u in p.values())))
        moments = [F(0)] * 9
        off = [F(0)] * 9
        for j, k in combinations(labels, 2):
            u = {(x, y): F(int(sum(x) == j and sum(y) == k)) for x, y in pairs}
            w = {(x, y): F(int(sum(x) == k and sum(y) == j)) for x, y in pairs}
            b = {s: u[s] - w[s] for s in pairs}
            c = {(x, y): sm[x, j]*sm[y, k]-sm[x, k]*sm[y, j] for x, y in pairs}
            b1, c1, u1, w1 = b, c, u, w
            for m in range(9):
                d = 2*p[j]*p[k]
                verify("pair", dot(b, b1)/d == (dot(u, u1)-dot(u, w1))/(p[j]*p[k]))
                verify("pair", dot(u, w1) >= 0)
                if m and (j, k) == (0, 2):
                    verify("pair", dot(u, w1) > 0)
                change = abs(dot(b, b1)-dot(c, c1))
                verify("pair", change <= 2*sum(weight[i]*abs(b[i]-c[i]) for i in pairs))
                moments[m] += dot(c, c1)/(3*d)
                off[m] += change/(3*d)
                b1, c1, u1, w1 = T(b1), T(c1), T(u1), T(w1)
        for m, num in enumerate(moments):
            verify("pair", num*moments[0]**m >= moments[0]*moments[1]**m)
            verify("pair", off[m] <= 4*error/(3*min(p.values())**2))


def test_controls():
    for n in (32, 128, 512):
        previous = None
        for ratio in (1, 4, 16, 64):
            N = n * ratio
            d = 4 * sin(pi / N)**2
            aux = 2 * n * n * d
            physical = 4 * n * asinh(sin(pi / N))
            visible = (2 / d / sum((1 + cos(pi * j / 2)) /
                       (d + 4 * sin(pi * j / n)**2) for j in range(n)))**2
            verify("controls", abs(physical * ratio / (4 * pi) - 1) < 4 / N**2)
            verify("controls", abs(aux * ratio**2 / (8 * pi**2) - 1) < 4 / N**2)
            if ratio == 1:
                verify("controls", visible <= 4 / 9)
            else:
                verify("controls", previous < visible < 1)
            previous = visible
        for t in (F(1, 3), F(2, 5), F(5, 6)):
            # Integer step Gaussian estimator: two roots imply strict
            # log-convexity at each positive spectral weight.
            a, b = F(1, 2), F(1, 5)
            for j in range(6):
                def f(k):
                    return t * a**k + (1 - t) * b**k
                verify("controls", f(j) * f(j + 2) - f(j + 1)**2 ==
                       t * (1 - t) * (a * b)**j * (a - b)**2 > 0)
    # Exact finite binary channels. Small per-query bounds do not permit
    # dropping the volume term or conditioning on full-field selections.
    verify("controls", (1 + F(1, 1024))**1024 > 2)
    cases = list(product(range(2), repeat=2))
    for axis in (0, 1):
        for value in (0, 1):
            outcomes = Counter(x ^ y for x, y in cases if (x, y)[axis] == value)
            verify("controls", outcomes == {0: 1, 1: 1})
    verify("controls", all(int(x + 2*y in (1, 2)) == x ^ y for x, y in cases))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for audit in (test_sphere, test_q8, test_adaptive, test_leaf, test_radii,
                  test_embedding, test_mesh, test_capacity, test_layers, test_entropy,
                  test_pair, test_controls):
        audit()
    print("checks", dict(checks), "total", sum(checks.values()), flush=True)
    if args.lean:
        subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                        "-DwarningAsError=true", str(Path(__file__).with_name("Audit.lean"))],
                       check=True)


if __name__ == "__main__":
    main()

