"""Finite exact checks for SU(2) tube and query estimates. No file I/O."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import prod


def neighbours(x):
    for axis in range(3):
        for delta in (-1, 1):
            yield x[:axis] + (x[axis] + delta,) + x[axis + 1:]


def orbit(x):
    return tuple(sorted(map(abs, x)))


def solve(rows):
    n = len(rows)
    for i, row in enumerate(rows):
        assert row[i] > 0
        rows[i] = [a / row[i] for a in row]
        for k in range(n):
            if k != i and (a := rows[k][i]):
                rows[k] = [v - a * w for v, w in zip(rows[k], rows[i])]


def dirichlet(r):
    # Solve by the full signed-permutation symmetry of G_D(x,0).
    points = list(combinations_with_replacement(range(r + 1), 3))
    index = {x: i for i, x in enumerate(points)}
    n = len(points)
    rows = [[F(0)] * (n + 1) for _ in points]
    for i, x in enumerate(points):
        rows[i][i] = F(6)
        rows[i][-1] = F(i == 0)
        for y in neighbours(x):
            j = index.get(orbit(y))
            if j is not None:
                rows[i][j] -= 1
    solve(rows)
    green = {x: row[-1] for x, row in zip(points, rows)}
    g = green[(0, 0, 0)]
    phi = {x: green[orbit(x)] / g for x in product(range(-r, r + 1), repeat=3)}
    energy = F(0)
    for x, t in phi.items():
        assert 0 < t <= 1
        assert 6 * t - sum(phi.get(y, 0) for y in neighbours(x)) == (x == (0, 0, 0)) / g
        # Each interior edge exactly once, and both signs on the outer wall.
        energy += sum((t - phi.get(y, 0))**2 for y in neighbours(x) if y not in phi or x < y)
    assert energy * g == 1
    return g


def face_flow(r):
    # Ground one class of the open Neumann cube. Symmetry only in y and z.
    axes = range(-r, r + 1)
    reps = [(x, y, z) for x in axes for y, z in combinations_with_replacement(range(r + 1), 2)]
    idx = {point: i for i, point in enumerate(reps)}
    n = len(reps)

    def canonical(v):
        return (v[0], *sorted(map(abs, v[1:])))

    def demand(v):
        return F(v == (0, 0, 0)) - F(v[0] == r, (2*r + 1)**2)

    rows = [[F(0)] * (n + 1) for _ in reps]
    for i, point in enumerate(reps[:-1]):
        rows[i][-1] = demand(point)
        for y in neighbours(point):
            j = idx.get(canonical(y))
            if j is not None:
                rows[i][i] += 1
                rows[i][j] -= 1
    rows[-1][-2] = F(1)
    solve(rows)
    potential = {v: rows[idx[canonical(v)]][-1] for v in product(axes, repeat=3)}

    def jx(x, y, z):
        return potential[x, y, z] - potential[x + 1, y, z]

    energy = F(0)
    longest = {}
    for u in sorted(potential, key=potential.get):
        p = potential[u]
        adj = [v for v in neighbours(u) if v in potential]
        assert sum(p - potential[v] for v in adj) == demand(u)
        out = [v for v in adj if p > potential[v]]
        energy += sum((p - potential[v])**2 for v in out)
        longest[u] = max([1 + longest[v] for v in out] + ([0] if u[0] == r else []))
        for v in out:
            assert abs(v[1]) >= abs(u[1]) and abs(v[2]) >= abs(u[2])
        x, y, z = u
        if 0 <= x < r:
            assert jx(x, y, z) >= 0
        if x < 0 and 0 <= y < r:
            assert jx(x, y + 1, z) >= jx(x, y, z)
    drops = [potential[0, 0, 0] - p for v, p in potential.items() if v[0] == r]
    assert energy == sum(drops) / len(drops)
    assert longest[0, 0, 0] <= 5 * r
    print(f"Open B={r} energy={float(energy):.10f} longest={longest[0, 0, 0]} "
          f"scaled voltage range={float(r*(max(drops)-min(drops))):.9f}")


def test_constants():
    green = [dirichlet(r) for r in (0, 1, 2, 4)]
    assert green == sorted(set(green)) and green[0] == F(1, 6)
    fourier = sum((j + 1)**2 * F(6, 6 + j * (j + 2))**6 for j in range(1, 13))
    fourier += F(4 * 6**6, 9 * 12**9)
    assert fourier < F(418, 1000) < F(1, 2)
    assert 5 * F(1, 24) - F(3, 2) == -F(31, 24)
    assert 2 * (1 + 3 * F(1, 24)) - F(10, 2) < -1
    # U2 good-step error and bad-step exponent. U3 at the open endpoint.
    assert 4 * F(1, 12) - F(5, 12) == -F(1, 12)
    assert 1 - 2 * F(5, 12) > F(1, 24)
    assert 2 * F(1, 24) - F(1, 12) == 0
    assert 2 * 4 * F(3, 2) == 12 and 2 * F(3, 2) == 3
    print("Dirichlet G(0,0) for r=0,1,2,4:", *(f"{float(x):.10f}" for x in green))
    print(f"CQ4 rational majorant {float(fourier):.10f}; exponents verified")


def bits(mask):
    while mask:
        e = mask & -mask
        yield e
        mask ^= e


class Candidate:
    def __init__(self, n, pairs, pin):
        self.n, self.pin = n, pin
        self.endpoints = {1 << i: uv for i, uv in enumerate(pairs)}
        self.full = (1 << len(pairs)) - 1
        self.masks = range(self.full + 1)
        self.core = [self.prune(mask) for mask in self.masks]
        connected = [self.connectivity(mask) for mask in self.masks]
        self.rank = [x[1] for x in connected]
        self.valid = [s for s in self.masks if s and connected[s][0] and self.core[s] == s]
        # Distance is found from its connected-set definition, independently of DP.
        self.min_size = {(f, e): min((s.bit_count() for s in self.valid
                                       if s & e and s & f == s), default=None)
                         for f in self.masks for e in bits(f)}

    def prune(self, mask):
        while True:
            deg = [0] * self.n
            for e in bits(mask):
                for x in self.endpoints[e]:
                    deg[x] += 1
            cut = next((e for e in bits(mask)
                        if any(deg[x] == 1 and x != self.pin for x in self.endpoints[e])), 0)
            if not cut:
                return mask
            mask ^= cut

    def connectivity(self, mask):
        labels = list(range(self.n))
        touched = set()
        for e in bits(mask):
            u, v = self.endpoints[e]
            touched.update([u, v])
            a, b = labels[u], labels[v]
            labels = [a if x == b else x for x in labels]
        zeta = mask.bit_count() - self.n + len(set(labels))
        return len({labels[x] for x in touched}) == 1, zeta

    def check_orders(self):
        # For every final graph maximize charged steps over all possible last edges.
        worst = [0] * (self.full + 1)
        for f in self.masks:
            for e in bits(f):
                g = f ^ e
                d = self.min_size[f, e]
                assert d is None or d >= 3
                assert self.core[g] & self.core[f] == self.core[g]
                assert (d is not None) == bool(self.core[f] & e)
                assert (d is not None) == (self.core[f] != self.core[g])
                worst[f] = max(worst[f], worst[g] + int(d is not None))
            assert worst[f] <= 2 * self.rank[f]
        return worst


def test_graphs():
    n = 5
    for pin in (None, 0):
        graph = Candidate(n, list(combinations(range(n), 2)), pin)
        maximum = graph.check_orders()
        if pin == 0:
            assert any(graph.rank[m] == 1 and maximum[m] == 2 for m in graph.masks)
        print(f"K5 pin={pin}: {len(graph.masks)} masks, {len(graph.min_size)} directed additions")
    # A bridge survives between two disjoint cycles on six vertices.
    joined = Candidate(6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (2, 3)], None)
    assert joined.min_size[joined.full, 1 << 6] == 7
    assert joined.check_orders()[-1] == 3 and joined.rank[-1] == 2
    print("CQ1/2 and Q2 core monotonicity passed, including both bridge cases")


def multiply(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p - x*q - y*r - z*s, w*q + x*p + y*s - z*r,
            w*r - x*s + y*p + z*q, w*s + x*r - y*q + z*p)


def adjoint(a):
    return a[0], -a[1], -a[2], -a[3]


def density_integrals(graph, words):
    """Exact Haar cubature for K4 with fundamental linear real parts.

    Each frame has degree <= 3. The eight signed coordinate poles integrate all
    real monomials through degree three on S^3, by sign and permutation symmetry.
    """
    poles = [tuple(s * int(j == i) for j in range(4))
             for i in range(4) for s in (-1, 1)]
    grids = [poles if x != graph.pin else [(1, 0, 0, 0)] for x in range(graph.n)]
    totals = [0] * len(graph.masks)
    scale = 144 * 5  # q=1/144 and each Y is word/5
    for frame in product(*grids):
        numer = {e: scale + multiply(multiply(adjoint(frame[u]), words[e]), frame[v])[0]
                 for e, (u, v) in graph.endpoints.items()}
        products = [1] * len(graph.masks)
        for mask in graph.masks:
            if mask:
                e = mask & -mask
                products[mask] = products[mask ^ e] * numer[e]
            totals[mask] += products[mask]
    return [F(v, prod(map(len, grids)) * scale**mask.bit_count())
            for mask, v in enumerate(totals)]


def test_haar():
    pairs = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]
    word_list = [(3, 4, 0, 0), (3, 0, 4, 0), (3, 0, 0, 4),
                 (4, -3, 0, 0), (0, 4, 3, 0), (3, 0, 0, -4)]
    words = {1 << i: w for i, w in enumerate(word_list)}
    assert all(sum(x*x for x in w) == 25 for w in word_list)
    q = F(1, 16 * 3**2)
    results = []
    for pin in (None, 0):
        graph = Candidate(4, pairs, pin)
        z = density_integrals(graph, words)
        for f in graph.masks:
            assert z[f] == z[graph.core[f]] > 0
            for e in bits(f):
                d = graph.min_size[f, e]
                error = abs(z[f] / z[f ^ e] - 1)
                bound = F(0) if d is None else 2 * (2 * 3**2 * q)**d
                assert error <= min(bound, q)
        loop = (1, 0, 0, 0)
        for w in word_list[:4]:
            loop = multiply(loop, w)
        assert loop[0] != 0
        assert z[15] == 1 + 4 * (q / 4)**4 * F(loop[0], 5**4)
        results.append(z)
    assert results[0] == results[1]
    print("SU(2) Haar K4, 2 pin choices, 64 subgraphs each; square discrepancy", results[0][15] - 1)


if __name__ == "__main__":
    test_constants()
    for radius in (1, 2, 3, 4):
        face_flow(radius)
    test_graphs()
    test_haar()
