"""Finite checks for BRANCH.md and LOCAL.md. Standard library only."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb
from random import Random


# a b acts first by b and then by a.
GROUP = list(permutations(range(3)))
ONE = GROUP[0]


def mul(a, b):
    return tuple(a[i] for i in b)


def inv(a):
    return tuple(a.index(i) for i in range(3))


def word(*elements):
    x = ONE
    for g in elements:
        x = mul(x, g)
    return x


def conjugacy(values):
    return min(tuple(word(g, a, inv(g)) for a in values) for g in GROUP)


def commuting(values):
    return all(mul(g, h) == mul(h, g) for g, h in combinations(values, 2))


def kind(a):
    if a == ONE:
        return 0
    return 1 if mul(a, a) == ONE else 2


def matrix_product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def check_group():
    # All powers and moments in this test are rational.
    assert Q(44) / Q(22, 7) ** 2 > 4  # elementary pi < 22/7
    for g in GROUP:
        character = sum(j == i for i, j in enumerate(g)) - 1
        assert character == (2, 0, -1)[kind(g)]
    counts, triple, triple_w = Counter(), Counter(), defaultdict(Counter)
    for y, z, x, t in product(GROUP, repeat=4):
        if not commuting((y, z, x, t)):
            continue
        u, v = conjugacy((y, z, x)), conjugacy((y, z, t))
        counts[u, v] += 1
        triple[u] += 1
        # Fixing a representative of the spatial loops represents the visible
        # field in seam gauge. Gauge randomization is independent of t.
        triple_w[y, z, x][v] += 1
    labels = sorted(triple)
    assert len(labels) == 21 and set(triple.values()) == {6}
    assert sum(counts.values()) == 126
    assert len({u[:2] for u in labels}) == 8
    assert Counter(Counter(u[:2] for u in labels).values()) == {3: 5, 2: 3}
    m = [[Q(counts[u, v], 6) for v in labels] for u in labels]
    for u, row in zip(labels, m):
        assert sum(row) == 1
        for v, p in zip(labels, row):
            assert p == Q(counts[v, u], 6)
            if u[:2] != v[:2]:
                assert not p
            elif u[:2] == (ONE, ONE):
                numerators = [[1, 3, 2], [3, 3, 0], [2, 0, 4]]
                assert p == Q(numerators[kind(u[2])][kind(v[2])], 6)
            else:
                assert p == Q(1, sum(w[:2] == u[:2] for w in labels))
    for visible, c in triple_w.items():
        i = labels.index(conjugacy(visible))
        assert [Q(c[v], sum(c.values())) for v in labels] == m[i]
    best = Q(sum(max(row) for row in m), 21)
    assert best == Q(26, 63)
    assert Q(sum(max(c.values()) for c in triple_w.values()), 126) == best
    f = [(1, -1, 0)[kind(x)] if y == z == ONE else 0 for y, z, x in labels]
    assert sum(f[i] * p * f[j] for i, row in enumerate(m)
               for j, p in enumerate(row)) / 21 == Q(-1, 63)
    square = matrix_product(m, m)
    cube = matrix_product(square, m)
    # (M-I)(6 M^2 - 2 M - I)=0 on the nontrivial 3 by 3 block.
    for i, u in enumerate(labels):
        if u[:2] == (ONE, ONE):
            for j in range(len(labels)):
                assert 6 * cube[i][j] - 8 * square[i][j] + m[i][j] + (i == j) == 0
    gap = sum(abs(a - b) for row, other in zip(m, cube)
              for a, b in zip(row, other)) / 42
    i, j = [next(i for i, u in enumerate(labels)
                 if u[:2] == (ONE, ONE) and kind(u[2]) == k) for k in (1, 2)]
    assert m[i][j] == 0 < cube[i][j]
    assert gap == Q(65, 2268) and gap/6 == Q(65, 13608)
    # B14 with a deliberately nonuniform conditional table in the other factor.
    other = [[Q(1, 6), Q(1, 7)], [Q(1, 5), 1-Q(1, 6)-Q(1, 7)-Q(1, 5)]]
    combined = [[p*a/21 for p in row for a in line] for row in m for line in other]
    assert sum(map(sum, combined)) == 1
    assert sum(map(max, combined)) == best * sum(map(max, other))
    print("S3 commuting quadruples 126, classes 21, best", best,
          "three-step TV", gap, "lower bound", gap / 6)


def sites(shape):
    return product(*(range(n) for n in shape))


def step(shape, x, axis):
    return x[:axis] + ((x[axis] + 1) % shape[axis],) + x[axis + 1:]


def tree(shape):
    """Oriented edges directed away from the root, in reconstruction order."""
    if not shape:
        return []
    result = [((0,) + x, j + 1) for x, j in tree(shape[1:])]
    result.extend(((t,) + x, 0) for t in range(shape[0] - 1)
                  for x in sites(shape[1:]))
    return result


def gauge(shape, b, g):
    return {(x, i): word(g[x], v, inv(g[step(shape, x, i)]))
            for (x, i), v in b.items()}


def fix(shape, b):
    g = {(0,) * len(shape): ONE}
    for x, i in tree(shape):
        y = step(shape, x, i)
        assert y not in g
        g[y] = mul(g[x], b[x, i])
    result = gauge(shape, b, g)
    assert all(result[e] == ONE for e in tree(shape))
    return result


def curls(shape, b):
    return {(x, i, j): word(b[x, i], b[step(shape, x, i), j],
                            inv(b[step(shape, x, j), i]), inv(b[x, j]))
            for x in sites(shape) for i, j in combinations(range(len(shape)), 2)}


def loops(shape, b):
    return tuple(word(*(b[(0,) * i + (t,) + (0,) * (len(shape) - i - 1), i]
                        for t in range(shape[i]))) for i in range(len(shape)))


def reconstruct(shape, plaquettes, h):
    if not shape:
        return {}
    reduced = {(x[1:], i-1, j-1): p for (x, i, j), p in plaquettes.items()
               if x[0] == 0 and i > 0}
    b0 = reconstruct(shape[1:], reduced, h[1:])
    b = {((0,) + x, j + 1): p for (x, j), p in b0.items()}
    end = shape[0] - 1
    for t in range(end):
        for x in sites(shape[1:]):
            v = (t,) + x
            b[v, 0] = ONE
            for j in range(1, len(shape)):
                b[(t+1,) + x, j] = mul(plaquettes[v, 0, j], b[v, j])
    b[(end,) + (0,) * (len(shape) - 1), 0] = h[0]
    for x, j in tree(shape[1:]):
        v = (end,) + x
        z = step(shape, v, j+1)
        # p = w(x) U_0(x,j) w(x')^-1 U_last(x,j)^-1.
        b[z, 0] = word(inv(b[v, j+1]), inv(plaquettes[v, 0, j+1]),
                       b[v, 0], b[(0,) + x, j+1])
    return b


def check_trees():
    rng = Random(111112)
    checked = 0
    for shape in [(2, 3), (3, 2, 3), (2, 3, 2, 3)]:
        for _ in range(40):
            raw = {(x, i): rng.choice(GROUP)
                   for x in sites(shape) for i in range(len(shape))}
            b = fix(shape, raw)
            c = curls(shape, b)
            assert any(p != ONE for p in c.values())
            assert loops(shape, b) == loops(shape, raw)
            assert sum(v != ONE for v in c.values()) == sum(
                v != ONE for v in curls(shape, raw).values())
            assert b == reconstruct(shape, c, loops(shape, b))
            checked += 1
    # The observable outside a prescribed temporal seam stays literally
    # unchanged for all admissible values of the time holonomy.
    shape = (2, 2, 2, 2)
    g = {x: rng.choice(GROUP) for x in sites(shape)}
    shots = 0
    for x, y, z in product(GROUP, repeat=3):
        mask = None
        for t in GROUP:
            if not commuting((t, x, y, z)):
                continue
            b = {(v, i): ((t, x, y, z)[i] if v[i] == 1 else ONE)
                 for v in sites(shape) for i in range(4)}
            b = gauge(shape, b, g)
            assert set(curls(shape, b).values()) == {ONE}
            visible = {e: a for e, a in b.items() if e[1] != 0 or e[0][0] == 0}
            if mask is None:
                mask = visible
            assert mask == visible
            shots += 1
    assert shots == 126
    print("tree reconstruction", checked, "nonflat fields, seam tests", shots)


def check_local():
    # Conditional iid non-constant labels. Exact equality in L3.
    for k in (4, 8, 16, 81):
        for p in [Q(1, 5), Q(2, 3), Q(1, 2)]:
            risk = sum(comb(k, j) * p**j * (1-p)**(k-j) * (Q(j, k)-p)**2
                       for j in range(k+1))
            assert risk == (p-p*p)/k
    # Four latent binary labels, independent fair coins. With probability
    # eta put the x label in every cell, otherwise use independent fair bits.
    # Conditional on any label the 2-band error is <= 3 eta by coupling.
    for eta in (Q(0), Q(1, 20000), Q(1, 251)):
        k, delta = 16, 3*eta
        mean_variance = (1-eta)/(4*k) + eta/4
        for axis in range(4):
            explained = eta**2/4 if axis == 1 else 0
            assert abs(mean_variance - explained - (Q(1, 4)-explained)/k) <= 10*delta
        assert eta**2/4 <= 4/Q(k) + 40*delta
        assert (eta/2)**2 <= (1/Q(k)+10*delta)/2
        assert eta**2 <= 4/Q(k) + 40*delta
    # A two-window equality test. In ordinary samples bits are independent,
    # in rare samples each t-row has its own bit, constant along x.
    # Hence the law is exactly invariant under separate x-shifts in each row.
    # Enumerate all four arrangements in L8 without sampling error.
    for p in (Q(1, 3), Q(1, 2)):
        for eta in (Q(0), Q(1, 1000), Q(1, 9)):
            r = p*p + (1-p)**2
            h = {'L': (1-eta)*r + eta, 'R': r}
            b = {}
            for a, c in product('LR', repeat=2):
                # First group uses x=0,2; second group x=1,3.
                points = [(0, 0), (0 if a == 'L' else 1, 2),
                          (2, 1), (2 if c == 'L' else 3, 3)]
                b[a, c] = Q(0)
                for prob, keep_rows in [(1-eta, False), (eta, True)]:
                    keys = [row if keep_rows else (row, x) for row, x in points]
                    keys0 = sorted(set(keys))
                    for values in product(range(2), repeat=len(keys0)):
                        n = sum(values)
                        weight = prob*p**n*(1-p)**(len(keys0)-n)
                        d = dict(zip(keys0, values))
                        w, x, y, z = [d[j] for j in keys]
                        if w == x and y == z:
                            b[a, c] += weight
                # For either axis, 4-band TV <= 5 eta by a mixture coupling.
                assert abs(b[a, c]-h[a]*h[c]) <= 2*5*eta
                assert abs(b[a, c]-r*r) <= 2*5*eta
            assert (h['L']-h['R'])**2 <= 8*(5*eta+5*eta)
            assert b['L', 'L']-b['L', 'R']-b['R', 'L']+b['R', 'R'] == eta*(1-r)**2
    print("local moments 12, four-axis perturbations 3, window arrangements 24")


if __name__ == "__main__":
    check_group()
    check_trees()
    check_local()
    print("all exact checks passed")
