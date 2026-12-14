"""Finite open-box gluing and the compact U(1) lattice covolume.
All exact tests here use integers or Fractions.  No sampling assertions.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod


def points(lengths):
    return product(*(range(n) for n in lengths))


def move(x, j, lengths=None):
    y = list(x)
    y[j] += 1
    if lengths is not None:
        y[j] %= lengths[j]
    return tuple(y)


def box_cells(origin, lengths, degree):
    """Positive links and plaquettes, with the number of containing faces."""
    for axes in combinations(range(len(lengths)), degree):
        shape = tuple(n + (i not in axes) for i, n in enumerate(lengths))
        for local in points(shape):
            c = sum(x in (0, lengths[i]) and i not in axes
                    for i, x in enumerate(local))
            yield (tuple(a+b for a, b in zip(origin, local)), axes), c


def exact_weights():
    total = 0
    for lengths in ((2, 3, 3, 4), (3, 3, 3, 3), (4, 4, 4, 4)):
        for degree in (1, 2):
            whole = {key: 8 >> c for key, c in box_cells((0,)*4, lengths, degree)}
            glued = Counter()
            for side in points((2,)*4):
                origin = tuple((n//2)*s for n, s in zip(lengths, side))
                child = tuple(n-n//2 if s else n//2 for n, s in zip(lengths, side))
                for key, c in box_cells(origin, child, degree):
                    glued[key] += 8 >> c
            assert dict(glued) == whole
            total += len(whole)
        if len(set(lengths)) == 1:
            m = lengths[0]
            counts = Counter(c for key, c in box_cells((0,)*4, lengths, 1))
            assert counts[2] == 48*m*(m-1) and counts[3] == 32*m
            assert 2*counts[2]+3*counts[3] == 96*m*m
    return total


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def power(a, n):
    out = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            out = matmul(out, a)
        n //= 2
        if n:
            a = matmul(a, a)
    return out


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def positive_z2_transfer(n):
    """2D Wilson weight 9 or 1 on each plaquette, counting link measure."""
    q = 2**n
    mask = q-1
    kernels = [sum(9**(n-(delta ^ g ^ (((g << 1) | (g >> (n-1))) & mask))
                          .bit_count()) for g in range(q)) for delta in range(q)]
    return [[kernels[i ^ j] for j in range(q)] for i in range(q)]


def exact_z2():
    count = 0
    for n in (3, 4):
        a = positive_z2_transfer(n)
        row = sum(a[0])
        assert all(sum(r) == row for r in a)
        for s in (4, 5, 7, 8):
            b = power(a, s)
            assert F(trace(b), row**s) == 1 + F(4, 5)**(n*s)
            assert sum(v*v for r in b for v in r) == trace(power(a, 2*s))
            count += 1
    return count


def exact_double_cube():
    """3D Z2 on [0,1] x [0,1] x [0,X], integer link weights 16 or 1.
    All links lie on at least one open boundary. The direct sum sees
    every configuration exactly once. (F2) is evaluated independently.
    """
    # One transverse square has four perimeter links a_i,
    # the advancing links are g_i on its four vertices.
    # On a full inner layer: 4 single-edge factors w=16 and
    # two coincident full plaquettes phi=4 (one per copy).
    def half(a):
        return (4**(4-a.bit_count())) * (4 if a.bit_count() % 2 == 0 else 1)
    def electric(a, b, g):
        boundary = a ^ b ^ g ^ (((g >> 1) | (g << 3)) & 15)
        return 4**(4-g.bit_count() + 4-boundary.bit_count())

    # On end layers each transverse edge is in two open planes:
    # weight^1/4 per copy, hence weight^1/2 in the double.
    trans = [[half(a)*half(b)*sum(electric(a, b, g) for g in range(16))
              for b in range(16)] for a in range(16)]
    assert trans == list(map(list, zip(*trans)))
    total = 0
    for X in (1, 2):
        edge = dict(box_cells((0, 0, 0), (1, 1, X), 1))
        assert all(c > 0 for c in edge.values())
        idx = {e: i for i, e in enumerate(edge)}
        edges_by_c = {c: sum(1 << idx[e] for e, v in edge.items() if v == c)
                      for c in (1, 2)}
        faces = []
        for (x, (i, j)), c in box_cells((0, 0, 0), (1, 1, X), 2):
            border = ((x, (i,)), (x, (j,)), (move(x, i), (j,)), (move(x, j), (i,)))
            faces.append((sum(1 << idx[e] for e in border), 2 >> c))
        # Powers of 4 in the squared open weight. Histogram suffices.
        counts = Counter()
        for word in range(1 << len(edge)):
            e2 = (edges_by_c[2] & word).bit_count()
            e1 = (edges_by_c[1] & word).bit_count()
            exp = 2*edges_by_c[1].bit_count()+edges_by_c[2].bit_count()-2*e1-e2
            for mask, f in faces:
                if (mask & word).bit_count() % 2 == 0:
                    exp += f
            counts[exp] += 1
        direct = sum(cnt*4**e for e, cnt in counts.items())
        assert direct == sum(map(sum, power(trans, X)))
        total += 1 << len(edge)

    # The trace is the same transverse square with the third axis
    # periodic, with coincident copies on the other two boundaries.
    cyclic = sum(trans[a][b]*trans[b][c]*trans[c][d]*trans[d][a]
                 for a, b, c, d in points((16,)*4))
    assert cyclic == trace(power(trans, 4))
    p = [sum(map(sum, power(trans, j))) for j in range(4, 10)]
    assert all(p[j]**4 <= p[0]**4 * cyclic**j for j in range(len(p)))
    # Real symmetric nonnegative matrices need not be PSD.
    a = [[1, 5], [5, 1]]
    w = [power(a, j)[0][0] for j in range(4, 10)]
    assert all(w[j]**4 <= w[0]**4 * trace(power(a, 4))**j for j in range(len(w)))
    return total


def bareiss(M):
    """Fraction-free determinant on the SPD Gram matrices below."""
    a = [r[:] for r in M]
    old = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1, len(a)):
            c = a[i][k]
            for j in range(k+1, len(a)):
                q, r = divmod(a[i][j]*pivot-c*a[k][j], old)
                assert not r
                a[i][j] = q
        old = pivot
    return a[-1][-1]


def gram(rows, n):
    result = [[0]*n for _ in range(n)]
    for row in rows:
        for i, x in row:
            for j, y in row:
                result[i][j] += x*y
    return result


def compact_covolume(lengths):
    """Integral basis of exact 2-forms via a tree and four seam gauges."""
    x = list(points(lengths))
    m = len(x)
    start = x[0]
    ix = {v: j-1 for j, v in enumerate(x)}
    links = list(product(x, range(4)))
    d0 = []
    tree = set()
    for v in x[1:]:
        j = max(i for i in range(4) if v[i])
        y = list(v)
        y[j] -= 1
        tree.add((tuple(y), j))
    for v, j in links:
        h = move(v, j, lengths)
        d0.append([(ix[u], z) for u, z in ((v, -1), (h, 1)) if u != start])
    detprime = m*bareiss(gram(d0, m-1))
    # Every direction has length two or three, all squared
    # frequencies are integers.
    assert detprime == prod(sum({2:4, 3:3}[n] for n, k in zip(lengths, v) if k)
                            for v in x[1:])
    seams = set()
    for j, n in enumerate(lengths):
        s = [0]*4
        s[j] = n-1
        seams.add((tuple(s), j))
    free = {e: j for j, e in enumerate(e for e in links if e not in tree | seams)}
    assert len(free) == 3*(m-1)
    d1 = []
    for v in x:
        for i, j in combinations(range(4), 2):
            a = (((v, i), 1), ((move(v, i, lengths), j), 1),
                 ((move(v, j, lengths), i), -1), ((v, j), -1))
            d1.append([(free[e], z) for e, z in a if e in free])
    g = bareiss(gram(d1, len(free)))
    assert g*m == detprime**2
    return (len(free), len(str(g)))


@lru_cache(maxsize=None)
def log_D_bound(I, lengths):
    """Explicit (F4) exponent in units of B, replacing p by its upper bound."""
    if len(I) == 1:
        a = tuple((1 + (i in I))*n for i, n in enumerate(lengths))
        return F(prod(a), min(a)**4)
    low = min(lengths[j] for j in I)
    u = 1 << (low.bit_length()-1)
    box = [4 if j in I else n for j, n in enumerate(lengths)]
    bound = F(130*prod(box))
    depth = 4
    while depth <= u:
        for i in I:
            new = lengths[i] if depth == u else 2*depth
            if new > depth:
                small = tuple(j for j in I if j != i)
                bound += F(new-depth, depth)*log_D_bound(small, tuple(box))
                box[i] = new
        depth *= 2
    assert tuple(box) == lengths
    return bound


def check_geometry():
    areas = []
    for r in (4, 7, 16, 63, 128, 512, 1024):
        bound = log_D_bound((0, 1, 2, 3), (r,)*4)
        assert 0 < bound < 10**8 * r*r
        areas.append((r, round(float(bound/r**2), 3)))
    return {"glued_cell_counts":exact_weights(), "ordinary_Z2_traces":exact_z2(),
            "double_3D_Z2_configurations":exact_double_cube(),
            "compact_U1_gram_dim_digits":[compact_covolume(a) for a in
                                           ((2,2,2,2), (2,2,2,3), (2,2,3,3))],
            "recursive_log_bound_over_B_area":areas}
