"""Offline, read-only, standard library. Run via python3 -B check.py."""
from collections import Counter
from fractions import Fraction
from itertools import product, permutations, combinations
from math import log
from random import Random
from pathlib import Path
import re


# S3 elements in the three-dimensional permutation representation.
S = list(permutations(range(3)))
N = len(S)
G = range(N)
M = [[S.index(tuple(x[y[i]] for i in range(3))) for y in S] for x in S]
I = [M[x].index(0) for x in G]
b = [sum(x[i] != i for i in range(3)) for x in S]  # three times the price
conj = [[M[M[x][y]][I[x]] for y in G] for x in G]


def mul(*args):
    result = 0
    for x in args:
        result = M[result][x]
    return result


def comm(x, y):
    return mul(x, y, I[x], I[y])


def shift(v, axis, L):
    return tuple((x + (axis == i)) % L for i, x in enumerate(v))


def magnetic_list(L):
    sites = list(product(range(L), repeat=3))
    return [
        (v, i, j)
        for v in sites
        for i, j in combinations(range(3), 2)
        if (i == 0 and v[0] < L - 1)
        or (i == 1 and v[0] == 0 and v[1] < L - 1)
        or (i == 1 and v[0] == 0 and v[1] == L - 1 and v[2] < L - 1)
        or (i == 0 and j == 2 and v[0] == L - 1 and v[1] == 0 and v[2] < L - 1)
        or (i == 0 and j == 1 and v[0] == L - 1 and v[1] < L - 1)
    ]


def edges_of_face(f, L):
    v, i, j = f
    return ((v, i), (shift(v, i, L), j), (shift(v, j, L), i), (v, j))


def face(X, f, L):
    x, y, z, w = [X[e] for e in edges_of_face(f, L)]
    return mul(x, y, I[z], I[w])


def tree_edge(e, L):
    v, i = e
    return all(v[h] == 0 for h in range(i)) and v[i] != L - 1


def roots(L):
    return [(tuple(L - 1 if j == i else 0 for j in range(3)), i) for i in range(3)]


def template(L, x):
    return {(v, i): x[i] if v[i] == L - 1 else 0
            for v in product(range(L), repeat=3) for i in range(3)}


def reconstruction():
    rng = Random(32171)
    solved = 0
    for L in (3, 4, 5, 6):
        fixed = {e: 0 for e in template(L, [0] * 3) if tree_edge(e, L)}
        assert len(fixed) == L**3 - 1
        fs = magnetic_list(L)
        assert len(fs) == 2 * L**3 - 2
        for trial in range(8):
            a = [rng.randrange(N) for _ in range(3)]
            X = template(L, a)
            if trial:
                for e in X.keys() - fixed.keys():
                    X[e] = rng.randrange(N)
            targets = {f: face(X, f, L) for f in fs}
            if trial == 0:
                assert set(targets.values()) == {0}
            # Solve in an independently discovered order, by exhaustive group search.
            Y = fixed.copy()
            Y.update({e: X[e] for e in roots(L)})
            todo = set(fs)
            while todo:
                count = 0
                for f in sorted(todo):
                    missing = set(edges_of_face(f, L)) - Y.keys()
                    if len(missing) != 1:
                        continue
                    e, = missing
                    possibilities = []
                    for g in G:
                        Y[e] = g
                        if face(Y, f, L) == targets[f]:
                            possibilities.append(g)
                    Y[e], = possibilities
                    todo.remove(f)
                    solved += 1
                    count += 1
                assert count
            assert X == Y
    print("independent S3 plaquette elimination", solved)


def graphs():
    tested = 0
    for L in [8, 10, 16, 20, 26, 30]:
        sites = set(product(range(L), repeat=3))
        used = set()
        for j in range(1, L // 2):
            root = (j,) * 3
            verts = {v for v in sites if sum(x in {j, L - j} for x in v) >= 2}
            assert len(verts) == 12 * L - 16
            assert not (used & verts)
            used |= verts
            for axis in range(3):
                rev = {tuple((-x if i == axis else x) % L for i, x in enumerate(v))
                       for v in verts}
                assert rev == verts
            explored = {root}
            close, tree = [], []
            for i in range(3):
                v = root
                for _ in range(L - 1):
                    tree.append((v, i))
                    v = shift(v, i, L)
                    assert v not in explored
                    explored.add(v)
                close.append((v, i))
                assert shift(v, i, L) == root
            while explored != verts:
                additions = {}
                for v in explored:
                    for i in range(3):
                        w = shift(v, i, L)
                        if w in verts - explored:
                            additions[w] = (v, i)
                assert additions
                tree.extend(additions.values())
                explored |= additions.keys()
            assert len(set(tree + close)) == 12 * L - 14
            # Check all exact tree and cycle equations, including noncommuting seams.
            for a in product(G, repeat=3):
                g = (sum(a) + j) % N
                a2 = [conj[I[g]][x] for x in a]
                H = {root: g}
                for v, i in tree:
                    w = shift(v, i, L)
                    H[w] = mul(I[a[i]], H[v], a2[i]) if v[i] == L - 1 else H[v]
                assert set(H) == verts
                for v, i in close:
                    assert H[v] == H[root]
                tested += 1
    print("reflected graph closures", tested)


def spin_kernel():
    # Rectangular 4x2x2, exact small instance of (10). Four free spins.
    shape = (4, 2, 2)
    sites = list(product(*(range(d) for d in shape)))
    rows = []
    for v in sites:
        for i, n in enumerate(shape):
            w = tuple((v[h] + (h == i)) % shape[h] for h in range(3))
            rows.append((v, w, i if v[i] == n - 1 else 3))
    free = [v for v in sites if v[1:] == (1, 1)]
    energies = [[[b[M[conj[a][y]][I[x]]] for y in G] for x in G] for a in G]
    pins = (1, 2)
    checks = 0
    for h in pins:
        for k in G:
            commuting = [a for a in G if not comm(a, h) and not comm(a, k)]
            if len(commuting) == 1:
                continue
            H = {v: (h if v[1] == 0 else k) for v in sites}
            totals = {}
            for A in product(commuting, repeat=3):
                if any(comm(x, y) for x, y in combinations(A, 2)):
                    continue
                costs = [(v, w, energies[(A + (0,))[i]]) for v, w, i in rows]
                result = 0
                for values in product(G, repeat=len(free)):
                    H.update(zip(free, values))
                    e = sum(T[H[v]][H[w]] for v, w, T in costs)
                    result += 1 << (3 * len(costs) - e)
                totals[A] = result
                for i in range(3):
                    less = list(A)
                    less[i] = 0
                    assert result <= totals[tuple(less)]
                checks += 1
    print("pinned S3 spin reflection", checks)


def magnetic_torus():
    # Genuine periodic three-dimensional Z2 Wilson torus on 2^3 sites.
    L = 2
    variables = [e for e in template(L, [0] * 3) if not tree_edge(e, L)]
    idx = {e: 1 << i for i, e in enumerate(variables)}
    assert len(variables) == 17
    faces = [(v, i, j) for v in product(range(L), repeat=3)
             for i, j in combinations(range(3), 2)]
    masks = [sum(idx.get(e, 0) for e in edges_of_face(f, L)) for f in faces]
    loops = [idx[e] for e in roots(L)]
    totals = Counter()
    for x in range(1 << len(idx)):
        n = sum((mask & x).bit_count() % 2 for mask in masks)
        totals[tuple(int(bool(x & m)) for m in loops)] += 1 << (len(masks) - n)
    partition = sum(totals.values())
    assert 8 * totals[(0, 0, 0)] >= partition
    print("Z2 three-loop bound", Fraction(totals[(0, 0, 0)], partition))


def matmul(A, B):
    columns = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in A]


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def trmul(A, B):
    return sum(A[i][j] * B[j][i] for i in range(len(A)) for j in range(len(A)))


def s3_transfer():
    # Genuine S3 Wilson one-site space. Distinct gauge orbits retain their Haar sizes.
    def orbit(x):
        return min(tuple(conj[h][a] for a in x) for h in G)
    sizes = Counter(orbit(x) for x in product(G, repeat=3))
    reps = sorted(sizes)
    magnetic = [sum(b[comm(x, y)] for x, y in combinations(X, 2)) for X in reps]
    F = [k for k, e in enumerate(magnetic) if e == 0]
    assert len(reps) == 49 and len(F) == 21
    W = []
    for i, X in enumerate(reps):
        row = []
        for j, Y in enumerate(reps):
            el = [sum(b[mul(x, h, I[y], I[h])] for x, y in zip(X, Y)) for h in G]
            row.append(sizes[Y] * sum(1 << (36 - magnetic[i] - magnetic[j] - 2 * e)
                                      for e in el))
        W.append(row)
    cur = W
    for _ in range(6):
        assert all(cur[i][i] <= cur[0][0] * sizes[x] for i, x in enumerate(reps))
        assert all(cur[i][i] << (2 * magnetic[i]) <= cur[0][0] * sizes[x]
                   for i, x in enumerate(reps))
        cur = matmul(cur, W)
    R = matmul(W, W)
    R2 = matmul(R, R)
    D = len(reps)
    # Verify the joint positive-type lower bound on all three one-site loops.
    Z = sum(sizes[x] * 2 ** (9 - e) for x, e in zip(reps, magnetic))
    for mask in range(1, 8):
        weight = sum(sizes[x] * 2 ** (9 - e) for x, e in zip(reps, magnetic)
                     if all(x[j] == 0 for j in range(3) if (mask >> j) & 1))
        assert weight * 6 ** mask.bit_count() >= Z
    p0 = Fraction(tr(R) ** 2, tr(R2))
    rank_end = Fraction(sum(R[i][i] for i in F) ** 2,
                        sum(R[i][j] * R[j][i] for i in F for j in F))
    assert 1 < rank_end <= len(F)
    # u = 3 ln(2) j, one magnetic pulse on a 2-step circle.
    for k in [0, 1, 2, 4, 8]:
        d = [1 << ((9 - m) * k) for m in magnetic]
        A = [[d[i] * v for v in row] for i, row in enumerate(R)]
        z = tr(A)
        z2 = trmul(A, A)
        p = Fraction(z * z, z2)
        deriv1 = sum(magnetic[i] * A[i][i] for i in range(D))
        deriv2 = sum(magnetic[i] * A[i][j] * A[j][i]
                     for i, j in product(range(D), repeat=2))
        second = sum(magnetic[i] * magnetic[j] * A[i][j] * A[j][i]
                     for i, j in product(range(D), repeat=2))
        assert second * z2 >= deriv2 * deriv2
        # Compare the signed price derivative with differentiating finite polynomials.
        first_poly = Counter()
        second_poly = Counter()
        for i in range(D):
            first_poly[magnetic[i]] += R[i][i]
            for j in range(D):
                second_poly[magnetic[i] + magnetic[j]] += R[i][j] * R[j][i]
        def logderiv(polynomial):
            values = {u: n << ((18 - u) * k) for u, n in polynomial.items()}
            return Fraction(sum(u * v for u, v in values.items()), sum(values.values()))
        assert (2 * logderiv(first_poly) - logderiv(second_poly)
                == 2 * (Fraction(deriv1, z) - Fraction(deriv2, z2)))
        overlap2 = Fraction(trmul(R, A)**2, trmul(R, R) * z2)
        assert 0 < overlap2 <= 1 and p >= 1
    print("S3 ordinary Wilson 4D, orbits, flat orbits", D, len(F))
    print("rank at zero, rank at endpoint, integrated signed cost",
          float(p0), float(rank_end), log(float(p0 / rank_end)))


def free_cylinder():
    # All 2x2x1 Z2 spatial slices, no gauge quotient. 12 edges, 4 sites.
    # Summing time spins gives a translation-invariant electric kernel over the bits.
    shape = (2, 2, 1)
    sites = list(product(*(range(a) for a in shape)))
    edges = [(v, i) for v in sites for i in range(3)]
    bit = {e: 1 << j for j, e in enumerate(edges)}
    def next_site(v, i):
        return tuple((v[k] + (k == i)) % shape[k] for k in range(3))
    faces = [bit[(v,i)] ^ bit[(next_site(v,i),j)] ^ bit[(next_site(v,j),i)] ^ bit[(v,j)]
             for v in sites for i,j in combinations(range(3), 2)]
    twists = []
    for h in product((0,1), repeat=len(sites)):
        a = dict(zip(sites,h))
        twist = sum(bit[v,i] for v,i in edges if a[v] != a[next_site(v,i)])
        twists.append(twist)
    entries = 1 << len(edges)
    price = [sum((mask & x).bit_count() % 2 for mask in faces) for x in range(entries)]
    magnet = [1 << (2 * (len(faces) - b)) for b in price]
    el = [sum(1 << (2 * (len(edges) - (x ^ t).bit_count())) for t in twists)
          for x in range(entries)]
    # Compute the diagonal with two boundary magnetic half-weights divided out.
    # Walsh transform in integers, and compare selected entries against explicit sums.
    def walsh(src):
        x = list(src)
        width = 1
        while width < len(x):
            for start in range(0, len(x), 2 * width):
                for i in range(start, start + width):
                    x[i],x[i + width] = x[i] + x[i + width], x[i] - x[i + width]
            width *= 2
        return x
    vals = walsh(a*b for a,b in zip(walsh(z*z for z in el), walsh(magnet)))
    assert all(v % entries == 0 for v in vals)
    assert min(vals) < vals[0] == max(vals)
    for x in [0, 1, 234, 567, 3842]:
        assert entries * sum(el[x ^ y]**2 * magnet[y] for y in range(entries)) == vals[x]
    print("unrestricted 4D Z2 cylinder diagonal", len(vals), "maximizers", vals.count(vals[0]))


def center_transfer():
    # One-site Z2^3 spatial holonomies. Each of three links takes a Z2 value.
    # The 8x8 temporal transfer is genuine (commutator plaquettes cost zero).
    group = range(8)
    W = [[4 ** (3 - (x ^ y).bit_count()) for y in group] for x in group]
    powers = [[[int(x == y) for y in group] for x in group]]
    for j in range(1, 17):
        powers.append(matmul(powers[-1], W))
    count = 0
    for p, q in combinations(range(1, 9), 2):
        Ap, Aq = powers[p - 1], powers[q - 1]
        num, den = trmul(Ap, Aq) ** 2, trmul(Ap, Ap) * trmul(Aq, Aq)
        cp, cq = [[Fraction(x, P[0][0]) for x in P[0]] for P in [Ap, Aq]]
        def dot(x, y):
            return sum(u * v for u, v in zip(x, y))
        assert Fraction(num, den) == dot(cp, cq)**2 / (dot(cp, cp) * dot(cq, cq))
        assert -0.5 * log(num / den) <= 4 * float(sum((x-y)**2 for x, y in zip(cp, cq)))
        # Signed derivative using raw finite polynomials, with both pulses D at 0, b.
        # Tilt by the three primitive Wilson loops on one marked spatial slice.
        w = [x.bit_count() for x in group]
        def partition(b, c):
            pair = powers[b], powers[c]
            poly = Counter()
            for i, j in product(group, repeat=2):
                poly[w[i]+w[j]] += pair[0][i][j] * pair[1][j][i]
            assert sum(poly.values()) == tr(powers[b+c])
            P1 = sum(v << (6-i) for i, v in poly.items())
            D1 = sum(i * (v << (6-i)) for i, v in poly.items())
            return poly[0], P1, D1
        pp, qq, pq = partition(p, p), partition(q, q), partition(p, q)
        assert pq[0]**2 == pp[0] * qq[0]
        # d/d log(z) of the angle's log squared inverse affinity
        qderiv = Fraction(pp[2], pp[1]) + Fraction(qq[2], qq[1]) - 2 * Fraction(pq[2], pq[1])
        def pulse_cost(b, c):
            rows = [[powers[b][i][j] * powers[c][j][i] << (6 - w[i] - w[j])
                     for j in group] for i in group]
            return Fraction(2 * sum(w[i] * sum(rows[i]) for i in group), sum(map(sum, rows)))
        assert qderiv == pulse_cost(p,p) + pulse_cost(q,q) - 2 * pulse_cost(p,q)
        count += 1
    print("Z2 Wilson center angles and two-pulse derivatives", count)


def exponents():
    n = 0
    for D in range(1, 1001):
        m = 48 * D + 1
        assert 18 * D + (Fraction(1, 2) - 3 + 2) * (m - 1) == -6 * D
        assert 120 * D + 6 * (-21 * D + Fraction(1, 4)) <= -2
    for rank in range(2, 160):
        for z in range(1, rank + 1):
            v = z * (2 * rank - z + 1) - 3 * z - (rank - z)
            assert v == z * (2 * rank - z - 1) - rank
            assert v >= 0 and (v == 0) == (rank == 2)
            n += 1
    # Triple and quadruple annuli in su(2). Their relative sizes scale differently.
    for j in range(1, 41):
        r = Fraction(1, 4**j)
        triple = sum(Fraction(1, 2**(9 * i)) * (r * 4**i)**4 for i in range(j + 1))
        quadruple = sum(Fraction(1, 2**(12 * i)) * (r * 4**i)**6 for i in range(j + 1))
        assert r**4 <= triple < 2*r**4
        assert quadruple == (j + 1)*r**6
    print("cutoff dimensions, root estimates, annuli", 1000, n, 40)


def readback():
    tags = []
    for name in ["README.md", "FOREST.md", "MAGNET.md", "AFFINE.md", "THERMAL.md"]:
        s = Path(__file__).with_name(name).read_text(encoding="utf8")
        tags += [int(i) for i in re.findall(r"\\tag\{(\d+)\}", s)]
        assert s.count(r"\[") == s.count(r"\]")
        assert s.count(r"\(") == s.count(r"\)")
    assert tags == list(range(1, 28))
    print("formula tags", len(tags))


if __name__ == "__main__":
    readback()
    reconstruction()
    graphs()
    spin_kernel()
    magnetic_torus()
    s3_transfer()
    center_transfer()
    free_cylinder()
    exponents()
