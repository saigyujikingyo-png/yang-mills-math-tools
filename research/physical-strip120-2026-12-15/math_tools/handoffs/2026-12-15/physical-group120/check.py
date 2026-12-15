"""Small independent tests for physical-group120. Python standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import cos, exp, expm1, fsum, gcd, isclose, lcm, log, log1p, pi, sqrt, tanh
from pathlib import Path
import re


EDGES = tuple(combinations(range(4), 2))
ONE = (1, 2, 4, 8)


def dot(a, b):
    return (a & b).bit_count() % 2


def sign(a, b):
    return 1 - 2 * dot(a, b)


def face(i, j):
    return 1 << EDGES.index(tuple(sorted((i, j))))


def pair(g, a, b):
    return sum(((g >> k) & 1) * (dot(a, 1 << i) * dot(b, 1 << j)
                                 ^ dot(a, 1 << j) * dot(b, 1 << i))
               for k, (i, j) in enumerate(EDGES)) % 2


def pull(g, basis):
    return sum(pair(g, basis[i], basis[j]) << k
               for k, (i, j) in enumerate(EDGES))


def kernel(g):
    return {v for v in range(16) if not any(pair(g, v, w) for w in ONE)}


def background(axis, m, e):
    spatial = tuple(i for i in range(4) if i != axis)
    total = 0
    for i, a in enumerate(spatial):
        if e & (1 << i):
            total ^= face(axis, a)
        if m & (1 << i):
            total ^= face(spatial[i - 1], spatial[i - 2])
    return total


def fourier(seq):
    return tuple(sum(sign(a, v) * y for v, y in enumerate(seq))
                 for a in range(len(seq)))


def orbit(source, generators):
    visited = {source}
    todo = [source]
    while todo:
        for item in generators(todo.pop()):
            if item not in visited:
                visited.add(item)
                todo.append(item)
    return visited


def backgrounds():
    transvections = [tuple(x ^ (b if x == a else 0) for x in ONE)
                    for a in ONE for b in ONE if a != b]
    ranks = {g: 5 - len(kernel(g)).bit_length() for g in range(64)}
    assert Counter(ranks.values()) == {0: 1, 2: 35, 4: 28}
    for g in [0, face(0, 1), face(0, 1) ^ face(2, 3)]:
        found = orbit(g, lambda x: (pull(x, t) for t in transvections))
        assert found == {u for u in ranks if ranks[g] == ranks[u]}
    for axis, m in product(range(4), range(8)):
        row = [background(axis, m, e) for e in range(8)]
        if m:
            assert all(ranks[g] == 2 + 2 * dot(m, e) for e, g in enumerate(row))
        for h, a, b in ((37, 5, 5), (109, 29, 5), (8, 0, 0)):
            obs = fourier([(h, a, b)[ranks[g] // 2] for g in row])
            if m == 0:
                assert obs == (h + 7*a,) + (h-a,)*7
            else:
                assert obs == tuple(4*(a+b) if k == 0 else 4*(a-b) if k == m else 0
                                    for k in range(8))
    # Positive integral Fourier data without the compensated translations.
    fake = {g: 1 + 8*sum(v in kernel(g) for v in ONE) for g in ranks}
    for axis, m in product(range(4), range(8)):
        row = [fake[background(axis, m, e)] for e in range(8)]
        assert all(x >= 0 and x % 8 == 0 for x in fourier(row))
        if m == 0:
            assert row == [33, 17, 17, 9, 17, 9, 9, 1]
    print("G2, G17    64 backgrounds, congruence orbits 1/35/28, 96 Fourier tables")


def tiny_wilson():
    # Z/2 Wilson on a 2 x 2 x 1 x 1 box, weight 2 if positive and 1 otherwise.
    sites = tuple(product(range(2), range(2), range(1), range(1)))

    def shift(x, i):
        return tuple(a ^ int(i == j and i < 2) for j, a in enumerate(x))

    def edge(x, i):
        return 4 * sites.index(x) + i

    columns = [0] * 16
    twists = [0] * 6
    for u, x in enumerate(sites):
        for k, (i, j) in enumerate(EDGES):
            bit = 1 << (6*u + k)
            for a in [edge(x, i), edge(shift(x, i), j),
                      edge(shift(x, j), i), edge(x, j)]:
                columns[a] ^= bit  # self loops may occur twice
            if x[i] == x[j] == 0:
                twists[k] ^= bit
    hist = Counter({0: 1})
    u = 0
    for x in range(1, 1 << 16):  # reflected Gray ordering
        u ^= columns[(x & -x).bit_length()-1]
        hist[u] += 1
    assert sum(hist.values()) == 65536
    table = {}
    for g in range(64):
        shift_mask = sum(w for k, w in enumerate(twists) if g & (1 << k))
        table[g] = sum(count << (24 - (key ^ shift_mask).bit_count())
                       for key, count in hist.items())
    for axis, m in product(range(4), range(8)):
        row = [table[background(axis, m, e)] for e in range(8)]
        assert min(row) > 0 and max(row) == row[0] <= table[0]
        spectrum = fourier(row)
        assert min(spectrum) >= 0
        assert fourier(spectrum) == tuple(8*z for z in row)
        for e in range(8):
            for b in (1, 2, 4):
                # Binary cross product with m gives the incident edges.
                k = b.bit_length() - 1
                extra = sum(dot(m, 1 << (3-k-j)) << j for j in range(3) if j != k)
                anti = sum(y for a, y in enumerate(spectrum) if dot(extra, a))
                assert 8*abs(row[e] - row[e ^ extra]) <= 2*anti
    # Plane 01 has one evenness constraint and 32 lifts. Each loop direction
    # carries a four-site Ising square with each edge counted twice.
    assert table[0] == 2**4 * 32 * (2**4+6*2**2+1) * (2*2**8+12*2**4+2)**2
    print(f"G6, G7a    65536 fields, {len(hist)} face patterns, Z0={table[0]}, "
          f"min Zeta={min(table.values())}")


def compensation():
    n = 8
    cases = 0
    for q in (2, 4, 8):
        step = n // q
        for p in range(1, q+1):
            assert q % gcd(p, 2*q) == 0
            assert any((p*k) % (2*q) == q for k in range(2*q))
        for b, m in product(range(3), range(8)):
            def corr(x, j):
                return int(j != b and x[j] == 0 and 1 <= x[b] <= step
                           and dot(m, 1 << (3-b-j)))

            def move(x, j, k=1):
                return tuple((a + k*(j == i)) % n for i, a in enumerate(x))

            def seam(x, i, j):
                return int(x[i] == x[j] == 0 and dot(m, 1 << (3-i-j)))

            for x in product(range(n), repeat=3):
                for i, j in combinations(range(3), 2):
                    dc = (corr(x, i) ^ corr(move(x, i), j) ^
                          corr(move(x, j), i) ^ corr(x, j))
                    assert dc == seam(x, i, j) ^ seam(move(x, b, -step), i, j)
                    cases += 1
                for j in range(3):
                    want = int(j != b and x[j] == 0 and dot(m, 1 << (3-b-j)))
                    assert sum(corr(move(x, b, -k*step), j) for k in range(q)) == want
    # Defects in the cyclic inequality for positive heat on 2q points.
    for q, rate in product((4, 16, 64, 256), (.01, .1, 1., 10., 50.)):
        eig = [exp(-rate*(1-cos(pi*j/q))) for j in range(2*q)]
        mass = fsum(v*v for v in eig)
        anti = fsum(v*v for v in eig[1::2])
        second = fsum((v*v-v)**2 for v in eig)
        for p in range(1, q+1):
            deficit = fsum(v*v*(1-cos(pi*p*j/q)) for j, v in enumerate(eig))
            assert anti <= 64*(second + sqrt(mass*deficit)) + 1e-12
    print(f"G7, G8     {cases} plaquette compensation identities, 20 cyclic heat tests")


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def trans(a):
    return list(map(list, zip(*a)))


def tr(a):
    return sum(a[j][j] for j in range(len(a)))


def plus(a, b, scale=1):
    return [[x + scale*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def norm2(a):
    return sum(x*x for row in a for x in row)


def det(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def egcd(a, b):
    if not b:
        return (abs(a), 1 if a > 0 else -1, 0)
    g, s, t = egcd(b, a % b)
    return g, t, s - (a // b)*t


def marked_basis():
    eye = [[F(1), F(0)], [F(0), F(1)]]
    seg = [((1, 1), F(3, 4)), ((1, -1), F(5, 4)), ((1, 0), F(1, 2)),
           ((1, 1), F(3, 2)), ((1, -1), F(1, 2)),
           ((0, 1), F(16, 15)), ((1, 0), F(8, 3))]
    old = eye
    for (x, y), scale in seg:
        uv = [[x, y], [-y, x]]
        start = mul(uv, old)
        a, b = start[0]
        denom = lcm(a.denominator, b.denominator)
        ai, bi = int(a*denom), int(b*denom)
        g, s, t = egcd(ai, bi)
        change = [[s, -bi // g], [t, ai // g]]
        raw = mul(start, change)
        change = mul(change, [[1, 0], [-int(raw[1][0] // raw[1][1]), 1]])
        red = mul(start, change)
        assert det(change) == 1 and red[0] == [F(g, denom), 0]
        assert 0 <= red[1][0] < red[1][1]
        for u in (F(1), (1+scale)/2, scale):
            stretch = mul(trans(uv), mul([[u, 0], [0, 1]], uv))
            new = mul([[F(1, det(uv)), 0], [0, F(1, det(uv))]], mul(stretch, old))
            assert mul(mul(uv, new), change) == [[u*red[0][0], 0], red[1]]
        old = new
    assert old == [[1, 1], [0, 1]]
    # Group generated on marked cycles. Columns encoded as three bits.
    def changes(a):
        for i, j in permutations(range(3), 2):
            yield tuple(x ^ (a[j] if k == i else 0) for k, x in enumerate(a))

    group = orbit((1, 2, 4), changes)
    assert len(group) == 168
    for v in range(1, 8):
        images = Counter(sum(dot(v, b) << j for j, b in enumerate(a)) for a in group)
        assert images == {a: 24 for a in range(1, 8)}
    print("G19-G22    7 rational stretches, 21 basis tests, GL3 order 168")


def slopes():
    for r in (F(1, 2), F(1), F(2)):
        turns = int(2/r)
        assert F(turns)*r == 2
        p, q = (r/2, r/2), (-1, 1)
        assert tuple(y + turns*x for x, y in zip(p, q)) == (0, 2)
        basis = (1, 2 ^ (turns % 2), 4, 8)
        for c in range(8):
            old = background(0, 0, c)
            new = pull(old, basis)
            assert new == old ^ ((face(1, 2) if c & 2 else 0) ^
                                 (face(1, 3) if c & 4 else 0))*(turns % 2)
            assert (old == new) == (r != 2 or c < 2)
    # Standard cube in (p,q) seam basis (e1,e2-e1) gives a pure electric
    # insertion precisely for a wedge of d with v.
    directions = list(ONE) + [x ^ y for x, y in combinations(ONE, 2) for _ in (1, -1)]
    for d, v in product(directions, range(16)):
        a = next(x for x in ONE if x & d)
        basis = (a,) + tuple(b ^ (a if b & d else 0) for b in ONE if b != a)
        eta = sum((dot(d, ONE[i])*dot(v, ONE[j]) ^ dot(d, ONE[j])*dot(v, ONE[i])) << k
                  for k, (i, j) in enumerate(EDGES))
        c = sum(dot(v, b) << j for j, b in enumerate(basis[1:]))
        assert pull(eta, basis) == background(0, 0, c)
        assert (not c) == (v == 0 or v == d)
    print("G9, G29, G35    256 wedge closures, 24 period changes incl. odd control")


def folded():
    # Symbolic Z/2 edges. Each carries one formal free variable (a bit above
    # bit zero), and bit zero records the seam sign. Match entire face words
    # by parity, not only partition sums. Coordinates are (u,v,z,t).
    checks = nfaces = ncross = 0
    V, Z, j = 4, 2, 2
    for slant, H, shift, eps, c in product((False, True), (2, 4),
                                           (0, 2), (-1, 1), range(8)):
        U = 2*H
        inc = (((1, -1, 0, 0), (1, 1, 0, 0)) if slant else
               ((1, 0, 0, 0), (0, 1, 0, 0))) + ((0, 0, 1, 0), (0, 0, 0, 1))
        normal = (0, 1) if slant else (0,)
        direction = (-1, -1, eps, 1)

        def layer(u, steps):
            return ((u, v, z, t) for v in range(V) for z in range(Z)
                    for t in range(steps) if not slant or (u-v) % 2 == 0)

        words = {(x, i): 2 << k for k, (x, i) in enumerate(
            (x, i) for u in range(U) for x in layer(u, j) for i in range(4))}

        def advance(x, i, times=1):
            return tuple(a+times*b for a, b in zip(x, inc[i]))

        def reduce(x):
            u, v, z, t = x
            return (u % U, (v - (u//U)*shift) % V, z % Z, t % (2*j))

        def flip(x):
            u, v, z, t = x
            return (-u, -v, eps*z, t+j)

        def f(v, z):
            return dot(c, 2)*(v//V) + dot(c, 4)*(z//Z)

        def w(x):
            if x[3] % (2*j) >= j:
                x = flip(x)
            u, v, z, _ = x
            k = u // U
            return (dot(c, 1)*k + f(v - shift*k, z)) % 2

        def link(x, i):
            u, v, z, t = reduce(x)
            if t < j:
                return words[(u, v, z, t), i]
            y = flip(x)
            if direction[i] < 0:
                y = advance(y, i, -1)
            return words[reduce(y), i] ^ w(x) ^ w(advance(x, i))

        def plaquette(x, a, b):
            return (link(x, a) ^ link(advance(x, a), b) ^
                    link(x, b) ^ link(advance(x, b), a))

        def half(x, side):
            # An xy face centered at x in (u,v); its two endpoints have
            # tangent coordinates v-1,v+1 and the same t,z.
            u, v, z, t = x
            if side == 0:
                return link((u, v-1, z, t), 1) ^ link((u, v+1, z, t), 0)
            root = (u-1, v, z, t)
            return link(root, 0) ^ link(root, 1)

        time_words = Counter(plaquette(x, a, b) for x, _ in words if _ == 0
                             for a, b in EDGES)
        folded_words = Counter()
        edge_words = Counter()
        for u in range(H+1):
            boundary = u in (0, H)
            side = int(u == H)
            for x in layer(u, 2*j):
                _, v, z, t = x
                if boundary:
                    val = f(v, z) if t < j else side*dot(c, 1)+f(side*shift-v, eps*z)
                    assert w(x) == val % 2
                for i in range(4):
                    if (u == H if i in normal else (boundary and t >= j)):
                        continue
                    edge_words[link(x, i) >> 1] += 1
                for a, b in EDGES:
                    if slant and (a, b) == (0, 1):
                        continue
                    if (u == H if a in normal else (boundary and t >= j)):
                        continue
                    folded_words[plaquette(x, a, b)] += 1
            if slant:
                for _, v, z, t in layer(u-1, j if boundary else 2*j):
                    x = (u, v, z, t)
                    if boundary:
                        y = (u, side*shift-v, eps*z, t+j)
                        value = (half(x, side) ^ half(y, side) ^
                                 w((u, v-1, z, t)) ^ w((u, v+1, z, t)))
                        assert value == plaquette((u-1, v, z, t), 0, 1)
                        ncross += 1
                    else:
                        value = half(x, 0) ^ half(x, 1)
                    folded_words[value] += 1
        assert folded_words == time_words
        assert edge_words == Counter(word >> 1 for word in words.values())
        nfaces += sum(time_words.values())
        checks += 1
    print(f"G23c       {checks} folded boxes, {nfaces} symbolic Z2 faces, "
          f"{ncross} paired diagonal plaquettes")


def masks():
    # A positive symmetric near-idempotent Gram kernel. Masks are symmetric,
    # but their entries are split before any operator products are taken.
    checks = 0
    for n, scale in product((4, 5, 6), (100, 200, 400)):
        raw = [[F(scale if i == j else 1, scale+n-1)
                for j in range(n)] for i in range(n)]
        w = mul(raw, trans(raw))
        w2 = mul(w, w)
        w3 = mul(w, w2)
        z = tr(mul(w2, w2))
        h = [[[w[i][j] if min(i, j) == a else F(0)
               for j in range(n)] for i in range(n)] for a in range(n)]
        h2 = [mul(y, y) for y in h]
        wt = [norm2(y) for y in h]
        p = [tr(mul(y, w3)) / z for y in h]
        b = [norm2(y) for y in h2]
        assert min(wt) >= F(4, 5) and max(wt) <= F(6, 5)
        assert all(0 <= x*x-y <= F(1, 100) for x, y in zip(wt, b))
        assert sum((x-z*y)**2 for x, y in zip(wt, p)) <= max(wt)*norm2(plus(w3, w, -1))
        all_equal = adjacent = two_pairs = F(0)
        for i, j, k, l in product(range(n), repeat=4):
            a, c, d, e = min(i, j), min(j, k), min(k, l), min(l, i)
            value = w[i][j] * w[j][k] * w[k][l] * w[l][i]
            all_equal += (a == c == d == e) * value
            adjacent += (a != c) * value
            two_pairs += (a == c != d == e) * value
        assert sum(b) == all_equal
        assert sum(tr(mul(x, y)) for i, x in enumerate(h2)
                   for j, y in enumerate(h2) if i != j) == two_pairs
        rem = w2
        for y in h2:
            rem = plus(rem, y, -1)
        assert tr(rem) == 0 and min(map(min, rem)) >= 0
        assert norm2(rem) <= adjacent == tr(mul(w2, rem))
        left = sum(norm2(plus(y, mul(w, y), -1)) for y in h)
        assert left == norm2(plus(w2, w, -1)) + 2*tr(mul(w, rem)) - adjacent
        # Principal vectors computed on the masked kernels directly.
        psi = []
        for y in h:
            vec = [[1.] for _ in range(n)]
            for _ in range(12):
                vec = mul(y, vec)
                size = sqrt(norm2(vec))
                vec = [[v[0]/size] for v in vec]
            psi.append(vec)
            assert size > .8
        gram = sum(mul(trans(x), y)[0][0]**2 for i, x in enumerate(psi)
                   for j, y in enumerate(psi) if i != j)
        drift = sum(norm2(plus(x, mul(w, x), -1)) for x in psi)
        assert gram <= float(two_pairs)/.8**4 + 1e-12
        assert drift <= float(left)/.8**2 + 1e-12
        # Use a cyclic group of state permutations. The min mask has errors.
        for k in range(n):
            moved = lambda i: (i + k) % n
            error = sum(w[i][j]*w3[i][j] for i, j in product(range(n), repeat=2)
                        if moved(min(i, j)) != min(moved(i), moved(j)))
            discrep = sum((h[a][i][j]-h[moved(a)][moved(i)][moved(j)])**2
                          for i, j, a in product(range(n), repeat=3))
            dif = sum((psi[a][i][0]-psi[moved(a)][moved(i)][0])**2
                      for i, a in product(range(n), repeat=2))
            assert discrep <= 4*error + 2*norm2(plus(w, w3, -1))
            assert dif <= 2*float(discrep)/.6**2 + 1e-12
            checks += 1
    print(f"G25-G27    9 Gram kernels, {checks} symmetry transformations")


def subgroups(rank):
    def extensions(h):
        for v in range(1, 2**rank):
            if v not in h:
                yield h | frozenset(x ^ v for x in h)
    return orbit(frozenset({0}), extensions)


def solve_three(eqs):
    # c0 + c1 t1 + c2 t2 + c3 t3 = 0
    a = [list(map(F, row[1:]+(-row[0],))) for row in eqs]
    for j in range(3):
        pivot = next((k for k in range(j, 3) if a[k][j]), None)
        if pivot is None:
            return None
        a[j], a[pivot] = a[pivot], a[j]
        a[j] = [x / a[j][j] for x in a[j]]
        for i in range(3):
            if i != j:
                a[i] = [x - a[i][j]*y for x, y in zip(a[i], a[j])]
    return tuple(row[-1] for row in a)


def involutions():
    hs = subgroups(3)
    assert len(hs) == 16
    profiles = {tuple(F(sum(v in h for v in range(8) if v.bit_count() == k), num)
                      for k, num in ((1, 3), (2, 3), (3, 1))) for h in hs}
    constraints = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
                   (1, 1, -1, -1), (1, -1, -1, 1), (1, -3, 3, -1)]
    vertices = set()
    for eqs in combinations(constraints, 3):
        p = solve_three(eqs)
        if p and all(sum(x*y for x, y in zip(row, (1,)+p)) >= 0 for row in constraints):
            vertices.add(p)
    assert vertices and vertices <= profiles
    hs4 = subgroups(4)
    assert len(hs4) == 67
    for h in hs4:
        for g in combinations(range(8), 4):
            left = sum((8 ^ a) in h for a in g)
            right = 1 + sum((a ^ b) in h for a, b in combinations(g, 2))
            assert left <= right
    # Real 18-dimensional representation, then twice plus the trivial one.
    multiplicity = ((4, 0), (2, 0), (1, 1), (0, 2))
    table = {}
    for perm, flips, c in product(permutations(range(3)), range(8), range(8)):
        value = 0
        for a in range(8):
            transformed = sum(dot(a, 1 << i) << j for i, j in enumerate(perm))
            if transformed == a:
                even, odd = multiplicity[a.bit_count()]
                value += sign(a, c) * (even + sign(7, flips)*odd)
        table[perm, flips, c] = 1 + 2*value
    assert len(table) == 384 and min(table.values()) == 1
    center = [table[(0, 1, 2), 0, c] for c in range(8)]
    inverted = [table[(0, 1, 2), 7, c] for c in range(8)]
    assert center == [37] + [5]*7
    assert inverted == [17, 17, 17, 1, 17, 1, 1, 1]
    special = (0, 1, 2, 4)
    lhs = sum(inverted[c] for c in special)
    rhs = center[0] + sum(center[i ^ j] for i, j in combinations(special, 2))
    assert (lhs, rhs) == (68, 67)
    print(f"G28        {len(vertices)} cubic vertices, 67 subgroups x 70 quadruples, "
          f"384 positive characters, excluded {lhs}>{rhs}")


def corrected_affinities():
    for n, r in product((4, 6, 8), (F(1, 8), F(1, 5))):
        a = [[(1-r)*(i == j)+r/n for i in range(n)] for j in range(n)]
        a2 = mul(a, a)
        z = tr(a2)
        x = z**2 / norm2(a2)
        density = [[v*v/z for v in row] for row in a]
        doubled = [[v*v*x/z**2 for v in row] for row in a2]
        assert sum(map(sum, density)) == sum(map(sum, doubled)) == 1
        R = [[x*v/z for v in row] for row in a2]
        corr = plus(plus(R, R), mul(R, R), -1)
        for k in range(n):
            def affinity(p):
                return fsum(sqrt(p[i][j]*p[(i+k) % n][j])
                            for i, j in product(range(n), repeat=2))
            lhs = float(x)*(2*affinity(density) - affinity(doubled))
            rhs = float(sum(corr[i][(i+k) % n] for i in range(n)))
            assert isclose(lhs, rhs, abs_tol=1e-13)
    print("G23, G28   corrected affinities from 36 pairs of endpoint laws")


def joint_orbits():
    directions = list(ONE) + [a ^ b for a, b in combinations(ONE, 2) for _ in (1, -1)]
    for k in (4, 5, 16):
        covered = {a for a in range(16) if any(not dot(a, d) for d in directions[:k])}
        assert covered == set(range(15 if k == 4 else 16))
    # Mixtures of fixed copies and copies of V acting on its 16 elements.
    for nfixed, nfree in ((0, 1), (1, 0), (5, 3), (17, 2)):
        h = nfixed + 8*nfree
        r = F(nfixed, h)
        law = {}
        for j in range(nfixed):
            law[((j, 0),) * 16] = F(1, h)
        for j, v in product(range(nfree), range(16)):
            key = tuple((j+nfixed, min(v, v ^ d)) for d in directions)
            assert key not in law
            law[key] = F(1, 2*h)
        assert sum(law.values()) == 1 and len(law) == (2-r)*h

        def translate(index, value, v):
            j, u = value
            return (j, 0) if j < nfixed else (j, min(u ^ v, u ^ v ^ directions[index]))

        for i, d in enumerate(directions):
            margin = Counter()
            for a, p in law.items():
                margin[a[i]] += p
            assert len(margin) == h and set(margin.values()) == {F(1, h)}
            trace = [sum(translate(i, val, v) == val for val in margin) for v in range(16)]
            assert trace == [h if v in (0, d) else nfixed for v in range(16)]
            mult = fourier(trace)
            assert mult[0] == 16*(h - 7*nfree)
            for beta in range(1, 16):
                assert mult[beta] == (0 if dot(d, beta) else 16*nfree)
        for a, p in law.items():
            stabilizers = [{v for v in range(16) if translate(i, val, v) == val}
                           for i, val in enumerate(a)]
            joint = set.intersection(*stabilizers)
            kappa = max(map(len, stabilizers)) // len(joint)
            assert h*p*kappa == 1
        for c in (F(1, 7), F(1), F(4), F(51)):
            value = sum(p / (1+c*h*p) for p in law.values())
            assert value == r/(1+c) + (1-r)/(1+c/2)
    # Two independent copies of the orbit number across two groups of axes.
    # Same center profile, but support four times the lower bound.
    h = 8*4
    law = Counter()
    for u, w, v in product(range(4), range(4), range(16)):
        label = tuple((u if i < 2 else w, min(v, v ^ d)) for i, d in enumerate(directions))
        law[label] += F(1, 256)
    assert len(law) == 8*h and sum(law.values()) == 1
    assert sum(p/(1+h*p) for p in law.values()) > F(2, 3)
    print("G30-G36    4 equality models, 1 strict example, 14+1 nonzero slow sectors")


def product_sets():
    # Noncommutative test, including unequal left and right product sets.
    group = list(permutations(range(3)))
    compose = [[group.index(tuple(p[i] for i in q)) for q in group] for p in group]
    inv = [row.index(0) for row in compose]
    subsets = [tuple(i for i in range(6) if mask & (1 << i)) for mask in range(1, 64)]
    distinct = 0
    for s in subsets:
        left = {compose[inv[g]][h] for g, h in product(s, repeat=2)}
        right = {compose[g][inv[h]] for g, h in product(s, repeat=2)}
        distinct += left != right
        for supp in subsets:
            f = [(x+1)*int(x in supp) for x in range(6)]
            t = [sum(f[x]*f[compose[g][x]] for x in range(6)) for g in range(6)]
            l = sum(t[g] for g in left)
            r = sum(t[g] for g in right)
            assert sum(t[g] for g in s)**2 <= l*r
    assert distinct > 0
    # The scalar raw-vs-corrected four-term difference in section 7.5.
    for n in (128, 512, 2048, 8192):
        delta = 32768 / n**3
        for t in [1/n**2, 1/n, 2/n, .5, 1., 2.]:
            a = n**6*exp(-delta*t/48)*expm1(delta*t) + 65536*n*n*exp(-n*t)
            assert a > 384*37*n*n
        lam = [47*delta/48, -delta/48, 0, -n]
        counts = [n**6, 47*n**6, 37*n**2, 65536*n**2]
        z1, z2 = (fsum(c*exp(t*v) for v, c in zip(lam, counts)) for t in (1, 2))
        # Complement character minus the trivial character: in G28 its
        # left-minus-right is +3 for the complement and -3 for the trivial.
        corr = [1-(z1/z2*exp(v)-1)**2 for v in lam]
        diff = 3*n**6*(corr[1]-corr[0]) + n*n*corr[2] - 3*65536*n*n*corr[3]
        exact_diff = (3*n**6*((z1/z2*exp(lam[0])-1)**2 -
                              (z1/z2*exp(lam[1])-1)**2) + n*n*corr[2] -
                      3*65536*n*n*corr[3])
        assert abs(diff - exact_diff) <= 1e-15 * n**6
        assert n*n <= exact_diff <= n*n + 4*32768**2
    print(f"G28a       3969 noncommutative tests, {distinct} unequal product sets, "
          "4 spectral controls")


def theta(s, alternate=False):
    if s < 1:
        shift = .5 if alternate else 0
        return fsum(exp(-pi*(k+shift)**2/s) for k in range(-16, 17))/sqrt(s)
    return fsum((-1 if alternate and k % 2 else 1)*exp(-pi*s*k*k)
                for k in range(-16, 17))


def maxwell(x, y, z=1., rho=.5, g=1.25):
    volume = x*y*z
    sides = (x, y, z)
    freqs = [sqrt(sum((k/s)**2 for k, s in zip(vec, sides)))
             for vec in product(range(-13, 14), repeat=3) if any(vec)]

    def heat(t):
        ans = exp(-6 * fsum(log1p(-exp(-2*pi*t*v)) for v in freqs))
        for d in sides:
            ans *= (theta(t*g*g*d*d/volume)*theta(t*d*d/(g*g*volume)))**3
        return ans

    k1, k2, k3 = [heat(j*rho*x) for j in (1, 2, 3)]

    def corrected(d):
        def q(s):
            return theta(s, True)/theta(s)
        s = rho*x*g*g*d*d/volume
        return 2*q(s) - q(2*s)

    return k1*k1/k2, k1*k3/(k2*k2)-1, corrected(x) - corrected(z)


def controls():
    v1, v3 = [1/tanh(pi*t/32) for t in (1, 3)]
    u = 2*sqrt(v1*v3)/(v1+v3)
    assert 0 < u**6 < u**2 < 1
    print(f"compact U1 affinity bounds, 1 & 3 colors    {u**2:.8f}, {u**6:.8f}")
    for grow in (True, False):
        a, b = [maxwell(x, x if grow else 2) for x in (48, 96)]
        ratio = b[0]/a[0]
        assert isclose(ratio, 8 if grow else 1, rel_tol=1e-10)
        assert b[1] > 0 and isclose(b[1], a[1], rel_tol=1e-10)
        assert isclose(b[2], 1 if grow else a[2], abs_tol=1e-10)
        print(f"Maxwell {'Y=x' if grow else 'Y=2'}    X96/X48={ratio:.8f}, "
              f"V/X={b[1]:.8f}, (Lx-Lz)/X={b[2]:.8f}")
    # Scale-independent finite heat trace; strict log-convexity only.
    k = [1+2*exp(-j)+exp(-4*j) for j in range(1, 4)]
    assert k[0]*k[2] > k[1]**2 and 1 < k[0]**2/k[1] < 4
    # Spin chain length 6, exp(2 beta)=2. External fields -6 beta, 0, 6 beta.
    interaction = [[2, 1], [1, 2]]
    for fields in product((-6, 0, 6), repeat=7):
        tab = [[1, 0], [0, 1]]
        for j, b in enumerate(fields):
            if j:
                tab = mul(tab, interaction)
            tab = mul(tab, [[2**max(b, 0), 0], [0, 2**max(-b, 0)]])
        assert det(tab) == 3**6 * 2**sum(map(abs, fields))
        total = sum(map(sum, tab))
        l = sum(tab[0]) - sum(tab[1])
        r = sum(row[0]-row[1] for row in tab)
        together = 2*tr(tab)-total
        assert 0 < 4*det(tab) == together*total - l*r
    print("fixed-shape two-scale heat check and 2187 Ising chain minors")


def check_page():
    here = Path(__file__).resolve().parent
    md = (here / "README.md").read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)\s]+)\)", md)
    for link in links:
        assert not link.startswith(("http:", "https:", "/"))
        assert (here / link.split("#")[0]).is_file(), link
    tags = re.findall(r"\\tag\{(G\d+[a-z]?)\}", md)
    assert set(tags) == {"G"+str(i) for i in range(1, 37)} | {
        "G23a", "G23b", "G23c", "G28a"}
    assert len(set(tags)) == len(tags)
    assert md.count(r"\[") == md.count(r"\]")
    assert md.count(r"\(") == md.count(r"\)")
    stack = []
    for side, env in re.findall(r"\\(begin|end)\{(\w+)\}", md):
        if side == "begin":
            stack.append(env)
        else:
            assert stack.pop() == env
    assert not stack
    print(f"README     {len(links)} local links ({len(set(links))} distinct), {len(tags)} tags")


if __name__ == "__main__":
    backgrounds()
    tiny_wilson()
    compensation()
    marked_basis()
    slopes()
    folded()
    masks()
    involutions()
    corrected_affinities()
    product_sets()
    joint_orbits()
    controls()
    check_page()
    print("physical-group120: OK")
