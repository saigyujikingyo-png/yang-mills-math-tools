"""Exact finite checks for O1–O27. No files, sampling or external packages."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product

AXES = tuple((i,) for i in range(1, 5))
DIAGS = tuple((i, j * sign) for i, j in combinations(range(1, 5), 2)
              for sign in (1, -1))
DIRECTIONS = AXES + DIAGS
PAIRS = tuple(combinations(DIRECTIONS, 2))
PERMS = tuple(permutations(range(1, 5)))
SIGNS = tuple(product((1, -1), repeat=4))
WEYL = tuple(tuple(i * s for i, s in zip(g, sign))
             for g in PERMS for sign in SIGNS)
IDENTITY = (1, 2, 3, 4)
V = tuple(range(16))
M = tuple(product(V, range(8)))  # unique representative for (v,t) mod (15,15)


def bit(i):
    return 1 << (abs(i) - 1)


def line(d):
    return sum(bit(i) for i in d)


def canonical(x, y):
    return (x, y) if y < 8 else (x ^ 15, y ^ 15)


def add(x, y):
    return canonical(x[0] ^ y[0], x[1] ^ y[1])


def move(g, i):
    return g[abs(i) - 1] * (1 if i > 0 else -1)


def compose(a, b):
    return tuple(move(a, i) for i in b)


def act_dir(g, d):
    z = tuple(sorted((move(g, i) for i in d), key=abs))
    return z if z[0] > 0 else tuple(-i for i in z)


def permute(g, x):
    return sum(bit(i) for j, i in enumerate(g, 1) if x & bit(j))


def act(g, x):
    return canonical(*(permute(g, u) for u in x))


def mirror(d):
    z = list(IDENTITY)
    if len(d) == 1:
        z[d[0] - 1] *= -1
    else:
        i, j = d
        z[i - 1], z[abs(j) - 1] = -j, (-i if j > 0 else i)
    return tuple(z)


def pair_type(d, e):
    if len(d) > len(e):
        d, e = e, d
    a, b = line(d), line(e)
    if len(e) == 1:
        return "OO"
    if len(d) == 1:
        return "in" if a & b else "out"
    return "same" if a == b else ("cross" if a & b else "disjoint")


def check_group():
    assert len(set(WEYL)) == 384 and len(PAIRS) == 120
    families = Counter(pair_type(*pair) for pair in PAIRS)
    assert families == {"OO": 6, "in": 24, "out": 24, "same": 6,
                        "cross": 48, "disjoint": 12}
    first = {pair_type(d, e): (d, e) for d, e in PAIRS}
    for k, (d, e) in first.items():
        orbit = {frozenset((act_dir(g, d), act_dir(g, e))) for g in WEYL}
        assert len(orbit) == families[k]
        assert all(pair_type(*p) == k for p in orbit)
    patterns = []
    for selected in product((0, 1), repeat=6):
        keep = {k for k, flag in zip(families, selected) if flag}
        adj = {u: {v for v in DIRECTIONS if u == v or pair_type(u, v) in keep}
               for u in DIRECTIONS}
        if all(adj[i] == adj[j] for i in DIRECTIONS for j in adj[i]):
            patterns.append((len(adj[(1,)]), len(adj[(1, 2)])))
    assert set(patterns) == set(product((1, 4), (1, 2, 4, 12))) | {(16, 16)}
    assert len(patterns) == 9
    for d, e in PAIRS:
        a, b = mirror(d), mirror(e)
        k = {"cross": 3, "in": 4}.get(pair_type(d, e), 2)
        z = IDENTITY
        for power in range(1, k + 1):
            z = compose(compose(a, b), z)
            assert (z == IDENTITY) == (power == k)
        if k == 3:
            g = compose(a, b)
            assert act_dir(g, d) == e
            assert compose(a, compose(g, a)) == compose(b, a)
        if k == 4:
            r = compose(a, b)
            z = compose(r, r)
            assert compose(a, compose(b, a)) == compose(z, b)
            assert act_dir(z, d) == d and act_dir(z, e) == e
    print("Weyl", len(WEYL), "pair multiplicities", dict(families),
          "transitive patterns", len(patterns))


def check_shears():
    # New basis (p, qp-b) has determinant -1. The spectator travels on p only.
    count = 0
    for x, xp in product((Q(1, 2), Q(1), Q(2), Q(7, 3)), repeat=2):
        for q in (2, 4):
            p = (xp / q, x / q)
            b = (0, x)
            assert (q * p[0] - b[0], q * p[1] - b[1]) == (xp, 0)
            assert p[0] * x == p[1] * xp
            for m, n in product(range(-3, 4), repeat=2):
                old = ((m + q * n) * p[0], (m + q * n) * p[1] - n * x)
                assert old == (m * p[0] + n * xp, m * p[1])
                assert (m + q * n) % 2 == m % 2
                count += 1
    for r in (Q(1, 2), Q(1)):
        q = 2 / r
        assert q.denominator == 1 and q % 2 == 0
        p = (r / 2, r / 2)
        assert (-1 + q * p[0], 1 + q * p[1]) == (0, 2)
    assert 2 * Q(1, 4) - Q(1, 2) == 0
    print("O4 rational period and exchange checks", count, "+ 2 oblique bases")


def check_collision():
    count = 0
    for a in product(range(2), repeat=9):
        n = sum(a)
        row = [sum(a[3*i:3*i+3]) for i in range(3)]
        col = [sum(a[j::3]) for j in range(3)]
        if min(row + col) == 0:
            continue
        support = [divmod(i, 3) for i in range(9) if a[i]]
        tv = sum((abs(Q(i == k, row[i]) - Q(j == l, col[j]))
                  for (i, j), (k, l) in product(support, repeat=2)), Q()) / (2*n)
        assert tv == 1 - sum(Q(1, n * max(row[i], col[j])) for i, j in support)
        e = 1 - Q(3, n)
        assert e <= tv <= 4 * e
        rs = [1 - sum(Q(1, row[i] * col[j]) for k, j in support if k == i)
              for i in range(3)]
        assert all(0 <= t <= 1 for t in rs)
        assert sum(Q(p, n) * t for p, t in zip(row, rs)) == e
        count += 1
    print("O5–6 unequal-margin binary tables", count)


def quotient(x, d):
    return min(x, x ^ line(d))


def label(d, X):
    """O12 encoded as the least representative in V/<d>."""
    v, t = X
    if len(d) == 1:
        return quotient(v ^ (15 if t & line(d) else 0), d)
    i, j = [a for a in IDENTITY if not bit(a) & line(d)]
    w = (bit(i) if bit(j) & t else 0) ^ (bit(j) if bit(i) & t else 0)
    return quotient(v ^ w, d)


def reduced(x, d, e):
    a, b = line(d), line(e)
    return min(x, x ^ a, x ^ b, x ^ a ^ b)


def ordinary(x):
    return tuple((label((i,), x) & bit(j)) != 0
                 for i in IDENTITY for j in IDENTITY if i != j)


def check_linear():
    solutions = set()
    edges = [(i, j) for i in IDENTITY for j in IDENTITY if i != j]
    for u in product((False, True), repeat=12):
        w = dict(zip(edges, u))
        if all((w[k, i] ^ w[k, j]) == (w[l, i] ^ w[l, j])
               for i, j, k, l in PERMS):
            solutions.add(u)
    assert len(solutions) == 128
    assert {ordinary(x) for x in M} == solutions
    for d in DIRECTIONS:
        c = Counter(label(d, x) for x in M)
        assert len(c) == 8 and set(c.values()) == {16}
        assert all(label(d, act(mirror(d), x)) == label(d, x) for x in M)
        assert all(label(d, add(x, (p, 0))) == quotient(label(d, x) ^ p, d)
                   for x in M for p in V)
        for g in PERMS:
            e = act_dir(g, d)
            for x in M:
                assert label(e, act(g, x)) == quotient(permute(g, label(d, x)), e)
    for d, e in PAIRS:
        if pair_type(d, e) == "out":
            for x in M:
                assert reduced(label(d, x), d, e) == reduced(label(e, x), d, e)
    print("O8–9 all binary arrays", 2**12, "solutions", len(solutions),
          "labeled states", len(M))


def check_affine():
    equiv = []
    for rows in product(range(8), repeat=3):
        if all(bool(rows[g[i]-1] & bit(g[j])) == bool(rows[i] & bit(j+1))
               for g in permutations((1, 2, 3)) for i, j in product(range(3), repeat=2)):
            equiv.append(rows)
    assert len(equiv) == 4
    kept = []
    for x, y, z in equiv:
        p, q = x ^ y ^ z, x ^ y
        differences = (8 * (int(p == 7) - int(p == 1)),
                       8 * (int(q == 3) - int(q == 1)))
        assert min(differences) >= 0
        if differences == (0, 0):
            kept.append((x, y, z))
    assert kept == [(0, 0, 0)]

    for i, j in combinations(IDENTITY, 2):
        k, l = (s for s in IDENTITY if s not in (i, j))
        s = mirror((i, -j))
        cs = [x for x in M if add(x, act(s, x)) == (0, 0)
              and label((i, -j), x) == 0]
        assert len(cs) == 8
        accepted = []
        for c in cs:
            def fixed(d):
                return sum(label(d, add(act(s, (v, 0)), c)) == v
                           for v in V if quotient(v, d) == v)
            m1, m2 = fixed((k,)), fixed((k, l))
            assert m1 == 4 and m2 in (0, 4)
            if m1 == m2:
                accepted.append(c)
        m = bit(i) | bit(j)
        assert set(accepted) == {canonical(v, t) for v in (0, m) for t in (0, m)}

    # All adjacent generator prescriptions are removed by changing the origin.
    images = Counter()
    for x in M:
        images[tuple(add(x, act(mirror((i, -(i+1))), x)) for i in (1, 2, 3))] += 1
    assert len(images) == 4**3 and set(images.values()) == {2}
    print("O10–11 equivariant flips", len(equiv), "surviving", len(kept),
          "swap prescriptions", len(images))



def parity(x):
    return -1 if x.bit_count() % 2 else 1


def orbit(t):
    return min(t.bit_count(), 4 - t.bit_count())


def weights(abc):
    # Integer mass on each represented (v,t). The orbit weights are C,A,B2.
    c, a, b = abc
    return [n * w for n, w in zip((12, 3, 4), (c, a, b))]


def evaluate_pair(d, e, table, z, w):
    total = sum(table.values())
    kind = pair_type(d, e)
    assert sum(n for (i, j), n in table.items() if i == 0) * 8 == total
    step = 8 if kind == "same" else 4
    noise = Counter()
    for (i, j), n in table.items():
        noise[reduced(i ^ j, d, e)] += n
    # Conditional on each orbit-pair there are independent uniform positions.
    for i in V:
        if quotient(i, d) != i:
            continue
        for j in V:
            if quotient(j, e) == j:
                assert 64 * table[i, j] == step * noise[reduced(i ^ j, d, e)]
    spectrum = []
    for f in V:
        if parity(f & line(d)) == parity(f & line(e)) == 1:
            spectrum.append(Q(sum(parity(f & x) * n for x, n in noise.items()), total))
    expected = {
        "OO": [1, 1, z, z], "in": [1, z, z, z], "out": [1] * 4,
        "same": [1] * 8, "cross": [1, 1, z, z], "disjoint": [1, z, z, w]
    }[kind]
    assert sorted(spectrum) == sorted(expected)
    hs = sum(t * t for t in spectrum)
    assert hs == Q(64 * sum(n*n for n in table.values()), total**2)
    raw = 1 - Q(8 * sum(n*n for n in table.values()), total**2)
    delta = 1 - Q(sum(n*n for n in noise.values()), total**2)
    assert delta == 1 - hs / step
    assert raw == (1 + delta) / 2 if step == 4 else raw == delta == 0
    return hs, delta, raw


def check_mixtures():
    # Store orbit contributions once and combine them for each mixture.
    components = {}
    for d, e in PAIRS:
        counters = [Counter() for _ in range(3)]
        for x in M:
            counters[orbit(x[1])][label(d, x), label(e, x)] += 1
        components[d, e] = counters

    def swapped_loss(d, e, s, weight):
        mass = diff = 0
        for x in M:
            k = weight[orbit(x[1])]
            mass += k
            if (reduced(label(d, x), d, e) !=
                    reduced(label(d, act(s, x)), d, e)):
                diff += k
        return Q(diff, mass)

    cases = 0
    for ia in range(7):
        for ib in range(7-ia):
            abc = 6-ia-ib, ia, ib
            wgt = weights(abc)
            c, a, b = (Q(j, 6) for j in abc)
            z, w = 1 - a - 4 * b / 3, 1 - 2 * a
            assert z >= Q(-1, 3)
            assert Q(2, 3)*(a+b) <= 1-z*z <= Q(8, 3)*(a+b)
            assert 0 <= 1-w*w <= 2*(1-z*z)
            vals = {}
            for (d, e), parts in components.items():
                table = Counter()
                for q, counter in zip(wgt, parts):
                    for cell, n in counter.items():
                        table[cell] += q*n
                ans = evaluate_pair(d, e, table, z, w)
                kind = pair_type(d, e)
                assert vals.setdefault(kind, ans) == ans
                cases += 1
            assert vals["OO"] == vals["cross"]
            assert vals["in"][1] == 3 * vals["OO"][1] / 2
            assert vals["OO"][1] <= vals["disjoint"][1] <= 2 * vals["OO"][1]
            assert vals["out"] == (4, 0, Q(1, 2))
            assert vals["same"] == (8, 0, 0)
            S = swapped_loss((1,), (2,), (2, 1, 3, 4), wgt)
            T = swapped_loss((1, 2), (3, 4), (3, 4, 1, 2), wgt)
            assert a == 2*T - 1
            assert b == Q(3, 2)*S - Q(3, 4)*a
            assert c == 1-a-b
            assert 2+6*a+4*b == -1 + 6*(S+T)
            states = {tuple(label(d, x) for d in DIRECTIONS) for x in M
                      if wgt[orbit(x[1])]}
            assert len(states) == 16*((c > 0) + 4*(a > 0) + 3*(b > 0))
            assert len(states) >= 8 * (2+6*a+4*b)
    print("O12–19", cases, "integer joint tables,", cases//len(PAIRS),
          "mixtures, all pairs", len(PAIRS))


def check_reflections():
    tight = 0
    for values in product(range(3), repeat=3):
        r = Counter((values[i], values[j]) for i, j in permutations(range(3), 2))
        error = 6 - sum(max(r[i, j] for j in range(3)) for i in range(3))
        mismatch = sum(n for (i, j), n in r.items() if i != j)
        assert mismatch <= 2 * error
        tight += int(mismatch == 2 * error and error > 0)
        # I + 2M is, after multiplying both sides by the square roots
        # of the marginals, the triple count outer product divided by 3.
        freq = Counter(values)
        for i, j in product(range(3), repeat=2):
            assert freq[i] * (i == j) + r[i, j] == freq[i]*freq[j]
    assert tight
    # In the ordinary 2D reflection representation the squared cosine is 1/2.
    u = (1, 0)
    y = (1, 1)
    dot = lambda x, z: sum(a*b for a, b in zip(x, z))
    assert Q(dot(u, y)**2, dot(u, u)*dot(y, y)) == Q(1, 2)
    print("O20–21 exchangeable triples", 3**3, "sharp positive cases", tight)


def signed_action(g, d):
    """Permutation of diagonal lines, plus orientation of their tangent."""
    tangent = (move(g, d[0]), move(g, -d[1]))
    negative = min(tangent, key=abs) < 0
    return act_dir(g, d), int(negative)


def check_incident():
    maps = {g: tuple((DIAGS.index(e), f) for d in DIAGS
                     for e, f in [signed_action(g, d)]) for g in WEYL}
    for d in DIAGS:
        i, j = d
        assert signed_action(mirror(d), d) == (d, 0)
        assert signed_action(mirror((i, -j)), d) == (d, 1)
        # Tangent signs are a cocycle; verify on reflection generators.
        for a in (mirror(e) for e in (AXES + ((1, -2), (2, -3), (3, -4)))):
            for g in WEYL:
                e, s = signed_action(g, d)
                u, t = signed_action(a, e)
                assert signed_action(compose(a, g), d) == (u, s ^ t)

    def bits(v, i):
        return (v >> i) & 1

    for r in (0, 1):
        left = set(range(1 << len(DIAGS)))
        sizes = Counter()
        correlations = []
        while left:
            t = min(left)
            orbitset = {sum((bits(t, i) ^ (r*f)) << j for i, (j, f) in enumerate(mp))
                        for mp in maps.values()}
            assert orbitset <= left
            left -= orbitset
            n = len(orbitset)
            sizes[n] += 1
            if r:
                # A tournament and one sign for each edge.
                used = Counter()
                norm = 0
                charges = Counter()
                for pos in range(0, 12, 2):
                    i, j = DIAGS[pos]
                    x = 1 - 2*bits(t, pos)
                    y = 1 - 2*bits(t, pos+1)
                    used[i if x == y else j] += 1
                    charges[i] += x+y
                    charges[j] += y-x
                norm = sum(z*z for z in charges.values())
                assert len(used) >= 3 and n >= 64 and norm <= 56
                for i, j in combinations(range(12), 2):
                    mass = Counter((bits(v, i), bits(v, j)) for v in orbitset)
                    kind = pair_type(DIAGS[i], DIAGS[j])
                    if kind == "cross":
                        z = Q(2*(mass[0, 0]+mass[1, 1])-n, n)
                        assert abs(z) <= Q(1, 3)
                        if (i, j) == (0, 2):
                            assert norm == 24 + 96 * z
                            correlations.append(z)
                    else:
                        assert len(mass) == 4 and set(mass.values()) == {n//4}
        if r:
            assert sizes == {64: 2, 128: 1, 192: 10, 384: 5}
            assert min(correlations) == Q(-1, 4) and max(correlations) == Q(1, 3)
        else:
            assert sizes[1] == 2
        print("incident residual twist", r, "orbit sizes", dict(sorted(sizes.items())))

    # Pair differences on the incident branch use only the two relevant
    # diagonal bits. Verify the actual quotient maps independently.
    def read(d, v, y):
        return quotient(v ^ (bit(d[0]) if len(d) == 2 and y else 0), d)

    for d, e in PAIRS:
        kind = pair_type(d, e)
        for yd, ye in product(range(2), repeat=2):
            noise = {reduced(read(d, v, yd) ^ read(e, v, ye), d, e) for v in V}
            assert len(noise) == 1
            zero = {
                "OO": True, "in": True, "out": not ye,
                "same": yd == ye, "cross": yd == ye, "disjoint": not (yd or ye),
            }[kind]
            assert (noise == {0}) == zero


def check_neutral():
    # All subgroups of S4. Multiplication and closure are evaluated exactly.
    groups = {frozenset((IDENTITY,))}
    pending = list(groups)
    while pending:
        group = pending.pop()
        for g in PERMS:
            if g in group:
                continue
            current = set(group)
            queue = [g]
            while queue:
                a = queue.pop()
                if a in current:
                    continue
                current.add(a)
                for b in current:
                    for x in (compose(a, b), compose(b, a)):
                        if x not in current:
                            queue.append(x)
            enlarged = frozenset(current)
            if enlarged not in groups:
                groups.add(enlarged)
                pending.append(enlarged)
    assert len(groups) == 30
    transpositions = {mirror((i, -j)) for i, j in combinations(IDENTITY, 2)}
    involutions = {g for g in PERMS if g != IDENTITY and compose(g, g) == IDENTITY}
    assert max(len(g) for g in groups if not g & transpositions) == 12
    assert max(len(g) for g in groups if not g & involutions) == 3
    # O27. The plus diagonal carries a spectator-orientation bit and
    # the minus diagonal has neither bit at the base point.
    slots = tuple((d, k) for d in DIAGS for k in IDENTITY if not bit(k) & line(d))
    def initial(d, k):
        if d[1] < 0:
            return 0
        l = next(v for v in IDENTITY if v not in (*d, k))
        return sum(x > y for x, y in combinations((*d, k, l), 2)) % 2
    def transport(g, table):
        y = {}
        for (d, k), value in zip(slots, table):
            e, sign = signed_action(g, d)
            y[e, abs(move(g, k))] = value ^ sign
        return tuple(y[z] for z in slots)
    start = tuple(initial(*s) for s in slots)
    orbitset = {transport(g, start) for g in WEYL}
    assert len(orbitset) == 32
    assert sum(transport(g, start) == start for g in PERMS) == 12
    assert len({transport(g, start) for g in WEYL if tuple(map(abs, g)) == IDENTITY}) == 16
    for a in orbitset:
        for d in DIAGS:
            b = transport(mirror(d), a)
            c = transport(mirror((d[0], -d[1])), a)
            assert b in orbitset and c in orbitset
            for i, (e, k) in enumerate(slots):
                if e == d:
                    assert a[i] == b[i] and a[i] != c[i]
    print("O27 subgroups", len(groups), "orientation arrays", len(orbitset),
          "joint cells", 16*len(orbitset))


def main():
    check_group()
    check_shears()
    check_collision()
    check_linear()
    check_affine()
    check_mixtures()
    check_reflections()
    check_incident()
    check_neutral()
    print("orbit141 PASS")


if __name__ == "__main__":
    main()

