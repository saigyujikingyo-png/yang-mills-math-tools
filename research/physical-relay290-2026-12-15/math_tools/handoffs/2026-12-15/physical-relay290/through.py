"""Finite checks for RCY1-8 and CC1-12. Standard library, no writes."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import log, prod
from random import Random


def require(ok, evidence):
    if not ok:
        raise AssertionError(evidence)


def geometry():
    # A periodic lattice with two cells per restricted spatial direction.
    shape = (6, 6, 6, 5)

    def shift(x, direction):
        return tuple((a + (d == direction)) % shape[d] for d, a in enumerate(x))

    def classify(x, axis, d):
        on = tuple(i for i in range(d) if i != axis and x[i] % 3 == 0)
        # For a tangential wall edge, these are all closed columns it touches.
        cells = tuple(product(*[(0, 1) if i in on else (x[i] // 3,)
                                for i in range(d)]))
        if on:
            return None, cells, None
        if axis == 3:
            section = int(1 <= x[3] < 3)
        elif x[3] in (1, 3):
            section = None
        else:
            section = int(1 < x[3] < 3)
        return cells[0], cells, section

    faces = separation = wall_private = 0
    for d in range(1, 4):
        for x in product(*map(range, shape)):
            for i, j in combinations(range(4), 2):
                edges = ((x, i), (x, j), (shift(x, i), j), (shift(x, j), i))
                entries = [classify(p, a, d) for p, a in edges]
                columns = {c for c, _, _ in entries if c is not None}
                require(len(columns) <= 1, (x, i, j, d, entries))
                if columns:
                    col = next(iter(columns))
                    for c, touched, _ in entries:
                        require(col in touched, (col, touched))
                        wall_private += int(c is None)
                    pieces = {s for _, _, s in entries if s is not None}
                    require(len(pieces) <= 1, (edges, entries))
                    separation += 1
                faces += 1
    print("plaquettes", faces, "time separations", separation,
          "wall incidences", wall_private)


def registrations():
    totals = Counter()

    def verify(word, b, r, pad):
        n = len(word)
        centers = range(0, (n // b) * b, b)
        selected = set()
        for t in centers:
            i = word[t]
            if i == -1:
                continue

            def hit(left, right):
                return all(word[h % n] == i for h in range(t + left, t + right))

            left = hit(-r-pad, pad)
            right = hit(-pad, r+pad)
            old = hit(-b-pad, pad)
            w = (left or right) and not old
            require(w == left + right - hit(-r-pad, r+pad) - old,
                    ("both", word, t))
            require((right and not old) == right - hit(-b-pad, r+pad),
                    ("right", word, t))
            if not w:
                continue
            s = t - pad
            while word[(s - 1) % n] == i:
                s -= 1
            require(t-b-pad < s <= t-pad, ("location", s, t))
            require(s % n not in selected, ("double", word, s, t))
            selected.add(s % n)
            totals["wrap"] += int(s < 0)
            totals["positive"] += 1
        totals["words"] += 1

    for word in product((0, 1, -1), repeat=10):
        verify(word, 3, 2, 1)
    # All circular single-run lengths with the actual four-arc buffers.
    for n, b, r in ((61, 16, 3), (73, 21, 6), (80, 20, 5)):
        for start in range(n):
            for width in range(n + 1):
                word = tuple(int((j-start) % n < width) for j in range(n))
                verify(word, b, r, 4)
    require(totals["wrap"] and totals["positive"] > totals["wrap"], totals)
    print("registration words", totals["words"], "selected", totals["positive"],
          "across origin", totals["wrap"])


def multiply(a, b):
    return [[sum(x*y for x, y in zip(u, v)) for v in zip(*b)] for u in a]


def add(a, b, scale=1):
    return [[x + scale*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def powers(a, n):
    result = [[[int(i == j) for j in range(len(a))] for i in range(len(a))]]
    for _ in range(n):
        result.append(multiply(result[-1], a))
    return result


def norm_squared(a):
    return sum(x*x for row in a for x in row)


def kernels():
    # W / 11 is a positive, symmetric contraction. Star is the third colour.
    w = [[8, 1, 2], [1, 7, 3], [2, 3, 6]]
    colours = [[0, 0, -1], [0, 1, 1], [-1, 1, 0]]
    qs = [[[w[i][j] * (colours[i][j] == c) for j in range(3)]
           for i in range(3)] for c in (0, 1)]
    require(multiply(*qs) != multiply(*qs[::-1]), "commuting test")
    n = 48
    a, b, c = (powers(x, n) for x in (w, *qs))

    def failed(t):
        return add(add(a[t], b[t], -1), c[t], -1)

    d = failed(4)
    for r in range(4, n+1):
        q = failed(r)
        rhs = [[0]*3 for _ in range(3)]
        for j in range(r-3):
            rhs = add(rhs, multiply(multiply(a[j], d), a[r-4-j]))
        for i, k in product(range(3), repeat=2):
            require(0 <= q[i][k] <= rhs[i][k], (r, i, k))
        require(norm_squared(q) <= (r-3)**2 * norm_squared(d) * 11**(2*r-8), r)
        # Squared residual sum, the finite analogue of AR18.
        require(norm_squared(q) <= norm_squared(a[r]) - norm_squared(b[r])
                - norm_squared(c[r]), ("trace", r))
    print("four-arc positive-kernel bounds", 9*(n-3), "HS bounds", 2*(n-3))


def push(weights, key):
    out = Counter()
    for row, mass in weights.items():
        out[key(row)] += mass
    return out


def entropy(weights):
    total = sum(weights.values())
    return sum((v/total)*log(total/v) for v in weights.values() if v)


def cond_h(weights, target, given):
    return entropy(push(weights, lambda x: (target(x), given(x)))) - entropy(
        push(weights, given))


def ratio_tables(weights, a, b, c):
    joint = push(weights, lambda x: (a(x), b(x), c(x)))
    ac = push(weights, lambda x: (a(x), c(x)))
    bc = push(weights, lambda x: (b(x), c(x)))
    marginal = push(weights, c)

    def ratio(i, j, k):
        return Fraction(joint[i, j, k]*marginal[k], ac[i, k]*bc[j, k])

    return ratio, joint, ac, bc, marginal


def conditional_tables():
    # Row = wall, exterior bit, five private time bits on a circular chain.
    def mass(row):
        z, outside, *x = row
        pairs = zip(x, x[1:]+x[:1])
        return (2 + z)*(1 + 2*(z == outside))*prod(
            1 + (2+j % 2)*(u == v) + (z == u) for j, (u, v) in enumerate(pairs))

    mu = {x: mass(x) for x in product(range(2), repeat=7)}
    law = {x: v for x, v in mu.items() if (sum(x) % 3 != 1)}
    a = lambda x: x[2]
    b = lambda x: (x[3], x[6])
    z = lambda x: x[0]
    c = lambda x: (x[0], x[1], x[4])
    left = lambda x: x[3]
    symbol = lambda x: (x[2] + x[3] + 2*x[5]) % 3
    cz = lambda x: (c(x), symbol(x))
    p, jt, _, bt, mt = ratio_tables(mu, a, b, z)
    _, hist, _, hb, _ = ratio_tables(mu, a, b, c)
    _, oneside, _, ob, _ = ratio_tables(mu, a, left, z)
    _, hist1, _, hb1, _ = ratio_tables(mu, a, left, c)
    one_different = 0
    for x in mu:
        i, j, u, v = a(x), b(x), z(x), c(x)
        require(jt[i, j, u]*hb[j, v] == hist[i, j, v]*bt[j, u], ("bridge", x))
        one_different += int(oneside[i, left(x), u]*hb1[left(x), v] !=
                             hist1[i, left(x), v]*ob[left(x), u])
    require(one_different > 0, "one side incorrectly screens history")
    q, qj, qa, qb, qm = ratio_tables(law, a, b, c)
    qw, wj, wa, wb, wm = ratio_tables(law, a, b, cz)
    loss = 0.
    for x, value in law.items():
        i, j, k, k2 = a(x), b(x), c(x), cz(x)
        check = (qw(i, j, k2) * Fraction(qm[k], wm[k2]) *
                 Fraction(wa[i, k2], qa[i, k]) * Fraction(wb[j, k2], qb[j, k]) *
                 Fraction(qj[i, j, k], wj[i, j, k2]))
        require(q(i, j, k) == check, ("finite-letter identity", x))
        loss += value*max(0., log(q(i, j, k)/p(i, j, z(x))))
    kl = log(sum(mu.values())/sum(law.values()))
    require(loss/sum(law.values()) <= kl + 2 + 1e-12, "RCY6")
    checks = 0
    for i, j, k in jt:
        expected = [Fraction(0)]*3
        for (f, g, h), value in jt.items():
            if k != h:
                continue
            draw = Fraction(value, mt[k])
            terms = (p(i, g, k), p(f, j, k), 1/p(f, g, k))
            expected = [u + draw*v for u, v in zip(expected, terms)]
            cross = Fraction(jt[i, j, k]*jt[f, g, k], jt[i, g, k]*jt[f, j, k])
            require(p(i, j, k)/cross == prod(terms), ("exchange", i, j, f, g))
            checks += 1
        require(expected == [1, 1, 1], expected)

    def pair_ratio(u, v):
        return ratio_tables(mu, lambda x: x[u], lambda x: x[v], z)[0]

    pairs = {uv: pair_ratio(*uv) for uv in combinations(range(2, 7), 2)}

    def flag(x):
        return min(pairs, key=lambda ij: pairs[ij](x[ij[0]], x[ij[1]], z(x)))

    flags = push(law, flag)
    total = sum(law.values())
    avg_kl = sum((value/total)*log(sum(mu.values())/value) for value in flags.values())
    require(len(flags) > 1 and abs(avg_kl-kl-entropy(flags)) < 1e-12, flags)
    print("two-sided histories", len(mu), "one-side countercases", one_different,
          "letter identities", len(law), "exchange ratios", checks,
          "data-selected pairs", len(flags))


def coverage():
    tests = 0
    for r in (3, 4, 5, 6):
        # The signed mask deliberately breaks spatial invariance.
        mu = {x: (1 + x[0])*prod(1 + (2 if x[0] else 1)*bit for bit in x[1:])
              for x in product(range(2), repeat=r+1)}
        laws = [mu, {x: p for x, p in mu.items() if (sum(x[1:]) % 2 == 0)}]
        for law in laws:
            select_kl = log(sum(mu.values())/sum(law.values()))
            for variant in range(8):
                def word(x):
                    return tuple(bit if ((i+variant+x[1]+sum(x)) % 3) else -1
                                 for i, bit in enumerate(x[1:]))
                hv = cond_h(law, word, lambda x: x[0])
                for k in range(1, r):
                    sets = [{(j+i) % r for i in range(k)} for j in range(r)]
                    require(all(sum(i in a for a in sets) == k for i in range(r)), sets)
                    def exterior(x, a):
                        return (x[0], tuple(bit for i, bit in enumerate(x[1:])
                                            if i not in a))
                    lhs = sum(cond_h(law, word, lambda x: exterior(x, a)) for a in sets)
                    require(lhs + r*r*select_kl + 1e-11 >= k*hv, (lhs, hv, k))
                    tests += 1
    # Sharp defect of the equality without a screening cost for filtered laws.
    even = {x: 1 for x in product(range(2), repeat=4) if sum(x) % 2 == 0}
    require(entropy(even) > 2 and all(abs(cond_h(even, lambda x: x,
                lambda x: x[:i]+x[i+1:])) < 1e-12 for i in range(4)), even)
    print("spatial covers", tests, "parity screening counterexample OK")


def qmul(a, b):
    w, x, y, z = a
    h, i, j, k = b
    return (w*h-x*i-y*j-z*k, w*i+x*h+y*k-z*j,
            w*j-x*k+y*h+z*i, w*k+x*j-y*i+z*h)


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


def det(a):
    (x, y, z), (r, s, t), (i, j, k) = a
    return x*(s*k-t*j) - y*(r*k-t*i) + z*(r*j-s*i)


def corners():
    # Work with unnormalised integer quaternions. Each positive normalisation
    # cancels from the scalar-part and dot-product identities below.
    data = {}
    rng = Random(290)
    period = 11
    width = 8

    def shift(x, direction):
        y = list(x)
        y[abs(direction)-1] += 1 if direction > 0 else -1
        y[2] %= period
        require(0 <= y[0] <= width and 0 <= y[1] <= width, (x, direction))
        return tuple(y)

    def edge(x, direction):
        if direction < 0:
            return conjugate(edge(shift(x, direction), -direction))
        key = (x, direction)
        if key not in data:
            data[key] = tuple(rng.randint(-301, 301) for _ in range(4))
        return data[key]

    def path_product(v, path):
        out = (1, 0, 0, 0)
        x = v
        for direction in path:
            out = qmul(out, edge(x, direction))
            x = shift(x, direction)
        require(x == v and out[0] != 0, (v, path, out))
        return out

    def face(v, i, j):
        return path_product(v, (i, j, -i, -j))

    count = 0
    for a, b, t in product((1, -1), (2, -2), range(period)):
        v = (1 if a > 0 else width-1, 0 if b > 0 else width, t)
        unknown = face(v, -a, 3)
        fixed = [face(v, a, 3), face(v, b, 3), face(v, -a, b)]
        matrix = [f[1:] for f in fixed]
        determinant = det(matrix)
        require(determinant != 0, (v, "degenerate"))
        rhs = []
        for index, known in enumerate(fixed):
            # The first two pairs share the last edge. The third shares
            # the first edge, so cancel it cyclically inside the real trace.
            if index < 2:
                direction = (a, b)[index]
                path = (-a, 3, a, direction, -3, -direction)
                base, common = v, edge(v, 3)
            else:
                path = (3, a, -3, b, -a, -b)
                base, common = shift(v, -a), edge(v, -a)
            loop = path_product(base, path)[0]*sum(q*q for q in common)
            require(loop == qmul(unknown, conjugate(known))[0], ("six", v, index))
            rhs.append(loop - unknown[0]*known[0])
        for j in range(3):
            replaced = [list(row) for row in matrix]
            for i in range(3):
                replaced[i][j] = rhs[i]
            require(det(replaced) == determinant*unknown[1+j], ("Gram", v, j))
        require(det([matrix[0], matrix[1], unknown[1:]]) != 0,
                (v, "two faces would suffice by coincidence"))
        count += 1
    print("corner time edges", count, "independent Gram coordinates", 3*count)


def omitted_coordinate():
    # Finite flow column conditional on the whole wall. Net side shifts z_t
    # are fixed. The one-step matrix is 769 I + (ones - I) before shifting.
    group = range(3)
    triples = list(product(group, repeat=3))
    count = Counter((sum(x) % 3, x[:2]) for x in triples)
    require(len(count) == 27 and set(count.values()) == {1}, count)
    nonproduct = 0
    for side in product(group, repeat=5):
        matrices = [[[1 + 768*((j-i-z) % 3 == 0) for j in group] for i in group]
                    for z in side]
        path = matrices[1]
        for other in matrices[2:]:
            path = multiply(path, other)
        pair = {(i, j): matrices[0][i][j]*path[j][i] for i, j in product(group, repeat=2)}
        marg1 = push(pair, lambda ij: ij[0])
        marg2 = push(pair, lambda ij: ij[1])
        total = sum(pair.values())
        nonproduct += int(any(v*total != marg1[i]*marg2[j] for (i, j), v in pair.items()))
        for visible, j in product(product(group, repeat=2), group):
            mass = sum(pair[i, j]*count[i, visible] for i in group)
            require(mass == marg2[j], (visible, j, side))
    require(nonproduct == 3**5, nonproduct)
    print("wall histories with informative full pair", nonproduct,
          "independent after one missing coordinate", nonproduct)


if __name__ == "__main__":
    geometry()
    registrations()
    kernels()
    conditional_tables()
    coverage()
    corners()
    omitted_coordinate()
    print("OK")
