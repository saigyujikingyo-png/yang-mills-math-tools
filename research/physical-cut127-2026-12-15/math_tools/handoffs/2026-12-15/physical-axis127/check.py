#!/usr/bin/env python3
"""Finite certificate for commuting quadruples in degrees 1 to 13.

Use python3 -I -B check.py. Only standard-library imports. No file writes.
Every dimension bound is checked by constructing disjoint leading monomials.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from hashlib import sha256

PRIME = 17
LIMIT = 13
ZERO = (0, 0, 0, 0)
LINEAR = (16, 0, -256, -4096)
DEGREE = 1 << 16


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def move(monomial, index, step=1):
    return monomial[:index] + (monomial[index] + step,) + monomial[index + 1:]


@lru_cache(None)
def divisors(m):
    return tuple(move(m, i, -1) for i in range(4) if m[i])


@lru_cache(None)
def predecessors(m):
    # Strong stability of the standard monomials, towards x_0.
    return divisors(m) + tuple(move(move(m, i, -1), i - 1)
                               for i in range(1, 4) if m[i])


@lru_cache(None)
def next_monomials(block):
    candidates = {move(m, i) for m in block for i in range(4)} - block
    return tuple(sorted(m for m in candidates
                        if all(t in block for t in predecessors(m))))


def enumeration_order(j, m):
    # Each required predecessor is earlier in this order.
    return sum(m), m[::-1], j


def staircases(max_size):
    def grow(blocks, last, size):
        yield blocks
        if size == max_size:
            return
        for j, block in enumerate(blocks):
            for m in next_monomials(block):
                k = enumeration_order(j, m)
                if k > last and (j == 0 or m in blocks[j - 1]):
                    yield from grow(blocks[:j] + (block | {m},) + blocks[j + 1:],
                                    k, size + 1)

    for a in range(1, max_size + 1):
        yield from grow((frozenset([ZERO]),) * a,
                        enumeration_order(a - 1, ZERO), a)


@lru_cache(None)
def weight(t):
    j, m = t
    return DEGREE * sum(m) + sum(x * y for x, y in zip(m, LINEAR)) - 17 * j


def mult(t, i):
    return t[0], move(t[1], i)


def dimensions(blocks):
    return tuple(Counter(sum(t) for block in blocks for t in block)[i]
                 for i in range(1 + max(sum(t) for b in blocks for t in b)))


def relations(blocks):
    """Return linear graph and lower-weight products for the border relations.

    Vertex 0 denotes the constant zero.  A directed edge l -> r with payload
    (plus, minus) is the identity x_r = x_l + sum(plus) - sum(minus).
    The lists plus and minus consist of pairs of variable indices.
    """
    basis = tuple((j, m) for j, block in enumerate(blocks) for m in sorted(block))
    inside = set(basis)
    successors = {(m, i): mult(m, i) for m in basis for i in range(4)}
    border = sorted(set(successors.values()) - inside)
    allowed = {f: tuple(t for t in basis if weight(t) > weight(f)) for f in border}
    var = {}
    deg = [0]
    for f in border:
        for t in allowed[f]:
            var[f, t] = len(deg)
            deg.append(weight(t) - weight(f))
    graph = [[] for _ in deg]

    def side(m, i, j):
        first = successors[m, j]
        linear = {}
        quadratic = defaultdict(list)
        if first in inside:
            second = successors[first, i]
            if second not in inside:
                linear = {t: var[second, t] for t in allowed[second]}
        else:
            for b in allowed[first]:
                second = successors[b, i]
                if second in inside:
                    check(second not in linear, "nonunique linear predecessor")
                    linear[second] = var[first, b]
                else:
                    for t in allowed[second]:
                        quadratic[t].append((var[first, b], var[second, t]))
        return linear, quadratic

    for m in basis:
        for i, j in combinations(range(4), 2):
            positive, plus = side(m, i, j)
            negative, minus = side(m, j, i)
            for t in sorted(positive.keys() | negative.keys() | plus.keys() | minus.keys()):
                l, r = positive.get(t, 0), negative.get(t, 0)
                if l == r and plus.get(t) == minus.get(t):
                    continue
                p, q = plus[t], minus[t]
                if l and r:
                    check(deg[l] == deg[r], "linear homogeneity")
                w = deg[l or r]
                if not w:
                    x, y = (p or q)[0]
                    w = deg[x] + deg[y]
                for x, y in p + q:
                    check(deg[x] + deg[y] == w and deg[x] > 0 and deg[y] > 0,
                          "quadratic homogeneity")
                graph[l].append((r, p, q))
                graph[r].append((l, q, p))
    return graph, deg, var


def components(graph):
    vertex = [None] * len(graph)
    path = [None] * len(graph)
    roots = []
    for root in range(len(graph)):
        if vertex[root] is not None:
            continue
        name = len(roots)
        roots.append(root)
        vertex[root] = name
        path[root] = []
        pending = [root]
        while pending:
            l = pending.pop()
            for r, p, q in graph[l]:
                if vertex[r] is None:
                    vertex[r] = name
                    path[r] = path[l] + [(p, q)]
                    pending.append(r)
    return roots, vertex, path


def quadratics(graph, deg, roots, vertex, path):
    """Ordinary degree two of the weighted homogeneous cycle relations."""
    rows = set()
    for l, neighbors in enumerate(graph):
        for r, p, q in neighbors:
            if r > l:
                continue
            row = Counter()
            for sign, chunks in ((1, path[l] + [(p, q)]), (-1, path[r])):
                for positive, negative in chunks:
                    for s, pairs in ((sign, positive), (-sign, negative)):
                        for i, j in pairs:
                            a, b = sorted((vertex[i], vertex[j]))
                            if a:  # the zero component has no linear part
                                row[a, b] += s
            # Check the actual nonzero supports over F_17.
            support = tuple(sorted(t for t, c in row.items() if c % PRIME))
            if support:
                check(len({deg[roots[a]] + deg[roots[b]] for a, b in support}) == 1,
                      "cycle weights")
                rows.add(tuple((a, b, row[a, b] % PRIME) for a, b in support))
    return sorted(rows)


def certify(rows, required):
    """Search for, then verify, a disjoint family of lexicographic leaders."""
    letters = sorted({i for row in rows for pair in row for i in pair})
    for attempt in range(1000):
        order = sorted(letters, key=lambda t: sha256(f"{attempt}/{t}".encode()).digest())
        priority = {x: i for i, x in enumerate(order)}

        def lex(pair):
            x, y = sorted((priority[pair[0]], priority[pair[1]]))
            return y, x

        leaders = {max(row, key=lex): row for row in rows}
        count = Counter(i for pair in leaders for i in pair)
        candidates = sorted(leaders, key=lambda t: (
            t[0] != t[1], min(count[i] for i in t), max(count[i] for i in t), t))
        chosen, used = [], set()
        for pair in candidates:
            if used.isdisjoint(pair):
                chosen.append(pair)
                used.update(pair)
            if len(chosen) == required:
                break
        if len(chosen) != required:
            continue
        # Verify the witness independently with full ordinary exponent vectors.
        used.clear()
        for pair in chosen:
            def lex_full(t):
                return tuple(t.count(i) for i in reversed(order))
            check(max(leaders[pair], key=lex_full) == pair, "incorrect leader")
            check(used.isdisjoint(pair), "not disjoint")
            used.update(pair)
        return attempt + 1
    raise AssertionError(("no certificate", required, len(rows)))


def target(n):
    return max(3 * n - 4, 5 * (n * n // 4) - n * n) - int(n == 13)


def check_weights():
    records = [(j, m) for m in product(range(LIMIT + 1), repeat=4) if sum(m) <= LIMIT
               for j in range(LIMIT)]
    vals = [weight(t) for t in records]
    check(len(set(vals)) == len(vals), "weight ties")
    ordered = sorted(records, key=weight)
    check(all(sum(x[1]) <= sum(y[1]) for x, y in zip(ordered, ordered[1:])),
          "degree ordering")
    check(all(x > y for x, y in zip(LINEAR, LINEAR[1:])), "Borel direction")
    return len(vals)


def alternative_staircases(limit):
    """No prescribed addition order.  Grow every first block by set union,
    then nest the blocks to enforce the order on generator indices.
    """
    singles = {frozenset((ZERO,))}
    level = singles.copy()
    for _ in range(1, limit):
        new = set()
        for block in level:
            for m in block:
                for i in range(4):
                    u = move(m, i)
                    if u in block:
                        continue
                    allowed = True
                    for v in range(4):
                        if not u[v]:
                            continue
                        b = move(u, v, -1)
                        if b not in block or any(move(b, j) not in block for j in range(v)):
                            allowed = False
                            break
                    if allowed:
                        new.add(block | {u})
        level = new
        singles.update(level)
    children = {s: [t for t in singles if t <= s] for s in singles}

    def extend(seq, size):
        yield seq
        for sub in children[seq[-1]]:
            if len(sub) + size <= limit:
                yield from extend(seq + (sub,), size + len(sub))
    for b in singles:
        yield from extend((b,), len(b))


def cross_check(blocks, var, vertex, roots, rows):
    """Rebuild the commutators by multiplying sparse symbolic matrices.

    Over F_17, independently eliminate the linear columns while keeping
    quadratic columns restricted to the linear kernel.  Check each cycle
    row lies in this row space, including coefficients and signs.
    """
    basis = sorted((j, m) for j, b in enumerate(blocks) for m in b)
    idx = {t: k for k, t in enumerate(basis)}
    size = len(basis)
    columns = []
    for i in range(4):
        xi = []
        for t in basis:
            f = mult(t, i)
            if f in idx:
                col = [(idx[f], 0)]  # variable 0 means constant one here
            else:
                col = [(k, var[f, u]) for k, u in enumerate(basis)
                       if weight(u) > weight(f)]
            xi.append(col)
        columns.append(xi)

    def add_coef(row, key, val):
        val = (row.get(key, 0) + val) % PRIME
        if val:
            row[key] = val
        else:
            row.pop(key, None)

    def qkey(i, j):
        return len(var)+1 + min(i, j)*len(roots) + max(i, j)

    pivot = {}

    def reduce_row(row):
        while row:
            a = min(row)
            if a not in pivot:
                inv = pow(row[a], -1, PRIME)
                pivot[a] = {t: c * inv % PRIME for t, c in row.items()}
                return False
            val = row[a]
            for t, c in pivot[a].items():
                add_coef(row, t, -val*c)
        return True

    for i, j in combinations(range(4), 2):
        for col in range(size):
            equations = [dict() for _ in basis]
            for a, b, sign in ((i, j, 1), (j, i, -1)):
                for mid, x in columns[b][col]:
                    for end, y in columns[a][mid]:
                        if x and y:
                            if not vertex[x] or not vertex[y]:
                                continue
                            key = qkey(vertex[x], vertex[y])
                        else:
                            key = x + y
                        add_coef(equations[end], key, sign)
            for row in equations:
                check(0 not in row, "constant commutator coefficient")
                lin = Counter()
                for key, coeff in row.items():
                    if key <= len(var) and vertex[key]:
                        lin[vertex[key]] += coeff
                check(all(c % PRIME == 0 for c in lin.values()), "kernel directions")
                reduce_row(row)
    linear_rank = sum(k <= len(var) for k in pivot)
    check(linear_rank == len(var) + 1 - len(roots), "independent tangent dimension")
    for row in rows:
        test = {qkey(a, b): val for a, b, val in row}
        check(reduce_row(test), "quadratic row outside direct elimination")
    return len(pivot)-linear_rank


def planar_check():
    """Test the separation used in A127.30 on every binary 4 by 3 rectangle."""
    vertices = list(product(range(4), range(-1, 2)))
    graph = {d: {v: {w for w in vertices if
                      0 < abs(v[0]-w[0])+abs(v[1]-w[1]) <= d and
                      max(abs(v[0]-w[0]), abs(v[1]-w[1])) == 1}
                 for v in vertices} for d in (1, 2)}

    def flood(sites, seeds, d):
        reached = sites & seeds
        pending = list(reached)
        while pending:
            x = pending.pop()
            for y in (graph[d][x] & sites)-reached:
                pending.append(y)
                reached.add(y)
        return reached

    left, right = (0, 0), (3, 0)
    top = {v for v in vertices if v[1] == 1}
    bottom = {v for v in vertices if v[1] == -1}
    separated = 0
    for bits in product((0, 1), repeat=len(vertices)):
        good = {v for v, t in zip(vertices, bits) if t}
        if left not in good or right not in good or right in flood(good, {left}, 1):
            continue
        bad = set(vertices)-good
        check(bool(flood(bad, top, 2) & bottom), "missing star cut")
        separated += 1
    print("planar colourings", 2**len(vertices), "separated endpoints", separated)


def finite_frame_check():
    """A toy regular C3 action.  Check that all accepted orbit sum readings
    give a unique relative signed translation, using actual finite orbits.
    """
    p = 7
    vectors = [(a, b, (-a-b) % p) for a, b in product(range(p), repeat=2)]
    shifts = list(product((-1, 1), range(3)))

    def act(s, x):
        sign, j = s
        return tuple(sign * x[(i+j) % 3] % p for i in range(3))

    def add(u, v):
        return tuple((x+y) % p for x, y in zip(u, v))

    orbit = {x: {act(s, x) for s in shifts} for x in vectors}
    good = 0
    for x, y in product(vectors, repeat=2):
        if min(len(orbit[x]), len(orbit[y])) < len(shifts):
            continue
        passing = {(u, v) for u in orbit[x] for v in orbit[y]
                   if add(u, v) in orbit[add(x, y)]}
        true = {(act(k, x), act(k, y)) for k in shifts}
        check(true <= passing, "missing aligned pair")
        if passing == true:
            good += 1
            check(sum(add(x, v) in orbit[add(x, y)] for v in orbit[y]) == 1,
                  "nonunique relative frame")
    check(good > 0, "no accepted pairs")
    print("signed C3 vector pairs", len(vectors)**2, "accepted", good)


def check_cells():
    table = defaultdict(Counter)
    seen = set()
    for blocks in staircases(LIMIT):
        check(blocks not in seen, "duplicate staircase")
        seen.add(blocks)
        h = dimensions(blocks)
        n, a = sum(h), len(blocks)
        row = table[n]
        row['all'] += 1
        if len(h) <= 2:
            # Tuples with all products zero are counted separately.
            row['short'] += 1
            continue
        graph, deg, var = relations(blocks)
        roots, vertex, path = components(graph)
        excess = len(roots) - 1 - n * a - target(n)
        if excess > 0:
            rels = quadratics(graph, deg, roots, vertex, path)
            rquad = cross_check(blocks, var, vertex, roots, rels)
            check(rquad >= excess, "not enough independent quadratics")
            supports = sorted({tuple((a, b) for a, b, _ in r) for r in rels})
            attempts = certify(supports, excess)
            row['quad'] += 1
            row['total'] += excess
            row['max'] = max(row['max'], excess)
            row['try'] = max(row['try'], attempts)
    print("n   all  short  quadratic  leaders  max_need  trials  exponent")
    for n in sorted(table):
        r = table[n]
        print(f"{n:2d} {r['all']:5d} {r['short']:6d} {r['quad']:10d} "
              f"{r['total']:8d} {r['max']:9d} {r['try']:7d} {target(n):9d}")
    print("total", len(seen), "quadratic", sum(r['quad'] for r in table.values()),
          "leaders", sum(r['total'] for r in table.values()))
    check(seen == set(alternative_staircases(LIMIT)), "independent staircase list")
    check(len(seen) == 3277, "unexpected staircase count")



def partitions(n, top):
    if not n:
        yield ()
        return
    for i in range(1, min(top, n) + 1):
        for tail in partitions(n - i, i):
            yield (i,) + tail


def check_primary():
    def u(n):
        return max(3 * n - 4, 5 * (n * n // 4) - n * n)

    scores = {}
    for p in partitions(13, 13):
        if p != (13,):
            scores[p] = sum(4 + u(i) for i in p)
    check(max(scores.values()) == 43, "mixed primary upper bound")
    maxima = [p for p, score in scores.items() if score == 43]
    check(maxima == [(12, 1)], "unexpected primary maximum")
    check([i for i in range(14) if 5 * i * (13 - i) == 210] == [6, 7],
          "extremal common-image sizes")
    check(pow(PRIME, 6, 13) == 1 and PRIME % 13 == 4, "scalar splitting")
    print("mixed partitions", len(scores), "max score", max(scores.values()))


def rank_mod(matrix, p=PRIME):
    mat = [list(row) for row in matrix]
    rank = 0
    for col in range(len(mat[0])):
        pivot = next((j for j in range(rank, len(mat)) if mat[j][col] % p), None)
        if pivot is None:
            continue
        mat[pivot], mat[rank] = mat[rank], mat[pivot]
        inv = pow(mat[rank][col], -1, p)
        reduced = [(c * inv) % p for c in mat[rank]]
        mat[rank] = reduced
        for j in range(rank + 1, len(mat)):
            coeff = mat[j][col] % p
            if coeff:
                mat[j] = [(c - coeff * b) % p for c, b in zip(mat[j], reduced)]
        rank += 1
    return rank


def canonical_pair():
    # The tangent-space dimensions below are ranks of actual commutants,
    # independent of the nilpotent border calculation.
    r, s = 6, 7
    eq = []
    for h in (0, 1):
        for i, j in product(range(r), range(s)):
            row = [0] * (r * r + s * s)
            if 0 <= j - h < r:
                row[r * i + j - h] += 1
            row[r * r + s * (i + h) + j] -= 1
            eq.append(row)
    check(rank_mod(eq) == len(eq) == 84, "canonical stabilizer")
    n = r + s
    full = []
    for h in (0, 1):
        for i, j in product(range(n), repeat=2):
            row = [0] * (n * n)
            if r+h <= j < r+h+r:
                row[n * i + j-r-h] += 1
            if i < r:
                row[n * (r+h+i) + j] -= 1
            full.append(row)
    check(n * n - rank_mod(full) == 43, "full canonical centralizer")
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    normals = list(axes)
    for a, b in combinations(axes, 2):
        normals.extend(tuple(x + sign * y for x, y in zip(a, b)) for sign in (-1, 1))
    pairs = list(combinations(normals, 2))
    check(all(rank_mod(pair) == 2 for pair in pairs), "dependent normals")
    print("pair stabilizer rank", len(eq), "centralizer dimension", 43,
          "normal pairs", len(pairs))


def small_outer_example():
    # G = C_3 semidirect inversion.  Enumerate the *whole* commuting table.
    elems = tuple(product(range(3), range(2)))

    def mul(x, y):
        return (x[0] + (-1 if x[1] else 1) * y[0]) % 3, x[1] ^ y[1]

    def inverse(x):
        return x if x[1] else (-x[0] % 3, 0)

    def conjugate(g, x):
        return mul(mul(g, x), inverse(g))

    def canon(group, values):
        return min(tuple(conjugate(g, x) for x in values) for g in group)

    def commute(x, y):
        return mul(x, y) == mul(y, x)

    def compatible(tup):
        return all(commute(x, y) for x, y in combinations(tup, 2))

    all4 = [v for v in product(elems, repeat=4) if compatible(v)]
    triples = Counter(canon(elems, v[:3]) for v in all4)
    h = len(triples)
    check(set(triples.values()) == {len(elems)}, "triple uniformity")
    mass = Counter(canon(elems, v[:2]) for v in all4)
    for pair, count in mass.items():
        central = [x for x in elems if all(commute(x, y) for y in pair)]
        nclasses = len({canon(central, (x,)) for x in central})
        check(count == len(elems) * nclasses, "centralizer identity")
    parities = Counter(tuple(x[1] for x in v) for v in all4)
    check(len(parities) == 16 and parities.pop((0,) * 4) == 3 ** 4 and
          set(parities.values()) == {3}, "outer classes")
    print("toy group commuting 4-tuples", len(all4), "triple orbits", h,
          "pair orbits", len(mass), "nonzero parities", len(parities))


def sign_checks():
    from itertools import permutations
    indices = tuple(combinations(range(1, 5), 2))
    count = 0
    for flips in product((0, 1), repeat=6):
        if not any(flips):
            continue
        neg = {pair for pair, bit in zip(indices, flips) if bit}
        i, j = min(neg)
        parallel = {0, i, j}
        gram = [[int(a == b or (a in parallel and b in parallel)) *
                 (-1 if tuple(sorted((a, b))) in neg else 1)
                 for b in range(5)] for a in range(5)]
        det = 0
        for perm in permutations(range(5)):
            term = (-1) ** sum(perm[a] > perm[b] for a, b in combinations(range(5), 2))
            for v in range(5):
                term *= gram[v][perm[v]]
            det += term
        check(det == -4, "Gram sign witness")
        count += 1
    print("Gram sign checks", count)


def gaussian_estimate():
    from fractions import Fraction as F
    # All dimensionless comparisons are rational, including a lower bound
    # for exp(1.36 * mu).  No numerical Gaussian integral is used.
    mu = 16
    check(F(1, 10) / F(11, 10) ** 3 >= F(1, 14), "short interval prefactor")
    check((F(11, 10) + F(10, 11)) / 2 <= F(101, 100), "short interval cost")
    check(F(26, 81) * 2 < 1, "image sum")
    x = F(136, 100) * mu
    exp_lower = 1 + x + x*x/2 + x*x*x/6
    check(1600 * 56 < mu * mu * exp_lower, "long image suppression")
    check(12*4 < 60 and 12-6 > 4, "mixed-box bounds")
    print("Gaussian shortest-image inequality checked using fractions")


def list_bounds():
    total_states = total_rows = checked_lists = 0
    for j in (1, 2, 3, 4):
        m = 2 ** j
        elems = list(product(range(m), range(m), range(2)))

        def mul(x, y):
            return x[0] ^ y[0] ^ (y[1] if x[2] else 0), x[1] ^ y[1], x[2] ^ y[2]

        def inverse(x):
            return x[0] ^ (x[1] if x[2] else 0), x[1], x[2]

        def conjugate(g, x):
            return mul(mul(g, x), inverse(g))

        index = {}
        size = []
        for x in elems:
            if x in index:
                continue
            orbit = {conjugate(g, x) for g in elems}
            for v in orbit:
                index[v] = len(size)
            size.append(len(orbit))
        k = len(size)
        c = len(elems)
        check(2*k == m*m + 3*m, "transvection classes")
        joint = [Counter() for _ in size]
        cosets = Counter()
        for x, y in product(elems, repeat=2):
            if mul(x, y) == mul(y, x):
                joint[index[x]][index[y]] += 1
                cosets[x[2], y[2]] += 1
        check(cosets[0, 0] == m**4 and sum(cosets.values()) == c*k,
              "transvection commuting total")
        check(all(cosets[bits] == m**3 for bits in ((0, 1), (1, 0), (1, 1))),
              "commuting pairs within cosets")
        for i, r in enumerate(joint):
            check(sum(r.values()) == c, "row uniformity")
            check(2*max(r.values()) <= c, "nilpotent bound")
            check(all(n <= size[i]*size[l] for l, n in r.items()), "product bound")
        for ell in range(1, k + 1):
            hit = sum(sum(sorted(r.values(), reverse=True)[:ell]) for r in joint)
            check(hit ** 2 <= ell * c ** 3, "conditional list bound")
            if ell == 1:
                check(2*hit >= m*c, "square-root scale witness")
            checked_lists += 1
        total_rows += k
        total_states += c
    print("transvection-group elements", total_states, "rows", total_rows,
          "optimal list sizes", checked_lists)


def budget_check():
    from fractions import Fraction as F
    checked = 0
    for m in range(3, 31):
        binary = m % 2 == 0
        twist = m//2 if binary else 0
        elems = tuple(product(range(m), range(2)))

        def mul(x, y):
            return ((x[0] + (-1 if x[1] else 1)*y[0] + x[1]*y[1]*twist) % m,
                    x[1] ^ y[1])

        def inv(x):
            return ((x[0]-twist) % m if x[1] else -x[0] % m, x[1])

        def conj(g, x):
            return mul(mul(g, x), inv(g))

        def commutes(x, y):
            return mul(x, y) == mul(y, x)

        def angle(x):
            # pi units times 2m
            return m if x[1] else 4*min(x[0], m-x[0])

        def optimum(weights, h):
            # beta=1/h. Scale independent costs up by h^2, hits up by h.
            credit = h
            total = F(0)
            for weight in sorted(weights):
                spend = min(weight**2, credit)
                total += F(spend, weight)
                credit -= spend
            check(credit == 0, "test budget not exhausted")
            return total / h

        pairs = {(x, y) for x, y in product(elems, repeat=2) if commutes(x, y)}
        angle_weights = Counter()
        histogram = Counter()
        while pairs:
            x, y = min(pairs)
            orbit = {(conj(g, x), conj(g, y)) for g in elems}
            check(orbit.issubset(pairs), "non-disjoint orbit")
            pairs.difference_update(orbit)
            c = [g for g in elems if commutes(g, x) and commutes(g, y)]
            k = len({min(conj(g, z) for g in c) for z in c})
            check(len(orbit)*len(c) == 2*m, "orbit stabilizer")
            histogram[int(bool(x[1] or y[1])), k] += 1
            angle_weights[angle(x), angle(y)] += k
        h = sum(k*n for (_, k), n in histogram.items())
        if binary:
            goal = Counter({(1, 4): 12})
            goal[0, m//2+3] += 4
            goal[0, m] += (m*m-4)//2
            check(goal == histogram and h == m**3//2 + 60, "binary classes")
            if m >= 10:
                weights = [k for (_, k), n in histogram.items() for _ in range(n)]
                full = optimum(weights, h)
                expected = F(1, m) + (m+48-F(228, m))/h
                check(full == expected, "binary optimal budget")
                angle_only = optimum(angle_weights.values(), h)
                check(F(1, m) <= angle_only <= full, "binary angular budget")
        else:
            goal = Counter({(1, 2): 3, (0, (m+3)//2): 1})
            goal[0, m] += (m*m-1)//2
            check(goal == histogram and 2*h == m**3+15, "ordinary classes")
            n = m**3
            hh = n**3*h
            beta_cost = F(12*n**4, hh**2)
            check(1 <= hh*beta_cost < 24, "dihedral budget scale")
            check(F(6*n**3, hh)/(hh*beta_cost) == F(1, 2*n),
                  "dihedral achievable hit")
        checked += 1
    print("ordinary/binary dihedral full pair histograms", checked)


def test_nonbasis():
    from itertools import product
    p = lambda x: (x[0] ^ x[1], x[2], x[3])
    q = lambda x: ((x[0] - x[1]) % 2, x[2], x[3])
    points = list(product((0,1),repeat=4))
    labels = {q(x) for x in points}
    shared = {x[1:] for x in labels}
    fixed = [x for x in labels if all((x[i]^x[j])==x[i]
             for i,j in product(range(3), repeat=2) if i != j)]
    if not all(p(x)==q(x) for x in points) or (len(labels),len(shared),len(fixed))!=(8,4,1):
        raise AssertionError("noninvertible four-cycle basis")
    print("nonbasis control",len(points),len(labels),len(shared),len(fixed))


def main():
    test_nonbasis()
    print("weights", check_weights())
    check_cells()
    check_primary()
    canonical_pair()
    list_bounds()
    budget_check()
    small_outer_example()
    sign_checks()
    gaussian_estimate()
    planar_check()
    finite_frame_check()


if __name__ == "__main__":
    main()
