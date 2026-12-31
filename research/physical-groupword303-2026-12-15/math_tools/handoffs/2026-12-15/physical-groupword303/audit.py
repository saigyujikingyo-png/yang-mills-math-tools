"""Exact small checks for the partition and five-row assertions. No files written."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod


def mul(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def star(a):
    return [[x.conjugate() for x in col] for col in zip(*a)]


def kron(a, b):
    return [[x * y for x in row_a for y in row_b] for row_a in a for row_b in b]


def mix(terms):
    terms = list(terms)
    size = len(terms[0][1])
    return [[sum(w * m[i][j] for w, m in terms) for j in range(size)]
            for i in range(size)]


def pi(a, b, c, d):
    return [[a + b * 1j, c + d * 1j], [-c + d * 1j, a - b * 1j]]


def check_pins():
    # Every operation here is exact on small Gaussian dyadic rationals.
    axes = [pi(*(int(i == j) for i in range(4))) for j in range(4)]
    wa, wb = pi(.5, .5, .5, .5), pi(.5, .5, -.5, .5)
    assert mul(wa, wb) != mul(wb, wa)
    eye = axes[0]
    eye4 = kron(eye, eye)
    u = [[0], [1], [-1], [0]]
    p = mix([(.5, mul(u, star(u)))])
    w = kron(wa, wa)
    rb = kron(wb, eye)
    assert mul(rb, p) != mul(p, rb)
    checks = 0
    for t in (0, .25, .5, .75, 1):
        f = mix([(t, eye4), (1 - t, p)])
        for v in axes:
            b = mul(v, wb)
            q, r = kron(eye, b), kron(b, eye)
            l = mul(q, w)
            assert mul(mul(l, f), star(l)) == mul(mul(star(r), f), r)
            checks += 1
    for a in (.03125, .0625, .125, .1875, .25):
        def conjugate(v):
            r = kron(mul(v, wb), eye)
            return mul(mul(star(r), p), r)
        twirl = mix((weight, conjugate(v)) for weight, v in
                    zip((1 - 3 * a, a, a, a), axes))
        centered = mix([(1 - 4 * a, p), (a, eye4)])
        assert twirl == mul(mul(star(rb), centered), rb)
        checks += 1
    print("G4–G5   noncommuting directions and dyadic matrix identities", checks)


def check_angles():
    counts = [0, 0]
    for m in range(1, 70):
        for l in range(1, m + 1):
            for b in range(2 * m + 1):
                rank = sum(k+1 for k in range(abs(m-b), min(l, m+b+1), 2))
                if rank:
                    assert b >= m - l + 1 and rank <= l*l
                    assert rank * (m-l+2) <= l*l * (b+1)
                    counts[0] += 1
    for k in (1, 3, 7, 15, 31, 63):  # gamma = 1/k
        for m in [*range(1, 300), *(2**j + i for j in range(9, 40) for i in (-1, 0, 1))]:
            lo, hi = 0, m+1
            while lo+1 < hi:
                l = (lo+hi)//2
                if (2*l)**(2*k+1) <= m**k:
                    lo = l
                else:
                    hi = l
            l = max(1, lo)
            z = F(l*l, m-l+2)
            assert z**k * l <= F(1, 2)**k
            assert m**k <= (4*l)**(2*k+1)
            counts[1] += 1
    print("T1–T2   low-spin ranks and integer choices of L", *counts)


def partitions(n):
    if n == 1:
        yield (0,)
    else:
        for part in partitions(n-1):
            for x in range(max(part)+2):
                yield part + (x,)


def bridges(left, right, rows):
    """Grow the component at each left endpoint with one edge removed."""
    for e in rows:
        ls, rs = {left[e]}, set()
        changed = True
        while changed:
            changed = False
            for i in rows:
                if i == e:
                    continue
                if left[i] in ls and right[i] not in rs:
                    rs.add(right[i])
                    changed = True
                if right[i] in rs and left[i] not in ls:
                    ls.add(left[i])
                    changed = True
        if right[e] not in rs:
            assert len(ls) + len(rs) <= len(rows)
            a = {i for i, v in enumerate(left) if v in ls}
            b = {i for i, v in enumerate(right) if v in rs}
            assert (a-b) & rows == {e} and not (b-a) & rows
            assert not ((a-b-{e}) | (b-a)) & rows
            yield e


def check_graphs():
    count = n_bridges = 0
    for p in range(2, 6):
        for left, right in product(partitions(p), repeat=2):
            for n in range(2, p+1):
                for subset in combinations(range(p), n):
                    rows = set(subset)
                    found = set(bridges(left, right, rows))
                    if n == 2:
                        assert found == (rows if len({(left[i], right[i]) for i in rows}) == 2 else set())
                    n_bridges += len(found)
                    count += 1
    print("T4      partition pairs with subsets, individual bridges", count, n_bridges)


def epsilon(i, j, k):
    return (j-i)*(k-j)*(k-i)//2


def check_five():
    rows = set(range(5))
    edges = list(combinations(range(5), 2))

    def vector(e):
        a, b = e
        c, d, f = sorted(rows - set(e))
        return [int(v[a] == v[b])*epsilon(v[c], v[d], v[f])
                for v in product(range(3), repeat=5)]
    vec = {e: vector(e) for e in edges}
    gram = {}
    for e, f in product(edges, repeat=2):
        gram[e, f] = F(abs(sum(x*y for x, y in zip(vec[e], vec[f]))), 18)
        assert gram[e, f] == (1 if e == f else F(1, 3) if set(e) & set(f) else 0)

    path = tuple((i, i+1) for i in range(4))
    switched = path[0], path[2], path[1], path[3]

    def labels(word):
        return [tuple(i in e for e in word) for i in range(5)]

    def distances(word):
        return [sum(x != y for x, y in zip(a, b)) for a, b in combinations(labels(word), 2)]

    def lower(word):
        return F(1, 2)*prod(gram[e, f] for e, f in zip(word, word[1:]))

    def covers(word):
        return len(set(labels(word))) == 5 and all(any(x) for x in labels(word))

    assert all(not covers(w) for w in product(edges, repeat=3))
    assert covers(path) and covers(switched)
    assert lower(path) == F(1, 54) and lower(switched) == 0
    assert set(bridges(labels(switched[:1]), labels(switched[1:2]), rows)) == {4}
    cuts = 0
    for m in range(1, 9):
        word = tuple(e for e in path for _ in range(m))
        changed = tuple(e for e in switched for _ in range(m))
        assert distances(word) == distances(changed) and min(distances(word)) == m
        for i in range(len(word)+1):
            assert set(bridges(labels(word[:i]), labels(word[i:]), rows)) == rows
            cuts += 1
    assert sum(lower(w) > 0 for w in permutations(path)) == 2
    print("T5      adjoint Gram entries, acyclic cuts, lower bound", len(gram), cuts, lower(path))




def diagram(p, word):
    t = len(word)
    parent = list(range((t+2)*p))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(x, y):
        parent[root(y)] = root(x)

    row = (t+1)*p
    for j, (a, b) in enumerate(word):
        join(row+a, row+b)
        join(j*p+a, j*p+b)
        join((j+1)*p+a, (j+1)*p+b)
        for i in range(p):
            if i != a and i != b:
                join(j*p+i, (j+1)*p+i)
    result = []
    for c in {root(row+i) for i in range(p)}:
        members = {i for i in range(p) if root(row+i) == c}
        top = {root(i) for i in members}
        bottom = {root(t*p+i) for i in members}
        links = {root(j*p+i) for i in members for j in range(t+1)}
        loops = len(links - top - bottom)
        k = len(top & bottom)
        assert (len(members)-k) % 2 == 0
        cost = sum(a in members for a, _ in word)-loops-(len(members)-k)//2
        assert cost >= 0
        result.append((k, cost))
    return tuple(sorted(result))


@lru_cache(maxsize=None)
def invariant(labels):
    totals = {0}
    for n in labels:
        totals = {q for r in totals for q in range(abs(n-r), n+r+1, 2)}
    return 0 in totals


def test_prices(state):
    best = F(0)
    proper = False
    for labels in product(range(5), repeat=len(state)):
        if not any(labels):
            continue
        remaining = tuple(sorted(n for n, (k, _) in zip(labels, state) for _ in range(k)))
        if invariant(remaining):
            value = F(1, prod((n+1)**b for n, (_, b) in zip(labels, state)))
            best = max(best, value)
            proper |= 0 in labels
    candidates = [F(0)]
    candidates.extend(F(1, 2**b) for k, b in state if k % 2 == 0)
    candidates.extend(F(1, 3**b) for k, b in state if k % 2 == 1 and k >= 3)
    candidates.extend(F(1, 2**(b+c)) for (k, b), (l, c) in combinations(state, 2)
                      if k % 2 == l % 2 == 1)
    assert max(candidates) == best
    assert (best == 0) == (len(state) == 1 and state[0][0] == 1)
    assert (not proper) == (len(state) == 1 or
                            (len(state) == 2 and all(k == 1 for k, _ in state)))


def check_exact_product(p, word, d, state):
    # Multiply the full unnormalised matrix d*Q for each letter in a sparse basis.
    # Formula T9 predicts its Hilbert-Schmidt square without constructing this matrix.
    matrix = {(x, x): 1 for x in product(range(d), repeat=p)}
    for a, b in reversed(word):
        new = {}
        for (x, y), value in matrix.items():
            if x[a]+x[b] != d-1:
                continue
            for i in range(d):
                z = list(x)
                z[a], z[b] = i, d-1-i
                key = tuple(z), y
                new[key] = new.get(key, 0) + (-1)**(x[a]+i)*value
        matrix = new
    exponent = 2*len(word) + sum(k-2*b for k, b in state)
    assert sum(v*v for v in matrix.values()) == d**exponent


def check_diagrams():
    seen = set()
    matrices = count = 0
    for p, length in ((4, 4), (5, 4), (6, 3)):
        edges = list(combinations(range(p), 2))
        for t in range(1, length+1):
            for word in product(edges, repeat=t):
                state = diagram(p, word)
                count += 1
                if state not in seen:
                    seen.add(state)
                    test_prices(state)
                    for d in (2, 3):
                        check_exact_product(p, word, d, state)
                        matrices += 1
    for p in range(4, 40):
        path = tuple((i, i+1) for i in range(p-1))
        assert diagram(p, path) == ((p-2, p-2),)
        first = path[::2] + path[1::2]
        assert diagram(p, first)[0][0] == p % 2
        if p % 2 == 0:
            short = path[:-1]
            assert all(k == 1 for k, b in diagram(p, short[::2] + short[1::2]))
        if p <= 7:
            for seq in (path, first, first*2, path + path[::-1]):
                for d in (2, 3):
                    check_exact_product(p, seq, d, diagram(p, seq))
                    matrices += 1
    print("T7–T12  diagrams, CG cases, exact matrix products", count, len(seen), matrices)




def determinant(matrix):
    # Fraction-free elimination for square integer matrices, including singular ones.
    a = [list(row) for row in matrix]
    n = len(a)
    last = sign = 1
    for k in range(n-1):
        pivot = next((j for j in range(k, n) if a[j][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign *= -1
        for i in range(k+1, n):
            for j in range(k+1, n):
                val = a[i][j]*a[k][k] - a[i][k]*a[k][j]
                assert val % last == 0
                a[i][j] = val // last
        last = a[k][k]
    return sign*a[-1][-1]


def check_critical():
    path = [(i, i+1) for i in range(4)]

    def jacobian(word, signs):
        rows = []
        for i in range(5):
            t, row = 1, []
            for edge, value in zip(word, signs):
                row.append(t if i in edge else 0)
                if i in edge:
                    t *= value
            rows.append(row+[t])
        return abs(determinant(rows))
    spectra = [jacobian(path, signs) for signs in ((1, 1, 1, 1), (1, -1, -1, 1))]
    assert spectra == [1, 3]
    reordered = path[::2]+path[1::2]
    assert all(jacobian(reordered, signs) == 1 for signs in product((1, -1), repeat=4))
    cases = 0
    # Complementary masks and permutations of columns have equal minor magnitudes.
    columns = [(0,)+v for v in product((0, 1), repeat=4) if any(v)]
    for masks in combinations(columns, 3):
        table = [list(row)+[1] for row in zip(*masks)]
        minors = [(-1)**i*determinant(table[:i]+table[i+1:]) for i in range(5)]
        assert sum(minors) == 0 and not all(abs(v) == 1 for v in minors)
        cases += 1
    for p in range(4, 22, 2):
        word = [(i, i+1) for i in range(p-2)]
        table = [[int(i in e) for e in word]+[1] for i in range(p)]
        assert all(abs(determinant(table[:i]+table[i+1:])) == 1 for i in range(p))
    print("T14–T15 odd minor tests, five-row Jacobian", cases, spectra[0]*spectra[1]**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_pins()
    check_angles()
    check_graphs()
    check_five()
    check_diagrams()
    check_critical()
