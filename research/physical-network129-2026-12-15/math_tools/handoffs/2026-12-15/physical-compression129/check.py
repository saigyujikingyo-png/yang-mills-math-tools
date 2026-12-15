"""Deterministic finite checks for CP1--51. Standard library only, no I/O."""

from fractions import Fraction as Q
from itertools import product
from math import sqrt
from random import Random


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def powers(a, k):
    n = len(a)
    out = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for _ in range(k):
        out.append(multiply(out[-1], a))
    return out


def frob(a, b):
    return sum(x * y for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def difference(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def shift_columns(a, g):
    return [[row[j] for j in g] for row in a]


def multiaffine_checks():
    # The physical box stays fixed as l -> 2l. These are signed test
    # functions of actual lengths, not a proposed Wilson spectrum.
    masks = list(product((0, 1), repeat=4))

    def table(x, seed):
        return 91 + sum(
            Q((-1) ** (seed + i) * (seed + i + 1), (1 + t) * (1 + x[i - 1]))
            for i, t in enumerate(x)
        )

    def coefficients(y):
        # For nodes 1,2 the inverse matrix has rows (2,-1), (-1,1).
        numbers = [[2, -1], [-1, 1]]
        result = []
        for mask in masks:
            c = 0
            for idx, vertex in enumerate(masks):
                factor = 1
                for degree, val in zip(mask, vertex):
                    factor *= numbers[degree][val]
                c += factor * y[idx]
            result.append(c)
        return result

    tested = 0
    for seed in range(1, 6):
        data = []
        for j in range(9):
            nodes = [tuple((1 + v) * (2**j) for v in vertex) for vertex in masks]
            values = [table(p, seed) for p in nodes]
            coeff = coefficients(values)
            for vertex, value in zip(masks, values):
                recovered = sum(c * (2 ** sum(i * v for i, v in zip(mask, vertex)))
                                for c, mask in zip(coeff, masks))
                assert recovered == value
            data.append(coeff)
        for k, mask in enumerate(masks[1:], 1):
            mult = 2 ** sum(mask)
            residual = [b[k] - mult * a[k] for a, b in zip(data, data[1:])]
            backward = Q(data[-1][k], mult**8)
            for j, err in enumerate(residual, 1):
                backward -= Q(err, mult**j)
            assert backward == data[0][k]
            assert abs(backward) <= abs(Q(data[-1][k], mult**8)) + max(map(abs, residual)) / (mult - 1)
            tested += 1
    return tested


def conditional_checks():
    # K is an actual positive matrix. Arbitrary integer powers are
    # composed exactly. The label is deliberately imperfect.
    rng = Random(921347)
    tested = 0
    for n in (3, 4, 5):
        for repeat in range(4):
            a = [[rng.randrange(1, 6) + (9 if i == j else 0)
                  for j in range(n)] for i in range(n)]
            k = multiply(a, transpose(a))
            m = 2 + repeat % 2
            label = [[(i + j + repeat) % m for j in range(n)] for i in range(n)]
            for width, gap_half in ((1, 1), (2, 1), (1, 2)):
                period = 2 * width + 4 * gap_half
                length = period + 1 + repeat
                w = powers(k, length)
                s = w[width]
                z = sum(w[period][i][i] for i in range(n))
                zp = sum(w[length][i][i] for i in range(n))
                old = [[s[i][j] * w[period - width][i][j]
                        for j in range(n)] for i in range(n)]
                new = [[s[i][j] * w[length - width][i][j]
                        for j in range(n)] for i in range(n)]
                assert sum(map(sum, old)) == z
                assert sum(map(sum, new)) == zp
                block = [[(i, j) for i, j in product(range(n), repeat=2)
                          if label[i][j] == b] for b in range(m)]
                g = [[Q(0) for _ in row] for row in s]
                l1 = Q(0)
                for coords in block:
                    zo = sum(old[i][j] for i, j in coords)
                    zn = sum(new[i][j] for i, j in coords)
                    f = {(i, j): (1 if new[i][j] * zo >= old[i][j] * zn else -1)
                         for i, j in coords}
                    mu = Q(sum(f[i, j] * old[i][j] for i, j in coords), zo)
                    for i, j in coords:
                        g[i][j] = s[i][j] * (f[i, j] - mu)
                        l1 += abs(new[i][j] - Q(zn * old[i][j], zo))
                assert frob(g, w[period - width]) == 0
                assert frob(g, w[length - width]) == l1
                r = w[gap_half]
                middle = multiply(multiply(r, g), r)
                delta = difference(w[length - period // 2], w[period // 2])
                assert frob(middle, delta) == l1
                h = w[2 * gap_half]
                assert frob(middle, middle) == frob(g, multiply(multiply(h, g), h))
                assert l1**2 <= frob(middle, middle) * frob(delta, delta)
                # Compare the reflected pair to the true product mixture.
                tv2z = Q(0)
                masses = [sum(old[i][j] for i, j in coords) for coords in block]
                for i, j, u, v in product(range(n), repeat=4):
                    real = s[i][j] * h[j][v] * s[u][v] * h[u][i]
                    ideal = Q(old[i][j] * old[u][v], masses[label[i][j]]) \
                        if label[i][j] == label[u][v] else 0
                    tv2z += abs(real - ideal)
                assert frob(middle, middle) <= 4 * tv2z
                # CP3, evaluated in floating point.
                u, v = w[period - width], w[length - width]
                lhs = sum(s[i][j] * (sqrt(u[i][j]) - sqrt(v[i][j])) ** 2
                          for i, j in product(range(n), repeat=2))
                diff, other = difference(u, v), difference(s, v)
                rhs = frob(diff, diff) + sqrt(frob(diff, diff) * frob(other, other))
                assert lhs <= rhs * (1 + 1e-12)
                tested += 1
    return tested


def four_bound(q, w, d):
    # sqrt(q) <= d + (w-d)/sqrt(2), checked without floating point.
    assert 0 <= d <= w
    assert q >= 0 and 2 * q <= w * w + d * d
    t = 2 * q - 2 * d * d - (w - d) ** 2
    assert t <= 0 or t * t <= 8 * d * d * (w - d) ** 2


def four_matrix(a, g):
    assert all(a[i][j] == a[g[i]][g[j]] for i, j in product(range(len(a)), repeat=2))
    b = multiply(a, a)
    q = frob(b, transpose(b))
    w = frob(a, a)
    d = frob(a, shift_columns(a, g))
    four_bound(q, w, d)
    return q, w, d


def centre_checks():
    rng = Random(33107)
    total = 0
    for n in (4, 6, 8):
        g = [i ^ 1 for i in range(n)]
        for trial in range(9):
            z = [[rng.randrange(1, 6) for _ in range(n)] for _ in range(n)]
            a = [[z[i][j] + z[g[i]][g[j]] for j in range(n)] for i in range(n)]
            W = multiply(a, transpose(a))
            labels = 2 + trial % 4
            assign = [[rng.randrange(labels) for _ in range(n)] for _ in range(n)]
            key = [[assign[i & ~1][j ^ (i & 1)] for j in range(n)] for i in range(n)]
            cut = [[[W[i][j] * (key[i][j] == k) for j in range(n)] for i in range(n)]
                   for k in range(labels)]
            terms = [four_matrix(a, g) for a in cut]
            Wg = shift_columns(W, g)
            assert sum(t[1] for t in terms) <= frob(W, W)
            assert sum(t[2] for t in terms) <= frob(Wg, W)
            assert frob(difference(W, Wg), difference(W, Wg)) == 2 * (frob(W, W) - frob(Wg, W))
            for mask in range(1, 2 ** labels):
                active = [j for j in range(labels) if (mask >> j) & 1]
                h = [[sum(cut[k][i][j] for k in active) for j in range(n)] for i in range(n)]
                hg = shift_columns(h, g)
                p, pg = frob(h, W), frob(hg, W)
                assert pg >= sum(terms[j][2] for j in active)
                assert p >= sum(terms[j][1] for j in active)
                assert (pg - p) ** 2 <= 2 * (p - sum(terms[j][2] for j in active)) * frob(W, W)
                total += 1
    # Both endpoints of the scalar chord in CP11.
    assert four_matrix([[1, 0], [0, 1]], [1, 0]) == (2, 2, 0)
    assert four_matrix([[1, 1], [1, 1]], [1, 0]) == (16, 4, 4)
    return total


def optimal_test(p, r, budget):
    # Exact randomized likelihood-ratio ordering. p << r here.
    cells = [(i, j) for i in range(len(r)) for j in range(len(r)) if r[i][j]]
    cells.sort(key=lambda ij: p[ij[0]][ij[1]] / r[ij[0]][ij[1]], reverse=True)
    f = [[Q(0) for _ in row] for row in r]
    for i, j in cells:
        chosen = min(budget, r[i][j])
        f[i][j] = chosen / r[i][j]
        budget -= chosen
        if not budget:
            break
    return f


def posterior_checks():
    rng = Random(54129)
    tested = 0
    for h in range(3, 12):
        for trial in range(3):
            n = 3 + trial
            weights = [[rng.randrange(1, 8) + int(i % n == j) * rng.randrange(2, 100)
                        for j in range(n)] for i in range(h)]
            nu = [[Q(x, sum(row)) for x in row] for row in weights]
            pi = [sum(col) / h for col in transpose(nu)]
            a = [[nu[i][y] / (pi[y] * h) for i in range(h)] for y in range(n)]
            p = multiply(nu, a)
            assert all(sum(row) == 1 for row in p)
            assert all(sum(col) == 1 for col in transpose(p))
            assert all(p[i][j] == p[j][i] for i, j in product(range(h), repeat=2))
            true = [[t / h for t in row] for row in multiply(transpose(nu), nu)]
            independent = [[x * y for x in pi] for y in pi]
            for tau, delta in ((Q(1, 8), Q(1, 10)), (Q(1, 3), Q(1, 4))):
                weak = [i for i in range(h) if p[i][i] < tau]
                isolated = []
                neighbor = {}
                for i in range(h):
                    if i in weak:
                        continue
                    close = [j for j in range(h) if i != j and
                             sum(abs(x - y) for x, y in zip(nu[i], nu[j])) < 2 * delta]
                    if close:
                        neighbor[i] = close[0]
                    else:
                        isolated.append(i)
                    assert sum(p[u][i] >= tau / 4 for u in range(h)) <= 4 / tau
                restricted_sq = sum(p[i][j] ** 2 for i in weak for j in weak)
                assert restricted_sq <= sum(p[i][i] for i in weak) <= h * tau
                for budget in (Q(1, 3), Q(1), Q(3, 2)):
                    f = optimal_test(true, independent, budget / h)
                    t = multiply(multiply(nu, f), transpose(nu))
                    same = frob(f, true)
                    assert same == sum(t[i][i] for i in range(h)) / h
                    assert frob(f, independent) <= budget / h
                    weak_hit = sum((t[i][i] for i in weak), Q(0)) / h
                    assert weak_hit ** 2 <= budget * restricted_sq / h
                    assert all(t[i][j] >= t[i][i] - delta for i, j in neighbor.items())
                    assert 2 * same <= budget + Q(len(isolated), h) + delta + weak_hit
                    tested += 1
    return tested


def decision_endpoints():
    tested = 0
    for h in range(2, 18):
        for b in range(h % 2, h + 1, 2):
            prob = [Q(1, h)] * b + [Q(2, h)] * ((h - b) // 2)
            p = [[prob[i] * (i == j) for j in range(len(prob))] for i in range(len(prob))]
            r = [[x * y for y in prob] for x in prob]
            for lam in (Q(0), Q(1, 5), Q(1, 2), Q(b, h), Q(1), Q(3, 2), Q(2)):
                f = optimal_test(p, r, lam / h)
                assert frob(f, p) == min(1, lam, (lam + Q(b, h)) / 2)
                tested += 1
    return tested


def bit_conf(n):
    return list(product((0, 1), repeat=2 * n))


def side_weight(v, seam, c):
    # 2 spins y,z per site. "seam" is the species index or -1.
    n = len(v) // 2
    exponent = 0
    for i, k in product(range(n), range(2)):
        j = (i + 1) % n
        sign = int(j == 0 and k == seam)
        exponent += int(v[2 * i + k] == (v[2 * j + k] ^ sign))
    return c**exponent


def spin_transfer(states, seam, c):
    halves = [side_weight(v, seam, c) for v in states]
    return [[halves[i] * halves[j] * c ** (2 * sum(x == y for x, y in zip(v, w)))
             for j, w in enumerate(states)] for i, v in enumerate(states)]


def centre_action(states, species):
    index = {v: i for i, v in enumerate(states)}
    return [index[tuple(x ^ int(j % 2 == species) for j, x in enumerate(v))]
            for v in states]


def report(v, w):
    # y(0),z(0),y(1),z(1) in each column. Invariant under either flip.
    return (v[0] ^ v[2], v[1] ^ v[3], v[0] ^ w[0], v[1] ^ w[1])


def sparse_trace_four(entries):
    rows = {}
    for (i, j), x in entries.items():
        rows.setdefault(i, {})[j] = x
    squared = {}
    for (i, j), x in entries.items():
        for k, y in rows.get(j, {}).items():
            squared[i, k] = squared.get((i, k), 0) + x * y
    return sum(x * squared.get((j, i), 0) for (i, j), x in squared.items())


def two_cuts():
    # In the Z2 lattice with both spectator periods one, the ty,xy,tz,xz
    # plaquettes are two independent nearest-neighbor spin models.
    # Pure tx factors and constant yz factors cancel at fixed shape.
    tested, weights = 0, []
    cols = bit_conf(2)
    gz = centre_action(cols, 1)
    alphabet = bit_conf(2)
    for c in (2, 3):
        xkernels = [spin_transfer(cols, -1 if not ty else 0, c) for ty in (0, 1)]
        qwd = []
        for xk in xkernels:
            byletter = []
            for d in alphabet:
                a = [[weight * int(report(cols[i], cols[j]) == d)
                      for j, weight in enumerate(row)] for i, row in enumerate(xk)]
                byletter.append(four_matrix(a, gz))
            qwd.append(byletter)
        for length in (2, 4):
            rows = bit_conf(length)
            gy = centre_action(rows, 0)
            for xz in (0, 1):
                tk = spin_transfer(rows, 1 if xz else -1, c)
                for ty in (0, 1):
                    xk = xkernels[ty]
                    xhalf = xk if length == 2 else multiply(xk, xk)
                    zx = frob(xhalf, shift_columns(xhalf, gz) if xz else xhalf)
                    zt = frob(tk, shift_columns(tk, gy) if ty else tk)
                    assert zx == zt
                    if c == 2 and length == 4:
                        weights.append(zx)
                    if length == 2:
                        assert sum(triple[1 + xz] for triple in qwd[ty]) <= zx
                    tested += 1
                if xz:
                    continue
                # CP14--15: compute the same report in the temporal cut.
                events = {d: {} for d in alphabet}
                for i, v in enumerate(rows):
                    for j, w in enumerate(rows):
                        col = [v[k:k + 2] + w[k:k + 2] for k in range(0, 2 * length, 2)]
                        d = report(col[0], col[1])
                        if length == 4 and any(report(col[l], col[(l + 1) % 4]) != d
                                               for l in range(1, 4)):
                            continue
                        events[d][i, j] = tk[i][j]
                for k, d in enumerate(alphabet):
                    a = events[d]
                    assert all(a[gy[i], gy[j]] == x for (i, j), x in a.items())
                    q = sparse_trace_four(a)
                    w = sum(x * x for x in a.values())
                    charged = sum(x * a.get((i, gy[j]), 0) for (i, j), x in a.items())
                    four_bound(q, w, charged)
                    for ty in (0, 1):
                        joint = sum(x * tk[i][gy[j] if ty else j] for (i, j), x in a.items())
                        assert joint >= (charged if ty else w)
                        if length == 4:
                            assert joint == qwd[ty][k][0]
                        else:
                            assert joint >= qwd[ty][k][1]
                        tested += 1
    return tested, weights


def half_band_checks():
    # CP25: real nonnegative symmetric matrices with a commuting
    # involution. The operator products and pointwise abs are distinct.
    count = 0
    rng = Random(95177)
    for n in (4, 6, 8):
        g = [i ^ 1 for i in range(n)]
        for trial in range(10):
            arr = [[rng.randrange(0, 6) for _ in range(n)] for _ in range(n)]
            # Random test, and a small perturbation of the identity.
            for diag in (0, 1000):
                raw = [[arr[i][j] + arr[j][i] + arr[g[i]][g[j]] + arr[g[j]][g[i]]
                        + diag * (i == j) for j in range(n)] for i in range(n)]
                scale = diag + 10 * n
                k = [[Q(x, scale) for x in row] for row in raw]
                v = shift_columns(k, g)
                d = difference(k, v)
                p = [[min(x, y) for x, y in zip(a, b)] for a, b in zip(k, v)]
                absolute = [[abs(x) for x in row] for row in d]
                delta = sum(k[i][j] * max(0, -d[i][j]) for i, j in product(range(n), repeat=2))
                assert 2 * delta == frob(p, absolute)
                assert all(x == 0 for row in multiply(p, d) for x in row)
                kd = multiply(k, d)
                target = difference(multiply(k, absolute), multiply(p, absolute))
                assert all(target[i][j] >= abs(kd[i][j]) for i, j in product(range(n), repeat=2))
                diff = difference(multiply(k, k), k)
                assert delta**2 <= 9 * frob(k, k) * frob(diff, diff)
                count += 1
    return count


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def rounding_checks():
    rng = Random(2211)
    count = 0
    for n in (3, 5, 7):
        for _ in range(12):
            a = [[rng.randrange(0, 5) + 20 * (i == j)
                  for j in range(n)] for i in range(n)]
            m = [[Q(x, 600) for x in row] for row in multiply(a, transpose(a))]
            key = [[rng.randrange(4) for _ in range(n)] for _ in range(n)]
            heat = powers(m, 6)
            total = upper = 0
            for lab in range(4):
                h = [[x * (key[i][j] == lab) for j, x in enumerate(row)]
                     for i, row in enumerate(m)]
                l = powers(multiply(transpose(h), h), 3)
                q = trace(powers(h, 4)[4])
                assert 0 <= q <= trace(l[2])
                total += trace(l[1]) - 2 * trace(l[2]) + trace(l[3])
                upper += q
            assert 0 <= total <= trace(heat[6]) - 2 * upper + trace(heat[2])
            count += 1
    for i in range(513):
        x = Q(i, 128)
        assert abs(2 * x - x * x - int(x > Q(1, 2))) <= 6 * x * (1 - x) ** 2
    return count


def parity_checks():
    # CP28,31. The electric characters use the dot product on F2^3.
    # The integer tables have no a priori bound on a column size.
    rng = Random(731628)
    count = 0
    sign = lambda x: (-1) ** x.bit_count()
    for trial in range(1024):
        v = [rng.randrange(0, trial + 1) for _ in range(8)]
        t = [sum(sign(e & a) * v[a] for a in range(8)) for e in range(8)]
        k = t[0]
        y = Q(rng.randrange(k + 1), 2)
        for a in range(1, 8):
            assert sum(sign(e & a) * t[e] for e in range(8)) == 8 * v[a]
            raw = k - 8 * v[a]
            err = sum(abs(x - y) for x in t[1:])
            assert abs(raw - y) <= err
            r = raw if raw >= 0 else k % 8
            assert 0 <= r <= k and (k - r) % 8 == 0 and abs(r - y) <= 8 * err
            kp = rng.randrange(k + 1)
            tp = kp - 2 * rng.randrange(kp + 1)
            b = min(abs(tp), r)
            if (b - r) % 2:
                b += 1
            assert 0 <= b <= r and (b - r) % 2 == 0
            assert abs(abs(tp) - b) <= abs(kp - r)
            assert k >= 8 or k == r
            assert k % 2 == 0 or b > 0
            count += 1
    return count


def twist_orbits():
    # A two-form is stored as four binary row vectors. Replacing
    # row a by a+b and simultaneously column a by a+b leaves the
    # static submatrix unchanged. There are only three orbits.
    edges = [(i, j) for i in range(4) for j in range(i)]
    forms = set()
    for mask in range(64):
        f = [0] * 4
        for idx, (i, j) in enumerate(edges):
            if (mask >> idx) & 1:
                f[i] ^= 1 << j
                f[j] ^= 1 << i
        forms.add(tuple(f))
    sizes = []
    while forms:
        fresh = [forms.pop()]
        found = set(fresh)
        while fresh:
            f = fresh.pop()
            for a, b in product(range(4), repeat=2):
                if a == b:
                    continue
                r = list(f)
                r[a] ^= r[b]
                g = tuple(value ^ (((value >> b) & 1) << a) for value in r)
                assert all(((g[i] ^ f[i]) & ~(1 << a)) == 0 for i in range(4) if i != a)
                if g not in found:
                    found.add(g)
                    forms.remove(g)
                    fresh.append(g)
        sizes.append(len(found))
    assert sorted(sizes) == [1, 28, 35]
    return sorted(sizes)


def decision_128():
    count = 0
    for ones, twos, eights in product(range(5), range(4), range(3)):
        m = [1] * ones + [2] * twos + [8] * eights
        h = sum(m)
        if not h:
            continue
        a, b = ones + 2 * twos, ones
        p = [[Q(x * (i == j), h) for j in range(len(m))] for i, x in enumerate(m)]
        r = [[Q(x * y, h * h) for y in m] for x in m]
        for lam in (Q(0), Q(1, 5), Q(b, h), Q(1), Q(2 * a - b, h), Q(3), Q(8)):
            f = optimal_test(p, r, lam / h)
            assert frob(f, p) == min(1, lam, (lam + Q(b, h)) / 2,
                                     (lam + Q(6 * a + b, h)) / 8)
            count += 1
    return count


def doubled_weights():
    # CP34: independently test the scalar step from a corrected
    # integer to unit weight, including large integer outliers.
    tested = 0
    vals = [Q(a, b) for a, b in ((0, 1), (1, 2), (31, 32), (1, 1), (33, 32),
                                 (25, 24), (3, 2), (3, 1), (11, 1))]
    for x, y, k in product(vals, vals, range(20)):
        u, v = x * x, y * y
        err = abs(2 * u - v - k)
        defect = (x - 1) ** 2 + (y - 1) ** 2
        assert abs(k - 1) <= 2 * err + 100 * defect
        assert abs(abs(v - 1) - 2 * abs(u - 1)) <= abs(v - 2 * u + 1)
        tested += 1
    return tested


def cold_bridges():
    # K = [[a,b],[b,a]] with eigenvalues a+b and a-b. Both
    # eigenvectors have absolute entries 1/sqrt(2). The pure
    # subleading law is signed, giving a nonzero test of CP37.
    count = 0
    for a, b in ((3, 1), (5, 2), (6, 1)):
        k = [[a, b], [b, a]]
        top, other = a + b, a - b
        heat = powers(k, 32)
        d = 4
        for l in (2, 4, 8, 12, 20):
            t = d + l

            def normal(u):
                return top**u + other**u

            for s in (1, 2, l):
                values = [(i, j) for i, j in product(range(2), repeat=2)]
                true = [Q(heat[s][i][j] * heat[t - s][i][j], normal(t)) for i, j in values]
                p = [Q(heat[s][i][j], 2 * top**s) for i, j in values]
                v = [Q(heat[s][i][j] * (1 if i == j else -1), 2 * other**s) for i, j in values]
                assert sum(p) == sum(v) == sum(true) == 1
                assert sum(map(abs, v)) == Q(top**s, other**s)
                assert all(u * normal(t) == x * top**t + y * other**t for u, x, y in zip(true, p, v))
                assert sum(abs(x - y) for x, y in zip(p, v)) <= 2 * (sum(map(abs, v)) - 1)
                tv = sum(abs(x - y) for x, y in zip(p, true)) / 2
                upper = Q(top**s * normal(t - s), normal(t))
                assert tv <= upper - 1
                assert upper**l <= Q(normal(d), top**d)**s
                if s < d:
                    # Retain the true short circle and add only
                    # the highest heat root, controlling the signed
                    # residual and the normalizing factor separately.
                    old = [heat[s][i][j] * heat[d - s][i][j] for i, j in values]
                    partial = [u + (top**t - top**d) * x for u, x in zip(old, p)]
                    residual = [x * normal(t) - y for x, y in zip(true, partial)]
                    assert all(x == (other**t - other**d) * y for x, y in zip(residual, v))
                    assert sum(partial) == normal(t) - (other**t - other**d)
                    assert sum(abs(x - Q(y, sum(partial))) for x, y in zip(true, partial)) \
                        <= 2 * sum(map(abs, residual)) / normal(t)
                count += 1
    return count


def cold_events():
    # The heat matrix has eigenvalues u on constants and v on the
    # orthogonal complement. v<1 gives signed heat differences.
    rng = Random(819912)
    tests = 0
    for n in (3, 4, 6):
        for u, v in ((Q(5, 4), Q(3, 4)), (Q(11, 10), Q(1))):
            def heat(t):
                return [[v**t * (i == j) + (u**t - v**t) / n for j in range(n)]
                        for i in range(n)]

            w = heat(1)
            mask = [[rng.randrange(n) for _ in range(n)] for _ in range(n)]
            cut = [[[w[i][j] * (mask[min(i, j)][max(i, j)] == a)
                     for j in range(n)] for i in range(n)] for a in range(n)]
            for k in range(2, 7):
                t = 4 * k + 1
                selected = [a for a in range(n) if (k + a) % 3]
                pieces = [powers(cut[a], k)[k] for a in selected]
                g = [[sum(p[i][j] for p in pieces) for j in range(n)] for i in range(n)]
                bound = max(sum(row) for a in selected for row in cut[a])
                assert frob(g, heat(k)) >= sum(frob(p, p) for p in pieces)
                assert frob(g, heat(t - k)) <= bound**(k - 2) * trace(heat(t - k + 2))
                diff = difference(heat(t - k), heat(k))
                lhs = sum(x * abs(y) for a, b in zip(g, diff) for x, y in zip(a, b))
                nuc = abs(u**(t - k) - u**k) + (n - 1) * abs(v**(t - k) - v**k)
                assert lhs <= bound**(k - 2) * u**2 * nuc
                tests += 1
    return tests


def peak_events():
    # K = I + J/h with top root 2. The raw event that every edge
    # stays at the same state is a readout of k+1 endpoint slices.
    # The full path likelihood ratio depends only on its endpoints.
    report = []
    for k in (2, 4, 8, 16, 32, 64):
        t = 4 * k
        h = 2**t

        def z(n):
            return h - 1 + 2**n

        def event(n):
            return Q(h + 1, h)**k * Q(z(n - k), z(n))

        def endpoint_match(n):
            return Q(z(k) * z(n - k), h * z(n))

        tv = endpoint_match(2 * k) - endpoint_match(t)
        assert 0 <= event(2 * k) - event(t) <= tv <= 1
        assert abs(tv - (1 - Q(h, z(t)))) <= Q(10, 2**k)
        assert 1 - event(2 * k) <= Q(10, 2**k)
        assert abs(event(t) - Q(h, z(t))) <= Q(10, 2**k)
        report.append((k, round(float(event(2 * k)), 8), round(float(event(t)), 8),
                       round(float(tv), 8)))
    return report


def window_checks():
    count = 0
    # 2 is a bad report. Every window failing constancy of a good
    # report must hit a bad segment or an interior change.
    for n in (6, 8):
        for word in product(range(3), repeat=n):
            defects = sum(x == 2 for x in word) + sum(word[i] != word[i - 1] for i in range(n))
            for k in range(2, n // 2 + 1):
                hit = sum(word[i] == 2 or any(word[(i + j) % n] != word[i]
                                               for j in range(1, k)) for i in range(n))
                assert hit <= k * defects
                count += 1
    # The last short tile around the circle is not used.
    for n in range(6, 51):
        for k in range(6, n + 1):
            b = k // 3
            blocks = [set(range(i, i + b)) for i in range(0, n - b + 1, b)]
            for start in range(n):
                arc = {(start + j) % n for j in range(k)}
                assert any(unit <= arc for unit in blocks)
                count += 1
    return count


def block_checks():
    # CP50: cut a fixed window into disjoint blocks of transfer
    # steps. All common endpoints represent one slice. Dropping
    # inter-block changes can only enlarge the admitted event.
    tested = 0
    for n, q in ((6, 3), (7, 3), (8, 3), (8, 4), (9, 4)):
        cuts = [i * n // q for i in range(q + 1)]
        blocks = [range(x, y) for x, y in zip(cuts, cuts[1:])]
        assert [j for block in blocks for j in block] == list(range(n))
        assert all(2 <= len(block) <= Q(2 * n, q) for block in blocks)
        for word in product(range(3), repeat=n):
            bad = sum(x == 2 for x in word)
            jump = sum(x != y for x, y in zip(word, word[1:]))
            inner = sum(word[i] != word[i - 1] for block in blocks
                        for i in block if i > block.start)
            boundary = sum(word[i] != word[i - 1] for i in cuts[1:-1])
            assert inner + boundary == jump
            missed = [b for b in blocks if word[b.start] == 2 or
                      any(word[i] != word[b.start] for i in b)]
            assert len(missed) <= bad + inner
            assert q * sum(map(len, missed)) <= 2 * n * (bad + jump)
            tested += 1
    for k in range(1, 26):
        nu = Q(k, 100)
        # Powers of h^{-xi} after applying the restricted norm.
        assert min(1 - nu / 4, 3 * nu / 4, Q(1, 2), Q(2, 3)) >= nu / 2
    return tested


def main():
    print("multiaffine backward recurrences", multiaffine_checks())
    print("retained-band positive semigroups", conditional_checks())
    print("centre-invariant masks and subsets", centre_checks())
    print("posterior tests", posterior_checks())
    print("singleton and doubleton optima", decision_endpoints())
    print("half-band one-sided comparisons", half_band_checks())
    print("cubic residual matrix decompositions", rounding_checks())
    print("electric Fourier and parity checks", parity_checks())
    print("alternating-form orbit sizes", twist_orbits())
    print("one, two and eight decision optima", decision_128())
    print("doubled weight corrections", doubled_weights())
    print("signed and absolute cold bridges", cold_bridges())
    print("same-label masks and trace norm checks", cold_events())
    print("peak (k, short survival, long survival, TV)", peak_events())
    print("circular windows and defect counts", window_checks())
    print("disjoint blocks, missed steps and cut counts", block_checks())
    n, values = two_cuts()
    print("two-direction Z2 seam and report comparisons", n)
    print("2 by 4 spectator-spin weights (ordinary, ty, xz, ty+xz)", values)
    print("all finite checks passed")


if __name__ == "__main__":
    main()
