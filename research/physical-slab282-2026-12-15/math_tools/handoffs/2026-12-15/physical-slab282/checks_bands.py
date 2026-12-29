"""Small deterministic checks for SL1--13. No external modules or files."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, fsum, log, prod


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def cube(a):
    return multiply(multiply(a, a), a)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def restrict(w, h, label):
    return tuple(tuple(entry if h[a, b] == label else 0
                       for b, entry in enumerate(row)) for a, row in enumerate(w))


def coarse_arc():
    # Four coarse edges. Only the first contains three separate fine kernels.
    w = ((7, 1, 2), (1, 6, 1), (2, 1, 5))
    r = cube(w)
    z = trace(multiply(cube(r), r))
    edges = tuple(combinations_with_replacement(range(3), 2))
    tested = nonzero = 0
    for signs in product(range(2), repeat=len(edges)):
        h = {}
        for (a, b), s in zip(edges, signs):
            h[a, b] = h[b, a] = s
        coarse, both, fine_only = [0, 0], [0, 0], [0, 0]
        total = 0
        for x, u, v, y, b, c in product(range(3), repeat=6):
            e = ((x, u), (u, v), (v, y))
            comp = ((y, b), (b, c), (c, x))
            weight = prod(w[l][j] for l, j in e) * prod(r[l][j] for l, j in comp)
            total += weight
            i = h[y, b]
            if all(h[p] == i for p in comp):
                coarse[i] += weight * (h[x, y] == i)
                if all(h[p] == i for p in e):
                    both[i] += weight * (h[x, y] == i)
                    fine_only[i] += weight
            tested += 1
        assert total == z
        for i in range(2):
            q = restrict(r, h, i)
            qr = cube(q)
            fine = cube(restrict(w, h, i))
            assert trace(multiply(qr, q)) == coarse[i]
            assert trace(multiply(restrict(qr, h, i), fine)) == both[i]
            assert trace(multiply(qr, fine)) == fine_only[i]
            assert 0 <= both[i] <= coarse[i]
            nonzero += int(both[i] < fine_only[i])
    assert nonzero > 0
    return tested, nonzero


def marginal(p, ids):
    out = defaultdict(int)
    for row, value in p.items():
        out[tuple(row[i] for i in ids)] += value
    return out


def ratio_function(p):
    cache = {}

    def mass(row, ids):
        key = tuple(sorted(ids))
        if key not in cache:
            cache[key] = marginal(p, key)
        return cache[key][tuple(row[i] for i in key)]

    def lr(row, a, b, z=()):
        return F(mass(row, a + b + z) * mass(row, z),
                 mass(row, a + z) * mass(row, b + z))

    return lr


def bit_model(mode):
    labels = 2 if mode < 3 else 3
    p = {}
    for j in range(labels):
        ns = {}
        for y in product(range(2), repeat=8):
            n = sum(y)
            if mode == 0:
                value = int(n == 8 * j)
            elif mode == 1:
                value = int(n % 2 == j)
            elif mode == 2:
                value = int(y[:4] == y[4:] and sum(y[:4]) % 2 == j)
            else:
                changes = sum(y[i] != y[i-1] for i in range(8))
                value = 1 + (n + 5 * changes + 3 * j + j * n) % 17
            if value:
                ns[y] = value
        total = sum(ns.values())
        for f in range(labels):
            ef = F(int(f == j)) if mode < 3 else F(1 + 9 * (f == j), labels + 9)
            if ef:
                for y, value in ns.items():
                    p[(j, f) + y] = ef * F(value, labels * total)
    assert sum(p.values()) == 1
    return p, labels


def information():
    cuts = [((2, 3), (5, 6), (4,)), ((2, 3, 4), (6, 7, 8), (5, 9))]
    outcomes = 0
    for model in range(5):
        p, n = bit_model(model)
        lr = ratio_function(p)
        J, Fd = (0,), (1,)
        H = log(n)
        for label in range(n):
            def mean(f):
                return fsum(float(n * val) * f(row) for row, val in p.items()
                            if row[0] == label)

            def info(y):
                return mean(lambda row: log(lr(row, J, y)))

            full = info(tuple(range(2, 10)))
            small = info((2, 3, 4))
            large = info((2, 3, 4, 5, 6))
            score = []
            for a, b, c in cuts:
                pieces = (a + b + c, c, a + c, b + c)
                for row in p:
                    if row[0] != label:
                        continue
                    r = [lr(row, Fd, z) for z in pieces]
                    assert lr(row, a, b, c + Fd) == (
                        lr(row, a, b, c) * r[0] * r[1] / r[2] / r[3])
                    for z, value in zip(pieces, r):
                        assert value * lr(row, J, z, Fd) == lr(row, J, z)
                    outcomes += 1
                assert abs(info(a + c) - info(b + c)) < 1e-11
                score.append(mean(lambda row: log(lr(row, a, b, c + Fd))))
            if model < 3:
                assert score[0] >= large - 2 * small - 1e-11
                assert score[1] >= full - 2 * large - 1e-11
                assert full <= 2 * score[0] + score[1] + 4 * small + 1e-11
                if model == 0:
                    assert abs(small - H) < 1e-11 and abs(sum(score)) < 1e-11
                if model == 1:
                    assert abs(score[1] - H) < 1e-11 and abs(small) < 1e-11
                if model == 2:
                    assert score[0] > 0 and abs(small) < 1e-11
    return outcomes


def repeated_samples():
    comparisons = 0
    for rates in ((F(1, 4), F(3, 5)), (F(1, 10), F(1, 3), F(9, 10))):
        n = len(rates)
        values, increments = {}, {}
        for k in (1, 2, 4, 8, 16):
            p = [[comb(k, j) * r ** j * (1-r) ** (k-j) for j in range(k+1)]
                 for r in rates]
            m = [sum(z) / n for z in zip(*p)]
            for i in range(n):
                values[i, k] = fsum(float(x) * log(x / y) for x, y in zip(p[i], m))
            if k < 16:
                for i in range(n):
                    terms = []
                    for a, b in product(range(k+1), repeat=2):
                        joint = sum(row[a] * row[b] for row in p) / n
                        ratio = joint / (m[a] * m[b])
                        assert ratio <= n
                        terms.append(float(p[i][a] * p[i][b]) * log(ratio))
                        comparisons += 1
                    increments[i, k] = fsum(terms)
        for i in range(n):
            for k in (1, 2, 4, 8):
                assert abs(2 * values[i, k] - values[i, 2*k] - increments[i, k]) < 1e-11
            recovered = values[i, 16] / 16 + sum(increments[i, k] / (2*k)
                                                  for k in (1, 2, 4, 8))
            assert abs(recovered - values[i, 1]) < 1e-11
    return comparisons


def fixed_locations():
    # Rows are allowed to have different support. Check the two likelihood
    # comparisons conditioned on each label and the upper tail for a maximum.
    families = (
        ((1, 2, 6), (7, 1, 1), (0, 3, 6)),
        ((1, 0, 0), (0, 3, 2)),
        ((0, 5, 2), (1, 6, 2), (1, 0, 1), (0, 2, 1)),
    )
    checked = 0
    for family in families:
        probs = [[F(x, sum(row)) for x in row] for row in family]
        n = len(probs)
        p = [sum(col) / n for col in zip(*probs)]
        for row in probs:
            assert sum(row[j] * (p[j] / row[j]) for j in range(3) if row[j]) <= 1
            for k in range(1, 6):
                moment = [F(0) for _ in range(k)]
                f = maximum = 0.0
                for observations in product(range(3), repeat=k):
                    weight = prod(row[j] for j in observations)
                    if not weight:
                        continue
                    mix = sum(prod(other[j] for j in observations) for other in probs) / n
                    full = weight / mix
                    single = [row[j] / p[j] for j in observations]
                    for a, z in enumerate(single):
                        moment[a] += weight * z / full
                        checked += 1
                    f += float(weight) * log(full)
                    maximum += float(weight) * max(0, log(max(single)))
                assert all(value <= 1 for value in moment)
                assert -1e-11 <= f <= log(n) + 1e-11
                assert maximum <= f + log(k) + 2 + 1e-11
    return checked


def placements():
    def strip(first, length):
        return frozenset((first + j) % 8 for j in range(length))

    chambers = [()]
    count = 0
    for depth in (1, 2, 3):
        children = []
        for path in chambers:
            a, b, c = strip(0, 3), strip(4, 3), frozenset((3, 7))
            assert len(a | b | c) == 8
            for inside, z in zip((a | c, b | c), (7, 3)):
                left, overlap, right = strip(z, 2), strip(z+2, 1), strip(z+3, 2)
                assert inside == left | overlap | right
                for leaf in (left | overlap, overlap | right):
                    assert len(leaf) == 3
                    children.append(path + (leaf,))
            count += 1
        chambers = children
        assert len(set(chambers)) == 4**depth
        assert 3 * count + 4**depth == 2 * 4**depth - 1
    return count, len(chambers)


def cross_trials():
    count = 0
    projected = 0
    for l, r, seed in product((2, 3, 5), (3, 4, 6), range(1, 5)):
        w = {(a, b): 1 + (3*a*a + a*b + seed*b*b + 7*a) % (9+seed)
             for a, b in product(range(l), range(r))}
        total = sum(w.values())
        p = {z: F(v, total) for z, v in w.items()}
        lr = ratio_function(p)
        f = {z: lr(z, (0,), (1,)) for z in p}
        for a, b in p:
            means = [F(0) for _ in range(4)]
            for (x, y), value in p.items():
                crossed = p[a, b] * p[x, y] / (p[a, y] * p[x, b])
                assert crossed == f[a, b] * f[x, y] / (f[a, y] * f[x, b])
                for j, quantity in enumerate((1/f[x, y], f[a, y], f[x, b], 1/crossed)):
                    means[j] += quantity * value
                count += 1
            assert means[:3] == [1, 1, 1]
            assert means[3] == 1 / f[a, b]
        for da, db in product((1, 2, 3), repeat=2):
            def cut(z):
                return z[0] % da, z[1] % db
            reduced = defaultdict(F)
            for z, value in p.items():
                reduced[cut(z)] += value
            small = ratio_function(reduced)
            assert sum(value * small(cut(z), (0,), (1,)) / f[z]
                       for z, value in p.items()) == 1
            projected += 1
    return count, projected


def grids():
    trials = 0
    for exponent in range(4, 15):
        q = 2**exponent
        clocks = [r + j * (q//4) for r in range(q//8) for j in range(4)]
        assert len(clocks) == len(set(clocks)) and max(clocks) < q
        for power in range(exponent - 3):
            k = 2**power
            base = [q//16 + 2*k*j + z for j in range(q//(16*k)) for z in range(2*k)]
            both = base + [v + q//2 for v in base]
            assert len(set(both)) == len(both)
            assert max(base) < 3*q//16 and max(both) < 11*q//16
            assert not set(both).intersection(j * (q//4) for j in range(4))
            trials += 1
    return trials


if __name__ == "__main__":
    print("coarse + refined paths, strict missing-gate cases", coarse_arc())
    print("conditional signal and cut ratios", information())
    print("per-label independent-record ratios", repeated_samples())
    print("crossed records, projected density ratios", cross_trials())
    print("disjoint time layouts", grids())
    print("fixed-location likelihood comparisons", fixed_locations())
    print("parent and terminal regions", placements())
