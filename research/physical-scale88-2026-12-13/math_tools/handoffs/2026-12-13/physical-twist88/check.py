"""第 88 轮拓扑札记的只读冷算。只用 Python 标准库，全部判定为整数或有理数。"""

from __future__ import annotations

import argparse
import hashlib
import itertools
from collections import deque
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, gcd, lcm, prod
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
RNG = Random(20261213088)
product = itertools.product


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def multiply(left, right):
    columns = transpose(right)
    return [[sum(x * y for x, y in zip(row, column)) for column in columns]
            for row in left]


def combine(left, right, c=1):
    return [[x + c * y for x, y in zip(row, vec)] for row, vec in zip(left, right)]


def unit(dim):
    return [[int(i == j) for j in range(dim)] for i in range(dim)]


def mpower(matrix, n):
    assert n >= 0
    result = unit(len(matrix))
    while n:
        if n % 2:
            result = multiply(result, matrix)
        matrix = multiply(matrix, matrix)
        n //= 2
    return result


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def hs(matrix):
    return sum(x * x for row in matrix for x in row)


def gram(matrix):
    return multiply(matrix, transpose(matrix))


def integer_matrix(dim, low=-4, high=5):
    return [[RNG.randrange(low, high + 1) for _ in range(dim)] for _ in range(dim)]


def det(matrix):
    """Fraction-free Bareiss determinant, with row pivoting."""
    if not matrix:
        return 1
    a = [row[:] for row in matrix]
    n = len(a)
    pivot, sign = 1, 1
    for i in range(n - 1):
        index = next((j for j in range(i, n) if a[j][i]), None)
        if index is None:
            return 0
        if index != i:
            a[i], a[index] = a[index], a[i]
            sign *= -1
        base = a[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                value = base * a[j][k] - a[j][i] * a[i][k]
                assert value % pivot == 0
                a[j][k] = value // pivot
        pivot = base
    return sign * a[-1][-1]


def test_tangent_and_bands():
    count = 0
    for _ in range(190):
        n = RNG.randrange(2, 5)
        transfer = gram(integer_matrix(n, 2, 4))
        raw = integer_matrix(n, -2, 2)
        signed = combine(raw, transpose(raw))
        assert all(abs(x) <= y for a, b in zip(signed, transfer)
                   for x, y in zip(a, b))
        b = RNG.randrange(1, 4)
        p = 2 * RNG.randrange(1, 5)
        rem = 2 * RNG.randrange(0, 3)
        length = p * b + rem
        # Indicator at the first step only. The long insertion need not be symmetric.
        step = [[v * RNG.randrange(2) for v in row] for row in signed]
        insertion = multiply(step, mpower(signed, b - 1))
        residue = combine(mpower(signed, b), insertion, -1)
        bill = trace(multiply(mpower(signed, rem),
                              mpower(gram(transpose(residue)), p // 2)))
        price = trace(mpower(transfer, length))
        l_term = trace(multiply(insertion, mpower(signed, length - b)))
        assert 0 <= bill <= price
        assert trace(mpower(signed, length)) - p * l_term <= bill
        # Odd powers, including a singular or noncommuting difference.
        width = 1 + RNG.randrange(2)
        arm = mpower(transfer, width)
        obs = [[RNG.choice((-1, 0, 1)) * x for x in row] for row in arm]
        inv = combine(mpower(transfer, 2 * width), gram(obs), -1)
        odd = 1 + 2 * RNG.randrange(4)
        val = trace(multiply(mpower(transfer, rem), mpower(inv, odd)))
        z = trace(mpower(transfer, 2 * width * odd + rem))
        assert 0 <= val <= z
        count += 1
    # The odd condition cannot simply be deleted.
    transfer = [[1, 1], [1, 1]]
    obs = [[1, 1], [-1, -1]]
    inv = combine(mpower(transfer, 2), gram(obs), -1)
    assert trace(mpower(inv, 2)) == 32 > trace(mpower(transfer, 4)) == 16
    # A positive local event need not have positive electric character at finite n.
    transfer = [[2, 1], [1, 2]]
    step = [[0, 1], [1, 0]]
    twice_minus = [[1, -1], [-1, 1]]
    numerator = trace(multiply(multiply(twice_minus, step), mpower(transfer, 7)))
    assert numerator == -2
    print(f"T6 T20  signed={count} odd={count} even counterexample=32>16 electric=-1")


def test_spectral_order():
    count = 0
    for _ in range(130):
        n = RNG.randrange(2, 5)
        roots = [RNG.choice((-5, -3, 2, 4, 6)) for _ in range(n)]
        transfer = [[z if i == j else 0 for j in range(n)]
                    for i, z in enumerate(roots)]
        v = integer_matrix(n)
        length = 2 * RNG.randrange(3, 7)
        values = []
        for t in range(0, length + 1, 2):
            prod_1 = multiply(transpose(v), mpower(transfer, length - t))
            prod_2 = multiply(v, mpower(transfer, t))
            trace_value = trace(multiply(prod_1, prod_2))
            moment = sum(Q(roots[i] ** length * v[i][j] ** 2)
                         * Q(abs(roots[j]), abs(roots[i])) ** t
                         for i, j in product(range(n), repeat=2))
            assert moment == trace_value
            values.append(moment)
        assert all(y * y <= x * z for x, y, z in
                   zip(values, values[1:], values[2:]))
        assert all(x - 2 * y + z >= 0 for x, y, z in
                   zip(values, values[1:], values[2:]))
        count += 1
    # A slowly split absolute root need not make any nonzero energy difference.
    roots = [100, 99]
    diagonal = [[2, 0], [0, 3]]
    mass = sum(roots[i] ** 8 * diagonal[i][j] ** 2
               for i, j in product(range(2), repeat=2) if roots[i] != roots[j])
    assert mass == 0
    print(f"T29 T71  ordered products={count} diagonal invisible=0")


def test_four_arms():
    count = 0
    for _ in range(120):
        n = RNG.randrange(2, 5)
        components = [gram(integer_matrix(n, 0, 3)) for _ in range(4)]
        full = gram(integer_matrix(n, 0, 1))
        square_sum = [[0] * n for _ in range(n)]
        for a in components:
            full = combine(full, a)
            square_sum = combine(square_sum, mpower(a, 2))
        first = hs(combine(mpower(full, 2), square_sum, -1))
        second = sum(hs(multiply(a, b)) for i, a in enumerate(components)
                     for j, b in enumerate(components) if i != j)
        target = trace(mpower(full, 4)) - sum(trace(mpower(a, 4)) for a in components)
        assert first + second <= target
        assert second == trace(mpower(square_sum, 2)) - sum(
            trace(mpower(a, 4)) for a in components)
        count += 1
    print(f"T49 T50  four-arm identities={count}")


def compose(left, right):
    return tuple(left[x] for x in right)


def counts_of_commuting_tuples(n):
    group = list(itertools.permutations(range(n)))
    centralizers = {a: {b for b in group if compose(a, b) == compose(b, a)}
                    for a in group}
    counts = []
    for rank in (3, 4):
        states = [(frozenset(group), ())]
        for _ in range(rank):
            states = [(remaining & centralizers[a], past + (a,))
                      for remaining, past in states for a in remaining]
        counts.append(len(states))
        if rank == 4:
            # Orbit counting for simultaneous conjugacy.
            triples = product(group, repeat=3)
            classes = sum(len(centralizers[a] & centralizers[b] & centralizers[c])
                          for a, b, c in triples
                          if b in centralizers[a] and c in centralizers[a] & centralizers[b])
            assert classes == len(states)
    return tuple(counts)


def test_finite_group():
    values = [counts_of_commuting_tuples(n) for n in (2, 3, 4)]
    assert values[0] == (8, 16)
    assert values[1] == (48, 126)
    print(f"T1 T63  (M_F,N_F) for S2,S3,S4={values}")


PAIRS = ((0, 1), (0, 2), (1, 2))


def label_action(w, flips, swap, modulus):
    def entry(i, j):
        sign = 1 if i < j else -1
        return sign * w[PAIRS.index(tuple(sorted((i, j))))]

    perm = list(range(3))
    if swap:
        a, b = swap
        perm[a], perm[b] = perm[b], perm[a]
    return tuple(((-1) ** (flips[i] + flips[j]) * entry(perm[i], perm[j]))
                 % modulus for i, j in PAIRS)


def test_label_actions():
    # Gamma = Z/2 with preimage of the nonzero point having no order two.
    counts = 0
    for c in (4, 8, 12):
        for m in product(range(2), repeat=3):
            active = [pair for pair, flag in zip(PAIRS, m) if flag]
            if not active:
                continue
            flips = [i for i in active[0] if i != 0][:1] if len(active) == 1 else [1, 2]
            h1 = [(tuple(int(i in choice) for i in range(3)), None)
                  for k in range(len(flips) + 1)
                  for choice in itertools.combinations(flips, k)]
            groups = [h1]
            if len(active) == 3:
                groups = [
                    [(f, sw) for f in product(range(2), repeat=3) if sum(f) % 2 == 0
                     for sw in (None, (0, 1))],
                    [(f, sw) for f in product(range(2), repeat=3) if not f[0]
                     for sw in (None, (1, 2))],
                ]
            for w in product(*[range(i, c, 2) for i in m]):
                for group in groups:
                    orbit = {label_action(w, f, sw, c) for f, sw in group}
                    assert len(orbit) == len(group)
                    counts += 1
    star = (1, 1, 0)
    assert label_action(star, (0, 0, 0), (1, 2), 4) == star
    print(f"T44  free lifted-label orbits={counts} two-edge swap has a fixed point")


def plus(*fields, mod):
    return {k: sum(d[k] for d in fields) % mod for k in fields[0]}


def minus(field):
    return {k: -v for k, v in field.items()}


def scalar(field, n):
    return {k: n * v for k, v in field.items()}


def test_cochains():
    count = 0
    for c, g in ((3, 3), (4, 2), (6, 2), (6, 3), (6, 1)):
        for sign, nx in product((-1, 1), (3, 4, 6)):
            n = (nx, 3, 3)
            vertices = list(product(*(range(d) for d in n)))
            edges = list(product(vertices, range(3)))
            faces = list(product(vertices, PAIRS))

            def move(u, i=0, step=1):
                a = list(u)
                a[i] = (a[i] + step) % n[i]
                return tuple(a)

            def shift(field):
                return {(u, k): field[move(u, step=sign), k] for u, k in field}

            def derivative(d):
                return {(u, (i, j)): (d[u, i] + d[move(u, i), j] - d[move(u, j), i] - d[u, j]) % c
                        for u, (i, j) in faces}

            def grad(field):
                return {(u, i): (field[move(u, i)] - field[u]) % c
                        for u, i in edges}

            def seam(value):
                return {(u, i): value[i] * int(u[i] == 0) for u, i in edges}

            def periods(field):
                return tuple(sum(field[move(vertices[0], i, k), i]
                                 for k in range(n[i])) % c for i in range(3))

            def potential(field):
                origin = vertices[0]
                queue = deque([origin])
                val = {origin: 0}
                while queue:
                    u = queue.popleft()
                    for i in range(3):
                        v = move(u, i)
                        a = (val[u] + field[u, i]) % g
                        if v in val:
                            assert a == val[v]
                        else:
                            val[v] = a
                            queue.append(v)
                assert plus(grad(val), mod=g) == plus(field, mod=g)
                return val

            for _ in range(4):
                magnetic = {pair: RNG.randrange(c) for pair in PAIRS}
                m = {(u, (i, j)): magnetic[i, j] * int(u[i] == u[j] == 0)
                     for u, (i, j) in faces}
                t = {(u, i): (sign * magnetic.get((0, i), 0) *
                              int(u[0] == int(sign < 0) and u[i] == 0)) % c
                     for u, i in edges}
                assert derivative(t) == plus(shift(m), minus(m), mod=c)
                r = seam([sign * magnetic.get((0, i), 0) % c for i in range(3)])
                assert not any(derivative(r).values())
                flat = seam([RNG.randrange(c) for _ in range(3)])
                modified = plus(t, flat, mod=c)
                origin = {(u, i): RNG.randrange(g) for u, i in edges}
                initial = plus(flat, {(u, i): g * RNG.randrange(c // g) for u, i in edges}, mod=c)
                u0, a = origin, initial
                b = plus(m, derivative(initial), mod=c)
                assert plus(b, mod=g) == plus(m, mod=g)
                accum = {(u, i): 0 for u, i in edges}
                modified_accum = accum
                for _ in range(nx):
                    image = plus(shift(u0), t, mod=c)
                    u0 = plus(image, mod=g)
                    lift_error = plus(u0, minus(image), mod=c)
                    assert not any(plus(lift_error, mod=g).values())
                    a = plus(shift(a), minus(lift_error), mod=c)
                    b = plus(shift(b), minus(derivative(t)), minus(derivative(lift_error)), mod=c)
                    assert b == plus(m, derivative(a), mod=c)
                    accum = plus(shift(accum), t, mod=c)
                    modified_accum = plus(shift(modified_accum), modified, mod=c)
                assert accum == r
                assert periods(modified_accum) == periods(plus(r, scalar(flat, nx), mod=c))
                assert u0 == plus(origin, r, mod=g)
                total_error = plus(u0, minus(origin), minus(r), mod=c)
                dr = plus(initial, minus(r), minus(total_error), mod=c)
                assert a == plus(dr, r, mod=c)
                # The identity of temporal plaquettes uses the actual time edges.
                h = seam([RNG.randrange(g) for _ in range(3)])
                kappa = potential(plus(h, minus(shift(h)), mod=g))
                assert plus(shift(h), grad(kappa), mod=g) == h
                phi = {u: RNG.randrange(c) for u in vertices}
                r0 = plus(r, grad(phi), mod=c)
                hprime = plus(h, minus(r), mod=g)
                kappa = potential(plus(hprime, minus(h), r0, mod=g))
                assert plus(h, minus(r0), grad(kappa), mod=g) == hprime
                # Check temporal lifting error and extension signs over C.
                u_time = {u: RNG.randrange(g) for u in vertices}
                new_time = {u: (u_time[u] + kappa[u]) % g for u in vertices}
                time_error = plus(new_time, minus(u_time), minus(kappa), mod=c)
                new_end = plus(origin, r0, mod=g)
                edge_error = plus(new_end, minus(origin), minus(r0), mod=c)
                da = plus(h, minus(r0), minus(edge_error), grad(kappa), grad(time_error), mod=c)
                assert plus(da, mod=g) == hprime
                count += 1
    # Flat choices can spoil the full-circle formula.
    assert 4 * 1 % 3 == 1
    # The displacement order need not grow if q uses only unrelated primes.
    assert 3 // gcd(3, 2 ** 20) == 3
    for order in range(2, 21):
        for j in range(1, 4):
            q = order ** j
            for d in range(2, order + 1):
                if order % d == 0:
                    # Enumerate divisors of q by the factorization without a huge scan.
                    divisors = {1}
                    for _ in range(j):
                        divisors = {x * y for x in divisors
                                    for y in range(1, order + 1) if order % y == 0}
                    for value in divisors:
                        w = value * d
                        if w // gcd(w, q) == d:
                            assert w > 2 ** j
    print(f"S1-S5  lattice shifts and temporal seams={count} flat error=1 (mod 3)")


def test_diagonal_seam():
    count = 0
    for n in (4, 6, 10, 12):
        # Integer coordinates represent twice v.
        def ell(v):
            return (2 * v - 1) // (4 * n)

        def cut(v, delta):
            return ell(v + delta) - ell(v)

        def strip(v):
            return ell(v) - ell(v - n)

        for v in range(-2 * n, 3 * n):
            assert cut(v, 1) == -cut(v + 1, -1)
            for delta in (-1, 1):
                assert strip(v + delta) - strip(v) == cut(v, delta) - cut(v - n, delta)
            assert sum(cut(v + j, 1) for j in range(2 * n)) == 1
        for c in (2, 3, 4, 5):
            for xh, th in product(range(c), repeat=2):
                a = xh - th

                def tau(x, t, delta, b):
                    u = (x + t) % n
                    v = 2 * x - u
                    offset = a * strip(v + delta + n) + b if u == n - 1 else 0
                    return (a * cut(v, delta) + offset) % c

                b = (th - sum(tau(0, t, -1, 0) for t in range(n))) % c
                for x, t in product(range(n), repeat=2):
                    total = tau(x, t, 1, b) + tau(x + 1, t, -1, b)
                    total -= tau(x, t, -1, b) + tau(x, t + 1, 1, b)
                    assert total % c == 0
                for k in range(n):
                    assert sum(tau(k, t, -1, b) for t in range(n)) % c == th
                    assert sum(tau(x, k, 1, b) for x in range(n)) % c == xh
                count += 1
    print(f"T86  diagonal seams and independent xh/th periods={count}")


def max_matching(weights, mask):
    @lru_cache(maxsize=None)
    def solve(i, occupied):
        if i == len(weights):
            return 0
        best = solve(i + 1, occupied)
        for j, allowed in enumerate(mask[i]):
            if allowed and not ((occupied >> j) & 1):
                best = max(best, weights[i] + solve(i + 1, occupied | (1 << j)))
        return best

    return solve(0, 0)


def test_matching():
    count = 0
    for r in (2, 3, 5):
        for code in range(1 << 9):
            matrix = integer_matrix(3)
            w = [RNG.randrange(1, 6) for _ in range(3)]
            mask = [[(code >> (i * 3 + j)) & 1 for j in range(3)] for i in range(3)]
            weighted = sum(w[i] ** (r - 1) * matrix[i][j] ** 2
                           for i, j in product(range(3), repeat=2) if mask[i][j])
            matched = max_matching([x ** r for x in w], mask)
            schatten = trace(mpower(gram(matrix), r))
            assert weighted ** r <= matched ** (r - 1) * schatten
            count += 1
    # The partial monomial matrix reaches equality.
    for r in (2, 3, 5):
        w = [2, 4, 7, 8]
        matched = sum(x ** (2 * r) for x in w)
        matrix = [[v * int(j == 3 - i) for j in range(4)] for i, v in enumerate(w)]
        assert trace(mpower(gram(matrix), r)) == matched
        assert sum(x ** (2 * r - 2) * x * x for x in w) == matched
    greedy_count = 0
    for _ in range(800):
        n = RNG.randrange(1, 9)
        energies = sorted(RNG.choices(range(18), k=n))
        weights = [2 ** (20 - e) for e in energies]
        lo = RNG.randrange(-6, 6)
        hi = RNG.randrange(lo + 1, 12)
        mask = [[lo < y - x < hi for y in energies] for x in energies]
        chosen = set()
        matched = 0
        for i in range(n):
            j = next((j for j in range(n) if mask[i][j] and j not in chosen), None)
            if j is not None:
                matched += weights[i]
                chosen.add(j)
        assert matched == max_matching(weights, mask)
        greedy_count += 1
    print(f"T75 T77  3x3 masks with powers={count} greedy vs optimum={greedy_count}")


def test_prediction():
    count = 0
    strict = 0
    for size in range(1, 8):
        for _ in range(35):
            modes = sorted(RNG.choices(range(5), k=size))
            confluent = [(k, modes[:j].count(k)) for j, k in enumerate(modes)]
            nodes = sorted(RNG.sample(range(24), k=size + 1))
            x, ys = nodes[0], nodes[1:]

            def row(y):
                return [(y ** j) << (k * y) for k, j in confluent]

            matrix = [row(y) for y in ys]
            full = det(matrix)
            assert full > 0
            for j, y in enumerate(ys):
                replaced = matrix[:]
                replaced[j] = row(x)
                lhs = abs(Q(det(replaced), full))
                rhs = Q(1, 1 << (modes[0] * (y - x)))
                rhs *= prod(Q(z - x, abs(z - y)) for z in ys if z != y)
                assert 0 < lhs <= rhs
                if modes[0] == modes[-1]:
                    assert lhs == rhs
                strict += int(lhs < rhs)
                count += 1
    # Two distinct roots with arbitrary multiplicity have thermal rank exactly two.
    examples = 0
    for a, b in ((1, 11), (2, 5), (8, 9)):
        for n1, n2 in ((1, 1), (4, 7), (112, 3)):
            def z(t):
                return n1 * a ** t + n2 * b ** t

            t0, t1, target = 2, 5, 11
            rows = [t0, t1, target]
            matrix = [[z(x + y) for y in rows] for x in rows]
            assert det(matrix) == 0
            assert z(2 * t0) * z(2 * t1) > z(t0 + t1) ** 2
            assert z(2 * t1) * z(2 * target) > z(t1 + target) ** 2
            examples += 1
    print(f"T97 T99  exact determinant ratios={count} strict={strict} two-root Grams={examples}")


def test_fourier():
    pairs = list(itertools.combinations(range(4), 2))
    count = 0
    star_count = 0
    for c in (2, 3, 4):
        triples = list(product(range(c), repeat=3))
        raw = list(product(range(c), repeat=6))
        table = {w: 1 + 5 * (not any(w)) + 2 ** w.count(0) +
                 (3 ** sum(x % 2 == 0 for x in w) if c == 4 else 0)
                 for w in raw}

        def face(w, i, j):
            return (w[pairs.index((min(i, j), max(i, j)))] * (1 if i < j else -1)) % c

        def electric(w, axis):
            return tuple(face(w, axis, k) for k in range(4) if k != axis)

        def magnetic(w, axis):
            return tuple(face(w, i, j) for i, j in pairs if i != axis != j)

        def pair(e, chi):
            return sum(a * b for a, b in zip(e, chi)) % c

        def evaluate(buckets):
            if c == 2:
                return buckets[0] - buckets[1]
            if c == 3:
                assert buckets[1] == buckets[2]
                return buckets[0] - buckets[1]
            assert buckets[1] == buckets[3]
            return buckets[0] - buckets[2]

        data = {(axis, w): (electric(w, axis), magnetic(w, axis))
                for axis in range(4) for w in raw}
        zero = (0, 0, 0)
        for a in range(4):
            values = {}
            by_m = {m: [] for m in triples}
            for w in raw:
                e, m = data[a, w]
                by_m[m].append((e, table[w]))
            for m, chi in product(triples, repeat=2):
                buckets = [0] * c
                for e, value in by_m[m]:
                    buckets[pair(e, chi)] += value
                values[m, chi] = evaluate(buckets)
            assert all(0 <= values[m, chi] <= values[m, zero] <= values[zero, zero]
                       for m, chi in values)
            for g in range(1, c + 1):
                if c % g:
                    continue
                trivial = sum(value for w, value in table.items()
                              if all(x % g == 0 for x in w))
                recovered = sum(v for (m, chi), v in values.items()
                                if all(x % g == 0 for x in m)
                                and all(x % (c // g) == 0 for x in chi))
                assert recovered == g ** 3 * trivial
                assert values[zero, zero] <= recovered <= c ** 3 * values[zero, zero]
                count += 1
            b = (a + 1) % 4
            axes = [k for k in range(4) if k != a]
            axes_b = [k for k in range(4) if k != b]
            for chi in triples:
                chib = tuple(-chi[axes.index(b)] if k == a else 0 for k in axes_b)
                for w in raw:
                    e, m = data[a, w]
                    eb, mb = data[b, w]
                    sign = sum(chi[axes.index(k)] * face(w, a, k)
                               for k in axes if k != b)
                    assert (pair(e, chi) - pair(eb, chib) - sign) % c == 0
                    star_count += 1
    print(f"T63 T67  Fourier normalizations={count} oriented terms={star_count}")


def quadratic(u, matrix, v):
    return sum(a * x * b for a, row in zip(u, matrix) for x, b in zip(row, v))


def test_coherent_effect():
    count = 0
    noncommuting = 0
    for _ in range(135):
        dim = RNG.randrange(2, 5)
        transfer = gram(integer_matrix(dim, 0, 3))
        b = 4
        p = RNG.choice((2, 4, 6, 8))
        n = b * p + RNG.choice((0, 4, 8))
        u = [RNG.randrange(-3, 4) for _ in range(dim)]
        v = [RNG.randrange(-3, 4) for _ in range(dim)]
        u[0] = 1
        norm2 = sum(x * x for x in u + v)
        power = mpower(transfer, n)
        z = trace(power)
        weight = quadratic(u, power, u) + quadratic(v, power, v)
        assert 0 <= weight <= norm2 * z
        effect = [[x * a + y * b0 for a, b0 in zip(u, v)] for x, y in zip(u, v)]
        if multiply(transfer, effect) != multiply(effect, transfer):
            noncommuting += 1
        step = [[x * RNG.randrange(2) for x in row] for row in transfer]
        inserted = multiply(step, mpower(transfer, b - 1))
        left = mpower(transfer, (n - b) // 2)
        middle = multiply(multiply(left, inserted), left)
        real = quadratic(u, middle, u) + quadratic(v, middle, v)
        imag = quadratic(u, middle, v) - quadratic(v, middle, u)
        rhs = norm2 * z * weight ** (p - 1)
        assert (real * real + imag * imag) ** (p // 2) <= rhs
        assert ((weight - real) ** 2 + imag ** 2) ** (p // 2) <= rhs
        for sign in (-1, 1):
            lhs = ((2 * weight + sign * imag) ** 2 + real ** 2) ** (p // 2)
            assert lhs <= 5 ** (p // 2) * rhs
        assert p * real >= -norm2 * z
        assert p * imag ** 2 <= 4 * (norm2 * z) ** 2
        count += 1
    print(f"T106 T107  complex rank-one effects={count} real part noncommuting={noncommuting}")


def test_balance_and_rank():
    count = 0
    for _ in range(150):
        a, b = (gram(integer_matrix(2)) for _ in range(2))
        rho, total = mpower(a, 2), mpower(b, 2)
        diff = combine(rho, total, -1)
        norm1sq = hs(diff) + 2 * abs(det(diff))
        assert hs(combine(a, b, -1)) ** 2 <= norm1sq
        effects = [[[2, 0], [0, 0]], [[0, 0], [0, 2]],
                   [[1, 1], [1, 1]], [[1, -1], [-1, 1]]]
        parts = [multiply(multiply(a, x), a) for x in effects]
        restored = [[sum(row) for row in zip(*(mat[i] for mat in parts))] for i in range(2)]
        assert restored == [[4 * v for v in row] for row in rho]
        count += 1
    for r in range(1, 8):
        matrix = integer_matrix(r)
        weights = gram(integer_matrix(r))
        moments = [trace(multiply(weights, mpower(matrix, k))) for k in range(2 * r + 1)]
        hankel = [[moments[i + j] for j in range(r + 1)] for i in range(r + 1)]
        assert det(hankel) == 0
        h = [[sum(x ** (i + j) for x in range(1, r + 2))
              for j in range(r + 1)] for i in range(r + 1)]
        assert det(h) == prod((j - i) ** 2 for i, j in itertools.combinations(range(r + 1), 2))
    print(f"T118 T125  positive rebalancing={count} finite Hankel ranks=1..7")


def cubic_apply(g, point):
    perm, signs = g
    return tuple(e * point[i] for i, e in zip(perm, signs))


def cubic_characters(g):
    perm, signs = g
    orientation = prod(signs) * (-1) ** sum(i > j for i, j in itertools.combinations(perm, 2))
    diagonal = [(1, x, y) for x, y in product((-1, 1), repeat=2)]
    images = []
    for vector in diagonal:
        v = cubic_apply(g, vector)
        images.append(diagonal.index(tuple(v[0] * z for z in v)))
    signature = (-1) ** sum(i > j for i, j in itertools.combinations(images, 2))
    fixes = sum(i == j for i, j in enumerate(images))
    pairs = [frozenset((frozenset({0, i}), frozenset({1, 2, 3} - {i})))
             for i in range(1, 4)]
    fixes_pairs = sum(frozenset(frozenset(images[j] for j in p) for p in x) == x
                      for x in pairs)
    base = [1, signature, fixes_pairs - 1, fixes - 1, signature * (fixes - 1)]
    return base + [orientation * x for x in base]


def test_cubic():
    group = [(p, signs) for p in itertools.permutations(range(3))
             for signs in product((-1, 1), repeat=3)]
    order = len(group)
    vec = (1, 2, 3)
    indices = {cubic_apply(g, vec): i for i, g in enumerate(group)}
    assert len(indices) == order == 48
    assert len({cubic_apply(g, (0, 0, 1)) for g in group}) == 6
    identity = indices[vec]
    mul = [[indices[cubic_apply(g, cubic_apply(h, vec))] for h in group] for g in group]
    chars = transpose([cubic_characters(g) for g in group])
    assert gram(chars) == [[48 * x for x in row] for row in unit(10)]
    assert sum(c[identity] ** 2 for c in chars) == 48
    for c in chars:
        conv = [0] * order
        for i, j in product(range(order), repeat=2):
            conv[mul[i][j]] += c[i] * c[j]
        assert [val * c[identity] for val in conv] == [48 * x for x in c]
    # Check the vertex gauge between the two orders of magnetic translation.
    nx = 4
    vertices = list(product(range(nx), repeat=3))

    def step(u, i, s):
        return tuple((a + s * int(k == i)) % nx for k, a in enumerate(u))

    def strip(u, i, k):
        return int(i != k and u[i] == 1 and u[k] == 0)

    count = 0
    for i, j in PAIRS:
        def gauge(u):
            return int(u[i] == u[j] == 1)

        for u, k in product(vertices, range(3)):
            left = strip(u, i, k) + strip(step(u, i, -1), j, k)
            right = strip(u, j, k) + strip(step(u, j, -1), i, k)
            assert (left - right - gauge(step(u, k, 1)) + gauge(u)) % 2 == 0
            count += 1
    print(f"T113 T114  cubic orbit={order} irreducible characters={len(chars)} gauge edges={count}")


def test_two_cuts():
    """Use rational eighth roots to check the convexity and zero-weight steps."""
    cases = 0
    for _ in range(55):
        q = [Q(0), Q(1), Q(1, 2), Q(1, 2), Q(RNG.randrange(1, 5), 5)]
        original = integer_matrix(len(q))
        for mode in range(4):
            mat = [[z if (mode == 0 or q[i] == q[j] or
                           (mode == 1 and q[i] == 0) or (mode == 2 and q[j] == 0))
                    else 0 for j, z in enumerate(row)] for i, row in enumerate(original)]
            flags = []
            for a in (mat, transpose(mat)):
                triples = [(q[i], q[j], z * z) for i, row in enumerate(a)
                           for j, z in enumerate(row)]

                def val(k):
                    return sum(x ** (8 - k) * y ** k * w for x, y, w in triples)

                diff = val(1) + val(3) - 2 * val(2)
                assert diff == sum(x ** 5 * y * (x - y) ** 2 * w for x, y, w in triples)
                assert diff >= 0
                if diff == 0:
                    assert val(0) - val(1) == sum(x ** 8 * w for x, y, w in triples if y == 0)
                flags.append(diff == 0 and val(0) == val(1))
            assert all(flags) == all(q[i] == q[j] or z == 0 for i, row in enumerate(mat)
                                      for j, z in enumerate(row))
            cases += 1
    print(f"T127 T129  two-cut matrices={cases} zero-weight directions included")


def test_double_fourier():
    """No symmetry in the input tensor. Keep both real and imaginary components."""
    cases = 0
    for c in (2, 3, 4, 5):
        triples = list(product(range(c), repeat=3))
        new = {}
        for mu, e in product(triples, repeat=2):
            val = RNG.randrange(-30, 31)
            new[mu, e] = val
        original = {(m, e): new[(m[0], e[2], (-e[1]) % c), (e[0], m[2], (-m[1]) % c)]
                    for m, e in product(triples, repeat=2)}

        def coeffs(values, mu, chi):
            buckets = [0] * c
            for e in triples:
                h = -sum(x * y for x, y in zip(e, chi)) % c
                buckets[h] += values[mu, e]
            return buckets

        def reduce_cyclotomic(vec):
            if c == 4:
                return [vec[0] - vec[2], vec[1] - vec[3]]
            return [a - vec[-1] for a in vec[:-1]]

        @lru_cache(None)
        def other(mu, chi):
            return coeffs(new, mu, chi)

        for _ in range(60):
            mu, chi = RNG.choice(triples), RNG.choice(triples)
            lhs = [c ** 2 * b for b in coeffs(original, mu, chi)]
            rhs = [0] * c
            for u, s, v, t in product(range(c), repeat=4):
                shift = (chi[1] * v - t * mu[1] - chi[2] * u + s * mu[2]) % c
                for i, b in enumerate(other((mu[0], u, v), (chi[0], s, t))):
                    rhs[(i + shift) % c] += b
            assert reduce_cyclotomic(lhs) == reduce_cyclotomic(rhs)
            cases += 1
    print(f"(57) T150  signed tensor identities={cases} moduli=2,3,4,5")


def test_width_growth():
    count = 0
    for d in range(1, 9):
        for h in range(1, 19):
            # The old interval is [1/2,1], the new point belongs to [1,4].
            target = 1 + Q(h, 6)
            n = ceil(2 * d * (target - Q(1, 2)))
            step = (target - Q(1, 2)) / n
            assert d <= n <= 7 * d
            assert Q(1, 2) + (d - 1) * step <= 1
            assert Q(1, 2) + n * step == target
            roots = [Q(RNG.randrange(0, 9), 8) for _ in range(d)]
            weights = [RNG.randrange(-20, 21) for _ in range(d)]
            poly = [Q(1)]
            for r in roots:
                poly = [x - r * y for x, y in zip(poly + [0], [0] + poly)]
            seq = [sum(r ** j * b for r, b in zip(roots, weights)) for j in range(n + 1)]
            assert all(sum(seq[j - i] * a for i, a in enumerate(poly)) == 0
                       for j in range(d, n + 1))
            assert abs(seq[-1]) <= d * 2 ** d * (1 + n) ** (d - 1) * max(map(abs, seq[:d]))
            count += 1
    levels = 0
    for base in (16, 59, 327):
        for L in (Q(16, base), Q(1), Q(43, 2)):
            first, second = 0, 0
            for j in range(30):
                X = base * 2 ** j
                U = L * X ** 2
                assert 2 * X <= U // 2 and 4 * U <= 8 * (U / 2)
                assert (U / 2) / (4 * X ** 2) == L / 8
                x = X * Q(5, 3)
                assert L * x ** 2 / 4 <= U
                t = x * 2 ** (j + 1)
                width = L * t * x / 8
                assert t <= width / 2
                assert (width / 2) / (t * x) == L / 16
                first += Q(1, 4 * X ** 2)
                second += Q(1, base ** 2 * 2 ** (j + 1))
                levels += 1
            assert first <= Q(1, 3 * base ** 2)
            assert second <= Q(1, base ** 2)
    print(f"T142 T145 T148 T155  extrapolations={count} dyadic levels={levels}")


def verify_source_files(root):
    count = 0
    upstream = root / "SOURCES.sha256"
    manifest = None
    if upstream.is_file():
        records = upstream.read_text(encoding="utf-8").splitlines()
        manifest = {path.removeprefix("./"): digest
                    for digest, path in (row.split(None, 1) for row in records if row.strip())}
    for row in (HERE / "sources.sha256").read_text(encoding="utf-8").splitlines():
        digest, rel = row.split("  ", 1)
        assert rel.startswith("YM/") and ".." not in Path(rel).parts
        actual = hashlib.sha256((root / rel).read_bytes()).hexdigest()
        assert actual == digest, rel
        if manifest is not None:
            assert manifest[rel] == digest, rel
        count += 1
    assert count == 30
    print(f"October 3456e5e7 verified source files={count}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--october", type=Path, help="另核十月源码根目录中列明的文件")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("需要启用 Python assert。")
    for test in (test_tangent_and_bands, test_spectral_order, test_four_arms,
                 test_finite_group, test_label_actions, test_cochains, test_diagonal_seam,
                 test_matching, test_prediction, test_fourier, test_coherent_effect,
                 test_balance_and_rank, test_cubic, test_two_cuts, test_double_fourier,
                 test_width_growth):
        test()
    if args.october is not None:
        verify_source_files(args.october)
    print("OK  finite exact checks only")


if __name__ == "__main__":
    main()
