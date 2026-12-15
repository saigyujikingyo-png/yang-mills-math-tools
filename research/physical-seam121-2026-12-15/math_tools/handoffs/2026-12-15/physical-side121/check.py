"""Finite probability and heat-kernel checks for physical-side121. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import cos, exp, fsum, isclose, log, pi, prod, sin, sinh, sqrt
from random import Random


def same(x, y, tol=3e-10):
    assert isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


def le(x, y, tol=3e-10):
    assert x <= y + tol * (1 + abs(y)), (x, y)


def hsq(p, q):
    return fsum((sqrt(p.get(a, 0)) - sqrt(q.get(a, 0))) ** 2
                for a in p.keys() | q.keys())


class Law:
    """Only the entropy computations use floats. All marginals share one sample table."""

    def __init__(self, probs):
        total = sum(probs.values())
        self.p = {x: v / total for x, v in probs.items() if v}
        self.cache = {}
        self.hcache = {}

    def marginal(self, coords):
        if coords not in self.cache:
            tab = defaultdict(float)
            for row, weight in self.p.items():
                tab[tuple(row[i] for i in coords)] += weight
            self.cache[coords] = dict(tab)
        return self.cache[coords]

    def entropy(self, coords):
        ix = tuple(sorted(set(coords)))
        if ix not in self.hcache:
            self.hcache[ix] = -fsum(p * log(p) for p in self.marginal(ix).values())
        return self.hcache[ix]

    def mi(self, x, y, given=()):
        h = self.entropy
        value = h(x + given) + h(y + given) - h(x + y + given) - h(given)
        le(0, value)
        return value

    def tc(self, blocks, given=()):
        before = ()
        result = 0
        for block in blocks:
            result += self.mi(block, before, given)
            before += block
        return result

    def conditional(self, targets, given):
        p = self.marginal(given)
        ans = {a: {} for a in p}
        for row, mass in self.marginal(given + targets).items():
            key, value = row[:len(given)], row[len(given):]
            ans[key][value] = mass / p[key]
        return ans


def prob_checks():
    """H3–H11 on full-support, row-exchangeable tables, with all error terms retained."""
    rng = Random(121001)
    cases = atoms = 0
    for n in (2, 3):
        a = tuple(range(2, 2 + n))
        b = tuple(range(2 + n, 2 + 2 * n))
        U, V = (0,), (1,)
        C, D = U + (2 + 2 * n,), V + (3 + 2 * n,)
        A, B = [(i,) for i in a], [(i,) for i in b]
        Y = [x + y for x, y in zip(A, B)]
        ur, us = (4 + 2 * n,), (5 + 2 * n,)
        for _ in range(7):
            heat = {i: rng.randint(1, 31) for i in product(range(2), range(2), range(3))}
            side = {i: rng.randint(1, 19)
                    for i in product(range(2), range(2), range(2), range(2), range(2))}
            weights = {}
            for x in product(range(2), repeat=2 * n + 4):
                u, v = x[:2]
                pair_sums = [x[i] + x[j] for i, j in zip(a, b)]
                weights[x] = (prod(heat[u, v, j] for j in pair_sums)
                              * side[u, v, x[-2], x[-1], sum(pair_sums) % 2])
            p = Law(weights)
            I = p.mi
            tc = p.tc(Y, U)
            left = sum(I(x, y, U) for x, y in zip(A, B))
            same(left, I(a, b, U) + p.tc(A, U) + p.tc(B, U) - tc)
            le(p.tc(A, U), tc)
            le(p.tc(B, U), tc)
            same(sum(I(V, y, U) for y in Y), I(V, a + b, U) + tc - p.tc(Y, U + V))
            Jr = I(U, a, V) + I(V, a, U)
            Js = I(U, b, V) + I(V, b, U)
            Jrs = I(U, a + b, V) + I(V, a + b, U)
            same(Jr, Js)
            Ks = []
            for r, s in ((a, b), (b, a)):
                K = I(V, r, U) + I(U, r, s + V)
                Ks.append(K)
                le(I(r, s, U), I(r, s, V) + K - I(U, r, V))
                le(K, Jrs)
                le(K, I(D, r, C) + I(C, r, s + D)
                   + I(C, a + b, U) + I(D, a + b, V))
                for z in (r, r + s):
                    le(I(U, z, V) + I(V, z, U),
                       I(C, z, D) + I(D, z, C) + I(C, z, U) + I(D, z, V))
            le(left, min(Ks) + 2 * tc + I(a, b, V))
            le(Jrs, 2 * p.entropy(U + V) - p.entropy(U) - p.entropy(V))
            le(abs(I(A[0], B[0], U) - I(A[0], B[0], C)), I(C, Y[0], U))
            le(n * I(V, A[0], U), I(V, a, U) + p.tc(A, U))
            le(n * I(V, Y[0], U), I(V, a + b, U) + tc)

            rng_u = p.conditional(U, a + V)
            rng_v = p.conditional(U, b + V)
            twins = {}
            for x, prob in p.p.items():
                first = rng_u[tuple(x[i] for i in a + V)]
                second = rng_v[tuple(x[i] for i in b + V)]
                for u1, p1 in first.items():
                    for u2, p2 in second.items():
                        twins[x + u1 + u2] = prob * p1 * p2
            w = Law(twins)
            atoms += len(w.p)
            cases += 1
            le(w.mi(ur, a, U), Jr)
            le(w.mi(us, b, U), Js)
            same(w.mi(ur, U, a + V), 0)
            same(w.mi(us, U, b + V), 0)
            le(w.mi(ur, us, V), I(a, b, V))
            mu, nu = p.conditional(A[0], U), p.conditional(A[0], V)
            posterior = p.conditional(U, V)
            average = {}
            for v in posterior:
                average[v] = {x: fsum(posterior[v][u] * mu[u][x] for u in mu)
                              for x in nu[v]}
            dist = lambda x, y: fsum(prob * hsq(mu[(i,)], mu[(j,)])
                                      for (i, j), prob in w.marginal(x + y).items())
            cost_a, cost_b = dist(U, ur), dist(U, us)
            le(cost_a, 4 * w.mi(ur, A[0], U))
            le(cost_b, 4 * w.mi(us, B[0], U))
            le(n * cost_a, 4 * (Jr + tc))
            le(n * cost_b, 4 * (Js + tc))
            le(dist(ur, us), 2 * (cost_a + cost_b))
            product_cost = fsum(pv * p1 * p2 * hsq(mu[u1], mu[u2])
                                for v, pv in p.marginal(V).items()
                                for u1, p1 in posterior[v].items()
                                for u2, p2 in posterior[v].items())
            le(product_cost, 2 * dist(ur, us) + 4 * w.mi(ur, us, V))
            mixed_cost = fsum(prob * hsq(mu[(u,)], average[(v,)])
                              for (u, v), prob in p.marginal(U + V).items())
            le(mixed_cost, product_cost)
            change = fsum(prob * hsq(average[v], nu[v])
                          for v, prob in p.marginal(V).items())
            le(change, I(V, A[0], U))
            prediction = fsum(prob * hsq(mu[(u,)], nu[(v,)])
                              for (u, v), prob in p.marginal(U + V).items())
            le(prediction, 2 * mixed_cost + 2 * change)
    return cases, atoms


def likelihood_checks():
    cases = rows = 0
    for m, n, t in product((3, 4), (2, 4, 6), (Q(1, 4), Q(4, 5))):
        def p(i, x):
            return (1 - t) / m + t * (x == i)

        h2 = hsq({x: p(0, x) for x in range(m)}, {x: p(1, x) for x in range(m)})
        correct = 0
        for word in product(range(m), repeat=n):
            counts = Counter(word)
            correct += max(p(i, i) ** counts[i] * p(i, (i + 1) % m) ** (n - counts[i])
                           for i in range(m)) / m
            rows += 1
        le(1 - correct, (m - 1) * (1 - h2 / 2) ** n)
        le((1 - h2 / 2) ** n, exp(-n * h2 / 2))
        cases += 1
    return cases, rows


def heat_bridge_checks():
    """Use W_t=I+((17/16)^t-1)Pi on m points. Fractional arithmetic through gluing."""
    cases = paths = 0
    for m in (3, 5, 9):
        @lru_cache(None)
        def heat(length, x, y):
            return int(x == y) + (Q(17, 16) ** length - 1) / m

        @lru_cache(None)
        def stack(period):
            weights = {(c, a, b): heat(1, a, b) * heat(4, b, c) * heat(period - 5, c, a)
                       for a, b, c in product(range(m), repeat=3)}
            total = sum(weights.values())
            assert total == m - 1 + Q(17, 16) ** period
            return {x: val / total for x, val in weights.items()}

        def condprod(p):
            pc = Counter()
            ca, cb = Counter(), Counter()
            for (c, a, b), prob in p.items():
                pc[c] += prob
                ca[c, a] += prob
                cb[c, b] += prob
            return {(c, a, b): ca[c, a] * cb[c, b] / pc[c] for c, a, b in p}

        for period in (24, 48, 72, 96):
            total = Q(17, 16) ** 16 + m - 1
            raw = fsum((sqrt(heat(11, c, a)) - sqrt(heat(period - 5, c, a))) ** 2
                       * heat(5, c, a) for a, c in product(range(m), repeat=2))
            hs = lambda s, t: sqrt(fsum((heat(s, x, y) - heat(t, x, y)) ** 2
                                        for x, y in product(range(m), repeat=2)))
            change = hs(11, period - 5)
            le(raw, change ** 2 + change * hs(5, period - 5))
            p, q = stack(16), stack(period)
            mp, mq = condprod(p), condprod(q)
            le(hsq(p, q), 4 * raw / total)
            le(hsq(mp, mq), 2 * hsq(p, q))
            le(hsq(p, mp), 3 * (hsq(q, mq) + 3 * hsq(p, q)))
            cases += 1
            paths += len(p) + len(q)
    return cases, paths


def signed_rank(rows):
    """Exact row reduction on a short table of signed measures."""
    basis = []
    for values in rows:
        v = list(values)
        for k, b in basis:
            factor = v[k]
            v = [x - factor * y for x, y in zip(v, b)]
        pivot = next((i for i, x in enumerate(v) if x), None)
        if pivot is not None:
            basis.append((pivot, [x / v[pivot] for x in v]))
    return len(basis)


def adaptive_checks():
    """Exact four-sample comparison with a separate auxiliary distribution in Q."""
    rng = Random(121017)
    alphabet = list(product(range(2), range(3)))
    cells = range(len(alphabet))
    pairs = list(product(cells, repeat=2))
    masks = list(product(range(2), repeat=len(alphabet)))
    m, sides = 5, range(3)

    def normal(weights):
        total = sum(weights)
        return [Q(x, total) for x in weights]

    def product_law(p):
        rows = [sum(p[3 * i:3 * i + 3]) for i in range(2)]
        cols = [sum(p[b::3]) for b in range(3)]
        return [rows[i] * cols[j] for i, j in alphabet]

    def dot(p, f):
        return sum(x * y for x, y in zip(p, f))

    def cross(f, x, y):
        a, b = alphabet[x]
        ap, bp = alphabet[y]
        return Q(f[x] + f[y] - f[3 * a + bp] - f[3 * ap + b], 2)

    cases = records = 0
    for _ in range(5):
        pri = normal([rng.randint(2, 11) for _ in range(m)])
        mu = [normal([rng.randint(1, 8) for _ in cells]) for _ in range(m)]
        nu = [product_law(p) for p in mu]
        w = [normal([rng.randint(1, 9) for _ in sides]) for _ in range(m)]
        z = [normal([rng.randint(1, 9) for _ in sides]) for _ in range(m)]
        diff = [[p - q for p, q in zip(row, base)] for row, base in zip(mu, nu)]
        rank = signed_rank(diff)
        assert rank == 2
        ds = [sum(map(abs, row)) / 2 for row in diff]
        prior_loss = dot(pri, [d ** 2 for d in ds])
        tensor = [[p[x] * p[y] for x, y in pairs] for p in mu]
        null = [[p[x] * p[y] for x, y in pairs] for p in nu]
        delta2 = Q()
        total_m = Q()
        total_a = 0
        total_guess = Q()
        total_radius = Q()
        total_test = Q()
        s = sorted(ds)[m // 2]
        assert s > 0
        bad = [i for i, d in enumerate(ds) if d >= s]
        for y in sides:
            weights = [pri[i] * w[i][y] for i in range(m)]
            qweights = [pri[i] * z[i][y] for i in range(m)]
            mass = sum(weights)
            values = [[dot(row, mask) for row in diff] for mask in masks]
            gains = [dot(weights, [v ** 2 for v in val]) for val in values]
            opt = max(range(len(masks)), key=lambda i: gains[i])
            expected = gains[opt]
            total_m += expected
            T = [cross(masks[opt], x, z0) for x, z0 in pairs]
            F = [[Q(mask[i], 2) for i in cells]
                 for mask in (masks[opt], masks[(opt + y + 1) % len(masks)])]
            TF = [[cross(f, x, z0) for x, z0 in pairs] for f in F]
            sv = sum(dot(weights, [dot(d, f) ** 2 for d in diff]) for f in F)
            full, full0, vec, vec0 = Q(), Q(), Q(), Q()
            for i, j in product(range(len(pairs)), repeat=2):
                p = sum(weight * t[i] * t[j] for weight, t in zip(weights, tensor))
                q = sum(weight * t[i] * t[j] for weight, t in zip(qweights, null))
                dif = abs(p - q)
                delta2 += dif
                full += p * T[i] * T[j]
                full0 += q * T[i] * T[j]
                yv = sum(t[i] * t[j] for t in TF)
                vec += p * yv
                vec0 += q * yv
                records += 1
            assert full == expected and full0 == 0
            assert vec == sv and vec0 == 0
            total_test += vec
            assert dot(weights, [d ** 2 for d in ds]) <= rank * expected
            guess = max(weights[j] for j in bad)
            total_guess += guess
            assert s * s * guess <= expected
            radius = max(sum(weights[i] for i in range(m)
                             if sum(abs(a - b) for a, b in zip(mu[i], mu[j])) <= s / 3)
                         for j in bad)
            total_radius += radius
            assert radius * s * s <= 4 * expected
            # One-dimensional choice in H19, not the exact rank-two subspace.
            unit = [sqrt(weights[i] / expected) * values[opt][i] for i in range(m)]
            same(dot(unit, unit), 1)
            residual = [0.0] * m
            for val in values:
                g = [sqrt(weights[i]) * val[i] for i in range(m)]
                size = dot(unit, g)
                residual = [max(r, abs(v - size * u)) for r, v, u in zip(residual, g, unit)]
            total_a += dot(residual, residual)
            assert mass > 0
        assert total_test <= delta2 and total_m <= delta2
        assert prior_loss <= rank * delta2
        le(sqrt(prior_loss), sqrt(total_m) + sqrt(total_a))
        assert s ** 2 * total_guess <= delta2
        assert s ** 2 * total_radius <= 4 * delta2
        cases += 1
    return cases, records


def character_checks():
    """Enumerate the sufficient statistics a_i+b_i, including the hidden-character example."""
    cases, words, tensors = 0, 0, 0
    for k in (2, 3, 4, 5, 6):
        size = 1 << k
        m = size - 1
        chi = [[1 - 2 * ((j & x).bit_count() & 1) for x in range(size)]
               for j in range(1, size)]
        factors = [[2 + x for x in row] for row in chi]
        for i, j in product(range(m), repeat=2):
            cross = sum(x * y for x, y in zip(chi[i], chi[j]))
            assert cross == size * int(i == j)
            if i != j:
                assert sum(abs(x - y) for x, y in zip(factors[i], factors[j])) == size
        assert signed_rank([[Q(x) for x in v] for v in chi]) == m
        for q in range(min(3, k)):
            upper = 0
            for zs in product(range(size), repeat=q):
                best = max(prod(f[x] for x in zs) for f in factors)
                assert best == 3 ** q
                upper += best
                words += 1
            success = Q(upper, (2 * size) ** q * m)
            assert success == Q(3, 2) ** q / m
            cases += 1
            if k > 3:
                continue
            n = q + 4
            norm = m * (2 ** n)
            tv, sq = 0, 0
            for zs in product(range(size), repeat=n):
                height = sum(prod(f[x] for x in zs) for f in factors)
                tv += abs(height - norm)
                sq += height ** 2
                tensors += 1
            delta = Q(tv, 2 * size ** n * norm)
            assert Q(1, 16) * success <= 2 * delta
            assert Q(1, 2 * size) <= delta <= (Q(3, 2) ** n - 1) / size
            assert Q(sq, size ** n * norm ** 2) == 1 + (Q(5, 4) ** n - 1) / m
    return cases, words, tensors


def dot(x, y):
    return fsum(a * b for a, b in zip(x, y))


def multiply(a, b):
    right = list(zip(*b))
    return [[dot(x, y) for y in right] for x in a]


def difference(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def hs2(a):
    return fsum(dot(row, row) for row in a)


def trace(a):
    return fsum(row[i] for i, row in enumerate(a))


def grid_angles(q):
    return [q * q * sin(pi * j / q) ** 2 / pi ** 2 for j in range(q)]


def star_parameters(m):
    load = log(m) ** (4 / 3)
    gap = sqrt(load ** 2 + 6 * load + 1)
    high = 2 * load / (gap + load + 1)
    low = -(load + 1) - high
    return load, high, low


def star_core(m, t):
    load, high, low = star_parameters(m)
    # Symmetric two-by-two block on (B+C)/sqrt(2) and S.
    interp = (exp(high * t) - exp(low * t)) / (high - low)
    plus = exp(low * t) + (-1 - low) * interp
    ss = exp(low * t) + (-load - low) * interp
    bb = (plus + exp(-t)) / 2
    bc = (plus - exp(-t)) / 2
    return [[bb, sqrt(load) * interp, bc],
            [sqrt(load) * interp, ss, sqrt(load) * interp],
            [bc, sqrt(load) * interp, bb]]


def star_trace(m, q, t):
    load, high, low = star_parameters(m)
    sep = (m - 1) * (1 + exp(-(load + 1) * t))
    uniform = exp(-t) + exp(high * t) + exp(low * t)
    waves = fsum(exp(-w * t) for w in grid_angles(q)[1:])
    return sep + uniform + waves * ((m - 1) * exp(-load * t) + 1 + exp(-(load + 1) * t))


class Star:
    """The real heat kernel from the Fourier decomposition in Section 8."""

    def __init__(self, m, q):
        self.m, self.q = m, q
        self.load, self.high, self.low = star_parameters(m)
        self.omega = grid_angles(q)
        states = ([(0, j, 0) for j in range(m)]
                  + [(1, j, k) for j in range(m) for k in range(q)]
                  + [(2, 0, k) for k in range(q)])
        self.states = states
        self.n = len(states)
        self.idx = range(self.n)
        self.half = [states.index((a, j, (k + q // 2) % q if a else 0))
                     for a, j, k in states]

    @lru_cache(None)
    def kernel(self, t, invariant=False):
        q, m, load = self.q, self.m, self.load
        common = star_core(m, t)
        dims = (m, q * m, q)
        drift = exp(-(load + 1) * t)
        bb = (load + drift) / (load + 1)
        bs = sqrt(load) * (1 - drift) / (load + 1)
        ss = (1 + load * drift) / (load + 1)
        angular = [0] * q if invariant else [
            fsum(exp(-w * t) * cos(2 * pi * k * d / q)
                 for k, w in enumerate(self.omega) if k) / q for d in range(q)]
        ans = []
        for a, i, u in self.states:
            row = []
            for b, j, v in self.states:
                value = common[a][b] / sqrt(dims[a] * dims[b])
                same_color = (i == j) - 1 / m
                if a != 2 and b != 2:
                    value += same_color * ((bb, bs / sqrt(q)), (bs / sqrt(q), ss / q))[a][b]
                if a != 0 and b != 0:
                    if a == b == 1:
                        amp = same_color * exp(-load * t) + ss / m
                    elif a == b == 2:
                        amp = bb
                    else:
                        amp = bs / sqrt(m)
                    value += angular[(u - v) % q] * amp
                row.append(value)
            ans.append(row)
        return ans


def localization_checks(model):
    """H24–H31 without estimating any unspecified analytic constants."""
    k = model.kernel
    ix = model.idx
    X = trace(k(1)) ** 2 / trace(k(2))
    for t in (0.125, 0.5, 1, 2):
        assert min(min(row) for row in k(t)) > 0
        same(trace(k(t)), star_trace(model.m, model.q, t))
        same(hs2(difference(multiply(k(t), k(t)), k(2 * t))), 0)
        same(hs2(difference(multiply(k(t, True), k(t)), k(2 * t, True))), 0)
    g = 1.0
    delta = 1 / model.load
    a0 = model.high
    heat = [[exp(-a0 * delta) * val for val in row] for row in k(delta)]
    r = difference(k(g), k(g, True))
    h = [[z / X for z in row] for row in k(g, True)]
    z = [r[i][i] + h[i][i] for i in ix]
    gram = [[r[i][j] + h[i][j] for j in ix] for i in ix]
    doubled = [[gram[i][j] ** 2 / sqrt(z[i] * z[j]) for j in ix] for i in ix]
    interaction = [[r[i][j] * h[i][j] / sqrt(z[i] * z[j]) for j in ix] for i in ix]

    def energy(values):
        return trace(values) - fsum(dot(heat[i], values[i]) for i in ix)

    le(energy(doubled), 2 * energy(gram))
    le(energy(interaction), energy(doubled))
    same(trace(interaction), sum(r[i][i] * h[i][i] / z[i] for i in ix))
    low_rank = sum(a0 + wave <= model.load for wave in model.omega[1:])
    for weight in (0.01, 0.3, 3.0, 25.0):
        d = [weight * r[i][i] + h[i][i] for i in ix]
        mixed = [[weight * r[i][j] * h[i][j] / sqrt(d[i] * d[j])
                  for j in ix] for i in ix]
        le(energy(mixed), 2 * (weight * energy(r) + energy(h)))
        le(trace(mixed), low_rank * exp(g * a0) / X
           + energy(mixed) / (1 - exp(-delta * model.load)))
        light = [i for i in ix if weight * r[i][i] <= h[i][i]]
        le(weight * fsum(r[i][i] for i in light), 2 * trace(mixed))
        le(fsum(h[i][i] for i in ix if i not in light), 2 * trace(mixed))
    le(fsum(sqrt(r[i][i] * h[i][i]) for i in ix) ** 2, trace(interaction) * sum(z))
    # H28 via the positive-semidefinite compression of H H*.
    vectors = [[cos((l + 0.25) * i) for i in ix] for l in range(9)]
    for vec in vectors:
        le(sum(vec[i] * dot(interaction[i], vec) for i in ix),
           exp(g * a0) * dot(vec, vec) / X)
    for i, (kind, j, u) in enumerate(model.states):
        if kind:
            for v in ix:
                same(sum(interaction[l][v] for l, (a, c, _) in enumerate(model.states)
                         if a == kind and c == j), 0)
    # H29 on two slices at distance two.
    keep = [i for i in ix if r[i][i] <= h[i][i]]
    step = k(2)
    flip = model.half
    residual = difference(step, k(2, True))
    norm = trace(k(4))
    same(sum(y ** 2 for row in step for y in row), norm)
    loss = sum(abs(step[i][j] ** 2 - step[i][flip[j]] ** 2)
               for i in keep for j in keep) / (2 * norm)
    le(loss, 2 * exp(2 * a0) * fsum(residual[i][i] for i in keep) / norm)
    le(fsum(r[i][i] for i in keep), 2 * trace(interaction))
    omit = sum(k(4)[i][i] for i in ix if i not in keep) / norm
    le(omit, exp(3 * a0) * (trace(r) + 2 * X * trace(interaction)) / norm)
    # H30–H31: diagonal matching with both seams.
    diagonal = sum(sqrt(abs(step[i][i] ** 2 - step[i][flip[i]] ** 2) / norm)
                   for i in ix) ** 2
    nuclear = 4 * sum(sqrt(step[i][i] * residual[i][i]) for i in ix) ** 2 / norm
    le(diagonal, nuclear)
    return trace(interaction)


def guard_checks(model):
    """H32–H34 for a single interior observation and both pairs of same-label guards."""
    ix = model.idx
    k = model.kernel
    ns = difference(k(0.25), k(0.25, True))
    mid = k(0.5)
    mid_n = difference(mid, k(0.5, True))
    phi = model.half
    color = [i if kind != 2 else model.m for kind, i, _ in model.states]
    common = [[min(color[i], color[j]) for j in ix] for i in ix]
    all_shifts = [[model.states.index((a, j, (u + off) % model.q if a else 0))
                   for a, j, u in model.states] for off in range(model.q)]
    mass_by_count = {w: 0.0 for w in (2, 3, 5)}
    screened = 0
    guard_charge = 0
    observed = 0
    left = 0
    matched = 0
    same_label = [[0] * model.n for _ in ix]
    guard_square = 0
    for label in range(model.m + 1):
        def mask(x):
            return [[x[i][j] if common[i][j] == label else 0 for j in ix] for i in ix]

        g = mask(k(0.25))
        gn = mask(ns)
        direct = fsum((g[x][y] - g[x][perm[y]]) ** 2
                      for x in ix for y in ix for perm in all_shifts) / (2 * model.q)
        same(direct, hs2(gn))
        g2 = multiply(g, g)
        g2n = multiply(gn, gn)
        guard_charge += hs2(gn)
        same(hs2(difference(g2n, multiply(g, gn))), 0)
        same(hs2(difference(g2n, multiply(gn, g))), 0)
        le(sqrt(hs2(g2n)), hs2(gn))
        b = multiply(g2, mid)
        same_label = [[x + y for x, y in zip(row, extra)]
                      for row, extra in zip(same_label, multiply(b, list(zip(*b))))]
        total = 0
        for col in zip(*b):
            lvec = [dot(row, col) for row in mid]
            rvec = [dot(row, col) for row in mid_n]
            total += sqrt(dot(col, col) * dot(rvec, rvec))
            left += sqrt(dot(lvec, lvec) * dot(rvec, rvec))
            crossed = sum(lvec[i] * lvec[phi[i]] for i in ix)
            matched += sqrt(abs(dot(lvec, lvec) ** 2 - crossed ** 2) / trace(k(6)))
            observed += 1
        rhs = sqrt(hs2(g2) * hs2(multiply(g2, mid_n))) * exp(model.high)
        le(total, rhs)
        guard_square += rhs
        # H43–H46. Keep the same label across the four runs of guards.
        gpow, npow = g, gn
        for count in range(2, 6):
            gpow, npow = multiply(gpow, g), multiply(npow, gn)
            if count not in mass_by_count:
                continue
            le(hs2(npow), hs2(gn) ** count)
            whole = multiply(gpow, k(1))
            square = multiply(whole, whole)
            raw = trace(multiply(square, square))
            mass_by_count[count] += raw / trace(k(4 + count))
            current = multiply(gpow, mid)
            score = strength = 0
            for col in zip(*current):
                lvec = [dot(row, col) for row in mid]
                rvec = [dot(row, col) for row in mid_n]
                strength += sqrt(dot(lvec, lvec) * dot(rvec, rvec))
                crossed = fsum(lvec[i] * lvec[phi[i]] for i in ix)
                score += sqrt(abs(dot(lvec, lvec) ** 2 - crossed ** 2))
                screened += 1
            le(strength, sqrt(hs2(gpow)) * exp(2 * model.high) * hs2(gn) ** (count / 2))
            le(score ** 2, 4 * strength ** 2)
    same(guard_charge, hs2(ns))
    le(left, guard_square * exp(model.high / 2))
    le(matched ** 2, 4 * left ** 2 / trace(k(6)))
    t = multiply(same_label, k(1))
    mass = trace(multiply(t, t)) / trace(k(6))
    le(0, mass)
    le(mass, 1)
    for mass in mass_by_count.values():
        le(0, mass)
        le(mass, 1)
    return observed, screened


def sharp_checks():
    small = guarded = screened = 0
    for m, q in product((3, 5, 7), (4, 6)):
        model = Star(m, q)
        overlap = localization_checks(model)
        X = star_trace(m, q, 1) ** 2 / star_trace(m, q, 2)
        lo_a = exp(-1) / (m * q * (model.load + 1))
        lo_d = (1 - 1 / m) / (X * q * (model.load + 1))
        le(m * q * lo_a * lo_d / (lo_a + lo_d), overlap)
        records, extra = guard_checks(model)
        guarded += records
        screened += extra
        small += 1
    lowest = 1
    for power, q in product((6, 12, 30, 90), (8, 32, 128)):
        m = 10 ** power
        load, _, _ = star_parameters(m)
        z = star_core(m, 1)[0][2]
        assert z > 0
        same(star_trace(m, q, 1) / m, 1, tol=8e-6)
        omega = grid_angles(q)
        lower = exp(-1) * load / (load + 1)
        angle = fsum(2 * exp(-omega[k]) * (load + exp(-load - 1))
                     / ((load + 1) * q * sin(pi * k / q) ** 2)
                     for k in range(1, q, 2))
        le(2 * lower / (q * sin(pi / q) ** 2), angle)
        fixed = ((1 - 1 / m) * (load + exp(-load - 1)) / (load + 1)
                 + star_core(m, 1)[0][0] / m)
        scaled = m * z ** 2 * fixed * angle / (q * star_trace(m, q, 4))
        assert scaled > 0.04
        lowest = min(lowest, scaled)
    return small, guarded, screened, round(lowest, 6)


def response_checks():
    """H37–H39 for three individual angular shifts, including actual conditional twins."""
    models = records = 0
    for m, q in product((3, 5, 7), (4, 6)):
        model = Star(m, q)
        rows = model.idx
        n = model.n
        step, full = model.kernel(1), model.kernel(2)
        averaged = model.kernel(2, True)
        norm = trace(full)
        rank = trace(step) ** 2 / norm
        pri = [full[x][x] / norm for x in rows]
        cond = [[step[x][y] ** 2 / full[x][x] for y in rows] for x in rows]
        shift = [[model.states.index((a, j, (theta + k) % q if a else 0))
                  for a, j, theta in model.states] for k in range(q)]
        trials = (1, q // 2, q - 1)
        scores = []
        for x in rows:
            same(sum(cond[x]), 1)
            scores.append([])
            for k in range(q):
                moved = [cond[x][y] for y in shift[k]]
                score = fsum((sqrt(p) - sqrt(r)) ** 2 for p, r in zip(cond[x], moved))
                same(score, 2 - 2 * full[x][shift[k][x]] / full[x][x])
                scores[x].append(score)
            local = 1 - averaged[x][x] / full[x][x]
            same(sum(scores[x]) / q, 2 * local)
            le(max(scores[x]), 4 * local)
        profile = [sum(scores[x][k] for k in trials) for x in rows]
        mean, moment = dot(pri, profile), dot(pri, [val ** 2 for val in profile])
        alpha = {}
        for i in trials:
            alpha[i] = fsum(pri[x] * sqrt(cond[x][y] * cond[x][shift[i][y]])
                            for x, y in product(rows, repeat=2))
        same(mean, 2 * fsum(1 - val for val in alpha.values()))
        second = 0
        for i, j in product(trials, repeat=2):
            # Compute the two-draw affinity from the full three-variable law, not from h.
            beta = fsum(pri[x] * sqrt(cond[x][y] * cond[x][z] *
                                       cond[x][shift[i][y]] * cond[x][shift[j][z]])
                        for x, y, z in product(rows, repeat=3))
            records += n ** 3
            second += 4 * (1 - alpha[i] - alpha[j] + beta)
        same(moment, second)
        scores_sq = fsum(4 * (1 - alpha[i]) for i in trials)
        same(scores_sq, 2 * mean)
        # Direct split in H37 with g=A.
        bad = [x for x in rows if full[x][x] - averaged[x][x] > averaged[x][x] / rank]
        good = [x for x in rows if x not in bad]
        mass = fsum(pri[x] for x in bad)
        rare = fsum(pri[x] * profile[x] for x in bad)
        le(rare ** 2, mass * moment)
        le(dot(pri, [min(1, rank * max(s)) for s in scores]),
           mass + 4 * rank / norm * fsum(full[x][x] - averaged[x][x] for x in good))
        models += 1
    return models, records


def centered_checks():
    """H47–H49 with exact rank-one leading vectors and noncommuting report kernels."""
    rng = Random(121047)
    cases = decisions = 0
    for m, size, count in product((3, 5), (0.13, 0.21), (2, 4, 6)):
        ix = range(m)
        u = [rng.uniform(0.8, 1.2) for _ in ix]
        norm = sqrt(dot(u, u))
        u = [x / norm for x in u]
        leading = 0.993

        def power(k):
            return [[size ** k * (x == y) + (leading ** k - size ** k) * u[x] * u[y]
                     for y in ix] for x in ix]

        h = power(1)
        c = hs2(difference(multiply(h, h), h))
        same(c, trace(power(4)) - 2 * trace(power(3)) + trace(power(2)))
        assert 0.75 <= hs2(h) <= 1.25
        v = [rng.uniform(0.7, 1.3) for _ in ix]
        seam = [[(x == y) + v[x] * v[y] / dot(v, v) for y in ix] for x in ix]
        middle = [[(x == y) + 1 / m for y in ix] for x in ix]
        pk = power(count)
        rem = difference(pk, [[leading ** count * a * b for b in u] for a in u])
        le(sqrt(hs2(rem)), (4 * c) ** (count / 2))

        def reports(cut):
            def surround(f):
                return multiply(multiply(pk, f), pk)

            total = surround(middle)
            keys = [[rng.randrange(cut) for _ in ix] for _ in ix]
            words = []
            for z in range(cut):
                f = [[middle[i][j] * (keys[i][j] == z) for j in ix] for i in ix]
                b = dot(u, [dot(row, u) for row in f]) / dot(u, [dot(row, u) for row in middle])
                g = surround(f)
                centered = difference(g, [[b * val for val in row] for row in total])
                words.append((g, centered))
            scale = sum(sqrt(hs2(t)) for _, t in words)
            le(scale, 4 * sqrt(hs2(rem)) * (sqrt(hs2(pk)) + leading ** count))
            return words, total, scale

        words, a, norm_a = reports(4)
        other, b, norm_b = reports(5)

        def link(g, h):
            return trace(multiply(multiply(g, seam), multiply(h, seam)))

        mass = link(a, b)
        assert mass > 0
        total = 0
        for (g, cg), (h, ch) in product(words, other):
            value = link(g, h) / mass - link(g, b) * link(a, h) / mass ** 2
            centered = link(cg, ch) / mass - link(cg, b) * link(a, ch) / mass ** 2
            same(value, centered)
            total += abs(value)
            decisions += 1
        le(total, norm_a * norm_b * (4 / mass + 16 * sqrt(hs2(a) * hs2(b)) / mass ** 2))
        cases += 1
    return cases, decisions


def entropy_envelope_checks():
    cases = 0
    for n, m, strength in product((2, 8, 32), (4, 10), (0.02, 0.2, 0.49)):
        # A zero-margin perturbation dominated pointwise by strength times a product.
        x = [(-1) ** i for i in range(n)]
        y = [(-1) ** i for i in range(m)]
        p = { (i, j): (1 + strength * x[i] * y[j]) / (n * m)
              for i, j in product(range(n), range(m)) }
        law = Law(p)
        t = fsum(abs(value - 1 / (n * m)) for value in p.values()) / 2
        same(t, strength / 2)
        binary = -t * log(t) - (1 - t) * log(1 - t)
        le(law.mi((0,), (1,)),
           binary - (1 - t) * log(1 - t) + t * log(strength / t))
        cases += 1
    return cases


def main():
    print('H3–H11: cases, posterior atoms', prob_checks())
    print('H12: likelihood models, words', likelihood_checks())
    print('H13: heat bridges, paths', heat_bridge_checks())
    print('H17–H21: adaptive models, test records', adaptive_checks())
    print('H23: character models, auxiliary words, comparison words', character_checks())
    print('H24–H36 and H43–H46: kernels, guarded records, screened records,'
          ' minimum scaled diagonal', sharp_checks())
    print('H37–H39: kernels, two-draw records', response_checks())
    print('H40–H41: weighted tensor cutoffs', 6 * 4)
    print('H47–H49: centered models, report cells', centered_checks())
    print('H50: product envelopes', entropy_envelope_checks())
    print('All checks passed.')


if __name__ == '__main__':
    main()
