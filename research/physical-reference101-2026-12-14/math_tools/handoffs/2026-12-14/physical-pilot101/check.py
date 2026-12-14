#!/usr/bin/env python3
"""Read-only finite checks for the two-band reference criterion."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import acos, cosh, exp, fsum, isqrt, log, sqrt, tanh

BITS = (0, 1)


def near(x, y, tol=2e-10):
    assert abs(x - y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def simpson(fun, lo, hi, n=256):
    assert n % 2 == 0
    h = (hi - lo) / n
    return h / 3 * fsum(
        (1 if k in (0, n) else (4 if k % 2 else 2)) * fun(lo + k * h)
        for k in range(n + 1)
    )


def root_interval(x, scale=10**32):
    n = isqrt(x.numerator * scale**2 // x.denominator)
    a = F(n, scale)
    return a, (a if a * a == x else a + F(1, scale))


def original_wilson():
    # One vertex with three spatial loops, real Z/2 sign representation.
    # Gauging acts trivially here. The three electric signs are independent.
    # q = exp(-2 beta). Normalized Haar contributes 2^(-3g).
    count = 0
    for q, g in product(map(F, ("1/3", "1/5", "1/9")), (4, 6, 10)):
        beta = -log(float(q)) / 2
        n = g // 2
        a, b = (1 + q) ** (g - 2), (1 - q) ** (g - 2)

        def z(x, y):
            return ((a * (1 + x) * (1 + y) + b * (1 - x) * (1 - y)) / 2**g) ** 3

        def cov(t, u):
            x, y = exp(-2 * t), exp(-2 * u)
            den = float(a) * (1 + x) * (1 + y) + float(b) * (1 - x) * (1 - y)
            return 48 * float(a * b) * x * y / den**2

        def ratio(t):
            x = exp(-2 * t)
            p = x * (float(a) * (1 + x) - float(b) * (1 - x))
            p /= float(a) * (1 + x) ** 2 + float(b) * (1 - x) ** 2
            c = cov(t, t)
            return c / (12 * p * (1 - p) + c)

        def face(t, repetitions):
            x = exp(-2 * t)
            ap, am = float((1 + q) ** (g - 1)), float((1 - q) ** (g - 1))
            p, m = ap * (1 + x), am * (1 - x)
            i = repetitions
            return 2 * x * (ap * p ** (i - 1) - am * m ** (i - 1)) / (p**i + m**i)

        rho = (1 - q) / (1 + q)
        k = sum(rho ** (g * sum(j)) for j in product(BITS, repeat=3))
        assert k == (1 + rho**g) ** 3
        zz, zo, oo = z(q, q), z(q, 1), z(1, 1)
        assert zz * oo == zo**2 * k
        assert zz == ((1 + q) / 2) ** (3 * g) * k

        # Direct cyclic summation for one spatial loop, then three factors.
        for x, y in product((q, F(1), F(2, 3)), repeat=2):
            weights = [q] * g
            weights[0], weights[n] = x, y
            z1 = F(0)
            for path in product(BITS, repeat=g):
                term = F(1, 2**g)
                for i, v in enumerate(path):
                    if v != path[(i + 1) % g]:
                        term *= weights[i]
                z1 += term
            assert z1**3 == z(x, y)
            count += 1

        for gate in map(F, ("1/7", "1/2", "1", "4")):
            partition = zz + 2 * gate * zo + gate**2 * oo
            p = 2 * gate * zo / partition
            assert (p / (1 - p)) ** 2 <= 1 / k
            shift = log(float(gate)) - .5 * log(float(zz / oo))
            near(float(p / (1 - p)), 1 / (sqrt(float(k)) * cosh(shift)))
        alpha = 1 / sqrt(float(k))
        c_bal = (1 - alpha) / (4 * (1 + alpha))
        near((1 - 4 * c_bal) / (1 + 4 * c_bal), alpha)

        purity = (1 + rho ** (2 * g)) ** 3 / k**2
        near(6 * simpson(lambda t: face(t, 2) - face(t, 1), 0, beta),
             -log(float(purity)))
        integrated = simpson(lambda t: simpson(lambda u: cov(t, u), 0, beta, 80),
                             0, beta, 80)
        near(integrated, log(float(k)), 1e-8)
        theta = simpson(lambda t: sqrt(cov(t, t)), 0, beta)
        assert theta + 2e-9 >= acos(alpha)
        assert theta**2 <= 3 * simpson(ratio, 0, beta) + 2e-9
    print("Z/2 one-site Wilson, cyclic paths and seam tests", count)


def kernel(r, t, i, j):
    # Perron eigenvector (2,1), eigenvalues 1, r**t.
    return r**t * int(i == j) + (1 - r**t) * F((2 - i) * (2 - j), 5)


def trace(r, t):
    return 1 + r**t


def two_bands():
    count = 0
    for r in map(F, ("1/4", "2/3", "4/5")):
        for n in range(2, 8):
            w = lambda j: sum(kernel(r, j, x, y) for x, y in product(BITS, repeat=2))
            zbb, zb0, z00 = trace(r, 2 * n), w(2 * n - 1), w(n - 1) ** 2
            # The rank-one endpoint (1,1) is not the vacuum.
            assert zbb * z00 > zbb * zb0**2
        for g1, g2, b1, b2 in product(range(1, 6), range(1, 6), range(4), range(4)):
            s = b1 + b2 + g1 + g2
            total = F(0)
            for x, y, u, v in product(BITS, repeat=4):
                bare = kernel(r, b1, x, y) * kernel(r, b2, u, v)
                cross = kernel(r, g1, y, u) * kernel(r, g2, v, x)
                cap = (kernel(r, g1, y, y) * kernel(r, g1, u, u)
                       * kernel(r, g2, v, v) * kernel(r, g2, x, x))
                assert cross**2 <= cap
                total += bare * cross
            assert total == trace(r, s)
            for b in (b1, b2):
                if b == 0 and g1 == g2:
                    continue
                bound = F(0)
                for i, j in product(BITS, repeat=2):
                    diag = kernel(r, g1, i, i) * kernel(r, g2, j, j)
                    bound += kernel(r, b, i, j) * root_interval(diag)[1]
                assert bound**2 <= trace(r, g1) * trace(r, g2)
            if b1 == b2 and g1 == g2:
                g = g1
                k, k2, ks = trace(r, g), trace(r, 2 * g), trace(r, s)
                purity_inv = k**2 / k2
                assert k <= purity_inv
                assert k**(2 * s) <= ks**(2 * g) * purity_inv**(2 * (s - g))
                assert (k**2 / ks)**g <= purity_inv**(g + b1)
            count += 1
    print("Rational two-band factorizations and pressure inequalities", count)


def marginal(law, indices):
    out = Counter()
    for x, p in law.items():
        out[tuple(x[i] for i in indices)] += p
    return out


def normalized(law):
    s = sum(law.values())
    return {k: v / s for k, v in law.items()}


def divergence(p, q):
    return fsum(float(v) * log(float(v / q[k])) for k, v in p.items() if v)


def entropy(law):
    return -fsum(float(v) * log(float(v)) for v in law.values() if v)


def info(law, ix, iy, iz=()):
    h = lambda idx: entropy(marginal(law, idx))
    return h(ix + iz) + h(iy + iz) - h(ix + iy + iz) - h(iz)


def arc_entropy():
    count = 0
    for r in map(F, ("1/5", "2/3")):
        for s in (4, 6, 8):
            u = s // 2
            a, b = tuple(range(u + 1)), tuple(range(u, s)) + (0,)
            bare = {}
            for path in product(BITS, repeat=s):
                v = F(1)
                for k, x in enumerate(path):
                    v *= kernel(r, 1, x, path[(k + 1) % s])
                bare[path] = v
            assert sum(bare.values()) == trace(r, s)
            p = normalized(bare)
            for shift in range(5):
                # Tilt breaks time invariance and couples the two interiors.
                w = {x: F(1 + (sum((i + 1 + shift)**2 * y for i, y in enumerate(x))
                                   + 3 * x[1] * x[-1]) % 11) for x in p}
                law = normalized({x: v * w[x] for x, v in p.items()})
                d = divergence(law, p)
                mi = info(law, (0,), (u,))
                cmi = info(law, a[1:-1], b[1:-1], (0, u))
                assert log(float(trace(r, s))) <= d + mi + 1e-12
                lhs = 0
                for arc in (a, b):
                    xa = marginal(law, (arc[0],))
                    ya = marginal(law, (arc[-1],))
                    ref = {}
                    for path in product(BITS, repeat=u + 1):
                        value = sqrt(float(xa[(path[0],)] * ya[(path[-1],)]))
                        for x, y in zip(path, path[1:]):
                            value *= float(kernel(r, 1, x, y))
                        ref[path] = value
                    assert sum(ref.values()) < 1 + 1e-12
                    lhs += divergence(marginal(law, arc), ref)
                near(lhs, d - log(float(trace(r, s))) + mi - cmi)
                count += 1
    print("Tilted arc entropy decompositions", count)


def reports():
    count = 0
    for r in map(F, ("2/7", "4/5", "15/16")):
        for error in (F(1, 100), F(1, 3), F(1, 2)):
            for s in (4, 8, 12):
                ks = trace(r, s)
                law = {}
                for x, y, c, d in product(BITS, repeat=4):
                    v = kernel(r, s // 2, x, y)**2 / ks
                    v *= (1 - error if x == c else error)
                    v *= (1 - error if y == d else error)
                    law[x, y, c, d] = v
                assert sum(law.values()) == 1
                mu = marginal(law, (2, 3))
                delta = info(law, (0, 2), (1, 3)) - info(law, (2,), (3,))
                assert delta >= -1e-12
                for y in ((F(1, 2), F(1, 2)), (F(1, 4), F(3, 4))):
                    q = {(c, d): y[c] * y[d] for c, d in mu}
                    v = {i: sqrt(float(q[i] * p)) for i, p in mu.items()}
                    aff = fsum(v.values())
                    sig = normalized(v)
                    near(divergence(sig, mu) + divergence(sig, q), -2 * log(aff))
                    assert log(float(ks)) <= -2 * log(aff / 2) + 4 * delta / aff**2 + 1e-12
                    clipped = {i: v[i] for i in v if v[i] / float(mu[i]) <= 2 / aff}
                    assert sum(clipped.values()) >= aff / 2 - 1e-12
                    tilt = normalized(clipped)
                    lifted = {x: float(p / mu[x[2:]]) * tilt[x[2:]]
                              for x, p in law.items() if x[2:] in tilt}
                    mi = info(lifted, (0,), (1,))
                    assert log(float(ks)) <= divergence(lifted, law) + mi + 1e-12
                    assert mi <= info(tilt, (0,), (1,)) + 4 * delta / aff**2 + 1e-12
                    count += 1
    print("Two-report tilts and fidelity comparisons", count)


def shifts():
    # H, B, E, V_local, V_far. H only changes the density of the full V.
    count = 0
    for margin in range(1, 21):
        weights = {}
        for h, b, e, c, z in product(BITS, repeat=5):
            x = 1 + (b * (e + z + c + 3) + e * c + margin * z) % 13
            y = 1 + h * (margin * c + 2 * z)
            weights[h, b, e, c, z] = F(x * y)
        p = normalized(weights)
        left = info(p, (1,), (4,), (2, 3))
        right = info(p, (1,), (4,), (2, 3, 0))
        near(left - right, info(p, (1,), (0,), (2, 3)))
        assert left >= right - 1e-12
        count += 1
    bad = {(h, b, b ^ h): F(1, 4) for h, b in product(BITS, repeat=2)}
    near(info(bad, (1,), (2,)), 0)
    near(info(bad, (1,), (2,), (0,)), log(2))

    # Only the time component is clipped. Each spatial component is periodic.
    for ratio, coarse_width, offset in product((3, 5, 7, 11), (16, 23), range(-4, 5)):
        # Coarse grid step ratio, fine step one. Include all coset shifts.
        radius = 4 * ratio
        w = coarse_width * ratio
        center = 10 * w
        old = range(center, center + w, ratio)
        new = range(center - 4 * radius, center + w + 4 * radius)
        union = set()
        for z in range(ratio):
            subset = {x + offset * ratio + z for x in old}
            assert subset.issubset(new)
            assert not union.intersection(subset)
            union.update(subset)
        assert len(union) == w and len(new) <= 3 * len(union)
        cyclic = {(i * ratio + z + offset) % w for i in range(coarse_width)
                  for z in range(ratio)}
        assert len(cyclic) == w
        count += 1
    for width, step in product((14, 31, 60), (3, 5, 7)):
        # Starts in each residue class yield disjoint half-open seed intervals.
        starts = range(-width, width)
        for r in range(step):
            cells = [set(range(i, i + step)) for i in starts if i % step == r]
            assert len(set.union(*cells)) == sum(map(len, cells))
    print("Conditional shift identities, cosets and residue grids", count)


def sharp_examples():
    for h, n in product((1, 2, 5, 7), (2, 3, 4, 7, 11)):
        size = h * n
        # mu gives mass 1/size to each diagonal pair. nu is uniform within blocks.
        aff2 = F(size**2, size * h * n**2)
        assert aff2 == F(h, size)
        assert F(h, 1) / aff2 == size
        # Constant reports have affinity one, missing log(size) entropy.
        assert size > 1 and F(1, size) < 1
    for n in range(1, 14):
        for m in range(1, 14):
            # Extreme likelihood-ratio distributions saturating the sech bound.
            a = F(m, m + n)
            b = 1 / a
            p = (b**2 - 1) / (b**2 - a**2)
            assert p * a**2 + (1 - p) * b**2 == 1
            assert p * a + (1 - p) * b == 2 / (a + b)
    assert F(3, 2) + 2 * F(7, 50) < F(179, 100)
    print("Sharp finite examples and likelihood-ratio endpoint checks", 20 + 169)


def overlap():
    count = 0
    support = list(product(BITS, repeat=2))
    for k, j in product(range(2, 11), range(1, 8)):
        mu = normalized({(x, y): F(1 + (x + y + 1)**k) for x, y in support})
        nu = normalized({(x, y): F(2 + ((1 + x + 2 * y) * j) % 11) for x, y in support})
        p = sum(min(mu[i], nu[i]) for i in support)
        sigma = {i: min(mu[i], nu[i]) / p for i in support}
        q = {(x, y): marginal(nu, (0,))[(x,)] * marginal(nu, (1,))[(y,)]
             for x, y in support}
        zeta = 1 - p
        assert zeta == sum(abs(mu[i] - nu[i]) for i in support) / 2
        g = fsum(sqrt(float(mu[i] * q[i])) for i in support)
        for scale in map(F, ("1/3", "1", "2", "17/5")):
            pen = sum(min(nu[i], scale * q[i]) for i in support)
            assert pen == min(sum(nu[i] if test[l] == 0 else scale * q[i]
                                  for l, i in enumerate(support))
                              for test in product(BITS, repeat=4))
            assert sum(min(mu[i], scale * q[i]) for i in support) >= pen - zeta
            assert g * sqrt(float(scale)) + 1e-12 >= float(pen - zeta)
            count += 1
        assert divergence(sigma, mu) <= -log(float(p)) + 1e-12
        h2 = entropy({0: p, 1: 1 - p})
        assert float(p) * info(sigma, (0,), (1,)) <= info(nu, (0,), (1,)) + h2 + 1e-12
    print("Weighted binary testing identities and common-part losses", count)


def component_swaps():
    # Simulate the geometry in (28) on a cyclic line. Flags in the witness
    # set are arbitrary. Only their distances from the assigned hole matter.
    coarse_period, step, limit, q = 19, 4, 5, 3
    fine_period = coarse_period * step
    sites = (-1, 0, 4, 7, 8, 39, 41, 44, 48, 49)
    owners = (0, 0, 0, 2, 2, 10, 10, 10, 12, 12)

    def dist(x, y, period):
        return min((x - y) % period, (y - x) % period)

    def allowed(mask):
        open_set = {i for i in range(len(sites)) if mask & (1 << i)}
        while open_set:
            component = {open_set.pop()}
            frontier = list(component)
            while frontier:
                x = frontier.pop()
                add = {i for i in open_set if dist(sites[x], sites[i], fine_period) <= limit}
                open_set.difference_update(add)
                component.update(add)
                frontier.extend(add)
            if len(component) >= q:
                return False
        return True

    for i, x in enumerate(sites):
        assert dist(x // step, owners[i], coarse_period) <= 1
        for j, y in enumerate(sites):
            if dist(x, y, fine_period) <= limit:
                assert dist(owners[i], owners[j], coarse_period) <= limit
    split = sum(1 << i for i, x in enumerate(owners) if x in (0, 2))
    good = [allowed(mask) for mask in range(1 << len(sites))]
    # The two individual indicators can change. Their product is fixed.
    changed = 0
    for a, x in enumerate(good):
        for b, y in enumerate(good):
            exchange = (a ^ b) & split
            assert (x and y) == (good[a ^ exchange] and good[b ^ exchange])
            changed += int(x != good[a ^ exchange])
    assert changed
    print("Two-copy local restrictions, line-model gate pairs", len(good)**2,
          "changed first indicator", changed)


def reconstruction():
    # Check (28) -> (26) on small alphabets, retaining signed correlations.
    tv = lambda x, y: sum(abs(x[k] - y[k]) for k in x) / 2
    count = 0
    tuples = list(product(BITS, repeat=4))
    for m in range(1, 33):
        law = normalized({k: F(1 + (m * (1 + k[0] + k[3]) + j * j) % 11)
                          for j, k in enumerate(tuples)})
        a_c, b_d = marginal(law, (0, 2)), marginal(law, (1, 3))
        c, d = marginal(law, (2,)), marginal(law, (3,))
        cd, bcd = marginal(law, (2, 3)), marginal(law, (1, 2, 3))
        a1 = {(i, j, x, y): bcd[j, x, y] * a_c[i, x] / c[x,] for i, j, x, y in tuples}
        a2 = {(i, j, x, y): cd[x, y] * a_c[i, x] * b_d[j, y] / (c[x,] * d[y,])
              for i, j, x, y in tuples}
        b2 = marginal(a2, (1, 2, 3))
        assert tv(a1, a2) == tv(bcd, b2)
        factored = marginal(a2, (0, 1))
        assert tv(marginal(law, (0, 1)), factored) <= tv(law, a1) + tv(bcd, b2)
        trial = normalized({k: v + F((sum(k) + m) % 4, 30) for k, v in cd.items()})
        trial_ab = marginal({(i, j, x, y): trial[x, y] * a2[i, j, x, y] / cd[x, y]
                             for i, j, x, y in tuples}, (0, 1))
        assert tv(trial_ab, factored) <= tv(trial, cd)
        assert info(trial_ab, (0,), (1,)) <= info(trial, (0,), (1,)) + 1e-12
        count += 1
    print("One-step total variation projection and reconstruction", count)


def boundary_bits():
    # Check both expectations in (30), including zero cross weights.
    count = zero = 0
    support = list(product(range(3), repeat=2))
    for m in range(41):
        p = normalized({(x, y): F((x * y + x + y * y + m * (x + 1)) % 7)
                        for x, y in support})
        h1 = h2 = h3 = 0.
        v = F(0)
        for x, y in support:
            for u, w in support:
                a, b = p[x, y] * p[u, w], p[x, w] * p[u, y]
                if not a:
                    continue
                q = b / (a + b)
                h1 += sqrt(float(a * b))
                h2 += float(a) * sqrt(float(q / (1 - q)))
                h3 += float(a) * 2 * sqrt(float(q * (1 - q)))
                v += a * q
                count += 1
                zero += int(not b)
        near(h1, h2)
        near(h2, h3)
        assert 2 * float(v) <= h1 + 1e-12
    assert zero > 0
    print("Conditional exchange bit on pairs", count, "zero cross weights", zero)

    # Condition the remote bit to be 0 or 1. The coefficients of the two
    # partition polynomials are obtained by summing all local indicators.
    n, checked = 4, 0
    states = list(product(BITS, repeat=n))
    for m in range(12):
        def weight(b, mask):
            # At m=0, both mixed corners and all mixed masks vanish.
            if m == 0:
                return int(all(c == b for c in mask))
            total = 0
            for z in range(3):
                a = 1 + (m + b + z + 2 * b * z) % 5
                for i, c in enumerate(mask):
                    a *= (m + i + c * (z + 2 * i + 1) + z) % 6
                total += a
            return total

        table = [[weight(b, mask) for mask in states] for b in BITS]
        if not table[0][0] or not table[1][-1]:
            continue
        coeff = [[sum(w for w, mask in zip(row, states) if sum(mask) == d)
                  for d in range(n + 1)] for row in table]

        def z(b, odds):
            return sum(v * odds**d for d, v in enumerate(coeff[b]))

        def response(t):
            u = exp(t)
            return fsum((2*b-1) * fsum(d * v * u**d for d, v in enumerate(coeff[b]))
                        / z(b, u) for b in BITS)

        for u in [F(1, 3), F(1), F(9, 4)]:
            prob = {(i, b): F(table[b][i]) * u**sum(mask) / (2 * z(b, u))
                    for i, mask in enumerate(states) for b in BITS}
            assert sum(v for (i, b), v in prob.items() if b) == F(1, 2)
            four_cov = 4 * sum(v * sum(states[i]) * (b - F(1, 2))
                               for (i, b), v in prob.items())
            near(float(four_cov), response(log(float(u))))
        for M in [1., 2., 4.]:
            u = exp(M)
            endpoint = log(z(1, u) * z(0, 1/u) / (z(0, u) * z(1, 1/u)))
            near(endpoint, simpson(response, -M, M, 2048), 1e-9)
            if m == 0:
                near(endpoint, 2 * n * M)
            checked += 1
        if coeff[1][0] and coeff[0][-1]:
            u = exp(40)
            near(log(z(1, u) * z(0, 1/u) / (z(0, u) * z(1, 1/u))),
                 log(coeff[1][-1] * coeff[0][0] / (coeff[0][-1] * coeff[1][0])))
    assert checked >= 18
    print("Local conditional response and crossed boundary log costs", checked)


    # Directly integrate -d log Lambda over a finite interval. A singular
    # endpoint ("closed") is mixed with ordinary two-site polynomials.
    families = [
        ((1., 0., 0.), (0., 0., 1.)),  # both crossed corners closed
        ((2., 5., 0.), (3., 2., 1.)),  # one crossed corner closed
        ((2., 4., 5.), (6., 2., 3.)),
        ((3., 4., 1.), (2., 4., 7.)),
    ]

    def partition(row, t):
        a, b, c = row
        u = exp(t)
        pol = a + b*u + c*u*u
        return log(pol), (b*u + 2*c*u*u) / pol

    def weighted(M):
        total = cost = 0.
        for g, (row0, row1) in enumerate(families):
            delta = speed = 0.
            for sign in (-1, 1):
                off, number0 = partition(row0, sign*M)
                on, number1 = partition(row1, sign*M)
                delta += sign * (on - off)
                speed += number1 - number0
            h = (g + 1) / cosh(delta / 2)
            total += h
            cost += h * tanh(delta / 2) * speed / 2
        return total / 10, cost / total

    for M in [1., 3., 8., 16.]:
        lhs = -log(weighted(M)[0])
        near(lhs, simpson(lambda t: weighted(t)[1], 0., M, 4096), 1e-9)
    print("Signed integration of the tilted boundary response", 4)


if __name__ == "__main__":
    original_wilson()
    two_bands()
    arc_entropy()
    reports()
    shifts()
    sharp_examples()
    overlap()
    component_swaps()
    reconstruction()
    boundary_bits()
    print("Finite checks OK. No Wilson long-distance estimate is assumed verified.")

