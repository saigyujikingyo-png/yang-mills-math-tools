"""Exact finite tests for UL1–UL22, using only Python's standard library."""

import cmath
from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, cos, exp, log, pi, prod, sqrt
from random import Random


def circle_dist(x):
    return abs((x + 8) % 16 - 8)


def check_geometry():
    positions = 0
    sharp = 0
    for n, m, sign in product((1, 2), (1, 2), (1, -1)):
        period = 704 * n
        for w in map(Fraction, ("0", "1/100", "1/6", "1/2", "13/20")):
            for d in (8, (8 + 12 * w) / 2, (8 + 31 * 12 * w) / 32):
                d = Fraction(d)
                assert 12 * w < d <= 8
                eps = (d - 12 * w) / 32
                rho, step = w + eps, 2 * w + 3 * eps
                h, c = 2 * step + rho, sign * d / 2
                separation = d - w
                assert w < rho and 2 * rho < step
                gamma = min(separation - 4 * step - rho, 8 - h,
                            abs(c) - w - h, separation - abs(c) - h) / 2
                assert gamma > 0
                sharp += 1
                # Include points filling an arc, both signs of the offset, and
                # rectangles at the two ends. Units are exact rational lengths.
                a = list(product((-w / 2, w / 2), repeat=2))
                b = [(u, d + (16 - 2 * d) * k / 8 + v)
                     for (u, v), k in product(a, range(9))]
                assert min(circle_dist(x - t) for t, x in b) >= separation
                assert min(circle_dist(x + t - c) for t, x in a + b) > h
                centers = []
                for r, ell in product(range(5), range(m)):
                    alpha = (r - 2) * step
                    sx = alpha / 2
                    t0 = 16 * n * (1 + 2 * r + 10 * ell) - alpha / 2
                    centers.extend((t0, t0 + 16 * n))
                    for side, points in (("A", a), ("B", b)):
                        for (t, x), mirror in product(points, (0, 1)):
                            lifts = []
                            for e in range(2 if side == "A" else 1):
                                tx = t0 + t + 16 * n * e
                                assert c / 2 + 1 < tx < (period + c) / 2 - 1
                                if mirror:
                                    tx = c + period - tx
                                    assert (period + c) / 2 < tx < period + c / 2
                                xx = sx + x
                                u = (xx - tx + 8) % 16 - 8
                                if side == "A" and not mirror:
                                    assert abs(u - alpha) < rho
                                else:
                                    assert abs(u) > h + gamma
                                base = x + t - c if mirror else x - t + alpha
                                assert (u - base) % 16 == 0
                                v = (u + 2 * tx) % (2 * period)
                                assert ((u + v) / 2 - xx) % 16 == 0
                                assert ((v - u) / 2 - tx) % period == 0
                                lifts.append(v)
                                positions += 1
                            if side == "A":
                                assert (lifts[1] - lifts[0] - 32 * n * (-1)**mirror) % (2 * period) == 0
                centers.sort()
                assert centers[0] == 16 * n + step
                assert centers[-1] == 160 * n * m - step
                assert min(y - x for x, y in zip(centers, centers[1:])) >= 16 * n - step / 2
    print("UL1–UL10 geometries, lifted records", sharp, positions)


def check_words():
    counts = Counter()
    for cuts in product("EDQ", repeat=6):
        word = "".join(cuts[5:] + cuts[:5])
        if "Q" in word:
            counts["tail"] += 1
        elif any(a == b for a, b in zip(word, word[1:])):
            counts["single"] += 1
        elif word[:3] == "DED":
            counts["left"] += 1
        elif word[-3:] == "DED":
            counts["right"] += 1
        else:
            raise AssertionError(word)
    assert counts == {"tail": 665, "single": 62, "left": 1, "right": 1}
    print("UL14–UL16 sectors", dict(counts))


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in cols) for row in a)


def chain(*mats):
    answer = mats[0]
    for m in mats[1:]:
        answer = mul(answer, m)
    return answer


def add(a, b, scale=1):
    return tuple(tuple(x + scale * y for x, y in zip(row_a, row_b))
                 for row_a, row_b in zip(a, b))


def diagonal(values):
    return tuple(tuple(x * (i == j) for j in range(len(values))) for i, x in enumerate(values))


def tr(m):
    return sum(row[i] for i, row in enumerate(m))


def entry_abs(m):
    return tuple(tuple(map(abs, row)) for row in m)


def frobenius_squared(m):
    return sum(x * x for row in m for x in row)


def check_kernels():
    # Character basis of the four-cycle. Projectors E, Q, D have ranks 1, 1, 2.
    basis = ((1, 1, 1, -1), (1, -1, 1, 1), (1, 1, -1, 1), (1, -1, -1, -1))
    step = ((1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    assert mul(basis, step) == (basis[-1], *basis[:-1])
    assert mul(transpose(basis), basis) == diagonal((4,) * 4)
    heat = diagonal((500, 30, 40, 40))

    # Four times the physical matrix, to avoid nonintegral entries.
    def actual(m):
        return chain(basis, m, transpose(basis))

    def channel(k, z):
        return int(z == k) - int(z == 4)

    def slot(z):
        f, p, q, r = [channel(k, z) for k in range(4)]
        return add(heat, ((0, q, p, 0), (q, 0, r, 0), (r, r, f, 0), (0, 0, 0, 0)))

    slots = [slot(z) for z in range(5)]
    assert all(min(map(min, actual(m))) > 0 for m in slots)
    assert all(sum(m[i][j] for m in slots) == 5 * heat[i][j]
               for i, j in product(range(4), repeat=2))
    groups = [add(m, chain(step, m, transpose(step)), -1) for m in slots]
    assert all(m[0][0] == 0 for m in groups)
    assert any(m[2][2] for m in groups)
    post = [add(m, groups[0], -channel(0, z)) for z, m in enumerate(groups)]
    assert all(m[i][j] == 0 for i, j, m in product((2, 3), (2, 3), post))

    # One positive joint remainder kernel per sign and joint output.
    # Nothing forces E V E to vanish here.
    rng = Random(125)
    perturb = [tuple(tuple(rng.randrange(-2, 3) for _ in range(4))
                     for _ in range(4)) for _ in range(4)]
    broad = []
    for p in perturb:
        for sign in (-1, 1):
            nonnegative = add(heat, p, sign)
            assert min(map(min, actual(nonnegative))) > 0
            broad.append(tuple(tuple(32 * sign * x for x in row) for row in p))
    assert any(v[0][0] for v in broad)
    low = diagonal((500, 0, 40, 40))

    def evaluate(gap, use_01, use_34):
        fixed = chain(post[3], gap, post[1])
        left, right = {}, {}
        for pair in product(range(5), repeat=2):
            i, j = pair
            unprojected = chain(post[i], gap, post[j])
            scale = channel(3, i) * channel(1, j)
            left[pair] = mul(add(unprojected, fixed, -use_01 * scale), gap)
            right[pair] = mul(add(unprojected, fixed, -use_34 * scale), gap)
        middle = [mul(g, gap) for g in post]
        ends = [chain(v, gap, step) for v in broad]
        counts = 0
        for l, a in product(left.values(), middle):
            prefix = mul(l, a)
            for r in right.values():
                body = mul(prefix, r)
                counts += sum(sum(x * y for row, col in zip(body, transpose(end))
                                  for x, y in zip(row, col)) != 0 for end in ends)
        return counts

    records = [evaluate(low, use_l, use_r) for use_l, use_r in product((0, 1), repeat=2)]
    high = evaluate(heat, 1, 1)
    print("UL13–UL16 nonzero low-window cells, full", records, high)
    assert min(records[:-1]) > 0 and records[-1] == 0 and high > 0


    # Integral upper bounds with every original and mirror index summed once.
    # Each physical factor has been multiplied by 4. Slots have denominator 5,
    # the eight joint outcomes denominator 8. Keep these factors on both sides.
    def combined_abs(kernels):
        mats = [entry_abs(actual(k)) for k in kernels]
        return tuple(tuple(sum(mat[i][j] for mat in mats) for j in range(4))
                     for i in range(4))

    def bound_squared(mat):
        # ||A||_op^2 <= ||A||_infinity ||A||_1 for a nonnegative matrix.
        return max(map(sum, mat)) * max(map(sum, transpose(mat)))

    slot_sum, broad_sum = map(combined_abs, (groups, broad))
    pos = actual(heat)
    pieces = [diagonal(v) for v in ((500, 0, 0, 0), (0, 0, 40, 40), (0, 30, 0, 0))]
    ordinary = [entry_abs(actual(p)) for p in pieces]
    twisted = [entry_abs(actual(mul(p, step))) for p in pieces]
    tail_checked = 0
    for word in product(range(3), repeat=6):
        if 2 not in word:
            continue
        ordered = word[5:] + word[:5]
        if all(ordered[i] or ordered[i+1] for i in range(5)):
            assert sum(k != 0 for k in word) >= 3
        edges = [ordinary[k] for k in word[:-1]] + [twisted[word[-1]]]
        exact, bound = [], []
        for i, edge in enumerate(edges):
            exact.extend([slot_sum if i < 5 else broad_sum, edge])
            bound.extend([pos, edge])
        first = 2 * word.index(2) + 1
        second = (first + 2) % 12
        assert frobenius_squared(bound[first]) == 16 * 30**2
        upper = prod(frobenius_squared(mat) if i in (first, second) else bound_squared(mat)
                     for i, mat in enumerate(bound))
        assert 0 <= tr(chain(*exact)) <= (5**5 * 8) * (2**10) * tr(chain(*bound))
        assert tr(chain(*bound))**2 <= upper
        tail_checked += 1
    print("UL17–UL18 high-energy absolute-kernel bounds", tail_checked)


def check_test_selection():
    rng = Random(125021)
    cases = 0
    for nf, nj, nz in product((3, 5), (2, 3, 5), (4, 7, 12)):
        for _ in range(10):
            # Weights have a common omitted denominator.
            weights = [[rng.randrange(1, 9) for _ in range(nj)] for _ in range(nf)]
            raw = [[rng.randrange(-6, 7) for _ in range(nz)] for _ in range(nf)]
            for row in raw:
                row[0] -= sum(row)
            transform = [[rng.randrange(-2, 3) for _ in range(nz)] for _ in range(nz)]
            transformed = mul(raw, transpose(transform))
            by_j = mul(transpose(weights), transformed)
            by_f = [sum(row) for row in weights]
            masses = [sum(row) for row in transpose(weights)]
            assert sum(by_f) == sum(masses)

            def dot(a, b):
                return sum(x * y for x, y in zip(a, b))

            moment = tuple(tuple(sum(by_f[k] * row[i] * row[j]
                                     for k, row in enumerate(transformed))
                                  for j in range(nz)) for i in range(nz))
            raw_moment = tuple(tuple(sum(by_f[k] * row[i] * row[j] for k, row in enumerate(raw))
                                      for j in range(nz)) for i in range(nz))
            assert moment == chain(transform, raw_moment, transpose(transform))
            moment_norm = sum(sum(map(abs, row)) for row in moment)
            total = 0
            for j, y in enumerate(by_j):
                test = [(v > 0) - (v < 0) for v in y]
                lhs = sum(map(abs, y))
                samples = [dot(test, row) for row in transformed]
                assert lhs == sum(weights[k][j] * val for k, val in enumerate(samples))
                square = sum(w * val**2 for w, val in zip(by_f, samples))
                assert square == sum(test[k] * dot(test, row) for k, row in enumerate(moment))
                assert lhs**2 <= masses[j] * square <= masses[j] * moment_norm
                total += lhs
                cases += 1
            assert total**2 <= nj * sum(masses) * moment_norm
    print("UL19–UL21 deterministic class tests", cases)


def check_product_table():
    # Count repeated letters according to their exact integer weights.
    tables = (((3, 1), (1, 3)), ((1, 2), (2, 1)), ((1, 2), (3, 6)))
    signed = [(tuple(choices), (-1)**sum(choices)) for choices in product((0, 1), repeat=5)]
    count = 0
    for indices in ((0,), (1,), (2,), (0, 1), (0, 2)):
        frequencies = Counter()
        for pairs in product(tuple(product((0, 1), repeat=2)), repeat=len(indices)):
            joint = independent = 1
            for index, (i, j) in zip(indices, pairs):
                mu = tables[index]
                joint *= mu[i][j] * sum(map(sum, mu))
                independent *= sum(mu[i]) * sum(row[j] for row in mu)
            frequencies[joint, independent] += 1
        for cells in product(frequencies, repeat=5):
            expansion = sum(sign * prod(cell[e] for cell, e in zip(cells, choices))
                            for choices, sign in signed)
            assert expansion == prod(joint - separate for joint, separate in cells)
            count += prod(frequencies[pair] for pair in cells)
    print("UL22 signed tensor cells including multiplicity", count)


def check_long_tail():
    # Work on the log scale, including all n-r residual trials.
    count = 0
    for alpha in (Fraction(1, 120), Fraction(1, 250), Fraction(1, 1400)):
        for length in (40000, 100000, 200000):
            n = int(length * alpha)
            for level in range(ceil(12 / alpha), 4 * length + 1, 97):
                r = ceil(Fraction(5 * length + 2 * n, level))
                assert 1 <= r <= n and 100 * r * level <= 902 * length
                log_prob = (-0.97 * length - n * log(1 - exp(-2))) / r
                assert log_prob <= -level / 10
                assert -0.45 * length / 13 <= -level / 128
                count += 1
            for m in (4, 5, 6, 9, 12, 20):
                t = length * m
                assert 0.51 * length - t / 4 <= -t / 10
                assert length / 3 - t / 6 <= -t / 12
    print("UL25–UL31 log-tail parameter checks", count)


def check_heat_ratios():
    states = range(3)
    identity = diagonal((1, 1, 1))
    count = 0
    for generator in (((7, 2, 1), (2, 5, 2), (1, 2, 4)),
                      ((5, 1, 1), (1, 6, 1), (1, 1, 5))):
        kernel = [identity]
        for _ in range(16):
            kernel.append(mul(kernel[-1], generator))
        mass = tr(kernel[16])
        row_bound = [max(map(sum, k)) for k in kernel]
        diag = [kernel[2][i][i] for i in states]
        for a, b, d in product(range(1, 5), range(1, 5), range(2, 8)):
            other = 16 - a - b - d
            if other < 2:
                continue
            total = 0
            moment = 0
            for x, y, u, v in product(states, repeat=4):
                num = kernel[d][y][u] * kernel[other][v][x]
                den = kernel[16-a][y][x] * kernel[16-b][v][u]
                weight = kernel[a][x][y] * kernel[b][u][v] * num
                left = kernel[a][x][y] * kernel[16-a][y][x]
                right = kernel[b][u][v] * kernel[16-b][v][u]
                assert weight * den == left * right * num
                assert num**2 <= prod(diag[i] for i in (x, y, u, v)) * (
                    row_bound[d-2] * row_bound[other-2])**2
                total += weight
                moment += (weight / mass) * sqrt(mass * num / den)
                count += 1
            assert total == mass
            avg_a = sum(kernel[a][x][y] * sqrt(diag[x] * diag[y])
                        for x, y in product(states, repeat=2)) / mass
            avg_b = sum(kernel[b][x][y] * sqrt(diag[x] * diag[y])
                        for x, y in product(states, repeat=2)) / mass
            assert avg_a <= row_bound[a] * sum(diag) / mass + 1e-12
            assert moment**2 <= mass * row_bound[d-2] * row_bound[other-2] * avg_a * avg_b
    print("UL27–UL28 positive heat cells", count)


def check_conditional_ratios():
    rng = Random(325)
    count = 0
    for na, nb, nj in product((2, 3, 5), (2, 4), (2, 3)):
        indices = list(product(range(na), range(nb), range(nj)))
        for _ in range(12):
            p = {(a, b, j): rng.randrange(1, 10) + 50 * ((a + b) % nj == j)
                 for a, b, j in indices}
            whole = sum(p.values())
            pa, pb, pj, pab, paj, pbj = [Counter() for _ in range(6)]
            for (a, b, j), c in p.items():
                pa[a] += c
                pb[b] += c
                pj[j] += c
                pab[a, b] += c
                paj[a, j] += c
                pbj[b, j] += c
            moment1, moment2, given = 0, 0, 0
            epsilon, divergence = 0, 0
            for (a, b, j), c in p.items():
                r = Fraction(c * pj[j], paj[a, j] * pbj[b, j])
                r1 = Fraction(pab[a, b] * whole, pa[a] * pb[b])
                r2 = Fraction(c * whole, pj[j] * pab[a, b])
                ia = Fraction(pa[a] * pj[j], whole * paj[a, j])
                ib = Fraction(pb[b] * pj[j], whole * pbj[b, j])
                assert r == r1 * r2 * ia * ib
                assert r <= Fraction(whole, pj[j]) * r1 * ia * ib
                w = c / whole
                moment1 += w * sqrt(r1)
                moment2 += w * sqrt(r2)
                given += w * float(r)**(1 / 6)
                epsilon += w * max(0, 1 - 1 / r)
                divergence += w * log(r)
                count += 1
            assert given**3 <= moment1 * moment2 + 1e-10
            assert divergence <= epsilon * (1 + 6 * log(given / epsilon))
    print("UL29, UL32 conditional likelihood cells", count)


def check_information_chain():
    rng = Random(378)
    count = 0
    for m in range(2, 7):
        for _ in range(6):
            weights = {(j, a, b): rng.randrange(1, 10) + 15 * ((sum(a) + j) % 4 == b)
                       for j, a, b in product(range(3), product((0, 1), repeat=m), range(4))}
            mass = sum(weights.values())

            def entropy(observation):
                obs = Counter()
                for sample, w in weights.items():
                    obs[observation(*sample)] += w
                return sum((v / mass) * log(mass / v) for v in obs.values())

            h_j = entropy(lambda j, a, b: j)
            h_bj = entropy(lambda j, a, b: (j, b))
            h_aj = entropy(lambda j, a, b: (j, a))
            h_all = entropy(lambda j, a, b: (j, a, b))
            info = h_aj + h_bj - h_j - h_all
            total = sum(entropy(lambda j, a, b: (j, a[i])) - h_j
                        for i in range(m)) - h_aj + h_j
            total_given = sum(entropy(lambda j, a, b: (j, a[i], b)) - h_bj
                              for i in range(m)) - h_all + h_bj
            singles = 0
            for i in range(m):
                singles += entropy(lambda j, a, b: (j, a[i])) + h_bj - h_j
                singles -= entropy(lambda j, a, b: (j, a[i], b))
            assert abs(singles - (info + total - total_given)) < 1e-10
            assert singles <= info + total + 1e-10
            count += 1
    print("UL37 conditional information identities", count)


def check_short_arc_words():
    count = 0
    for s in range(2, 9):
        for cuts in product("EQ", repeat=2 * s):
            if any(cuts[i-1] == cuts[i] == "E" for i in range(2 * s)):
                continue
            for start, cut in enumerate(cuts):
                if cut != "Q":
                    continue
                current = start
                n = 0
                while current < start + 2 * s:
                    stop = min(start + 2 * s, current + s)
                    end = max(x for x in range(current + 1, stop + 1)
                              if cuts[x % (2 * s)] == "Q")
                    labels = [x % s for x in range(current + 1, end + 1)]
                    assert len(labels) == len(set(labels))
                    current = end
                    n += 1
                assert 2 <= n <= 3
                count += 1
    print("UL38 greedy arcs including choices of initial cut", count)


def check_analytic_geometry():
    setups = [("0", "0", "0", "1/8"),
              ("1/2", "1/2", "1/2", "351/100"),
              ("7/8", "7/8", "7/8", "50/8"),
              ("1", "1/4", "9/10", "6"),
              ("1/3", "1/9", "1", "31/10"),
              ("0", "1", "0", "8")]
    count = 0
    for setup in setups:
        p, q, b, d = map(Fraction, setup)
        a, delta = p + q, d - b
        assert delta > max(3*a, a+p+b)
        reach = (p+b+delta-a)/2
        c = (a+delta)/2
        margin = min(delta-reach, delta-c, c-a, 16-c-reach-a) - a
        rho, g = a + margin/4, margin/4
        assert margin > 0 and reach > p+b
        for sign, s0, r in product((-1, 1), (Fraction(0), reach/2, reach),
                                   (Fraction(0), reach/3, reach)):
            wall = c - s0
            assert -8 < wall < 8
            for tx, xx in product((-b, b), (d, 8, 16-d)):
                assert circle_dist(sign * xx - tx - s0) > rho + g
                assert circle_dist(sign * xx + tx - wall - s0) > rho + g
            for s in (max(Fraction(0), s0-g/2), s0, min(reach, s0+g/2)):
                for t, x, e in product((-p, p), (-q, q), (0, 1)):
                    tx = 16 + 16*e - (s+r)/2 + t
                    xx = sign*(s-r)/2 + x
                    mirror = wall - tx + 128
                    assert wall/2 < tx < 64 + wall/2 < mirror < 128 + wall/2
                    u = s + sign*x - t
                    v = u + 2*tx
                    assert (sign*xx - tx - u) % 16 == 0
                    assert v == 32 + 32*e - r + sign*x + t
                    um = -wall - r + sign*x + t
                    assert (sign*xx - mirror - um) % 16 == 0
                    assert circle_dist(um-s0) > rho+g and abs(u-s) < rho
                    count += 1
    print("UA4–UA9 two directions and lifted moving slots", count)


def check_complex_gaps():
    # A circulant true semigroup with exponents 0,-1,-2,-1.
    basis = ((1, 1, 1, -1), (1, -1, 1, 1), (1, 1, -1, 1), (1, -1, -1, -1))
    shift = tuple(tuple(int((i-j) % 4 == 1) for j in range(4)) for i in range(4))

    def heat(z, part="all"):
        b = cmath.exp(-z)
        spectrum = (int(part != "N"), b*b, b, b) if part != "E" else (1, 0, 0, 0)
        raw = chain(basis, diagonal(spectrum), transpose(basis))
        return tuple(tuple(x / 4 for x in row) for row in raw)

    def norm1(m):
        return max(sum(abs(x) for x in r) for r in m)

    def real_mask(time, phase, slots):
        kernel = heat(time)
        return [tuple(tuple(val * (1 + 0.5*cos(phase + i + 2*j + 2*pi*k/slots)) / slots
                            for j, val in enumerate(row)) for i, row in enumerate(kernel))
                for k in range(slots)]

    pure = real_mask(0.75, 0, 4)
    events = [add(z, chain(shift, z, transpose(shift)), -1) for z in pure]
    proj = heat(0, "E")
    assert max(norm1(chain(proj, f, proj)) for f in events) < 1e-13
    n = 0
    for gap, index in product((0.25, 0.75, 1.25), range(16)):
        offset = 0.5 * gap * cmath.exp(2j*pi*index/16)
        first, second = gap - offset, gap + offset
        for z in (first, second):
            trace_weight = abs(cmath.exp(-2*z)) + 2*abs(cmath.exp(-z))
            assert norm1(heat(z, "N")) <= trace_weight + 1e-12
            diff = add(heat(z), heat(gap), -1)
            rhs = abs(z-gap)**2 * (4 * exp(-2*gap) + 2 * exp(-gap))
            assert sum(abs(x)**2 for row in diff for x in row) <= rhs + 1e-12
        for s_prime in (0, 0.1, 0.4):
            v = [add(x, y, -1) for x, y in
                 zip(real_mask(1, 75*s_prime, 5), real_mask(1, 59*s_prime+2, 5))]
            whole = 0.0
            for g, f in product(events, v):
                value = tr(chain(g, heat(first), f, heat(second), shift))
                parts = sum(tr(chain(g, heat(first, i), f, heat(second, j), shift))
                            for i, j in (("E", "N"), ("N", "E"), ("N", "N")))
                assert abs(value - parts) < 1e-12
                whole += abs(value)
                n += 1
            assert 0 < whole < 4 * 3 * 3 * 4
    print("UA10–UA13 complex-gap cells", n)


def check_interpolation():
    n = 0
    scale = Fraction(1, 1024)
    for m in range(2, 13):
        nodes = [scale*i/(m-1) for i in range(m)]
        for s in (-scale, -scale/2, 0):
            knots = [s] + nodes
            coeff = [1] + [-prod((s-v)/(u-v) for v in nodes if v != u) for u in nodes]
            assert sum(abs(v) for v in coeff) <= 32**m
            assert all(sum(c*x**degree for c, x in zip(coeff, knots)) == 0
                       for degree in range(m))
            for pole in (Fraction(2), Fraction(21, 10), Fraction(-3)):
                def scalar(x):
                    return pole / (pole - x)

                error = sum(c*scalar(x) for c, x in zip(coeff, knots))
                formula = scalar(s)*prod((s-u)/(pole-u) for u in nodes)
                assert error == formula
                assert abs(error) <= 2/(1-scale) * (2*scale/(1-scale))**m
                for size in (4, 8, 16):
                    # Uniform hidden rows j. A Walsh sign on each row makes
                    # deterministic row tests useful even when Gram l1 is small.
                    indicator = [[(-1)**((j & z).bit_count()) for z in range(size)]
                                 for j in range(1, size)]
                    gram = mul(transpose(indicator), indicator)
                    gram_norm = Fraction(sum(sum(map(abs, row)) for row in gram),
                                         (size-1)*size**2)
                    assert gram_norm == Fraction(2, size)
                    assert error**2 <= (size-1)*gram_norm*error**2
                    lhs = (size-1) * gram_norm * sum(map(abs, coeff)) * abs(error)
                    lhs *= max(abs(scalar(u)) for u in knots)
                    assert error**2 <= lhs <= 16 * Fraction(1, 4)**m
                    n += 1
    print("UA14–UA18 exact interpolants and signed hidden rows", n)


if __name__ == "__main__":
    check_geometry()
    check_words()
    check_kernels()
    check_test_selection()
    check_product_table()
    check_long_tail()
    check_heat_ratios()
    check_conditional_ratios()
    check_information_chain()
    check_short_arc_words()
    check_analytic_geometry()
    check_complex_gaps()
    check_interpolation()
