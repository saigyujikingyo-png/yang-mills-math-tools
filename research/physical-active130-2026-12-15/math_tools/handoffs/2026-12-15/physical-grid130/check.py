"""Exact finite probability checks for GG1--25. Standard library, no I/O except stdout."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def check_windows():
    """P(t) = vv* + x**t (I - vv*) for a positive unit vector v."""
    count = 0
    for rank, d, shift in product((2, 3, 4), (2, 4, 6, 8), (1, 3)):
        steps = 16 * d  # eta = 1 / steps
        x = F(steps - shift, steps)
        norm = sum(j * j for j in range(1, rank + 1))
        indices = range(1, rank + 1)

        def entry(t, j, k):
            return x**t * (j == k) + (1 - x**t) * F(j * k, norm)

        short = 2 * d - 1
        remaining = steps - short
        total = 1 + (rank - 1) * x**steps
        retained = 0
        for j in indices:
            denom = entry(1, j, j)
            assert x <= denom < 1
            diag = entry(steps, j, j)
            assert diag == sum(entry(remaining, j, k) * entry(short, k, j)
                               for k in indices)
            pi = diag / total
            same = entry(remaining, j, j) * denom**short / total
            assert pi * x**short <= same <= pi
            retained += same
            count += 1
        assert 0 <= 1 - retained <= 1 - x**short
    print("GG3-5  state weights and nonunit long-window denominators", count)


def check_first_failure():
    count = equalities = 0
    for n in range(1, 6):
        columns = range(1 << n)
        first = [(x & -x).bit_length() for x in columns]  # zero for no failure
        pairs = list(product(columns, repeat=2))
        for t in range(9):
            if t == 0:
                # Independent uniform first failures. The factor n is attained.
                weight = {(x, y): int(x.bit_count() == y.bit_count() == 1)
                          for x, y in pairs}
            elif t == 1 and n > 1:
                # The two reports never collide. Dropping conditional TV fails.
                weight = {(x, y): int(x != y and x.bit_count() == y.bit_count() == 1)
                          for x, y in pairs}
            else:
                weight = {(x, y): 1 + ((x + y + t) * (x * y + 3 * t)) % 23
                          for x, y in pairs}
            mass = sum(weight.values())
            rows = [sum(weight[x, y] for y in columns) for x in columns]
            assert rows == [sum(weight[x, y] for x in columns) for y in columns]
            a = F(mass - rows[0], mass)
            ii = range(n + 1)
            joint = Counter()
            margin = Counter()
            for x in columns:
                margin[first[x]] += rows[x]
            for x, y in pairs:
                joint[first[x], first[y]] += weight[x, y]
            tv = F(sum(abs(mass * joint[j, k] - margin[j] * margin[k])
                       for j, k in product(ii, repeat=2)), 2 * mass**2)
            independent = F(sum(margin[j]**2 for j in range(1, n + 1)), mass**2)
            collide = F(sum(joint[j, j] for j in range(1, n + 1)), mass)
            double = F(sum(weight[x, y] for x, y in pairs if x & y), mass)
            assert a * a <= n * independent <= n * (collide + tv)
            assert collide <= double
            if t == 0:
                assert tv == 0 and a * a == n * double == 1
                equalities += 1
            if t == 1 and n > 1:
                assert double == 0 and a == 1 and tv > 0
            count += 1
    print("GG9    symmetric failure tables / sharp factor n", count, equalities)


def check_pairwise():
    """Pairwise but generally not jointly independent, then perturb and select."""
    count = non_joint = 0
    for k in (2, 3, 5, 7, 11):
        for cutoff in range(k + 1):
            rows = [tuple(int((a * j + b) % k < cutoff) for j in range(k))
                    for a, b in product(range(k), repeat=2)]
            h = F(cutoff, k)
            for j in range(k):
                assert sum(row[j] for row in rows) == k * cutoff
                for other in range(j):
                    assert sum(row[j] * row[other] for row in rows) == cutoff**2
            if cutoff == 1 and k >= 3:
                assert F(sum(all(row) for row in rows), k * k) > h**k
                non_joint += 1
            means = [F(sum(row), k) for row in rows]
            variance = sum((h - y)**2 for y in means) / (k * k)
            assert variance == h * (1 - h) / k
            if h:
                assert variance / h <= F(1, k)
            tau, eps = F(1, 11 * k), F(1, (11 * k)**2)
            remainder = selected = selected_mean = F(0)
            # A mixture adding all-zero reports changes each pair by at most eps.
            for y, mass in ([(y, (1 - eps) / (k * k)) for y in means] + [(F(0), eps)]):
                cost = (h - y)**2 / (h + tau)
                assert 2 * y + tau + cost - h == (y + tau)**2 / (h + tau)
                remainder += mass * cost
                # Arbitrary selection depending on the entire sample.
                if 2 * y < h:
                    selected += mass
                    selected_mean += mass * y
            assert remainder <= F(1, k) + 4 * eps / tau
            assert h * selected <= 2 * selected_mean + tau * selected + remainder
            assert (selected_mean - h * selected)**2 <= F(1, 4 * k) + eps
            count += 1
    print("GG7-8  pairwise laws / explicit failures of joint independence", count, non_joint)


def check_gluing():
    """Construct the meet and its two posterior labels on complete sample pairs."""
    alphabet = range(4)
    # The symbol is two bits. Each platform row is a product over the bits.
    platform = ((6, 2, 3, 1), (1, 2, 3, 6))
    high = (platform[0], (5, 1, 1, 5))

    def score(x, y):
        a, b = x ^ ((x ^ y) & 1), y ^ ((x ^ y) & 1)
        row = high[1]
        gap = row[x] * row[y] - row[a] * row[b]
        return (gap > 0) - (gap < 0)

    def expectation(row):
        return F(sum(row[x] * row[y] * score(x, y)
                     for x, y in product(alphabet, repeat=2)), 12**2)

    m = [expectation(row) for row in platform]
    n = [expectation(row) for row in high]
    assert m == [0, 0] and n[0] == 0 < n[1]
    k, threshold = 2, n[1] / 3
    zs = list(product(alphabet, repeat=2 * k))
    cases = 0
    for a, b in product((1, 3, 5), (1, 2, 5)):
        p, pi = (F(a, 6), 1 - F(a, 6)), (F(b, 6), 1 - F(b, 6))
        gamma = Counter()
        q = Counter()
        loss = mass = bad1 = bad2 = F(0)
        for z in zs:
            j = [p[u] * F(prod(row[x] for x in z), 12**(2 * k))
                 for u, row in enumerate(platform)]
            hi = [pi[i] * F(prod(row[x] for x in z), 12**(2 * k))
                  for i, row in enumerate(high)]
            empirical = F(score(*z[:2]) + score(*z[2:]), k)
            bad1 += sum(j[u] for u in (0, 1) if abs(empirical - m[u]) > threshold)
            bad2 += sum(hi[i] for i in (0, 1) if abs(empirical - n[i]) > threshold)
            # Include both a deficit and excess relative to each ideal law.
            raw = [j[u] * F((sum(z) + u + a) % 7 + 1, 6) for u in (0, 1)]
            other = sum(hi) * F((sum(z) + b) % 7 + 1, 6)
            for u in (0, 1):
                q[u] += raw[u]
            alpha = [min(x, y) for x, y in zip(raw, j)]
            beta = min(other, sum(hi))
            common = min(sum(alpha), beta)
            mass += common
            loss += (sum(raw) - sum(alpha) + abs(sum(raw) - other) + other - beta)
            for u, i in product((0, 1), repeat=2):
                gamma[u, i] += common * alpha[u] / sum(alpha) * hi[i] / sum(hi)
        assert sum(gamma.values()) == mass >= sum(q.values()) - loss
        for u in (0, 1):
            assert sum(gamma[u, i] for i in (0, 1)) <= min(q[u], p[u])
        for i in (0, 1):
            assert sum(gamma[u, i] for u in (0, 1)) <= pi[i]
        mismatch = sum(value for (u, i), value in gamma.items()
                       if abs(m[u] - n[i]) > 2 * threshold)
        assert mismatch <= bad1 + bad2 <= 2 / (k * threshold**2)
        cases += 1
    # For a larger number of pairs, exact convolution gives a nonvacuous bound.
    repetitions = 256
    for row in platform + high:
        one_pair = Counter()
        for x, y in product(alphabet, repeat=2):
            one_pair[score(x, y)] += row[x] * row[y]
        total_score = Counter({0: 1})
        for _ in range(repetitions):
            nxt = Counter()
            for x, w in total_score.items():
                for y, v in one_pair.items():
                    nxt[x + y] += w * v
            total_score = nxt
        denominator = (12**2)**repetitions
        assert sum(total_score.values()) == denominator
        mean = expectation(row)
        outside = sum(v for x, v in total_score.items()
                      if abs(F(x, repetitions) - mean) > threshold)
        assert F(outside, denominator) <= 1 / (repetitions * threshold**2) < 1
    print("GG10   transports / report tuples each / exact score convolution pairs",
          cases, len(zs), repetitions)


def check_product_test():
    """Three explicit tensor families with a known best product vector."""
    tables = masks = 0
    for n in range(2, 6):
        basis = range(1 << n)
        for a, b in ((1, 0), (1, 1), (2, 1), (3, 2), (5, 1), (11, 7)):
            for family in range(3):
                if family == 0:
                    # a|0...0> + b|1...1>
                    amp = [a * (x == 0) + b * (x == basis[-1]) for x in basis]
                    vec = [int(x == 0) for x in basis]
                elif family == 1:
                    # The same Schmidt form in the local +/- basis.
                    amp = [a + b * (-1)**x.bit_count() for x in basis]
                    vec = [1 for _ in basis]
                else:
                    # Two entangled sites and n - 2 nonuniform product sites.
                    vec = [prod(j + 1 + ((x >> j) & 1) for j in range(2, n))
                           for x in basis]
                    amp = [vec[x] * (a + b * (-1)**(x & 3).bit_count()) for x in basis]
                norm = sum(x * x for x in amp)
                vecnorm = sum(x * x for x in vec)
                omega = F(sum(x * y for x, y in zip(amp, vec))**2, norm * vecnorm)
                # Matching upper bound from the first-site Schmidt coefficients.
                assert omega == F(a * a, a * a + b * b)
                product_tv = F(sum(abs(amp[x]**2 * vecnorm - vec[x]**2 * norm)
                                   for x in basis), 2 * norm * vecnorm)
                pt = dmax = F(0)
                for mask in basis:
                    affinity = gap = positive = 0
                    for x, y in product(basis, repeat=2):
                        move = (x ^ y) & mask
                        old = amp[x] * amp[y]
                        new = amp[x ^ move] * amp[y ^ move]
                        affinity += old * new
                        diff = old**2 - new**2
                        gap += abs(diff)
                        positive += max(0, diff)
                    assert 2 * positive == gap  # optimal event, antisymmetric score
                    tv = F(gap, 2 * norm**2)
                    aff = F(affinity, norm**2)
                    assert 1 - tv <= aff <= 1
                    left, right = Counter(), Counter()
                    for x in basis:
                        left[x & mask] += amp[x]**2
                        right[x & ~mask] += amp[x]**2
                    projected_gap = sum(abs(amp[x]**2 * norm
                                            - left[x & mask] * right[x & ~mask])
                                        for x in basis)
                    assert F(projected_gap, 2 * norm**2) <= tv
                    dmax = max(dmax, tv)
                    pt += aff / len(basis)
                    masks += 1
                assert 1 - dmax <= pt <= (1 + omega) / 2
                assert product_tv**2 <= 1 - omega <= 2 * dmax
                tables += 1
    print("GG12-14 root-density tensors / all tested swap masks", tables, masks)


def check_rare_marginals():
    count = 0
    for s in range(3, 23):
        n = s * s
        p = F(1, s)
        noise = F(1, s**4)
        # Add strictly positive independent fair-bit noise on the entire cube.
        p_bit = (1 - noise) * p + noise / 2
        zero = (1 - noise) * (1 - p) + noise / (2**n)
        assert zero - (1 - p_bit)**n >= 1 - 2 * p
        assert 1 - zero <= p + noise  # TV to the all-zero product
        count += 1
    print("GG13   strict-positive failures of the true-marginal substitution", count)


def check_conditional_bridges():
    """A rare correlated component changes exterior walls and ends, not K."""
    cell = list(product((0, 1), repeat=3))  # (wall, end, middle)

    def bridge(record):
        w, e, m = record
        return 999 if m == (w ^ e) else 1

    def local(record):
        return (1 if record[1] == 0 else 100) * bridge(record)

    def rare(record):
        return 202 * bridge(record) if record[:2] == (0, 0) else 0

    def predictor(record):
        return 1099 if record[0] == record[2] else 99901  # 101 * 1000 - 1099

    assert sum(map(local, cell)) == sum(map(rare, cell)) == 202 * 1000
    tables = subsets = total_tests = nonempty = 0
    for size, inverse in product(range(1, 5), (7, 19)):
        # Both probabilities use the same integer denominator. Only Q is a product.
        weights = {}
        for x in product(cell, repeat=size):
            q0, rare0 = prod(map(local, x)), prod(map(rare, x))
            weights[x] = (inverse * q0, (inverse - 1) * q0 + rare0)
        scale = inverse * (202 * 1000)**size
        assert all(sum(w[j] for w in weights.values()) == scale for j in (0, 1))
        joint_tv = F(sum(abs(q - r) for q, r in weights.values()), 2 * scale)
        assert joint_tv <= F(1, inverse)
        cutoff = 16
        union = set()
        for mask in range(1, 1 << size):
            selected = [j for j in range(size) if (mask >> j) & 1]
            rest = [j for j in range(size) if not ((mask >> j) & 1)]
            s = len(selected)
            for outside in (False, True):
                def key(x):
                    w = tuple(x[j][0] for j in selected)
                    v = (w, tuple(x[j] for j in rest)) if outside else w
                    e = tuple(x[j][1] for j in selected)
                    m = tuple(x[j][2] for j in selected)
                    return v, e, m

                qv, qvm, rv, rvm, rve, rvem = (Counter() for _ in range(6))
                for x, (q, r) in weights.items():
                    v, e, m = key(x)
                    qv[v] += q
                    qvm[v, m] += q
                    rv[v] += r
                    rvm[v, m] += r
                    rve[v, e] += r
                    rvem[v, e, m] += r
                tail_q = tail_r = 0
                for x, (q, r) in weights.items():
                    v, e, m = key(x)
                    psi = prod(predictor(x[j]) for j in selected)
                    kernel = prod(bridge(x[j]) for j in selected)
                    assert qvm[v, m] * (101 * 1000)**s == qv[v] * psi
                    assert rvem[v, e, m] * 1000**s == rve[v, e] * kernel
                    # Ratio of the true predictive denominator to the product one.
                    num = rvm[v, m] * qv[v]
                    den = rv[v] * qvm[v, m]
                    if num > cutoff**s * den:
                        union.add(x)
                        tail_q += q
                    if num > cutoff * den or den > cutoff * num:
                        tail_r += r
                    total_tests += 1
                assert tail_q * cutoff**s <= scale
                assert F(tail_r, scale) <= 2 * joint_tv * F(cutoff + 1, cutoff - 1)
                subsets += 1
        bound = 2 * ((1 + F(1, cutoff))**size - 1)
        q_bad, r_bad = (F(sum(weights[x][j] for x in union), scale) for j in (0, 1))
        assert q_bad <= bound < 1
        assert r_bad <= q_bad + joint_tv  # One TV fee for the entire union.
        # Check the factorization used by the mutual-information chain rule.
        # A is one cell. F is the parity of all exterior ends.
        coarse, fine = Counter(), Counter()
        for x, (_, r) in weights.items():
            w, e, m = x[0]
            parity = sum(cell[1] for cell in x[1:]) % 2
            for bucket, info in ((coarse, (w, parity)), (fine, (w, x[1:]))):
                bucket[info, e, m] += r
                bucket[info, e, None] += r
                bucket[info, None, m] += r
                bucket[info, None, None] += r
        for x in weights:
            w, e, m = x[0]
            u = (w, sum(cell[1] for cell in x[1:]) % 2)
            v = (w, x[1:])
            kc = F(coarse[u, e, m], coarse[u, e, None])
            kf = F(fine[v, e, m], fine[v, e, None])
            pc = F(coarse[u, None, m], coarse[u, None, None])
            pf = F(fine[v, None, m], fine[v, None, None])
            assert kc == kf == F(bridge(x[0]), 1000)
            assert kc / pc == (pf / pc) * (kf / pf)
        nonempty += int(bool(union))
        tables += 1
    assert nonempty > 0
    print("GG16-22 bridge laws / subset-conditions / exact entries / nonempty tails",
          tables, subsets, total_tests, nonempty)


def check_selected_law():
    """GG25 under a selection depending on M, so the numerator really changes."""
    cells = list(product((0, 1), repeat=3))
    # The matching cell has reference predictor 1099 / 101000, below 1 / 9**2.
    tilt = 10**16
    masks = entries = 0
    for n, cutoff in product(range(1, 4), (9, 16)):
        weights = {}
        for x in product(cells, repeat=n):
            ref = prod((100 if e else 1) * (999 if m == (w ^ e) else 1)
                       for w, e, m in x)
            selected = ref * (tilt if all(w == m for w, e, m in x) else 1)
            weights[x] = (ref, selected)
        low, high, drop = set(), set(), set()
        for mask, outside in product(range(1, 1 << n), (False, True)):
            a = [j for j in range(n) if mask >> j & 1]
            rest = [j for j in range(n) if j not in a]
            limit = cutoff**len(a)
            sums = Counter()
            keys = {}
            for x, pair in weights.items():
                v = (tuple(x[j][0] for j in a),
                     tuple(x[j] for j in rest) if outside else ())
                e, m = (tuple(x[j][d] for j in a) for d in (1, 2))
                keys[x] = (v, e, m)
                for t, mass in enumerate(pair):
                    for end, mid in product((None, e), (None, m)):
                        sums[t, v, end, mid] += mass
            for x, (v, e, m) in keys.items():
                kernel = [F(sums[t, v, e, m], sums[t, v, e, None]) for t in (0, 1)]
                pred = [F(sums[t, v, None, m], sums[t, v, None, None]) for t in (0, 1)]
                if limit * kernel[1] < kernel[0]:
                    low.add(x)
                if pred[1] > limit * pred[0]:
                    high.add(x)
                if limit**2 * kernel[1] * pred[0] < kernel[0] * pred[1]:
                    drop.add(x)
                entries += 1
            masks += 1
        assert low and high and drop <= low | high
        if cutoff == 9:
            assert drop

        def mass(event, t):
            return sum(weights[x][t] for x in event)

        bound = 2 * ((1 + F(1, cutoff))**n - 1)
        assert F(mass(low, 1), mass(weights, 1)) <= bound < 1
        assert F(mass(high, 0), mass(weights, 0)) <= bound
        assert mass(drop, 1) <= mass(low, 1) + tilt * mass(high, 0)
    print("GG25   changed-kernel subset-conditions / exact entries", masks, entries)


if __name__ == "__main__":
    check_windows()
    check_first_failure()
    check_pairwise()
    check_gluing()
    check_product_test()
    check_rare_marginals()
    check_conditional_bridges()
    check_selected_law()
