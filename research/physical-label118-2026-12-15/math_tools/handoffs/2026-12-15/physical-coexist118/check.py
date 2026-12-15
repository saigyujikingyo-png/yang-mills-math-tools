"""Checks for physical-coexist118. Standard library, no network or output files."""

from __future__ import annotations

from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def dot(a, b):
    return sum(x * y for u, v in zip(a, b) for x, y in zip(u, v))


def scale(a, t):
    return [[t * x for x in row] for row in a]


def sub(a, b):
    return [[x - y for x, y in zip(u, v)] for u, v in zip(a, b)]


def absmat(a):
    return [[abs(x) for x in row] for row in a]


def mask(a, g):
    return [[x if y else F(0) for x, y in zip(u, v)] for u, v in zip(a, g)]


def traceword(matrices):
    a, *rest = matrices
    for b in rest:
        a = mm(a, b)
    return tr(a)


def random_walk(n, rng):
    # A strictly positive, symmetric, strictly diagonally dominant stochastic matrix.
    # The largest eigenvalue is 1. No numerical eigensolver enters the checks.
    a = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            a[i][j] = a[j][i] = F(rng.randint(1, 19), 43 * n)
    for i in range(n):
        a[i][i] = 1 - sum(a[i])
        assert a[i][i] > F(1, 2) and sum(a[i]) == 1
    return a


def kernel_checks(n, rng, check_partial):
    raw = random_walk(n, rng)
    m0 = tr(raw) / dot(raw, raw)
    assert m0 > 1
    u = scale(raw, m0)
    lengths = [rng.randint(2, 5) for _ in range(rng.randint(3, 5))]
    length = sum(lengths)
    count = len(lengths)
    powers = [None, u]
    for _ in range(2, max(length, 12) + 2):
        powers.append(mm(powers[-1], u))
    heat = [None] + [tr(a) for a in powers[1:]]
    x, d = heat[1], sub(powers[2], u)
    assert heat[2] == x
    v = heat[3] - x
    d2 = dot(d, d)
    assert 0 < d2 <= m0 * v
    assert all(h >= x for h in heat[1:])
    good, bad, keep = {}, {}, {}
    residual, qtrace, r2, e2 = {}, {}, {}, {}
    stats = {"kernel": 0, "insertions": 0, "words": 0, "partial": 0}
    for s in range(1, max(11, count + 2)):
        r = sub(powers[s], u)
        q = sub(r, scale(d, s - 1))
        residual[s] = r
        qtrace[s], r2[s] = tr(q), dot(r, r)
        assert qtrace[s] == heat[s] - x
        assert dot(u, absmat(q)) <= m0 * qtrace[s]
        if s >= 3:
            assert qtrace[s] * (m0 - 1) ** 2 <= v * (
                m0 ** (s - 1) - 1 - (s - 1) * (m0 - 1)
            )
        keep[s] = [[y <= 2 * z for y, z in zip(row, ref)]
                   for row, ref in zip(powers[s], u)]
        good[s] = mask(powers[s], keep[s])
        bad[s] = sub(powers[s], good[s])
        excluded_u = sub(u, mask(u, keep[s]))
        eloss = dot(excluded_u, excluded_u)
        cost = (s - 1) ** 2 * d2
        assert eloss <= cost + 2 * m0 * qtrace[s]
        err = sub(good[s], u)
        e2[s] = dot(err, err)
        assert e2[s] <= 2 * (cost + m0 * qtrace[s])
        assert dot(bad[s], bad[s]) <= 4 * r2[s]
        stats["kernel"] += 1
    for s in range(1, 7):
        excluded_u = sub(u, mask(u, keep[s]))
        eloss = dot(excluded_u, excluded_u)
        for t in range(1, 6):
            lhs = dot(sub(good[s], u), powers[t])
            assert lhs == heat[s + t] - heat[1 + t] - dot(bad[s], powers[t])
            assert dot(bad[s], residual[t]) ** 2 <= dot(bad[s], bad[s]) * r2[t]
            for w in (1, 3, 5):
                lhs = dot(sub(powers[t], mask(powers[t], keep[s])), powers[w])
                rhs = (2 * eloss + ((t - 1) ** 2 + (w - 1) ** 2) * d2 / 2
                       + m0 * (qtrace[t] + qtrace[w]) + (r2[t] + r2[w]) / 2)
                assert 0 <= lhs <= rhs
                stats["insertions"] += 1
    a = traceword([good[s] for s in lengths])
    c = traceword([bad[s] for s in lengths])
    first = sum(dot(sub(good[s], u), powers[count - 1]) for s in lengths)
    second = sum((e2[s] + e2[t]) / 2 for j, s in enumerate(lengths)
                 for t in lengths[:j])
    assert abs(a - heat[count] - first) <= (2 * m0) ** (count - 2) * second
    mixed_bound = sum(2 * dot(bad[t], powers[length - s - t + 1])
                      for i, s in enumerate(lengths)
                      for j, t in enumerate(lengths) if i != j)
    assert 0 <= heat[length] - a - c <= mixed_bound
    # Merge the first two fine edges. Keep their two individual tests and
    # impose the failure test on the original, unsplit pair of endpoints.
    s = lengths[0] + lengths[1]
    fine = mm(good[lengths[0]], good[lengths[1]])
    rest = [good[t] for t in lengths[2:]]
    coarse_yes = traceword([good[s], *rest])
    both = traceword([mask(fine, keep[s]), *rest])
    assert 0 <= a - both <= 2 ** (count - 2) * dot(bad[s], powers[count - 2])
    assert a + coarse_yes - 2 * both <= abs(a - coarse_yes) + 2 * (a - both)
    stats["words"] = 1
    if check_partial:
        stats["partial"] = partial_arc(n, powers, heat, keep, bad)
    return stats


def partial_arc(n, p, heat, keep, bad):
    # Markers at 0,2,4,6,8 on a loop of length 12. The bridge 2 -> 6
    # changes the old marker at 4; its endpoints are inside old grid edges.
    out = defaultdict(lambda: [F(0), F(0)])
    ag = ga = mass = F(0)
    for a, b, c, d, e in product(range(n), repeat=5):
        weight = p[2][a][b] * p[2][b][c] * p[2][c][d] * p[2][d][e] * p[4][e][a]
        full = keep[4][a][c] and keep[4][c][e] and keep[4][e][a]
        retained = keep[2][a][b] and keep[2][d][e] and keep[4][e][a]
        out[(a, b, d, e)][int(full)] += weight
        ag += weight * int(full and not retained)
        ga += weight * int(retained and not full)
        mass += weight
    assert mass == heat[12]
    assert ag <= 4 * (2 * dot(bad[2], p[4]) + dot(bad[4], p[2]))

    def tail(v, w):
        return dot(sub(p[v], mask(p[v], keep[4])), p[w])

    assert ga <= 8 * (2 * tail(3, 4) + tail(1, 6))
    flow = sum(y * z / (y + z) for y, z in out.values())
    assert flow <= ag + ga
    return n**5


def all_same(x):
    return len(set(x)) == 1


def reset_exact(n, k):
    # P=(I+Pi)/2 on a circle of 2k integer steps. Compute the entire
    # alternating kernel and stationary bridge flows with integer weights.
    a, b = n + 1, 1
    states = list(product(range(n), repeat=k))
    size = len(states)
    eq = [int(all_same(e)) for e in states]
    j = [[0] * size for _ in states]
    omitted = [defaultdict(lambda: [0, 0]) for _ in range(2 * k)]
    aa = a * a + (n - 1) * b * b
    ab = 2 * a * b + (n - 2) * b * b
    z = (2 * n) ** (2 * k) + (n - 1) * n ** (2 * k)
    den2 = (2 * n) ** 2 + (n - 1) * n**2
    den4 = (2 * n) ** 4 + (n - 1) * n**4
    assert aa**2 * den2 <= 2 * a**2 * den4
    assert ab**2 * den2 > 2 * b**2 * den4
    for i, e in enumerate(states):
        for h, o in enumerate(states):
            word = tuple(x for pair in zip(e, o) for x in pair)
            weight = prod(a if first == second else b
                          for first, second in zip(word, word[1:] + word[:1]))
            j[i][h] = weight
            for r in range(2 * k):
                omitted[r][word[:r] + word[r + 1:]][eq[i]] += weight
        assert sum(j[i]) == prod(aa if x == y else ab for x, y in zip(e, e[1:] + e[:1]))
    marg = list(map(sum, j))
    assert sum(marg) == z and marg == list(map(sum, zip(*j)))
    count = sum(x * y for x, y in zip(marg, eq))
    both = sum(row[h] for i, row in enumerate(j) for h in range(size) if eq[i] and eq[h])
    assert count == n * aa**k
    assert both == n * (a ** (2 * k) + (n - 1) * b ** (2 * k))
    assert all(sum(marg[i] for i, e in enumerate(states) if e[0] == x and eq[i]) * n
               == count for x in range(n))
    disagree = F(2 * (count - both), z)
    cond = F(0)
    for h in range(size):
        amount = sum(j[i][h] for i in range(size) if eq[i])
        cond += F(amount * (marg[h] - amount), marg[h] * z)
    assert 0 < cond <= disagree
    single = sum(F(x * y, (x + y) * z * 2 * k)
                 for tab in omitted for x, y in tab.values())
    assert cond / (2 * k) <= single <= cond / 2
    # For small exact matrices, verify the uniform minorization of the
    # (k+1)-st power of the reversible return operator, not just positivity.
    if size <= 16:
        fwd = [[F(w, marg[i]) for w in row] for i, row in enumerate(j)]
        rev = [[F(j[i][h], marg[h]) for i in range(size)] for h in range(size)]
        two = mm(fwd, rev)
        assert all(sum(row) == 1 for row in two)
        assert all(marg[i] * two[i][h] == marg[h] * two[h][i]
                   for i in range(size) for h in range(size))
        many = two
        for _ in range(k):
            many = mm(many, two)
        delta = F((n - 1) * b * b, aa)
        assert min(map(min, many)) * size >= delta / 10
    return size**2


def spectrum(levels):
    """Normalize the *actual* thermal table and bisect F(t)=2X."""
    def heat(t):
        return sum(count * (-energy * t).exp() for count, energy in levels)

    a = heat(1)
    x = a * a / heat(2)
    c = (x / a).ln()
    v = sum(count * u * (u - 1) ** 2 for count, energy in levels
            for u in [(c - energy).exp()])
    left, right = Decimal(2), (2 * x).ln() / c
    assert c > 0 and left < right
    for _ in range(224):
        t = (left + right) / 2
        if (c * t).exp() * heat(t) > 2 * x:
            right = t
        else:
            left = t
    t = (left + right) / 2
    assert abs((c * t).exp() * heat(t) / x - 2) < Decimal("1e-55")
    return heat, x, c, v, t


def reset_asymptotics():
    b = Decimal(2).ln()
    rows = []
    for power in (6, 12, 24, 40):
        n = Decimal(10) ** power
        heat, x, c, v, t = spectrum(((1, Decimal(0)), (n - 1, b)))
        assert abs(x - n) < 2 and abs(c - b) * n < 4 and v < 3
        for k in (2, 3, 5, 8):
            q = (-b * t / (2 * k)).exp()
            a, off = q + (1 - q) / n, (1 - q) / n
            diag2 = a * a + (n - 1) * off * off
            off2 = 2 * a * off + (n - 2) * off * off
            base = (-b).exp()
            diag1, off1 = base + (1 - base) / n, (1 - base) / n
            assert abs((diag2 - off2) - q * q) < Decimal("1e-67")
            if t >= 2 * k:
                ref = 2 * heat(2 * t / k) / heat(2)
                assert (diag2 / diag1) ** 2 <= ref < (off2 / off1) ** 2
            p = n * diag2**k / heat(t)
            both = n * (a ** (2 * k) + (n - 1) * off ** (2 * k)) / heat(t)
            disagreement = 2 * (p - both)
            delta = (-n.ln() * (1 - Decimal(1) / k)).exp()
            ratio = disagreement / (k * delta)
            assert 0 < disagreement < 1 and 0 < p < 1
            if power == 40:
                assert abs(ratio - 1) < Decimal("0.01")
            rows.append((power, k, p, disagreement, ratio))
    return rows


def two_blocks():
    b = Decimal(2).ln()
    omega = Decimal("1.3")
    rows = []
    for power in (6, 12, 24, 40):
        n = Decimal(10) ** power
        gamma = omega / n.ln()
        bulk = b + gamma / 2
        heat, x, c, v, t = spectrum(((1, Decimal(0)), (1, gamma), (2 * n - 2, bulk)))
        assert abs(x - 2 * n) < 10 and v < 8
        assert abs(c - bulk) * n < 5
        for m in (2, 3, 4, 5):
            s = t / m

            def values(length):
                low = (-gamma * length).exp()
                high = (-bulk * length).exp()
                same, cross = (1 + low) / 2, (1 - low) / 2
                return (high + (same - high) / n, (same - high) / n,
                        cross / n, same, cross)

            a, off, cross, same_mass, cross_mass = values(s)
            a1, off1, cross1, _, _ = values(Decimal(1))
            ref = 2 * heat(2 * s) / heat(2)
            assert (a / a1) ** 2 <= ref < min((off / off1) ** 2, (cross / cross1) ** 2)
            # On this orbit table the accepted part of C5 is diagonal.
            hs2 = 2 * n * ((same_mass / n) ** 2
                           + (n - 1) * (off - same_mass / n) ** 2)
            assert hs2 * (c * s).exp() < 5
            high0 = (n - 1) * off + n * cross
            high1 = (n - 1) * off - n * cross
            failed = high0**m + high1**m + 2 * (n - 1) * (-off)**m
            passed = 2 * n * a**m
            z = heat(t)
            mixed = 1 - (failed + passed) / z
            assert 0 <= mixed <= 10 * m * (m - 1) * (-c * s).exp()
            assert abs(passed / z - Decimal("0.5")) < 20 * m * (c * s).exp() / x

            # TV on full marks, including the colors within each block.
            # Under the proposed finite-state loop the colors are independent.
            tv = mass = target = Decimal(0)
            for word in product(range(2), repeat=m):
                h = sum(i == j for i, j in zip(word, word[1:] + word[:1]))
                admissible = ((n - 1) ** m + (-1)**m * (n - 1)
                              if h == m else n ** (m - h) * (n - 1)**h)
                uniform_fraction = admissible / n**m
                prob = admissible * off**h * cross**(m - h) / failed
                approx = (same_mass**h * cross_mass**(m - h)
                          / (1 + (-gamma * t).exp()))
                tv += (abs(prob - approx * uniform_fraction)
                       + approx * (1 - uniform_fraction)) / 2
                mass += prob
                target += approx
            assert abs(mass - 1) < Decimal("1e-60")
            assert abs(target - 1) < Decimal("1e-60")
            assert 0 <= tv <= 5 * m * (-c * s / 2).exp()
            rows.append((power, m, passed / z, failed / z, tv, gamma * t))
    return rows


def main():
    rng = Random(11820261215)
    totals = defaultdict(int)
    for n in range(2, 7):
        for rep in range(8):
            stats = kernel_checks(n, rng, n <= 4 and rep < 4)
            for key, value in stats.items():
                totals[key] += value
    pairs = [(n, k) for n in range(2, 6) for k in (2, 3)] + [(2, 4), (3, 4)]
    words = sum(reset_exact(n, k) for n, k in pairs)
    with localcontext() as ctx:
        ctx.prec = 80
        reset = reset_asymptotics()
        blocks = two_blocks()
    print("Exact rational kernel checks:", dict(totals))
    print(f"Exact reset loops: {words} words on {len(pairs)} tables")
    print(f"Decimal checks: {len(reset)} reset and {len(blocks)} two-block tables")
    print("N=10^40, k, D_k / (k N^(-1+1/k))")
    for power, k, _, _, ratio in reset:
        if power == 40:
            print(k, f"{ratio:.10f}")
    print("Two-block, m=4, log10 N, P(pass), P(fail), TV, gamma*T")
    for power, m, passed, failed, tv, gamma_t in blocks:
        if m == 4:
            print(power, f"{passed:.10f}", f"{failed:.10f}", f"{tv:.4e}", f"{gamma_t:.8f}")
    print("All assertions passed.")


if __name__ == "__main__":
    main()
