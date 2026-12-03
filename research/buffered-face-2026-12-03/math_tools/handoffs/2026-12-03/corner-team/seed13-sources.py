#!/usr/bin/env python3
"""Independent finite checks of the strip lemma. Python 3 standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, cos, exp, fsum, log, pi, sin, sqrt


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def square(a):
    return [[dot(row, col) for col in a] for row in a]


def roll(v, h):
    h %= len(v)
    return v[-h:] + v[:-h]


def conjugate(n, h):
    vectors = list(product((-1, 1), repeat=n))
    lookup = {v: i for i, v in enumerate(vectors)}
    return vectors, [lookup[roll(v, h)] for v in vectors]


def ising(n, beta):
    states, _ = conjugate(n, 0)
    horizontal = [dot(x, roll(x, 1)) for x in states]
    return [[exp(beta * (dot(x, y) + (horizontal[i] + horizontal[j]) / 2))
             for j, y in enumerate(states)] for i, x in enumerate(states)]


def shift_partition(n, shift, beta):
    """Time length 2, spatial width n. Two vertical bonds per column."""
    a = ising(n, beta)
    _, perm = conjugate(n, shift)
    return fsum(dot(row, a[perm[i]]) for i, row in enumerate(a))


def info(joint):
    n = len(joint)
    rows = [fsum(t) for t in joint]
    cols = [fsum(t) for t in zip(*joint)]
    return fsum(joint[i][j] * log(joint[i][j] / (rows[i] * cols[j]))
                for i in range(n) for j in range(n) if joint[i][j] > 0)


def compare_ising(beta):
    """Test the direction of the trace bounds and conditional Gram estimate."""
    sites, perm = conjugate(4, 1)
    s = ising(4, beta)
    v = square(s)
    dim = range(len(v))
    q = [dot(row, row) for row in v]
    z, zhalf = fsum(q), fsum(v[i][i] for i in dim)
    marginal = [w / z for w in q]
    p = 2 * log(zhalf) - log(z)
    r = fsum(dot(v[i], v[perm[i]]) for i in dim) / z
    zd = shift_partition(8, 2, beta)
    zm = shift_partition(8, 0, beta)
    assert z <= zd * (1 + 1e-12) and zd <= zm * (1 + 1e-12)
    assert zm <= zhalf ** 2 * (1 + 1e-12)

    law = [[v[i][j] ** 2 / z for j in dim] for i in dim]
    aff = fsum(sqrt(law[i][j] * law[i][perm[j]]) for i in dim for j in dim)
    assert abs(aff - r) < 1e-13
    # W = S^2 / sqrt(Z pi_i pi_j), psi_i = v_i tensor v_i with v_i a row of S.
    feat = [[x * y / (sqrt(z) * marginal[i]) for x in s[i] for y in s[i]]
            for i in dim]
    b = [sqrt(dot(t, t)) for t in feat]
    assert abs(dot(b, marginal) - exp(p / 2)) < 1e-12
    groups = [[i for i in dim if sites[i][0] == x] for x in (-1, 1)]
    groupmass = [fsum(marginal[i] for i in g) for g in groups]
    gaps = []
    for k in range(1, 6):
        coeff = [(-1) ** j * comb(k, j) for j in range(k + 1)]
        shifts = [list(dim)]
        for _ in range(k):
            shifts.append([perm[i] for i in shifts[-1]])
        graw = [[fsum(c * feat[sh[i]][a] for c, sh in zip(coeff, shifts))
                 for a in range(len(feat[i]))] for i in dim]
        braw = [fsum(abs(c) * b[sh[i]] for c, sh in zip(coeff, shifts)) for i in dim]

        def average(values):
            return [fsum(marginal[i] * values[i] for i in g) / m
                    for g, m in zip(groups, groupmass)]

        f = list(zip(*(average(t) for t in zip(*feat))))
        g = list(zip(*(average(t) for t in zip(*graw))))
        w, u = average(b), average(braw)
        assert all(sqrt(dot(t, t)) <= cap + 1e-12 for t, cap in zip(f + g, w + u))
        norm, paired, exact = 0.0, 0.0, 0.0
        for l, ig in enumerate(groups):
            for m, jg in enumerate(groups):
                mass = groupmass[l] * groupmass[m]
                density = dot(f[l], g[m])
                physical = fsum(c * law[i][sh[j]] for i in ig for j in jg
                                for c, sh in zip(coeff, shifts))
                assert abs(mass * density - physical) < 1e-12
                norm += abs(physical)
                paired += physical * density / (w[l] * u[m])
                exact += mass * density ** 2 / (w[l] * u[m])
        assert abs(paired - exact) < 1e-12
        assert norm ** 2 <= 2 ** k * exp(p) * paired + 1e-11
        gaps.append(norm)
    coarse = [[fsum(law[i][j] for i in ig for j in jg) for jg in groups]
              for ig in groups]
    lost = info(law) - info(coarse)
    assert lost >= -1e-12
    kl = fsum(w * log(w * zhalf / v[i][i]) for i, w in enumerate(marginal))
    assert lost <= p - 2 * kl - info(coarse) + 1e-12
    # The enlarged strip contains site 0 and its image under the pullback.
    labels = [(x[0], x[-1]) for x in sites]
    enlarged = [[i for i in dim if labels[i] == a] for a in sorted(set(labels))]
    diff = fsum(abs(fsum(law[i][j] - law[i][perm[j]] for i in ig for j in jg))
                for ig in enlarged for jg in enlarged)
    assert 1 - r <= diff / 2 + 2 * sqrt(2 * max(0, lost)) + 1e-12
    print(f"Ising beta={beta:.2f} p={p:.7f} R={r:.7f} Zd/Z={zd/z:.7f}"
          f" L1(strip)={gaps[0]:.7f} lost={lost:.7f}")


def interpolation():
    # Evaluation at 1 minus evaluation at -1 on the symmetric odd grid.
    checks, largest = 0, 0.0
    for r in (1, 2, 3, 4, 8, 16, 32):
        for d in (3, 5, 11):
            grid = [d * (2 * j + 1) for j in range(r)]
            weights = []
            for x in grid:
                coef = Fraction(1, x)
                for y in grid:
                    if y != x:
                        coef *= Fraction(1 - y * y, x * x - y * y)
                weights.append(coef)
            l1 = float(2 * sum(map(abs, weights)))
            assert l1 <= pi / d
            largest = max(largest, d * l1)
            for power in range(2 * r):
                lhs = sum(c * (x ** power - (-x) ** power) for c, x in zip(weights, grid))
                assert lhs == 1 - (-1) ** power
                checks += 1
    print(f"Odd grid {checks} exact monomial identities, max d*L1={largest:.9f} <= pi")


def hidden(m, c=2.0):
    # a=1/m, h=m, r=2m. At time N the transfer is the cyclic heat kernel.
    r = 2 * m
    full = [exp(-c * (r / pi * sin(pi * j / r)) ** 2) for j in range(r)]
    z = fsum(full)
    p = 2 * log(fsum(sqrt(w) for w in full)) - log(z)
    rho = fsum((-1) ** j * w for j, w in enumerate(full)) / z
    conv = [fsum(sqrt(w) * cos(2 * pi * j * x / r) for j, w in enumerate(full)) / r
            for x in range(r)]
    assert abs(fsum(x * x for x in conv) * r - z) < 1e-11
    aff = fsum(conv[i] * conv[(i + m) % r] for i in range(r)) * r / z
    assert abs(aff - rho) < 1e-11
    # The two B variables are uniform. Their difference has these weights.
    prob = [r * x * x / z for x in conv]
    mutual = fsum(x * log(r * x) for x in prob if x > 0)
    return p, rho, mutual


def check_code():
    for n, r, width in ((4, 4, 2), (6, 3, 4), (8, 2, 6)):
        counts = Counter()
        for a in product(range(r), repeat=n):
            if sum(a) % r != 1:
                continue
            b = sum(i * x for i, x in enumerate(a)) % r
            assert sum(i * x for i, x in enumerate(roll(a, 1))) % r == (b + 1) % r
            counts[(b, a[:width])] += 1
        assert len(counts) == r ** (width + 1)
        assert set(counts.values()) == {1}
    for m in (2, 8, 32, 128, 512):
        p, rho, mutual = hidden(m)
        assert 0 < rho < 0.58 and 0 < p < 2 and mutual > 0.1
        print(f"Hidden m={m:3d} p={p:.9f} R={rho:.9f} lost={mutual:.9f}")


if __name__ == "__main__":
    for coupling in (0.2, 0.44, 0.65):
        compare_ising(coupling)
    interpolation()
    check_code()
