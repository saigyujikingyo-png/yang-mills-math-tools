#!/usr/bin/env python3
"""Finite checks for DG1–73. Standard library only. No external data."""
from itertools import product, combinations
from math import (pi, sin, cos, sqrt, exp, expm1, log, ceil, fsum,
                  asin, asinh, sinh)
from pathlib import Path
from random import Random
import re


def close(got, expected, tol=3e-11):
    assert abs(got - expected) <= tol * (1 + abs(expected)), (got, expected)


def check_page():
    page = Path(__file__).resolve().with_name("README.md")
    doc = page.read_text(encoding="utf-8")
    tags = [int(v) for v in re.findall(r"\\tag\{DG(\d+)\}", doc)]
    assert tags == list(range(1, 74)), tags
    links = re.findall(r"\[[^\]\n]*\]\(([^)\n]+)\)", doc)
    for link in links:
        assert "://" not in link and (page.parent / link.split("#")[0]).is_file(), link
    tex = doc.replace(r"\\", " ")
    for left, right in (("[", "]"), ("(", ")")):
        assert tex.count("\\" + left) == tex.count("\\" + right)
    for env in ("aligned", "gathered", "array"):
        assert tex.count(r"\begin{" + env + "}") == tex.count(r"\end{" + env + "}")
    print(f"page        {len(tags)} formulae, {len(links)} relative links")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(a, b):
    cols = tuple(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def power(matrix, n):
    result = [[int(i == j) for j in range(len(matrix))] for i in range(len(matrix))]
    while n:
        if n % 2:
            result = multiply(result, matrix)
        n //= 2
        if n:
            matrix = multiply(matrix, matrix)
    return result


def tr(m):
    return fsum(row[i] for i, row in enumerate(m))


def inverse_pair(a):
    return min(tuple(j % 3 for j in a), tuple(-j % 3 for j in a))


ZERO = (0, 0, 0)
H = tuple(product(range(3), repeat=3))
PAIR = tuple(a for a in H if a != ZERO and a == inverse_pair(a))


def check_three():
    mat = [[int(dot(a, b) % 3 != 0) for b in PAIR] for a in PAIR]
    assert len(mat) == 13
    gram = multiply(list(zip(*mat)), mat)
    assert all(sum(row) == 9 for row in mat)
    for i, j in product(range(13), repeat=2):
        assert gram[i][j] == 6 + 3 * int(i == j)
        assert 13 * gram[i][j] - 81 == 3 * (13 * int(i == j) - 1)
    tested = 0
    for selected in combinations(range(13), 6):
        base = [1.0 + i / 40 for i in range(13)]
        values = [cos(i + .7) for i in selected]
        logits = [sum(row[j] * x for j, x in zip(selected, values)) for row in mat]
        raw = [b * exp(z) for b, z in zip(base, logits)]
        z = [log(p / sum(raw) / b) for b, p in zip(base, raw)]
        centered = [x - sum(z) / 13 for x in z]
        # (I - 11^T/13)^{-1} on six coordinates equals I + 11^T/7.
        back = [fsum(row[j] * y for row, y in zip(mat, centered)) / 3
                for j in selected]
        for x, v in zip(back, values):
            close(x + sum(back) / 7, v)
        tested += 1
    assert tested == 1716
    print(f"DG51–53     {tested} six-column choices, exact 13 x 13 incidence Gram")


N = 4
RANGE = range(N)
T = tuple(product(range(6), repeat=3))
SPATIAL = len(T)
ACTIVE = tuple(m for m in T if inverse_pair(m) != ZERO)
PAIRS = tuple(product(RANGE, repeat=2))


def one_step(m):
    # A walk with a four-point neutral coordinate. The spatial jumps
    # include a uniform reset and three jumps depending on the neutral site.
    mat = [[0. if i == j else .009 * (1 + (i + j) % 3)
            for j in RANGE] for i in RANGE]
    for i in RANGE:
        shift = fsum(.009 * (1 + (2 * j + i) % 4) *
                     (1 - cos(pi * m[j] / 3)) for j in range(3))
        mat[i][i] = 1 - sum(mat[i]) - .03 * (m != ZERO) - shift
        assert mat[i][i] > sum(mat[i]) / 2
    return mat


def fourier_kernel(blocks, chars, marks):
    out = {}
    for z in T:
        weights = chars[z]
        out[z] = [[fsum(weights[m] * blocks[m][i][j] for m in marks) / SPATIAL
                   for j in RANGE] for i in RANGE]
    return out


def overlap(delta):
    d = abs(delta)
    if d >= 2:
        return 0.
    return (1 - d / 2) * cos(pi * d / 2) + sin(pi * d / 2) / pi


def check_walk():
    char = {z: {m: cos(pi * dot(m, z) / 3) for m in T} for z in T}
    one = {m: one_step(m) for m in T}
    half = {m: power(one[m], 5) for m in T}
    full = {m: multiply(half[m], half[m]) for m in T}
    k1 = fourier_kernel(one, char, T)
    kh = fourier_kernel(half, char, T)
    kernel = fourier_kernel(full, char, ACTIVE)
    assert min(v[i][j] for v in k1.values() for i, j in PAIRS) > -2e-15
    assert min(v[i][j] for v in kh.values() for i, j in PAIRS) > 0
    for i in RANGE:
        close(fsum(v[i][j] for v in k1.values() for j in RANGE), 1.)
    sigma = [fsum(full[m][i][i] for m in ACTIVE) for i in RANGE]
    total = sum(sigma)
    incl = [fsum(full[m][i][i] for m in T) for i in RANGE]
    shares = [{a: fsum(full[m][i][i] for m in ACTIVE if inverse_pair(m) == a)
               / sigma[i] for a in PAIR} for i in RANGE]
    for i in RANGE:
        close(sum(shares[i].values()), 1.)
        norm = fsum(kh[z][i][j] ** 2 for z in T for j in RANGE)
        close(norm, incl[i] / SPATIAL)
        close(kernel[ZERO][i][i], sigma[i] / SPATIAL)
        for tau in H:
            move = {z: tuple((x + 2 * u) % 6 for x, u in zip(z, tau)) for z in T}
            direct = fsum((kh[z][i][j] - kh[move[z]][i][j]) ** 2
                          for z in T for j in RANGE)
            rhs = 2 * sum((1 - cos(2 * pi * dot(a, tau) / 3)) * shares[i][a]
                          for a in PAIR)
            close(direct / norm * incl[i] / sigma[i], rhs)
    norm = {(i, j): sqrt(sigma[i] * sigma[j]) for i, j in PAIRS}
    g = {(i, j): fsum(full[m][i][j] ** 2 /
                      sqrt(full[m][i][i] * full[m][j][j]) for m in ACTIVE)
         / norm[i, j] for i, j in PAIRS}
    for z, (i, j) in product(T, PAIRS):
        uv = SPATIAL * kernel[z][i][j] / norm[i, j]
        assert -1e-12 <= g[i, j] <= 1 + 1e-12
        assert 1 - g[i, j] <= 2 * (1 - uv) + 1e-12
    for i, j in PAIRS:
        d1 = sum(abs(shares[i][a] - shares[j][a]) for a in PAIR)
        assert d1 ** 2 <= 8 * (1 - g[i, j]) + 1e-12
    energy = total - fsum(tr(multiply(one[m], full[m])) for m in ACTIVE)
    radial = total - fsum(one[ZERO][i][j] * norm[i, j] for i, j in PAIRS)
    assert 0 <= radial <= energy
    for k in (0, 1, 2, 5, 20, 100):
        cost = total - SPATIAL * fsum(
            k1[z][i][j] * kernel[z][i][j] * g[i, j] ** k
            for z in T for i, j in PAIRS)
        assert cost <= energy + 2 * k * (energy - radial) + 1e-10
        if not k:
            close(cost, energy)
    hs_jump = fsum(one[ZERO][i][j] * norm[i, j] * 2 * (1 - g[i, j])
                   for i, j in PAIRS)
    assert hs_jump <= 4 * (energy - radial) + 1e-12
    for tau in H:
        shift = tuple(2 * x for x in tau)
        lhs = SPATIAL * tr(kernel[shift])
        rhs = fsum(cos(2 * pi * dot(m, tau) / 3) * tr(full[m]) for m in ACTIVE)
        close(lhs, rhs)
    # A signed seam assembly uses the full complex Fourier phases.
    for m in ((1, 1, 0), (2, 1, 4), (1, 0, 0)):
        for z in ((0, 0, 0), (1, 3, 2), (5, 2, 1)):
            for i, j in PAIRS:
                def term(y):
                    angle = pi * dot(m, y) / 3
                    pos = tuple((v + u) % 6 for v, u in zip(z, y))
                    return complex(cos(angle), -sin(angle)) * kh[pos][i][j]

                got = sum(map(term, T)) / SPATIAL
                close(abs(got), half[m][i][j] / SPATIAL)
                assert abs(half[m][i][j] / SPATIAL) <= 1
    print(f"DG1–16,50   {SPATIAL} shifts, {len(ACTIVE)} marked rows,"
          f" {N * len(H)} wall tests, {SPATIAL * N * N} angular inequalities")
    check_boxes(one, full, total)
    check_pair(one)


def check_boxes(one, full, total):
    # Use a continuously varied position, including points near grid edges.
    counts = 0
    for width in (.35, .19, .10, .05):
        for offset in (.0, .018, .049, .102):
            pos = [x + offset for x in (-.73, -.145, .23, .85)]
            cells = sorted({int(x // width) for x in pos})
            weights = []
            for x in pos:
                row = [max(0., 1 - 4 * max(0., k - x / width, x / width - k - 1))
                       for k in cells]
                length = sqrt(dot(row, row))
                weights.append([h / length for h in row])
            scalar = {(i, j): dot(weights[i], weights[j]) for i, j in PAIRS}
            for row in weights:
                close(dot(row, row), 1)
                assert sum(x > 0 for x in row) <= 2
                assert max(row) >= 2 ** (-.5) - 1e-12
            cost = total - fsum(one[m][i][j] * full[m][i][j] * scalar[i, j]
                                for m in ACTIVE for i, j in PAIRS)
            base = total - fsum(tr(multiply(one[m], full[m])) for m in ACTIVE)
            step = fsum(one[ZERO][i][j] * (pos[i] - pos[j]) ** 2 *
                        sqrt(fsum(full[m][i][i] for m in ACTIVE)
                             * fsum(full[m][j][j] for m in ACTIVE))
                        for i, j in PAIRS)
            assert cost <= base + 64 * step / width ** 2
            counts += 1
    # A disjoint-support localization on each exact Fourier row; test the
    # color-sorted bound by a concrete table of diagonal Gibbs weights.
    rng = Random(4123)
    for size in (7, 13, 37, 100, 125):
        for repeat in range(12):
            eig = sorted((rng.random() + .2) * (j + 1) ** (1 / 3)
                         for j in range(size))
            raw = [exp(-(.2 + repeat / 7) * x) for x in eig]
            idx = [rng.randrange(size) for _ in eig]
            labels = sorted(set(idx))
            masses = [sum(w for w, k in zip(raw, idx) if k == label)
                      for label in labels]
            masses.sort(reverse=True)
            assert sum(x * eig[i] for i, x in enumerate(masses)) <= dot(eig, raw) + 1e-12
            a = sum(p * j ** (1 / 3) for j, p in enumerate(masses, 1))
            w = sum(masses)
            for alpha in (.77, .85, .94):
                exponent = alpha / (3 * (1 - alpha))
                const = 1 + (1 + 1 / (exponent - 1)) ** (1 - alpha)
                bound = const * w ** (4 * alpha - 3) * a ** (3 * (1 - alpha))
                assert sum(p ** alpha for p in masses) <= bound + 1e-11
    print(f"DG17–21     {counts} localization tables and 180 weighted moment tests")


def check_pair(one):
    checks = 0
    nontrivial = 0
    for m in ((1, 1, 0), (2, 1, 4), (1, 0, 0)):
        for t in (4, 10, 23, 42):
            marked = power(one[m], t)
            z = tr(marked)
            zz = tr(multiply(marked, marked))
            e = 1 - tr(multiply(one[m], marked)) / z
            b = [sqrt(row[i]) for i, row in enumerate(marked)]
            f = (0., .08, .90, 2.5)
            jump = fsum(one[ZERO][i][j] * b[i] * b[j] * (f[i] - f[j]) ** 2
                         for i, j in PAIRS) / z
            for r in (.10, .25, .50, 1., 3.):
                loc = [[marked[i][j] * overlap((f[i] - f[j]) / r) / z
                        for j in RANGE] for i in RANGE]
                close(tr(loc), 1)
                prob = fsum(marked[i][j] ** 2 / zz for i, j in PAIRS
                            if abs(f[i] - f[j]) <= 2 * r)
                purity = tr(multiply(loc, loc))
                assert purity <= zz * prob / z ** 2 + 1e-12
                emax = e + pi ** 2 * jump / (8 * r ** 2)
                assert 1 - tr(multiply(one[m], loc)) <= emax + 1e-14
                for s in (1, 3, 8):
                    ks = power(one[m], s)
                    z2s = tr(multiply(ks, ks))
                    corr = tr(multiply(ks, loc))
                    assert max(0., 1 - emax) ** s <= corr + 1e-12
                    assert corr ** 2 <= z2s * purity + 1e-12
                    low = z ** 2 / (zz * z2s) * max(0., 1 - emax) ** (2 * s)
                    assert low <= prob + 1e-12
                    checks += 1
                    nontrivial += low > 1e-7 and prob < 1 - 1e-7
    assert nontrivial
    print(f"DG32–36     {checks} two-wall tests, {nontrivial} with nontrivial bounds")

def determinant(a):
    # Exact fraction-free elimination with row swaps.
    b = [row[:] for row in a]
    sign, previous = 1, 1
    for k in range(len(b) - 1):
        if b[k][k] == 0:
            pivot = next((i for i in range(k+1, len(b)) if b[i][k]), None)
            if pivot is None:
                return 0
            b[k], b[pivot] = b[pivot], b[k]
            sign *= -1
        for i in range(k + 1, len(b)):
            for j in range(k + 1, len(b)):
                value = b[i][j] * b[k][k] - b[i][k] * b[k][j]
                assert value % previous == 0
                b[i][j] = value // previous
        previous = b[k][k]
    return sign * b[-1][-1]


def check_responses():
    rng = Random(67823)
    for k in range(48):
        a = [[rng.randrange(-3, 4) for j in range(7)] for i in range(7)]
        if k % 4 == 0:
            a[-1] = a[2][:]
        d = determinant(a)
        adj = [[(-1) ** (i + j) * determinant(
            [row[:i] + row[i+1:] for r, row in enumerate(a) if r != j])
                for j in range(7)] for i in range(7)]
        lhs = multiply([[d * x for x in row] for row in adj], a)
        assert lhs == [[d * d * int(i == j) for j in range(7)] for i in range(7)]
    # Class functions of two independent S^3 Haar variables. A test of
    # integration by parts with a nonzero extension on the unobserved link.
    order = 36
    nodes = [(cos(pi * j / (order + 1)), 2 * sin(pi * j / (order + 1)) ** 2
              / (order + 1)) for j in range(1, order + 1)]
    close(sum(w for x, w in nodes), 1.)
    err = 0.
    for tau in H:
        a, b, c = ((i + .8) / 2 for i in tau)
        lhs, rhs = [], []
        for (x, wx), (y, wy) in product(nodes, repeat=2):
            weight = wx * wy * exp(a * x * y + b * x + c * y)
            vx, vy = 1 - x * x, (1 + x * y) * (1 - y * y)
            div = -3 * x - 3 * y * (1 + x * y) + x * (1 - y * y)
            neg_derivative = vx * (a * y + b) + vy * (a * x + c)
            lhs.append(weight * (1 + .2 * x + .3 * x ** 2) * (div + neg_derivative))
            rhs.append(-weight * vx * (.2 + .6 * x))
        err = max(err, abs(fsum(lhs) - fsum(rhs)))
        close(fsum(lhs), fsum(rhs))
    # Finite algebra of the quotient derivative with a divergence term.
    for k in range(70):
        f, fp = ([complex(rng.random(), rng.random()) for _ in range(7)]
                 for j in range(2))
        obs = [rng.uniform(-1, 1) for _ in f]
        div = rng.uniform(-1, 1)
        a = sum(abs(x) ** 2 for x in f)
        report = sum(o * abs(x) ** 2 for x, o in zip(f, obs)) / a
        derivative = 2 * sum((o - report) * (x.conjugate() * y).real
                             for x, y, o in zip(f, fp, obs)) / a
        cov = [y + div * x / 2 for x, y in zip(f, fp)]
        rhs = 2 * sum((o - report) * (x.conjugate() * y).real
                      for x, y, o in zip(f, cov, obs)) / a
        close(derivative, rhs)
    print(f"DG22–29     48 exact adjugates, 70 derivatives, 27 Haar identities"
          f" (max error {err:.2e})")


def check_cold():
    quotients, ranks = [], []
    for length in (8., 12., 16., 32., 64.):
        t = 1.
        while t <= length ** 2:
            u = t / length ** 2
            n = ceil(sqrt(48 / u))
            w = [exp(-u * m * m) for m in range(-n, n + 1)]
            z2 = dot(w, w)
            a = 2 / length
            # Integral of k_u^2 on [-a,a] by its Fourier coefficients.
            ret = a / pi + 2 / (pi * z2) * fsum(
                sin(k * a) / k * dot(w[:-k], w[k:]) for k in range(1, 2 * n + 1))
            assert 0 <= ret <= 1 + 1e-12
            # The triangular angle distance can fold onto its other branch.
            prob = ret + (1 - ret) * a / pi
            rank = sum(w) ** 2 / z2
            assert sum(w) <= rank + 1e-12
            assert 1 + 2 * int(length / sqrt(t)) <= exp(1.) * sum(w)
            quotients.append(prob * sqrt(t))
            ranks.append(rank * sqrt(t) / length)
            # Mean-square jump of the unwrapped triangular report.
            jump = 16 * length ** 2 / pi ** 2 * fsum(
                -expm1(-k * k / length ** 2) / k ** 4 for k in range(1, 4000, 2))
            assert 0 < jump <= 2
            t *= 2
    assert .5 < min(quotients) <= max(quotients) < 3
    assert 1 < min(ranks) <= max(ranks) < 4
    print(f"DG44,54–55  {len(quotients)} dyadic tests, sqrt(t) p={min(quotients):.5f}"
          f"..{max(quotients):.5f}, sqrt(t) R/L={min(ranks):.5f}..{max(ranks):.5f}")


def check_records():
    accepted, checked = 0, 0
    for mass in (1e-3, .05, .5):
        def a(t):
            return t ** (-.5) + mass * exp(-t / 5000) + .0003

        def minus_log_prime(t):
            return (.5 * t ** (-1.5) + mass / 5000 * exp(-t / 5000)) / a(t)

        record = 0.
        for k in range(160):
            t = 2 ** (k / 4)
            if sqrt(t) * a(t) < record:
                continue
            record = sqrt(t) * a(t)
            if t < 4:
                continue
            accepted += 1
            assert t * minus_log_prime(t) <= log(2.) + 1e-12
            for j in range(11):
                r = (1 / sqrt(t)) * (sqrt(t) / 2) ** (j / 10)
                s = r * r * t
                lower = a(t) / a(2 * s) * exp(-2 * s * (minus_log_prime(t)
                                                            + 1 / (t * r * r)))
                assert lower >= r * sqrt(2) * exp(-2 - log(2) / 2) - 1e-12
                checked += 1
    print(f"DG37–40     {accepted} record times, {checked} simultaneous scales")


def check_peak():
    cases = 0
    for n, d in product((12, 16, 26, 55), (0., 2., 11., 64., 160.)):
        length = 8 * n
        neg, pos = 0., 0.
        for j in range(-3 * length, 3 * length + 1):
            w = (j * j - d) / length ** 2
            x = exp(-w)
            y = -n * n * expm1(-w)
            if y == 0:
                f = 1.
            elif y < 0:
                f = (sinh(n * asinh(sqrt(-y) / n)) / sqrt(-y)) ** 2
                assert f >= 1 - 1e-12
            else:
                f = (sin(n * asin(sqrt(y) / n)) / sqrt(y)) ** 2
                assert f <= min(1., 1 / y) + 1e-12
            if y < 0:
                neg += -y * f * f * x ** 4
            else:
                pos += y * f * f * x ** 4
        assert neg >= d / 64 - 1e-12
        assert pos <= 100 * (1 + sqrt(d))
        cases += 1
    print(f"DG45–47     {cases} shifted-window tests of both Fejer estimates")



def check_dyadic():
    from fractions import Fraction as Q
    cases = 0
    for denominator in (5, 6, 17, 32):
        for j in range(0, denominator + 6):
            x = Q(j, denominator)
            f = {1: Q(1)}
            d = {}
            for k in (1, 2, 4, 8, 16, 32, 64):
                d[k] = (x - 1) * f[k] ** 2
                f[2*k] = f[k] + k*k*d[k]
                if k >= 2:
                    h = k*k*(d[k] - d[k//2])
                    assert h == (k*k*(1-x))**2 / 4 * f[k//2]**2 * (f[k//2] + f[k])
                    assert h >= 0
                    if x <= 1:
                        assert d[k] - d[k//2] <= f[k//2] / (k//2)**2
                        assert 0 <= f[k] <= f[k//2] <= 1
                    else:
                        assert h >= (k*k*(1-x))**2/2
                    cases += 1
            for n in (2, 4, 8, 16, 32, 64):
                mixed = sum(Q(k, n)**3 * f[k] for k in f if k <= n)
                assert mixed > 0
                if x < 1:
                    assert mixed <= 2 * min(1, 1 / (n*n*(1-x)))
                if x > 1:
                    assert mixed <= 2 * f[n] and f[n]**2 <= 8 * f[2*n]
    print(f"DG56–71     {cases} exact dyadic differences with both signs of 1-x")


def mixed_weight(n, energy_excess):
    # Compute exp(g*s0) times DG65 weight with s0=2.
    y = -expm1(-energy_excess)
    result, scale = 0., 1
    while scale <= n:
        if y == 0:
            f = 1.
        elif y > 0:
            f = (sin(scale * asin(sqrt(y))) / (scale * sqrt(y))) ** 2
        else:
            f = (sinh(scale * asinh(sqrt(-y))) / (scale * sqrt(-y))) ** 2
        result += (scale / n) ** 3 * f
        scale *= 2
    return exp(-2 * energy_excess) * result


def rank(weights):
    return fsum(weights) ** 2 / dot(weights, weights)


def check_edge_profiles():
    # Only a check of the window estimates and rank manipulations.
    # No signed CB26 identity for this artificial family is asserted.
    g = 2.
    peak_errors = []
    ratios, critical = [], []
    for k in range(3, 10):
        n, mult = 2 ** k, 2 * k
        length = 8 * n

        def energy_excess_scaled(x):
            v = g + x / length ** 2
            e = sqrt(v*v + (2*pi/length)**2)
            return x + 4*pi*pi/(e + v)

        # The physical energy varies by O(L^{-2}) in the boundary layer.
        cluster = [x / sqrt(mult) for x in (1, -1)] * k
        close(sum(cluster), 0)
        close(dot(cluster, cluster), 1)
        levels = cluster + [j*j for j in range(-length, length + 1)]
        scaled = [energy_excess_scaled(x) for x in levels]
        for rho in (.125, .4, 1.):
            weights = [exp(-rho * x) for x in scaled]
            mass = exp(2*pi*pi*rho/g) * fsum(weights)
            assert 0 <= mass - mult < 12
            peak_errors.append(abs(rank(weights) - mult))
        w = [mixed_weight(n, x / length ** 2) for x in scaled]
        critical.append(rank(w) - mult)
        # A fourth-root edge cumulative, larger than the critical square root.
        heavy = [energy_excess_scaled(j ** 4 / length ** 2)
                 for j in range(-length, length + 1)]
        w = [mixed_weight(n, x / length ** 2) for x in heavy]
        ratios.append(rank(w) / sqrt(length))
        assert .5 < rank([exp(-x) for x in heavy]) / sqrt(length) < 4
        for deficit in (.1, 2., 11., 100.):
            delta = 1 + deficit
            relative = [energy_excess_scaled(x) - energy_excess_scaled(-deficit)
                        for x in levels]
            shifted = [1.] + [exp(-x / delta) for x in relative]
            assert rank(shifted) >= exp(-1) * (mult + 1)
    assert max(peak_errors) < 15 and all(0 < c < 150 for c in critical)
    assert 1 < min(ratios) and max(ratios) < 40
    print(f"DG62–73     {len(peak_errors)} profile tests, max cold rank offset"
          f" {max(peak_errors):.5f}, heavy polynomial rank/sqrt(L)="
          f"{min(ratios):.5f}..{max(ratios):.5f}")

if __name__ == "__main__":
    check_page()
    check_three()
    check_walk()
    check_responses()
    check_records()
    check_peak()
    check_cold()
    check_dyadic()
    check_edge_profiles()
