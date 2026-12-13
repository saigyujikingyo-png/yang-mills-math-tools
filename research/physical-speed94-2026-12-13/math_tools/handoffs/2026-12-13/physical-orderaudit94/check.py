"""Independent exact finite-kernel checks. Standard library only, no file writes."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
import json
import re


def triangular(p, q):
    return Q((p - q) ** 2, p + q) if p + q else Q(0)


def order(rows):
    """Twice normalization is included here, never in the raw table."""
    a = sum(p for p, _ in rows)
    assert a == sum(q for _, q in rows) > 0
    t = sum(triangular(p, q) for p, q in rows) / (2 * a)
    harmonic = sum(Q(2 * p * q, p + q) for p, q in rows if p + q)
    assert t + harmonic / a == 1
    event = [(p, q) for p, q in rows if p > q]
    if event:
        p, q = (Q(sum(col), a) for col in zip(*event))
        lower = (p - q) ** 2 / ((p + q) * (2 - p - q))
        assert (p - q) ** 2 <= lower <= t
    return t


def test_transfer(matrix):
    # First test matrix is positive definite by strict diagonal dominance.
    # The other is Gram((1,0,1),(1,1,0),(1,1,0)).
    vertices = range(len(matrix))

    @lru_cache(None)
    def K(length, i, j):
        if length == 0:
            return int(i == j)
        return sum(matrix[i][h] * K(length - 1, h, j) for h in vertices)

    def swap(R, l, step):
        def weight(z, x, y):
            return K(l, z, x) * K(step, x, y) * K(R - l - step, y, z)

        return order([(weight(z, x, y), weight(z, y, x))
                      for z, x, y in product(vertices, repeat=3)])

    def move(R, l, d, step, v, tilt=Q(1)):
        # x0 -> x1 -> y1 -> y0 -> x0. Both bands may have positive width.
        w = R - l - d - step
        assert 0 <= v <= w
        rows = []
        identity = Q(0)
        for i, j, k, m in product(vertices, repeat=4):
            band = K(v, m, i) * K(w - v, j, k)
            if not band:
                continue
            a, b = K(l, i, j), K(l + step, i, j)
            c, e = K(d, k, m), K(d + step, k, m)
            rows.append((band * a * e, band * b * c))
            left = (b * c - a * e) * (
                (tilt * b - a) / (tilt * b + a) - (tilt * e - c) / (tilt * e + c))
            right = 2 * (b * c - a * e) ** 2 / (
                a * c / tilt + a * e + b * c + tilt * b * e)
            assert left == right
            identity += band * left
        assert sum(p for p, _ in rows) == sum(K(R, i, i) for i in vertices)
        return order(rows), identity / sum(p for p, _ in rows)

    def anchored(R, l, step, s, z):
        c, m = R - l - step, R - 2 * l - step
        Z = K(R, z, z)
        near, far = [], []
        coeff_n, coeff_f = Counter(), Counter()
        vn = vf = Q(0)
        for x, y in product(vertices, repeat=2):
            a, b = K(l, z, x), K(l, z, y)
            u = Q(K(l + step, z, x), a)
            v = Q(K(l + step, z, y), b)
            f, g = (s * u - 1) / (s * u + 1), (s * v - 1) / (s * v + 1)
            p = a * K(step, x, y) * K(c, y, z)
            q = b * K(step, x, y) * K(c, x, z)
            r = a * K(m, x, y) * K(l + step, y, z)
            t = b * K(m, x, y) * K(l + step, x, z)
            near.append((p, q))
            far.append((r, t))
            vn += p * (g - f)
            vf += triangular(r, t) * (1 - f * g) / 2
            # Compare coefficients of each formal log of a positive rational,
            # without using a floating-point logarithm.
            assert Q(r, t) == v / u
            coeff_n[v] += p
            coeff_n[u] -= p
            coeff_f[v] += r
            coeff_f[u] -= r
        assert coeff_n == coeff_f and vn == vf
        assert sum(p for p, _ in near) == sum(p for p, _ in far) == Z
        Tn, Tf, scaled = order(near), order(far), vn / Z
        assert scaled >= 0 and scaled ** 2 <= Tn * (8 * scaled + 4 * Tn)
        assert scaled <= 2 * Tf
        # Test (O5) on the full conditional support. Use a rational function
        # with adjacent increments 2*tanh((log b-log a)/2) <= log b-log a.
        # The sum of these increments still dominates 2*tanh of the total gap.
        ratios = [Q(K(l + step, z, x), K(l, z, x)) for x in vertices]
        values = sorted(set(ratios))
        phi = {values[0]: Q(0)}
        for a, b in zip(values, values[1:]):
            phi[b] = phi[a] + 2 * (b - a) / (b + a)
        diff = tv = Q(0)
        for i, x in enumerate(vertices):
            p = K(l, z, x) * K(c + step, z, x)
            q = K(l + step, z, x) * K(c, z, x)
            diff += phi[ratios[i]] * (q - p)
            tv += abs(q - p)
        assert Tf <= diff / (2 * Z) <= max(phi.values()) * tv / (4 * Z)

    def symmetrized_coefficients(R, l, d, step, v):
        # Formal logarithms of the two ratios on each band, separated by arm.
        w = R - l - d - step
        actual, predicted = Counter(), Counter()
        for i, j, k, m in product(vertices, repeat=4):
            band = K(v, m, i) * K(w - v, j, k)
            a, b = K(l, i, j), K(l + step, i, j)
            c, e = K(d, k, m), K(d + step, k, m)
            diff = band * (b * c - a * e)
            actual[l, Q(b, a)] += diff
            actual[d, Q(e, c)] -= diff
        for arm in (l, d):
            for i, j in product(vertices, repeat=2):
                a, b = K(arm, i, j), K(arm + step, i, j)
                diff = b * K(R - arm - step, i, j) - a * K(R - arm, i, j)
                predicted[arm, Q(b, a)] += diff
        assert actual == predicted

    even, odd = 0, 0
    for R in (8, 12, 16, 20):
        L = R // 2
        for l in range(1, L):
            step = L - l
            D = [move(R, l, l, step, v)[0] for v in range(step + 1)]
            assert D == D[::-1] and D[0] == swap(R, l, step)
            assert all(2 * y >= x + z for x, y, z in zip(D, D[1:], D[2:]))
            assert min(D) == D[0] and max(D) <= 2 * D[0]
            if step % 2:
                odd += 1  # Also covered by BRIDGE, not by half-step positivity.
            else:
                even += 1

    trials = 0
    for R, l, step, w in ((12, 1, 1, 4), (14, 2, 2, 4),
                          (16, 2, 3, 3), (20, 5, 2, 4)):
        c = R - l - step
        d = c - w
        assert 2 * l + 3 * step <= R and 2 * d + step >= R
        Z = sum(K(R, i, i) for i in vertices)
        T = swap(R, l, step)
        for band in range(w + 1):
            symmetrized_coefficients(R, l, d, step, band)
        for s in (Q(1, 31), Q(1, 3), Q(1), Q(7, 2), Q(29)):
            for z in vertices:
                anchored(R, l, step, s, z)

            def contrast(j, x, y):
                a, b = K(j, x, y), s * K(j + step, x, y)
                return (b - a) / (b + a)

            def V(j):
                k = R - j - step
                value = A = B = Q(0)
                for x, y in product(vertices, repeat=2):
                    a, b = K(j, x, y), K(j + step, x, y)
                    p, q = K(k, x, y), K(k + step, x, y)
                    f = contrast(j, x, y)
                    value += f * (b * p - a * q)
                    A += (a + s * b) * (p + s * q) * f ** 2 / s
                    B += (s * b - a) * (s * q - p) / s
                assert 2 * value == A - B
                return value / Z

            v, v1, vd = V(l), V(l + step), V(d)
            assert v >= v1 >= 0 >= vd
            cost = Q(0)
            for z, y in product(vertices, repeat=2):
                centered = Q(0)
                for x in vertices:
                    base = K(l, z, x) * K(step, x, y) * K(c, y, z)
                    lifted = ((K(l, z, x) + s * K(l + step, z, x)) *
                              K(step, x, y) * (K(c - step, y, z) + s * K(c, y, z)) / s)
                    assert lifted >= base
                    err = contrast(l, z, x) - contrast(l + step, z, y)
                    centered += lifted * err
                    cost += lifted * err ** 2
                assert centered == 0
            assert cost / Z == 2 * (v - v1)
            assert v ** 2 <= T * (8 * (v - v1) + 4 * T)
            for band in range(w + 1):
                _, rhs = move(R, l, d, step, band, s)
                assert rhs == v + vd
                trials += 1
    return dict(even=even, odd=odd, tilted_layouts=trials,
                anchor_tilts=4 * 5 * len(matrix), log_layouts=trials // 5)


def test_cut():
    # A periodic two-state chain with positive eigenvalues 4,2.
    R, H, l = 16, 3, 2
    Z = 4 ** R + 2 ** R
    distance = range(5)
    gated = [0] * len(distance)
    joint = [0] * len(distance)
    prob = [0] * len(distance)
    mass = 0
    hit = [0, 0]
    for x in product((-1, 1), repeat=R):
        wt = 3 ** sum(a == b for a, b in zip(x, x[1:] + x[:1]))
        mass += wt

        def pair(t):
            return x[t] * x[t + l]

        def forward(s):
            # Translate the positive band as a whole, keeping its predictor fixed.
            return 2 * pair(s + H - l) - pair(s + 2 * H - l)

        minus = 2 * pair(-H) - pair(-2 * H)
        for s in distance:
            keep = forward(s) <= 0
            prob[s] += wt * keep
            gated[s] += wt * x[0] * x[s] * keep * (minus <= 0)
            # U=(1,1/2), cut AFTER multiplying. Preserve positive products.
            four_y = (2 if x[0] == 1 else 1) * (2 if x[s] == 1 else 1)
            joint[s] += wt * four_y * (four_y <= 2)

        # W=(U-tau_1 U)/2 on signs. F has W on the reflected side only.
        def shifted(t, shift):
            return (x[t] - x[t - 1]) * x[t + l + shift] // 2

        old, new = shifted(0, 0), shifted(0, 1)
        Y = (x[0] - x[-1]) * (x[l] - x[l + 1]) // 4
        assert old - new == 2 * Y
        forecast = 2 * shifted(-H, 0) - shifted(-2 * H, 0)
        for i, value in enumerate((old, new)):
            hit[i] += wt * (forecast - value > 0)

    assert mass == Z and len(set(prob)) == 1
    assert min(gated) > 0
    assert all(y * y <= x * z for x, y, z in zip(gated, gated[1:], gated[2:]))
    assert min(joint) > 0 and joint[1] ** 2 > joint[0] * joint[2]
    assert hit[1] > hit[0]
    return dict(paths=2 ** R, gated=[str(Q(x, Z)) for x in gated],
                joint_first_three=[str(Q(x, 4 * Z)) for x in joint[:3]],
                shifted_hits=[str(Q(x, Z)) for x in hit])


def test_means():
    laws = [((Q(i), Q(1, 3)), (Q(j), Q(2, 3)))
            for i, j in product((1, 2, 5, 9), repeat=2)]
    for u, v in product(laws, repeat=2):
        a = sum(x * p for x, p in u)
        b = sum(y * q for y, q in v)
        left = sum(p * q * triangular(x, y) for x, p in u for y, q in v)
        right = sum(p * triangular(x, b) for x, p in u)
        right += sum(q * triangular(a, y) for y, q in v)
        assert left <= right
    # Equal individual marginals do not ensure an equal joint marginal in (101).
    by_sign = {j: [(a, a ^ j) for a in (0, 1)] for j in (0, 1)}
    assert all(sorted(x[i] for x in by_sign[0]) == sorted(x[i] for x in by_sign[1])
               for i in (0, 1))
    assert set(by_sign[0]).isdisjoint(by_sign[1])
    return len(laws) ** 2


def links():
    count = 0
    for page in Path(__file__).resolve().parent.glob("*.md"):
        for href in re.findall(r"\]\(([^)]+)\)", page.read_text(encoding="utf-8")):
            if "://" not in href:
                assert (page.parent / href.split("#", 1)[0]).is_file(), (page, href)
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    report = {
        "links": links(),
        "positive": test_transfer(((5, 2, 1), (2, 4, 1), (1, 1, 3))),
        "zero_mode": test_transfer(((2, 1, 1), (1, 2, 2), (1, 2, 2))),
        "cut": test_cut(),
        "independent_pairs": test_means(),
    }
    print(json.dumps(report, sort_keys=True))
