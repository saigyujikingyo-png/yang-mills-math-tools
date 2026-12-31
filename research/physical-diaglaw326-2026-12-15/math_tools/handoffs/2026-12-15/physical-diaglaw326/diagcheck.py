"""Exact finite checks for Diag.md. No files, network or third-party packages."""

from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def combine(i, a, j, b):
    return tuple(i * x + j * y for x, y in zip(a, b))


def lattice_checks():
    count = 0
    for s, k in product((Q(2, 7), Q(1), Q(8, 5), Q(1403, 11)), range(1, 128)):
        a, b = (s / 2, s / 2), (-k * s / 2, k * s / 2)
        c = combine(k, a, 1, b)
        assert c == (0, k * s) and a[1] / c[1] == Q(1, 2 * k)
        assert determinant(a, b) == determinant(a, c) == s * s * k / 2
        d, e = (s, -s), (s * k, s * k)
        f = combine(-k, d, 1, e)
        assert f == (0, 2 * k * s) and d[1] / f[1] == -Q(1, 2 * k)
        assert determinant(d, e) == determinant(d, f) == 2 * s * s * k
        count += 1
    return count


def grid_checks():
    count = 0
    tiny = Q(1, 10**14)
    for u, n, delta in product((Q(23, 7), Q(75), Q(7001, 19)),
                               (1, 2, 3, 11, 103, 10**8),
                               (0, tiny, Q(1, 2), 1 - tiny)):
        v = (n + delta) * u
        k = v // u
        step = k * u
        assert k == n and v / 2 < step <= v and 1 <= v / step < 2
        area = u * v / 2
        for j in range(1, 19):
            assert area / 2 < j * step * u / 2 <= j * area
            assert (u / 2) / (j * step) == Q(1, 2 * j * k)
            count += 1
        a, b = (u / 2, v / 2), (0, v)
        c = combine(2, a, -1, b)
        assert c == (u, 0) and combine(2, a, -1, c) == b
        assert determinant(a, b) == determinant(a[::-1], c[::-1]) == area
    return count


def interpolate(points):
    """Newton differences, then expand into ascending monomial coefficients."""
    x = sorted(points)
    d = [points[t] for t in x]
    for size in range(1, len(x)):
        for i in range(len(x) - 1, size - 1, -1):
            d[i] = (d[i] - d[i - 1]) / (x[i] - x[i - size])
    poly = [d[-1]]
    for i in range(len(x) - 2, -1, -1):
        nxt = [Q()] * (len(poly) + 1)
        nxt[0] = d[i]
        for j, value in enumerate(poly):
            nxt[j] -= x[i] * value
            nxt[j + 1] += value
        poly = nxt
    return poly


def check_fractional_power(p, q, offset, inputs):
    # t = r^q - eta gives exact (t + eta)^(p/q) = r^p.
    eta = offset**q
    m = len(inputs)
    points = {r**q - eta: r**p for r in inputs}
    poly = interpolate(points)
    assert len(poly) == len(points)
    for t, value in points.items():
        assert 0 <= t <= 2
        # Verify both sides of the smoothing bound by raising to the q-th power.
        assert max(Q(), value - 6 * eta)**q <= t**p <= value**q
        assert sum(a * t**j for j, a in enumerate(poly)) == value
    norm = sum(map(abs, poly))
    assert norm <= 9 * 3**m * eta**(1 - m)
    x = [r**q - eta for r in inputs]
    signs = [1] * (m // 2) + [-1] * (m // 2)
    moments = [sum(s * t**j for s, t in zip(signs, x)) for j in range(m + 1)]
    assert moments[0] == 0
    signed = sum(s * r**p for s, r in zip(signs, inputs))
    assert signed == sum(a * b for a, b in zip(poly, moments))
    assert abs(signed) <= norm * max(map(abs, moments[1:]))


def interpolation_checks():
    rng = Random(470)
    count = 0
    for q in range(1, 6):
        for p in range(q, 2 * q + 1):
            if gcd(p, q) != 1:
                continue
            for k, h in product(range(1, 5), (2, 7, 1000)):
                r0 = Q(1, h)
                tiny = Q(1, 10**14)
                pool = (r0, r0 + tiny, Q(2, 3), Q(1), 1 + tiny, Q(11, 10))
                cases = [
                    [r0] * (2 * k),
                    [r0] * k + [r0 + tiny] * k,
                    [Q(1) + i * tiny for i in range(2 * k)],
                    [r0 + i * tiny for i in range(2 * k)],
                    [rng.choice(pool) for _ in range(2 * k)],
                ]
                for inputs in cases:
                    check_fractional_power(p, q, r0, inputs)
                    count += 1
    return count


def precision_checks():
    count = 0
    for k, a, t in product(range(1, 15), range(1, 13), (2, 31, 103)):
        m = 2 * k
        eta = Q(1, t)**(a + 1)
        assert eta**(1 - m) * Q(1, t)**(m * (a + 1)) == eta
        step = Q(1, t)**(a + 3)
        assert Q(1, t)**(2 * a + 4) / step == t**2 * step == eta
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks require assertions. Run without -O.")
    results = {fn.__name__: fn() for fn in
               (lattice_checks, grid_checks, interpolation_checks, precision_checks)}
    print(results)
    print("passed", sum(results.values()))
