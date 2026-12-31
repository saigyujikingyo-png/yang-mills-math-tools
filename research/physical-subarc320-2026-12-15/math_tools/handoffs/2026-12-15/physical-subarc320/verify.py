"""Exact rational checks for the direct nodes, denominator bounds and cuts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, factorial, gcd, prod
from pathlib import Path
import re


def odd_above(bound):
    return 2 * ceil((bound - 1) / 2) + 1


def periods(alpha):
    # The tuples are f, n, c, d, with cn-df=1.
    yield 1, 0, 0, -1
    if alpha == F(1, 2):
        yield -1, 1, 1, 0
    elif alpha < F(1, 3):
        yield -odd_above(1 / (2 * alpha)), 1, 1, 0
    else:
        k = odd_above(2 / (3 * (F(1, 2) - alpha)))
        yield -k, (k - 1) // 2, -2, 1


def check_periods(count):
    for q in range(2, 301):
        for p in range(1, q // 2 + 1):
            if gcd(p, q) != 1:
                continue
            alpha = F(p, q)
            for f, n, c, d in periods(alpha):
                r = f * alpha + n
                assert F(1, q) <= r <= F(1, 2) and abs(f) <= 14 * q * r
                assert f % 2 and c * n - d * f == 1
                # Formal dual lattice. This does not identify any thermal roots.
                for e, g, w in product(range(2), repeat=3):
                    a, z = c * e + d * g, f * e + n * g
                    b, h = w + (f + 1) // 2 * a, 2 * w - g
                    assert 2 * b - c * z - h == a
                    assert (n * a - d * z, c * z - f * a, b - (f + 1) // 2 * a) == (e, g, w)
                    assert h % 2 == g % 2
                count["primitive_and_dual"] += 1


def check_cut(count, alpha, eta, l, j, x, y):
    q = alpha.denominator
    a = pow(l, -1, j)
    b = (1 - a * l) // j
    assert a * l + b * j == 1
    # Check both horizontal ends after the same diagonal basis change.
    u, v = y / j, 2 * j * x
    phi = (u - 2 * a * x) / v
    assert u * v == 2 * x * y and j * phi * v + a * v == y
    for e, g in product(range(2), repeat=2):
        assert j * (a * e + b * g) + a * (-j * e + l * g) == g
    ends = []
    for f, n, c, d in periods(alpha):
        r, r0 = f * eta + n, f * alpha + n
        assert abs(r - r0) <= 28 * r0 / y
        t = -f * x / (y * r)
        assert abs(t) <= 16 * q / y
        ends.append(t)
        # C and A in the diagonal basis. Convert back after stretching.
        def ordinary(i, k):
            m, h = l * i + j * k, -b * i + a * k
            first = m * u * (1 + t)
            second = (m * phi + h) * v * (1 - t)
            return (first - second) / 2, (first + second) / 2

        X, L = x / r, y * r * (1 - t**2)
        assert ordinary(f, n) == (0, L)
        assert ordinary(c, d) == (X, y * (c * eta + d) + t * c * x)
        assert X * L == x * y * (1 - t**2)
        assert X >= 2 - 80 / y and L >= y / (2 * q)
        # The shifted time column is W+(f+1)A/2. Keep its longitudinal shift.
        B = ordinary((f + 1) * c, 1 + (f + 1) * d)
        assert B == (X, ordinary(c, d)[1] + c * L)
        count["diagonal_to_cut"] += 1
    left, right = ends
    assert left < 0 < right
    weight = right / (right - left)
    assert weight * left + (1 - weight) * right == 0
    cost = y * (weight * left**2 + (1 - weight) * right**2)
    assert cost == -y * left * right <= 256 * q**2 / y
    count["endpoint_pair"] += 1


def check_window(count, alpha, K, n, shift, error):
    p, q = alpha.numerator, alpha.denominator
    root = F(1, 32 * K)
    lam = root**4
    N = (n + F(2, 7)) / lam
    y = (F(q, K) ** 2) * N
    H = root**3 * K / q
    x = 1 + error / y
    assert n == int(lam * N) and H**2 == root**6 * N / y
    assert n * q / (H * y) <= K * root and H <= F(1, 32)
    theta = alpha + shift / (q * y)
    s0 = y * (theta - alpha) + x
    u = pow(p, -1, q)
    v = (1 - u * p) // q
    d = 1 << (q - 1).bit_length()
    assert q <= d < 2 * q
    points = []
    for i in range(n):
        s = s0 + (i + F(1, 2)) * H / n
        assert F(1, 3) <= s <= 2
        target = y * d / (q * s)
        m = 2 * ((target + u * d) // (2 * q)) + 1
        j, l = q * m - u * d, p * m + v * d
        assert m % 2 and abs(j - target) <= q
        assert q * l - p * j == d and u * l + v * j == m
        assert gcd(l, j) == 1 and y / 4 <= j <= 7 * y
        new = y * (F(l, j) - alpha)
        assert abs(new - s) <= 8 * q / y <= H / (4 * n)
        eta = F(l, j) - x / y
        offset = y * (eta - theta)
        assert offset == new - s0 and 0 <= offset <= H
        assert q * y * abs(eta - alpha) < 2
        assert not points or offset - points[-1] >= H / (2 * n)
        points.append(offset)
        if i in (0, n - 1):
            check_cut(count, alpha, eta, l, j, x, y)
        count["node"] += 1
    weights = [prod(b / (b - a) for b in points if b != a) for a in points]
    assert sum(map(abs, weights)) <= F((4 * n) ** (n - 1), factorial(n - 1))
    for power in range(n + 1):
        error = int(not power) - sum(w * a**power for w, a in zip(weights, points, strict=True))
        assert error == (prod(-a for a in points) if power == n else 0)
        count["interpolation"] += 1
    for zeta in (F(1, 40), F(1, 99)):
        L = zeta * n * y / H
        assert L**2 / y**3 == zeta**2 * n**2 / (root**6 * N)
        assert min(L**2 / y**3, N) >= zeta**2 * root**2 * N / 4
        count["tail_scale"] += 1
    count["window"] += 1


def check_rectangles(count):
    for d, i, j in product((1, 2), range(12, 120), range(20, 70)):
        R, L = F(i, 3), F(j, 7)
        u = R / d
        step = u / (2 * ceil(R * L))
        assert step * L / 16 >= F(1, 64 * d)
        assert 3 * d * u / 4 >= 2 and 2 * step * d * L <= 1
        for z in (R, L):
            if z > 8:
                assert all(2 <= z * k / 4 <= 3 * z / 4 for k in (1, 2, 3))
        count["rectangle_scale"] += 1


def main():
    count = Counter()
    check_periods(count)
    check_rectangles(count)
    qs = [*range(2, 25), 31, 32, 33, 127, 128, 129, 65537, 10**20 + 39]
    for q in qs:
        ps = {1, q // 6, q // 3, q // 3 + 1, q // 2, (q - 1) // 2}
        for p in sorted(ps):
            if not 0 < 2 * p <= q or gcd(p, q) != 1:
                continue
            for K, n in ((1, 2), (2, 5), (q, 7)):
                # These constants select finite arithmetic examples, not a layer sequence.
                for shift, error in ((-F(9, 8), -3), (F(0), 2), (F(9, 8), 3)):
                    check_window(count, F(p, q), K, n, shift, error)
    path = Path(__file__).with_name("Verify.md")
    for link in re.findall(r"\]\(([^)]*)\)", path.read_text(encoding="utf-8")):
        assert (path.parent / link).is_file(), link
        count["local_link"] += 1
    print("PASS", dict(count), "total", count.total())


if __name__ == "__main__":
    main()
