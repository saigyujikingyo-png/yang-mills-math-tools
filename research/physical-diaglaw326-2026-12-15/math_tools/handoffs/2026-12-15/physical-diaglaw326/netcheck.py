"""Net.md 的有限复算。全部距离、插值权及有限峰的尾部比较均用有理数。"""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from math import ceil, comb, factorial, floor, gcd, prod


counts = Counter()


def neighbor(alpha, side, order):
    p, s = alpha.as_integer_ratio()
    residue = -side * pow(p, -1, s) % s if s > 1 else 0
    r = order - (order - residue) % s
    a, rem = divmod(p * r + side, s)
    assert not rem and 0 < r <= order < r + s and gcd(a, r) == 1
    return F(a, r)


def norm(t):
    return abs(t - round(t))


def small_grids():
    for order in range(2, 49):
        grid = sorted({F(a, r) for r in range(1, order + 1) for a in range(r + 1)})
        for left, right in pairwise(grid):
            assert neighbor(left, 1, order) == right
            assert neighbor(right, -1, order) == left
            assert neighbor(right - 1, -1, order) == left - 1
            assert right - left == F(1, left.denominator * right.denominator)
            counts["adjacent"] += 1


def lagrange(scaled):
    """在零点求值，另验首个非精确次数的余项恒等式。"""
    n = len(scaled)
    weights = [
        prod(v / (v - u) for v in scaled if v != u)
        for u in scaled
    ]
    assert sum(map(abs, weights)) <= F((8 * n) ** (n - 1), factorial(n - 1))
    for k in range(n + 1):
        value = sum(w * u**k for w, u in zip(weights, scaled))
        expected = (-1) ** (n + 1) * prod(scaled) if k == n else int(k == 0)
        assert value == expected
    counts["lagrange"] += 1


def one_grid(z, y, D, n, L, H):
    # 若 (4) 有候选，它也是分母 < H 的唯一最近分数。
    # 否则乘上两分母，得到 1 <= 2 L H^2 + 4 D H / Y。
    alpha = z.limit_denominator(ceil(H) - 1)
    s = alpha.denominator
    if abs(z - alpha) < D / (s * y) - L / 4:
        assert s < 4 * D / (y * L)
        return alpha

    order = floor(y / D)
    direction = 1 if z >= alpha else -1
    scaled = []
    for i in range(n):
        t = z + direction * L * F(n + i, 2 * n)
        nearest = t.limit_denominator(order)
        side = 1 if nearest <= t else -1
        other = neighbor(nearest, side, order)
        assert min(nearest, other) <= t <= max(nearest, other)
        low, high = sorted((nearest.denominator, other.denominator))
        assert D < H <= low and high > y / (2 * D)
        assert abs(nearest - other) == F(1, low * high) < L / (8 * n)
        endpoint = max((nearest, other), key=lambda f: f.denominator)
        assert y / (2 * D) < endpoint.denominator <= order
        scaled.append((endpoint - z) / L)
        counts["points"] += 1
    assert all(abs(v) <= 1 for v in scaled)
    assert all(direction * (v - u) >= F(1, 4 * n) for u, v in pairwise(scaled))
    if counts["groups"] % 31 == 0:
        lagrange(scaled)
    counts["groups"] += 1
    return None


def check_queries(root, D, n, R, shifts, v):
    y, L = root**2, R / root**3
    x = 1 + v / y
    H, G = 16 * D * n / (y * L), 4 * D / (y * L)
    d, mu = shifts[-1] - shifts[0], F(shifts[-1] + shifts[0], 2)
    assert D < H < y / (2 * D) and 2 * D**2 / y**2 < L / 4
    assert 2 * L * H**2 + 4 * D * H / y < 1
    assert 2 * D * G / y + d * x * G**2 / y < 1
    assert d * abs(x - 1) / 2 < y * L / 4
    denoms = {1, 2, ceil(D), ceil(2 * D), ceil(D) - 1, ceil(2 * D) - 1,
              floor(G), ceil(G), ceil(root), ceil(H), floor(y / D)}
    for s in sorted(denoms - {0}):
        alpha = F(0) if s == 1 else F(-1, s)
        h = D / s - d * x / 2
        offsets = {F(0), -x, x, -mu * x}
        for direction in (-1, 1):
            for r in (F(0), F(1, 8), F(1, 4), F(3, 8)):
                offsets.add(-mu * x + direction * (h - r * y * L))

        for u in sorted(offsets):
            theta = alpha + u / y
            witnesses = [one_grid(theta + j * x / y, y, D, n, L, H) for j in shifts]
            # 若给定中心本身满足严格不等式，则定会被找到。
            inside = abs(u + mu * x) < h - y * L / 4
            if inside:
                assert all(a == alpha for a in witnesses)
            if None not in witnesses:
                assert len(set(witnesses)) == 1
                a = witnesses[0]
                t = a.denominator
                assert t < 2 * D / d
                assert abs(y * (theta - a) + mu * x) < D / t - d * x / 2 - y * L / 4
                counts["double" if len(shifts) == 2 else "triple"] += 1
                if s == 1 and u in (0, -x, x):
                    counts["zero_and_shifts"] += 1
            else:
                counts["covered"] += 1
            if s == 2 * D / d:
                assert not inside
                assert witnesses.count(None) > 0
                counts["critical_s"] += 1
            if h >= y * L / 4 and abs(u + mu * x) == h - y * L / 4:
                assert not inside and None in witnesses
                counts["critical_edge"] += 1


def shifted_half():
    for root in (F(2**25), 2**26 + F(1, 3)):
        y, L = root**2, 16 / root**3
        n = 8
        for bias in (-3, 0, 3):
            x = 1 + bias / y
            order = ceil(y / (2 * x)) + 4
            D = y / order
            H = 16 * D * n / (y * L)
            assert abs(D - 2) + abs(x - 1) < y * L / 4
            for alpha in (F(0), F(1, 2), F(-1, 2), F(1, 3), F(1)):
                for u in (-2, -1, -x, 0, x, 1, 2):
                    theta = alpha + u / y
                    if y * norm(theta) < 1:
                        continue
                    witnesses = [one_grid(theta + j * x / y, y, D, n, L, H)
                                 for j in (-1, 1)]
                    assert None in witnesses
                    counts["shifted_half"] += 1


def check_binomial():
    for N in range(1, 49):
        numerators = [comb(2 * N, N + k) for k in range(N + 1)]
        assert numerators[0] + 2 * sum(numerators[1:]) == 4**N
        for k in range(1, N + 1):
            tail = F(2 * sum(numerators[k:]), 4**N)
            # (1-z/256)^256 <= exp(-z), 0 <= z <= 48.
            assert tail <= 2 * (1 - F(k * k, 256 * N)) ** 256
            counts["binomial_tails"] += 1


def check_packet_distances():
    for D in map(F, (1, 2, 4)):
        for y in (12 * D, 15 * D + F(1, 3)):
            points = [F(p, q) for q in range(ceil(D), floor(y / D) + 1)
                      for p in range(q) if gcd(p, q) == 1]
            for shifts in ((0, 1), (-1, 0, 1)):
                d = shifts[-1] - shifts[0]
                for s in range(1, ceil(2 * D / d)):
                    alpha = F(1, s) % 1
                    margin = F(1, 8 * s)
                    u = D / s - shifts[-1] - margin
                    assert max(abs(u + j) for j in shifts) == D / s - margin
                    center = alpha + u / y
                    for j in shifts:
                        for a in points:
                            assert y * norm(a - j / y - center) >= margin
                            counts["packet_distances"] += 1
                            if a == alpha:
                                counts["isolated"] += 1


if __name__ == "__main__":
    small_grids()
    for params in ((F(2**24), F(1), 4, F(6)),
                   (2**26 + F(1, 3), F(7, 2), 6, F(24)),
                   (F(2**27), F(4), 8, F(36)),
                   (2**25 + F(1, 7), F(4), 10, F(100))):
        for grid in ((0, 1), (-1, 0, 1)):
            for bias in (-3, 0, 3):
                check_queries(*params, grid, bias)
    shifted_half()
    check_binomial()
    check_packet_distances()
    assert all(counts[name] for name in ("critical_s", "critical_edge", "isolated",
                                         "double", "triple", "zero_and_shifts"))
    print(dict(counts))
