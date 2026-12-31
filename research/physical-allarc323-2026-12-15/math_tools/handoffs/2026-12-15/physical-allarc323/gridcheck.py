"""Grid.md 的有限 Farey 网检查。只用整数和有理数。"""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
from math import floor, gcd


counts = Counter()


def neighbor(a, direction, order):
    """由行列式为正负一和最大允许分母，取一侧的邻点。"""
    p, q = a.as_integer_ratio()
    residue = -direction * pow(p, -1, q) % q if q > 1 else 0
    r = order - (order - residue) % q
    b, rem = divmod(p * r + direction, q)
    assert not rem and 0 < r <= order < r + q and gcd(b, r) == 1
    return F(b, r)


def cells(z, order):
    """以标准库的最近分数定位。正好落在节点时检验两侧。"""
    a = z.limit_denominator(order)
    for direction in (-1, 1):
        if direction * (z - a) < 0:
            continue
        b = neighbor(a, direction, order)
        assert min(a, b) <= z <= max(a, b)
        yield sorted((a, b), key=lambda f: f.denominator)


def exhaustive_farey():
    for order in range(2, 65):
        grid = {F(p, q) for q in range(1, order + 1) for p in range(q + 1)}
        for left, right in pairwise(sorted(grid)):
            assert neighbor(left, 1, order) == right
            assert neighbor(right, -1, order) == left
            alpha, beta = sorted((left, right), key=lambda f: f.denominator)
            p, q = alpha.as_integer_ratio()
            b, r = beta.as_integer_ratio()
            sign = b * q - p * r
            assert abs(sign) == 1 and q + r > order and 2 * r > order
            counts["farey_cells"] += 1

            limit = r // (2 * q)
            previous = beta
            for n in range(1, limit + 1):
                s = r - n * q
                current = F(b - n * p, s)
                assert current in grid and current.denominator == s and 2 * s >= r
                assert current - beta == F(sign * n, r * s)
                assert sign * (current - previous) == F(1, s * (s + q)) <= F(4, r * r)
                previous = current
                counts["outward_steps"] += 1
            ratio = abs((previous - beta) / (beta - alpha))
            assert ratio == F(limit * q, r - limit * q) <= 1
            if r >= 4 * q:
                assert ratio >= F(1, 3)


def shifted_endpoints(alpha, theta, x, y):
    q = alpha.denominator
    z = theta + x / y
    assert 0 < z < 1 and F(1, 3) < y * (z - alpha) < 2
    for rho, phi in cells(z, floor(20 * y)):
        s, j = rho.denominator, phi.denominator
        assert 10 * y < j <= 20 * y
        assert abs(phi - rho) == F(1, s * j)
        assert y * abs(z - rho) < F(1, 10 * s) and rho != alpha
        assert y / (s * q) <= y * abs(rho - alpha) < 3
        assert s > y / (3 * q)
        eta = phi - x / y
        assert eta + x / y == phi
        assert abs(eta - theta) <= F(1, s * j) < 3 * q / (10 * y**2)
        if z == rho:
            counts["on_smaller_endpoint"] += 1
        elif z == phi:
            counts["on_larger_endpoint"] += 1
        else:
            counts["inside_shifted_cell"] += 1
        yield eta


def check_shift_and_margin():
    d = F(9, 8)
    for q in range(2, 25):
        for p in range(1, q // 2 + 1):
            if gcd(p, q) != 1:
                continue
            alpha = F(p, q)
            for y in (F(16 * q**2), F(32 * q**2) + F(1, 3), F((q + 2)**3) + F(1, 7)):
                for offset, v in product((-d, F(-1, 2), 0, F(1, 2), d), (-2, 0, 2)):
                    theta = alpha + offset / (q * y)
                    tuple(shifted_endpoints(alpha, theta, 1 + v / y, y))

                order = floor(y / d)
                for direction in (-1, 1):
                    if alpha == F(1, 2) and direction == 1:
                        continue
                    beta = neighbor(alpha, direction, order)
                    r = beta.denominator
                    assert r > q and r > y / d - q
                    assert y / r < d + 2 * d**2 * q / y
                    for t in (F(1, 10), F(1, 2), F(9, 10)):
                        theta = (1 - t) * alpha + t * beta
                        assert 1 + 2 * (d - 1) <= theta * y <= y / 2
                        if y**3 * (theta - beta)**2 < 1:
                            continue
                        loss = q * y * abs(theta - beta)
                        assert q * y * abs(theta - alpha) == y / r - loss
                        assert 2 * d**2 * q / y + 3 * q**2 / (10 * y) < loss
                        for eta in shifted_endpoints(alpha, theta, 1 + direction / y, y):
                            assert q * y * max(abs(theta - alpha), abs(eta - alpha)) < d
                            assert y * min(eta, 1 - eta) >= d
                            counts["joint_margin"] += 1

    # 指定大分母节点，且移位前位于半周左侧。
    y = F(128)
    alpha, theta = F(1, 2), F(1, 2) - 1 / (20 * y)
    assert tuple(shifted_endpoints(alpha, theta, F(1), y)) == (theta, theta)
    assert counts["on_smaller_endpoint"] and counts["on_larger_endpoint"]


if __name__ == "__main__":
    exhaustive_farey()
    check_shift_and_margin()
    print(dict(counts))
