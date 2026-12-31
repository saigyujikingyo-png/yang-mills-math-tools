"""核对 Arc.md 的有限代数和取样。仅用 Python 标准库，不模拟 Wilson 极限。"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, prod
from pathlib import Path
import re


counts = Counter()


def odd_ceiling(x):
    n = ceil(x)
    return n if n % 2 else n + 1


def right_period(alpha):
    if alpha < F(1, 3):
        return -odd_ceiling(1 / (2 * alpha)), 1
    if alpha < F(1, 2):
        k = odd_ceiling(2 / (3 * (F(1, 2) - alpha)))
        return -k, (k - 1) // 2
    return -1, 1


def complementary(f, n):
    """返回 c,d 使 cn-df=1。"""
    c = pow(n, -1, abs(f))
    d, rem = divmod(c * n - 1, f)
    assert not rem and c * n - d * f == 1
    return c, d


def linear(a, u, b, v):
    return tuple(a * i + b * j for i, j in zip(u, v, strict=True))


def shear(v, t):
    return (v[0] + t * v[1], v[1] + t * v[0], v[2])


def diagonal(v):
    return v[0] + v[1], v[1] - v[0]


def determinant(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3]
                - c[(i + 1) % 3] * b[(i + 2) % 3])
        for i in range(3)
    )


def check_endpoint(alpha, eta, x, y, f, n):
    """同时按物理坐标和列系数换基，保留实际纵移及旁观移。"""
    q = alpha.denominator
    c, d = complementary(f, n)
    e, g, axis = (x, y * eta, 0), (0, y, 0), (0, 0, 1)
    r = f * eta + n
    r0 = f * alpha + n
    t = -f * x / (y * r)
    assert abs(r - r0) / r0 <= F(32, y)
    assert abs(t) <= F(20 * q, y) and abs(t) < 1
    E, G = shear(e, t), shear(g, t)
    A, C = linear(c, E, d, G), linear(f, E, n, G)
    assert linear(-f, A, c, C) == G
    X, L = x / r, y * r * (1 - t * t)
    assert C == (0, L, 0) and A[0] == X
    assert X * L == x * y * (1 - t * t)
    assert X / 2 >= 1 - F(32, y) and L >= F(y, 2 * q)
    W = linear(1, axis, F(1, 2), G)
    time = linear(1, W, (f + 1) // 2, A)
    spectator = linear(1, linear(2, W, f, A), -c, C)
    assert time == (X / 2, (A[1] + c * L) / 2, 1)
    assert spectator == (0, 0, 2)
    assert determinant(((f + 1) // 2, 0, 1), (0, 1, 0), (f, -c, 2)) == 1
    assert determinant(E, G, W) == determinant(time, C, spectator) == X * L
    counts["endpoint"] += 1
    return t


def check_pair(alpha, eta, x, y):
    left = check_endpoint(alpha, eta, x, y, 1, 0)
    right = check_endpoint(alpha, eta, x, y, *right_period(alpha))
    assert left < 0 < right
    u, v = right / (right - left), -left / (right - left)
    assert u + v == 1 and u * left + v * right == 0
    assert u * left**2 + v * right**2 == -left * right
    assert -left * right * y <= F(400 * alpha.denominator**2, y)
    counts["curvature"] += 1


def check_primitive_choices():
    for q in range(2, 257):
        for p in range(1, q // 2 + 1):
            if gcd(p, q) != 1:
                continue
            alpha = F(p, q)
            for f, n in ((1, 0), right_period(alpha)):
                r0 = f * alpha + n
                assert f % 2 and gcd(abs(f), n) == 1
                assert F(1, q) <= r0 <= F(1, 2)
                assert abs(f) <= 16 * q * r0
                counts["primitive"] += 1
            if q <= 72 or p in (1, (q - 1) // 2, (q - 1) // 3):
                y = 64 * q * q
                for h in (-2, 0, 2):
                    check_pair(alpha, alpha + F(h, q * y), 1 + F(h, y), y)


def check_diagonal(phi, x, y):
    l, j = phi.numerator, phi.denominator
    eta = phi - x / y
    a, b = complementary(-j, l)
    assert a * l + b * j == 1
    e, g = (x, y * eta, 0), (0, y, 0)
    first, second = linear(a, e, b, g), linear(-j, e, l, g)
    assert second == (-j * x, j * x, 0)
    assert linear(j, first, a, second) == g
    U, V = F(y, j), 2 * j * x
    twist = diagonal(first)[1] / V
    for t in (-F(1, 5), F(0), F(1, 4)):
        u, v = diagonal(shear(first, t))
        assert (u, v) == (U * (1 + t), twist * V * (1 - t))
        assert diagonal(shear(second, t)) == (0, V * (1 - t))
        assert u * V * (1 - t) / 2 == x * y * (1 - t * t)
        counts["diagonal"] += 1


def active_fractions(lo, hi, y):
    """在平移区间上直接枚举最简节点，分母下界取 Y/4。"""
    out = []
    a, b = lo.as_integer_ratio()
    c, d = hi.as_integer_ratio()
    for j in range((y + 3) // 4, 20 * y + 1):
        for l in range((a * j + b - 1) // b, c * j // d + 1):
            if gcd(l, j) == 1:
                out.append(F(l, j))
    return sorted(out)


def check_windows():
    for y, alpha, shift in product(
        (256, 521, 1024),
        map(F, ("1/2", "1/3", "2/5", "3/7", "2/7", "1/8", "3/10",
                "5/11", "4/13", "5/16", "1/16")),
        (F(-9, 8), F(0), F(9, 8)),
    ):
        q = alpha.denominator
        h = F(1, 16 * q)
        theta, x = alpha + shift / (q * y), 1 + shift / y
        lo = theta + x / y
        hi = lo + h / y
        assert y * (lo - alpha) >= F(1, 3)
        points = active_fractions(lo, hi, y)
        assert len(points) >= max(6, h * y)
        assert lo <= points[0] <= points[-1] <= hi
        for i, phi in enumerate(points):
            assert abs(y * (phi - alpha) - x) <= F(2, q)
            if i:
                assert y * (phi - points[i - 1]) >= F(1, 400 * y)
            counts["farey_node"] += 1
        n = 6
        stride = len(points) // n
        offset = []
        for i in range(n):
            phi = points[i * stride]
            check_diagonal(phi, x, y)
            check_pair(alpha, phi - x / y, x, y)
            offset.append(y * (phi - lo))
        assert all(F(h, 800 * n) <= b - a <= h for a, b in zip(offset, offset[1:]))
        weights = [
            prod(-b / (a - b) for b in offset if a != b)
            for a in offset
        ]
        for power in range(n):
            assert sum(w * z**power for w, z in zip(weights, offset, strict=True)) == (power == 0)
            counts["interpolation"] += 1
        counts["window"] += 1


def check_plateau():
    h = 10**500
    for a, b, c, d in product(range(1, 5), repeat=4):
        roots = (F(a, 3), F(b, 2), F(c, 4), F(d, 2))
        upper = max(1, *roots)
        r = 1 / F(upper)
        Z = [h + sum(v**j for v in roots) for j in range(5)]
        H = [abs(Z[j] - h) * r**j for j in range(5)]
        H4 = H[3] + 2 * r * H[2] + r**2 * H[1] + 2 * r * H[3] + r**2 * H[2]
        assert H[4] <= H4 <= (1 + 6 * r) * max(H[1:4])
        assert 0 <= Z[4] - 2 * Z[3] + Z[2] <= upper * (Z[3] - 2 * Z[2] + Z[1])
        for j in (1, 2, 3, 4):
            twisted = h + sum((-1)**i * z**j for i, z in enumerate(roots))
            negative = sum(z**j for z in roots[1::2])
            assert Z[j] - twisted == 2 * negative
            assert Z[j] - h == 2 * negative + (twisted - h)
            counts["sign_row"] += 1
        counts["rectangle"] += 1


def check_links():
    path = Path(__file__).with_name("Arc.md")
    doc = path.read_text(encoding="utf-8")
    for item in re.findall(r"\]\(([^)]+\.md)\)", doc):
        assert (path.parent / item).is_file(), item
        counts["links"] += 1
    # 表格的 \\[2mm] 是换行长度，不能计作展示公式的开头。
    assert doc.count(r"\(") == doc.count(r"\)")
    lines = [line.strip() for line in doc.splitlines()]
    assert lines.count(r"\[") == lines.count(r"\]")


if __name__ == "__main__":
    check_primitive_choices()
    check_windows()
    check_plateau()
    check_links()
    for group in sorted(counts):
        print(group, counts[group])
    print("total", counts.total())
