"""独核用的有限有理算术检查。从项目根以 python3 -IB 运行。"""

from fractions import Fraction as Q
from itertools import product
from math import ceil
from pathlib import Path
import re


def boundary_examples():
    count = 0
    for j in range(2, 1002):
        x = 1 - Q(1, j)
        scale = 3 + Q(1, j)
        assert (2 + x) / scale == Q(3 * j - 1, 3 * j + 1)
        assert 0 < j * (scale / (2 + x) - 1) <= Q(4, 5)
        assert 5 * j / (2 + x) > Q(5 * j, 3)
        count += 1
    return count


def multiply(a, b, degree):
    c = [Q(0)] * (degree + 1)
    for i, s in enumerate(a):
        for j, t in enumerate(b[:degree + 1 - i]):
            c[i + j] += s * t
    return c


def exp_series(q):
    """以 (exp q)' = q' exp q 计算零常数项多项式的指数级数。"""
    assert q[0] == 0
    out = [Q(1)]
    for k in range(1, len(q)):
        out.append(sum(j * q[j] * out[k - j] for j in range(1, k + 1)) / k)
    return out


def canonical_products():
    degree = 22
    count = 0
    rows = [
        [],
        [Q(1)],
        [Q(1, 3), Q(1, 3), Q(1, 3)],
        [Q(1), Q(1, 5), Q(1, 3), Q(1, 5)],
        [Q(1, 4 ** j) for j in range(1, 7)],
    ]
    for roots in rows:
        polynomial = [Q(1)]
        for r in roots:
            polynomial = multiply(polynomial, [Q(1), -r], degree)
        powers = [Q(0)] + [
            sum((r ** k for r in roots), Q(0)) / k
            for k in range(1, degree + 1)
        ]
        for m in range(1, 16):
            short = [p if k < m else Q(0) for k, p in enumerate(powers)]
            long = [-p if k >= m else Q(0) for k, p in enumerate(powers)]
            canonical = multiply(polynomial, exp_series(short), degree)
            tail = exp_series(long)
            assert canonical == tail
            assert tail[:m] == [Q(1)] + [Q(0)] * (m - 1)
            assert tail[m] == -powers[m]
            count += 1
    return count


def repeated_roots():
    q = [Q(2 * i - 23, 24) for i in range(1, 23)]
    for j, x in enumerate(q, start=1):
        multiplicities = {}
        for k, center in enumerate(q, start=1):
            for sign, n in [(1, 2), (-1, 1)]:
                r = (1 + sign * (x - center) / 8) / 4 ** k
                multiplicities[r] = multiplicities.get(r, 0) + n
        assert sum(multiplicities.values()) == 3 * len(q)
        assert {r for r, n in multiplicities.items() if n >= 3} == {Q(1, 4 ** j)}
        assert len(multiplicities) == 2 * len(q) - 1
    return len(q)


def nodes():
    count = 0
    for a, b, d in product(range(51, 98), range(6, 13), range(8)):
        T, x, h = Q(a, 3), Q(b, 8), Q(d, 100)
        q = ceil(T / (x + h))
        s = T / q - h
        assert 0 <= x - s <= (x + h) ** 2 / T
        c2 = s ** 2 - h ** 2
        r = s * T / c2
        v = h / s
        assert r * (1 - v) == q
        assert r - q == r * v
        assert (1 + v) / (1 - v) == 2 * r / q - 1
        U, V = s + h, 2 * q * s
        phi = -1 / (2 * r)
        assert U * V / 2 == s * T
        assert (U - phi * V) / 2 == s and (U + phi * V) / 2 == h
        assert -V / 2 + q * s == 0 and V / 2 + q * h == T
        count += 1
    return count


def tilts():
    count = 0
    for i, j, k, sign in product(range(1, 8), range(1, 6), range(-4, 3), [-1, 1]):
        b, h, v = Q(i, 9), Q(j, 70), Q(k, 2)
        step = sign * h / 2
        after = -h + step
        change = v * step + b * (after ** 2 - h ** 2) / 2
        centered = change + step * (b * h - v)
        assert centered == b * h ** 2 / 8
        assert centered - abs(step) * b * h / 2 == -b * h ** 2 / 8
        count += 1
    return count


def check_links():
    report = Path(__file__).with_name("Inner.md")
    links = re.findall(r"\]\(([^)]+\.md)\)", report.read_text(encoding="utf-8"))
    for link in links:
        assert (report.parent / link).is_file(), link
    return len(links)


if __name__ == "__main__":
    print("N4 出发点", boundary_examples())
    print("规范乘积截到二十二阶", canonical_products())
    print("副本号碰撞", repeated_roots())
    print("N11 节点", nodes())
    print("S3 二次项", tilts())
    print("本地链接", check_links())
