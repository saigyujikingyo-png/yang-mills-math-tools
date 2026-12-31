"""FinAudit492 的独立有限核查。只依赖 Python 标准库。"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import cos, cosh, exp, fsum, hypot, log1p, pi, prod, sqrt
from pathlib import Path
from random import Random
import re


def multiply(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def evaluate(p, x):
    y = 0
    for c in reversed(p):
        y = c + x * y
    return y


def elementary(roots):
    p = [F(1)]
    for r in roots:
        p = multiply(p, (1, r))
    return p


def separation():
    rng = Random(492)
    checks = 0
    for k in range(1, 9):
        eps = F(1, 2 ** (2 * k + 1))
        assert k * eps**2 <= F(1, 2 ** (2 * k + 1))
        for m in range(k):
            for _ in range(12):
                z = F(rng.randrange(1, 16), 32)
                far = [F(rng.randrange(0, 5), 8) for _ in range(m)]
                near = [F(1)] + [1 - eps * z * F(rng.randrange(0, 5), 4)
                                  for _ in range(k - 1 - m)]
                p = [0, 1, -2, 1]
                for point in far:
                    p = multiply(p, (point**2, -2 * point, 1))
                assert p[0] == 0 and len(p) - 1 <= 2 * k + 1
                assert sum(abs(x) for x in p) <= 4**k
                assert all(evaluate(p, x) == 0 for x in far)
                lower = z**2 / (4**k)
                assert evaluate(p, 1 + z) >= lower
                assert sum(evaluate(p, x) for x in near) <= lower / 2
                roots = [1 + z] + [F(rng.randrange(0, 5), 5)
                                   for _ in range(rng.randrange(k, k + 4))]
                a, b = elementary(roots), elementary(roots[1:])
                assert sum((-1)**j * a[j] * roots[0]**(k - j)
                           for j in range(k + 1)) == (-1)**k * b[k]
                assert roots[0] * b[k] <= a[k + 1]
                checks += 1

    # B(z)=1/(R z^2)。选出每次恰有一份退出远处集合的有理数据。
    for k in range(2, 12):
        eps = F(1, 2 ** (2 * k + 1))
        bound, R = 3 / eps, 10**6
        b = lambda z: F(1, R * z**2)
        slopes = [0] + [b(3**(i - 1)) / (bound * 3**i)
                        for i in range(k - 1, 0, -1)]
        for i in range(k - 1, 0, -1):
            y, w = 3**i, 3**(i - 1)
            far = lambda z: {j for j, p in enumerate(slopes) if z * p > eps * b(z)}
            fy, fw = far(y), far(w)
            assert fw < fy and len(fy) == i and len(fw) == i - 1
            W = max(R, 16 * y, *(1 / (y * slopes[j]) for j in fy))
            assert W * b(y) < bound == W * b(w)
            checks += 1
    for i in range(10, 101):
        a = F(i, 10)
        for j in range(66):
            gamma = F(j, 10)
            gain = max((1 + a) / 2, a - gamma)
            assert gain**2 >= a and gain >= a / (1 + gamma)
            checks += 1
    return checks


def cancellation():
    checks = 0
    for k in range(1, 13):
        for base in (2, 3, 7, 32):
            nodes = [F(1, base**j) for j in range(k)]
            coeff = [1 / (x * prod(x - y for y in nodes if y != x))
                     for x in nodes]
            assert coeff[0] > 0
            for a in range(1, k + 1):
                assert sum(c * x**a for c, x in zip(coeff, nodes)) == int(a == k)
                checks += 1
            for j, c in enumerate(coeff):
                exponent = j * k - j * (j + 1) // 2
                assert abs(c) <= 2**(k-1) * base**exponent
                if j:
                    assert k + exponent - (j + 1) * (k - F(1, 8)) <= -F(3, 4)
                assert k + exponent <= k * (k + 1) // 2
                checks += 1
    rng = Random(4921)
    for _ in range(120):
        nodes = [F(rng.randrange(1, 26), 7) for _ in range(7)]
        coeff = [F(rng.randrange(-15, 16), 17) for _ in nodes]
        n, z = rng.randrange(1, 20), F(rng.randrange(40, 80), 5)
        moments = [sum(c * x**i for c, x in zip(coeff, nodes)) for i in range(n + 1)]
        transform = sum(c / (z - x) for c, x in zip(coeff, nodes))
        approx = sum(a / z**(j + 1) for j, a in enumerate(moments))
        remainder = sum(c * (x / z)**(n + 1) / (z - x)
                        for c, x in zip(coeff, nodes))
        assert transform - approx == remainder
        checks += 1
    return checks


def projection():
    checks = 0
    chars = list(product(range(3), repeat=4))
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for step in range(-2, 3):
                transported = set()
                for chi in chars:
                    column = list(chi)
                    column[b] = (chi[b] + step * chi[a]) % 3
                    transported.add(tuple(column))
                assert len(transported) == 81
                checks += 1

    # 动量以三分之一为单位。共用旋转的投影系数只看两种次数之差。
    lattice = ((1, 0, -1), (0, 1, 0))
    for alpha in product(range(3), repeat=3):
        slots = [tuple(3 * j - a for j, a in zip(p, alpha)) for p in lattice]
        for occ in product(range(4), repeat=4):
            charges = (occ[0] - occ[1], occ[2] - occ[3])
            q = sum(charges)
            real_twice = sum((2, -1, -1)[i * q % 3] for i in range(3))
            assert real_twice == 6 * int(q % 3 == 0)
            if q % 3 == 0:
                momentum = [sum(a * b for a, b in zip(charges, row))
                            for row in zip(*slots)]
                assert all(j % 3 == 0 for j in momentum)
                for mult in range(1, 6):
                    assert (mult * q) % 3 == 0
                    assert tuple(mult * x for x in momentum) == tuple(
                        sum(mult * a * b for a, b in zip(charges, row))
                        for row in zip(*slots))
            checks += 1

    for k in range(1, 22):
        for M in range(11, 20):
            m = 10
            costs = [[], [], []]
            for n in range(k + 2):
                for l in range(k + 2):
                    if n + l < k:
                        continue
                    paid = n * M + l * m
                    if any((2 * a - l) % 3 == 0 for a in range(l + 1)):
                        costs[0].append(paid)
                    if not l % 2:
                        costs[1].append(paid)
                        if not n or not l:
                            costs[2].append(paid)
            actual = list(map(min, costs))
            if k == 1:
                expected = [M] * 3
            elif not k % 2:
                expected = [m * k] * 3
            else:
                expected = [k * m, (k - 1) * m + M, min(k * M, (k + 1) * m)]
                assert expected[0] < expected[1] < expected[2]
            assert actual == expected
            checks += 1
    return checks


def winding():
    """在带双横缝的空间上检查全部模三时间投影前的对数热迹。"""
    mass, t = 6.5, 1.25
    volume = t * 1.2
    # 空间第一列 (6/5,1/5,-2/5)，其余是两个横向单位向量。
    # 时间缝在空间基下为 (1/3,-1/2,1/4)。长度均以 1/60 为单位。
    shells = Counter()
    for j, k in product(range(1, 5), range(-8, 9)):
        leading = (75 * j)**2 + (24 * j + 72 * k)**2
        for l, n in product(range(-11, 12), repeat=2):
            r2 = leading + (-26 * j + 12 * k + 60 * l)**2 + (7 * j - 24 * k + 60 * n)**2
            if r2 <= 360**2:
                shells[r2, j % 3, k % 3, l % 3, n % 3] += 1

    grid = [((i + 0.5) / 50, cosh((i + 0.5) / 50)) for i in range(-250, 250)]

    @lru_cache(None)
    def integral(r2):
        r = sqrt(r2) / 60
        return (mass**2 / (8 * pi**2 * r**2 * 50)
                * fsum(exp(-2 * z - mass * r * ch) for z, ch in grid))

    # 只计正时间绕数，乘二恢复反绕数，再乘二给复标量。
    sectors = Counter()
    for (r2, j, k, l, n), mult in shells.items():
        sectors[j, k, l, n] += mult * integral(r2)
    errors = []
    for sign in product(range(3), repeat=4):
        direct = 4 * volume * fsum(
            (1, -0.5, -0.5)[sum(a * b for a, b in zip(sign, winding)) % 3] * term
            for winding, term in sectors.items())
        eps, a, b, c = (v / 3 for v in sign)
        terms = []
        for k, l, n in product(range(-7, 8), repeat=3):
            p, q, r = k - a, l - b, n - c
            freq = hypot(mass, 2 * pi * (p - q / 5 + 2 * r / 5) / 1.2,
                         2 * pi * q, 2 * pi * r)
            amp = exp(-t * freq)
            phase = 2 * pi * (eps + p / 3 - q / 2 + r / 4)
            terms.append(-log1p(-2 * amp * cos(phase) + amp**2))
        errors.append(abs(direct - fsum(terms)))
    assert max(errors) < 1e-11, max(errors)
    return len(errors), max(errors)


def local_checks():
    root = Path(__file__).resolve().parent
    checks = 0
    for path in sorted(root.glob("*.md")):
        data = path.read_text()
        for a, b in ((r"\[", r"\]"), (r"\(", r"\)")):
            assert data.count(a) == data.count(b), path.name
            checks += 1
        for link in re.findall(r'\]\(([^()]+\.md)\)', data):
            assert (root / link).is_file(), (path.name, link)
            checks += 1
    return checks


if __name__ == "__main__":
    values = {
        "近远分离与幂和": separation(),
        "消项与有限矩": cancellation(),
        "模三投影与计重": projection(),
        "本地链接与公式": local_checks(),
    }
    values["绕数与振子"], error = winding()
    print(values)
    print(f"全部 {sum(values.values())} 组有限核查通过，模三对数迹最大绝对差为 {error:.3e}")
