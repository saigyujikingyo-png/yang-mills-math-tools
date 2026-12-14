"""第 104 轮覆盖与局部修补的离线复算。只用 Python 标准库。"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
from random import Random
import re


def test_shape_arithmetic():
    """逐份展开有限覆盖的指数，不用连续尺度近似。"""
    for first, times, spatial, expected in [
        (2, (1, 2), (2, 2, 2), 16),
        (4, (1, 2, 4), (2, 2, 2), 32),
        (12, (2, 3, 4), (8, 16, 64), 98304),
        (2112, (2, 33, 64), (8, 16, 64), 17301504),
    ]:
        q = first * prod(spatial)
        assert q == expected
        for t in times:
            order = first // gcd(first, first // t)
            assert order == t
            assert q // (order * prod(spatial)) == first // t
    assert 4 * 8 * 32 == 1024
    # 时间和空间缝生成同一个片平移时，底面时间走两圈才回到原片。
    extended = set()
    for x, y, z, t in product(range(4), range(8), range(32), range(2)):
        extended.add((x, y, (z + 16 * t) % 32))
    assert len(extended) == 1024 and (2 * 16) % 32 == 0
    assert 2112 == 2**6 * 3 * 11
    assert F(2, 4) + F(64, 4) - F(33, 2) == 0
    assert F(2, 32) * F(4, 3) ** 3 == F(4, 27)
    # 主判据的倍数与 J 的折线余量。
    assert 4 * F(1, 2**171) == F(1, 2**169)
    for z in [F(i, 4) for i in range(21)]:
        f = lambda t: max(0, t - z)
        L = 2 * f(1) - 3 * f(2) + f(4)
        J = f(1) - 2 * f(2) + f(3)
        assert L >= 2 * J >= 0
    rng = Random(104)
    for _ in range(40):
        weights = [F(1)] + [F(rng.randrange(101), 100) for _ in range(7)]
        z = {t: sum(x**t for x in weights) for t in (1, 2, 3, 4)}
        c = F(1, 991**6)
        empty, shifted = c * z[1]**2, c * z[2]
        assert shifted/empty == z[2]/z[1]**2 <= 1
        p1, p2, p4 = (c * z[t] ** (4 // t) for t in (1, 2, 4))
        assert p1 / p2 == (z[1] ** 2 / z[2]) ** 2
        assert p1 * p4**2 / p2**3 == (z[1] ** 2 * z[4] / z[2] ** 3) ** 2 >= 1
        p2, p3, p4 = (c * z[t] ** (12 // t) for t in (2, 3, 4))
        assert p2 / p4 == (z[2] ** 2 / z[4]) ** 3
        assert p3**3 / (p2 * p4**2) == (z[3] ** 2 / (z[2] * z[4])) ** 6
    print("覆盖尺寸、体积消项、折线余量与 40 组有理谱通过。")


def enumerate_wreath():
    """在 2×1×1 小环面穷举 H=(C2)^2 ⋊ C2 的八元群联络。"""
    # 元素 4*s+m 表示正则片平移 s 与两个标量符号的位掩码 m。
    # 使用一份额外的纯置换表示，a=4，exp(-2 beta_G)=1/3。
    def mul(x, y):
        sign = y & 3
        if x & 4:
            sign = (sign >> 1) | ((sign & 1) << 1)
        return ((x ^ y) & 4) | ((x & 3) ^ sign)

    group = range(8)
    table = [[mul(x, y) for y in group] for x in group]
    inv = [next(y for y in group if mul(x, y) == mul(y, x) == 0) for x in group]
    for x, y, z in product(group, repeat=3):
        assert mul(mul(x, y), z) == mul(x, mul(y, z))
    cost = [x.bit_count() if x < 4 else 2 for x in group]
    base = [(x, 0, 0) for x in range(2)]
    size = (2, 1, 1)

    def move(x, i):
        return tuple((v + (k == i)) % size[k] for k, v in enumerate(x))

    edge = {(x, i): 3 * a + i for a, x in enumerate(base) for i in range(3)}
    faces = [(edge[x, i], edge[move(x, i), j], edge[move(x, j), i], edge[x, j])
             for x in base for i, j in combinations(range(3), 2)]
    counts = defaultdict(Counter)
    for g in product(group, repeat=len(edge)):
        nonflat = subtotal = 0
        for i, j, k, l in faces:
            z = table[table[g[i]][g[j]]][table[inv[g[k]]][inv[g[l]]]]
            subtotal += cost[z]
            nonflat |= z & 4
        key = None if nonflat else ((g[0] ^ g[3]) >> 2, g[1] >> 2, g[2] >> 2)
        counts[key][subtotal] += 1
    assert sum(map(lambda c: sum(c.values()), counts.values())) == 8**6
    assert None in counts and len(counts) == 9

    def weight(count):
        return sum(F(k, 3**j) for j, k in count.items())

    # 第二种计算只在标量 G 上迭代。先建覆盖的顶点平移，再取面对应的异或掩码。
    def covers(shift):
        v = list(product(base, range(2)))
        edges = {(x, i): 3 * number + i for number, x in enumerate(v) for i in range(3)}

        def advance(point, i):
            x, sheet = point
            seam = x[i] == size[i] - 1
            return move(x, i), sheet ^ (shift[i] if seam else 0)

        masks = []
        for x in v:
            for i, j in combinations(range(3), 2):
                assert advance(advance(x, i), j) == advance(advance(x, j), i)
                loop = (edges[x, i], edges[advance(x, i), j],
                        edges[advance(x, j), i], edges[x, j])
                mask = 0
                for e in loop:
                    mask ^= 1 << e
                masks.append(mask)
        histogram = Counter(sum((mask & val).bit_count() % 2 for mask in masks)
                            for val in range(1 << len(edges)))
        return weight(histogram) / 2**len(edges)

    z = {}
    for h in product(range(2), repeat=3):
        z[h] = covers(h)
        assert sum(counts[h].values()) == 2 ** (len(base) - 1 + 12)
        # 此例维数为三，故 q^[-(d-1)V-1] 的指数为 -5。
        assert weight(counts[h]) / 8**6 == F(1, 2**5) * z[h]
    assert all(0 < x <= z[0, 0, 0] for x in z.values())
    assert weight(counts[None]) > 0
    for h in z:
        for i in range(3):
            if h[i]:
                cleared = tuple(v if k != i else 0 for k, v in enumerate(h))
                assert z[h] <= z[cleared]
    ratio = z[1, 1, 0] / z[0, 1, 0]
    assert ratio < 1
    print(f"八元置换群 {8**6:,} 个联络、8 个平坦扇区和逐缝上端通过，半移比为 {ratio}。")


def test_central_extension():
    """非分裂中心扩张、双末缝、补正的符号与局部常共轭。"""
    def multiply(a, b, k):
        z, x, y = a
        w, u, v = b
        return ((z + w + x * v) % k, (x + u) % k, (y + v) % k)

    def inverse(a, k):
        z, x, y = a
        return ((-z + x * y) % k, -x % k, -y % k)

    def word(m, *letters):
        v = (0, 0, 0)
        for letter in letters:
            v = multiply(v, letter, m)
        return v

    def conjugate(g, h, k):
        return word(k, g, h, inverse(g, k))

    # G=C2、D=C2² 时的 H 在 2×1 内格上有 8^4 个联络。
    # 两张面价分别由相邻竖边与一对水平边计算。
    group = tuple(product(range(2), repeat=3))
    for x, y, z in product(group, repeat=3):
        assert word(2, x, y, z) == multiply(x, word(2, y, z), 2)
    sectors = defaultdict(F)
    for a, b, c, d in product(group, repeat=4):
        f0 = word(2, a, d, inverse(a, 2), inverse(c, 2))
        f1 = word(2, b, c, inverse(b, 2), inverse(d, 2))
        if any(f0[1:]) or any(f1[1:]):
            continue
        hx, hy = word(2, a, b)[1:], c[1:]
        sectors[hx, hy] += F(1, 8**4 * 3**(f0[0] + f1[0]))
    assert len(sectors) == 4**2
    for (x, y), weight in sectors.items():
        comm = (x[0] * y[1] - x[1] * y[0]) % 2
        ordinary = sum(F(1, 4 * 3**((a ^ b) + (a ^ b ^ comm)))
                       for a, b in product(range(2), repeat=2))
        assert weight == ordinary / 4**3
    assert sectors[(1, 0), (0, 1)] < sectors[(0, 0), (0, 0)]

    # 在 C8 的中心中取核 4C8，降到 C4。检验升降时 A 值余项及相反定向。
    for x, y, u, v in product(range(8), repeat=4):
        a, b = (0, x, y), (0, u, v)
        c = word(8, a, b, inverse(a, 8), inverse(b, 8))
        assert c == ((x * v - y * u) % 8, 0, 0)
        for lift in (0, 4):
            old_face = ((lift - c[0]) % 8, 0, 0)
            tagged = word(8, old_face, c)
            assert tagged[0] % 4 == 0
            assert (-(old_face[0]) - c[0]) % 8 == -tagged[0] % 8 == lift

    # C3² 中 n 个分离缺陷。大小为 1 的局部环作插入，
    # 连接两环的路径可跨片平移缝。组内自旋只沿树独立重标。
    n, m = 5, 3
    generator = (0, 0, 1)
    paths = [(0, 1, 0)] + [(0, 0, 0)] * (n - 1)
    spins = [conjugate((0, j, 0), generator, m) for j in range(m)]
    values = {}
    for seam in (False, True):
        for state in product(range(m), repeat=n):
            signs = []
            for i in range(n):
                link = paths[i] if seam else (0, 0, 0)
                loop = word(m, spins[state[i]], link,
                            inverse(spins[state[(i + 1) % n]], m), inverse(link, m))
                assert loop[1:] == (0, 0)
                assert loop[0] == (state[i] - state[(i + 1) % n] - link[1]) % m
                signs.append(2 if loop[0] == 0 else -1)
            values[seam, state] = signs
    for chosen in subsets(range(n)):
        averages = [sum(prod(values[twist, state][i] for i in chosen)
                        for state in product(range(m), repeat=n)) for twist in (False, True)]
        assert (averages[0] == averages[1]) == (len(chosen) != n)
    assert values[True, (0,) * n][0] != values[False, (0,) * n][0]
    print("中心扩张的 4,096 个小格联络、4,096 对八阶中心交换子和 32 组自旋平均通过。")


def test_framed_branches():
    """§18 的非分裂玩具。共轭翻转提升中心，只在标架中算消去条件。"""
    # (x,y,z,s,f) 的头三坐标为模 4 Heisenberg 群，z 再降至模 2。
    # 分支代表 j 翻转 x,z，平方为独立的二元中心 s。故 F 不分裂。
    def mul(a, b, modulus):
        x, y, z, s, f = a
        u, v, w, t, g = b
        sign = 1 - 2 * f
        return ((x + sign * u) % 4, (y + v) % 4,
                (z + sign * w + x * v) % modulus, s ^ t ^ (f & g), f ^ g)

    def inv(a, modulus):
        x, y, z, s, f = a
        sign = 1 - 2 * f
        return (-sign * x % 4, -y % 4, sign * (x * y - z) % modulus, s ^ f, f)

    def conj(a, b, modulus):
        return mul(mul(a, b, modulus), inv(a, modulus), modulus)

    j = (0, 0, 0, 0, 1)
    unity = (0, 0, 0, 0, 0)
    center = (0, 0, 1, 0, 0)
    g0 = tuple(product(range(4), range(4), range(2), range(2), [0]))
    for modulus in (2, 4):
        for a in product(range(4), range(4), range(modulus), range(2), range(2)):
            assert mul(a, inv(a, modulus), modulus) == unity
            if a[-1]:
                assert mul(a, a, modulus)[3] == 1
        assert conj(j, center, modulus) == inv(center, modulus)
    assert conj(j, center, 2) == center and conj(j, center, 4) != center

    # c 在两根标准 D 缝上给提升交换子 +1。枚举两根 G0 圈的 4 种提升。
    histogram = Counter()
    for a, b in product(g0, repeat=2):
        weight = []
        for ka, kb in product((0, 2), repeat=2):
            u = a[:2] + (a[2] + ka,) + a[3:]
            v = b[:2] + (b[2] + kb,) + b[3:]
            indicators = []
            for frame in (unity, j):
                s, t = conj(frame, u, 4), conj(frame, v, 4)
                comm = mul(conj(s, t, 4), inv(t, 4), 4)
                indicators.append(mul(comm, center, 4) == unity)
            weight.append(tuple(indicators))
        assert len(set(weight)) == 1
        assert sum(weight[0]) == (mul(conj(a, b, 2), inv(b, 2), 2) == center)
        histogram[weight[0]] += 1
    assert histogram == {(False, False): 2560, (False, True): 768, (True, False): 768}
    print("非分裂分支上 4,096 对圈各 4 种提升通过，两份标架各有 768 对单独命中。")


def test_twisted_oscillators():
    """二元中心的刚性磁标、角色投影与 (61) 两片的有理 Gram 矩阵。"""
    bits = tuple(product(range(2), repeat=2))
    triples = tuple(product(range(2), repeat=3))

    def symplectic(a, b):
        return (a[0] * b[1] - a[1] * b[0]) % 2

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b)) % 2

    def ldl_check(matrix):
        a = [row[:] for row in matrix]
        for i in range(len(a)):
            assert a[i][i] > 0
            for r in range(i + 1, len(a)):
                for k in range(i + 1, len(a)):
                    a[r][k] -= a[r][i] * a[i][k] / a[i][i]

    # Q8/{±1} 是二元辛平面，交换子即辛积。枚举空间中心像。
    representatives = {}
    for x, y, z in product(bits, repeat=3):
        m = (symplectic(y, z), symplectic(z, x), symplectic(x, y))
        if any(m):
            representatives.setdefault(m, (x, y, z))
    assert len(representatives) == 7
    q = F(1, 3)
    levels = (q**2, F(1, 12), F(1, 13))
    matrices = 0
    for m, space in representatives.items():
        angles = {tuple(symplectic(u, v) for v in space) for u in bits[1:]}
        assert len(angles) == 3 and (0, 0, 0) not in angles
        assert {tuple(symplectic(t, v) for v in space) for t in bits} == {
            e for e in triples if not dot(m, e)
        }
        for chi in triples:
            gram = [[F(0) for _ in range(5)] for _ in range(5)]
            for t in bits:
                e = tuple(symplectic(t, v) for v in space)
                phases = [(-1)**symplectic(t, v) for v in bits[1:]]
                # 每根空间角只保留一对相反频率，各有两个横向极化。
                weight = prod((1 - u * phase)**-4 for u, phase in zip(levels, phases))
                sign = phases[0]

                def mehler(a, b):
                    # (61) 的两次半圈高斯，插入 exp(-a*omega*|x|²)，实维数为二。
                    x = 1 + q*q + a * (1 - q*q)
                    y = 1 + q*q + b * (1 - q*q)
                    return 1 / (x * y - q*q * (1 + sign)**2)

                assert mehler(0, 0) == (1 - sign * q*q)**-2
                rest = (-1)**dot(e, chi) * weight / mehler(0, 0)
                for a, b in product(range(5), repeat=2):
                    gram[a][b] += rest * mehler(a, b)
            assert all(gram[a][b] == gram[b][a] for a, b in product(range(5), repeat=2))
            ldl_check(gram)
            matrices += 1
    # 同一个辅助扩张的两种标记法。第二种把全部电分量放在时间边。
    for order in (2, 3, 4):
        axes = list(combinations(range(4), 2))
        for w in product(range(order), repeat=6):
            eta = [[0] * 4 for _ in range(4)]
            for (i, j), z in zip(axes, w):
                eta[j][i] = z
            for alternate in (False, True):
                if alternate:
                    for j in range(1, 4):
                        eta[0][j] = -eta[j][0] % order
                        eta[j][0] = 0
                assert tuple((eta[j][i] - eta[i][j]) % order for i, j in axes) == w
    assert F(1, 3) - F(1, 8) == F(5, 24)
    print(f"统一中心标记及 {matrices} 个刚性磁电块的五阶有理 Mehler 矩阵严格正定。")


def test_twisted_su2():
    """(80) 的七个刚性磁标。Poisson 两侧独立分点，首层振子另作有限枚举。"""
    from math import asinh, exp, erfc, fsum, pi, sin, sqrt
    vectors = tuple(product(range(2), repeat=3))
    zero = vectors[0]

    def dot(a, b):
        return sum(u * v for u, v in zip(a, b)) % 2

    def vacuum(m, split):
        # 原格为 Z³ 去掉 {0,m}+2Z³。后者指标为 4，
        # 对偶为半整格中的 k/2，要求 k·m 偶。
        def long_terms():
            for x in product(range(-9, 10), repeat=3):
                if tuple(t % 2 for t in x) in (zero, m):
                    continue
                u = pi * sum(t*t for t in x)
                yield exp(-u * split) * (split + 1/u) / u

        def short_terms():
            for k in product(range(-18, 19), repeat=3):
                factor = int(all(t % 2 == 0 for t in k)) - int(dot(k, m) == 0) / 4
                if not factor:
                    continue
                u = pi * sum(t*t for t in k) / 4
                yield factor * 2 * (sqrt(split) * exp(-u / split)
                                    - sqrt(pi*u) * erfc(sqrt(u / split)))

        return 4 * (fsum(long_terms()) + fsum(short_terms()))

    def lattice_vacuum(n):
        # 直接求同一 n³ 周期格的自由频率和。二元空间角只依赖非零位数。
        parts = [[sin(pi * (j + shift/2) / n)**2 for j in range(n)]
                 for shift in (0, 1)]
        sums = [2*n*fsum(asinh(sqrt(x+y+z)) for x, y, z in
                         product(*([parts[1]] * d + [parts[0]] * (3-d))))
                for d in range(4)]
        return [x - sums[0] for x in sums]

    lattice = [lattice_vacuum(n) for n in (8, 16, 32, 64)]
    vacua, multiplicities = {}, Counter()
    max_error = 0.
    for m in vectors[1:]:
        values = [vacuum(m, s) for s in (0.5, 1.0, 1.5)]
        assert max(values) - min(values) < 1e-11 and min(values) > 0
        v = values[1]
        assert abs(vacua.setdefault(sum(m), v) - v) < 1e-11
        weights = [sum(t) for t in vectors[1:] if not dot(m, t)]
        assert len(weights) == 3
        errors = [abs(fsum(row[w] for w in weights) - v) for row in lattice]
        assert all(x > 2*y > 0 for x, y in zip(errors, errors[1:]))
        max_error = max(max_error, errors[-1])
        for chi in vectors:
            # 二元反对称阵 m 对 chi 的作用。
            theta = tuple((m[i-2] * chi[i-1] + m[i-1] * chi[i-2]) % 2
                          for i in range(3))
            assert dot(m, theta) == 0
            d = sum(theta)
            if not d:
                assert chi in (zero, m)
                multiplicities[1] += 1
                continue
            # 每个非零颜色模至少耗 pi。pi*sqrt(3)<2pi，首层只有单量子。
            shell = Counter()
            for k in product(range(-2, 3), repeat=3):
                if tuple(u % 2 for u in k) == theta:
                    shell[sum(u*u for u in k)] += 2
            assert min(shell) == d and shell[d] == 2**(1+d)
            multiplicities[shell[d]] += 1
    assert sum(multiplicities.values()) == 56 and multiplicities[1] == 14
    print("SU(2) 三类真空位移近似", ", ".join(f"{vacua[d]:.10f}" for d in (1, 2, 3)),
          "。56 块最低重数统计", dict(sorted(multiplicities.items())))
    print(f"用 8³ 至 64³ 格直接复算自由频率和，末格最大差 {max_error:.7f}。")


def test_endpoint_control():
    """两处错误端点的路径插入与 (71)–(73)，四态真转移的有理例。"""
    from math import sqrt
    states = range(4)
    # 独立的两次反转对称平滑。前两态属于所测标号。
    def test_case(denom):
        q = [[F(1, 4*denom) + ((denom - 1) * F(1, 2*denom) if i//2 == j//2 else 0)
              for j in states] for i in states]

        def mult(a, b):
            return [[sum(a[i][k] * b[k][j] for k in states) for j in states] for i in states]

        def tr(a):
            return sum(a[i][i] for i in states)
        qa = mult(q, q)
        q2a = mult(qa, qa)
        # a 取 2 步，d_* 取 4 步。带变量为路径中点的真状态。
        bad = [[sum(q[i][k] * q[k][j] for k in states
                    if (k < 2) != (i < 2) or (k < 2) != (j < 2))
                for j in states] for i in states]
        assert sum(t*t for row in bad for t in row) <= tr(mult(bad, qa))
        assert tr(mult(bad, qa)) <= tr(q2a)
        roots, loss = 0., 0.
        for y in (0, 1):
            b = [[q[i][y]*q[y][j] for j in states] for i in states]
            bp = [[b[i][j]*int(i < 2 and j < 2) for j in states] for i in states]
            c = mult(mult(q, b), q)
            cp = mult(mult(q, bp), q)
            assert tr(mult(c, c)) == tr(c)**2
            roots += sqrt(float(tr(mult(c, c))))
            loss += sqrt(float(sum((c[i][j]-cp[i][j])**2 for i, j in product(states, repeat=2))))
        g = [sqrt(float(qa[i][i])) for i in states]
        correction = sum(g[i] * float(bad[i][j]) * g[j] for i, j in product(states, repeat=2))
        assert loss <= correction + 1e-12
        assert roots <= sum(float(qa[i][i]) for i in (0, 1)) + correction + 1e-12
        return correction

    estimates = [test_case(2**k) for k in range(1, 10)]
    assert all(a > b > 0 for a, b in zip(estimates, estimates[1:]))
    print("四态路径的 9 组端点误读、对角压缩和 Hilbert–Schmidt 上端通过。")


def test_thermal_contours():
    """(83)、(87)、(88) 和 §25.3 的离线检查。"""
    from math import cos, cosh, exp, log, pi
    for length in (3, 4, 7, 12):
        for energy in (0.21, 0.9):
            for angle in (0.2, 1.5, pi):
                spectrum = prod(2 * (cosh(energy) - cos((2*pi*k + angle)/length))
                                for k in range(length))
                assert abs(spectrum / (2*(cosh(length*energy)-cos(angle))) - 1) < 1e-11
                x = exp(-length*energy)
                assert log((1 - 2*x*cos(angle) + x*x)/(1-x)**2) > 0

    # (87) 中先作全部反射，再只对有检验的一格压缩。
    def mul(a, b):
        return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2))
                     for i in range(2))

    def tr_product(*matrices):
        p = ((1, 0), (0, 1))
        for x in matrices:
            p = mul(p, x)
        return p[0][0] + p[1][1]

    base = ((5, 1), (1, 3))
    cases = (base, ((2, 0), (1, 1)), ((1, 1), (0, 2)))
    for q in (1, 2, 3):
        count = 2*q
        for pattern in product(cases, repeat=count):
            first, second = 1, 1
            for a in pattern:
                pair = mul(tuple(zip(*a)), a)
                first *= tr_product(*([pair] * q))
                second *= (tr_product(*([base] * count)) if a == base else tr_product(pair)**q)
            assert tr_product(*pattern)**count <= first <= second

    # 三维网格上的全体坏顶点集。判据为第一轴非平凡时间扭曲
    # 在所有好顶点闭路上取零。按 §25.3 还原闭上链，再找一张障碍。
    shape = (3, 2, 2)
    vertices = list(product(*(range(n) for n in shape)))
    lookup = {x: i for i, x in enumerate(vertices)}

    def step(i, axis):
        y = list(vertices[i])
        y[axis] = (y[axis]+1) % shape[axis]
        return lookup[tuple(y)]

    edges = [(i, step(i, a), int(a == 0 and x[0]+1 == shape[0]))
             for i, x in enumerate(vertices) for a in range(3)]
    adj = [[] for _ in vertices]
    for i, j, charge in edges:
        adj[i].append((j, charge))
        adj[j].append((i, charge))
    faces = [(3*i+a, 3*step(i, a)+b, 3*step(i, b)+a, 3*i+b)
             for i in range(len(vertices)) for a, b in combinations(range(3), 2)]
    lines = [{3*i for i, x in enumerate(vertices) if x[1:] == transverse}
             for transverse in product(range(2), repeat=2)]
    total, smallest = 0, len(vertices)
    for mask in range(1 << len(vertices)):
        bad = {i for i in range(len(vertices)) if (mask >> i) & 1}
        values = {}
        ok = True
        for origin in range(len(vertices)):
            if origin in bad or origin in values:
                continue
            values[origin], stack = 0, [origin]
            while stack:
                i = stack.pop()
                for j, charge in adj[i]:
                    if j in bad:
                        continue
                    new = values[i] ^ charge
                    if j not in values:
                        values[j] = new
                        stack.append(j)
                    ok &= values[j] == new
        if not ok:
            continue
        total += 1
        smallest = min(smallest, len(bad))
        support = {k for k, (i, j, v) in enumerate(edges)
                   if v ^ values.get(i, 0) ^ values.get(j, 0)}
        assert all(edges[k][0] in bad or edges[k][1] in bad for k in support)
        neighbors = {k: set() for k in support}
        for face in faces:
            active = support.intersection(face)
            assert len(active) % 2 == 0
            for k in active:
                neighbors[k].update(active)
        found = False
        while support:
            start = support.pop()
            comp, stack = {start}, [start]
            while stack:
                new = neighbors[stack.pop()] & support
                stack.extend(new)
                comp.update(new)
                support -= new
            if not len(lines[0] & comp) % 2:
                continue
            assert all(len(line & comp) % 2 for line in lines)
            marked = {next(i for i in edges[k][:2] if i in bad) for k in comp}
            assert 6 * len(marked) >= len(comp) >= 4
            found = True
        assert found
    assert smallest == 4
    print(f"三维 4,096 个坏集有 {total} 个挡住全部第一轴奇绕路，最少 {smallest} 个坏点。")


def rect(shape):
    return product(*(range(n) for n in shape))


def cells(shape, opened):
    d = len(shape)
    for x in rect(shape):
        for i in range(d):
            if not opened or i == d - 1 or x[-1] != shape[-1] - 1:
                yield i, x


def shift(shape, x, mu, step=1):
    return tuple((v + step * (mu == j)) % n for j, (v, n) in enumerate(zip(x, shape)))


def boundary(values, shape, opened, modulus):
    """以缺失轴为对偶方向，返回所有内部顶点的散度。"""
    d = len(shape)
    interior = shape[:-1] + (shape[-1] - int(opened),)
    return tuple(sum(values.get((i, x), 0) - values.get((i, shift(shape, x, i)), 0)
                     for i in range(d)) % modulus for x in rect(interior))


def winding(values, shape, modulus):
    return sum(v for (i, x), v in values.items()
               if i == len(shape) - 1 and x[-1] == 0) % modulus


def test_slabs():
    projection_cases = 0
    corrector_cases = 0
    ties = 0
    for d, opened in product((2, 3), (False, True)):
        base = (2,) * d
        edges = list(cells(base, opened))
        for scale in (2, 3):
            big = tuple(scale * n for n in base)
            fine = list(cells(big, opened))
            preimages = {}
            for i, x in edges:
                end = tuple((a + 1) * scale - 1 for a in x)
                for j in range(scale):
                    dest = (i, shift(big, end, i, -j))
                    assert dest not in preimages
                    preimages[dest] = (i, x)
            assert preimages.keys() <= set(fine)
            projected = Counter()
            # 包括开口时没有跨越边界的完全随机散度零流。
            rng = Random(419 + d + scale)
            flow = defaultdict(int)
            for _ in range(40):
                i, j = sorted(rng.sample(range(d), 2))
                x = tuple(rng.randrange(n - (2 if opened and h == d - 1 else 0))
                          for h, n in enumerate(big))
                xi, xj = shift(big, x, i), shift(big, x, j)
                xij = shift(big, xi, j)
                assert xij == shift(big, xj, i)
                c = rng.randrange(1, 7)
                for e, sgn in [((i, xi), 1), ((j, xij), 1), ((i, xij), -1), ((j, xj), -1)]:
                    flow[e] = (flow[e] + sgn * c) % 7
            for y in range(big[-1]):
                flow[d - 1, (0,) * (d - 1) + (y,)] += 3
            assert flow.keys() <= set(fine)
            assert not any(boundary(flow, big, opened, 7))
            assert winding(flow, big, 7) == 3
            for s in rect((scale,) * d):
                coarse = {}
                for i, x in edges:
                    translated = tuple(a * scale + b for a, b in zip(x, s))
                    footprint = []
                    for r in rect(tuple(scale if h != i else 1 for h in range(d))):
                        raw = tuple(a + b for a, b in zip(translated, r))
                        if opened:
                            assert raw[-1] < big[-1]
                        y = tuple(t % n for t, n in zip(raw, big))
                        footprint.append((i, y))
                    projected.update(footprint)
                    # 逐个基向量核查 P_s I=1，无须枚举所有系数。
                    assert [preimages[e] for e in footprint if e in preimages] == [(i, x)]
                    coarse[i, x] = sum(flow.get(e, 0) for e in footprint) % 7
                    projection_cases += 1
                assert not any(boundary(coarse, base, opened, 7))
                assert winding(coarse, base, 7) == 3
            assert projected.keys() <= set(fine)
            assert max(projected.values()) <= scale ** (d - 1)

        if d == 2:
            allbits = range(1 << len(edges))
            closed = {}
            for bits in allbits:
                field = {e: (bits >> j) & 1 for j, e in enumerate(edges)}
                if not any(boundary(field, base, opened, 2)):
                    closed[bits] = winding(field, base, 2)
            assert min(b.bit_count() for b in closed if closed[b]) == base[-1]
            for observed in allbits:
                cost = min((observed ^ b).bit_count() for b in closed)
                outcomes = {closed[b] for b in closed if (observed ^ b).bit_count() == cost}
                if len(outcomes) > 1:
                    ties += 1
                    assert 2 * cost >= base[-1]
                corrector_cases += 1
    assert ties > 0
    print(f"开带及全环的 {projection_cases:,} 个错位回读、{corrector_cases} 个最小修正实例通过，其中 {ties} 个绕圈平局。")


def subsets(s):
    a = sorted(s)
    for j in range(len(a) + 1):
        for choice in combinations(a, j):
            yield frozenset(choice)


def test_signed_gas():
    """旗有固定的非空库存。支集冲突与人工分组用的加厚邻域分别计数。"""
    flags = frozenset(range(5))
    endpoint = 30
    records = []

    def add(inventory, support, extra, value):
        p = frozenset(support)
        f = frozenset(inventory)
        assert f and f <= p
        records.append((f, p, p | set(extra), F(value)))

    # 单旗正项保证总和为正。其余项含重叠、读到非库存邻旗和跨组冲突。
    for i in flags:
        add([i], [i], [], 1)
        add([i], [i, 10 + (i % 2)], [20 + i % 3], F((-1)**i, 11 + i))
        add([i], [i, (i + 1) % 5], [endpoint] if i == 1 else [], F(-1, 31 + i))
    for i in range(4):
        add([i, i + 1], [i, i + 1, 15 + i], [20 + i % 3], F(-1, 19 + i))
    add([0, 2], [0, 2, 18], [1, endpoint], F(1, 7))
    add([3], [3, 18], [4], F(-1, 21))
    add([4], [4, 16], [endpoint], F(-1, 17))

    def label(i, b, alpha):
        f, p, h, c = records[i]
        if p & b != f:
            return F(0)
        # 允许改动只读不占的邻域和端点条件。
        return c * (1 + F(len((h - p) & b), 13)) * (1 + F(alpha * (endpoint in h), 5))

    @lru_cache(None)
    def covers(b, todo, used):
        if not todo:
            return ((),)
        x = min(todo)
        result = []
        for i, (f, p, _, _) in enumerate(records):
            if x not in f or not f <= todo or p & used or p & b != f:
                continue
            for rest in covers(b, todo - f, used | p):
                result.append((i,) + rest)
        return tuple(result)

    @lru_cache(None)
    def direct(b, alpha):
        return sum((prod((label(i, b, alpha) for i in family), start=F(1))
                    for family in covers(b, b, frozenset())), F(0))

    groups = []
    for b in subsets(flags):
        assert direct(b, 0) > 0 and direct(b, 1) > 0
        if not b:
            continue
        for family in covers(b, b, frozenset()):
            reached = set(records[family[0]][2])
            for _ in range(len(family)):
                for i in family:
                    if reached & records[i][2]:
                        reached.update(records[i][2])
            if not all(reached & records[i][2] for i in family):
                continue
            w = tuple(prod(label(i, b, alpha) for i in family) for alpha in range(2))
            if w[0] != w[1]:
                assert endpoint in reached
            groups.append((b, frozenset(reached), w))

    @lru_cache(None)
    def families(b, used, partial):
        if not b:
            return ((),)
        x = min(b)
        result = []
        if partial:
            result.extend(families(b - {x}, used, True))
        for i, (covered, support, _) in enumerate(groups):
            if x not in covered or not covered <= b or support & used:
                continue
            for rest in families(b - covered, used | support, partial):
                result.append((i,) + rest)
        return tuple(result)

    def info(family):
        a, h = frozenset(), frozenset()
        for i in family:
            a = a | groups[i][0]
            h = h | groups[i][1]
        return a, h

    @lru_cache(None)
    def restricted(b, blocked):
        return sum((prod((groups[i][2][0] for i in fam), start=F(1))
                    for fam in families(b, blocked, False)), F(0))

    seen_layers = Counter()

    @lru_cache(None)
    def release(b, blocked):
        if not blocked or not b:
            return direct(b, 0)
        total = direct(b, 0)
        for family in families(b, frozenset(), True):
            if not family or any(not (groups[i][1] & blocked) for i in family):
                continue
            a, h = info(family)
            term = (-1)**len(family) * prod(groups[i][2][0] for i in family)
            total += term * release(b - a, h)
            seen_layers[len(family)] += 1
        assert total == restricted(b, blocked)
        return total

    terms = 0
    for b in subsets(flags):
        for alpha in (0, 1):
            assembled = sum((prod((groups[i][2][alpha] for i in family), start=F(1))
                             for family in families(b, frozenset(), False)), F(0))
            assert assembled == direct(b, alpha)
            assert len(families(b, frozenset(), False)) == len(covers(b, b, frozenset()))
        for i, (a, h, _) in enumerate(groups):
            if not b & a:
                assert release(b, h) == restricted(b, h)
        changed = direct(b, 0)
        for family in families(b, frozenset(), True):
            if not family:
                continue
            diff = prod(groups[i][2][1] - groups[i][2][0] for i in family)
            if diff:
                a, h = info(family)
                changed += diff * release(b - a, h)
                terms += 1
        assert changed == direct(b, 1)
    assert terms and seen_layers[2] and direct(flags, 0) != direct(flags, 1)
    print(f"带符号气体的 {len(groups)} 个连通组、{release.cache_info().currsize} 个容斥子问题和 {terms} 个非零端点差项通过。")


def audit_october(root):
    """指纹锁定与显式调用扫描。未调用 Lean elaborator。"""
    manifest = root.parent / "SOURCES.sha256"
    assert sha256(manifest.read_bytes()).hexdigest() == (
        "7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329"
    )
    expected = {
        "Gauge/Casimir.lean": (30, 99, 118, 142),
        "Next/STATIONARY/Joint/OnShell.lean": (85, 99),
        "Next/STATIONARY/Films/LeadingRay.lean": (408,),
        "Next/MAXWELL/Simple.lean": (46, 72),
        "Push/FINITE_DETECTION/NoLinear.lean": (35,),
        "Push/LOOP_COEFFICIENT/Color.lean": (37, 76),
        "Push/STRESS_FLUX/Color.lean": (42, 68, 75, 86),
        "Extra/WEAK_SCALING_ACTLAW/Color.lean": (30, 67),
        "UVNext/FREE_STRESS_CERTIFICATE/Color.lean": (42, 90),
        "RG08/Rudder/Loop/Console.lean": (60,),
        "AnalyticBridge/VERIFIED_RESET_STEP/Projection.lean": (39,),
    }
    files = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, rel = line.split(maxsplit=1)
        if rel.startswith("YM/") and rel.endswith(".lean"):
            files[rel[3:]] = digest
    assert len(files) == 9457
    assert set(files) == {p.relative_to(root).as_posix() for p in root.rglob("*.lean")}
    pattern = re.compile(r"\b(?:ideals|invariant_scalar|bilinear_real)\b")
    observed = {}
    for rel, digest in files.items():
        data = (root / rel).read_bytes()
        assert sha256(data).hexdigest() == digest, rel
        txt = data.decode()
        if pattern.search(txt):
            matches = tuple(i for i, s in enumerate(txt.splitlines(), 1)
                            if re.search(r"\.ideals\b|\b(?:invariant_scalar|bilinear_real)\b", s))
            if matches:
                observed[rel] = matches
    assert observed == expected, observed
    print(f"十月固定版 {len(files):,} 个 Lean 文件及 {sum(map(len, expected.values()))} 个原语位置一致。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--october", metavar="YM", type=Path, help="十月固定版 YM/ 目录")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("请勿关闭 Python 断言")
    test_shape_arithmetic()
    enumerate_wreath()
    test_central_extension()
    test_framed_branches()
    test_twisted_oscillators()
    test_twisted_su2()
    test_endpoint_control()
    test_thermal_contours()
    test_slabs()
    test_signed_gas()
    if args.october:
        audit_october(args.october)
    print("全部所选复算通过。无真实四维低温数据。")


if __name__ == "__main__":
    main()
