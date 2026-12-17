#!/usr/bin/env python3
"""SE 167 的有限复算，仅依赖 Python 标准库。

所有长度、宽度和位移都是整数格步。Q8 只用于有限群的 Wilson 恒等式，
没有用这个离散群给连续 SU(2) 的谱尾或质量隙作估计。
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import asinh, cos, exp, gcd, log, pi, sin, sqrt, tanh
from random import Random


def verify(ok, message):
    if not ok:
        raise ArithmeticError(message)


# Q8 元素 0,1,2,3 表示 1,i,j,k，另加 4 表示取反。
GROUP = range(8)


def quaternion_product(a, b):
    i, j = a % 4, b % 4
    sign = (a // 4) ^ (b // 4)
    if i == 0 or j == 0:
        k = i + j
    elif i == j:
        k, sign = 0, sign ^ 1
    else:
        k = 6 - i - j
        sign ^= int((i, j) not in ((1, 2), (2, 3), (3, 1)))
    return k + 4 * sign


MUL = [[quaternion_product(a, b) for b in GROUP] for a in GROUP]
INV = [a ^ (4 if a % 4 else 0) for a in GROUP]
CONJ = [[MUL[MUL[g][a]][INV[g]] for a in GROUP] for g in GROUP]
# w(g)=2 exp(log(2) Re g)，共同逐面因子在每次比较中相同。
WGT = [4, 2, 2, 2, 1, 2, 2, 2]


def commutator(a, b):
    return MUL[CONJ[a][b]][INV[b]]


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def scalar(a, b):
    return sum(x * y for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def minus(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def trace_product(a, b):
    return scalar(a, transpose(b))


def test_wilson_transfer():
    """一空间点、三条空间圈、四个时间步。精确枚举时间键并按 Gauss 轨道压缩。"""
    verify(all(MUL[MUL[a][b]][c] == MUL[a][MUL[b][c]]
               for a, b, c in product(GROUP, repeat=3)), "Q8 结合律")
    verify(MUL[1][2] != MUL[2][1] and all(MUL[a][INV[a]] == 0 for a in GROUP),
           "逆与非交换")
    # 卷积权的矩阵是 2I + 2 11^T - R_{-1}。
    # 常数、中心偶正交、中心奇三个子空间上的本征值依次为 17,1,3。
    conv = [[WGT[MUL[a][INV[b]]] for b in GROUP] for a in GROUP]
    verify(all(conv[i][j] == 2 + 2 * (i == j) - (i == (j ^ 4))
               for i, j in product(GROUP, repeat=2)), "单键卷积")
    verify(sum(conv[0]) == 17, "常数根")
    all_states = list(product(GROUP, repeat=3))
    orbits = {}
    for u in all_states:
        orbit = {tuple(CONJ[g][a] for a in u) for g in GROUP}
        orbits[min(orbit)] = sorted(orbit)
    reps = sorted(orbits)
    size = [len(orbits[u]) for u in reps]
    verify(sum(size) == 512 and len(reps) == 176, "空间点的同步共轭轨道")
    mag = []
    for u in reps:
        loops = [commutator(u[i], u[j]) for i in range(3) for j in range(i)]
        verify(all(g in (0, 4) for g in loops), "Q8 磁面")
        mag.append(2 ** loops.count(0))

    def magnetic_band(u, v):
        # f 读首片原圈及第一、二张时间面，不要求端点交换不变。
        val = hit = 0
        for g in GROUP:
            a, b, c = (MUL[CONJ[g][y]][INV[x]] for x, y in zip(u, v))
            w = WGT[a] * WGT[b] * WGT[c]
            val += w
            if u[2] % 4 and a == 0 and b != 4:
                hit += w
        return val, hit

    raw, raw_hit = [], []
    for i, u in enumerate(reps):
        row, hits = [], []
        for j, v in enumerate(reps):
            val, hit = magnetic_band(u, v)
            row.append(mag[i] * mag[j] * val)
            hits.append(mag[i] * mag[j] * hit)
        raw.append(row)
        raw_hit.append(hits)
    rng = Random(167)
    for _ in range(100):
        u, v = rng.choice(reps), rng.choice(reps)
        verify(magnetic_band(u, v) == magnetic_band(
            rng.choice(orbits[u]), rng.choice(orbits[v])), "独立端点 Gauss 平均")
    verify(raw == transpose(raw) and raw_hit != transpose(raw_hit), "伴随须反射门")
    # 在轨道代表的函数空间，核的列乘轨道大小。物理伴随先转原核再乘列权。
    def op(kernel):
        return [[val * n for val, n in zip(row, size)] for row in kernel]

    w, k, kt = op(raw), op(raw_hit), op(transpose(raw_hit))
    w2 = multiply(w, w)
    wk, kw, wkt = multiply(w, k), multiply(k, w), multiply(w, kt)
    full = trace_product(w2, w2)
    single = trace_product(wk, w2)
    mirrored = trace_product(wkt, wk)
    plain = trace_product(wk, wk)
    verify(0 < plain < mirrored < single < full, "SE23 及 SE47 的严格有限例")
    # 非同位移核的平方范数，逐项展开必须保留两端真实时间。
    gap = minus(wk, kw)
    gap_t = minus(multiply(kt, w), wkt)
    squared = trace_product(gap_t, gap)
    direct = sum(Q(size[i], size[j]) * gap[i][j] ** 2
                 for i, j in product(range(len(size)), repeat=2))
    verify(direct == squared and direct > 0, "SE13 原格交换子平方")
    # 同样的两个门来自二元硬标签。平均随机符号保留相同字母的项。
    other_wk, other_wkt = minus(w2, wk), minus(w2, wkt)
    sign_wk, sign_wkt = minus(wk, other_wk), minus(wkt, other_wkt)
    verify(full + trace_product(sign_wkt, sign_wk) ==
           2 * (mirrored + trace_product(other_wkt, other_wk)), "SE28 符号求和")
    print("SE2/13/23/28/47  Q8 Wilson orbits", len(reps),
          "P(hit), P(mirror), P(plain)",
          *(round(v / full, 9) for v in (single, mirrored, plain)))


def test_sheared_lattice():
    """同一份带缝四维原边的两组整数周期，逐点、逐边、逐面比对。"""
    rng = Random(16700)
    tests = 0
    for q in (2, 3, 4, 5, 7):
        t, x, y, z = 2 * q, 3, 2, 2
        for a in range(1, q):
            if gcd(a, q) != 1:
                continue
            b = pow(a, -1, q)
            # (t,0),(a*t/q,x) 与 (t/q,b*x),(0,q*x) 的两个基本域。
            def old(v):
                i, j, k, l = v
                return ((i - (j // x) * a * (t // q)) % t, j % x, k % y, l % z)

            def new(v):
                i, j, k, l = v
                return (i % (t // q), (j - (i // (t // q)) * b * x) % (q * x),
                        k % y, l % z)

            source = list(product(range(t), range(x), range(y), range(z)))
            target = list(product(range(t // q), range(q * x), range(y), range(z)))
            verify(set(map(new, source)) == set(target) and
                   all(old(new(v)) == v for v in source), "SE16 两域双射")
            links = {v: tuple(rng.choice(GROUP) for _ in range(4)) for v in source}
            shifted = {v: links[old(v)] for v in target}

            def step(v, j):
                return tuple(k + int(i == j) for i, k in enumerate(v))

            def faces(sites, field, reduce):
                result = {}
                for v in sites:
                    for i in range(4):
                        for j in range(i):
                            g = MUL[field[v][i]][field[reduce(step(v, i))][j]]
                            g = MUL[g][INV[field[reduce(step(v, j))][i]]]
                            g = MUL[g][INV[field[v][j]]]
                            result[(old(v), i, j)] = g
                return result

            first, second = faces(source, links, old), faces(target, shifted, new)
            verify(first == second and set(first.values()) == set(GROUP),
                   "SE16 四维原面")
            for v in product(range(-1, t + 2), range(-1, q * x + 2), range(y), range(z)):
                verify(links[old(v)] == shifted[new(v)], "SE16 原边和反向边")
            tests += 1
    for p in (2, 3, 5, 7, 11, 13):
        verify(sorted(pow(a, -1, p) for a in range(1, p)) == list(range(1, p)),
               "SE41 逆分子")
        for m in range(-3 * p, 3 * p + 1):
            avg = sum(1 - cos(2 * pi * m * a / p) for a in range(1, p)) / p
            verify(abs(avg - int(m % p != 0)) < 2e-14, "SE41 角色平均")
    print("SE16/41  shear charts", tests, "including composite denominator 4")


def rational_rank(rows):
    a = [row[:] for row in rows]
    k = 0
    for j in range(len(a[0])):
        index = next((i for i in range(k, len(a)) if a[i][j]), None)
        if index is None:
            continue
        a[k], a[index] = a[index], a[k]
        pivot = a[k][j]
        a[k] = [v / pivot for v in a[k]]
        for i in range(k + 1, len(a)):
            ratio = a[i][j]
            if ratio:
                a[i] = [x - ratio * y for x, y in zip(a[i], a[k])]
        k += 1
        if k == len(a):
            break
    return k


def test_open_orders():
    """有限指数和的两边同值条件，保留两个不同外能端。"""
    def matching_matrix(roots, two, step_nodes):
        # 两组时右边含 rho，更多组时右边为常数。s=0,1 是解析延拓后两点。
        inputs = list(product(roots, roots))
        rows = []
        for l, r, s in product(range(1, len(roots) + 1),
                               range(1, len(roots) + 1), step_nodes):
            weights = [(1 - a) ** 4 * (1 - b) ** 4 * a ** l * b ** r
                       for a, b in inputs]
            rows.append([w * a ** s for w, (a, b) in zip(weights, inputs)] +
                        [-w * b ** (-s if two else 0)
                         for w, (a, b) in zip(weights, inputs)])
        return rows

    roots = [Q(1, j) for j in (2, 3, 5)]
    for two in (True, False):
        verify(rational_rank(matching_matrix(roots, two, (0, 1))) == 18,
               "SE9 两种次序 18 个未知量")
        verify(rational_rank(matching_matrix(roots, two, (0,))) == 9,
               "只对接一次不能排常数")
        verify(rational_rank(matching_matrix(roots + [Q(1)], two, (0, 1))) == 18,
               "SE9 外端零能不在可恢复部分")

    # 平移不变三点链。按完整联合原子逐项比较变动的一条弧。
    def heat(width, i, j):
        return Q(1, 3) + Q(1, 2 ** width) * (int(i == j) - Q(1, 3))

    def atom(history, shifts, widths):
        p = Q(1)
        for j in range(3):
            p *= heat(widths[j], history[j], (history[(j + 1) % 3] + shifts[j]) % 3)
        return p

    def joint(history):
        i, j, k = history
        return int(i == j or ((i + j * k) % 3 == 1 and k != 0))

    def integral(shifts, widths):
        return sum(joint(v) * atom(v, shifts, widths) for v in product(range(3), repeat=3))

    errors = []
    for scale in (1, 2, 4, 10):
        widths = (scale, scale + 1, scale + 2)
        earlier = (0, 0, 0)
        origin = integral(earlier, widths)
        total = Q(0)
        for j, inc in enumerate((1, 1, 1)):
            later = tuple((x + inc * int(k == j)) % 3 for k, x in enumerate(earlier))
            amount = Q(0)
            for h in product(range(3), repeat=3):
                a, b = h[j], h[(j + 1) % 3]
                # 平凡角色在这条弧上逐原子相消，留下两个非平凡角色之和。
                delta = Q(int(a == (b + later[j]) % 3) -
                          int(a == (b + earlier[j]) % 3), 2 ** widths[j])
                rest = atom(h, earlier, widths) / heat(widths[j], a, (b + earlier[j]) % 3)
                amount += joint(h) * rest * delta
            verify(amount == integral(later, widths) - integral(earlier, widths),
                   "SE11 一条真实移弧的差")
            total += amount
            earlier = later
        verify(total == integral(earlier, widths) - origin and sum(earlier) % 3 == 0,
               "SE11 联合原子望远镜求和")
        errors.append(abs(total))
    verify(errors[0] > 0 and errors[-1] < errors[0] / 100,
           "总位移为零不能在有限格声称精确独立")
    print("SE9/11  rational ranks 18,9,18, finite relocation errors",
          [round(float(e), 8) for e in errors])


def test_interpolation():
    def remainder(z, t):
        return z ** t + (t - 2) * z - (t - 1) * z ** 2

    for t in (3, 5, 11, 40, 120):
        denom = (t - 1) * (t - 2)
        for j in range(1, 100):
            z = Q(j, 100)
            scaled = 2 * remainder(z, t) / denom
            verify(0 <= scaled and float(scaled) <= float(z) * log(float(z)) ** 2 + 1e-14,
                   "SE18 余项与二阶上端")
        verify(remainder(Q(1), t) == 0, "常数根")
        verify(t + (t - 2) - 2 * (t - 1) == 0, "一次项")

    # t 的单位取 2，q=2。两只截面各有 2n^2 个真零窗根，二阶和趋于 2。
    def diff(n, t):
        denom = 4 * (t - 1) * (t - 2)
        zz = [1 + Q(1, n), 1 - Q(1, n)]
        return 2 * n * n * sum(remainder(z * z, t) - remainder(z, t) for z in zz) / denom

    values = [float(diff(n, 7)) for n in (8, 32, 128, 1024)]
    verify(all(32 < n ** 2 * (diff(n, 7) - Q(3, 2)) < 34 for n in (8, 32, 128, 1024)),
           "SE18 首先放大根数")
    moved = float(diff(1024, 1024))
    verify(abs(moved - 1.5) > 0.1, "不能先把 T 与低谱尺度绑定")
    # 正端另有趋零的离散塔。先用相同体积精确消去，再独立看其二阶余项。
    for j in range(1, 9):
        z = 1 - Q(1, 2 ** j)
        for t in (3, 11):
            verify(remainder(z ** 2, t) == z ** (2 * t) +
                   (t - 2) * z ** 2 - (t - 1) * z ** 4, "纯体积项")
    tail = []
    for t in (4, 16, 64, 256):
        tail.append(sum(2 * remainder(1 - Q(1, 2 ** j), t) / ((t - 1) * (t - 2))
                        for j in range(1, 25)))
    verify(all(a > b > 0 for a, b in zip(tail, tail[1:])), "正能塔与零端分开")
    print("SE18/19  order of limits", [round(v, 8) for v in values],
          "moving T", round(moved, 8), "tower", [round(float(v), 8) for v in tail])


def test_rank_and_acceptance():
    rng = Random(2326)
    for size in (10, 50, 200):
        bs = sorted([Q(rng.randrange(1, 20), 10 * size) for _ in range(size)], reverse=True)
        eta = sum(bs) * Q(3, 7)
        n = next(j for j in range(1, size + 1) if sum(bs[:j]) >= eta)
        verify(sum(bs[:n - 1]) < eta and bs[n - 1] * (n - 1) <= eta,
               "SE22 排序截断")
        for _ in range(60):
            f = [Q(rng.randrange(21), 20) for _ in bs]
            mu = sum(b * x for b, x in zip(bs, f))
            hs = sum(x ** 2 for x in f)
            verify(max(0, mu - eta) ** 2 * (n - 1) <= eta * sum(bs) * hs,
                   "SE24 截断后用 Cauchy")
        # SE61-62 的四次和上端。选 f 与平方能量成正比，使 Cauchy 精确取等。
        part = bs[size // 5:]
        fpart = [x / part[0] for x in part]
        contrast = sum(x * y for x, y in zip(part, fpart))
        r4 = contrast ** 2 / sum(x * x for x in part)
        verify(r4 == sum(y * y for y in fpart) and r4 <= len(part),
               "SE61/62 四次和与等号条件")
    # 反查。单取一个最坏行，不能令所有剩余接受集在同一积律下消失。
    universe = set(range(13))
    rows = [{j, (j + 1) % 13, (j + 3) % 13} for j in universe]
    weights = [[Q(1, 13) for _ in universe],
               [Q(1 + i, 91) for i in universe]]

    def mass(p, subset):
        return sum(p[i] for i in subset)

    threshold = Q(1, 11)
    one = rows[0]
    verify(max(mass(weights[0], row - one) for row in rows) > threshold, "单行反查")
    cover = set()
    additions = 0
    for p in weights:
        while max(mass(p, row - cover) for row in rows) > threshold:
            best = max(rows, key=lambda row: mass(p, row - cover))
            cover |= best
            additions += 1
    verify(additions <= len(weights) / threshold and
           max(mass(p, row - cover) for p in weights for row in rows) <= threshold,
           "SE26 分量覆盖")
    # 不能把 SE31 的 Hilbert-Schmidt 小误差直接解释为秩为零。
    bad = [Q(1, 5)] * 7 + [Q(1, 50)] * 193
    gamma = Q(1, 10)
    verify(sum(x >= gamma for x in bad) * gamma ** 2 <= sum(x * x for x in bad),
           "SE31 按奇异值去除方向")
    print("SE22/24/26/31/61/62  exact rank bounds and greedy cover", additions)


def test_candidate_lists():
    def incidence(p, k):
        # 全体非零法向及所有平移给出的候选超平面。列表用位掩码保存。
        points = list(product(range(p), repeat=k))
        rows = []
        for normal in points[1:]:
            cells = [0] * p
            for j, v in enumerate(points):
                scalar_product = sum(a * b for a, b in zip(v, normal)) % p
                cells[scalar_product] |= 1 << j
            rows.extend(cells)
        verify(all(row.bit_count() == p ** (k - 1) for row in rows), "超平面名单宽度")
        frequency = [sum((row >> j) & 1 for row in rows) for j in range(len(points))]
        verify(all(f * p == len(rows) for f in frequency), "超平面候选的边缘")
        counter = Counter()
        for sample in product(rows, repeat=k):
            shared = sample[0]
            for row in sample[1:]:
                shared &= row
            counter[shared.bit_count()] += 1
        # L=n^(1-1/k) 的临界例，交集期望恰为一，且有稳定正概率不空。
        total = len(rows) ** k
        verify(sum(r * f for r, f in counter.items()) == total, "独立名单交集一阶矩")
        verify(3 * counter[0] < 2 * total, "临界指数不能直接作小量")
        return 1 - counter[0] / total

    edge = [incidence(p, k) for p, k in ((3, 2), (5, 2), (2, 3), (3, 3))]
    # 带共同填入候选的两组分量。先按每组的命中概率去掉重号。
    n = 4096
    k = 4
    size = 4
    theta = sqrt((size / n) * size ** (-1 / (k - 1)))
    laws = [[{0, j + 1, j + 257, j + 513} for j in range(256)],
            [{1, j + 1024, j + 1280, j + 1536} for j in range(256)]]
    probs = [{a: Q(f, len(rows)) for a, f in Counter(
        x for row in rows for x in row).items()} for rows in laws]
    heavy = {a for p in probs for a, f in p.items() if f > theta}
    verify(heavy == {0, 1} and len(heavy) <= len(probs) * size / theta,
           "SE36 全体重号")
    for p in probs:
        verify(sum(f ** k for a, f in p.items() if a not in heavy)
               <= size * theta ** (k - 1), "SE36 公共重号以外的交集")
    # 确定性检查 SE35 的逐样本并集关系。
    rows = [{0}, {1}, {2}, {0, 1}, {1, 2}, {2, 0}]
    for true in product(range(3), repeat=3):
        for chosen in product(rows, repeat=3):
            if set.intersection(*chosen) <= {1}:
                verify(true[0] == 1 or len(set(true)) > 1 or
                       any(a not in s for a, s in zip(true, chosen)), "SE35 交集并界")
    print("SE35/36  common junk removed", sorted(heavy),
          "at the boundary Pr(nonempty)", [round(u, 6) for u in edge])


def test_reflected_batches():
    def orbit(b):
        return {tuple((sx * a, sy * c) for a, c in base)
                for base in (b, [(j, i) for i, j in b])
                for sx, sy in product((-1, 1), repeat=2)}

    for k in (1, 2, 7, 30):
        batches = orbit([(4 * j + 1, 4 * j + 2) for j in range(1, k + 1)])
        verify(len(batches) == 8 and len(set(v for b in batches for v in b)) == 8 * k,
               "SE38 一批的八份群像")
        for axis in (0, 1):
            side = [b for b in batches if b[0][axis] > 0]
            verify(len(side) == 4, "SE38 正半边")
            for b in side:
                verify(all(v[axis] > 0 for v in b) and len({v[axis] for v in b}) == k,
                       "SE38 批内正距")
                reflected = tuple(tuple(-x if j == axis else x for j, x in enumerate(v))
                                  for v in b)
                verify(reflected in batches, "SE38 镜像交")
    print("SE38  reflected batches through 240 centers")


def test_empirical_moments():
    # 三个能反复命中的方向和 n 个只能以 1/n 命中的方向。
    fixed = [Q(1), Q(2, 3), Q(1, 4)]
    c = sum(fixed) + 1
    v = sum(x ** 2 for x in fixed)
    for n in (4, 16, 64, 1024):
        vals = fixed + [Q(1, n)] * n
        verify(sum(vals) == c and sum(t * t for t in vals) == v + Q(1, n),
               "SE45 一次命中可有剩余")
    for r in (1, 2, 4, 8, 32, 128):
        first = sum(t * (1 - (1 - t) ** r) ** 2 for t in fixed)
        second = sum(t * t * (1 - (1 - t) ** r) for t in fixed)
        verify(first <= c and 0 <= v - second <= c / (r + 1), "SE45 两个多项式")
    # 按二项律精确算经验次数的三次项。碰撞损失以一次命中付费。
    from math import comb
    for count in (3, 9, 21):
        for t in fixed + [Q(1, 31)]:
            cube = sum(Q(j, count) ** 3 * comb(count, j) * t ** j * (1 - t) ** (count - j)
                       for j in range(count + 1))
            distinct = Q((count - 1) * (count - 2), count ** 2)
            verify(0 <= cube - distinct * t ** 3 <= (1 - distinct) * t,
                   "SE46 碰撞费用")
    # 反查。仅有三次及以上的迹和有界平方和，仍可能藏有整份二次项。
    for n in (4, 16, 64, 1024):
        t = Q(1, n)
        verify(n ** 2 * t ** 2 == 1 and n ** 2 * t ** 3 == t and n ** 2 * t == n,
               "SE45 平方尾反例")
    print("SE44-47  single-hit cost", str(c), "repeatable square", str(v))


def test_controls():
    def theta(t):
        if t < 1:
            return theta(1 / t) / sqrt(t)
        # t>=1，截在 6，正负两侧余项至多 2 exp(-49 pi)/(1-exp(-15 pi))。
        return 1 + 2 * sum(exp(-pi * t * j * j) for j in range(1, 7))

    def flux(x, y, z, j):
        g, rho = 0.7, 0.5
        answer = 1
        for ell in (x, y, z):
            t = j * rho * ell ** 2 / (y * z)
            answer *= (theta(t * g ** 2) * theta(t / g ** 2)) ** 3
        return answer

    v1, v3 = 1 / tanh(pi / 32), 1 / tanh(3 * pi / 32)
    ratios = [(2 * sqrt(v1 * v3) / (v1 + v3)) ** (2 * b) for b in (1, 3)]
    verify(0 < ratios[1] < ratios[0] < 1, "紧圆普通 S1 的必要反查")
    x, z = 128, 1
    f = [flux(x, x, z, j) for j in (1, 2, 3)]
    check = f[0] * f[2] / f[1] ** 2
    verify(abs(check - 64 / 27) < 1e-13 and flux(16, 4, 1, 1) == flux(128, 4, 1, 1),
           "方盒与固定横向通量")
    verify(abs(flux(2 * x, 2 * x, z, 1) / f[0] - 8) < 1e-13,
           "方盒短边因子的三次增长")
    def energy(a, ell):
        return 2 * asinh(sin(pi * a / ell)) / a
    for ell in (4, 32, 256):
        errs = [abs(ell * energy(a, ell) - 2 * pi) for a in (0.25, 0.125, 0.0625)]
        verify(errs[0] > errs[1] > errs[2] > 0, "先细化再放大")
    verify(4 * energy(1 / 64, 256) < 0.1 and
           abs(256 * energy(1 / 64, 256) - 2 * pi) < 1e-6, "固定横向与同比放大")
    # 单根激发与真空，严格凸而热秩有界。
    roots = [Q(1), Q(1, 2)]
    k1, k2, k3 = (sum(a ** j for a in roots) for j in (1, 2, 3))
    verify(k1 * k3 > k2 ** 2 and k1 ** 2 / k2 < 2, "有界热秩")
    print("controls  compact ratios", [round(r, 9) for r in ratios],
          "Maxwell square flux", round(check, 9))


def test_conditional_weights():
    # 四状态正转移，8 步为整圆。四分之一圆的确定号对两端交换不变。
    states = range(4)
    w = [[Q(4 * (i == j) + 1, 8) for j in states] for i in states]
    w2 = multiply(w, w)
    w4 = multiply(w2, w2)
    weight = [[Q(4 * (i == j) - 1, 12) for j in states] for i in states]
    # weight 是非常数空间投影除以三，与 w 对易。
    tags = [[(min(i, j) + 2 * max(i, j)) % 4 for j in states] for i in states]
    kernels = [[[w2[i][j] * int(tags[i][j] == a) for j in states] for i in states]
               for a in states]
    squares = [multiply(l, l) for l in kernels]
    omega = [trace_product(weight, mat) for mat in squares]
    verify(min(omega) >= 0 and sum(omega) <= 1, "SE48 非负号权")
    for mask in range(16):
        which = [i for i in states if (mask >> i) & 1]
        v = len(which)
        px = [[sum(squares[a][i][j] for a in which) for j in states] for i in states]
        tr = sum(px[i][i] for i in states)
        verify(tr == sum(w2[i][j] ** 2 for i in states for j in states
                         if tags[i][j] in which), "SE49 半圆迹")
        boundary = Q(min(v, 3), 3) + Q(1, 3) * max(0, tr - v)
        verify(sum(omega[a] for a in which) <= boundary, "SE49 权重上端")
    # 精确核查半圆端点和号条件。可见 Y 是第 3 步，A 用第 0、2 步。
    g = [Q(-1), Q(1), Q(-1, 2), Q(1, 3)]
    delta = [[Q(0) for _ in states] for _ in states]
    upper = Q(0)
    for label in states:
        layers = [multiply(multiply(kernels[label], w),
                           [[w[j][k] * int(j == u) for k in states] for j in states])
                  for u in states]
        true = [scalar(a, w4) for a in layers]
        cond = [x / sum(true) for x in true]
        for i, j in product(states, repeat=2):
            point = [a[i][j] for a in layers]
            base = sum(point)
            if base:
                err = [p - base * c for p, c in zip(point, cond)]
                delta[i][j] += sum(x * e for x, e in zip(g, err))
                upper += w4[i][j] * sum(abs(e) for e in err) ** 2 / base
    verify(0 < scalar(delta, delta) <= upper, "SE53 端点平均")
    # 未归一半圆错号事件的核支配任意有界符号。
    mismatch = [[sum(multiply(kernels[a], kernels[b])[i][j]
                     for a, b in product(states, repeat=2) if a != b)
                 for j in states] for i in states]
    verify(0 < scalar(mismatch, mismatch) <= scalar(mismatch, w4), "SE49 反射错号")
    print("SE48-53  endpoint comparison", round(float(scalar(delta, delta)), 9),
          "<=", round(float(upper), 9))


def test_capped_prior():
    # 用循环双随机矩阵制造一份真根降序表所控制的号权。
    rng = Random(5455)
    for length in (100, 251):
        b = [Q(2 * (length - j), length * (length + 1)) for j in range(length)]
        n = next(j for j in range(1, length + 1) if sum(b[:j]) >= Q(3, 5))
        weights = [(x + 2 * y) / 3 for x, y in zip(b, b[1:] + b[:1])]
        cap = Q(6, 5 * n)
        pi0 = [min(w, cap) for w in weights]
        verify(sum(pi0) >= Q(2, 5), "SE54 截权")
        for k in (2, 3, 7):
            for _ in range(16):
                hit = [Q(rng.randrange(31), 30) for _ in weights]
                heavy = set(rng.sample(range(length), 3))
                left = sum(w * p ** k for j, (w, p) in enumerate(zip(weights, hit))
                           if j not in heavy)
                remaining = 1 - sum(b[:n - 1 + len(heavy)])
                verify(remaining * sorted(hit)[n - 1] ** k <= left, "SE55 逐号截断")
                avg = sum(w * p for w, p in zip(pi0, hit)) / sum(pi0)
                verify(sum(pi0) * avg ** k <= left + len(heavy) * cap, "SE55 先验 Jensen")
    print("SE54/55  capped priors and rank thresholds verified")


def test_repeated_lists():
    # 真号固定后枚举整份名单，允许误报相关和一只共同填入号。
    rows = [{0, 1, 2}, {0, 1, 3}, {0, 2, 4}, {0, 3, 4}]
    heavy = {0}
    prior = [Q(i, 15) for i in range(1, 6)]
    for k in (2, 3, 4):
        misses = []
        intersections = []
        for j in range(len(prior)):
            raw = [1 + (j in row) * (i + 1) for i, row in enumerate(rows)]
            p = [Q(a, sum(raw)) for a in raw]
            miss = sum((q for q, row in zip(p, rows) if j not in row), Q(0))
            probability = Q(0)
            for sample in product(range(len(rows)), repeat=k):
                if set.intersection(*(rows[i] for i in sample)) <= heavy:
                    term = Q(1)
                    for i in sample:
                        term *= p[i]
                    probability += term
            if j not in heavy:
                verify(probability <= 1 - (1 - miss) ** k <= k * miss, "SE60 交集")
            misses.append(miss)
            intersections.append(probability)
        for count in (1, 2, 4, 8):
            true = sum(p * a ** count for p, a in zip(prior, intersections))
            bound = sum(prior[j] for j in heavy) + k ** count * sum(
                p * a ** count for p, a in zip(prior, misses))
            verify(true <= bound, "SE60 固定次数的条件漏报矩")
    print("SE60  repeated conditional lists through 8 blocks")


def test_ising():
    """2s x 3 x 3 周期 Ising 的精确整数转移。平移与整体反号只用于减少重复行。"""
    s = 6
    states = range(512)
    maps = []
    for a, b in product(range(3), repeat=2):
        maps.append([3 * ((j // 3 + a) % 3) + (j % 3 + b) % 3 for j in range(9)])

    def shift(u, mapping):
        return sum(((u >> i) & 1) << j for i, j in enumerate(mapping))

    rep = [min(v for mapping in maps for v in
               (shift(u, mapping), shift(u, mapping) ^ 511)) for u in states]
    counts = Counter(rep)
    bonds = [18 - (u ^ shift(u, maps[1])).bit_count() -
             (u ^ shift(u, maps[3])).bit_count() for u in states]
    for a, b in ((5, 4), (2, 1)):
        # beta=log(a/b)。空间边各付一半，时间边按 2x2 矩阵的九次张量积计算。
        d = [a ** j * b ** (18 - j) for j in bonds]
        same, opposite = a * a, b * b

        def transfer(v):
            y = [p * t for p, t in zip(v, d)]
            for j in range(9):
                step = 1 << j
                for start in range(0, 512, 2 * step):
                    for i in range(start, start + step):
                        p, t = y[i], y[i + step]
                        y[i] = same * p + opposite * t
                        y[i + step] = opposite * p + same * t
            return [p * t for p, t in zip(y, d)]

        rows = {}
        for u in counts:
            v = [int(i == u) for i in states]
            for _ in range(s):
                v = transfer(v)
            rows[u] = v
        square = {u: sum(x * x for x in row) for u, row in rows.items()}
        z = sum(counts[u] * val for u, val in square.items())
        pi0 = [square[rep[i]] / z for i in states]
        # 只在最后的亲和度和显示值中转浮点。
        alpha = sum(counts[u] * sqrt(pi0[u]) *
                    sum(sqrt(v * v / z) * sqrt(pi0[j]) for j, v in enumerate(row))
                    for u, row in rows.items())
        vec = [1] * 512
        for _ in range(16):
            vec = transfer(vec)
        bound = max(Q(x, y) for x, y in zip(transfer(vec), vec))
        rank_lower = float(z / bound ** (2 * s))
        verify(0 < alpha < 1 and rank_lower > alpha ** (-2 / 3),
               "C39 两个固定有限正逆温")
        print("C39  12x3x3 beta=log(%s/%s)" % (a, b),
              "affinity", round(alpha, 8), "K(1) >=", round(rank_lower, 8))


if __name__ == "__main__":
    test_wilson_transfer()
    test_sheared_lattice()
    test_open_orders()
    test_interpolation()
    test_rank_and_acceptance()
    test_candidate_lists()
    test_reflected_batches()
    test_empirical_moments()
    test_conditional_weights()
    test_capped_prior()
    test_repeated_lists()
    test_controls()
    test_ising()
    print("SE167 OK")
