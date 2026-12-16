"""BC 的有限代数与几何核查。仅用标准库，不读外部数据，不写文件。"""
from fractions import Fraction
from itertools import product
from math import log
from random import Random


def finite_circle():
    # 六张原片构成正谱传递圆，四个报告有独立噪声，给第 5 片作固定端。
    roots = list(product((0, 1), repeat=10))
    weights = []
    kernel = ((7, 1), (1, 5))
    for x in roots:
        w = 1
        for i in range(6):
            w *= kernel[x[i]][x[(i + 1) % 6]]
        for i in range(1, 5):
            w *= 6 if x[i] == x[i + 5] else 1
        weights.append(w)
    mass = sum(weights)

    def project(f, keys):
        groups = {}
        addresses = []
        for x, w, value in zip(roots, weights, f):
            key = tuple(x[j] for j in keys)
            addresses.append(key)
            num, den = groups.get(key, (0, 0))
            groups[key] = num + w * value, den + w
        mean = {key: Fraction(num, den) for key, (num, den) in groups.items()}
        return [mean[key] for key in addresses]

    def sub(f, g):
        return [x - y for x, y in zip(f, g)]

    def inner(f, g):
        return sum(w * x * y for w, x, y in zip(weights, f, g)) / mass

    def norm(f):
        return inner(f, f)

    a = [x[0] for x in roots]
    outer = {i: list(range(i, 6)) + list(range(i + 5, 10)) for i in range(1, 6)}
    y = {i: project(a, keys) for i, keys in outer.items()}
    g, orth = [], []
    for i in range(1, 5):
        wall = project(a, [5, i + 5])
        plus = project(a, [i + 5] + outer[i + 1])
        assert plus == project(a, [5, i + 1, i + 5])
        assert project(plus, outer[i + 1]) == y[i + 1]
        gain = norm(sub(plus, wall))
        assert gain == norm(plus) - norm(wall) and (gain > 0) == (i < 4)
        defect = sub(plus, y[i])
        assert norm(defect) <= norm(y[i]) - norm(y[i + 1])
        for old in orth:
            assert inner(old, defect) == 0
        g.append(wall)
        orth.append(defect)
    f = [sum(row) / 4 for row in zip(*g)]
    safe = [(x + y) / 2 for x, y in zip(g[1], g[3])]
    assert safe == project(safe, [5, 7, 9])
    joint = norm(sub(f, project(f, [5, 7, 9])))
    separate = sum(norm(sub(f, project(f, [j for j in range(5, 10) if j != k])))
                   for k in (6, 8))
    assert 0 < joint <= norm(sub(f, safe))
    assert joint != separate
    print("BC7–11", len(roots), "原子，联合撤项", float(joint),
          "逐项之和", float(separate), "有理数核对")


def rare_rows():
    # 一行在中点密度很小，曲率仍有常数阶。两行以 16n^3 统一作分母。
    n = 1 << 18
    denom = 16 * n ** 3
    centre = n // 2
    size, spacing = 54_000, 26_000
    assert size ** 8 <= n ** 7 and spacing ** 16 >= n ** 13

    def row(t):
        return 1 + (t - centre) ** 2 * (2 * n + t)

    def second(t):
        return 4 * n + 6 * t - 4 * centre

    assert row(centre) == 1 and n * n * second(centre) * 4 > denom
    chosen = [t for t in range(n) if row(t) * 512 < denom]
    assert 0 < len(chosen) < n
    exceptional, sampled = 0, 0
    for start in range(centre - 3 * size - size // 2, n, size):
        points = [t for t in chosen if start <= t < start + size]
        picked = []
        for t in points:
            if not picked or t >= picked[-1] + spacing:
                picked.append(t)
        if len(picked) < 3:
            assert len(points) <= 4 * spacing
            exceptional += len(points)
        else:
            sampled += 1
    # 用恰含端点的三个分离小点另验二阶差商与中值。
    assert sampled > 0 and exceptional > 0
    x, y, z = centre - spacing, centre, centre + spacing
    assert {x, y, z} <= set(chosen)
    dd = (Fraction(row(z) - row(y), z - y)
          - Fraction(row(y) - row(x), y - x)) / (z - x)
    assert 2 * dd == second(centre)
    trials = 0
    for t in range(n // 4, 3 * n // 4, 43):
        for shift in (1, 3, 41, 257, 4096):
            assert 0 < row(t - shift) < denom and 0 < row(t + shift) < denom
            assert row(t + shift) + row(t - shift) == 2 * row(t) + shift ** 2 * second(t)
            trials += 1
    print("BC12–14", trials, "次对称移位，极小行点", len(chosen),
          "分段例外计数", exceptional, "有三点的半开段", sampled)


def irregular_runs():
    # 双态转移的非平凡特征值为 3/4，周期整步的自旋协方差有共同分母。
    checked = 0
    for n in range(4, 12):
        den = 4 ** n + 3 ** n
        cov = [3 ** r * 4 ** (n - r) + 3 ** (n - r) * 4 ** r for r in range(n)]
        diff = [2 * cov[r] - cov[r - 1] - cov[(r + 1) % n] for r in range(n)]
        assert sum(diff) == 0 and max(diff[1:]) < 0
        for bits in range(1, (1 << n) - 1):
            bad = {i for i in range(n) if bits & (1 << i)}
            counts = [0] * n
            imbalance = [0] * n
            for t in bad:
                v = t
                imbalance[t] += 1
                while v in bad:
                    counts[v] += 1
                    v = (v - 1) % n
                imbalance[v] -= 1
            cubes = sum(counts[v] ** 3 for v in bad if (v - 1) % n not in bad)
            assert sum(x * x for x in counts) <= cubes
            assert [counts[j] - counts[(j + 1) % n] for j in range(n)] == imbalance

            def form(kernel, xs):
                return sum(a * b * kernel[(i - j) % n]
                           for i, a in enumerate(xs) if a
                           for j, b in enumerate(xs) if b)

            actual = form(cov, imbalance)
            assert actual == form(diff, counts) and 0 <= actual <= 2 * diff[0] * cubes
            assert diff[0] <= den
            checked += 1
    print("BC3、16、18–21", checked, "张不等距圆周掩码，整步能量与立方和")


def irregular_mesh():
    rng = Random(15621)
    count = 0
    for n in (31, 167, 353, 541):
        for pitch in (1, 3, 11, 29, 65):
            for _ in range(20):
                initial = {0, n} | {i for i in range(n) if rng.randrange(3) == 0}
                final = {0, n} | {i for i in initial if rng.randrange(3) == 0}
                left = right = 0
                crossings = [0] * ((n + pitch - 1) // pitch)
                for t in range(n):
                    if t in initial:
                        left = t
                    if t in final:
                        right = t
                    assert right <= left
                    if left != right:
                        for j in range(right // pitch, (left - 1) // pitch + 1):
                            crossings[j] += 1
                order = sorted(final)
                bound = 0
                for x, y in zip(order, order[1:]):
                    if any(x < i < y for i in initial):
                        bound += (y - x) * (y - x + pitch) ** 2
                assert pitch * sum(c * c for c in crossings) <= 16 * bound
                count += 1
    print("BC18、21a", count, "组稠疏与非等距截面的两次取整")


def patches():
    count = 0
    for h in (1, 2, 5, 17):
        # D 为一，长度以四分之一 D 作整数。核查竖面两侧的高度整个区间。
        def height(distance):
            return min(16 * h, max(0, (44 * 4 * h - distance) // 10))

        assert height(4 * 4 * h) == 16 * h
        for delta in range(-12 * h, 108 * h + 1):
            active = delta <= 44 * h
            low = 16 * h if active else 0
            # 每根近柱均已到达平台或均为零，开关可造成竖面。
            assert 4 * low - delta >= 8 * h + 1 or delta - 4 * (low + 8 * h) >= 8 * h + 1
            count += 1
        # 近柱横向直径上界 5h + D/2，给时间窗也留 D/2 的余量。
        for x in range(44 * 4 * h + 1):
            jump = height(x) - height(x + 20 * h + 2)
            assert 4 * jump + 16 * h + 2 < 32 * h
            count += 1
    print("BC22–24", count, "组补片高度、开关与角点余量")


def color_classes():
    a = 512
    p = a ** 4
    co = (-(a + 1), -(a * a + 1), -(a ** 3 + 1), 1)
    inv = [pow(c, -1, p) for c in co]
    assert p == 1 << 36 and 400 < a
    # 对首位及逐次除去 a 后各位，短向量模 a 为零只能取零。
    assert [q for q in range(-400, 401) if q % a == 0] == [0]
    assert 10000 + 99 * (p + 198) + 100 * 99 ** 4 < 100 * p
    rng = Random(156)

    def color(v):
        return sum(c * x for c, x in zip(co, v)) % p

    for i in range(4096):
        missing = i % 4
        s = rng.randrange(p)
        v = [rng.randrange(p) for _ in range(4)]
        v[missing] = (v[missing] + inv[missing] * (s - color(v))) % p
        assert color(v) == s
        shift = [rng.randrange(p) for _ in range(4)]
        moved = [(x + y) % p for x, y in zip(v, shift)]
        assert color(moved) == (s + color(shift)) % p
        moved[-1] = (moved[-1] - color(moved)) % p
        assert color(moved) == 0
    print("BC25–27", 4096, "次三维投影补点与整批平移，模数", p)


def two_colors():
    # D = 1。只用整数计算投影补点、对径避让、接缝外领间隔。
    rng = Random(15627)
    count = 0
    for w in (128, 129, 255, 256, 1024):
        u, step = (1 << 17) * w, w // 128
        n = 16 * u

        def distance(x, period):
            return min(x % period, (-x) % period)

        def phi(v):
            return sum(w * distance(x, n) // (4 * u) for x in v)

        assert all(phi([4 * u * k // w, 0, 0]) == k for k in range(2 * w + 1))
        assert 4 * (8 * step + 7) * 128 + 12 * w < 128 * w
        assert 2 * (3 * w + 64) < 8 * w
        for j in range(1024):
            v = [rng.randrange(n) for _ in range(3)]
            delta = [rng.randint(-u // 32, u // 32) for _ in range(3)]
            tau, s = rng.randrange(n), rng.randrange(2 * w)
            sign = 1 if j % 2 else -1
            t = (sign * (s + w - tau)) % (2 * w)
            ref = phi(v)
            for corner in product((-1, 1), repeat=3):
                vp = [(x + shift + a) % n for x, shift, a in zip(v, delta, corner)]
                lift = 8 * step if corner[0] > 0 else 0
                r = tau + sign * (t + lift) + ref + corner[1]
                assert abs(ref - phi(vp)) * 128 <= 4 * 128 + 3 * w
                assert 4 * distance(r - phi(vp) - s, 2 * w) > 3 * w
                count += 1
    print("BC27a–c、32", count, "组两色曲面、偏移与棱角")


def recolor():
    rng = Random(15628)
    count = 0
    for period, margin, length, bound in (
            (512 ** 4, 26, 2 * 512 ** 4, 512 ** 4 + 26),
            (2 * 128, 8 * 128, 32 * 128, 11 * 128)):
        for j in range(4096):
            end = length + rng.randrange(length)
            before = (0, end, rng.randrange(end))[j % 3]
            phase = rng.randrange(period)
            first = margin + (phase - margin) % period
            last = end - margin - (end - margin - phase) % period
            after = min(last, max(first, before + (phase - before) % period))
            assert margin <= first <= after <= last <= end - margin
            assert after % period == phase and abs(after - before) <= bound
            count += 1
    print("BC27d", count, "组非周期分段的相位与端部余量")


def changing_reports():
    ratios = []
    for root in (1000, 10_000, 100_000, 1_000_000):
        n, p = root ** 2, Fraction(1, root ** 3)
        m, k = int(log(n)), n // 200
        # 由 U 平移对称，只需枚举一个 U 下 B 的两种取值。
        prediction = (1 - p, p)
        loss = 0
        for j, prob in enumerate(prediction):
            loss += prob * sum((k * (a - (j == i))) ** 2
                               for i, a in enumerate(prediction))
        assert loss == 2 * k ** 2 * p * (1 - p)
        ratios.append(loss / Fraction(k, n * m))
    assert all(x < y for x, y in zip(ratios, ratios[1:]))
    print("BC33", len(ratios), "次同一隐藏位造成的换形损失，归一比值", list(map(float, ratios)))


if __name__ == "__main__":
    finite_circle()
    rare_rows()
    irregular_runs()
    irregular_mesh()
    patches()
    color_classes()
    two_colors()
    recolor()
    changing_reports()
