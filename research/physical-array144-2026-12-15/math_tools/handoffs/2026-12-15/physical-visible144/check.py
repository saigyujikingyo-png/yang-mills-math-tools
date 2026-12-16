"""V3–20 的有限复算。只用标准库，输入确定，不读写生产数据。"""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, exp, log, sqrt


def close(x, y, tol=1e-9):
    assert abs(x - y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def le(x, y):
    assert x <= y + 1e-9 * (1 + abs(x) + abs(y)), (x, y)


def check_votes():
    """先逐行，多数错误只给投票前的条件行升幂。"""
    for a, b, r in [(F(2, 5), F(7, 20), 3), (F(3, 10), F(1, 4), 4),
                    (F(1, 5), F(19, 100), 6), (F(1, 10), F(19, 200), 11)]:
        assert 0 < b < a < F(1, 2)
        assert a + (r - 1) * b > 1
        assert max(1 - a + b, a) < 1
    for t in range(1, 500):
        a = F(t, 1000)
        b = a / 2
        r = 2 + (1 - a) // b
        second = F(1, 2)
        assert a + (r - 1) * b > 1
        assert 1 - a + second > 1
        assert min(a - b, 1 - a - second) > 0
        assert max(1 - a + b, a + second) < 1
        # c0 在层数和原分母以前固定，第一轮每个子盒都能放进短带。
        m = 2 * r - 1
        c0 = (2 ** 15 * m).bit_length()
        assert F(32, 2 ** c0) < F(1, 512 * (m - 1))
    total = 0
    # 字母 0 永远不作为真赢家，其余字母允许另删。
    for r in range(2, 6):
        m = 2 * r - 1
        for i in range(11):
            for j in range(11 - i):
                v = [F(10 - i - j, 10), F(i, 10), F(j, 10)]
                pm = {}
                for u in range(m + 1):
                    for w in range(m + 1 - u):
                        hits = (m - u - w, u, w)
                        mass = F(comb(m, u) * comb(m - u, w))
                        for p, k in zip(v, hits):
                            mass *= p ** k
                        pm[hits] = mass
                assert sum(pm.values()) == 1
                for keep in [(), (1,), (2,), (1, 2)]:
                    goal = next((b for b in keep if v[b] > F(1, 2)), 0)
                    err = sum(q for hits, q in pm.items()
                              if next((b for b in keep if hits[b] >= r), 0) != goal)
                    delta = [min(v[b], 1 - v[b]) for b in keep]
                    cost = sum(v[b] * (1 - v[b]) for b in keep)
                    bound = comb(m, r) * sum(x ** r for x in delta)
                    assert err <= bound <= 2 * comb(m, r) * max(delta, default=0) ** (r - 1) * cost
                    total += 1
    # 三票和五票的直接幂次检验。此处没有声称三票不可能。
    e3, e5 = [], []
    for n in (10, 100, 1000):
        x, p = n ** 5, F(1, n ** 2)
        e3.append(x * (3 * p ** 2 - 2 * p ** 3))
        e5.append(x * (10 * p ** 3 - 15 * p ** 4 + 6 * p ** 5))
    assert e3[0] < e3[1] < e3[2] and e5[0] > e5[1] > e5[2]
    return total


def check_variation():
    """表的逐列最大值与整段整数改号。"""
    cols = 31
    times = 17
    peak = [F(0)] * cols
    fee = F(0)
    rank_fee = 0
    changed = set()
    ref = [2 + (i % 5) for i in range(cols)]
    for a in range(4):
        prior = None
        last_rank = ref
        for j in range(times):
            d = [F((a + j + b) % 4, 10 ** 6) + F(int((b + a) % cols == j), 3000)
                 for b in range(cols)]
            obs = [v + F(int((b + a + j) % cols == 3), 10 ** 5)
                   for b, v in enumerate(d)]
            if prior is None:
                fee += sum(obs)
            else:
                fee += sum(abs(x - y) for x, y in zip(obs, prior))
            prior = obs
            fee += sum(abs(x - y) for x, y in zip(d, obs))
            peak = list(map(max, peak, d))
            rank = [q + int((b + 2 * a + j) % cols == 1) for b, q in enumerate(ref)]
            rank_fee += sum(abs(x - y) for x, y in zip(rank, last_rank))
            changed.update(b for b, q in enumerate(rank) if q != ref[b])
            last_rank = rank
    assert sum(peak) <= fee
    t = F(1, 10000)
    assert t * sum(x > t for x in peak) <= fee
    assert len(changed) <= rank_fee
    return len(changed), rank_fee


def check_matching():
    """V18a–c。整表修配的成本和四向共同编号直径，包括空行。"""
    def tv(row, other):
        if row is None or other is None:
            return int(row != other)
        return sum(abs(x - y) for x, y in zip(row, other)) / 2

    def classify(row):
        if row is None:
            return 0
        return next((b for b in (1, 2) if row[b] > F(1, 2)), 0)

    def make(j, axis):
        x = F(1 + j + 2 * axis, 2000)
        y = F(1 + axis, 100)
        rows = [(x, 1 - x - y, y), (y, 1 - x - y, x),
                (x, y, 1 - x - y), (1 - x - y, x, y),
                None if (j + axis) % 3 else (1 - 2 * x, x, x)]
        order = [(j + axis + 2 * i) % 5 for i in range(5)]
        return [rows[i] for i in order]

    def align(a, b, perm):
        # 保留原先同组的边，仅改动异组配对。
        bill = sum(tv(u, b[i]) for u, i in zip(a, perm))
        bad = [k for k, i in enumerate(perm) if classify(a[k]) != classify(b[i])]
        assert F(9, 10) * len(bad) <= bill
        repaired = list(perm)
        for label in (0, 1, 2):
            left = [k for k in bad if classify(a[k]) == label]
            right = [perm[k] for k in bad if classify(b[perm[k]]) == label]
            assert len(left) == len(right)
            for u, v in zip(left, right):
                repaired[u] = v
        assert sorted(repaired) == list(range(len(a)))
        result = [b[i] for i in repaired]
        assert list(map(classify, a)) == list(map(classify, result))
        cost = sum(tv(u, v) for u, v in zip(a, result))
        assert cost <= bill + len(bad)
        return bill, cost, result

    tables = {(0, 0): make(0, 0)}
    total = 0
    tests = 0
    for j, axis in product(range(5), range(4)):
        if j == axis == 0:
            continue
        parent = (j - 1, 0) if axis == 0 else (j, 0)
        a, b = tables[parent], make(j, axis)
        candidates = [align(a, b, p) for p in permutations(range(5))]
        tests += len(candidates)
        _, cost, rows = min(candidates, key=lambda t: t[0])
        tables[j, axis] = rows
        total += cost
    diam = [max(tv(i, j) for i, j in product(col, repeat=2))
            for col in zip(*tables.values())]
    assert sum(diam) <= total
    for eps in [F(1, 100), F(1, 20), F(1, 2)]:
        bad_groups = {classify(tables[0, 0][i]) for i, d in enumerate(diam) if d > eps}
        assert len(bad_groups) * eps <= total
    return tests, len(tables)


def diag(v):
    return [[x if i == j else 0 for j in range(len(v))] for i, x in enumerate(v)]


def trans(a):
    return [list(x) for x in zip(*a)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(a, b):
    return [[dot(x, y) for y in trans(b)] for x in a]


def sub(a, b):
    return [[x - y for x, y in zip(u, v)] for u, v in zip(a, b)]


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def hs2(a):
    return sum(dot(x, x) for x in a)


def check_bridge():
    """V9–11。三点正对称核，非零补弧，枚举整条带。"""
    total = 0
    for n in (4, 7, 12):
        step = [[F(n if i == j else 1, n + 2) for j in range(3)] for i in range(3)]
        powers = [diag([1] * 3)]
        for _ in range(12):
            powers.append(mul(step, powers[-1]))
        z = tr(powers[12])
        for s in (1, 2, 3):
            k = powers[12 - 2 * s]
            g2 = k[0][0]
            q = [[[F(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
            p = [[[F(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
            for path in product(range(3), repeat=2 * s + 1):
                x, mid, y = path[0], path[s], path[-1]
                wt = F(1) / z
                for i, j in zip(path, path[1:]):
                    wt *= step[i][j]
                # 读两端的位置号。按路径计算，包括所有中间跳。
                assert k[x][y] <= g2
                p[mid][x][y] += wt * k[x][y]
                q[mid][x][y] += wt * g2
                total += 1
            np = sum(sum(map(sum, t)) for t in p)
            nq = sum(sum(map(sum, t)) for t in q)
            assert np == 1 <= nq == tr(k) / z
            wrong_mode, wrong_q, wrong_p = F(0), F(0), F(0)
            for pp, qq in zip(p, q):
                # 原环给中片后仍有条件依赖。替换补弧以后才独立。
                assert pp[0][0] * pp[1][1] > pp[0][1] * pp[1][0]
                mass = sum(map(sum, qq))
                mode = max(range(3), key=lambda i: sum(trans(qq)[i]))
                for i, j in product(range(3), repeat=2):
                    assert qq[i][j] * mass == sum(qq[i]) * sum(trans(qq)[j])
                    wrong_mode += (mode != j) * pp[i][j]
                    wrong_p += (i != j) * pp[i][j]
                    wrong_q += (i != j) * qq[i][j]
            assert wrong_mode <= wrong_q <= wrong_p + nq - 1
    return total


def block(a, indices):
    return [[a[i][j] for j in indices] for i in indices]


def eig_sym(a):
    """小实对称矩阵的 Jacobi 消元。"""
    a = [list(map(float, row)) for row in a]
    n = len(a)
    if n <= 1:
        return [tr(a)] if n else []
    for _ in range(200):
        i, j = max(((i, j) for i in range(n) for j in range(i)),
                   key=lambda ij: abs(a[ij[0]][ij[1]]))
        if abs(a[i][j]) < 1e-14:
            return [a[i][i] for i in range(n)]
        z = (a[j][j] - a[i][i]) / (2 * a[i][j])
        t = (1 if z >= 0 else -1) / (abs(z) + sqrt(1 + z * z))
        c, s = 1 / sqrt(1 + t * t), t / sqrt(1 + t * t)
        a[i][i], a[j][j] = a[i][i] - t * a[i][j], a[j][j] + t * a[i][j]
        a[i][j] = a[j][i] = 0.0
        for k in range(n):
            if k == i or k == j:
                continue
            x, y = a[k][i], a[k][j]
            a[k][i] = a[i][k] = c * x - s * y
            a[k][j] = a[j][k] = s * x + c * y
    raise AssertionError("Jacobi 未收敛")


def check_physical():
    """V12–20。两种正半群，所有非恒定二元片划分。"""
    h = [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]
    h = [[v / 2 for v in row] for row in h]

    def mat(values):
        return mul(mul(h, diag(values)), trans(h))

    count = 0
    for top, k, l in [(0.08, 0.05, 1.3), (0.31, 0.8, 0.75), (0.0, 0.05, 0.1)]:
        # 两枚可独立翻转的位，另乘共同标量。各正时刻核逐点严格正。
        lam = [top, top - k, top - l, top - k - l]
        keep = [int(x >= -1) for x in lam]
        pmat = mat(keep)
        lam_p = mat([x * d for x, d in zip(lam, keep)])

        def heat(t, derivatives=0):
            return mat([exp(t * x) * x ** derivatives for x in lam])

        ts = [i / 8 for i in range(1, 33)]
        bound = [sum((exp(t*x)-d)**2 for t in (ts[0], ts[-1]))
                 for x, d in zip(lam, keep)]
        # The translation flip may eliminate a direction with positive exponent.
        zero_momentum = [keep[0], 0, keep[2], 0]
        if top == .08:
            close(lam[1], .03)
            assert exp(2*ts[-1]*lam[1]) > exp(2*ts[0]*lam[1]) + .26
        for t in ts:
            for x, d in zip(lam, zero_momentum):
                le((exp(t*x)-d)**2, sum((exp(u*x)-d)**2 for u in (ts[0],ts[-1])))
        w = heat(1)
        assert min(map(min, w)) > 0
        full, z = heat(2), tr(heat(2))
        for mask in range(1, 15):
            bits = [(mask >> i) & 1 for i in range(4)]
            groups = [[i for i in range(4) if bits[i] == b] for b in (0, 1)]
            flip = sum(w[i][j] ** 2 for i, j in product(range(4), repeat=2)
                       if bits[i] != bits[j])
            leakage = sum(pmat[i][j] ** 2 for i, j in product(range(4), repeat=2)
                          if bits[i] != bits[j])
            le(leakage, 2 * flip + 2 * hs2(sub(w, pmat)))
            costs = []
            for group in groups:
                a = block(pmat, group)
                vals = eig_sym(a)
                costs.append(tr(a) - tr(mul(a, a)))
                le(sum(min(u, 1 - u) for u in vals), 2 * costs[-1])
                rank = sum(u > 0.5 for u in vals)
                qerr = sum(min(u ** 2, (1 - u) ** 2) for u in vals)
                upper = tr(block(mat(bound), group))
                max_change = 0
                for t in ts:
                    cb = block(heat(t), group)
                    le(hs2(sub(cb, a)), upper)
                    roots = eig_sym(cb)
                    n = sum(u > 0.5 for u in roots)
                    max_change = max(max_change, abs(n - rank))
                    le(sum(min(u ** 2, (1 - u) ** 2) for u in roots), 2 * (upper + qerr))
                    bulk = sum(u - 1 for u in roots if u > 0.5)
                    tail = sum(u for u in roots if u <= 0.5)
                    close(bulk + tail, tr(cb) - n)
                    le(abs(tr(cb) - tr(a) - t * tr(block(lam_p, group))),
                       sum(abs(exp(t * x) - d - t * x * d) for x, d in zip(lam, keep)))
                le(max_change, 8 * (upper + qerr))
            close(sum(costs), leakage)

            # 中间一份插入，符号可以逐组改变。V13 的右边沿真实环取。
            for signs in product((-1, 1), repeat=2):
                mz = diag([signs[b] for b in bits])
                hz = mul(mul(heat(0.5), mz), heat(0.5))
                err = sum(heat(0.5)[i][j] * heat(1.5)[j][i]
                          for i, j in product(range(4), repeat=2) if bits[i] != bits[j])
                le(hs2(sub(hz, mul(mz, w))), 4 * err)
                derivative = tr(mul(hz, heat(1, 1)))
                close(derivative, tr(mul(mz, heat(2, 1))))
                slope = tr(mul(hz, sub(heat(2), w)))
                d2 = exp(top) * sum(x ** 2 * max(exp(x), exp(2 * x)) for x in lam)
                le(abs(derivative - slope), d2 / 2)

            # 真对径片核及特征值。四个单片原子都等重。
            c = [[w[i][j] ** 2 / full[i][i] for j in range(4)] for i in range(4)]
            for row in c:
                close(sum(row), 1)
            assert min(eig_sym(c)) >= -1e-10
            c2 = mul(c, c)
            costs = [flip / z] * 2
            for z0, z1 in product(range(-2, 3), repeat=2):
                f = [[z0, z1][b] for b in bits]
                err = (dot(f, f) - dot(f, [dot(row, f) for row in c2])) / 4
                le(err, 2 * dot([z0 ** 2, z1 ** 2], costs))
            for eta in (0.01, 0.05, 0.2, 0.6):
                widths = [2 * v / (len(g) / 4) for v, g in zip(costs, groups)]
                rank = sum(u >= 1 - eta - 1e-12 for u in eig_sym(c2))
                le(2 - sum(widths) / eta, rank)
                assert sum(x <= eta for x in widths) <= rank
            count += 1
    return count


def check_entropy():
    """按质量截取字母表，V18–20 的方向。"""
    count = 0
    for m in (7, 17, 29):
        weights = [1 + i * i for i in range(m)]
        p = [w / sum(weights) for w in weights]
        entropy = -sum(x * log(x) for x in p)
        loss = log(m) - entropy
        for n in range(1, m):
            for subset in (p[:n], p[-n:]):
                v = sum(subset)
                h2 = -v * log(v) - (1 - v) * log(1 - v)
                le(log(m) - (loss + h2) / v, log(n))
                le(entropy, h2 + v * log(n) + (1 - v) * log(m - n))
                count += 1
    return count


def check_line():
    """V22。取一维最坏方向，检查任意相位的近点和对数平均。"""
    n = 0
    for m in (4, 8, 16, 32, 64, 128, 256):
        gap = 1 / (4 * (m - 1))
        for r in range(-10, 27):
            shift = r * gap / 16
            close_pairs, bill = 0, 0
            # 差 h 出现 m-|h| 次。
            for h in range(1 - m, m):
                b = abs(h * gap + shift)
                mult = m - abs(h)
                if b < 1 / (32 * m):
                    close_pairs += mult
                else:
                    bill += mult * max(0, log(1 / b))
            assert close_pairs <= m and bill <= 4 * m * m
            n += 1
    return n


def check_powers():
    """V21–25 的权重、符号以及正交展开。向量组允许少于谱维数。"""
    def entropy(p):
        return -sum(x * log(x) for x in p if x > 0)

    basis = [[F(1, 2), F(1, 2), F(1, 2), F(1, 2)],
             [F(1, 2), F(1, 2), F(-1, 2), F(-1, 2)],
             [F(1, 2), F(-1, 2), F(1, 2), F(-1, 2)],
             [F(1, 2), F(-1, 2), F(-1, 2), F(1, 2)]]
    assert mul(basis, trans(basis)) == diag([1] * 4)
    for x, y in product(range(17), repeat=2):
        a, b = [F(x, 16), F(16 - x, 16), 0, 0], [0, 0, F(y, 16), F(16 - y, 16)]
        l1 = sum(abs(dot(z, a) ** 2 - dot(z, b) ** 2) for z in basis)
        le(float(l1), 2 * sqrt(dot(a, a) + dot(b, b)))
    n = 0
    for spectrum in ([1, 0.94, 0.59, 0.1], [1, 1, 0.51, 0.5],
                     [1, 0.3, 0.23, 0.2], [1, 0, 0, 0]):
        for order in permutations(range(4)):
            # 两个正交二维旋转，谱测度各不同。
            rows = [[0.6, 0.8, 0, 0], [0.8, -0.6, 0, 0],
                    [0, 0, 0.8, -0.6], [0, 0, 0.6, 0.8]]
            p0 = [0.65, 0.25, 0.09, 0.01]
            p1 = [sum(q * u ** 2 for u, q in zip(row, p0)) for row in rows]
            le(entropy(p0), entropy(p1))
            for size in (1, 2, 3, 4):
                probs = [x / sum(p1[:size]) for x in p1[:size]]
                spec_weights = [[row[j] ** 2 for j in order] for row in rows[:size]]
                defects = [1 - dot(v, spectrum) for v in spec_weights]
                for p in (1, 2, 7, 17, 100):
                    score = entropy(probs) - 2 * p * dot(probs, defects)
                    moment = sum(exp(-2 * p * x) for x in defects)
                    le(exp(score), moment)
                    upper = sum(dot(v, [x ** p for x in spectrum]) for v in spec_weights)
                    le(moment, upper + size * exp(-p))
                    le(upper, sum(x ** p for x in spectrum[:size]))
                    n += 1
    return n


if __name__ == "__main__":
    print("逐行投票表", check_votes())
    print("改动字母数与整数总变差", check_variation())
    print("跨组修配与共同表数", check_matching())
    print("真短带路径", check_bridge())
    print("片划分及每组 32 个正时刻", check_physical())
    print("熵截取", check_entropy())
    print("点列相位", check_line())
    print("谱幂与熵", check_powers())
    print("V3–25 的有限检查通过")
