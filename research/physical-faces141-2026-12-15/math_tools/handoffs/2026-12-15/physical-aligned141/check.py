"""第 141 轮，独立确定性有限算术检查。运行时不写文件。"""

from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, gcd

getcontext().prec = 72
TOL = D("1e-58")


def dec(x):
    x = F(x)
    return D(x.numerator) / D(x.denominator)


@lru_cache(None)
def logq(x):
    return dec(x).ln()


def exact_near(x, y):
    assert abs(x - y) <= TOL * (1 + abs(x) + abs(y)), (x, y)


def entropy(row):
    return -sum((dec(w) * logq(w) for w in row.values() if w), D(0))


def marginal(row, key):
    out = defaultdict(F)
    for a, w in row.items():
        out[key(a)] += w
    return out


def h(row, *keys):
    return entropy(marginal(row, lambda a: tuple(k(a) for k in keys)))


def cond_info(row, u, v, *z):
    return h(row, u, *z) + h(row, v, *z) - h(row, u, v, *z) - h(row, *z)


def two_roots_bound(value, x, y):
    """value <= sqrt(x)+sqrt(y)，全程用有理数。"""
    assert x >= 0 and y >= 0 and value >= 0
    return value**2 <= x + y or (value**2 - x - y) ** 2 <= 4 * x * y


def check_readouts():
    # 两对圆字母。平台的时间字母严格相等，活动的空间字母严格相等。
    # 另一个分支各取两枚独立均匀字母。阈值用 sqrt(n)，计指数比。
    readouts = shifts = 0
    for n in (8, 16, 32, 64):
        for delta in map(F, (0, F(1, 7), F(1, 3), F(1, 2), F(4, 5), 1)):
            p = defaultdict(F)
            for d, c in product((0, 1), repeat=2):
                dc = (delta if d != c else 1 - delta) / 2
                for a, b in product(range(n), repeat=2):
                    w = dc * (int(a == 0) if d else F(1, n)) * (F(1, n) if c else int(b == 0))
                    ratio_t = F(1 + n * (a == 0), 2)
                    ratio_x = F(1 + n * (b == 0), 1 + n * (b == n // 2))
                    high_t = ratio_t**2 > n
                    high_x = ratio_x**2 > n
                    assert high_t == (a == 0) and high_x == (b == 0)
                    p[ratio_t, high_t, high_x] += w
            assert sum(p.values()) == 1
            one = sum(w for (_, t, x), w in p.items() if t == x)
            two = 4 * sum(w * v for (r, _, x), w in p.items()
                          for (q, _, _), v in p.items() if x and r**2 > n * q**2)
            assert abs(one - delta) <= F(1, n)
            assert abs(two - delta) <= F(6, n)
            readouts += 1
    # 非均匀边缘，按圈同时平移不变。既核对两个方向，也核对独立场归一。
    for n in (2, 4, 8, 16):
        labels = list(product((1, 2), range(n)))

        def weight(x, y):
            (a, u), (b, v) = x, y
            return 1 + (a + b)**2 + (a * b + 3) * min((u - v) % n, (v - u) % n)**2

        def tau(x, j):
            return x[0], (x[1] + j) % n

        counts = {(x, y): weight(x, y) for x, y in product(labels, repeat=2)}
        total = sum(counts.values())
        law = {xy: F(w, total) for xy, w in counts.items()}
        row = marginal(law, lambda a: a[0])
        score = {(x, y): p / row[x] / row[y] for (x, y), p in law.items()}
        for x in labels:
            assert sum(row[y] * score[x, y] for y in labels) == 1
        for (x, y), p in law.items():
            for j in range(1, n):
                a, b = tau(x, j), tau(y, j)
                cross = law[x, y] * law[a, b] / law[x, b] / law[a, y]
                assert cross == (p / law[x, tau(y, j)]) * (p / law[x, tau(y, -j)])
                assert cross == score[x, y] * score[a, b] / score[x, b] / score[a, y]
                shifts += 1
    print("AL3–4、13a–b  一份或两份读数", readouts, "双向平移交比", shifts)


def check_envelope():
    rho = F(17, 64)
    assert (1 - rho) / F(9, 8) - rho > F(1, 3)
    assert rho + (1 - rho) * F(4, 7) ** 2 < F(52, 100)
    assert 2 * rho + (1 - rho) / 2 == F(115, 128)
    # e^{-4}<1/16, e<3。用非退化的小参数代替极小的 b0。
    assert 1 + 4 + F(4**2, 2) + F(4**3, 6) > 16
    checked = 0
    for m, b in product((4, 8, 16, 24, 32, 48), (F(1), F(1, 2), F(1, 4))):
        threshold = (b * m / 2).__ceil__()
        r = b / 64
        c = [0] * (m + 1)
        for j in range(threshold, m + 1):
            for k in range(j, m + 1):
                c[k] += comb(m, j) * (-1) ** (k - j) * comb(m - j, k - j)
        assert sum(c) == 1
        total = sum(abs(t) * r**k for k, t in enumerate(c))
        assert total <= F(1, 3 ** (b * m / 4).__ceil__())
        for v in (F(0), r, b / 16, b / 3, b, (1 + b) / 2, F(1), F(9, 8), F(3)):
            value = sum(y * v**k for k, y in enumerate(c))
            direct = sum(comb(m, j) * v**j * (1 - v) ** (m - j) for j in range(threshold, m + 1))
            assert direct == value
            if v <= b / 16:
                assert 0 <= value <= F(1, 3 ** (b * m / 4).__ceil__())
            if b <= v <= 1:
                assert 0 <= 1 - value <= F(1, 3 ** (b * m / 8).__ceil__())
            if v >= 1:
                assert value**2 <= (2 * v) ** (2 * m)
            checked += 1
    print("AL6–9  二项展开和尾部节点", checked)


def check_shear():
    count = 0
    for q in (2, 4, 8, 16, 32, 64):
        for j in range(1, q):
            b, p = j // gcd(j, q), q // gcd(j, q)
            inv = pow(b, -1, p)
            u = (1 - b * inv) // p
            assert u * p + b * inv == 1
            assert p % 2 == 0 and b % 2 and inv % 2
            for e1, e2, e3 in product(range(2), repeat=3):
                # 旧 a2 与 a1,a3,a4 配对，在新基 b1,b2,a3,a4 中读回。
                c1 = (u, inv, 0, 0)
                c2 = (-b, p, 0, 0)
                c3 = (0, 0, 1, 0)
                c4 = (0, 0, 0, 1)

                def twist(x, y):
                    return sum(e * (x[1] * y[l] - x[l] * y[1])
                               for e, l in ((e1, 0), (e2, 2), (e3, 3))) % 2

                assert not any((twist(c2, c3), twist(c2, c4), twist(c3, c4)))
                assert (twist(c1, c2), twist(c1, c3), twist(c1, c4)) == (e1, e2, e3)
                count += 1
    traces = 0
    for n in (2, 4, 8):
        for j in range(1, n):
            p = n // gcd(n, j)
            for flip in (0, 1):
                trace = 0
                for word in product(range(2), repeat=n):
                    diag = sum(a == (word[(i + j) % n] ^ flip) for i, a in enumerate(word))
                    trace += 3**diag
                assert F(trace, 4**n) == (1 + F(1, 2) ** p) ** (n // p)
                traces += 1
    print("AL11–13  整数换基与三位翻号", count, "循环置换迹", traces)


def check_projection():
    total, nonempty, many = 0, 0, 0
    for seed in range(1, 25):
        n = 6
        f = [1 + (i * 7 + seed) % 4 for i in range(n)]
        g = [1 + (i + 2 * seed) % 4 for i in range(n)]
        k = {(i, j): (1 + (i * j + 2 * i + 3 * j + seed) % 7) *
             (11 if (i + 2 * j + seed) % 6 == 0 else 1)
             for i in range(n) for j in range(n)}
        z = sum(v * v for v in k.values())
        sub = {a: (v if (a[0] + a[1] + seed) % 3 else 0) for a, v in k.items()}
        op2 = F(sum(w * w for w in f) * sum(w * w for w in g), z)
        err2 = F(sum((v - f[i] * g[j]) ** 2 for (i, j), v in sub.items()), z)
        pos2 = F(sum(max(0, v - f[i] * g[j]) ** 2 for (i, j), v in sub.items()), z)
        for block in (1, 2):
            groups = lambda ij: (ij[0] // block, ij[1] // block)
            P = marginal({a: F(v**2, z) for a, v in k.items()}, groups)
            Q = marginal({a: F(v**2, z) for a, v in sub.items()}, groups)
            P1, P2 = marginal(P, lambda a: a[0]), marginal(P, lambda a: a[1])
            for factor in (F(1), F(3, 2), F(2), F(4), F(8)):
                high, low = F(0), F(0)
                for (i, j), w in P.items():
                    r = w / (P1[i] * P2[j])
                    if r > factor**2 * op2:
                        high += Q[i, j]
                    if r < factor**2:
                        low += Q[i, j]
                assert two_roots_bound(high, 1 / factor**2, err2)
                # 非负上包络投影到块后仍秩一
                assert two_roots_bound(low, factor**2 * op2, pos2)
                nonempty += high > 0
                many += low > 0
                total += 1
    assert nonempty and many
    print("AL10、14  子律和投影", total, "非空上尾", nonempty, "非空下尾", many)


def check_mixture():
    # 真子律在对角权 alpha/n，根核算子范数平方正好为 alpha/n。
    # 比较对象是含类内相关、非均匀权重与非均匀边缘的混合。
    rows, nonempty = 0, 0
    for n, m, a, r in product((8, 20, 32), (2, 3, 4), (F(1, 3), F(4, 5)),
                              (F(0), F(1, 6), F(3, 4))):
        w = [F(2 * (i + 1), m * (m + 1)) for i in range(m)]
        modes = [i * n // m for i in range(m)]
        p = [[F(1 + n * (j == modes[i]), 2 * n) for j in range(n)] for i in range(m)]
        diag = [[r * v + (1 - r) * v**2 for v in line] for line in p]
        assert sum(w) == 1 and all(sum(line) == 1 for line in p)
        base = a / n + (1 - a) / n**2
        for threshold in (1, 2, 3, 4, 6, 8, 12, 24, 48):
            total = F(0)
            for j in range(n):
                new = sum(w[i] * diag[i][j] for i in range(m))
                low = sum(w[i] * diag[i][j] for i in range(m)
                          if diag[i][j] < threshold * w[i] * p[i][j]**2)
                zeta = min(base, new) * (a / n) / base * low / new
                upper = threshold * sum(w[i]**2 * p[i][j]**2 for i in range(m))
                assert zeta <= min(upper, a / n)
                total += zeta
            assert total**2 <= threshold * a / n
            rows += 1
            nonempty += bool(total)
    assert 0 < nonempty < rows
    print("AL17a  混合近似和共同部分", rows, "非空低费用事件", nonempty)


def maximal_coupling(p, q):
    common = {a: min(p[a], q[a]) for a in p}
    fail = 1 - sum(common.values())
    law = {(a, a): w for a, w in common.items() if w}
    if fail:
        for a, b in product(p, q):
            mass = (p[a] - common[a]) * (q[b] - common[b]) / fail
            if mass:
                law[a, b] = mass
    assert marginal(law, lambda ab: ab[0]) == p
    assert marginal(law, lambda ab: ab[1]) == q
    assert sum(w for (a, b), w in law.items() if a != b) == fail
    return law


def adaptive_rows(seed):
    states = list(product((0, 1), repeat=2))
    d = {((), (), ()): F(1)}
    for i in range(3):
        new = defaultdict(F)
        for (real, ideal, tags), mass in d.items():
            tag = (seed + sum(a[0] + a[1] for a in real)) % 2
            q = {(a, b): F((3 if a == tag else 2) * (4 if b else 1), 25)
                 for a, b in states}
            weights = {x: (1 + ((x[0] + seed) * (i + 1) + 3 * x[1] + tag) % 7)
                       for x in states}
            p = {x: F(w, sum(weights.values())) for x, w in weights.items()}
            for (x, y), w in maximal_coupling(p, q).items():
                new[real + (x,), ideal + (y,), tags + (tag,)] += mass * w
        d = new
    assert sum(d.values()) == 1
    return d


def check_coupling():
    cases, leaks, patterns = 0, 0, 0
    for seed in range(5):
        law = adaptive_rows(seed)
        real = lambda x: x[0]
        ideal = lambda x: x[1]
        tags = lambda x: x[2]
        mask = lambda x: tuple(i for i in range(3) if x[0][i] != x[1][i])
        far = lambda x: (sum(a[0] for a in x[0]) % 2, x[0][0][1] ^ x[0][2][1])
        tag_entropy = h(law, tags)
        leak = D(0)
        prod_cost = -h(law, ideal, tags) + tag_entropy
        for i in range(3):
            cur = lambda x: x[1][i]
            hist = lambda x: x[1][:i]
            past = lambda x: x[2][:i + 1]
            future = lambda x: x[2][i + 1:]
            cost = cond_info(law, cur, future, hist, past)
            assert cost >= -TOL
            leak += cost
            prod_cost += h(law, cur, past, hist) - h(law, past, hist)
        exact_near(prod_cost, leak)
        assert leak <= tag_entropy + TOL
        leaks += leak > D("1e-10")
        cols = [lambda x, j=j: tuple(a[j] for a in x[1]) for j in (0, 1)]
        tc = cond_info(law, *cols, tags)
        assert -TOL <= tc <= leak + TOL
        info_sum = D(0)
        pfar = marginal(law, far)
        for j in (0, 1):
            col = cols[j]
            info = cond_info(law, col, far)
            info_sum += info
            report = lambda x: (mask(x), tuple(a[j] for i, a in enumerate(x[0]) if i not in mask(x)))
            assert cond_info(law, report, far) <= info + h(law, mask) + TOL
            score = D(0)
            for m in marginal(law, mask):
                cut = lambda x: tuple(a[j] for i, a in enumerate(x[0]) if i not in m)
                p = marginal(law, lambda x: (cut(x), far(x)))
                pu = marginal(law, cut)
                for x, w in law.items():
                    if mask(x) == m:
                        u, v = cut(x), far(x)
                        score += dec(w) * max(D(0), logq(p[u, v] / (pu[u] * pfar[v])))
                        assert u == tuple(a[j] for i, a in enumerate(x[1]) if i not in m)
                patterns += 1
            assert score <= info + 2 * h(law, mask) + 1 + TOL
        assert info_sum <= cond_info(law, real, far) + 4 * tag_entropy + TOL
        cases += len(law)
    assert leaks > 0
    print("AL20–22  顺序最大耦合路径", cases, "未来标记产生信息的表", leaks, "分列删法", patterns)


def check_scores():
    fields = list(product((0, 1), repeat=4))
    masks = list(product((0, 1), repeat=4))
    H = range(3)
    weights = {(a, h): 1 + ((h + 2) * sum((i + 1) * x for i, x in enumerate(a)) + h) ** 3
               for a, h in product(fields, H)}
    z = sum(weights.values())
    law = {s: F(w, z) for s, w in weights.items()}
    pa = marginal(law, lambda x: x[0])
    ph = marginal(law, lambda x: x[1])

    def omit(a, mask):
        return tuple(x if not mask[i] else -1 for i, x in enumerate(a))

    scores = {}
    for mask in masks:
        pmh = marginal(law, lambda x: (omit(x[0], mask), x[1]))
        pm = marginal(law, lambda x: omit(x[0], mask))
        for a, h in weights:
            m = omit(a, mask)
            scores[a, h, mask] = pmh[m, h] / (pm[m] * ph[h])
    full = (0,) * 4

    def completion(a, h, mask):
        return scores[a, h, full] / scores[a, h, mask]

    chosen = {(a, h): max(masks, key=lambda m: completion(a, h, m)) for a, h in law}
    counts, crosses = 0, 0
    for mask in masks:
        assert sum(w / completion(a, h, mask) for (a, h), w in law.items()) == 1
        for order in (range(4), reversed(range(4))):
            now = mask
            path = {(a, h): F(1) for a, h in law}
            for i in order:
                if mask[i] == 0:
                    continue
                after = now[:i] + (0,) + now[i + 1:]
                table = defaultdict(lambda: defaultdict(F))
                for (a, h), w in law.items():
                    table[omit(a, now)][a[i], h] += w
                for local in table.values():
                    norm = sum(local.values())
                    m1 = marginal(local, lambda x: x[0])
                    m2 = marginal(local, lambda x: x[1])
                    m = {(u, v): val * norm / m1[u] / m2[v] for (u, v), val in local.items()}
                    for u, v in local:
                        means = [F(0)] * 3
                        for (up, vp), val in local.items():
                            for ix, y in enumerate((m[u, vp], m[up, v], 1 / m[up, vp])):
                                means[ix] += val * y / norm
                            assert (m[u, v] * m[up, vp] / m[u, vp] / m[up, v] ==
                                    local[u, v] * local[up, vp] / local[u, vp] / local[up, v])
                            crosses += 1
                        assert means == [1, 1, 1]
                for a, h in law:
                    loc = table[omit(a, now)]
                    term = (loc[a[i], h] * sum(loc.values()) /
                            sum(v for (u, _), v in loc.items() if u == a[i]) /
                            sum(v for (_, w), v in loc.items() if w == h))
                    assert term == scores[a, h, after] / scores[a, h, now]
                    path[a, h] *= term
                now = after
            for a, h in law:
                assert path[a, h] == completion(a, h, mask)
                counts += 1

    # 规则先看样本再选 m。补回时只保留该 m 和它的本墙可见项。
    out = defaultdict(F)
    for (a, h), w in law.items():
        m = chosen[a, h]
        choices = [v for v in fields if omit(v, m) == omit(a, m)]
        den = sum(pa[v] for v in choices)
        for v in choices:
            out[m, v, h] += w * pa[v] / den
    assert sum(out.values()) == 1
    for (m, a, h), w in out.items():
        assert w <= law[a, h] / completion(a, h, m)
    for bound in (1, 2, 10, 25, 100):
        passed = sum(v for (m, a, h), v in out.items() if completion(a, h, m) >= bound)
        assert passed <= F(len(masks), bound)

    # 隐位 Z∈{0,1}，作用 -Z log(xy)，混合协方差为 (1+xy)^(-2)。
    # 交比为 10/9。用有理下、上和夹住由交错级数夹住的 log(10/9)。
    n = 48
    scale = 10**16
    lower = upper = 0
    for i, j in product(range(n, 2 * n), repeat=2):
        lo = scale * n**4 // (n * n + (i + 1) * (j + 1))**2
        hi = scale * n**4 // (n * n + i * j)**2 + 1
        lower += lo
        upper += hi
    series = sum(F((-1) ** (j + 1), j * 9**j) for j in range(1, 15))
    assert F(lower, scale * n**2) < series < series + F(1, 15 * 9**15) < F(upper, scale * n**2)
    print("AL25–27  链式计分", counts, "交比", crosses, "作用协方差积分夹逼小格", n * n)


def model_weight(config, t, x, shear):
    # AL28 的小格版本，平台色 2 个，活动字母 2×2。对每条边乘回分母 4。
    ans = 1
    for j in range(t):
        for i in range(x):
            a = config[j * x + i]
            h = config[j * x + i + 1] if i + 1 < x else config[((j + shear) % t) * x]
            v = config[((j + 1) % t) * x + i]
            if a < 2:
                if not (a == h == v):
                    return 0
                ans *= 16
            else:
                if h < 2 or v < 2:
                    return 0
                ans *= (3 if (a - 2) // 2 == (h - 2) // 2 else 1) * (3 if a % 2 == v % 2 else 1)
    return ans


def check_model():
    cases = bridges = 0
    # 非零支撑只含全平台的两项和全活动，另在最小格穷举所有混合项。
    for t, x, shear in ((2, 2, 0), (2, 2, 1), (4, 2, 0), (4, 2, 1), (4, 2, 2),
                        (2, 4, 0), (2, 4, 1)):
        if t * x == 4:
            seq = product(range(6), repeat=t * x)
            total = 0
        else:
            seq = product(range(2, 6), repeat=t * x)
            total = 2 * 16**(t * x)
        table = defaultdict(lambda: defaultdict(int))
        for w in seq:
            v = model_weight(w, t, x, shear)
            cases += 1
            if not v:
                continue
            total += v
            if shear == 0 and max(t, x) == 4:
                rows = tuple(tuple(w[a * x + b] for b in range(x)) for a in range(t))
                if t == 2:
                    rows = tuple(zip(*rows))
                table[rows[0], rows[2]][rows[1], rows[3]] += v
        p = t // gcd(shear, t)
        expected = 2 + (1 + F(1, 2)**t)**x * (1 + F(1, 2)**(p * x))**(t // p)
        assert F(total, 16**(t * x)) == expected
        for local in table.values():
            left = marginal(local, lambda a: a[0])
            right = marginal(local, lambda a: a[1])
            for (u, v), weight in local.items():
                assert weight * sum(local.values()) == left[u] * right[v]
            bridges += 1
    # 文中 K=64 的活动块。全部界用闭式迹，无须生成巨大状态空间。
    for t in (32, 64, 128, 256):
        K = 64
        logtwo = D(2).ln()
        ell = D(1) / K
        active = (1 + D(16) / (D(2)**t)) ** (4 * K)
        p = 1 / (1 + active)
        e_c = (1 + active) * (1 + D(16) / (D(2)**t)) * ((1 + (-ell * logtwo).exp()) / 2) ** (K * t)
        e_d = 2 * (1 + active) * D(5)**(4 * K) * D(2)**(2 * K - t * K)
        assert abs(p - D("0.5")) < D("1e-5")
        assert max(e_c, e_d) < (-D("0.30") * t).exp()
    print("AL28  双轴同场格构形", cases, "真实条件桥", bridges, "峰窗", 4)


def check_counterexamples():
    assert F(5, 4)**10 < F(9, 5)**9 / 5 < F(5**10, 4**8)
    # 端片实际联合用平方归一。M 的对角、非对角分别为 3/4、1/4。
    assert 2 * F(3, 4)**2 / (1 + F(1, 2)**2) == F(9, 10)
    assert F(1, 2)**2 / (1 + F(1, 2)**2) == F(1, 5)
    trials = 0
    for q, k in ((2, 2), (3, 1), (3, 2)):
        m = 2**q
        counts = defaultdict(int)
        for j, z in product(range(q), range(m)):
            for values in product(range(m), repeat=k * (q - 1)):
                it = iter(values)
                grid = tuple((z,) * k if i == j else tuple(next(it) for _ in range(k)) for i in range(q))
                assert grid[j] == (z,) * k
                col = tuple(row[0] for row in grid)
                counts[j, z, col] += 1
                trials += 1
        total = sum(counts.values())
        law = {s: F(w, total) for s, w in counts.items()}
        far = marginal(law, lambda x: x[:2])
        for i in range(q + 1):
            keep = lambda x: tuple(y for r, y in enumerate(x[2]) if r != i)
            left = marginal(law, keep)
            joint = marginal(law, lambda x: (keep(x), x[:2]))
            for x in law:
                ratio = joint[keep(x), x[:2]] / left[keep(x)] / far[x[:2]]
                assert ratio == (1 if x[0] == i else m)
    print("§8.2–3  二态严格不等式与稀疏定位构形", trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请勿关闭 assert。")
    check_readouts()
    check_envelope()
    check_shear()
    check_projection()
    check_mixture()
    check_coupling()
    check_scores()
    check_model()
    check_counterexamples()
    print("全部有限检查通过。")
