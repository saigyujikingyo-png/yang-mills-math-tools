#!/usr/bin/env python3
"""第 99 轮离线核验。仅用标准库，不访问文件或网络。"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod


def marginal(table, key):
    result = defaultdict(F)
    for x, w in table.items():
        result[key(x)] += w
    return dict(result)


def normalized(weights):
    z = sum(weights.values())
    assert z > 0
    return {x: F(w, z) for x, w in weights.items() if w}


def tv(p, q):
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in p.keys() | q.keys()) / 2


def markovization():
    """真实窄带和另接的链可以有不同的条件信息。"""
    # 四个变量按 Y, B0, B1, B2 排列。B1 独立，B2 是 B0 与 Y 的带噪异或。
    law = normalized({(y, a, b, c): 4 if c == (a ^ y) else 1
                      for y, a, b, c in product(range(2), repeat=4)})
    left = marginal(law, lambda t: t[:3])
    right = marginal(law, lambda t: (t[0], t[2], t[3]))
    middle = marginal(law, lambda t: (t[0], t[2]))
    other = {(y, a, b, c): left[y, a, b] * right[y, b, c] / middle[y, b]
             for y, a, b, c in law}
    assert marginal(other, lambda t: t[:3]) == left
    assert marginal(other, lambda t: (t[0], t[2], t[3])) == right
    assert set(left.values()) == set(right.values()) == {F(1, 8)}
    assert set(other.values()) == {F(1, 16)}
    assert marginal(law, lambda t: (t[0], t[1], t[3]))[0, 0, 0] == F(1, 5)
    assert marginal(other, lambda t: (t[0], t[1], t[3]))[0, 0, 0] == F(1, 8)
    assert tv(law, other) == F(3, 10)
    print("窄带另接　两张相邻三元表完全相同，原表与另接表的 TV 为 3/10")


# 单位四元数精确运算，顺序 1, i, j, k。
def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def conjugate(h, x):
    return mul(mul(h, x), inv(h))


Q8 = tuple(tuple(s * int(i == j) for i in range(4))
           for j in range(4) for s in (1, -1))
unit, qi, qj, qk = Q8[::2]


def kernel_count(u, v):
    # lambda=log 2，乘共同整数常数后二次归一为 17。
    return 2 ** (1 + mul(v, inv(u))[0])


def angle_cost(u, w):
    return 1 - mul(u, inv(w))[0]


def orbit_channel():
    for u, w in product(Q8, repeat=2):
        numerator = sum(kernel_count(u, v) *
                        (mul(v, inv(u))[0] - mul(v, inv(w))[0]) for v in Q8)
        assert sum(kernel_count(u, v) for v in Q8) == 17
        assert numerator == 3 * angle_cost(u, w)
        assert F(numerator, 17) <= angle_cost(u, w)

    def orbit(x, y):
        return min(conjugate(g, mul(x, y)) for g in Q8)

    def channel(x, y):
        out = defaultdict(int)
        for s, t in product(Q8, repeat=2):
            out[orbit(s, t)] += kernel_count(x, s) * kernel_count(y, t)
        assert sum(out.values()) == 17**2
        return dict(out)

    images = {}
    for x, y in product(Q8, repeat=2):
        label = orbit(x, y)
        actual = channel(x, y)
        assert images.setdefault(label, actual) == actual
    assert len(images) == 5
    for x, y in product(images, repeat=2):
        p, q = images[x], images[y]
        limit = min(angle_cost(x, mul(mul(u, y), inv(v))) +
                    angle_cost(unit, mul(v, inv(u)))
                    for u, v in product(Q8, repeat=2))
        # 不用浮点对数，交叉相乘核验 KL <= limit * log(2)。
        assert prod(a**a for a in p.values()) <= (
            2**(limit * 17**2) * prod(q[k]**a for k, a in p.items()))
    print("末层输运　Q8 的 64 条单边比较、64 个双边输入和 25 个轨道 KL 通过")


def bracket_check():
    axes = (qi, qj, qk)
    table = []
    for u, v in product(axes, repeat=2):
        left, right = mul(u, v), mul(v, u)
        table.append(tuple(a-b for a, b in zip(left[1:], right[1:])))
    for i, j in product(range(3), repeat=2):
        assert sum(x[i]*x[j] for x in table) == 8 * (i == j)

    def comm(x):
        return mul(mul(x, qi), qj)[3] - mul(mul(x, qj), qi)[3]

    a, c = F(1, 1024), F(1, 2)
    raw = net = total = F(0)
    for x, z, y, t in product(Q8, repeat=4):
        ux, uy = a*x[0]+c*z[0], a*y[0]+c*t[0]
        fwd = (1+ux)*(1-uy)
        bwd = (1-ux)*(1+uy)
        assert min(fwd, bwd) > 0
        adjust = -a*comm(y)+c*(comm(z)-comm(t))
        residual = fwd - bwd - adjust
        assert residual == 2*a*x[0]
        raw += (fwd-bwd)**2
        net += residual**2
        total += fwd + bwd
    assert total == 2 * 8**4
    assert raw / (4 * 8**4) == (a*a+c*c)/2
    assert net / (4 * 8**4) == a*a/4
    # Q8 只用于线性恒等式和二次矩求积，微分在连续 SU(2) 上。
    print("非交换校正　BB* = 8I，4096 项四元数积分，平方检验上端降为", a/2)


    # (69) 用非均匀质量的四元数中心核。z 的校正完全抵掉壳敏感的隐藏分量。
    summed, unnormalized, identities = F(), F(), 0
    for pin, outer in product((-1, 1), repeat=2):
        M = F(6+outer+pin, 5)
        for ratio in (M, M*F(7, 8), M*F(9, 8)):
            residual, projected, normal = F(), F(), F()
            for x in Q8:
                center = 1+F(pin*x[0], 8)
                actual = M*(center + a*outer*x[0])
                projected += abs(actual - M*center)/16
                for z in Q8:
                    raw = actual + M*c*outer*z[0]
                    correction = M*c*outer*comm(z)/2
                    residual += abs(raw-ratio*center-correction)/64
                    normal += raw/64
            assert normal == M and projected <= residual
            if ratio == M:
                assert residual == 2*projected
                summed += (4+pin*outer)*projected
                unnormalized += (4+pin*outer)*residual
            identities += 1
    assert unnormalized == 2*summed > 0
    print("无分母积分　", identities, "种归一量和非均匀壳权，校正后一范残差逐项通过")


def threshold():
    # (13) 取 d=2、exp(gamma)=2，u=1/2，v=1/4。
    k, ell = F(1, 10**4), F(2, 10**7)
    a, b, c, d = ((5**4-3**4)*4*k, 9**4*16*ell,
                  9**4*16*k, 13**4*64*ell)
    det = (1-a)*(1-d)-b*c
    assert a < 1 and d < 1 and det > 0 and c > 1
    print("路径矩阵　det(I-B) =", det, "，两条对角元小于 1")
    # (68)。全部阈值用有理数向安全一侧取整，exp(1) < 3，log(2)>1/2。
    m = 5**4-3**4
    q, q0, kap = F(1, 4*m), F(1, 8*m), F(1, 2*m)
    delta, w0 = (q-q0)/2, 256*m*m
    theta = delta*kap/4
    cm = (1-kap)/2-m*q*(1+m*kap)
    total = w0*17**4
    assert q0/2 == F(1, 8704) and cm > delta*kap/8 == F(1, w0)
    assert theta == F(2, w0) and theta/(2*17**4) == F(1, total)
    assert total == 6327518887936 and 3**6*(9*total)**4 < 10**58
    print("原作用四步球　TV 阈值", q0/2, "，条件隙常数的倒数因子", total)
    strong = [4*(n+1)**4 * F(18, 40)**(n//2 - 1) for n in (64, 128)]
    assert (5**4-3**4)*4*strong[0] > 1
    assert (5**4-3**4)*4*strong[1] < 1
    print("强耦合　d=2、exp(gamma)=2，两档原胞 TV 上端约",
          *(format(float(x), ".8g") for x in strong))


def adaptive_cycle():
    """七点环。完整枚举两份条件场，检查有历史的逐次测试。"""
    n, d = 7, 2
    vertices = tuple(range(n))
    tests = ((1, 2), (3, 4), (5, 6))
    configurations = tuple(product(range(2), repeat=n))
    weight = {x: 2 ** sum(x[i] == x[(i+1) % n] for i in vertices)
              for x in configurations}
    counts = defaultdict(int)

    def dist(x, y):
        return min((x-y) % n, (y-x) % n)

    def masses(states):
        return normalized({x: weight[x] for x in states})

    def groups(states, key):
        result = defaultdict(list)
        for x in states:
            result[key(x)].append(x)
        parts = {a: tuple(subset) for a, subset in result.items()}
        return parts, normalized({a: sum(weight[x] for x in S)
                                  for a, S in parts.items()})

    def couple_classes(p, q, rule):
        if rule == "independent":
            return {(s, t): p[s]*q[t] for s, t in product(p, q)}
        if rule == "same":
            assert p == q
            return {(s, s): w for s, w in p.items()}
        assert rule == "optimal"
        diag = {s: min(p[s], q[s]) for s in p.keys() & q.keys()}
        unmatched = 1-sum(diag.values())
        if unmatched:
            counts["nonzero"] += 1
        result = {(s, s): w for s, w in diag.items()}
        if unmatched:
            for s, t in product(p, q):
                w = (p[s]-diag.get(s, 0)) * (q[t]-diag.get(t, 0)) / unmatched
                if w:
                    assert s != t
                    result[s, t] = w
        assert sum(result.values()) == 1
        assert sum(w for (s, t), w in result.items() if s != t) == tv(p, q)
        return result

    def split(left, right, key, rule):
        x, p = groups(left, key)
        y, q = groups(right, key)
        for (s, t), w in couple_classes(p, q, rule).items():
            yield s, t, x[s], y[t], w

    # (38) 始终按原始外壳边缘抽样。内核另施加球内所有测试合格。
    q0 = F(1, 16)

    @lru_cache(None)
    def excess_row(z, pins, c):
        shell = [i for i in vertices if dist(i, z) == d]
        local = tuple(e for e in tests if max(dist(i, z) for i in e) <= d)
        conditioned = tuple(x for x in configurations if tuple(x[i] for i in pins) == c)
        split_w, pi = groups(conditioned, lambda x: tuple(x[i] for i in shell))
        chance = {}
        for w, states in split_w.items():
            usable = [x for x in states if not any(all(x[i] for i in e) for e in local)]
            if not usable:
                chance[w] = F(1, 2)
                continue
            chance[w] = sum(v*x[z] for x, v in masses(usable).items())
        row = {w: sum(pi[s]*max(F(0), abs(chance[w]-chance[s])-q0/2)
                      for s in pi) for w in pi}
        return row, sum(pi[w]*row[w] for w in pi)

    def expected_row(z, pins, states):
        shell = [i for i in vertices if dist(i, z) == d]
        def read(x):
            c = tuple(x[i] for i in pins)
            w = tuple(x[i] for i in shell)
            return excess_row(z, pins, c)[0][w]
        return sum(value*read(x) for x, value in masses(states).items())

    @lru_cache(None)
    def solve(left, right, known, infected):
        counts["calls"] += 1
        output = defaultdict(F)
        paid, charged = defaultdict(F), defaultdict(F)
        distance = {i: min(dist(i, j) for j in infected) for i in vertices}
        candidates = [i for i in vertices if distance[i] == d and i not in known]
        if not candidates:
            # 终止时，远于 d 的未揭露坐标应有完全相同的条件律。
            far = [i for i in vertices if distance[i] > d and i not in known]
            counts["far"] += bool(far)
            for _, _, a, b, w in split(left, right, lambda x: tuple(x[i] for i in far), "same"):
                for x, px in masses(a).items():
                    for y, py in masses(b).items():
                        assert all(x[i] == y[i] for i in vertices if distance[i] >= d)
                        output[x, y] += w*px*py
        else:
            z = candidates[0]
            local = tuple(e for e in tests if max(dist(i, z) for i in e) <= d)

            def flags(x):
                return tuple(e for e in local if all(x[i] == 1 for i in e))

            for a, b, p, q, w in split(left, right, flags, "independent"):
                defect = bool(a or b)
                counts["bad" if defect else "normal"] += 1
                exposed = frozenset({z}.union(*a, *b))
                action = "independent" if defect else "optimal"
                coords = sorted(exposed)
                if not defect:
                    pins = tuple(i for i in sorted(known) if dist(i, z) < d)
                    real = tv(marginal(masses(p), lambda x: x[z]),
                              marginal(masses(q), lambda x: x[z]))
                    direct = max(F(0), real-q0)
                    cover = expected_row(z, pins, p) + expected_row(z, pins, q)
                    assert direct <= cover
                    paid[z, pins] += w * direct
                    charged[z, pins] += w * cover
                for s, t, p1, q1, w1 in split(p, q, lambda x: tuple(x[i] for i in coords), action):
                    new = infected | exposed if defect or s != t else infected
                    branch, extra, costs = solve(p1, q1, known | exposed, new)
                    for pair, prob in branch.items():
                        output[pair] += w * w1 * prob
                    for item in extra:
                        paid[item] += w * w1 * extra[item]
                        charged[item] += w * w1 * costs[item]
        assert marginal(output, lambda t: t[0]) == masses(left)
        assert marginal(output, lambda t: t[1]) == masses(right)
        return output, paid, charged

    source = frozenset({0})
    result = defaultdict(F)
    total, bounds = defaultdict(F), defaultdict(F)
    for _, _, p, q, w in split(configurations, configurations, lambda x: x[0], "independent"):
        branch, extra, costs = solve(p, q, source, source)
        for pair, prob in branch.items():
            result[pair] += w*prob
        for item in extra:
            total[item] += w * extra[item]
            bounds[item] += w * costs[item]
    for (z, pins), charge in bounds.items():
        unconditional = 2 * expected_row(z, pins, configurations)
        assert total[z, pins] <= charge <= unconditional
    assert sum(total.values()) > 0
    assert any(pins and total[z, pins] > 0 for z, pins in bounds)
    print("原壳平均　", len(bounds), "种实际中心与近钉图样，额外失配期望次数", sum(total.values()))
    true = masses(configurations)
    assert marginal(result, lambda t: t[0]) == true
    assert marginal(result, lambda t: t[1]) == true
    # 第二份完整场须与第一份源值独立。
    assert marginal(result, lambda t: (t[0][0], t[1])) == {
        (b, x): v/2 for x, v in true.items() for b in (0, 1)}
    assert all(counts[s] > 0 for s in ("far", "bad", "normal", "nonzero"))
    print("自适应查询　逐个状态核对双边缘，状态数", counts["calls"],
          "，保留一致远区", counts["far"], "，实际非零失配分支", counts["nonzero"])


    # (51)–(55)。复用本环的真实 Gibbs 条件分布，另做揭壳与逐起点停止。
    # 中心条件核只排除两侧壳值均为 1 的情形。
    core, limit = F(1, 8), F(3, 8)
    delta = (limit-core)/2
    kappa = F(1, 16)
    assert 2*limit*(1+2*kappa) < 1-kappa
    for z in vertices:
        shell = tuple(i for i in vertices if dist(i, z) == d)
        inner = tuple(i for i in vertices if 0 < dist(i, z) < d)
        for size in range(3):
            for pins in combinations(inner, size):
                by_c, _ = groups(configurations, lambda x: tuple(x[i] for i in pins))
                for fixed in by_c.values():
                    by_w, _ = groups(fixed, lambda x: tuple(x[i] for i in shell))
                    centers = [sum(p*x[z] for x, p in masses(s).items())
                               for w, s in by_w.items() if not all(w)]
                    assert max(centers)-min(centers) <= core

    seen = defaultdict(int)
    stopped = defaultdict(F)
    averages = defaultdict(F)

    def reveal(left, right, known, owner, trail, prob):
        seen["states"] += 1
        distance = {i: min(dist(i, a) for a in owner) for i in vertices}
        eligible = [i for i in vertices if distance[i] == d and i not in known]
        if not eligible:
            far = tuple(i for i in vertices if distance[i] > d and i not in known)
            def remote(x):
                return tuple(x[i] for i in far)
            assert marginal(masses(left), remote) == marginal(masses(right), remote)
            for root in set(owner.values()):
                for cutoff in (1, 2, 3):
                    N = M = H = L = 0
                    tree = {root}
                    for r0, v, high, hit, miss in trail:
                        if r0 != root:
                            continue
                        N += not high
                        M += miss
                        H += high
                        L += hit
                        if high or miss:
                            assert v not in tree and min(dist(v, w) for w in tree) <= 2*d
                            tree.add(v)
                        if M+H == cutoff:
                            break
                    assert N <= 2*(1+M+3*H)
                    key = (root, cutoff)
                    # 两个停止上端的有理版本。直接累加所有终端历史的质量。
                    stopped[key, 0] += prob * F(9, 8)**M / (1+limit/8)**N
                    stopped[key, 1] += prob * F(1, 2)**L / (1-delta/2)**H
                    averages[key] += prob
            return

        z = eligible[0]
        root = owner[min(i for i in owner if dist(z, i) == d)]
        shell = tuple(i for i in vertices if dist(i, z) == d)
        def warning(x):
            return all(x[i] for i in shell)
        risks = [sum(p*warning(x) for x, p in masses(s).items()) for s in (left, right)]
        high = sum(risks) > limit-core
        side = int(risks[0] <= delta)
        if high:
            assert risks[side] > delta
        else:
            actual = tv(marginal(masses(left), lambda x: x[z]),
                        marginal(masses(right), lambda x: x[z]))
            assert actual <= core+sum(risks) <= limit
        coords = (z,)+shell if high else (z,)
        mode = "independent" if high else "optimal"
        def values(x):
            return tuple(x[i] for i in coords)
        lmass, rmass = defaultdict(F), defaultdict(F)
        for v, w, L0, R0, p in split(left, right, values, mode):
            hit = high and all((v, w)[side][1:])
            miss = not high and v != w
            if high:
                assert all(warning(x) == hit for x in (L0, R0)[side])
            seen[high, hit, miss] += 1
            for x, weight0 in masses(L0).items():
                lmass[x] += p*weight0
            for x, weight0 in masses(R0).items():
                rmass[x] += p*weight0
            new = owner.copy()
            if high or miss:
                for index in coords:
                    new.setdefault(index, root)
            history = trail + ((root, z, high, hit, miss),)
            reveal(L0, R0, known.union(coords), new, history, prob*p)
        assert lmass == masses(left) and rmass == masses(right)

    source2 = frozenset({0, 1})
    for _, _, l, r, w in split(configurations, configurations, lambda x: x[:2], "independent"):
        reveal(l, r, source2, {0: 0, 1: 1}, (), w)
    assert len(averages) == 6 and set(averages.values()) == {F(1)}
    assert all(0 < v <= 1 for v in stopped.values()) and len(stopped) == 12
    kinds = [(False, False, False), (False, False, True),
             (True, False, False), (True, True, False)]
    assert all(seen[x] > 0 for x in kinds)
    print("风险核对　双起点", seen["states"], "个状态，通常一致、失配、揭壳未中及命中各",
          *(seen[x] for x in kinds), "，12 份停止上端通过")


def network():
    """三片两态环，公共标签的一份近场似然及三个不同局部核。"""
    bits = (0, 1)
    triples = tuple(product(bits, repeat=3))

    def left(i, x, y):
        return 2 + (i+1)*(x == y)

    def right(i, y, z):
        return 1 + (3-i)*(y == z)

    def local(j, X):
        return 3 if j == X[0] else 1

    def weight(j, X, Y):
        return local(j, X)*prod(left(i, X[i], Y[i]) *
                                right(i, Y[i], X[(i+1) % 3]) for i in range(3))

    raw = {(j, x, y): weight(j, x, y) for j, x, y in product(bits, triples, triples)}
    law = normalized(raw)
    jlaw = marginal(law, lambda t: t[0])
    xlaw = marginal(law, lambda t: t[1])
    rebuilt = defaultdict(F)
    checked = 0
    for j in bits:
        z_j = sum(v for (s, _, _), v in raw.items() if s == j)
        py = [{b: sum(F(raw[j, x, y], z_j) for x, y in product(triples, repeat=2)
                      if y[i] == b) for b in bits} for i in range(3)]
        for x, y in product(triples, repeat=2):
            p_x = F(sum(raw[j, x, w] for w in triples), z_j)
            ratio = F(1)
            for i in range(3):
                b, c = x[i], x[(i+1) % 3]
                f = left(i, b, y[i])*right(i, y[i], c)
                z = sum(left(i, b, u)*right(i, u, c) for u in bits)
                ratio *= F(f, z) / py[i][y[i]]
            p_grid = prod(py[i][y[i]] for i in range(3))
            assert p_x * ratio == F(raw[j, x, y], z_j) / p_grid
            rebuilt[x] += jlaw[j] * p_grid * p_x * ratio
            checked += 1
    assert rebuilt == xlaw

    xy = marginal(law, lambda t: (t[1], t[2]))
    by_y = marginal(xy, lambda t: t[1])
    for y, py0 in by_y.items():
        cond = {x: xy[x, y]/py0 for x in triples}
        factors = [marginal(cond, lambda x: x[i]) for i in range(3)]
        for x in triples:
            assert cond[x] == prod(factors[i][x[i]] for i in range(3))

    # 依赖多端的删取不再保持独立，按条件边缘的乘积另作试律。
    thin = {(x, y): v for (x, y), v in xy.items() if not (x == (0, 1, 0) and y[0])}
    eps = 1 - sum(thin.values())
    trial = normalized(thin)
    result = defaultdict(F)
    for y, py0 in marginal(trial, lambda t: t[1]).items():
        cond = {x: trial.get((x, y), F(0))/py0 for x in triples}
        factors = [marginal(cond, lambda x: x[i]) for i in range(3)]
        for x in triples:
            result[x] += py0 * prod(factors[i][x[i]] for i in range(3))
    error = tv(result, xlaw)
    assert 0 < error <= 7 * eps
    print("正网络　逐项核对", checked, "个弧乘积和全部条件独立式，删取后 TV 约",
          format(float(error), ".9g"))


def branch_extension():
    """非分裂有限扩张的 (62)–(63) 代数核验。只检验换元与平坦商，不模拟李群。"""
    # x=(r,b) 表示 a^r u^b，其中 a^6=1，u^2=a^3，uau^(-1)=a^(-1)。
    # 对 r 模三得到 S3，每个反射的两个提升都有四阶。
    e = (0, 0)
    group = tuple(product(range(6), range(2)))
    small = tuple(product(range(3), range(2)))

    def ext(x, y):
        r, b = x
        k, l = y
        return ((r+(-1)**b*k+3*b*l) % 6, b ^ l)

    def pi(x):
        return (x[0] % 3, x[1])

    def times(x, y):
        return pi(ext(x, y))

    inverse = {x: next(y for y in group if ext(x, y) == e) for x in group}
    rev = {x: pi(inverse[x]) for x in small}
    for x, y, z in product(group, repeat=3):
        assert ext(x, ext(y, z)) == ext(ext(x, y), z)
        assert pi(ext(x, y)) == times(pi(x), pi(y))
    assert all(ext(x, x) == (3, 0) for x in group if x[1])
    assert any(times(x, y) != times(y, x) for x, y in product(small, repeat=2))

    def commute(q):
        return all(times(x, y) == times(y, x) for x, y in combinations(q, 2))

    four = [h for h in product(small, repeat=4) if commute(h)]
    assert len(four) == 126
    types = defaultdict(int)
    for h in four:
        first = min(tuple(times(times(g, x), rev[g]) for x in h[:3]) for g in small)
        types[first] += 1
    assert len(types) == 21 and set(types.values()) == {6}

    # 二维 2 乘 2 周期图。正边按点再按轴编号。每点两条出边。
    edges = [(x, x ^ s, i, bool(x & s)) for x in range(4)
             for i, s in enumerate((1, 2))]

    def face(U, x):
        a, b = U[2*x], U[2*(x ^ 1)+1]
        c, d = U[2*(x ^ 2)], U[2*x+1]
        return ext(ext(a, b), inverse[ext(d, c)])

    flat, tested = set(), 0
    for h in product(small, repeat=2):
        if not commute(h):
            continue
        v = [h[i] if seam else e for x, y, i, seam in edges]
        for u in product(small, repeat=3):
            t = (e,)+u
            f = tuple(times(times(t[x], a), rev[t[y]]) for a, (x, y, _, _) in zip(v, edges))
            assert f not in flat
            flat.add(f)
            assert (times(f[0], f[2]), times(f[1], f[5])) == h
            assert all(pi(face(f, x)) == e for x in range(4))
            # 四类非平凡纤维符号。换元只用逐点截面，不用同态。
            for mask in (0, 51, 94, 193):
                V = [((r+3*((mask >> i) & 1)) % 6, b) for i, (r, b) in enumerate(v)]
                U = [ext(ext(t[x], w), inverse[t[y]]) for w, (x, y, _, _) in zip(V, edges)]
                assert tuple(map(pi, U)) == f
                for index, (x, y, _, _) in enumerate(edges):
                    assert ext(ext(inverse[t[x]], U[index]), t[y]) == V[index]
                for x in range(4):
                    assert face(U, x) == ext(ext(t[x], face(V, x)), inverse[t[x]])
                tested += 1
    assert len(flat) == 18*6**3
    print("有限分支　S3 的 21 类空间三元组、126 个四元组及非分裂扩张的",
          tested, "次有基换元通过")


def flux():
    """每个坐标二环的通量非零，以 2*pi/n^2 为单位计数。"""
    check = 0
    for n in (4, 5, 6):
        charges = {p: v for p, v in zip(combinations(range(4), 2), (1, -1, 2, -3, 4, -2))}

        def link(x, axis):
            p = sum(charges[i, axis]*x[i] for i in range(axis))
            if x[axis] == n-1:
                p -= n*sum(charges[axis, j]*x[j] for j in range(axis+1, 4))
            return p

        def step(x, axis):
            u = list(x)
            u[axis] = (u[axis] + 1) % n
            return tuple(u)

        for x in product(range(n), repeat=4):
            for (i, j), q in charges.items():
                f = link(x, i)+link(step(x, i), j)-link(step(x, j), i)-link(x, j)
                assert (f-q) % (n*n) == 0
                check += 1
    print("U(1)　三个四维周期盒共", check, "张带通量面全部闭合")


def temporal():
    """(26) 分母，正负时距和二次根公式用分数及整数复核。"""
    count = 0
    for n in range(4, 19):
        for lam in (F(1, 16), F(1, 3), F(1), F(2), F(4), F(12)):
            # r^2=(2+lambda)r-1，每个元素是常数项与 r 的系数。
            powers = [(F(1), F(0))]
            for _ in range(n):
                x, y = powers[-1]
                powers.append((-y, x+(2+lam)*y))
            d0, d1 = 1 + powers[n][0], powers[n][1]
            rho = []
            for b in range(n):
                v0, v1 = (powers[b][i] + powers[n-b][i] for i in (0, 1))
                ratio = v0/d0
                assert 0 < ratio <= 1 and v1 == d1*ratio
                rho.append(ratio)
                count += 1
            assert rho[0] == 1
            for j in range(1, n):
                assert (2+lam)*rho[j]-rho[j-1]-rho[(j+1) % n] == 0
            assert (2+lam)*rho[0]-rho[1]-rho[-1] > 0
    print("U(1)　", count, "个磁面时间协方差比满足完整周期差分方程")


def main():
    if not __debug__:
        raise SystemExit("请保留断言，直接用 python3 -B check.py")
    markovization()
    orbit_channel()
    bracket_check()
    threshold()
    adaptive_cycle()
    network()
    branch_extension()
    flux()
    temporal()
    print("全部有限核验通过。未证明四维原弱耦合轨道上的局部 TV 阈值。")


if __name__ == "__main__":
    main()
