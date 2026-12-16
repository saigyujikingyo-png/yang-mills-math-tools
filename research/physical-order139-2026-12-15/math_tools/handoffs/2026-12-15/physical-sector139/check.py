"""第 139 轮带中心周期的有限代数、密度证书及反向谱核对。"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, expm1, factorial, gcd, log, pi, sqrt, tanh
from pathlib import Path
import re


checks = Counter()


def require(label, ok, *data):
    if not ok:
        raise AssertionError((label, *data))
    checks[label] += 1


def dot(x, y):
    return (x & y).bit_count() % 2


def bv(v):
    return sum((x % 2) << i for i, x in enumerate(v))


def bits(x, d):
    return tuple((x >> i) & 1 for i in range(d))


def apply(m, x):
    return bv(dot(row, x) for row in m)


def pulled(m, basis):
    return tuple(bv(dot(x, apply(m, y)) for y in basis) for x in basis)


def shear(m, target, source):
    basis = [1, 2, 4, 8]
    basis[target] ^= 1 << source
    return pulled(m, basis)


def graph(t, magnetic, electric):
    a, b, c = bits(magnetic, 3)
    u, v, w = bits(electric, 3)
    rows = (
        (0, u, v, w),
        (u, 0, c, b),
        (v, c, 0, a),
        (w, b, a, 0),
    )
    order = [t] + [j for j in range(4) if j != t]
    return tuple(bv(rows[order.index(i)][order.index(j)] for j in range(4))
                 for i in range(4))


def cross(m, x):
    return apply(graph(0, m, 0), x << 1) >> 1


def category(m, short=1):
    rank = 4 - (sum(apply(m, j) == 0 for j in range(16)).bit_length() - 1)
    if rank == 2:
        return "B" if apply(m, short) else "A"
    return {0: "C", 4: "D"}[rank]


def plus(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(x, a):
    return tuple(u * a for u in x)


C, A, B, D = [bits(1 << i, 4) for i in range(4)]
coord = dict(zip("CABD", (C, A, B, D)))
unit = (0, 0, 0, 0)
L1 = scale(plus(C, scale(A, -1)), F(1, 8))
Lp = scale(plus(B, D), F(1, 2))
Lm = scale(plus(B, scale(D, -1)), F(1, 2))
K = scale(plus(A, scale(B, -1)), F(1, 8))
d = scale(K, 4)
J1, Jp, Jm = (plus(t, d) for t in (L1, Lp, Lm))
J0 = plus(L1, Lp, Lm, d)
M0, M1, Np, Nm = (plus(t, scale(K, -3)) for t in (J0, J1, Jp, Jm))


def high(m, a):
    if m == 0:
        return M0 if not a else M1
    return Np if not a else Nm if a == m else K


def low(m, a):
    if not m:
        return J0 if not a else J1 if a == 1 else L1
    if a not in (0, m):
        return unit
    if m == 1:
        return Jm if a else Jp
    return Lm if a else Lp


def project(t, m, a, short=1):
    return scale(plus(*(scale(coord[category(graph(t, m, e), short)],
                              (-1) ** dot(e, a)) for e in range(8))), F(1, 8))


def graph_tests():
    all_m = {graph(0, m, e) for m, e in product(range(8), repeat=2)}
    require("轨道大小", Counter(map(category, all_m)) ==
            Counter(C=1, A=7, B=28, D=28))
    moves = ((1, 3), (2, 3), (3, 0), (3, 1), (3, 2))
    for start in all_m:
        orbit, todo = {start}, [start]
        while todo:
            m = todo.pop()
            for i, j in moves:
                m2 = shear(m, i, j)
                if m2 not in orbit:
                    orbit.add(m2)
                    todo.append(m2)
        require("长柱生成轨道", orbit == {m for m in all_m
                                          if category(m) == category(start)})
    for t, m, a in product(range(4), range(8), range(8)):
        p = project(t, m, a)
        require("短长时间投影", p == (high(m, a) if t == 0 else low(m, a)),
                t, m, a, p)
        for r2, r4 in ((0, 0), (1, 0), (1, 1), (F(1, 2), F(1, 4))):
            p1 = (1 - F(r2)) / 8
            val = sum(x * y for x, y in zip(p, (1, r2, r2, r4)))
            want = (p1 + r2 if not a else p1) if not m else (
                (F(r2) + r4) / 2 if not a else
                (F(r2) - r4) / 2 if a == m else 0)
            require("秩基准", val == want, t, m, a)
        for w in ((1, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 1),
                  (1, 1, 1, -1), (5, 4, 2, -1)):
            coefficient = sum(u * v for u, v in zip(p, w))
            require("双向正号", coefficient >= 0)
            if t == 0 and w[0] == 5:
                require("内点覆盖", coefficient > 0)
    require("直和", plus(scale(J1, 8), Jp, Jm) == plus(C, scale(K, 32)))
    require("直和", plus(scale(J1, 8), scale(Jm, 2)) ==
            plus(C, scale(K, 32), scale(D, -1)))
    require("反演", scale(plus(J0, J1, scale(Jp, -1), scale(Jm, -1)), F(1, 2)) == L1)
    for c, a, b in product(range(7), repeat=3):
        if not 0 <= b <= a <= c:
            continue
        for d0 in range(-b, b + 1):
            for h1, hp, hm in ((8, 0, 0), (8, 1, 0), (8, 0, 2), (8, 1, 1)):
                target = plus(scale(J1, h1), scale(Jp, hp), scale(Jm, hm))
                val = sum(x * y for x, y in zip(target, (c, a, b, d0)))
                bound = c + 4 * (a - b) + max(0, -d0)
                require("预算顶点", val <= bound)
                if (hp, hm) == ((1, 1) if d0 >= 0 else (0, 2)):
                    require("预算最优", val == bound)


def cochain_tests():
    for m in range(8):
        a, b, c = bits(m, 3)
        upper = (bv((0, c, b)), bv((0, 0, a)), 0)
        for f, u, v in product(range(8), repeat=3):
            # f 是起点整坐标，u 和 v 是两段跨口量。
            def h(i, x):
                return dot(1 << i, apply(upper, x))

            def g(x, delta):
                return dot(x, apply(upper, delta))

            for i in range(3):
                r = 1 << i
                require("补偿识别",
                        g(f ^ r, u) ^ g(f, u) == h(i, f ^ u) ^ h(i, f))
                require("整圈磁缝", g(f, r) ^ h(i, f) == dot(f, cross(m, r)))
            require("复合周期", g(f, u) ^ g(f ^ u, v) ^ g(f, u ^ v)
                    == dot(u, apply(upper, v)))
    for m, alpha in product(range(8), repeat=2):
        require("半整数奇偶", dot(m, cross(m, alpha)) == 0)
        require("补偿方向", (cross(m, alpha) == 0)
                == (m == 0 or alpha in (0, m)))


def geometry_tests():
    for m in range(3, 60, 2):
        for l in (1, 2):
            j = pow(l, -1, m)
            j += m * (j % 2)
            k = (1 - j * l) // m
            require("奇分母", j * l + k * m == 1 and j % 2 == 0 and k % 2 == 1)
            basis = (1, (m % 2) * 2 + (l % 2) * 8, 4, (j % 2) * 2 + (k % 2) * 8)
            for mu, e in product(range(8), repeat=2):
                g = graph(0, mu, e)
                require("换缝奇偶", pulled(g, basis) == (shear(g, 1, 3) if l == 1 else g))
    for n in range(3, 101):
        N, Q = n * (n * n - 1), 1 + n * n * (n - 1)
        require("整除格", Q**2 - 1 == N * n * (n * n - 2 * n + 2))
        X, q = F(N * 3, 2), 2 * Q
        for l in (0, 2, -2):
            t, x = X / (q + l), X * (q - l) / q
            theta = F(-l, q * q - l * l)
            r, u = x * theta, X * (q - l) / (q * (q + l))
            require("同图节点", (q + l) % 2 == 0 and t + r == u and r - t == -X / q)
            require("斜空间", x - (q + l) * (t + r) == 0
                    and x - (q + l) * (r - t) == 2 * X)
            if l:
                require("二步余数", abs(theta) == F(1, 2 * (Q * Q - 1)))
        for j in range(11):
            w, T = F(j, 40), X / q
            t, r, W = T * (1 + w), -T * w, 2 * X * (1 + w)
            require("相位换基", t + r == T and X - q * (r - t) == W
                    and (r - t) / W == 1 / (2 * q * (1 + w)) - F(1, q))
    for j in range(1, 20):
        t, r = F(2), F(1, j + 4)
        q = 2 * (2 * (j + 4) - 1) * 6
        W, qp = 2 * q * t, q * t / (t - r)
        require("两端配对", qp.denominator == 1 and qp % 2 == 0 and
                qp * (t - r) == W / 2 and W / (2 * qp) + r - t == 0)
    for k in range(3):
        value = F(8)**k - 9 + 8 * F(1, 8)**k
        require("立方曲率", value == (0 if k < 2 else F(441, 8)))
    for r in (1, 8, 64, 512):
        a = F(1, r**2)
        terms = [r**4 * j * a**i * (1 - a)**(3-i)
                 for i, j in enumerate((1, 3, 3, 1))]
        require("移动层误差", terms[1] <= 3 * r**2 and terms[2] <= 3
                and terms[3] == a)


def residues():
    # 每一项先在 C,A,B,D 四个形式变量上验证。
    for parity, m, a, beta in product(range(2), range(8), range(8), range(8)):
        if parity == 0 and beta == 0:
            continue
        short = parity | (beta << 1)
        p, row = project(0, m, a, short), high(m, a)
        if row == K:
            wanted = scale(K, (-1) ** dot(a, cross(m, beta))) if parity else unit
        elif parity:
            wanted = row
        else:
            direction = m if m else a
            delta = 3 if not direction or beta == direction else -1
            wanted = plus(row, scale(K, delta))
        require("有理角反演", p == wanted, parity, m, a, beta, p, wanted)
    for q in range(1, 18):
        for j in range(1, 61):
            for u in range(8):
                for beta in range(1 if q % 2 == 0 else 0, 8):
                    if j % q == 0 and j % 2 == 0:
                        gammas = [0] * 3 if not u else [g for g in range(1, 8)
                                                        if not dot(g, u)]
                        phase_sum = sum((-1) ** (dot(g, beta) * (j // q))
                                        for g in gammas)
                        want = (3 if not u or (j // q) % 2 == 0
                                else 4 * int(beta == u) - 1)
                        require("公共余类", phase_sum == want)
                    if j % q == 0 and j % 2:
                        require("半整数余类", (-1) ** (dot(u, beta) * (j // q)) ==
                                (-1) ** dot(u, beta))
    # 在有限素数集合上精确乘几何级数，不截正测度的尾。
    for n in range(2, 13):
        for nonneg, common in ((F(0), F(1)), (F(5), F(2)), (F(1), F(0))):
            row = nonneg + common
            scale2 = F(1, 2**(4*n))
            for prim in ((3,), (3, 5, 7), (3, 5, 7, 11, 13)):
                c = F(1)
                for p in prim:
                    c *= 1 - F(1, p**(4*n))
                P, Q = c * common, c * (row - scale2 * (row + 3 * common))
                require("除数非负", P >= 0 and Q >= 0)
                require("除数反演", P / c == common and
                        (Q + 3 * P * scale2) / (c * (1 - scale2)) == row)
                for adv in (-1, 3):
                    val = Q / (c * (1 - scale2)) + P * (
                        adv + 3 * scale2 / (1 - scale2)) / c
                    require("偶分母反演", val == row + adv * common)
    for q in range(1, 23):
        for a in range(1, 24):
            if gcd(q, a) != 1:
                continue
            l = pow(a, -1, q) if q > 1 else 1
            j = (a * l - 1) // q
            cols = ((q % 2) + (a % 2) * 14, 2, 4, (l % 2) + (j % 2) * 8)
            for m, e in product(range(8), repeat=2):
                g = graph(0, m, e)
                require("三平面同余", category(pulled(g, cols)) ==
                        category(g, cols[0]) and l * F(a, q) - j == F(1, q))


def kernel_model():
    # h = 128。以各指数值 y 的实际整数重数核对两套长时间反演。
    h = 128
    ranks = (72, 8, 48, 16)
    pair = Counter({1: 1, -1: 1})
    pos = Counter({1: 1, 0: 1, F(-1, 2): 2})
    sigmas = (pair, pos, pair, pair)
    for mu in range(8):
        actual = [Counter() for _ in range(8)]

        def add_orbits(multiplicity, characters, exponent):
            require("轨道次数", multiplicity >= 0 and int(multiplicity) == multiplicity)
            for alpha in characters:
                actual[alpha][exponent] += multiplicity

        if mu == 0:
            for y in (-1, 1):
                add_orbits(1, range(8), y)
                add_orbits(1, [0, 1], y)
            for y, number in (pos + pair).items():
                add_orbits(number, [0], y)
            add_orbits(4, range(8), 0)
            for u in (1, 3, 5, 7):
                add_orbits(1, [a for a in range(8) if dot(a, u) == 0], 0)
            add_orbits(54, [0], 0)
            want = [pair + pair + pos + pair, pair + pair] + [pair] * 6
            sizes = [ranks[0]] + [ranks[1]] * 7
        else:
            add_orbits(1, [0, mu], 1)
            # 翻转双点核的中性及符号本征值不同。
            add_orbits(1, [0], 0)
            add_orbits(1, [mu], -1)
            add_orbits(2, [0], F(-1, 2))
            if mu == 1:
                for y in (-1, 1):
                    add_orbits(1, [0, mu], y)
            add_orbits(16 - 2 - 2 * int(mu == 1), [0, mu], 0)
            add_orbits(48 - 16 - 2, [0], 0)
            want = [Counter() for _ in range(8)]
            want[0] = pos + pair if mu == 1 else pos
            want[mu] = pair + pair if mu == 1 else pair
            sizes = [0] * 8
            sizes[0], sizes[mu] = ranks[2:]
        for a in range(8):
            spec = want[a].copy()
            spec[0] += sizes[a] - sum(spec.values())
            require("长谱实际重数", actual[a] == spec, mu, a, actual[a], spec)
            require("长谱中心", sum(k * v for k, v in spec.items()) == 0)
            require("长谱整圈", not sum(spec.values()) or not cross(mu, a))
        for n in range(25):
            moments = [sum(F(y)**n * num for y, num in row.items()) for row in actual]
            for e in range(8):
                val = sum((-1) ** dot(e, a) * moments[a] for a in range(8))
                cls = category(graph(3, mu, e))
                if n == 0:
                    target = dict(C=h, A=64, B=64, D=32)[cls]
                else:
                    a1, ap, am, ad = [sum(F(y)**n * num for y, num in row.items())
                                      for row in sigmas]
                    target = dict(C=8*a1+ap+am+2*ad, A=ap+am+2*ad,
                                  B=ap+am, D=ap-am)[cls]
                require("逐阶扭迹", val == target, mu, e, n, val, target)
                if n == 2:
                    require("负满秩例", 2 * val == dict(C=47, A=15, B=7, D=-1)[cls])
    for n in range(1, 26):
        a1, ap, am, ad = [sum(F(y)**n * num for y, num in row.items())
                          for row in sigmas]
        k = ad / 4
        for f in (a1+ap+am+k, a1+k, ap+k, am+k):
            require("短时间卷积", f >= k >= 0)
            require("三维原始项", f - F(1, 2**(4*n)) * (f + 3*k) >= 0)
        if n == 1:
            require("一次消去", a1 == ap == am == ad == 0)
    for x in (0.0, .001, .25, .75, 1, 2, 5, 10):
        # 整个满秩迹始终由核给正号。
        aa, bb = (1 + exp(-x))/2, (1 - exp(-x))/2
        require("正半群", aa >= bb >= 0 and abs(aa*aa + bb*bb -
                (1 + exp(-2*x))/2) < 1e-14)
        require("满秩实值", 32 - 2 + 2*bb + 2*exp(-x/2) > 0)
    for y0 in range(1, 10):
        for ya in range(y0+1):
            for yp in range(ya+1):
                l1, lp, lm, delta = yp, F(y0-ya, 2), F(y0-ya, 2), ya-yp
                require("任意PE1", min(l1, lp, lm, delta) >= 0 and
                        l1 + lp + lm + delta == y0 and
                        l1 + delta == ya and l1 == yp)
    for i in range(2, 21):
        for j in range(1, i):
            t, tau = F(i, 5), F(j, 5)
            require("两点微分", 3*(t-tau)/t**4 <= tau**(-3) - t**(-3))
    for s in (F(1, 3), F(1), F(3, 2)):
        for t, r, b in product((F(1, 4), F(3, 2), F(2)), repeat=3):
            den = (t*t + r*r + b*b)**2
            require("真实位移交换", s*t/den == (s*t/r)*r/den)


def inequalities():
    def psi(x):
        return (expm1(-x) + x) / (x*x) if x != 0 else 0.5

    for s in (.25, .5, 1, 3, 6):
        for a, b in product((-.5, -.25, 0, .5, 1, 2), repeat=2):
            lhs = (psi(s*a) + 2*psi(s*b))/3
            rhs = psi(s*(a+2*b)/3)
            require("正号下端", rhs - 1e-12 <= lhs <= psi(-s/2) + 1e-12)
    for a, b, c, delta in product(range(6), range(6), range(6), range(-5, 6)):
        if min(a, b, c) + delta < 0:
            continue
        pos, neg = max(0, delta), max(0, -delta)
        residual = (a-neg, b-neg, c-neg)
        high_rows = (a+delta, b+delta, c+delta, a+b+c+delta)
        require("共同平方和", min(residual) >= 0 and min(high_rows) >= pos and
                sum(residual)+pos+2*neg == high_rows[-1])

    def term(n):
        return (F(550**(n-2), factorial(n) * factorial(3*n-1)) *
                (F(4, 3*n+1) - 1) * F(4 + (-4)**n, 5))

    # 对 n >= 12 用 4**n 盖住矩绝对值，剩余为比率递减的正级数。
    cutoff = 12
    partial = sum(term(n) for n in range(2, cutoff))
    ratio = F(550 * 4, (cutoff+1) * (3*cutoff) * (3*cutoff+1) * (3*cutoff+2))
    initial = F(550**(cutoff-2) * 4**cutoff,
                factorial(cutoff) * factorial(3*cutoff-1))
    tail = initial / (1-ratio)
    require("逆热密度", 0 < ratio < 1 and partial - tail > F(71, 10**6)
            and partial + tail < F(72, 10**6))
    for n in range(2, 20):
        # 三轴 PE81 逆变换与 EC104 归一的系数相符。
        left = F(48, 5) * F(1 - (-4)**(n-1), factorial(n-1) * factorial(3*n+1))
        right = F(4, 3*n+1) * F(4 + (-4)**n, 5 * factorial(n) * factorial(3*n-1))
        require("二次逆变换", left == right)
    for j in range(41):
        v = F(j, 10)
        for x, y, p in ((-4, v/4, v/(16+v)), (1, -v, v/(1+v))):
            require("Hermite矩", p*x+(1-p)*y == 0 and p*x*x+(1-p)*y*y == v)
    for j in range(81):
        z = -4 + F(j, 16)
        require("重合度上端", 0 <= (1-z)*(4+z) <= F(25, 4))
    print("逆热密度乘百万的有理区间在", 71, "与", 72, "之间")


def controls():
    for rho in (1/32, .25, .5, 1):
        v1, v3 = 1/tanh(pi*rho), 1/tanh(3*pi*rho)
        for colors in (1, 3):
            affinity = (2*sqrt(v1*v3)/(v1+v3))**(2*colors)
            require("真紧圆", 0 < affinity < 1)

    def theta(t):
        return sum(exp(-pi*t*j*j) for j in range(-160, 161))

    def log_z(t, dim):
        return -6 * sum(log(1-exp(-2*pi*t*sqrt(sum(i*i for i in v))))
                        for v in product(range(-13, 14), repeat=dim) if any(v))

    def maxwell(x, y, z, j):
        # 只在显示的两个矩形族使用截断，固定 g 和 rho。
        t, g2 = j*x/2, (5/4)**2
        modes = [(a/x, b/y, c/z)
                 for a, b, c in product(range(-13, 14), repeat=3)
                 if (a, b, c) != (0, 0, 0)]
        ans = -6 * sum(log(1-exp(-2*pi*t*sqrt(a*a+b*b+c*c)))
                       for a, b, c in modes)
        for length in (x, y, z):
            v = t * length**2 / (x*y*z)
            ans += 3 * log(theta(g2*v)*theta(v/g2))
        return ans

    for square in (False, True):
        xs = []
        for x in (48, 96):
            logs = [maxwell(x, x if square else 2, 1, j) for j in (1, 2, 3)]
            for j, got in enumerate(logs, 1):
                t = j/2
                want = (3*log(x/t)+log_z(t, 2) if square else
                        log_z(t, 1) + 3*sum(log(theta(t*s)) for s in
                                         ((5/4)**2*2, (4/5)**2*2,
                                          (5/4)**2/2, (4/5)**2/2)))
                require("Maxwell两族", abs(got-want) < 1e-9, square, j, got, want)
            xs.append(exp(2*logs[0]-logs[1]))
            require("严格对数凸", logs[0]+logs[2] > 2*logs[1])
        require("Maxwell热秩", abs(xs[1]/xs[0] - (8 if square else 1)) < 1e-8)
    vals = [1 + 3*F(1, 2)**j for j in (1, 2, 3)]
    require("同形热迹", vals[1]**2 < vals[0]*vals[2])
    # 固定 Ising 链上任意有界端场不能消掉端点正关联。
    for fields in product((-2, 0, 2), repeat=6):
        rows = {(a, b): F(a == b) for a, b in product((-1, 1), repeat=2)}
        for field in fields:
            rows = {(a, c): sum(rows[a, b] * F(2)**(b*c+field*c) for b in (-1, 1))
                    for a, c in product((-1, 1), repeat=2)}
        require("Ising链端点", rows[1, 1]*rows[-1, -1] > rows[1, -1]*rows[-1, 1])


def document():
    root = Path(__file__).resolve().parent
    readme = (root / "README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{SE(\d+[a-z]?)\}", readme)
    wanted = list(map(str, range(1, 49)))
    wanted[6:6] = ["6a", "6b"]
    require("式号", tags == wanted, tags)
    for link in re.findall(r"\]\(([^)\s]+)\)", readme):
        require("本地链接", (root / link.split("#")[0]).is_file(), link)
    for left, right in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}")):
        require("公式定界", readme.count(left) == readme.count(right), left)


if __name__ == "__main__":
    for run in (graph_tests, cochain_tests, geometry_tests, residues, kernel_model,
                inequalities, controls, document):
        run()
    print(f"通过 {sum(checks.values()):,} 项有限检查，含 {checks['本地链接']} 处本地链接")
    for name, count in checks.items():
        print(f"  {name}  {count:,}")

