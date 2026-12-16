#!/usr/bin/env python3
"""H1–H65 的有限算术、核、换基、投影和物理对照。只读同目录稿件。"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import (
    comb, cos, exp, floor, fsum, gamma, gcd, hypot, isqrt, lcm,
    log, pi, prod, sin, sqrt, tanh
)
from pathlib import Path
from random import Random
import re

rng = Random(136)
checks = Counter()
max_error = 0.0


def require(group, condition, *detail):
    if not condition:
        raise AssertionError((group, detail))
    checks[group] += 1


def near(group, x, y, tol=5e-12):
    global max_error
    diff = abs(x - y) / max(1.0, abs(x), abs(y))
    require(group, diff < tol, x, y, diff)
    max_error = max(max_error, float(diff))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def vec(d, m):
    return product(range(m), repeat=d)


def factors(n):
    out = []
    j = 2
    while j * j <= n:
        while n % j == 0:
            out.append(j)
            n //= j
        j += 1
    if n > 1:
        out.append(n)
    return out


def mob(n):
    f = factors(n)
    return (len(set(f)) == len(f)) * (-1) ** len(f)


def div(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def divides(n, k):
    return all(x % n == 0 for x in k)


def ram(j, k):
    return sum(b ** len(k) * mob(j // b) for b in div(j) if divides(b, k))


def coeff(d, j):
    return F(prod(1 - p ** d for p in set(factors(j))), j ** (d + 3))


def audit():
    doc = Path(__file__).resolve().with_name("README.md")
    s = doc.read_text(encoding="utf8")
    tags = re.findall(r"\\tag\{H(\d+[abc]?)\}", s)
    suffixes = {34: ("", "a", "b"), 40: ("", "a"), 64: ("", "a", "b", "c")}
    want = [str(j)+a for j in range(1, 66) for a in suffixes.get(j, ("",))]
    require("文稿", tags == want)
    for target in re.findall(r"\[[^]\n]+\]\(([^)\n]+)\)", s):
        require("文稿", (doc.parent / target).is_file(), target)
    for a, b in ((r"\(", r"\)"), (r"\[", r"\]"),
                 (r"\begin{split}", r"\end{split}"),
                 (r"\begin{cases}", r"\end{cases}")):
        require("文稿", s.count(a) == s.count(b), a, b)
    require("文稿", "；" not in s and "：" not in s)


def divisor_tests():
    for d in (1, 2, 3):
        for j in range(1, 9):
            root = complex(cos(2 * pi / j), sin(2 * pi / j))
            pts = [a for a in vec(d, j) if gcd(j, *a) == 1]
            probes = list(vec(d, min(j, 3))) + [(-j,) * d, (2 * j + 1,) * d]
            for k in probes:
                s = sum(root ** (dot(a, k) % j) for a in pts)
                near("H3 原始中心", s, ram(j, k))
                require("H3 原始中心", abs(ram(j, k)) <= j ** d, k, j)
        for j in range(1, 75):
            a = coeff(d, j)
            c = sum(F(mob(n), n ** 3 * (j // n) ** (d + 3)) for n in div(j))
            require("H36 除数逆", a == c and abs(a) <= F(1, j ** 3))
            y = sum(coeff(d, b) * F(ram(j // b, (0,) * d), (j // b) ** (d + 3))
                    for b in div(j))
            require("H36 除数逆", y == int(j == 1), d, j, y)
            # 用单一原始质量的第 j 个倍频逐项比较 H3 两式。
            for _ in range(5):
                k = tuple(rng.randrange(-9, 10) for _ in range(d))
                lhs = sum(F(ram(b, k), j ** (d + 3)) for b in div(j))
                rhs = F(int(divides(j, k)), j ** 3)
                require("H3 正性反演", lhs == rhs, k, j, lhs, rhs)
        for r in range(1, 4 - d):
            for j in range(1, 40):
                for _ in range(8):
                    m = tuple(rng.randrange(-10, 11) for _ in range(d))
                    k = tuple(rng.randrange(-10, 11) for _ in range(r))
                    if rng.random() < .25:
                        k = (0,) * r
                    # 从低维原始项先求非原始，再按原来的 Ramanujan 和恢复。
                    old = sum(F(ram(b, m) * divides(j, k), j ** (d + 3))
                              for b in div(j))
                    new = sum(F(ram(b, m + k), j ** (d + r + 3)) for b in div(j))
                    require("H33 重新计数", old == new, d, r, j, m, k)
                    # H33 第三式的较低维幂与多维中心反演兼容。
                    old_nu = sum(F(ram(b, k), j ** (d + r + 3)) for b in div(j))
                    require("H33 重新计数",
                            old_nu == F(int(divides(j, k)), j ** (d + 3)))
                    p2 = sum(F(v * v, (1 + i + j) ** 2) for i, v in enumerate(k))
                    a = F(7, 3) + p2 / j ** 2
                    require("H33 重新计数", j ** 2 * a - p2 == j ** 2 * (a - p2 / j ** 2))


def heat(p, a, t):
    r = hypot(p, sqrt(a))
    return 2 * (r + 1 / t) * exp(-t * r)


def radial_tests():
    for _ in range(240):
        a = rng.random() * 8
        p = rng.random() * 5
        t = .1 + 3 * rng.random()
        j = rng.randrange(1, 15)
        near("H2 热变换", heat(p / j, a, j * t), heat(p, j * j * a, t) / j)
        r = hypot(p, sqrt(a))
        for upper in (r - .05, r, r + .05):
            actual = 2 * (max(0, upper - r) + (upper >= r) * r)
            near("H2 闭端原子", actual, 2 * upper * (upper >= r))
    for d in (2, 3):
        sphere = 2 * pi ** (d / 2) / gamma(d / 2)
        # 原始测度取一颗质量平方原子。用 L_d(u)=2u*... 的分段原函数代入 H36。
        for a in (.003, .03125, .25, 1.0):
            for B in (.1, .5, .93, 1., 1.37, 2., 2.8, 3.25):
                nmax = floor(B / sqrt(a))
                direct = 2 * B * sphere / d * fsum(
                    max(0., B * B - n * n * a) ** (d / 2) / n ** (d + 3)
                    for n in range(1, nmax + 1))
                def integral(j):
                    return fsum(
                        2 * max(0., B * B - (j * h) ** 2 * a) ** (d / 2)
                        / (d * j * j * h ** 3)
                        for h in range(1, nmax // j + 1))
                polar = B * sphere * fsum(
                    float(coeff(d, j)) * j * j * integral(j) for j in range(1, nmax + 1))
                near("H36 全零行积分", direct, polar)
                for q in (2, 3, 5):
                    extra = 2 * B * sphere / d * fsum(
                        max(0., B * B - n * n * a) ** (d / 2) / n ** (d + 3)
                        for n in range(q, nmax + 1, q))
                    target = 2 * B / q ** 3 * sphere / d * fsum(
                        max(0., (B/q) ** 2 - n * n * a) ** (d / 2) / n ** (d + 3)
                        for n in range(1, nmax // q + 1))
                    near("H35 素数窗", extra, target)
    # 三维以 da 为质量测度。按 H2 积动量，再与热迹系数比较。
    nconst = 8 * pi * (F(1, 3) - F(1, 5))
    near("H37 连续质量", nconst * gamma(7), 768 * pi)
    for q in (2, 3, 5, 31, 113):
        for t in (.025, .75, 1.):
            near("H37 连续质量", q ** 8 * 768 * pi / (q * q * (q * t) ** 6),
                 768 * pi / t ** 6)


def residues():
    for d in (2, 3):
        for q in (2, 3, 5, 7):
            for j in range(1, 20):
                step = lcm(j, q)
                per_axis = [F(sum(k % j == 0 and k % q == b for k in range(step)), step)
                            for b in range(q)]
                for b in vec(d, q):
                    actual = prod(per_axis[v] for v in b)
                    pred = prod(F(gcd(j, q) * int(v % gcd(j, q) == 0), q * j) for v in b)
                    require("H35 余类密度", actual == pred)
                    if any(b):
                        require("H35 余类密度",
                                per_axis[0] ** d - actual == F(int(j % q == 0), j ** d))
                for h in range(-9, 10):
                    if j % q == 0:
                        require("H35 末轴", j * h % q == 0)
    # 网格投影与有限样本的整数求和，用 0 表示文中的无穷模。
    samples = [(tuple(rng.randrange(-6, 7) for _ in range(3)), rng.random())
               for _ in range(64)]
    for mods in ((1, 2, 4), (5, 3, 2), (0, 4, 1), (1, 0, 0), (0, 0, 0)):
        for _ in range(6):
            b = tuple(rng.randrange(-5, 6) for _ in range(3))
            exact = fsum(w for k, w in samples if all((x - y) % m == 0 if m else x == y
                         for x, y, m in zip(k, b, mods, strict=True)))
            # 17 阶网格在此有限样本上等同于积分。
            transformed = 0j
            for k, w in samples:
                def avg(x, y, m):
                    m = m or 17
                    return sum(complex(cos(u), sin(u)) for r in range(m)
                               for u in [2*pi*((x-y)*r % m)/m]) / m
                transformed += w * prod(avg(*a) for a in zip(k, b, mods, strict=True))
            near("H32 混合模数", transformed, exact)


def dirichlet_point(v, M):
    # 分母不越界的末个连分数收敛分数，控制 |q v-p|。
    n, d = v.numerator, v.denominator
    p0, p1, q0, q1 = 0, 1, 1, 0
    while d:
        a = n // d
        if a*q1 + q0 > M:
            break
        p0, p1 = p1, a*p1+p0
        q0, q1 = q1, a*q1+q0
        n, d = d, n-a*d
    return F(p1, q1)


def estimates():
    # 有限检查时间比较、热尾和固定指数余量。
    for _ in range(450):
        r = 2 + 15 * rng.random()
        s = .1 + 10 * rng.random()
        X = s + 3 + 20 * rng.random()
        x = rng.uniform(s, X)
        v = 10 ** rng.uniform(-5, 1)
        w = rng.uniform(v / (2*r), 2*r*v)
        lhs = v*v*(exp(-s*v) - exp(-x*v))
        rhs = 4*r*r*w*w*exp(-s*w/(4*r)) * (1-exp(-2*r*X*w))
        require("H20 损失转移", lhs <= rhs + 2e-15)
        u = 12 * rng.random()
        R = exp(-u) * (3 - 3 * exp(-u) + exp(-2 * u))
        require("H10 热包络", exp(-u) <= R <= 3 * exp(-u))
        for trans in (1, 2, 3, 4):
            near("H12 四阶差",
                 fsum((-1) ** j * comb(4, j) * (j + 1) ** trans for j in range(5)),
                 24 if trans == 4 else 0)
    for j in range(1, 850):
        a = 2 * ((j - 1)//2)
        n = 4*j + 4
        require("H28 极点", F(n*(j-a), 2*(n-a)) < 2)
        for sign in (-1, 1):
            # 同时检验反射和倒数约束下二次分子的自由度。
            polys = [(a0, a1, a2) for a0, a1, a2 in product((-1, 0, 1), repeat=3)
                     if (a0, -a1, a2) == (sign*a0, sign*a1, sign*a2)
                     and (a2, a1, a0) == (sign*a0, sign*a1, sign*a2)]
            require("H28 极点", polys == ([(z, 0, z) for z in (-1, 0, 1)]
                                           if sign == 1 else [(0, 0, 0)]))
    for n in (1, 2, 3, 4, 17, 1234):
        x = F(n * n + 2, n)
        a, s = F(n + 3, n + 1), F(2, n)
        R1 = a*a + s*s
        u, v = a + s, s - a
        require("H25 倍率", (u*u+v*v)/2 == R1)
        require("H25 倍率", (x*u/(u-v))**2 * a*a == x*x*u*u/4)
        d = n + 1
        N, Q = d*(d*d-1), 1 + d*d*(d-1)
        require("H25 格点", Q**2-1 == N*d*(d*d-2*d+2))
    for _ in range(250):
        u = rng.randrange(1, 30)
        M = 8000*u**3 + 7
        # Dirichlet 的分母上端 M，圆周长度 x=u M。
        x = u * M
        v = F(rng.getrandbits(40), 1 << 40)
        rat = dirichlet_point(v, M)
        j = rat.denominator
        require("H14 节点", abs(v-rat) <= F(1, j*(M+1)))
        if j > u**(17/16):
            require("H14 节点", abs(v-rat) < 1 / (x*u**(1/16)))
    # 512 个错位节点的间隔及 Lagrange 余项幂。
    for u, D in ((2, 3), (7, 150), (11, 408)):
        x = u * (10**7 + D)
        step = 1 / (x*u**(1/16))
        target = F(19937, 234561)
        nodes = []
        for l in range(1, 513):
            a = target + F(8*l*step)
            node = dirichlet_point(a, x//u)
            require("H14 节点", node.denominator > u**(17/16))
            require("H14 节点", abs(a - node) < step)
            nodes.append(node)
        require("H14 节点", min(b - a for a, b in zip(nodes, nodes[1:])) >= 6 * step)
        require("H14 节点", max(nodes) - target <= 4097*step)
    vals = [
        F(31, 10**7) < F(1, 4096), F(3, 10**7) + F(1, 5000) < F(1, 200),
        F(1, 5000) + F(1, 16384) < F(1, 200),
        F(40) + F(1, 2) + 3 == F(87, 2) < F(11, 4) * 16,
        3 * 512 < 2000, 512 * F(1, 16) == 32,
        1 + 2 - F(1, 10) == F(29, 10),
        2 - F(512, 20) < -F(29, 10),
        8 - F(49, 10) == F(31, 10),
        3 * F(17, 8) - 8 == -F(13, 8),
        2 * F(17, 8) - F(49, 10) == -F(13, 20),
        F(17, 8) + 1 - 4 == -F(7, 8),
        3 - 8 * F(16, 33) < 0, 2 - F(49, 10) * F(16, 33) < 0,
        1 - 3 * F(16, 33) < 0, F(33, 8) - F(49, 10) < 0,
        F(29, 10) - 2 - F(1, 16) == F(67, 80) > F(4, 5),
        F(1, 32) * 512 - F(1, 64) * 512 == 8,
        4 - F(49, 10) == -F(9, 10)
    ]
    for i, ok in enumerate(vals):
        require("幂次", ok, i)
    for base in (16, 256, 1024):
        for expo in (1, 3, 11, 20, 400):
            P = max(64**4, base ** expo)
            Q = base
            while Q ** 4 <= P ** 11:
                nxt = min(Q ** 8, P ** 3)
                require("H11 截断递推", nxt >= 64*Q and nxt ** 2 <= Q ** 16)
                Q = nxt
            require("H11 截断递推", Q ** 32 > P ** 87 and Q <= P ** 3)


def near_zero():
    # 两个相反的微小指数，有效重数比中间读数大 30 个十进位量级。
    with localcontext() as ctx:
        ctx.prec = 110
        unit = Decimal(1)
        h = Decimal(10)**54
        for V in map(Decimal, (10, 100, 300, 1000)):
            for c in (Decimal(1), Decimal("0.25"), Decimal("1.75")):
                v = c * V / h.sqrt()
                require("H40 低窗", 2*v < V**(-6))
                def heat0(t):
                    t = Decimal(t)
                    return h / 2 * ((v*t).exp() + (-v*t).exp())
                for t in map(Decimal, (1, 2, 3)):
                    ans = (heat0(t) - h) / V**2
                    require("H40 二阶质量", abs(ans - (c*t)**2 / 2) < Decimal("1e-38"))
                    R = 3 * heat0(t) - 3 * heat0(2*t) + heat0(3*t)
                    require("H10 低窗消去", abs((R-h) / V**2) < Decimal("1e-38"))
                    # 先逐份归零再用相同二次读数会给出不同结果。
                    shifted = (-t*v).exp() * heat0(t)
                    require("H40 首指数平移", abs((shifted-h)/V**2 - ans) > unit)
        for q in (2, 3, 17, 101):
            p = Decimal(q)
            D = Decimal(1 << (q.bit_length() - 1))
            lam = p / D
            x, y, z = p*p, p*p + 1, p*p + 3
            V = x*y*z
            u = x/(p*D)
            W = y*z/D**2
            require("H37 换单位", abs(p**8/V**2*(u*W)**2 - lam**6) < Decimal("1e-90"))
    for _ in range(800):
        R = F(rng.randrange(11, 180), 10)
        Q = F(rng.randrange(1, 25), 40)
        z = F(rng.randrange(1, 20), 7)
        a = F(rng.randrange(1, 40), 5)
        f = F(rng.randrange(1, 40), 13) - a
        upper = R*f + (R-1)*a
        lower = f/R - (1-1/R)*a - (R-1/R)*z*Q
        g = lower + F(rng.randrange(1, 30), 30) * (upper-lower)
        require("H41 压强窗", lower <= g <= upper)
        if f > 2*R*(a+R*z*Q):
            require("H41 压强窗", g >= f / (2*R))
        constant = (R-1)**2/R * a*(a+(R+1)*z*Q)
        linear = (R*f-g)*((1-1/R)*a+(R-1/R)*Q*z) + (g-f/R)*(R-1)*a
        quad = (R+1/R)*f*g - f*f-g*g
        require("H43 双边乘积", (upper-g)*(g-lower) == constant + linear + quad)
    for _ in range(130):
        tau = F(1, 3)
        t = tau + F(rng.randrange(1, 30), 10)
        s = t + F(rng.randrange(1, 55), 10)
        v, w = 1/t**3, 1/s**3
        R = (s-tau)/(t-tau)
        a = (v*v+w*w-(R+1/R)*v*w) / ((R-1)**2/R)
        b = (t-tau)*(s-tau)/(s-t)**2 * (v-w)**2 - v*w
        require("H44 形状下端", a == b)


def twist(e, left, right):
    return (left[0] * dot(e, right[1:]) - right[0]*dot(e, left[1:])) % 2


def dual(alpha, b, c):
    i, j, k = alpha
    return (i, (j + b*i) % 2, (k + c*i) % 2)


def bitclass(alpha, beta):
    return 0 if not any(alpha) else 1 if alpha == beta else 2


def swaps():
    bits = list(vec(3, 2))
    for q in (2, 4, 6, 8, 10, 12, 16, 30):
        for a in range(1, q):
            if gcd(a, q) > 1:
                continue
            l = pow(a, -1, q)
            j = (a*l-1)//q
            for b, c in product((0, 1, 4, q-1), (0, 1, 2, q-1)):
                cols = ((l, -j, 0, 0), (q, -a, -b, -c), (0, 0, 1, 0), (0, 0, 0, 1))
                require("H46 整格", -l*a + q*j == -1)
                for e in bits:
                    e2 = ((e[0]+b*e[1]+c*e[2]) % 2, e[1], e[2])
                    require("H46 电中心", all(twist(e, cols[i], cols[h]) == 0
                                               for i, h in ((1, 2), (1, 3), (2, 3))))
                    require("H46 电中心",
                            tuple(twist(e, cols[0], col) for col in cols[1:]) == e2)
                    for alpha in bits:
                        require("H46 对偶",
                                dot(e, alpha) % 2 == dot(e2, dual(alpha, b, c)) % 2)
                for alpha in bits:
                    beta = (1, b%2, c%2)
                    require("H51 轴向分类",
                            bitclass(alpha, beta) ==
                            bitclass(dual(alpha, b, c), (1, 0, 0)))
    # 奇分母、旁向有电插入时，确有磁背景。
    require("H46 奇分母对照", twist((0, 1, 0), (3, -1, 0, 0), (0, 0, 1, 0)) == 1)
    horizontal = {a for a in bits if any(a[:2])}
    for a in bits:
        reached = {a}
        for _ in range(4):
            for u in list(reached):
                for b, c in vec(2, 2):
                    reached.add(dual(u, b, c))
                    y, x, z = dual((u[1], u[0], u[2]), b, c)
                    reached.add((x, y, z))
        require("H49 六角色", reached == (horizontal if a in horizontal else {a}))
    # 不同中心分量的整基同余，允许互不整除的阶。
    for p in range(2, 15):
        for a in range(1, p):
            if gcd(a, p) != 1:
                continue
            for other in range(1, 14):
                D = lcm(p, other)
                q = 23 * D + (-pow(a, -1, p)) % p
                k = (a*q + 1)//p
                require("H23 有理射线", k*p - a*q == 1 and gcd(k, q) == 1)
                require("H23 有理射线",
                        F(k, q) - F(a, p) == F(1, p*q) and D//p == other//gcd(other, p))
                delta = F(q % other, other)
                for n in (-1, 0, 2):
                    R = F(q//other + n, q) - F(1, other)
                    require("H23 有理射线", R*q == n-delta)
    for q in (2, 3, 5, 7, 13, 43, 103):
        for a in range(1, q):
            l = pow(a, -1, q)
            require("H37 逆元", sorted(b*l % q for b in range(q)) == list(range(q)))
            phase = sum(complex(cos(t), sin(t)) for b in range(1, q)
                        for t in [2*pi*((a*b)%q)/q])
            near("H37 平均", ((q-1) - phase) / q, 1)


def elimination():
    nodes = [F(1, q) for q in (2, 4, 6)]
    for j in (0, 1, 2):
        vals = [x**j for x in nodes]
        high = sum(vals[i] / prod(nodes[i]-u for u in nodes if u != nodes[i])
                   for i in range(3))
        require("H47 三节点", high == int(j == 2))
    for n in range(5, 115):
        delta = F(1, n)
        weights = (F(1), 1/delta-2, 1-1/delta)
        pts = (F(1), delta, 2*delta)
        require("H51 双消元", sum(weights) == dot(weights, pts) == 0)
        require("H51 双消元", dot(weights, tuple(x*x for x in pts))
                == (1-delta)*(1-2*delta))
        t, T = F(7, 5), F(2*n, 3)
        a = (1, -2+t/T, 1-t/T)
        require("H51 双消元", sum(a) == dot(a, (t,T,2*T)) == 0)
        # 原端仿射项随空间改变，新端仿射项随时间改变。
        b = [rng.randrange(-90, 91) for _ in range(3)]
        z = F(0)
        for h, x in enumerate(pts):
            for k, s in enumerate((t, T, 2*T)):
                z += weights[h] * a[k] * (17*x**3 + 238*x**4*s + b[k]*x**2
                                           + (47+3*k)*x + 81*s*s)
        require("H51 双消元", z == (1-delta)*(1-2*delta) * dot(a, b))


def flux():
    bits = list(vec(3, 2))
    zero = bits[0]
    for trial in range(30):
        L = tuple(rng.randrange(40) for _ in range(3))
        D = max(L[1], 2*L[2]-L[1])
        require("H54 正性", D >= max(L[1], L[2]))
        require("H54 正性", 7*(L[0]+3*D) >= 3*(L[0]+L[1]+6*L[2]))
        for alpha in bits:
            actual = []
            for r in bits:
                signed = sum((-1)**dot(beta, r)*L[bitclass(alpha, beta)] for beta in bits[1:])
                if alpha == zero:
                    pred = 7*L[0] if r == zero else -L[0]
                elif r == zero:
                    pred = L[1] + 6*L[2]
                elif dot(alpha, r) % 2 == 0:
                    pred = L[1] - 2*L[2]
                else:
                    pred = -L[1]
                require("H53 七相位", pred == signed)
                actual.append(signed)
            require("H54 最坏余类", min(actual) == -(L[0] if alpha == zero else D))
    # 枚举所有绝对阶，再按奇偶向量合并，实数和虚数都校验。
    for k in (1, 2, 3, 4):
        n = 2**k
        roots = [complex(cos(2*pi*a/n), sin(2*pi*a/n)) for a in range(n)]
        for alpha in bits:
            L = [[0, 0, 0]] + [[rng.random() for _ in range(3)] for j in range(k)]
            M = 1.2
            samples = list(bits) + [tuple(rng.randrange(n) for _ in range(3)) for _ in range(5)]
            raw = []
            for v in vec(3, n):
                if v == zero:
                    continue
                divv = gcd(n, *v)
                order = n//divv
                j = order.bit_length() - 1
                beta = tuple((x//divv) % 2 for x in v)
                raw.append((v, L[j][bitclass(alpha, beta)]/order**2))
            for r in samples:
                actual = M + sum(roots[dot(v, r) % n]*w for v,w in raw)
                expected = M
                for j in range(1, k+1):
                    o = 2**(j-1)
                    if not divides(o, r):
                        continue
                    inner = fsum((-1)**(dot(beta, r)//o) * L[j][bitclass(alpha, beta)]
                                 for beta in bits[1:])
                    expected += 2**(3*(j-1)-2*j) * inner
                near("H55 二次幂模数", actual, expected)
        # 电通量均分的正模型。检验所有模数的余类非负与边缘兼容。
        for alpha in bits:
            for r in vec(3, n):
                val = F(1, 8)
                for j in range(1, k+1):
                    o = 2**(j-1)
                    if divides(o, r):
                        val += F(o**3, 8*(2**j)**8) * (7 if divides(2*o, r) else -1)
                require("H55 正模型", val > 0)


def equal_axes():
    # 真实周期基，旧列为 (T_q,X,Y,W)。四份的新空间和电角色完全相同。
    chi = (1, 1, 0)
    for q in (1, 2, 4, 6):
        old = ((F(7, q), F(13, q), 0, 0), (0, 13, 0, 0),
               (0, 0, 13, 0), (0, 0, 0, 17))
        rows = ((1, 0, 0, 0), (q, -1, 0, 0), (0, -1, 1, 0), (0, 0, 0, 1))
        changed = []
        for row in rows:
            t, x, y, z = [dot(row, u) for u in zip(*old)]
            changed.append((x+y, t, y-x, z))
        require("H56 斜切", changed == [(F(13,q), F(7,q), -F(13,q), 0),
                                   (0, 7, 0, 0), (0, 0, 26, 0), (0, 0, 0, 17)])
        require("H56 斜切", tuple(twist(chi, rows[0], r) for r in rows[1:]) == (1,0,0))
        require("H56 斜切", all(twist(chi, i, j) == 0 for i,j in product(rows[1:], repeat=2)))
    for k in (1,2,3,4,5):
        require("H58 五个节点", 120 % k == 0 and 120//k % 2 == 0)
    nodes = [F(1,q) for q in (2, 4, 6)]
    coeffs = [prod((1-y)/(x-y) for y in nodes if x != y) for x in nodes]
    for power in (0, 1, 2):
        require("H59 插值", dot(coeffs, [x**power for x in nodes]) == 1)
    # 在 p=1+w 逐项二项展开检查三重零。比较未展开与已除因子的多项式。
    poly = {60:F(1), **{int(60*x):-c for x,c in zip(nodes, coeffs)}}
    require("H59 插值", min(poly) >= 1)
    series = [sum(v*comb(k,j) for k,v in poly.items()) for j in range(61)]
    require("H59 插值", series[:3] == [0,0,0])
    for p in (F(0), F(1,2), F(21,22), F(1), F(10001,10000), F(7,5), F(2)):
        before = sum(v*p**k for k,v in poly.items())
        after = (p-1)**3 * sum(v*(p-1)**j for j,v in enumerate(series[3:]))
        require("H59 插值", before == after)
    for _ in range(120):
        ps = [F(rng.randrange(20,151), 100) for _ in range(15)]
        moments = [sum(p*(1-p)**j for p in ps) for j in (2,4)]
        third = sum(p*abs(1-p)**3 for p in ps)
        require("H58 三阶核", third**2 <= prod(moments))
        bits = list(vec(3, 2))
        M = [rng.randrange(50) for alpha in bits]
        one, two, parity = [sum(m*(dot(b, alpha)%2) for m,alpha in zip(M, bits))
                            for b in ((1,0,0), (0,1,0), (1,1,0))]
        require("H57 联合正性", 2*sum(M) - one-two-parity == 2*(M[0]+M[1]))
        L = [rng.randrange(50) for j in range(3)]
        D = max(L[1], 2*L[2]-L[1])
        require("H57 联合正性", 7*(L[0]+D) >= L[0]+L[1]+6*L[2])
        marked = sum((-1)**dot(chi,a)*L[bitclass(a,(1,0,0))] for a in bits)
        require("H56 符号", marked == L[0]-L[1])
        R = 2*D + rng.randrange(10)
        energy = L[0]+D + 3*R/2
        need = energy/3 + 4*(L[0]+L[1]+6*L[2])/42
        require("H57 系数", energy-R >= need-1e-12)
    # 高重数正谱用同一组插入符号，验证裸三阶绝对和的 Cauchy 上端。
    with localcontext() as ctx:
        ctx.prec = 100
        for hpower in (18, 36, 54):
            h = Decimal(10)**hpower
            v = Decimal(5)/h.sqrt()
            p = (-v).exp()
            diff = p**60 - sum(Decimal(c.numerator)/Decimal(c.denominator) * p**int(60*x)
                               for c,x in zip(coeffs,nodes))
            require("H59 微小指数", h*abs(diff) < Decimal(10)**8 / h.sqrt())


def small_shear():
    def mult(A, B):
        return tuple(tuple(dot(a, b) for b in zip(*B)) for a in A)
    def diag(x, y):
        return ((x, F(0)), (F(0), y))
    def slope(x):
        return ((F(1), x), (x, F(1)))
    def stretch(f, sig):
        a, b = (f+1)/2, sig*(f-1)/2
        return ((a,b), (b,a))
    for r in list(range(4, 101)) + [1024, 3125]:
        k, s = F(1,r), 1-F(1,r)
        eta = k*(1-s*s)/(s*(1-k*k))
        factors7 = [
            diag(1/(s*(1-k*k)), 1), diag(1,1/(1-k*k*s*s)),
            stretch(1+k, 1), stretch(1-k, -1), diag(s,1),
            stretch(1-k*s, 1), stretch(1+k*s,-1)]
        M = diag(1,1)
        for A in factors7:
            M = mult(M, A)
        require("H62 七段剪切", M == ((1,eta),(0,1)))
        require("H62 七段剪切", mult(M, diag(1,1/eta)) == ((1,1),(0,1/eta)))
        scales = [1/(s*(1-k*k)), 1/(1-k*k*s*s), 1+k, 1-k, s, 1-k*s, 1+k*s]
        require("H62 七段剪切", sum(abs(x-1) for x in scales) <= 10*k)
        require("H62 七段剪切", slope(k) == mult(factors7[2], factors7[3]))
    b = list(vec(3, 2))
    reached = {(0,1,1), (1,0,0), (0,1,0), (0,0,1)}
    for _ in range(2):
        for i,j,k in list(reached):
            reached.add((i,i^j,k))
            reached.add((i,j,i^k))
    require("H63 七插入", reached == set(b[1:]))
    for _ in range(180):
        C0, Cp, Ct = (F(rng.randrange(50), 9) for _ in range(3))
        total, R = C0+Cp+6*Ct, Cp+3*Ct
        marked = C0-Cp
        for a in b:
            val = (total + sum((-1)**dot(a,e)*marked for e in b[1:]))/8
            require("H61 电通量反演", val == (total-7*R/4 if a == (0,0,0) else R/4))
        test = F(rng.randrange(40), 5)
        left = C0+3*Ct-F(3,7)*total-test/7
        require("H60 系数", 7*left == 4*C0-3*Cp+3*Ct-test)
        require("H60 系数", 7*left == 4*(total-7*R/4)-test)


def windows():
    # H65 对每个正有理端点窗严格满足 H64，普通测度 dN=E^5 dE/120。
    for j in range(1, 90):
        a, b = F(j-1, j+1), F(j+3, j)
        mass = (b**6-a**6)/720
        M0, M1 = F(0), mass/7
        L0, Lp, Lt = F(0), M1/256, M1/256
        R = 4*M1
        require("H64 测度", 0 <= R == 4*mass/7)
        for v in (M0+7*L0, M0-L0, M1+Lp+6*Lt, M1+Lp-2*Lt, M1-Lp):
            require("H64 测度", v >= 0)
        require("H65 取等", 3*M1 == 3*mass/7 and
                8 * F(2,5) / (3 * 768) == F(1,720))
        for q in (2,4,6,12,34):
            target = ((q*b)**6-(q*a)**6)/720 * F(4,7)
            require("H64a 电通量窗", target >= R/q**2)
        z, tau = b, a + F(1,500)
        require("H65 压强倍率", 3*(z-tau) <= z*((z/tau)**3-1))
        for sign in (1, -1):
            require("H65 压强倍率",
                    3*(z-tau)/z**4 <= abs(1/tau**3+sign/z**3))
    for n in (2, 4, 12, 10**22, 10**52):
        a2 = F(2, 7*n)
        require("H65 整数群", 2*n + 7*(n//2+n//2) == 9*n)
        require("H65 整数群", 7*n*a2 == 2 and 3*n*a2/2 == F(3,7))
    for d in (1, 2):
        for D in (2, 4, 8, 64, 512):
            R, U = 7, 11
            high = F(D**3 * R**d * U, R**d * D)
            require("H34b 高温", high == D**2 * U)
            a, p, t = 4.7, 1.9, .35
            near("H34b 高温", heat(p, a, t/D), D*heat(p/D, a/D**2, t))
    for x in (4, 12, 80, 200, 1000):
        for y in (3, x, x*x):
            V = x*y
            v = F(1,V**6)
            require("H34a 缩短", v/(2*x) >= F(1,2*V**7))
            require("H40a 回配", V//max(x,y) * F(1,V) == F(1,max(x,y)))


    # 单位电位在任意分母下保持，原始测度的一颗原子直接按余类密度核对。
    for q in range(1, 40):
        a = max(1, q-1)
        l = pow(a, -1, q) if q != 1 else 1
        j = (a*l-1)//q
        first, other = (l,-j,0,0), (q,-a,0,0)
        require("H64b 奇偶分母", twist((1,0,0), first, other) == 1)
        require("H64b 奇偶分母", twist((1,0,0), other, (0,0,1,0)) == 0)
        for m in range(1, 24):
            for b in range(min(q, 7)):
                recovered = F(sum(ram(d,(b,)) for d in div(gcd(q,m))), q*m*m)
                direct = F(gcd(q,m)*int(b % gcd(q,m) == 0), q*m*m)
                require("H64b 单位余类", recovered == direct)
            require("H64c 单位反演",
                    sum(F(mob(d),m*m) for d in div(m)) == int(m==1))
            require("H64c 单位反演", ram(q,(1,)) == mob(q))


def theta(s):
    return 1 + 2*fsum(exp(-pi*s*n*n) for n in range(1, 1 + int(10/sqrt(s))))


def controls():
    for b in (1, 3):
        a, c = 1/tanh(pi/32), 1/tanh(3*pi/32)
        require("紧 U(1)", (2*sqrt(a*c)/(a+c))**(2*b) < 1)
    for s in (.0001, .01, .5, .75, 1, 2, 4, 100, 800):
        near("Maxwell 通量", theta(s), theta(1/s)/sqrt(s))
    # 整数电磁通量六维格点，能量单位 pi Z=1，g=1。
    for x in (64, 128, 256, 512, 1024):
        sq = Counter(j*j for j in range(-isqrt(x), isqrt(x)+1))
        count = Counter({0: 1})
        for _ in range(6):
            nxt = Counter()
            for a, n in count.items():
                for b, m in sq.items():
                    if a+b <= x:
                        nxt[a+b] += n*m
            count = nxt
        shell = sum(n for s,n in count.items() if x/2 < s <= x)
        require("Maxwell 全零行", abs(shell/x**3 - 7*pi**3/48) < .2, x, shell)
        require("Maxwell 全零行", shell > x**(6/5))
    for rho in (.4, .75, 1.3):
        def logz(r):
            return -6 * fsum(log(1-exp(-2*pi*r*hypot(i,j)))
                             for i,j in product(range(-18, 19), repeat=2) if i or j)
        require("Maxwell 方盒", (64/27)*exp(logz(rho)+logz(3*rho)-2*logz(2*rho)) > 1)
        for g in (.7, 1, 1.6):
            Y, Z = 2, 3
            def flux_factor(x, y):
                return prod((theta(rho*g*g*l*l/(y*Z)) * theta(rho*l*l/(g*g*y*Z)))**3
                            for l in (x,y,Z))
            x = 10**4
            near("Maxwell 方盒", flux_factor(x, x) / (x/(rho*Z))**3, 1.)
            fixed = prod((theta(rho*g*g*s) * theta(rho*s/(g*g)))**3 for s in (Y/Z,Z/Y))
            near("Maxwell 固定横长", flux_factor(x, Y), fixed)
    for E in (.03, .5, 1., 2., 8.):
        z = [1 + 2*exp(-E*j) for j in (1, 2, 3)]
        require("四维共形", z[0]*z[2] > z[1]**2)
    for c in (.14, .7, 1.):
        for R in (8, 16, 64):
            alpha = exp(-(c*R)**2 / 72)
            near("固定短边 Ising", alpha**(-2/3), exp((c*R)**2/108))


if __name__ == "__main__":
    for test in (audit, divisor_tests, radial_tests, residues, estimates,
                 near_zero, swaps, elimination, flux, equal_axes, small_shear, windows, controls):
        test()
    for name, count in checks.items():
        print(f"{name}  {count:,}")
    print(f"通过 {sum(checks.values()):,} 项，最大归一误差 {max_error:.4g}")

