#!/usr/bin/env python3
"""第 137 轮的独立有限核对。只读当前目录的 README，不调用上游程序。"""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, exp, factorial, gcd, isqrt, log1p, pi, sin, sqrt, tanh
from pathlib import Path
import re

COUNT = 0


def check(condition, *state):
    global COUNT
    COUNT += 1
    if not condition:
        raise AssertionError(state)


def parity(x, y):
    return (x & y).bit_count() & 1


def chi(x, y):
    return 1 - 2 * parity(x, y)


def vector(entries):
    return sum((x & 1) << i for i, x in enumerate(entries))


def cross(m, b):
    return vector(parity(b, j) for j in magnetic_rows(m))


def magnetic_rows(m):
    x, y, z = (m >> j & 1 for j in range(3))
    return (z << 1 | y << 2, z | x << 2, y | x << 1)


def graph(m, e):
    return (e << 1,) + tuple((v << 1) | (e >> j & 1)
                             for j, v in enumerate(magnetic_rows(m)))


GRAPHS = {graph(m, e): (m, e) for m, e in product(range(8), repeat=2)}


def act(rows, x):
    return vector(parity(row, x) for row in rows)


def congruence(rows, cols):
    return tuple(vector(parity(col, act(rows, v)) for v in cols) for col in cols)


def fundamental(rows, target, origin):
    cols = [1, 2, 4, 8]
    cols[target] ^= cols[origin]
    return congruence(rows, cols)


def rank(rows):
    span = {0}
    for row in rows:
        span |= {x ^ row for x in span}
    return len(span).bit_length() - 1


def label(rows, short=1):
    if not any(rows):
        return 'C'
    if rank(rows) == 4:
        return 'D'
    return 'A' if not act(rows, short) else 'B'


KERNEL = dict(C=80, A=40, B=16, D=8)
M0, M1, NP, NM, K = 24, 8, 15, 7, 3
Y0, YPAR, YPERP = 33, 17, 5


def inverse(values):
    return [F(sum(chi(a, e) * x for e, x in enumerate(values)), 8) for a in range(8)]


def constant_and_orbits():
    # 两个空间、两个分母。斜率、截距都可任意大。
    for x, xp, slope, constant in product(range(1, 5), range(1, 6),
                                          (13, -9, 10**24), (0, 10**80)):
        left = [constant + F(xp, q) * x * slope for q in (2, 4)]
        right = [constant + F(x, q) * xp * slope for q in (2, 4)]
        check(left == right and 4 * (left[0] - left[1]) == x * xp * slope)
    for k in range(1, 34):
        # 从末端 D_k 和各步误差准确恢复首项。
        error = [(-1)**j * (1 + j % 7) for j in range(k)]
        d = 2*k - 1
        for e in error:
            d = 16*d + e
        recovered = F(d, 16**k) - sum(F(e, 16**(j+1)) for j, e in enumerate(error))
        check(recovered == 2*k-1)

    check(len(GRAPHS) == 64)
    ranks = Counter()
    for rows, (m, e) in GRAPHS.items():
        r = rank(rows)
        check(r == (4 if parity(m, e) else 2 if m or e else 0))
        ranks[r] += 1
    check(ranks == {0: 1, 2: 35, 4: 28})
    unseen = set(GRAPHS)
    orbits = {}
    while unseen:
        original = unseen.pop()
        queue = deque([original])
        seen = {original}
        while queue:
            r = queue.popleft()
            for target in (1, 2, 3):
                for origin in range(4):
                    if target == origin:
                        continue
                    rr = fundamental(r, target, origin)
                    check(rr in GRAPHS and label(rr) == label(original))
                    if rr not in seen:
                        queue.append(rr)
                        seen.add(rr)
        unseen -= seen
        check(label(original) not in orbits)
        orbits[label(original)] = len(seen)
    check(orbits == dict(C=1, A=7, B=28, D=28))

    # 固定真实时间 Z 及改读为长时间 X 后的 Fourier 表。
    for m in range(8):
        v = inverse([KERNEL[label(graph(m, e))] for e in range(8)])
        target = [(M0 if a == 0 else M1) if not m else
                  (NP if not a else NM if a == m else K) for a in range(8)]
        check(v == target, m, v)
        v = inverse([KERNEL[label(graph(m, e), short=2)] for e in range(8)])
        if not m:
            target = [Y0, YPAR] + [YPERP]*6
        else:
            vbase = KERNEL['A' if m == 1 else 'B']
            target = [(vbase+8)//2 if not a else (vbase-8)//2 if a == m else 0
                      for a in range(8)]
        check(v == target, m, v)
    old = [0]+[1]*7  # H65 以 C=7 作单位。
    for e in range(1, 8):
        signed = sum(chi(e, a)*v for a, v in enumerate(old))
        check(signed == -1 and (1-2*4+9)*signed < 0)
    print("PE2–5, PE10, PE16–19   ranks", dict(ranks), "long-row orbits", orbits)


def cut_check():
    def ell(k, n):
        return k // n

    def g(k, p, n):
        return ell(k+p, n)-ell(k, n)

    # 真实截口。允许逆向、跨多圈、不同选择的基点。
    for n in range(2, 9):
        for k, p, r in product(range(n), range(-n-2, n+3), range(-n, n+1)):
            check(g(k, p, n) + g(k+p, r, n) == g(k, p+r, n))
            check(g(k+1, p, n) - g(k, p, n) == g(k+p, 1, n)-g(k, 1, n))
            check(g(k, n, n) == 1 and g(k, 2*n, n) % 2 == 0)
    for n, m in ((3, 4), (5, 3), (4, 7)):
        for k, j, p, q in product(range(n), range(m), range(-n, n+1), range(-m, m+1)):
            # 交换两方向补偿后，在两向边的差都是顶点 d(g_b g_j)。
            u, v = g(k, p, n), g(j, q, m)
            dx = (g(k+p, 1, n)-g(k, 1, n))*v
            dy = (g(j+q, 1, m)-g(j, 1, m))*u
            check(dx == g(k+1, p, n)*v-u*v and dy == g(j+1, q, m)*u-u*v)
    for j in range(5):
        check(sum((-1)**k * comb(4, k)*(k+1)**j for k in range(5))
              == (0 if j < 4 else 24))
    print("PE12   all cut, inverse, carry and mixed-coboundary identities passed")


def angular_check():
    cases = 0
    for q in range(1, 10):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            l = pow(a, -1, q) if q != 1 else 0
            j = (a*l-1)//q
            check(a*l-q*j == 1)
            for b, c in product(range(2), repeat=2):
                beta = vector((a, b, c))
                d = vector((q, -a, -b, -c))
                basis = [vector((l, -j, 0, 0)), d, 4, 8]
                for m in range(8):
                    values = []
                    for e in range(8):
                        form = graph(m, e)
                        changed = congruence(form, basis)
                        check(changed in GRAPHS)
                        check(label(changed, short=2) == label(form, short=d))
                        if q % 2 == 0 and not m:
                            check(GRAPHS[changed] == (0, e ^ parity(e, 2*b+4*c)))
                        values.append(KERNEL[label(changed, short=2)])
                    for alpha, got in enumerate(inverse(values)):
                        if not m:
                            base = M0 if not alpha else M1
                            expected = base if q % 2 else base+(3*K if alpha in (0, beta) else -K)
                        elif alpha in (0, m):
                            base = NP if not alpha else NM
                            expected = base if q % 2 else base+(3*K if beta == m else -K)
                        else:
                            expected = chi(alpha, cross(m, beta))*K if q % 2 else 0
                        check(got == expected, q, a, b, c, m, alpha, got, expected)
                        cases += 1
    print("PE20–21   exact angle/sector cases", cases)


def mobius(n):
    res = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            res *= -1
            if n % p == 0:
                return 0
        p += 1
    return res if n == 1 else -res


def divisors(n):
    return [j for j in range(1, n+1) if n % j == 0]


def dilate(source, n, which):
    return sum((F(which(d), d*d)*source[n//d] for d in divisors(n)), F(0))


def convolution_check():
    end = 120
    pk = [(n*n+7*n+3) % 9 for n in range(end+1)]
    k = [dilate(pk, n, lambda d: d % 2) for n in range(end+1)]
    for n in range(1, end+1):
        check(dilate(k, n, lambda d: (d % 2)*mobius(d)) == pk[n])
    for seed in (1, 4, 6, 9):
        qf = [(seed*n**3+2*n+1) % 17 for n in range(end+1)]
        f = [dilate(qf, n, lambda d: 1)+dilate(pk, n, lambda d: 3*(d % 2 == 0))
             for n in range(end+1)]
        for n in range(1, end+1):
            primitive = sum(F(mobius(d), d*d)*(f[n//d] + (0 if d % 2 else 3*k[n//d]))
                            for d in divisors(n))
            check(primitive == qf[n])
            lower, a = F(0), 2
            while n % a == 0:
                lower += 3*F(k[n//a], a*a)
                a *= 2
            check(f[n] >= lower)

    # 检查正分布回推，用有限群相位直方图，避免浮点相消。
    for q in range(2, 13):
        for nums in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 3, 0), (-1, 2, -3)):
            beta = vector(nums)
            def integer_product(g):
                return sum(nums[i]*(g >> i & 1) for i in range(3))
            points = Counter(sum(a*v for a, v in zip(nums, p)) % q
                             for p in product(range(q), repeat=3))
            check(len(points) == q and set(points.values()) == {q*q})
            for u in range(8):
                gammas = [v for v in range(1, 8) if not parity(u, v)] if u else [0]*3
                check(len(gammas) == 3)
                for r in range(1, 2*q+1):
                    sign = (3 if q % 2 or (2*r//q) % 2 == 0 or not u or u == beta else -1)
                    if 2*r % q:
                        # 剩余相位的平均值为零。只需对经过乘法映射后的子群求和。
                        order = q//gcd(2*r, q)
                        check(order > 1)
                        hist = Counter((2*r*p) % q for p in range(q))
                        check(len(hist) == order and len(set(hist.values())) == 1)
                    else:
                        residues = [(r*integer_product(v)) % q for v in gammas]
                        check(all(2*j % q == 0 for j in residues))
                        check(sum(1 if j == 0 else -1 for j in residues) == sign)
            for m, alpha in product(range(1, 8), repeat=2):
                if alpha == m:
                    continue
                shift = cross(m, alpha)
                for j in (1, 3, 5, 7, 9, 15, 21, 27):
                    if j % q == 0:
                        check(q % 2 == 1)
                        check((-1)**((j//q)*integer_product(shift)) ==
                              chi(alpha, cross(m, beta)))
                    else:
                        check(q//gcd(j, q) > 1)
    for base in (M0, M1, NP, NM):
        check(256*base > base+3*K)
    print("PE22–24   exact positive dilations through energy", end, "and residues to 12")


def root_check():
    for t, z, zp in combinations([F(x, 5) for x in range(1, 13)], 3):
        r = (zp-t)/(z-t)
        for q in (F(0), F(1, 23), F(4)):
            b = t**-3 + q*t
            # 三次幂两支和一根仿射支。
            for v, w in [(sgn*z**-3, sgn*zp**-3) for sgn in (1, -1, 4)] + [
                    (q*z, q*zp), (-q*z, -q*zp)]:
                a, c = v+b+q*(z-t), w+b+q*(zp-t)
                check(a/r <= c <= r*a, t, z, zp, q, v)
                # 上下两距乘积。加反号后消掉所有一次项。
                def distances(f, g):
                    return (g-f+(1-1/r)*(f+b)+(r-1/r)*q*(z-t))*(
                            (r-1)*(f+b)-g+f)
                identity = (r+1/r)*v*w-v*v-w*w+(r-1)**2/r*b*(b+(z+zp-2*t)*q)
                check(distances(v, w)+distances(-v, -w) == 2*identity)
    for size in (1, 3, 41, 1000003):
        for z in (F(1, 2), F(1), F(3), F(32)):
            a = F(1, 4*size)*z**-3
            second = 4*size**2*a*a
            check(8*second == 2*z**-6 and 8*second/z**2 == 2*z**-8)
            for e in range(8):
                total = sum(chi(e, alpha)*4*size**2 for alpha in range(8))
                check(total == (0 if e else 32*size**2))
    # 模型在移动压力尺度上的因子。E^(6j-1) 的测度按 d 放大后多乘 d^(-6j)。
    for j in range(1, 7):
        check(sum(F(mobius(d), d**(8*j)) for d in range(1, 97)) > F(9, 10))
    for p in (F(x, 10) for x in range(1, 21)):
        check(1-(3*p-3*p*p+p**3) == (1-p)**3)
    print("PE7–8, PE25–35   exact pressure signs, paired products and integer spectra")


def bernstein_on_interval(poly, lo, hi):
    n = len(poly)-1
    powers = [sum((poly[j]*comb(j, k)*lo**(j-k)*(hi-lo)**k
                   for j in range(k, n+1)), F(0)) for k in range(n+1)]
    return [sum((powers[k]*F(comb(i, k), comb(n, k)) for k in range(i+1)), F(0))
            for i in range(n+1)]


def check_fourth():
    lam = F(19, 22)
    cutoff = 14
    poly = [F(0)]*(cutoff+1)
    for n in range(2, cutoff+1):
        def radial(j):
            return F(factorial(2*j+1)*comb(2*n+j-1, j)*factorial(3*n-1),
                     factorial(3*n+2*j-1))
        b = lam**2-2*lam*radial(1)+radial(2)
        check(b == lam**2-8*lam/(3*n+1)+F(40*(2*n+1), (3*n+1)*(3*n+2)*(3*n+3)))
        poly[n] = -10**6*b*F(504**(n-2), factorial(n)*factorial(3*n-1))
    poly[0], poly[1] = F(-228+4*489), F(1530-3*489)
    poly[2] -= 489
    first = F(4*10**6*504**13*4**15, factorial(15)*factorial(44))
    ratio = F(2016, 16*45*46*47)
    tail = first/(1-ratio)
    check(ratio < F(1, 2) and tail < F(1, 10**6))
    boxes = [(F(-4), F(1), 0)]
    cert = []
    while boxes:
        lo, hi, level = boxes.pop()
        coeffs = bernstein_on_interval(poly, lo, hi)
        if min(coeffs) > F(1, 10**6):
            cert.append((level, min(coeffs)))
            continue
        check(level < 14, lo, hi)
        mid = (lo+hi)/2
        boxes.extend([(lo, mid, level+1), (mid, hi, level+1)])
    check(F(4)-F(228, 489) == F(576, 163) < 4)
    # 对 P40 本身直接计算平方密度证书，无需通过 chord 的推论。
    def value(y):
        return -sum(poly[j]*y**j for j in range(2, cutoff+1))-489*y*y
    p40 = (4*value(1)+value(-4))/5
    check(p40+tail < -228)
    print("PE36–39   Bernstein pieces", len(cert), "depth", max(x[0] for x in cert),
          "certified minimum >", float(min(x[1] for x in cert)-tail),
          "P40 scaled signed density", float(p40))


def permutation_example():
    # 由实际商集上的平移构造轨道，不先写入目标角色重数。
    G = tuple(range(8))
    short = 4
    trivial, regular = G, (0,)
    def two_point(alpha):
        return tuple(x for x in G if not parity(alpha, x))

    def trace(orbit_list):
        out = [0]*8
        for h in orbit_list:
            cosets = sorted({min(x ^ y for y in h) for x in G})
            images = [tuple(min(x ^ g ^ y for y in h) for x in cosets) for g in G]
            check(all(sorted(im) == cosets for im in images))
            for g, im in enumerate(images):
                out[g] += sum(x == z for x, z in zip(cosets, im))
        return out

    for m in range(8):
        if m == 0:
            active = 5*[regular] + 12*[two_point(short)] + 16*[trivial]
            zero = 12*[(0, u) for u in G if parity(short, u)]
        elif m == short:
            active, zero = 16*[two_point(m)]+8*[trivial], []
        else:
            active, zero = 4*[two_point(m)]+8*[trivial], 24*[two_point(m)]
        signed = trace(active)
        counts = [2*a+b for a, b in zip(signed, trace(zero))]
        for e in G:
            r = graph(m, e)
            check(signed[e] == KERNEL[label(r, 1 << 3)], m, e, signed)
            check(counts[e] == {0: 352, 2: 80, 4: 16}[rank(r)], m, e, counts)
            check(0 <= signed[e] <= signed[0] <= 80)
            check(0 <= counts[e] <= counts[0] <= 352)
        for a, n in enumerate(inverse(counts)):
            expected = ((114 if not a else 34) if not m else
                        (48 if not a else 32 if a == m else 0))
            check(n == expected)
            if m and n:
                check(not cross(m, a))
    print("finite low-window permutations   (h, H2, H4)/n = (352, 80, 16)")


def enhanced_pressure():
    check(Y0+7*YPAR == KERNEL['C']+24*K)
    # P3 在每个变量逐级取等的压力族。x、y 两轴均参与相对界。
    for x, y, tau in product((2, 3, 5, 9), (2, 4, 7, 13), (F(1, 2), F(1), F(2))):
        a, c, d = F(1, x*x), F(1, y*y), 1/(tau*tau)
        for p, q, r in product((0, 1, 4), repeat=3):
            pressure = p*(a+c+d)+q*(a*c+a*d+c*d)+r*a*c*d
            slope = p*(a+c)+q*a*c
            envelope = (a/d + c/d - a*c/(d*d))*pressure
            check(slope <= envelope <= 2*tau*tau*pressure/min(x, y)**2)
            for stretch in (1, 2, 5, 9):
                v = tau*stretch
                shifted = slope+(p+q*(a+c)+r*a*c)/(v*v)
                check(v*v*(shifted-slope) == tau*tau*(pressure-slope))
    # 逐根真实减法、七份重复和有限盒解析例。
    for h, r2, r4 in product((64, 92, 400), range(0, 33, 4), range(0, 33, 4)):
        if r4 > r2:
            continue
        n0, n1 = F(h+7*r2, 8), F(h-r2, 8)
        check(n0+7*n1 == h)
        check(F(r2+r4, 2)+F(r2-r4, 2) == r2)
        # PE49 饱和分配与正投影。
        charge = [n0]+[n1]*7
        check(all(sum(chi(e, a)*c for a, c in enumerate(charge)) == r2
                  for e in range(1, 8)))
    for t, z, zp in combinations([F(x, 7) for x in range(1, 10)], 3):
        r = (zp-t)/(z-t)
        for q in (F(0), F(1, 11)):
            b = t**-3 + q*t
            lower = -(z**-3 + q*z)
            high = b+(z+zp-2*t)*q
            check((r-1)*high == (r-1)*b + (r*r-1)*(z-t)*q)
            for mult in (1, -1, 4):
                f, g = mult/z**3, mult/zp**3
                d = r*g-f+(r-1)*high
                check(d >= 0 and f >= lower)
                check(f*f-r*r*g*g <= 2*f*(r-1)*high-2*lower*d)
    # PE43 各档放大界和累计代价，不指定未证明的统一层号。
    for k in range(2, 42):
        for z in (F(6, 5), F(3, 2), F(5), F(17)):
            t = F(1)
            prod_r, error, shifted_cost = F(1), F(0), F(0)
            envelope = F(2, 4**k)
            for j in range(k):
                tj = 2**j*z
                left = max(t, tj/k)
                r = (2*tj-left)/(tj-left)
                error += prod_r*(r-1)*t/left
                shifted_cost += prod_r*((r-1)*(t/left+left*envelope)
                                        +(r*r-1)*(tj-left)*envelope)
                prod_r *= r
                check(prod_r <= 3*z/(z-t)*2**(j+1), k, z, j)
            check(error <= 6*z/(z-t)**2*k*k, k, z, error)
            cz, dz = 3*z/(z-1), max(2, z/(z-1))
            check(shifted_cost <= cz*dz*(k*k/z+F(2, 3)*(dz+3)*z))
    # 连续扇形开角和常数。分别验证实部消失与上射线的指数恰好抵消。
    for h in range(1, 41):
        kappa = 1+h/20
        angle = pi/(1+kappa)
        p = (1+kappa)/2
        check(abs(cos(p*angle)) < 1.e-14)
        check(abs(sin((kappa-p)*angle)/cos(angle)-1) < 1.e-13)
        check(0 < kappa-p < pi/angle)
        if h == 40:
            check(abs(cos(angle)**(-1-kappa)-4) < 1.e-13)
    # 补偿核除 s^2 后，以 (1-r)dr 积分的逐阶矩。
    for j in range(32):
        check((F(1, j+1)-F(1, j+2))/factorial(j) == F(1, factorial(j+2)))
    print("PE25a, PE40–49   relative slopes, rank accounting, Harnack chains and rays passed")


def shape_transport():
    # PE53，六条边的独立两点取值。所有分子用共同分母 3^6。
    edges = tuple(combinations(range(4), 2))
    two_point = [(1, 1), (1, 2)]
    inverse_two = [(2, -1), (-1, 1)]
    for i, j in product(range(2), repeat=2):
        check(sum(inverse_two[i][k]*two_point[k][j] for k in range(2)) == int(i == j))
    bases = []
    for time in range(4):
        axes = (time,)+tuple(x for x in range(4) if x != time)
        cols = tuple(1 << x for x in axes)
        bases.append((time, axes, {congruence(r, cols): r for r in GRAPHS}))
    cases = 0
    for numerator in product((1, 2), repeat=6):
        edge = dict(zip(edges, numerator))
        weights = {}
        for rows in GRAPHS:
            val = 1
            for i, j in edges:
                val *= edge[i, j] if rows[i] >> j & 1 else 3
            weights[rows] = val
        for time, axes, back in bases:
            for m in range(8):
                static = back[graph(m, 0)]
                initial = 1
                for i, j in edges:
                    if time not in (i, j):
                        initial *= edge[i, j] if static[i] >> j & 1 else 3
                for a in range(8):
                    expected = initial
                    for i, ax in enumerate(axes[1:]):
                        expected *= 3+chi(a, 1 << i)*edge[tuple(sorted((time, ax)))]
                    observed = sum(chi(a, e)*weights[back[graph(m, e)]] for e in range(8))
                    check(observed == expected > 0)
                    cases += 1

    # PE54，截点 L 与两次搬移，保持 w 不动，原轴标签不变。
    def compress(u, v, w, up, L):
        vp = L+u*(v-L)/up
        delta = (1-up/u)*L/v
        check(up*vp*w == (1-delta)*u*v*w and 0 <= delta <= L/v)
        for q in (F(0), F(1, 5), F(9)):
            v0, a = F(-1, 7), F(7, 2)
            # 让 PE25 中右侧逐根取等，新增直线项要精确抵消。
            v1 = u/up*(v0+L*w*a+(v-L)*q)-L*w*a-(vp-L)*q
            check(up*v1-u*v0 == delta*u*v*w*a)
        return vp

    for n in (3, 9, 61, 10**8, 10**50):
        for L in (F(1), F(n)):
            d = L*n
            x, y, t = d*(n+1), d*n**3, d*(2*n+1)
            t1 = compress(x, t, y, d, L)
            t2 = compress(y, t1, d, d, L)
            t0 = t*(x-L)*(y-L)/(d-L)**2
            tmid = t0*(d-L)/(x-L)
            check(compress(t0, d, d, tmid, L) == x)
            check(compress(tmid, d, x, t, L) == y)
            p = t*x*y
            check((1-L/d)**2*p <= t2*d*d <= p <= t0*d*d <= p/(1-L/d)**2)
        # PE60，放大单位 r 后时间、面积、乘积和二阶能量的幂各自核对。
        for r in (F(1), F(2), F(4), F(64)):
            V = x*y
            check((d/r**2)*(x/r)*(y/r) == d*V/r**4)
            check((V/r**2)**2/r**2/V**2*r**2 == r**-4)
            check((r/d)*(d/r**2)*r == 1)

    # PE62–64，使用有理数包住指数。限制 -3 <= q <= 6。
    def g_interval(q):
        coeff = F(1)
        partial = F(0)
        for j in range(1, 51):
            coeff *= -q/j
            if j >= 3:
                partial += coeff
        tail = abs(coeff*q/51)/(1-abs(q)/52)
        return partial-tail, partial+tail
    nodes = [F(i, 8) for i in range(-24, 49)]
    bounds = {v: g_interval(v) for v in nodes}
    for q, qp in product(nodes, repeat=2):
        if q == qp:
            continue
        delta = max(F(0), qp-q)
        check(bounds[q][1]-bounds[qp][0] <= 11*delta*(q*q+qp*qp), q, qp)
    for n in (10, 100, 10**9):
        # h lambda^2 delta 会发散，lambda^2 delta Sum(q_i^2) 仍趋零。
        h, scale, delta = n**10, F(1, n**4), F(1, n)
        check(h*scale**2*delta == n)
        check(F(h, n**2)*scale**2*delta == F(1, n))
        # PE61 的核在固定窗被二阶余项夹住。
        q = F(1, n)
        for u in (q, -q):
            lo, hi = g_interval(u)
            check(-q**3 < lo <= hi < q**3)
    print("PE50–65   simultaneous positive coefficients", cases,
          "and exact transports, powers, exponential remainders passed")


def tilted_shape():
    # PE67–69，有理几何与交换前后的副本指数。
    for y in (F(2), F(7), F(29)):
        for r1, r2, t in product((F(1, 2), F(2), F(3, 7)),
                                 (F(-5, 4), F(0), F(3, 5)),
                                 (F(1, 3), F(3), F(19, 11))):
            q = y*420
            x = q*r1
            h = q*r2/y
            xp = q*t
            check(q.denominator == h.denominator == 1)
            check((q*t, q*r1-x, q*r2-h*y) == (xp, 0, 0))
            check(x*y*t == xp*y*r1)
            for u in (F(-2), F(0), F(11, 4)):
                check(u/(x*y) == (t/r1)*u/(xp*y))
            M = max(t, r1)
            norm2 = t*t+r1*r1+r2*r2
            H = M**8/norm2**4
            check(0 < H <= 1)
            check(min(t**-3, t/r1**4) == t/M**4)
            check(F(4)*t*t/norm2**4 == (t/M**4)**2*4*H)
    # PE70–73，两个端点律、三点律、Hermite 余式和端点导数。
    for H in [F(i, 13) for i in range(14)]:
        lower = [(F(-4), H/(4+H)), (H, 4/(4+H))]
        upper = [(F(1), 4*H/(1+4*H)), (-4*H, 1/(1+4*H))]
        middle = [(F(1), 4*H/5), (F(-4), H/5), (F(0), 1-H)]
        for law in (lower, upper, middle):
            check([sum(p*x**j for x, p in law) for j in range(3)] == [1, 0, 4*H])
            for x, p in law:
                check((x+4)*(x-H)**2 >= 0 and (x-1)*(x+4*H)**2 <= 0 and p >= 0)
        for z in (0.03, 0.1, 0.4, 1.0, 2.0, 4.0):
            def moment(law):
                return sum(float(p)*exp(float(a)*z) for a, p in law)
            check(moment(lower)-1.e-13 <= moment(middle) <= moment(upper)+1.e-13)
            lo = 4*exp(z)-(4+20*z)*exp(-4*z)
            high = 4*exp(-4*z)+(20*z-4)*exp(z)
            check(0 < lo < high)
            step = 1.e-6
            def u(h):
                return (4*h*exp(z)+exp(-4*h*z))/(1+4*h)
            def v(h):
                return (h*exp(-4*z)+4*exp(h*z))/(4+h)
            check(abs((u(1+step)-u(1-step))*25/(2*step)-lo) < 1.e-6)
            check(abs((v(1+step)-v(1-step))*25/(2*step)-high) < 1.e-6)
    # PE74–78，真实斜切节点。用 F 保证两个方向周期完全一致。
    for x, q in product((F(13), F(29, 2), F(37)), (41, 47, 61)):
        for l in range(-6, 7):
            t = x/(q+l)
            length = x*(1-F(l, q))
            theta = -F(l, q*q-l*l)
            u = x*(q-l)/(q*(q+l))
            w = 2*x
            check(u == t+theta*length)
            check(theta*length-t == -w/(2*q))
            check(length == (q+l)*u)
            check(length-(q+l)*(theta*length-t) == w)
            check(t*length == u*w/2)
            for a in range(1, 5):
                sx = a*x*(1-F(l, q))
                check(sx/(q*(1-F(l*l, q*q))) == a*t)
    for d in range(2, 130):
        check(F(-1, 2)+F(d-2, 16*(d+2)) < F(-7, 16))
        check(F(-3, 2) < F(-7, 16))
    for q in (13, 23, 29, 37):
        # 核对低频与若干多项式档的平均。这里只测试有限样例。
        for n in list(range(1, q*q+1))+[q**k+17 for k in range(2, 11)]:
            values = [2*sin(pi*(n % (a*a-1))/(a*a-1))**2 for a in range(q, 2*q+1)]
            check(sum(values)/len(values) > .01*min(1, n*n/q**4), q, n)
    # 任一选出的位移对，D=N^(1/2) 的小体积与两级长度关系。
    for n in (16, 81, 256, 4096):
        sizes = [n**4, n**2, n]
        D = isqrt(n)
        for x, y in combinations(sizes, 2):
            check(D*x*y*n <= n**7*D)
            check(D*x*y < n**7)
            check(y*n <= x and x*y*D <= D**13)
            q = round(F(3*x, 7))
            j = round(F(-4*q, 3*y))
            check(abs(F(x, q)-F(7, 3)) <= F(7, 6*q))
            check(abs(F(y*j, q)+F(4, 3)) <= F(y, 2*q))
    # PE80，整段能窗的有理证书，P40 正负端的全部 n 次幂。
    ell = F(19, 22)
    poly = []
    for n in range(2, 15):
        b = ell**2-8*ell/(3*n+1)+F(40*(2*n+1), (3*n+1)*(3*n+2)*(3*n+3))
        poly.append(10**6*b*F(4+(-4)**n, 5*factorial(n)*factorial(3*n-1)))
    coeff = bernstein_on_interval(poly, F(430), F(540))
    first = F(4*10**6*540**13*4**15, factorial(15)*factorial(44))
    tail = first/(1-F(2160, 16*45*46*47))
    check(max(coeff)+tail < -200 and tail < F(1, 10**6))
    print("PE66–80   skew exchanges, two-point laws, marked phases, window upper bound",
          float(max(coeff)+tail))


def endpoint_coupling():
    # PE82–83，两个斜周期恢复同一原格，保持第二周期 W 和 v 不变。
    for t in (F(2, 3), F(1), F(11, 4)):
        for ratio in (F(1, 8), F(1, 19), F(1, 64)):
            r = t*ratio
            for q in (101, 997, 12107, 2**40):
                W, v, u = 2*q*t, r-t, t+r
                q0 = round(W/(2*(t-r)))
                t0 = W/(2*q0)
                r0, u0 = t0+v, 2*t0+v
                check(W+q*v == q*u and W+q0*v == q0*u0)
                check(t+r == u and r-t == v and t0+r0 == u0 and r0-t0 == v)
                check(abs(r0) <= (t-r)/(2*q0))
                check(abs(u-u0) <= 2*r+t/q0)
                check(abs(q0*u0/W-F(1, 2)) <= F(1, 2*q))
                check(abs(t**3*q0*u0/(t0**3*q*u)-1) <= 8*ratio+F(20, q))
    for h in [F(i, 31) for i in range(32)]:
        # 正组存在不同的向内偏差，组均值与负组恰好抵消。
        samples = [(1, h/7, F(1, 5)), (1, h/3, F(3, 5)),
                   (-4, -8*h/7, F(1, 5))]
        check(sum(p*d for a, d, p in samples) == 0)
        gap = sum(p*(a*a-(a-d)**2) for a, d, p in samples)
        check(gap == sum(p*(5*abs(d)-d*d) for a, d, p in samples))
        check(sum(p*d*d for a, d, p in samples) <=
              8*h/7*sum(p*abs(d) for a, d, p in samples))
    # PE81 的每轴系数与 PE84 的三轴热密度。
    poly = []
    for n in range(2, 15):
        a = F(4+(-4)**n, 5*factorial(n))
        check(a*4*n == F(16*(1-(-4)**(n-1)), 5*factorial(n-1)))
        check(12*n*F(factorial(3*n-1), factorial(3*n+1)) == F(4, 3*n+1))
        poly.append(10**6*a*(F(4, 3*n+1)-F(101, 100))/factorial(3*n-1))
    coeff = bernstein_on_interval(poly, F(507), F(535))
    first = F(4*10**6*540**13*4**15, factorial(15)*factorial(44))
    tail = first/(1-F(2160, 16*45*46*47))
    check(min(coeff)-tail > F(9, 5))
    print("PE81–85   paired slanted periods, endpoint deficits, cone-window lower bound",
          float(min(coeff)-tail))


def moving_anchor():
    # PE86–87，以有严格余量的二进例复核幂次。
    for j in range(1, 18):
        H = F(2**(80*j))
        B = F(2**j)
        for A in (H, H*F(2, 3)):
            L, ref = A/B**10, A/B**9
            D, d = H/B**5, H/B**7
            check(1 < L < ref < d < D)
            check((D/H)**3*B**15 == 1)
            check(H**3/L**4 == (H/A)**4*B**40/H)
            check(H**3/L**2 == H*(H/A)**2*B**20)
            for t in (F(1, 3), F(1), F(11, 9)):
                lengths = [t*H*B**2, H, H/B**2]
                check(lengths[0]*lengths[1]*lengths[2] == t*H**3)
                for x, y in combinations(lengths, 2):
                    check(x > y > D)
                    check(D*x*y/H**3 <= max(t, 1)/B**3)
                    check(max(t, 1)*H**3 < y**4)
            for a, b, c in product((1, 2, 4), repeat=3):
                check((L*a)*(L*b)*(L*c) == L*(L*a*b*c)*L)
        for a, b, c in ((F(1), F(1), F(1)), (F(3, 5), F(9, 4), F(11))):
            edges = [a*H, b*H, c*H]
            check(edges[0]*edges[1]*edges[2] == a*b*c*H**3)
            check(max(edges)**3 <= min(edges)**4)
    for u in [F(i, 8) for i in range(1, 80)]:
        # 非对称割线按 p=e^u 的非负多项式。
        check(2*u+u**-2-3 == (u-1)**2*(2*u+1)/u**2)
    print("PE86–88   dyadic starting boxes, fixed ratios and shifted knots passed")


def finite_heat_test():
    # PE89，正负能量均核对。p 的余弦用有理数替代。
    for n in (2, 4, 6, 14, 32):
        for z in [F(j, 17) for j in range(1, 32)]:
            theta = ((1-z*z)/(1+z*z), F(3, 5), F(11, 13))
            first = sum(2*(1-x) for x in theta)
            kernel = first-F(101, 100)*(z+1/z-2)
            observed = F(0)
            for j in range(n+1):
                t = n+j
                displaced = sum(2*(z**t-x*z**t) for x in theta)
                centered = z**(t-1)-2*z**t+z**(t+1)
                observed += (-1)**j*comb(n, j)*(displaced-F(101, 100)*centered)
            check(observed == (z*(1-z))**n*kernel)
            check((z*(1-z))**n >= 0)
    # 正有理区间算术，h_k 使用完全齐次对称函数。量纲因子 B 和 beta^-2 已约去。
    N, base, cap = 2048, 10**140, 20
    lo, hi = [base]+[0]*(3*cap+1), [base]+[0]*(3*cap+1)
    for i in range(N, 2*N+1):
        for j in range(1, len(lo)):
            lo[j] += lo[j-1]//i
            hi[j] += (hi[j-1]+i-1)//i
    lower, upper = F(0), F(0)
    for n in range(2, cap+1):
        coef = F((4+(-4)**n)*1564**n*3*n*(400-101*(3*n+1)),
                 500*factorial(n)*base)
        a, b = coef*lo[3*n+1], coef*hi[3*n+1]
        lower += min(a, b)
        upper += max(a, b)
    tail = max(abs(a), abs(b))
    check(F(2, 62)+F(1, N) < F(1, 30))
    check(F(5*1564*2, 21*30**3) < F(1, 2))
    check(F(1338, 1000) < lower-tail < upper+tail < F(1339, 1000))
    print("PE89   heat stencil N =", N, "scaled derivative limit", float(lower-tail))


def physical_controls():
    v1, v3 = (1/tanh(pi*t/32) for t in (1, 3))
    bounds = [(2*sqrt(v1*v3)/(v1+v3))**(2*colors) for colors in (1, 3)]
    check(0 < bounds[1] < bounds[0] < 1)
    def log_photons(dim, rho, cutoff=7):
        shell = range(-cutoff, cutoff+1)
        return -6*sum(log1p(-exp(-2*pi*rho*sqrt(sum(x*x for x in p))))
                      for p in product(shell, repeat=dim) if any(p))
    def theta(x):
        return sum(exp(-pi*x*k*k) for k in range(-9, 10))
    l1, l2, l3 = [log_photons(2, j) for j in (1, 2, 3)]
    cost = (64/27)*exp(l1+l3-2*l2)
    check(cost > 64/27)
    # g=Y=Z=1，两条相同的旁向都是独立 theta 因子。
    fixed = [exp(log_photons(1, j))*theta(j)**12 for j in (1, 2, 3)]
    check(fixed[0] > fixed[1] > fixed[2] > 1)
    check(fixed[0]*fixed[2] > fixed[1]**2)
    for j in (1, 2, 3):
        check(abs(theta(j)-theta(1/j)/sqrt(j)) < 1.e-14)
        check(abs(log_photons(2, j, 6)-log_photons(2, j, 7)) < 1.e-13)
    shell_counts = []
    for n in (64, 256, 1024):
        # x=pi*n。逐个指定奇偶类，按奇位数分组。
        one = [Counter(k*k for k in range(-isqrt(n), isqrt(n)+1) if k % 2 == b)
               for b in (0, 1)]
        sizes = []
        for odd in range(7):
            counts = Counter({0: 1})
            for axis in range(6):
                nxt = Counter()
                for p, v in counts.items():
                    for j, mult in one[axis < odd].items():
                        if p+j <= n:
                            nxt[p+j] += mult*v
                counts = nxt
            sizes.append(sum(v for p, v in counts.items() if 2*p > n))
        check(min(sizes) > 0)
        shell_counts.append(sum(comb(6, j)*v for j, v in enumerate(sizes))/n**3)
    target = (7/8)*pi**3/6
    check(abs(shell_counts[-1]/target-1) < .01)
    # 四维同放大，取一个正能级 ln(2) 的有理谱。
    k = [1+F(1, 2**i) for i in (1, 2, 3)]
    check(k[0] > k[1] and k[0]*k[2] > k[1]**2)
    # 固定 s=6、beta=ln(2) 的 Ising 直链。各钉场为 -6beta、0 或 6beta。
    def mm(left, right):
        a, b, c, d = left
        e, f, g, h = right
        return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h
    def diag(h):
        return (2**(6+h), 0, 0, 2**(6-h))
    count, least = 0, F(1)
    for fields in product((-6, 0, 6), repeat=7):
        op = diag(fields[0])
        for h in fields[1:]:
            op = mm(mm(op, (4, 1, 1, 4)), diag(h))
        a, b, c, d = op
        check(a*d-b*c == 15**6*2**(12*7))
        covariance = F(4*(a*d-b*c), (a+b+c+d)**2)
        least = min(least, covariance)
        count += 1
    check(least > 0)
    print("physical controls   U(1)", bounds, "Maxwell square cost ratio", cost,
          "fixed Y X", fixed[0]**2/fixed[1])
    print("Maxwell shell / n^3", shell_counts, "Ising field patterns", count,
          "least covariance", float(least))


def local_links():
    root = Path(__file__).resolve().parent
    readme = (root/"README.md").read_text(encoding="utf-8")
    labels = [int(n) for n in re.findall(r"\\tag\{PE(\d+)\}", readme)]
    check(labels == list(range(1, 90)), labels)
    extras = re.findall(r"\\tag\{PE(\d+a)\}", readme)
    check(extras == ["25a", "41a", "43a"], extras)
    links = set(re.findall(r"\]\(([^()\n]+)\)", readme))
    for link in links:
        check("://" not in link and (root/link).is_file(), link)
    print("local source files", len(links), "unique PE labels", len(labels)+len(extras))


if __name__ == "__main__":
    constant_and_orbits()
    cut_check()
    angular_check()
    convolution_check()
    root_check()
    check_fourth()
    enhanced_pressure()
    shape_transport()
    tilted_shape()
    endpoint_coupling()
    moving_anchor()
    finite_heat_test()
    permutation_example()
    physical_controls()
    local_links()
    print("PASS", COUNT, "finite checks")
