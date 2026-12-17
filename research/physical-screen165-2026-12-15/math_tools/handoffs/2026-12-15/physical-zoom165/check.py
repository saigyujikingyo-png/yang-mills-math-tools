#!/usr/bin/env python3
"""第 165 轮 P2 的离线算术复核。只读本目录正文，使用 Python 标准库。"""

from fractions import Fraction as F
from itertools import product
from math import comb, cos, exp, fsum, isclose, isqrt, log, log1p, pi, sin, sqrt
from pathlib import Path
from random import Random
import re


def near(a, b, eps=2e-11):
    assert isclose(a, b, rel_tol=eps, abs_tol=eps), (a, b)


def transpose(a):
    return tuple(zip(*a))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(a, b):
    bt = transpose(b)
    return tuple(tuple(dot(x, y) for y in bt) for x in a)


def power(a, n):
    result = tuple(tuple(F(i == j) for i in range(len(a))) for j in range(len(a)))
    while n:
        if n % 2:
            result = multiply(result, a)
        n //= 2
        if n:
            a = multiply(a, a)
    return result


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def scale(a, f):
    return tuple(tuple(v * f for v in row) for row in a)


def matrix2(f, low, top=F(1)):
    """正交单位基中的实对称正矩阵，首特征向量 f。"""
    assert dot(f, f) == 1 and 0 <= low < top
    return tuple(tuple((top - low) * f[i] * f[j] + low * (i == j)
                       for j in range(2)) for i in range(2))


def rectangle_map(old, new):
    """两个等宽分箱密度的等质量仿射分割。返回原箱、目标箱、原质量、雅可比。"""
    assert sum(old) == sum(new) == 1
    i = j = 0
    used1 = used2 = F(0)
    answer = []
    while i < len(old):
        mass = min(old[i] - used1, new[j] - used2)
        dc = mass / (len(old) * old[i])
        dt = mass / (len(new) * new[j])
        answer.append((i, j, mass, dt / dc))
        used1 += mass
        used2 += mass
        if used1 == old[i]:
            i += 1
            used1 = F(0)
        if used2 == new[j]:
            j += 1
            used2 = F(0)
    assert j == len(new)
    assert sum(m / (len(old) * old[i]) for i, j, m, _ in answer) == 1
    assert sum(m * jac / (len(old) * old[i]) for i, j, m, jac in answer) == 1
    return answer


def exchange():
    # 两个端点格的 Haar 体积开根，映射非保体积。两个转移故意不对易。
    su, sv = (F(3, 5), F(4, 5)), (F(4, 5), F(3, 5))
    t0 = matrix2((F(5, 13), F(12, 13)), F(1, 4))
    t1 = matrix2((F(4, 5), F(3, 5)), F(1, 3), F(3, 4))
    assert multiply(t0, t1) != multiply(t1, t0)
    calls = cases = distinct = 0

    def sums(s, g, m, exact):
        nonlocal calls
        a, b, c = power(t0, 2 * s), power(t1, s), power(t0, g)
        local = {}
        for i, j in product(range(2), repeat=2):
            # 重建相对于各自 Haar 元素的真实开带权。
            raw0 = a[i][j] / (su[i] * su[j])
            raw1 = b[i][j] / (sv[i] * sv[j])
            old0, new0 = F(1 + i + j, 5), F(5 - i - j, 7)
            old, new = (old0, 1 - old0), (new0, 1 - new0)
            parts = rectangle_map(old, new) if exact else [
                (k, k, old[k], F(1)) for k in range(2)]
            law = []
            for h, k, mass, jac in parts:
                ratio = raw1 * new[k] / (raw0 * old[h]) * jac
                ratio *= (sv[i] / su[i]) * (sv[j] / su[j])
                if exact:
                    assert ratio == b[i][j] / a[i][j]
                law.append((mass, ratio))
            assert sum(mass * value for mass, value in law) == b[i][j] / a[i][j]
            local[i, j] = law

        base = uncut = clipped = each_cut = F(0)
        for ends in product(range(2), repeat=2*m):
            pairs = list(zip(ends[::2], ends[1::2]))
            weight = F(1)
            for t, (i, j) in enumerate(pairs):
                weight *= a[i][j] * c[j][pairs[(t+1) % m][0]]
            for choices in product(*(local[pair] for pair in pairs)):
                p, r, each = weight, F(1), F(1)
                for mass, value in choices:
                    p *= mass
                    r *= value
                    each *= min(1, value)
                base += p
                uncut += p * r
                clipped += p * min(1, r)
                each_cut += p * each
                calls += 1
        temperature = (g + 2*s) * m
        assert base == trace(power(t0, temperature))
        assert uncut == trace(power(multiply(c, b), m))
        ceiling = F(3, 4)**(s*m) * trace(power(t0, g*m))
        assert 0 < each_cut <= clipped <= min(base, uncut) and uncut <= ceiling
        return clipped / base, each_cut / base

    for s, g, m in product((1, 2), (1, 2, 3), (1, 2, 3)):
        best = F(0)
        for exact in (True, False):
            p, e = sums(s, g, m, exact)
            p1, _ = sums(s, m*(2*s+g)-2*s, 1, exact)
            assert 1 - p <= m * (1 - p1)
            if exact:
                best = p
            else:
                assert p <= best
            if m > 1 and p != p1**m and p != e:
                distinct += 1
            cases += 1

    # 若误用完整的两个端点雅可比，秩一情形也会突破 ZM3 上界。
    f = (F(12, 13), F(5, 13))
    wrong = sum(f[i]**2 * f[j]**2 *
                min(1, F(1, 2) * sv[i] * sv[j] / (su[i] * su[j]))
                for i, j in product(range(2), repeat=2))
    assert wrong > F(1, 2) and distinct > 0
    print(f"ZM2–3、17–18  非对易转移 {cases} 组，逐弧联合项 {calls}，"
          f"截断及独立乘法均不同 {distinct} 组。误用全雅可比得 {wrong} > 1/2")


def proposal():
    # 旧端点两格，新端点三格。两种条件密度开根均取有理数。
    old = matrix2((F(3, 5), F(4, 5)), F(1, 3))
    v = (F(1, 3), F(2, 3), F(2, 3))
    new = tuple(tuple(F(1, 4)*(i == j)+F(1, 2)*v[i]*v[j]
                      for i in range(3)) for j in range(3))
    q = (v, (v[1], v[2], v[0]))
    rev = ((F(3, 5), F(4, 5)), (F(4, 5), F(3, 5)), (F(5, 13), F(12, 13)))
    assert all(dot(row, row) == 1 for row in q+rev)
    u = tuple(tuple(q[i][j]*rev[j][i] for j in range(3)) for i in range(2))
    image = multiply(multiply(u, new), transpose(u))
    # UU* <= 1 的二阶主子式。
    gram = multiply(u, transpose(u))
    assert 1 >= max(gram[0][0], gram[1][1])
    assert (1-gram[0][0])*(1-gram[1][1]) >= gram[0][1]**2
    arcs = 0
    for g in range(1, 5):
        a, c = power(old, 2), power(old, g)
        total = actual = clipped = F(0)
        for i, j, k, l in product(range(2), range(2), range(3), range(3)):
            qamp = q[i][k]*q[j][l]
            revamp = rev[k][i]*rev[l][j]
            # 两套内带状态空间大小不同，前后向都依赖出发值。
            for h, t in product(range(2), range(3)):
                raw = a[i][j]*F(h+1, 3)
                alt = new[k][l]*F(t+1, 6)
                forward = F((h+t) % 3+1, 6)
                back = F((h+t) % 2+1, 3)
                mass = c[j][i]*raw*qamp**2*forward
                ratio = alt/raw*back/forward*revamp/qamp
                total += mass
                actual += mass*ratio
                clipped += mass*min(1, ratio)
                arcs += 1
        assert total == trace(power(old, 2+g))
        assert actual == trace(multiply(c, image))
        assert clipped <= actual <= F(3, 4)*trace(c)
    print(f"ZM4a  两格到三格的前后向提议 {arcs} 项，含异维内部与端点")


def annealed():
    old, new = (F(1, 2), F(1, 3)), (F(3, 4), F(1, 5), F(2, 5))
    points = list(product(range(2), range(3)))
    ratio = [new[y]/old[x] for x, y in points]
    count = 0
    for n in range(1, 6):
        rows = [[old[x]**(n-j)*new[y]**j for x, y in points] for j in range(n+2)]
        norm = [sum(row) for row in rows]
        means = norm[n]/norm[0]
        identity = power([[0]*6]*6, 0)
        kernels = []
        for j in range(1, n):
            sweep = identity
            for axis, size in enumerate((2, 3)):
                moves = [[F(0)]*6 for _ in points]
                for h, u in enumerate(points):
                    for k, v in enumerate(points):
                        if u[1-axis] == v[1-axis] and h != k:
                            moves[h][k] = min(F(1), rows[j][k]/rows[j][h])/size
                    moves[h][h] = 1-sum(moves[h])
                assert [dot(rows[j], column) for column in transpose(moves)] == rows[j]
                sweep = multiply(sweep, moves)
            assert min(map(min, sweep)) >= F(1, 6*5**(2*n))
            kernels.append(sweep)
        for kind in ("原地", "逐边", "独立"):
            for moment in (1, 2):
                # 加权路径递推，没有代入开带配分比。
                weights = [v/norm[0] for v in rows[0]]
                for j in range(n):
                    weights = [w*r**moment for w, r in zip(weights, ratio)]
                    if j == n-1:
                        break
                    if kind == "独立":
                        weights = [sum(weights)*p/norm[j+1] for p in rows[j+1]]
                    elif kind == "逐边":
                        weights = [dot(weights, col) for col in transpose(kernels[j])]
                if moment == 1:
                    assert sum(weights) == means
                elif kind == "独立":
                    bound = F(1)
                    for j in range(n):
                        bound *= norm[j]*norm[j+2]/norm[j+1]**2
                    assert sum(weights) == means**2*bound
                    assert 1 <= bound <= exp(n*log(5)**2)
                count += 1
    print(f"ZM17a–b  原地、逐边、独立刷新的路径矩 {count} 组")


def geometry():
    count = 0
    for ell, s in product(range(1, 9), range(1, 10)):
        v = 4*8*32*ell**3
        r = ell*s
        assert 2*r*v+(2*r-1)*3*v == r*2*v+(r-1)*6*v+3*v
        for pair in ((4, 8, 32), (F(1, 2), 1, 1), (F(1, 16), 1, 1)):
            x, y, z = map(F, pair)
            for d in (2, 3, 4, 7):
                # 对称的逐项 P3 压强，三根有限边。无穷边的倒数取零。
                def prs(xx, yy, zz):
                    r1, r2, r3 = [F(0) if q is None else 1/q**d for q in (xx, yy, zz)]
                    return r1+r2+r3 + 3*(r1*r2+r1*r3+r2*r3) + 5*r1*r2*r3
                p = prs(x, y, z)
                q = prs(None, y, z)
                a = x*y*z*p
                gap = 2*a-2*x*y*z*prs(2*x, y, z)
                assert q <= ((x/y)**2+(x/z)**2)*p
                assert 2*a >= gap >= F(3, 2)*(a-x*y*z*q)
                if x == 4:
                    assert gap >= F(141, 128)*a
                    assert 32**4 * prs(F(32), F(32), F(32)) <= 1024*a
                else:
                    b = prs(F(1), F(1), F(1))
                    assert b <= (3*x-2*x**3)*a <= 4*x*gap
                count += 1

    def thermal(t):
        return 1+2*F(1, 2)**t+5*F(2, 3)**t
    for t in range(3, 32):
        for a in range(1, (t-1)//2+1):
            assert thermal(t-2*a)**(t-1) <= thermal(1)**(2*a)*thermal(t)**(t-1-2*a)
            count += 1
    # 直接比较递推与迭代乘积上界。数值只用于有限分量，不拟合无穷尾。
    d = F(1024*128, 141)
    u = F(7, 10)
    assert 1+u+u**2/2+u**3/6 > 2
    assert 135*d*u < 2**17
    value = F(7)
    factors, source = F(1), F(7)
    for n in range(100, 170):
        t, length = (n+8)**3, (n+1)**2
        multiplier = 1 + 30720*d/(t-1)
        cost = 15*d/length
        value = multiplier*value+cost
        factors *= multiplier
        source += cost
        assert value <= factors*source
        for e in (2, 4):
            r = 1 << ((n+1)**e - 1).bit_length()
            q = 1 << ((n+1)**2 - 1).bit_length()
            assert 1 <= q <= r and 2*q+r*(r**2-F(2*q,r)) == r**3
            assert 8*r**2/(r**2-F(1,r)) <= 16
        count += 1
    print(f"ZM4–11  压强、凸弦、格点计数、层递推 {count} 项")


def newton_cut(x, y):
    k = len(x)
    order = 2*k
    gap = max(abs(a-b) for a, b in zip(x, y))
    if not gap:
        return
    a, b = next((a, b) for a, b in zip(x, y) if abs(a-b) == gap)
    low, high = sorted((a, b))
    nodes = sorted(set(x+y))
    local = [z for z in nodes if low <= z <= high]
    l, r = max(zip(local, local[1:]), key=lambda p: p[1]-p[0])
    threshold = (l+r)/2
    eta = gap/(8*k)
    assert min(abs(z-threshold) for z in nodes) >= eta
    vals = [1/z**order if z > threshold else F(0) for z in nodes]
    poly = [F(0)]*order
    prod = [F(1)]
    for j in range(len(nodes)):
        assert abs(vals[0]) <= comb(order+j-1, j)/eta**(order+j)
        for i, p in enumerate(prod):
            poly[i] += p*vals[0]
        vals = [(vals[i+1]-vals[i])/(nodes[i+j+1]-nodes[i])
                for i in range(len(vals)-1)]
        prod = [p-nodes[j]*q for p, q in zip([0]+prod, prod+[0])]
    for z in nodes:
        assert sum(c*z**(order+j) for j, c in enumerate(poly)) == int(z > threshold)
    differences = [sum(a**d-b**d for a, b in zip(x, y))
                   for d in range(order, 2*order)]
    assert abs(dot(poly, differences)) >= 1
    c = order * comb(2*order-2, order-1) * 2**(order-1) * (8*k)**(2*order-1)
    assert gap**(4*k-1) <= c*max(map(abs, differences))


def roots():
    rng = Random(16512)
    for k in range(1, 7):
        for _ in range(60):
            x, y = [sorted([F(rng.randrange(9), 8) for _ in range(k)], reverse=True)
                    for _ in range(2)]
            newton_cut(x, y)
    # 强制零节点和多个重根。
    newton_cut([F(1), F(1), F(1, 5), F(0)], [F(1), F(1, 5), F(0), F(0)])
    for i in range(1, 11):
        v = 2**i
        z = F(1, 2)**v
        assert z**16+z**3 <= z**2
        assert (((z**2)**2)**2)**2 == z**16
    print("ZM12–14  有理 Newton 阈值插值 361 组，包含重根和零根")


def greedy(table):
    # 格体积相同，行平方质量的公共倍数可以删去。
    mass = [dot(row, row) for row in table]
    units = [[v/sqrt(m) for v in row] for row, m in zip(table, mass)]
    distances = [[2*(1-dot(x, y)) for y in units] for x in units]
    left = set(range(len(table)))
    groups = []
    threshold = None
    while left:
        def covered(i):
            return fsum(mass[j] for j in left if distances[i][j] <= (3/16)**2)
        i = min(left, key=lambda h: (-covered(h), h))
        if threshold is None:
            threshold = covered(i)/2
        elif covered(i) < threshold:
            break
        group = {j for j in left if distances[i][j] <= (6/16)**2}
        assert i in group
        groups.append(group)
        left.difference_update(group)
    groups[0].update(left)
    return groups, mass


def labels():
    rng = Random(16515)
    count = 0
    worst = 0
    for k, epsilon, eta in product(range(2, 9), (1e-3, 2e-5, 1e-7), (1e-4, 1e-5)):
        d = 3*k+1
        # 一个故意混合多类的附加坏行。正算子的零散项由一个非负秩一扰动给出。
        basis = []
        for j in range(k):
            a = [rng.randint(1, 5) for _ in range(3)]
            h = sqrt(dot(a, a))
            basis.append([0.]*(3*j)+[v/h for v in a]+[0.]*(d-3*j-3))
        vector = [sum(column)*0.6/sqrt(k) for column in transpose(basis)]
        vector[-1] = 0.8
        near(dot(vector, vector), 1)
        maximum = .5*(1 + sqrt(1-4*epsilon*(1-epsilon)*.8**2))
        matrix = [[((1-epsilon)*sum(u[i]*u[j] for u in basis)
                   +epsilon*vector[i]*vector[j])/maximum
                   for i in range(d)] for j in range(d)]
        sq = multiply(matrix, matrix)
        mu = [sq[i][i] for i in range(d)]
        z = list(map(sqrt, mu))
        mass = sum(mu)
        delta = mass-sum(dot(row, row) for row in sq)
        assert delta > 0
        cost = fsum((matrix[i][j]-sq[i][j])**2 for i in range(d) for j in range(d))
        assert cost <= delta+1e-10
        cosines = [[sq[i][j]/(z[i]*z[j]) for i in range(d)] for j in range(d)]
        local = [dot(mu, [v*v for v in row]) for row in cosines]
        assert max(local) <= 1+1e-10
        near(dot(mu, [1-u for u in local]), delta)
        angular = fsum(mu[i]*mu[j]*c*(1-c)
                       for i, row in enumerate(cosines) for j, c in enumerate(row))
        assert -1e-10 <= angular <= delta+1e-10
        near(angular, dot(z, [dot(row, z) for row in sq])-mass+delta)
        table = [[v*exp(rng.uniform(-eta, eta))*17.0 for v in row] for row in matrix]
        groups, weight = greedy(table)
        assert len(groups) == k
        assert {frozenset(g-{d-1}) for g in groups} == {
            frozenset(range(3*j, 3*j+3)) for j in range(k)}
        projector = [[0.]*d for _ in range(d)]
        for group in groups:
            total = fsum(weight[i] for i in group)
            for i, j in product(group, repeat=2):
                projector[i][j] = sqrt(weight[i]*weight[j])/total
        error = sqrt(fsum((matrix[i][j]-projector[i][j])**2
                          for i, j in product(range(d), repeat=2)))
        worst = max(worst, error/(sqrt(delta)+eta))
        assert error <= 10*(sqrt(delta)+eta)
        count += 1

    for _ in range(200):
        w1 = [rng.randint(1, 23) for _ in range(rng.randint(1, 9))]
        w2 = [rng.randint(1, 23) for _ in range(rng.randint(1, 9))]
        p1, p2 = ([F(v, sum(w)) for v in w] for w in (w1, w2))
        for i, j, q, jac in rectangle_map(p1, p2):
            assert len(p1)*p1[i] == jac*len(p2)*p2[j] and q > 0
    # 单位四元数格子上界，以及每面四因子的坐标扰动上界。
    def quaternion(a, b, c):
        return (sqrt(a)*cos(2*pi*b), sqrt(a)*sin(2*pi*b),
                sqrt(1-a)*cos(2*pi*c), sqrt(1-a)*sin(2*pi*c))
    for _ in range(1000):
        width = 2.0**(-rng.randint(0, 30))
        pos = [rng.random() for _ in range(3)]
        other = [min(1., max(0., v+rng.uniform(-width, width))) for v in pos]
        x, y = quaternion(*pos), quaternion(*other)
        near(dot(x, x), 1)
        assert sqrt(fsum((a-b)**2 for a, b in zip(x, y))) <= 12*sqrt(width)
    print(f"ZM15–16  含混合坏行的正核 {count} 组，误差比最大 {worst:.4g}，"
          "有理切分 200 组，Haar 格点扰动 1000 组")


def fn32b():
    count = 0
    for ratio in (F(1, 8), F(2, 5), F(9, 10)):
        t = matrix2((F(3, 5), F(4, 5)), ratio)
        a = trace(power(t, 2))
        matrix = scale(power(t, 2), 1/a)
        pi0 = [matrix[i][i] for i in range(2)]
        purity = trace(power(matrix, 2))
        p = [[v*v/a for v in row] for row in t]
        c2 = [[dot(t[i], t[j])**2/(a*a*pi0[i]*pi0[j])
               for j in range(2)] for i in range(2)]
        l = [dot(row, pi0) for row in c2]
        assert dot(pi0, l) == purity
        error = affinity = F(0)
        for i, j, k, b in product(range(2), repeat=4):
            error += min(p[i][j]*p[k][b], p[i][b]*p[k][j])
            affinity += t[i][j]*t[k][b]*t[i][b]*t[k][j]/a**2
        assert affinity == purity
        assert affinity**2 <= error*(2-error)
        assert affinity**2/2 <= error <= affinity
        for length in range(1, 6):
            value = F(0)
            for i in range(2):
                for sample in product(range(2), repeat=length):
                    prob, remain = pi0[i], F(1)
                    for j in sample:
                        prob *= pi0[j]
                        remain *= 1-c2[i][j]
                    value += prob*(1-remain)
            assert value == dot(pi0, [1-(1-y)**length for y in l])
            assert value <= length/a
            count += 1
        # #102、#117 的开根内积及后验量，使用同一张全谱。
        for step in (3, 32):
            b = power(t, step)
            norm = trace(power(t, 2*step))
            assert sum(v*w for row, col in zip(t, b) for v, w in zip(row, col)) == (
                1 + ratio**(1+step))
            alpha = (1+ratio**(1+step))/sqrt(a*norm)
            h = F(0)
            for i, j in product(range(2), repeat=2):
                old, new = p[i][j], b[i][j]**2/norm
                h += (old-new)**2/(2*(old+new))
            assert 1-alpha-1e-15 <= h <= 2*(1-alpha)+1e-15
            if step == 3:
                rank = 1/purity
                weights = (1/a, ratio**2/a)
                variance = rank*sum(w*(rank*w-1)**2 for w in weights)
                near(variance, rank*(1/alpha**2-1))
    print(f"FN32b、#102、#117  完整乘积独立展开 {count} 组，另核最优错误率和后验")


def theta(a):
    # 先按雅可比恒等式缩回短尾，再做有限截断。
    if a < 1:
        return theta(1/a)/sqrt(a)
    return 1+2*fsum(exp(-pi*a*j*j) for j in range(1, 13))


def free_photon():
    def parts(length, y, step):
        rho, g, z = .5, 1.25, 1
        t = step*rho*length
        flux = 0.
        for edge in (length, y, z):
            a = t*edge**2/(length*y*z)
            flux += 3*(log(theta(a*g*g))+log(theta(a/(g*g))))
        waves = -6*fsum(log1p(-exp(-2*pi*t*sqrt((i/length)**2+(j/y)**2+(k/z)**2)))
                        for i, j, k in product(range(-14, 15), range(-14, 15), range(-2, 3))
                        if (i, j, k) != (0, 0, 0))
        return flux, flux+waves

    for square in (True, False):
        ranks = []
        for length in (48, 96):
            y = length if square else 2
            flux, full = transpose([parts(length, y, j) for j in (1, 2, 3)])
            quotient = exp(flux[0]-2*flux[1]+flux[2])
            if square:
                near(quotient, 64/27, eps=2e-6)
            assert exp(full[0]-2*full[1]+full[2]) > quotient
            ranks.append(exp(2*full[0]-full[1]))
        near(ranks[1]/ranks[0], 8 if square else 1, eps=2e-6)
        shape = "方盒" if square else "仅伸长"
        print(f"三色 Maxwell {shape}  X(96)/X(48)={ranks[1]/ranks[0]:.8g}，"
              f"通量三迹比={quotient:.9g}")
    # 零横波数的纵振子，固定 x=1。去零点后从下方逼近积分值。
    rates = []
    for length in (128, 512, 2048):
        rate = 12/length*fsum(log1p(exp(-2*pi*j/length))-log1p(-exp(-2*pi*j/length))
                              for j in range(1, 9*length))
        rates.append(rate)
    assert rates[0] < rates[1] < rates[2] < 3*pi/2
    assert rates[-1] > .99*3*pi/2
    v1, v3 = [(1+exp(-pi*j/16))/(1-exp(-pi*j/16)) for j in (1, 3)]
    ratio = 2*sqrt(v1*v3)/(v1+v3)
    assert 0 < ratio**6 < ratio**2 < 1
    print(f"ZM20  纵振子有限和 {rates[-1]:.7g} < 3π/2，"
          f"紧 U(1) 一色与三色磁亲和度上界 {ratio**2:.7g}、{ratio**6:.7g}")


def ising():
    # beta=log 2，整体缩放使端点表都是整数。外场为 -6、0、6 倍 beta。
    count = 0
    for fields in product((-6, 0, 6), repeat=7):
        t = ((2**(6-fields[0]), 0), (0, 2**(6+fields[0])))
        for f in fields[1:]:
            minus, plus = 2**(6-f), 2**(6+f)
            t = multiply(t, ((4*minus, plus), (minus, 4*plus)))
        (a, b), (c, d) = t
        assert a*d-b*c == 2**(12*7)*15**6
        total = a+b+c+d
        covnum = (a-b-c+d)*total-(a+b-c-d)*(a-b+c-d)
        assert covnum == 4*(a*d-b*c) > 0
        count += 1
    print(f"ZM21  正耦合 Ising 链 {count} 组钉场，整数行列式及协方差")


def return_arc():
    # ZM22–25。两份带内点独立，重排时允许用内点翻转端点。
    base = matrix2((F(3, 5), F(4, 5)), F(1, 3))
    alt = matrix2((F(12, 13), F(5, 13)), F(1, 5), F(4, 5))
    interior = (F(1, 3), F(2, 3))
    tests = changes = 0
    for s, g, flip in product((1, 2, 3), (1, 2, 3, 5, 8), (0, 1)):
        a, b, c = power(base, 2*s), power(alt, s), power(base, g)
        at, bt, ct = [trace(power(x, 2)) for x in (a, b, c)]
        zt = trace(multiply(a, c))
        total = mean = second = weighted = observed = capped = exact = F(0)
        for i, j, h, k in product(range(2), repeat=4):
            q = interior[h]*interior[k]
            old = a[i][j]**2*q/at
            # 原弧分布乘以给定端点真回弧的条件概率。
            actual = c[i][j]*a[i][j]*q/zt
            rn = at*c[i][j]/(zt*a[i][j])
            assert old*rn == actual
            ratio = b[i ^ (flip*h)][j ^ (flip*k)]/a[i][j]
            total += old
            mean += actual
            second += old*rn**2
            weighted += old*ratio**2
            bit = int(ratio**2 >= F(1, 4))
            assert F(bit, 2) <= min(1, ratio) <= F(1+bit, 2)
            observed += actual*min(1, ratio)
            exact += old*min(1, ratio)
            # 单次均匀候选回弧以 A_ij p_k/2 接受。
            # 成功率为 A_ij/4，七次封顶，失败报零。
            single = sum(F(1, 2)*a[i][j]*p/2 for p in interior)
            assert single == a[i][j]/4
            capped += actual*min(1, ratio)*(1-(1-single)**7)
        assert total == mean == 1
        assert second == at*ct/zt**2 and weighted == bt/at
        assert 0 < capped <= observed <= 1
        assert observed**2 <= ct*bt/zt**2
        assert (observed-exact)**2 <= (second-1)/4
        changes += (observed != exact)
        tests += 1
    assert changes > 0
    # 直接复制回弧的偏差可使单端点模型也突破 ZM23。
    q = F(9, 10), F(1, 10)
    weights = {}
    for h, k in product(range(2), repeat=2):
        w = q[h ^ k]*q[k]
        root = F(isqrt(w.numerator), isqrt(w.denominator))
        assert root**2 == w
        weights[h, k] = min(1, root)
    actual = sum(weights.values())/4
    copied = (weights[0, 0]+weights[1, 1])/2
    assert actual == F(2, 5) < F(1, 2) < F(3, 5) == copied
    print(f"ZM22–25  原弧与真回弧 {tests} 组，直接当作普通闭带会改变期望 {changes} 组")


def check_document():
    body = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{ZM(\d+)\}", body)
    assert list(map(int, tags)) == list(range(1, 26))
    assert re.findall(r"\\tag\{ZM(\d+[a-z])\}", body) == ["4a", "8a", "17a", "17b"]
    assert body.count(r"\[") == body.count(r"\]")
    assert body.count(r"\(") == body.count(r"\)")
    assert body.count("{") == body.count("}")
    print("正文  ZM1–25 顺序及数学分隔符已核")


def main():
    check_document()
    exchange()
    proposal()
    annealed()
    geometry()
    roots()
    labels()
    fn32b()
    free_photon()
    ising()
    return_arc()
    print("有限检查通过。未验证连续极限、Wilson 后尾成功率或无条件指定相质量隙。")


if __name__ == "__main__":
    main()

