#!/usr/bin/env python3
"""SE 第 150 轮的有限代数复算。只用标准库，固定种子，不抽样 Wilson 律。"""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import product
from math import asinh, ceil, comb, cos, exp, factorial, log, pi, sin, sqrt
from pathlib import Path
from random import Random
import re

rng = Random(150)
assert __debug__, "请用 python3 -B check.py，不要关闭断言"


def transpose(a):
    return list(zip(*a))


def mm(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(r, c)) for c in bt] for r in a]


def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mpow(a, n):
    r = ident(len(a))
    while n:
        if n & 1:
            r = mm(r, a)
        n //= 2
        if n:
            a = mm(a, a)
    return r


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def elim(a, b=None):
    """精确消元。测试中仅用于非奇异矩阵。"""
    n = len(a)
    if b is None:
        b = [0]*n
    rows = [list(map(F, r))+[F(v)] for r, v in zip(a, b)]
    det = F(1)
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        if j != i:
            rows[i], rows[j] = rows[j], rows[i]
            det = -det
        pivot = rows[i][i]
        det *= pivot
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            t = rows[j][i]
            if i != j and t:
                rows[j] = [x-t*y for x, y in zip(rows[j], rows[i])]
    return det, [r[-1] for r in rows]


def check_strips():
    # F 交换前两个坐标。两只非对称带均与 F 交换。
    t = [[4, 1, 2], [1, 4, 2], [2, 2, 5]]
    flip = [[0, 1, 0], [1, 0, 0], [0, 0, 1]]
    bands = [[[2, 1, 1], [1, 2, 1], [2, 2, 1]],
             [[3, 0, 2], [0, 3, 2], [1, 1, 4]]]
    assert all(elim([r[:n] for r in t[:n]])[0] > 0 for n in (1, 2, 3))
    assert all(mm(flip, a) == mm(a, flip) for a in bands+[t])
    count = 0
    for d in range(1, 8):
        for n in range(4*d, 75):
            k = 1 << ((n//(2*d)).bit_length()-1)
            w = F(n, k)-d
            assert d <= w < 3*d and k*w == n-k*d
            z = tr(mpow(t, n))
            for length in {1, n//(4*d)}:
                gaps = [3*d]*length
                gaps[-1] += n-4*d*length
                assert F(length, k)+sum(F(g-w, n) for g in gaps) == 1
                left, right = ident(3), z**(k-length)
                for j, g in enumerate(gaps):
                    a = bands[j % 2]
                    left = mm(left, mm(a, mpow(t, g)))
                    gram = mpow(mm(transpose(a), a), k//2)
                    right *= tr(mm(gram, mpow(t, n-k*d)))
                for u in (ident(3), flip):
                    assert tr(mm(left, u))**k <= right
                    count += 1
    print("DA53  普通与反周期非自伴带，原周期分母整数核验", count)


def check_laplace():
    for d in (2, 3):
        pts = list(product(range(d), repeat=3))
        n = len(pts)
        edges = [(i, j) for i, p in enumerate(pts) for j, q in enumerate(pts)
                 if i < j and sum(abs(x-y) for x, y in zip(p, q)) == 1]
        grad = [[int(i == a)-int(i == b) for i in range(n)] for a, b in edges]
        lap = mm(transpose(grad), grad)
        for v in ([1]+[0]*(n-2)+[-1],
                  [int(i == 0)-F(1, n) for i in range(n)]):
            phi = elim([r[:-1] for r in lap[:-1]], v[:-1])[1]+[0]
            flow = mm(grad, [[z] for z in phi])
            assert mm(transpose(grad), flow) == [[z] for z in v]
            cost = sum(r[0]**2 for r in flow)
            assert cost == sum(x*y for x, y in zip(v, phi)) and cost < 2
    max_trace = 0.0
    for d in range(2, 25):
        lam = [4*sin(pi*i/(2*d))**2 for i in range(d)]
        inv = [1/(x+y+z) for x, y, z in product(lam, repeat=3) if x+y+z]
        assert max(inv) <= d*d/4+1e-12
        max_trace = max(max_trace, sum(inv)/d**3)
        t = 1/d**2
        assert -sum(log(1-t*x) for x in inv) <= 2*t*sum(inv) <= 2*d
    print("SE7–9  开盒最小流，D≤24 的最大归一逆迹", round(max_trace, 8))


def check_gram():
    strict = 0
    for i in range(100):
        p = [[3, 1], [0, 2], [1, 1], [-1, 2]]
        q = [[rng.randrange(-3, 4) for _ in range(2)] for _ in range(4)]
        h = [[2, 0], [0, 5]]
        c = [x+y for x, y in zip(p, q)]+[[0, 0]+x for x in h]
        det = elim(mm(transpose(c), c))[0]
        lb = elim(mm(transpose(p), p))[0]*elim(mm(transpose(h), h))[0]
        assert det >= lb
        strict += det > lb
    assert strict
    print("SE17  含高点列的 Gram 下端，严格大于乘积的例数", strict)


def curl(a, x, t):
    return (a[x, t, 0]+a[x+1, t, 1]-a[x, t+1, 0]-a[x, t, 1])


def check_background():
    # 角单位为 pi。先检查整圆条带，再检查四开背景的固定边界。
    for d, r in product(range(3, 16), range(2, 9)):
        a = defaultdict(F)
        for x in range(d):
            for t in range(r):
                a[x, t, 1] = F(x, (d-1)*r)
        assert sum(a[d-1, t, 1] for t in range(r)) == 1
        assert all(curl(a, x, t) == F(1, (d-1)*r)
                   for x, t in product(range(d-1), range(r)))
    for n in range(2, 21):
        a = defaultdict(F)
        root = (n//2, n//2)
        # 从根向所有面给 1/n²，先横后竖。
        for x, t in product(range(n), repeat=2):
            for y in range(min(root[0], x), max(root[0], x)):
                a[y+1, root[1], 1] += F(1 if x > root[0] else -1, n*n)
            for u in range(min(root[1], t), max(root[1], t)):
                a[x, u+1, 0] -= F(1 if t > root[1] else -1, n*n)
        for x, t in product(range(n), repeat=2):
            assert -curl(a, x, t)+int((x, t) == root) == F(1, n*n)
        for j in range(n):
            assert not (a[j, 0, 0] or a[j, n, 0] or a[0, j, 1] or a[n, j, 1])
    print("SE15  整圆末缝与四开有号等通量，边界值逐边核验")


def check_dual():
    ncase = 0
    for d in (2, 3, 4, 8, 13, 32):
        for length in (d, 3*d+1, 5*d):
            a = defaultdict(F)
            f = {(0, 0): F(1)}
            for r in range(d-1):
                out = defaultdict(F)
                for (x, y), m in f.items():
                    assert m == F(1, r+1)
                    h, v = m*F(x+1, r+2), m*F(y+1, r+2)
                    a[x+1, y, 1] += h
                    a[x, y+1, 0] -= v
                    out[x+1, y] += h
                    out[x, y+1] += v
                f = out
            w = defaultdict(F)
            for (x, y), m in f.items():
                assert m == F(1, d)
                for j in range(1, length+1):
                    a[x+j, y, 1] += m*F(length+1-j, length)
                    w[x+j, y] += m/length
            assert sum(w.values()) == 1 and sum(t*t for t in w.values()) == F(1, d*length)
            assert sum(x*x for x in a.values()) <= 1+log(d)+length/d
            for x, y in product(range(-1, d+length+1), range(-1, d+1)):
                assert curl(a, x, y) == int((x, y) == (0, 0))-w[x, y]
            ncase += 1
    print("SE60  双轴分叉、直行及逐面对偶散度，精确算例", ncase)


one = (1, 0, 0, 0)
unit_i = (0, 1, 0, 0)


def mul(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def times(t, q):
    return tuple(t*x for x in q)


def ds(q, r):
    return sum((x-y)**2 for x, y in zip(q, r))


def ad(q, n):
    return mul(mul(q, n), conj(q))


def seq(values):
    out = one
    for q in values:
        out = mul(out, q)
    return out


def rotate(t, n):
    return (cos(t), *(sin(t)*x for x in n[1:]))


def normal(pure=False):
    q = tuple(rng.gauss(0, 1) if not pure or i else 0 for i in range(4))
    return times(sum(x*x for x in q)**(-.5), q)


def check_column():
    a = (F(1, 2),)*4
    assert seq([a]*3) == times(-1, one)
    for n in (2, 3, 4, 7, 16, 33):
        u = [normal() for _ in range(n)]
        q = [times(6*rng.random(), normal()) for _ in range(n)]
        cost = []
        for sign in (-1, 1):
            h = one
            hh = one
            step = rotate(sign*pi/n, unit_i)
            v = []
            for t in range(n):
                v.append(mul(ad(conj(h), step), u[t]))
                h, hh = mul(h, u[t]), mul(hh, v[-1])
                assert ds(hh, mul(rotate(sign*pi*(t+1)/n, unit_i), h)) < 1e-22
            assert ds(hh, times(-1, h)) < 1e-22
            cost.append(sum(mul(x, y)[0] for x, y in zip(v, q)))
        base = sum(mul(x, y)[0] for x, y in zip(u, q))
        assert abs(sum(cost)/2-cos(pi/n)*base) < 1e-10
        assert base-sum(cost)/2 <= 3*pi*pi/n
    print("SE49  非交换整柱三角换元和双向几何平均，R=2,3,4,7,16,33")


def check_triangular():
    # 四个正向边为 01,12,32,03。根为 1，树含顺边和逆边。
    q8 = [tuple(sign*int(i == j) for j in range(4))
          for i in range(4) for sign in (-1, 1)]

    def axes(u):
        n0 = ad(u[0], unit_i)
        n2 = ad(conj(u[1]), unit_i)
        n3 = ad(u[2], n2)
        return n0, unit_i, n3, n0

    def transform(u, sign):
        n = axes(u)
        v = tuple(mul(times(sign, axis), x) for x, axis in zip(u, n))
        assert v[0] == mul(u[0], times(sign, unit_i))
        assert axes(v) == n
        return v

    seen = set()
    for u in product(q8, repeat=4):
        v = transform(u, 1)
        assert transform(v, -1) == u
        seen.add(v)
    assert len(seen) == 8**4
    print("SE61  Q8 树搬运与非树边换元，逐一双射", len(seen))


def check_face():
    # 轴从原正边起点读。角和为 pi*tau+r，两边取真实逆。
    worst = 0
    for i in range(3000):
        tau = i % 2
        u = [normal() for _ in range(4)]
        n = [normal(True) for _ in range(4)]
        s = 10**rng.uniform(-4, 0)
        if i % 3 == 0:
            # 接近平坦的非交换例。
            u[3] = seq([u[0], u[1], conj(u[2]), rotate(s, unit_i)])
            n[1] = ad(conj(u[0]), n[0])
            n[2] = ad(conj(u[1]), n[1])
            n[3] = ad(u[2], n[2])
        theta = [rng.uniform(-s, s) for _ in range(3)]
        r = rng.uniform(-s*s, s*s)
        theta.append(theta[0]+theta[1]-theta[2]-tau*pi-r)
        starts, ends = (0, 1, 3, 0), (1, 2, 2, 3)

        def face(v):
            return seq([v[0], v[1], conj(v[2]), conj(v[3])])

        p = face(u)
        plus = []
        for sign in (1, -1):
            v = [mul(rotate(sign*theta[j], n[starts[j]]), u[j]) for j in range(4)]
            plus.append((-1)**tau*face(v)[0])
        lhs = p[0]-sum(plus)/2
        mismatch = sum(ds(n[x], ad(e, n[y])) for x, y, e in zip(starts, ends, u))
        rhs = r*r+sum(t*t for t in theta)*(ds(p, one)+mismatch)
        assert lhs <= 100*rhs+1e-12
        worst = max(worst, (lhs-1e-12)/rhs)
    print("SE62  3000 份双号四元数面，右侧用实弧差时最大测试比", round(worst, 6))



def check_segment():
    # 条件二元链。逐边权 1+(s a_i) u_i，以有理数做精确导数。
    def pairmul(u, v):
        x, dx = u
        y, dy = v
        return x*y, dx*y+x*dy

    for h in range(2, 9):
        a = [F(1+(i % 3), 5)*(-1)**(i//2) for i in range(h)]
        s = F(3, 4)
        ex = [F(0), F(0)]
        for u in product((-1, 1), repeat=h):
            p, w = 1, (1, 0)
            for t, b in zip(u, a):
                p *= t
                w = pairmul(w, (1+s*b*t, b*t))
            if p == 1:
                for j in (0, 1):
                    ex[j] += F(w[j], 2**(h-1))
        exact = (1, 0)
        for b in a:
            exact = pairmul(exact, (s*b, b))
        assert ex == [1+exact[0], exact[1]]
    for s in (1, 2, 7, 15):
        h = 20*s
        q = exp(-asinh(1/(4*s))*h)
        direct = sum((j+1)**2*q**j for j in range(1, 40))
        assert abs(direct-((1+q)/(1-q)**3-1)) < 1e-14
        # 由 I_j 的正幂级数核查相邻比的上端。
        def bessel(j):
            z = 6*s
            term = (z/2)**j/factorial(j)
            res = term
            for n in range(1, 220):
                term *= (z/2)**2/((n+j)*n)
                res += term
            return res
        for j in range(1, 18):
            ratio = bessel(j+1)/bessel(j)
            assert 0 < ratio < exp(-asinh((2*j+1)/(12*s)))
    # Haar 帽子。用中点积分独立查一次。
    p = 1/4-1/(2*pi)
    mid = sum(sin(pi*(i+.5)/(4*10000))**2 for i in range(10000))/20000
    assert abs(p-mid) < 1e-9
    print("SE26–30  Bessel 比、逐项 Fourier 和、条件二元链及帽概率", round(p, 10))


def check_mixed():
    # 5 条边，核 prod(1+rho*x_i*y_i)，底测度一份全体、一份乘积为 +1。
    # 两步核和一阶 rho 导数直接枚举，归一谱由字符与补集配对。
    h = 5
    rho = F(1, 9)
    points = list(product((-1, 1), repeat=h))
    even = [x for x in points if sum(x) % 4 == h % 4]
    assert len(even)*2 == len(points)

    def kernel(x, y):
        k = sum(a != b for a, b in zip(x, y))
        w = (1-rho)**k*(1+rho)**(h-k)
        return w, w*((h-k)/(1+rho)-k/(1-rho))

    q = [[kernel(x, y) for y in even] for x in points]
    scale = F(1, len(even))
    j = [[scale*x[0] for x in r] for r in q]
    dj = [[scale*x[1] for x in r] for r in q]
    sq = mm(j, transpose(j))
    dsq = add(mm(dj, transpose(j)), mm(j, transpose(dj)))
    eps = (2*rho/(1+rho**2))**h
    for a, x in enumerate(points):
        for b, y in enumerate(points):
            k = sum(v != w for v, w in zip(x, y))
            ordinary = (1-rho**2)**k*(1+rho**2)**(h-k)
            dord = ordinary*2*rho*((h-k)/(1+rho**2)-k/(1-rho**2))
            parity = (2*rho)**h*(-1)**x.count(-1) if not k else 0
            assert sq[a][b]/scale == ordinary+parity
            assert dsq[a][b]/scale == dord+h*parity/rho
            assert abs(parity) <= eps*ordinary
    # 解析字符计算与受限矩阵的带平移闭迹交叉核对。
    t = [j[points.index(x)] for x in even]
    for shift in range(h):
        def move(x):
            return x[shift:]+x[:shift]
        lhs = sum(t[i][even.index(move(x))] for i, x in enumerate(even))
        rhs = F(0)
        for mask in points:
            k = mask.count(-1)
            if k <= h//2 and move(mask) == mask:
                rhs += rho**k+rho**(h-k)
        assert lhs == rhs
    nu = sorted(((rho**k+rho**(h-k))/(1+rho**h)
                 for k in (x.count(-1) for x in points) if k <= h//2), reverse=True)
    mu = sorted((rho**x.count(-1) for x in points), reverse=True)
    err = max(abs(x*x-y*y) for x, y in zip(mu, nu+[0]*len(nu)))
    assert err < 4*eps
    print("SE34–36  两步核及一导精确比较，5 个平移迹，根平方最大差", float(err))


def check_cubature():
    # t 变量的二点 Gauss 规则。两角等距消掉全部频率 1,...,6。
    t = [(.5+s/sqrt(12)) for s in (-1, 1)]
    theta = [2*pi*j/7 for j in range(7)]
    for a, b in product(range(4), repeat=2):
        if a+b > 3:
            continue
        mom = sum(v**a*(1-v)**b for v in t)/2
        exact = factorial(a)*factorial(b)/factorial(a+b+1)
        assert abs(mom-exact) < 1e-13
    for n in range(1, 7):
        assert abs(sum(complex(cos(n*z), sin(n*z)) for z in theta)) < 1e-12
    for p in (5, 9, 16, 24):
        coeff = [1]+[0]*p
        for q in range(1, 8):
            coeff = [sum(coeff[j]*(k-j+1)**2 for j in range(k+1)) for k in range(p+1)]
            z = F(p, p+q)
            assert sum(coeff) <= z**(-p)*((1+z)/(1-z)**3)**q
        assert coeff[-1] == sum(comb(7, i)*comb(p-i+20, 20)
                                for i in range(min(7, p)+1))
    assert 24+1024*log(24*exp(1)/1024) < -1900
    assert 24-128 < -48 and 2*24-256 < -48
    print("SE38–40  Hopf 低次矩、总次数维数和 Taylor 指数预算")


def check_center():
    # 直接递推 chi_1^n 的每个系数。
    coeff = Counter({0: 1})
    for j in range(81):
        if j % 2 == 0:
            n = j//2
            assert coeff[0] == comb(2*n, n)//(n+1)
        nxt = Counter()
        for k, c in coeff.items():
            nxt[k+1] += c
            if k:
                nxt[k-1] += c
        coeff = nxt
    for b in (.75, .90, .99):
        n = next(n for n in range(1, 1000)
                 if F(comb(2*n, n), 4**n*(n+1)) > b**(2*n))
        assert n > 0
    # 非乘积违例掩码。每一位改为 0 后的条件概率至少由最小条件值控制。
    masks = list(product((0, 1), repeat=5))
    weights = {x: F(1+2**sum(x)+3*x[0]*x[1]) for x in masks}
    den = sum(weights.values())
    p = {x: y/den for x, y in weights.items()}
    pstar = min(p[x]/(p[x]+p[x[:j]+(1,)+x[j+1:]])
                for x in masks for j in range(5) if not x[j])
    q = {x: p[x]*F(1, 9**sum(x)) for x in masks}
    denq = sum(q.values())
    q = {x: y/denq for x, y in q.items()}
    empty = p[(0,)*5]
    assert all(p[x]*pstar**sum(x) <= empty for x in masks)
    kl = sum(q[x]*log(q[x]/p[x]) for x in masks)
    ent = -sum(q[x]*log(q[x]) for x in masks)
    count = sum(q[x]*sum(x) for x in masks)
    assert -log(empty) <= kl+ent-count*log(pstar)
    # 近重首根。矩阵值差趋零，导数矩阵完全一样。
    for delta in (1e-2, 1e-4, 1e-8):
        slope = delta/sqrt(delta**2+delta**4)
        assert slope > .999 and slope < 1.000001
    print("SE37,43–51  80 次字符递推、非独立掩码熵和近重首根斜率")


def check_tree():
    # 与正文同一中心小方格连接法。逐层核对连通、直径与树路的祖块限制。
    def build(lo, size):
        vertices = list(product(*(range(x, x+n) for x, n in zip(lo, size))))
        root = vertices[0]
        if len(vertices) == 1:
            return
        dims = [[(x, n)] if n == 1 else [(x, n//2), (x+n//2, n-n//2)]
                for x, n in zip(lo, size)]
        corners = {}
        for bits in product(*(range(len(d)) for d in dims)):
            fields = [d[i] for d, i in zip(dims, bits)]
            sublo, subsize = zip(*fields)
            build(sublo, subsize)
            corners[bits] = tuple(x if i else x+n-1 for i, (x, n) in zip(bits, fields))
        for bits, vertex in corners.items():
            if any(bits):
                i = bits.index(1)
                w = corners[bits[:i]+(0,)+bits[i+1:]]
                assert sum(abs(x-y) for x, y in zip(vertex, w)) == 1
                graph[vertex].add(w)
                graph[w].add(vertex)
        # 上层树边尚未加入，因此可以在整张已建图上做该子树的 BFS。
        def farthest(x):
            todo = deque([x])
            dist = {x: 0}
            while todo:
                p = todo.popleft()
                for y in graph[p]:
                    if y not in dist:
                        dist[y] = 1+dist[p]
                        todo.append(y)
            assert len(dist) == len(vertices)
            return p, dist[p]
        diam = farthest(farthest(root)[0])[1]
        assert diam <= 15*(2**ceil(log(max(size), 2))-1)
    total = 0
    for size in ((2, 2, 2, 2), (4, 4, 3, 2), (8, 8, 5, 7), (8, 8, 8, 8)):
        graph = defaultdict(set)
        build((0,)*4, size)
        assert sum(map(len, graph.values())) == 2*(len(graph)-1)
        total += len(graph)
    print("SE58–59  混合奇偶边长的四维分层树，逐层连通与直径，顶点总数", total)


def check_posterior():
    # G=Z/4，两个轨道。核为两个小核的张量积。
    # 非平凡字符本征值按 r=1,2,3 为 5,3,5。平凡根为 11。
    circ = [6, 2, 1, 2]
    other = [[3, 1], [1, 2]]
    kernel = [[other[i//4][j//4]*circ[(i-j) % 4] for j in range(8)]
              for i in range(8)]
    q = F(5, 11)
    bounds, mode_sq = {}, {}
    for length in range(1, 13):
        power = mpow(kernel, length)
        worst = F(0)
        mode_sq[length] = F(0)
        for row in power:
            for start in (0, 4):
                values = row[start:start+4]
                den = sum(values)
                tv2 = sum(abs(F(v, den)-F(1, 4)) for v in values)
                sorted_values = sorted(values, reverse=True)
                assert tv2 == 2*max(F(sum(sorted_values[:j]), den)-F(j, 4)
                                    for j in range(5))
                for mode in (1, 2, 3):
                    cosine = [1, 0, -1, 0]
                    sine = [0, 1, 0, -1]
                    double = sum((1-cosine[(mode*(i-j)) % 4])*a*b
                                 for i, a in enumerate(values) for j, b in enumerate(values))
                    real = sum(cosine[(mode*i) % 4]*a for i, a in enumerate(values))
                    imag = sum(sine[(mode*i) % 4]*a for i, a in enumerate(values))
                    assert den**2-double == real**2+imag**2
                    score = 1-F(double, den**2)
                    assert 0 <= score <= min(1, tv2**2)
                    mode_sq[length] = max(mode_sq[length], score)
                worst = max(worst, tv2)
        assert q**length <= worst
        assert mode_sq[length] == q**(2*length)
        if length >= 2:
            # 用 18 归一真实核到 [1/18,1]。
            assert worst <= 18**2*q**(length-2)
        bounds[length] = worst
        for left in range(1, length):
            assert worst <= bounds[left]*bounds[length-left]
            assert mode_sq[length] <= mode_sq[left]*mode_sq[length-left]
    print("SE64–70  两轨道四平移的开链后验、降序部分和、双链及收缩，长度 1 至 12")


def audit_text():
    path = Path(__file__).with_name("README.md")
    s = path.read_text(encoding="utf-8")
    tags = [int(t) for t in re.findall(r"\\tag\{SE(\d+)\}", s)]
    assert tags == list(range(1, len(tags)+1)), tags
    assert len(tags) == 70
    # 忽略矩阵、分行公式的双反斜线间距标记。
    body = s.replace("\\\\", "")
    assert body.count(r"\[") == body.count(r"\]") and body.count(r"\(") == body.count(r"\)")
    for href in re.findall(r"\]\((\.\./[^)]*)\)", s):
        assert (path.parent/href.split("#")[0]).exists(), href
    print("文内连续式号、块公式定界符及仓内相对链接核验，式数", len(tags))


if __name__ == "__main__":
    check_strips()
    check_laplace()
    check_gram()
    check_background()
    check_dual()
    check_column()
    check_triangular()
    check_face()
    check_segment()
    check_mixed()
    check_cubature()
    check_center()
    check_tree()
    check_posterior()
    audit_text()
    print("SE 复算通过。有限代数与离散对照不构成 Wilson 渐近结论的证明。")

