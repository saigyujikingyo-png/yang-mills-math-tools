#!/usr/bin/env python3
"""TW151 的独立有限核算。仅用 Python 标准库，不写文件。"""
from fractions import Fraction as F
from itertools import product
from math import comb, cos, exp, log, pi, sin, sqrt
from pathlib import Path
from random import Random
import re

rng = Random(15120261216)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(t, a):
    return tuple(t*x for x in a)


def norm2(a):
    return dot(a, a)


def unit(a):
    return scale(1/sqrt(norm2(a)), a)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def tr(a):
    return list(zip(*a))


def mm(a, b):
    c = tr(b)
    return [[dot(x, y) for y in c] for x in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def plus(a, b):
    return [add(x, y) for x, y in zip(a, b)]


def times(c, a):
    return [scale(c, x) for x in a]


def prod(a, b):
    return [[x*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def hs(a):
    return sqrt(sum(map(norm2, a)))


def power(a, n):
    t = eye(len(a))
    while n:
        if n & 1:
            t = mm(t, a)
        n //= 2
        if n:
            a = mm(a, a)
    return t


def block(a, b, c, d):
    return [list(x)+list(y) for x, y in zip(a, b)] + [list(x)+list(y) for x, y in zip(c, d)]


def inverse_det(a):
    n = len(a)
    z = [list(map(F, x))+list(map(F, y)) for x, y in zip(a, eye(n))]
    det = F(1)
    for i in range(n):
        k = next(k for k in range(i, n) if z[k][i])
        if k != i:
            z[i], z[k] = z[k], z[i]
            det = -det
        d = z[i][i]
        det *= d
        z[i] = scale(1/d, z[i])
        for j in range(n):
            if j != i:
                z[j] = sub(z[j], scale(z[j][i], z[i]))
    return [x[n:] for x in z], det


def det(a):
    return inverse_det(a)[1]


def close(x, y, tol=1e-10):
    assert abs(x-y) <= tol*max(1, abs(x), abs(y)), (x, y)


def randmat(n, m):
    return [[rng.randrange(-3, 4) for _ in range(m)] for _ in range(n)]


def audit():
    for _ in range(24):
        a = eye(3) + randmat(4, 3)
        b = randmat(7, 2)
        z = block(a, b, [[0]*3]*2, [[2, 1], [0, 3]])
        gram = mm(tr(z), z)
        inv, d = inverse_det(mm(tr(a), a))
        comp = plus(eye(7), times(-1, mm(a, mm(inv, tr(a)))))
        schur = plus([[4, 2], [2, 10]], mm(tr(b), mm(comp, b)))
        assert det(gram) == d*det(schur) >= 36*d
        # 左乘点行的三角块。对多种非正交点微分独立检查 TW4。
        w = plus(times(100, eye(5)), randmat(5, 5))
        u, v = [r[:3] for r in w[:3]], [r[3:] for r in w[:3]]
        p, q = [r[:3] for r in w[3:]], [r[3:] for r in w[3:]]
        j = randmat(3, 2)
        r = plus(u, mm(j, p))
        s = plus(v, mm(j, q))
        assert det(w)/det(r) == det(plus(q, times(-1, mm(p, mm(inverse_det(r)[0], s)))))
    for m in [1, 3, 8, 63, 127, 1024]:
        for z in (0, 1/(64*m), 1/(16*m), .23/m, 1/m, 1.7/m, 3/m, .25, .9, 1):
            if z > 1:
                continue
            err = log(max(z, 1/(16*m))) + sum((1-z)**i/i for i in range(1, m+1))
            assert abs(err) <= 4*exp(-m*z/2)+1e-13
    print("TW1–8   截面 Schur 两式及懒步截断通过")


ONE = (1., 0., 0., 0.)


def qmul(x, y):
    a, b = x[0], y[0]
    p, q = x[1:], y[1:]
    return (a*b-dot(p, q),) + add(add(scale(a, q), scale(b, p)), cross(p, q))


def qinv(q):
    return (q[0],) + scale(-1, q[1:])


def qprod(seq):
    v = ONE
    for x in seq:
        v = qmul(v, x)
    return v


def adj(q, x):
    return qprod([q, (0.,)+tuple(x), qinv(q)])[1:]


def quat():
    return unit([rng.gauss(0, 1) for _ in range(4)])


def qexp(t, n):
    return (cos(t),) + scale(sin(t), n)


def sgn(x):
    return -1 if x < 0 else 1


def paired_face():
    for j in range(1200):
        edges = [quat() for _ in range(4)]
        axes = [unit(quat()[1:]) for _ in range(4)]
        angles = [rng.uniform(-pi, pi) for _ in range(3)]
        w, eta = rng.random(), (-1)**j
        angles.append(angles[0]+angles[1]-angles[2] - pi*((1-eta)//2-w))
        u = qprod([edges[0], edges[1], qinv(edges[2]), qinv(edges[3])])
        ori = [(0, 1), (1, 2), (3, 2), (0, 3)]
        b2 = sum(norm2(sub(axes[x], adj(edges[i], axes[y]))) for i, (x, y) in enumerate(ori))
        cost = 0
        for sign in [-1, 1]:
            v = [qmul(qexp(sign*t, axes[x]), e) for t, e, (x, y) in zip(angles, edges, ori)]
            # 父在终点的树边。给定父轴，先搬运再左乘等于直接右乘。
            x, y = ori[2]
            a = qmul(qexp(angles[2], adj(edges[2], axes[y])), edges[2])
            bb = qmul(edges[2], qexp(angles[2], axes[y]))
            assert norm2(sub(a, bb)) < 1e-26
            cost += (u[0]-eta*qprod([v[0], v[1], qinv(v[2]), qinv(v[3])])[0])/2
        assert cost <= 40*(w*w+norm2(angles)*(norm2(sub(ONE, u))+b2))+1e-12
    print("TW9     非交换反向边和双号面通过")


def rotlift(a):
    # 从旋转矩阵构造 qq^t，取其最大对角元所在列。
    t = trace(a)
    q = [[0.]*4 for _ in range(4)]
    q[0][0] = 1+t
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        q[i+1][i+1] = 1+2*a[i][i]-t
        q[0][i+1] = q[i+1][0] = a[k][j]-a[j][k]
        q[j+1][k+1] = q[k+1][j+1] = a[j][k]+a[k][j]
    return unit(q[max(range(4), key=lambda i:q[i][i])])


def move(v, d, lengths):
    i = abs(d)-1
    u = list(v)
    u[i] = (u[i]+sgn(d)) % lengths[i]
    return tuple(u)


def plaquette(i, j):
    return (i, j, -i, -j)


def frame_test():
    lengths = (5, 5, 5, 4)
    nodes = list(product(*(range(x) for x in lengths)))
    links = {(v, d):quat() for v in nodes for d in range(1, 5)}
    A, B = plaquette(2, 1), plaquette(1, 3)

    def walk(v, path, data=links):
        res = ONE
        for d in path:
            w = move(v, d, lengths)
            q = data[v, d] if d > 0 else qinv(data[w, -d])
            res = qmul(res, q)
            v = w
        return res

    def sq(q, rounded):
        ad = 4*q[0]**2-1
        return ((round(ad, 13) if rounded else ad)+1)/4

    def ip(x, y, a, b, rounded):
        return (sq(qmul(x, qinv(y)), rounded)-sq(qmul(x, y), rounded))/(4*a*b)

    loops, lifts, rec = {}, {}, {}
    for v in nodes:
        p, q = walk(v, A), walk(v, B)
        x = scale(sgn(p[0]), p[1:])
        y = scale(sgn(q[0]), q[1:])
        e, g = unit(x), unit(cross(x, y))
        lifts[v] = rotlift(tr([e, cross(g, e), g]))
        loops[v] = p, q, qmul(p, q)
        assert norm2(sub(loops[v][2], walk(v, A[:-1]+B[1:]))) < 1e-25
        for rounded in (False, True):
            a, b = sqrt(sq(p, rounded)), sqrt(sq(q, rounded))
            d = ip(p, q, a, b, rounded)
            u = sqrt(1-a*a)
            x = (u, 0, 0)
            y = (d/u, sqrt(1-b*b-(d/u)**2), 0)
            z = add(add(scale(a, y), scale(b, x)), cross(x, y))
            rec[v, rounded] = (a, b, a*b-d), (x, y, z)
    recovered, signs, noisy = {}, {}, {}
    worst = 0
    for (v, d), edge in links.items():
        w = move(v, d, lengths)
        ref = qprod([qinv(lifts[v]), edge, lifts[w]])
        for rounded in (False, True):
            scalars, rows = rec[v, rounded]
            ys = []
            for b, right in zip(rec[w, rounded][0][:2], loops[w][:2]):
                y = qprod([edge, right, qinv(edge)])
                b0, b1, b2 = [ip(x, y, a, b, rounded) for x, a in zip(loops[v], scalars)]
                r0, r1, r2 = rows
                x0 = b0/r0[0]
                x1 = (b1-r1[0]*x0)/r1[1]
                x2 = (b2-r2[0]*x0-r2[1]*x1)/r2[2]
                ys.append((x0, x1, x2))
            e, g = unit(ys[0]), unit(cross(*ys))
            q = rotlift(tr([e, cross(g, e), g]))
            q = scale(sgn(dot(q, (.4, -.2, .3, .9))), q)
            sign = sgn(dot(q, ref))
            err = sqrt(norm2(sub(q, scale(sign, ref))))
            if rounded:
                noisy[v, d] = q
                worst = max(worst, err)
                assert sign == signs[v, d]
            else:
                assert err < 2e-7, (v, d, err)
                recovered[v, d] = q
                signs[v, d] = sign
    assert worst < 2e-6, worst

    def zeta(v, p):
        raw = sgn(walk(v, p)[0])
        out = raw*sgn(walk(v, p, recovered)[0])
        assert out == raw*sgn(walk(v, p, noisy)[0])
        return out

    def cycle(v, i):
        c = 1
        for _ in range(lengths[i-1]):
            c *= signs[v, i]
            v = move(v, i, lengths)
        return c

    # 检查全体空间基点和三种方向的片间相对号、平移伴随号。
    for start in nodes[:80]:
        for i in (1, 2, 3):
            c = cycle(start, i)
            for j in range(1, 5):
                if i == j:
                    continue
                v = start
                for _ in range(2 if j == 4 else 1):
                    for _ in range(5):
                        c *= zeta(v, plaquette(i, j))
                        v = move(v, i, lengths)
                    v = move(v, j, lengths)
                assert c == cycle(v, i)
                c = cycle(start, i)
    print(f"TW11–12,34–35   {len(links)} 根边的短环标架、条带和舍入通过，最大弦误差 {worst:.2g}")


def filling_test():
    # 覆盖平面上对每根横边向下填至公共基线，重叠模二消去。
    def area(seq):
        x = y = 0
        edges = []
        for i in seq:
            if abs(i) == 1:
                x += sgn(i)
            else:
                edges.append((x, min(y, y+sgn(i))))
                y += sgn(i)
        if x or y:
            return None
        cells = set()
        for x, y in edges:
            for u in range(min(0, x), max(0, x)):
                cells.symmetric_difference_update({(u, y)})
        return len(cells)

    for size in (4, 6, 8):
        top = 0
        for seq in product((-2, -1, 1, 2), repeat=size):
            a = area(seq)
            if a is None:
                continue
            v = sum(abs(t) == 1 for t in seq)
            assert 4*a <= v*(size-v)
            top = max(top, a)
        assert top == (size//4)*((size+3)//4)
    # 周期 4×3，枚举同一边界的全部二维填充。
    masks = []
    for t, x in product(range(4), range(3)):
        masks.append((1 << (3*t+x)) ^ (1 << (3*((t+1)%4)+x))
                     ^ (1 << (12+3*t+x)) ^ (1 << (12+3*t+(x+1)%3)))
    target = 7 ^ (7 << 6)
    ways = []
    for s in range(1 << 12):
        z = 0
        for i, mask in enumerate(masks):
            if s & (1 << i):
                z ^= mask
        if z == target:
            ways.append(s.bit_count())
    assert ways == [6, 6]
    print("TW13    长度 4、6、8 全闭路面积及二维环面互补填充通过")


def center_test():
    # 空间平移同时改变第一中心位。漏掉这一伴随号会选错最大标记根。
    alpha = .31
    beta = (.74, .52, .25)
    states = list(product(range(2), range(8)))
    idx = {s:i for i, s in enumerate(states)}

    def kernel(u, v):
        i, c = u
        j, d = v
        t = (c ^ i) ^ (d ^ j)
        q = 1+alpha*(-1)**(i+j)
        for k, w in enumerate(beta):
            q *= 1+w*(-1)**((t >> k) & 1)
        return q

    h = [[kernel(x, y) for y in states] for x in states]
    h = times(1/hs(h), h)
    h2 = mm(h, h)
    xh = 1/trace(mm(h2, h2))
    ratios = [sum(h2[k][idx[i, c ^ g]] for k, (i, c) in enumerate(states)) for g in range(8)]
    r = [0.]*8
    error, energy, sqdiff = 0, 0, 0
    for i, j in product(range(2), repeat=2):
        q = [8*h[idx[i, 0]][idx[j, z]]**2 for z in range(8)]
        p = sum(q)
        error += p-max(q)
        for g in range(8):
            r[g] += sum(sqrt(q[z]*q[z ^ g]) for z in range(8))
        alphas = [sum((-1)**((eta & z).bit_count())*sqrt(q[z]/(8*p))
                      for z in range(8)) for eta in range(8)]
        close(norm2(alphas), 1)
        energy += p*norm2(alphas[1:])
        sqdiff += sum((sqrt(v)-sqrt(p/8))**2 for v in q)
    for a, b in zip(ratios, r):
        close(a, b)
    assert max((1-sqrt(1-v*v))/2 for v in r[1:]) <= error <= sum(r[1:])/2
    close(xh*energy, xh*(1-sum(ratios)/8))
    assert sqdiff <= 2*energy + 1e-12
    shift = [idx[1-i, c ^ 1] for i, c in states]
    wrong = [idx[1-i, c] for i, c in states]
    for i, j in product(range(16), repeat=2):
        close(h[i][j], h[shift[i]][shift[j]])
    a = [(-1)**i for i, c in states]
    b = [(-1)**((c ^ i) & 1) for i, c in states]
    top = sum(h[0])
    close(dot(a, [dot(x, a) for x in h])/(16*top), alpha)
    close(dot(b, [dot(x, b) for x in h])/(16*top), beta[0])
    assert all(b[i] == b[shift[i]] == -b[wrong[i]] for i in range(16))
    assert beta[0] > alpha
    print("TW14–16   八中心字符、扭比、最佳判错及非平凡平移号通过")


def cold_test():
    # 每步 T 为正的秩三核，实数读数为第一步作用插入。小格内存在非零变化。
    u = [.69, .70, 1.0, .99]
    v = [.2, .21, -.31, -.32]
    w = [.07, .06, .12, .13]
    t = mm(tr([u, v, w]), [u, v, w])
    a = [[(7*i+3*j+1) % 12 for j in range(4)] for i in range(4)]
    z = trace(power(t, 4))
    b = times(1/sqrt(z), power(t, 2))
    # 第一个半圆两步，插入在第一步，独立对所有中间状态求和。
    f = [[sum(t[i][k]*a[i][k]*t[k][j] for k in range(4)) /
          sum(t[i][k]*t[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    h = [[0.]*2 for _ in range(2)]
    hb = [[0.]*2 for _ in range(2)]
    eps = 0
    for i, j in product(range(2), repeat=2):
        cells = [(2*i+x, 2*j+y) for x, y in product(range(2), repeat=2)]
        vals = [b[x][y] for x, y in cells]
        eps = max(eps, log(max(vals)/min(vals)))
        h[i][j] = sqrt(norm2(vals))
        hb[i][j] = sum(f[x][y]*b[x][y]**2 for x, y in cells)/h[i][j]
    assert .001 < eps < .1
    assert abs(hs(h)-1) < 1e-12
    true_v = prod(t, a)
    for m in [2, 3, 4, 5, 7, 11, 64, 129]:
        full = trace(mm(true_v, power(t, 2*m-1)))/trace(power(t, 2*m))
        arc = trace(mm(prod(b, f), power(b, m-1)))/trace(power(b, m))
        close(full, arc)
        estimate = trace(mm(hb, power(h, m-1)))/trace(power(h, m))
        if m == 2:
            close(full, estimate)
        assert abs(estimate-full) <= 12*m*eps
        assert abs(log(trace(power(h, m))/trace(power(b, m)))) <= m*eps

    def perron(a, g):
        x = unit([1]*len(a))
        for _ in range(80):
            x = unit([dot(r, x) for r in a])
        return dot(x, [dot(r, x) for r in g])/dot(x, [dot(r, x) for r in a])

    close(perron(t, true_v), full)
    close(perron(h, hb), estimate)
    # 一次条件插入应与配分的定格数裸导数一致。
    def logz(s):
        ts = [[x*exp(-s*y) for x, y in zip(row, ar)] for row, ar in zip(t, a)]
        return log(trace(power(ts, 8)))
    ds = 1e-6
    close((logz(-ds)-logz(ds))/(16*ds),
          trace(mm(true_v, power(t, 7)))/trace(power(t, 8)), 1e-8)
    print("TW17–19   普通半圆条件插入、有限分箱、定格导数及真空极限通过")


def reconnection():
    h = [[5, 2, 1, 3], [2, 5, 3, 1], [1, 3, 9, 4], [3, 1, 4, 9]]
    h = times(1/hs(h), h)
    shift = [1, 0, 3, 2]
    for n in [1, 2, 3]:
        p = power(h, 2*n)
        for g in [list(range(4)), shift]:
            a, mass, lower = 0., 0., 0.
            order = 16
            coeff = [comb(2*i, i)/(4**i*(2*i-1)) for i in range(1, order+1)]
            for t in product(range(4), repeat=2*n):
                x, y = t[::2], t[1::2]
                u = v = 1
                for j in range(n):
                    u *= h[x[j]][y[j]]**2
                    v *= h[x[j+1] if j+1 < n else g[x[0]]][y[j]]**2
                z = (u-v)/(u+v)
                a += sqrt(u*v)
                mass += (u+v)/2
                lower += (u+v)/2*(1-sum(c*z**(2*i+2) for i, c in enumerate(coeff)))
            close(mass, 1)
            close(a, sum(p[i][g[i]] for i in range(4)))
            assert -1e-12 <= lower-a <= comb(2*order, order)/4**order <= 1/sqrt(order+1)
    xh = 1/trace(power(h, 4))
    s = times(sqrt(xh), h)
    pi0 = [[(int(i == j)-int(i == shift[j]))/2 for j in range(4)] for i in range(4)]
    u = mm(s, s)
    close(trace(u), trace(mm(u, u)))
    for j in range(1, 9):
        a, b = power(s, j), power(s, j+2)
        ga, gb = hs(a)/sqrt(xh), hs(b)/sqrt(xh)
        r = sum(dot(x, y) for x, y in zip(a, b))/hs(a)/hs(b)
        rg = (1+sum(dot(x, [x[k] for k in shift]) for x in a)/hs(a)**2)/2
        m = trace(mm(pi0, power(u, j)))
        c = trace(power(u, j+2))-2*trace(power(u, j+1))+trace(power(u, j))
        close(m, hs(mm(a, pi0))**2)
        close(m, xh*ga**2*(1-rg))
        close(c, hs(plus(a, times(-1, b)))**2)
        close(c, xh*((gb-ga)**2+2*ga*gb*(1-r)), 1e-8)
    print("TW20–23,30   全枚举循环改接、来源矩和两份平方距离通过")


def poly_eval(c, x):
    y = 0
    for t in reversed(c):
        y = y*x+t
    return y


def dirichlet(n, z):
    a = [F(1)]+[F(0)]*n
    b = [F(-1), 2/z]+[F(0)]*(n-1)
    c = add(a, scale(2, b))
    for _ in range(2, n+1):
        a, b = b, sub(sub(scale(4/z, [0]+list(b[:-1])), scale(2, b)), a)
        c = add(c, scale(2, b))
    return scale(F(1, 2*n+1), c)


def regularizer(n):
    delta = F(1, (2*n+1)**2)
    bound = (3+4/delta)**(n+1)
    return delta, bound, delta/bound**2


def positive(a):
    # 齐次半正定阈值用有理数严格正定性从上方夹逼。
    while a:
        d = a[0][0]
        if d <= 0:
            return False
        a = [[a[i][j]-a[i][0]*a[0][j]/d for j in range(1, len(a))]
             for i in range(1, len(a))]
    return True


def ell(mu, n):
    _, _, reg = regularizer(n)
    moments = [sum(w*x**p for x, w in mu) for p in range(2*n+2)]
    lo, hi = F(0), max([F(1)]+[x for x, w in mu])
    for _ in range(44):
        b = (hi+lo)/2
        mat = [[b*(moments[i+j]+reg*(i == j))-moments[i+j+1]
                for j in range(n+1)] for i in range(n+1)]
        if positive(mat):
            hi = b
        else:
            lo = b
    return lo, hi


def certificates():
    for n in [1, 2, 3, 6, 15]:
        delta, cap, reg = regularizer(n)
        for z in [delta, F(1, 5), F(1), F(23, 8)]:
            c = dirichlet(n, z)
            assert poly_eval(c, z) == 1
            assert sum(abs(t) for t in c) <= cap
            for i in range(81):
                t = z*F(i, 80)
                assert (z-t)*poly_eval(c, t)**2 <= z*delta
    cases = [
        ([1]*35, []),
        ([50]*3+[22, 17, 8, 3, 2, 1], [3, 4, 5]),
        ([80, 65, 62, 26, 11, 9, 7, 4, 2, 1], [1, 3, 6, 7, 9]),
        ([110]*31+[75, 47, 16, 8, 4, 2, 1], [31, 32, 33]),
        ([1000]*4+[400, 11, 9, 7, 5, 3, 2, 1], list(range(4, 12))),
    ]
    for raw, idx in cases:
        x = [F(v*sum(raw), norm2(raw)) for v in raw]
        assert sum(x) == norm2(x)
        d = max(x)
        m = [(x[i], x[i]) for i in idx]
        c = [(t, t*(t-1)**2) for t in x]
        l = max([F(0)]+[t for t, w in m])
        mc, cc = sum(w for t, w in m), sum(w for t, w in c)
        for n in [1, 3, 5]:
            delta, _, reg = regularizer(n)
            l0, h0 = ell(c, n)
            lm, hm = ell(m, n)
            low, high = max(F(1), l0), max(F(1), h0)
            assert lm <= l and low <= d
            assert l-hm <= (mc+1)*delta
            assert (d-high)**3 <= (cc+1)*delta
            dx = max(0., float(d-high))
            assert dx**3*exp(4*n*sqrt(dx/(1+float(cc)**(1/3)))) <= 4*float(cc+delta)+1e-12
            assert float(lm)/(float(high)+float((cc+1)*delta)**(1/3)) <= float(l/d)+1e-10
            assert l/d <= (hm+(mc+1)*delta)/low
            # 若达到单侧前提，按不高于真实根的门槛验证其乘积式。
            if hm < l and n*hm >= 4*mc and mc:
                th = hm
                dd = l-th
                rhs = mc*(2*mc/(n*th))**n+reg*(2+2/th)**(2*n)
                assert log(float(dd/rhs)) <= float(4*mc/th)*max(0, log(float(th/dd)))+1e-8
    # 单侧证书故意只取真实最大根，去掉其余小根时仍有正则偏差。
    for th, n in [(F(1), 7), (F(3, 5), 9)]:
        _, _, reg = regularizer(n)
        l = th+reg/1000
        assert n*th >= 4*l
        assert l*(l-th)*sum(l**(2*j) for j in range(n+1)) <= th*reg
        assert l-th <= l*(2*l/(n*th))**n+reg*(2+2/th)**(2*n)
    print("TW24–29   有理 Hankel 夹逼、Dirichlet 多项式和门槛余量通过")


def rank_precision():
    # 直接用公共本征基比较两个大小 2h 的正矩阵。
    for h in [8, 80, 800, 8000]:
        a = 1-1/h
        data = []
        for xi in [.12, .65]:
            k = [1]+[a]*(h-1)+[a*xi]
            hroot = unit(k)
            xh = 1/sum(t**4 for t in hroot)
            z = [xh*t*t for t in hroot]
            m = z[-1]
            c = sum(v*(v-1)**2 for v in z)
            assert c+m < 3 and .9*h < xh < 1.2*h
            close(z[-1]/max(z), (xi*a)**2)
            data.append(hroot)
        scaled = sqrt(h*norm2(sub(*data)))
        assert .4 < scaled < .7
    for e in (0, 7.2, 32, 38):
        for k in (100, 1000):
            q = exp(-e/k)
            close(q**(2*k), exp(-2*e))
            assert (q**(2*k) <= exp(-64)*(1+1e-10)) == (e >= 32)
    assert 2*pi < 32
    print("TW31–32   大重数扰动的临界精度和 32 归一通过")


def one_width():
    # h=1000 对。从 20 对中各取一个标记向量，核的其余反对称根为零。
    n = 4
    theta = F(1, 2)-F(1, 2*n+1)
    h = 1000
    weights = [1000]+[999]*(h-1)+[380]*20
    total = sum(weights)
    a = F(norm2(weights), total**2)
    p = [20*F(380, total)**j for j in range(2*n+3)]
    _, _, reg = regularizer(n)
    matrix = [[theta*a*p[i+j+1]-p[i+j+2]+theta*reg*a**(2*i+2)*(i == j)
               for j in range(n+1)] for i in range(n+1)]
    assert positive(matrix)
    assert p[1] <= 2*n*a
    assert F(380, total)/a < theta
    assert all(p[j] > (a/2)**j for j in range(1, 2*n+3))
    for i, j in product(range(n+1), repeat=2):
        u = i+j+1
        assert matrix[i][j] == (theta*(p[u]/a**u+reg*(i == j))-p[u+1]/a**(u+1))*a**(u+1)
    assert log(2)/32 < 100/(121*6)
    print("TW33    同宽有理系数矩阵不等式通过，等复制数的单幂上端均未通过")


def acceptance():
    # 精确有理的两种来源。单片边缘不均匀，奇数时会用到它的倒数。
    h = [[11, 2, 3], [2, 5, 1], [3, 1, 7]]
    norm = sum(norm2(row) for row in h)
    pi = [[F(x*x, norm) for x in r] for r in h]
    marg = [sum(r) for r in pi]
    assert len(set(marg)) == 3
    label = [[F((i+2*j+1) % 7, 7) for j in range(3)] for i in range(3)]
    ordinary = sum(sum(r) for r in prod(pi, label))
    for m in range(2, 8):
        mass_p = mass_q = affinity = marked = budget = 0
        for v in product(range(3), repeat=m):
            ring = 1
            for i, x in enumerate(v):
                ring *= h[x][v[(i+1) % m]]
            odd = m % 2
            p = marg[v[0]] if odd else F(1)
            q = pi[v[0]][v[1]]*pi[v[-1]][v[0]]/marg[v[0]] if odd else F(1)
            for i in range(odd, m, 2):
                p *= pi[v[i]][v[i+1]]
            for i in range(odd+1, m-odd, 2):
                q *= pi[v[i]][v[(i+1) % m]]
            assert p*q == F(ring**2, norm**m)
            mass_p += p
            mass_q += q
            source = p/(p+q)
            mixed = (p+q)/2
            budget += mixed*(1/mixed)
            assert mixed**2*source*(1-source) == p*q/4
            affinity += ring
            marked += ring*label[v[odd]][v[odd+1]]
        assert mass_p == mass_q == 1 and budget == 3**m
        assert affinity == trace(power(h, m))
        assert marked == trace(mm(prod(h, label), power(h, m-1)))
        if m == 2:
            assert marked/affinity == ordinary
    for p in (F(1, 100), F(1, 3), F(5, 7), F(99, 100)):
        reached, accept, expected = F(1), F(0), F(0)
        for i in range(1, 101):
            expected += reached
            accept += p*reached
            fail = (1-p)*reached/(2*i)
            assert fail == (1-p)**i*F(comb(2*i, i), 4**i*(2*i-1))
            reached = (1-p)*reached-fail
            assert p*expected == accept
            assert float(accept)-1e-15 <= sqrt(float(p)) <= float(accept)+1/sqrt(i+1)
    # TW40 在一个非秩一的逐项正核上直接取偶次幂检查。
    b = times(1/sqrt(norm), h)
    d = log(max(max(row)/min(row) for row in tr(b)))
    w = 1-exp(-d)
    vec = unit([1, 1, 1])
    for _ in range(200):
        vec = unit([dot(r, vec) for r in b])
    lam = dot(vec, [dot(r, vec) for r in b])
    ins = times(12, prod(b, label))
    vac = dot(vec, [dot(r, vec) for r in ins])/lam
    for m in (2, 6, 18, 48, 100, 220):
        z = trace(power(b, m))
        val = trace(mm(ins, power(b, m-1)))/z
        assert abs(val-vac) <= 24*exp(2*d)*w**(m-2)+1e-11
        assert z >= exp(-m*d)
    print("TW36–40   奇偶两来源全枚举、开方硬币、插入和真空余项通过")


def fusion():
    # 非正半定但逐项严格正的 H，避免把奇幂误当成谱正性。
    h = [[2, 4, 1], [4, 1, 3], [1, 3, 3]]
    assert h[0][0]*h[1][1] < h[0][1]**2
    f = [[F(7*i+2*j, 19) for j in range(3)] for i in range(3)]
    ins = prod(h, f)
    z1, z2 = trace(power(h, 2)), trace(power(h, 4))
    for j, l in product(range(1, 6), repeat=2):
        a, b = power(h, j), power(h, l)
        ga = mm(ins, power(h, j-1))
        combined = power(h, j+l)
        inserted = mm(ins, power(h, j+l-1))
        accepted = [[0]*3 for _ in range(3)]
        marked = [[0]*3 for _ in range(3)]
        for x, u, v, y in product(range(3), repeat=4):
            w = a[x][u]*a[x][v]*b[u][y]*b[v][y]
            accepted[x][y] += w
            marked[x][y] += w*F(ga[x][u], a[x][u])
        assert accepted == prod(combined, combined)
        assert marked == prod(inserted, combined)
        q = sum(sum(r) for r in accepted)
        assert F(q, trace(mm(a, a))*trace(mm(b, b))) >= F(z2, z1*z1)
        if l == j+1:
            assert sum(sum(r) for r in prod(ga, b)) == trace(mm(ins, power(h, 2*j)))
    print("TW41–43   非半正定逐项正核的四字母合成与标签递推通过")


def uniform_error():
    # 对称的贴近二周期核，奇次迹比偶次迹更易受扰动。
    h = [[.08, .58], [.58, .14]]
    h = times(1/hs(h), h)
    base = [(.2, .65), (.65, .4)]
    p = [h[i][j]**2*(base[i][j] if u else 1-base[i][j])
         for i, j, u in product(range(2), repeat=3)]
    q = p[:]
    q[0] += 1e-13
    q[7] -= 1e-13
    dd = sqrt(sum((sqrt(x)-sqrt(y))**2 for x, y in zip(p, q)))
    ee = max(max(row)/min(row) for row in tr(h))

    def read(v):
        a = [[sqrt(sum(v[4*i+2*j:4*i+2*j+2])) for j in range(2)] for i in range(2)]
        lam = (trace(a)+sqrt((a[0][0]-a[1][1])**2+4*a[0][1]**2))/2
        g = [[12*v[4*i+2*j+1]/a[i][j] for j in range(2)] for i in range(2)]
        vec = unit([a[0][1], lam-a[0][0]])
        act = dot(vec, [dot(row, vec) for row in g])/lam
        return times(1/lam, a), times(1/lam, g), act
    a, ins, vac = read(p)
    b, ins2, vac2 = read(q)
    assert abs(vac-vac2) <= 12*ee**4*dd
    for m in (2, 3, 4, 5, 10, 33, 219, 2048):
        za = trace(power(a, m))
        zb = trace(power(b, m))
        assert za >= ee**(-2) and zb >= .5*ee**(-2)
        fa = trace(mm(ins, power(a, m-1)))/za
        fb = trace(mm(ins2, power(b, m-1)))/zb
        assert abs(fa-fb) <= 12*ee**(4 if m % 2 == 0 else 6)*dd
    for n in [1, 2, 8, 27, 51]:
        risk = sum(sum(comb(n, k)*v**k*(1-v)**(n-k)*(sqrt(k/n)-sqrt(v))**2
                       for k in range(n+1)) for v in p)
        assert risk <= (len(p)-1)/n
    print("TW44–45   近二周期核奇偶真空扰动和经验平方根风险通过")


def document():
    path = Path(__file__).resolve().with_name("README.md")
    doc = path.read_text(encoding="utf-8")
    tags = [int(x) for x in re.findall(r"\\tag\{TW(\d+)\}", doc)]
    assert tags == list(range(1, 46)), tags
    assert doc.count(r"\[") == doc.count(r"\]")
    assert doc.count(r"\(") == doc.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for target in links:
        assert (path.parent/target.split("#")[0]).is_file(), target
    print(f"文档    {len(tags)} 个连续式号、{len(links)} 个相对链接通过")


if __name__ == "__main__":
    audit()
    paired_face()
    frame_test()
    filling_test()
    center_test()
    cold_test()
    reconnection()
    certificates()
    rank_precision()
    one_width()
    acceptance()
    fusion()
    uniform_error()
    document()
    print("有限核算全部通过，未检验实际 Wilson 物理门槛。")
