"""RD 的有限核对。仅依赖 Python 标准库和 NumPy，不联网，不写盘。"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import exp, factorial, pi, sqrt
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


SEED = 166120417
rng = np.random.default_rng(SEED)
counts = Counter()
axes = range(4)
pairs = tuple(combinations(axes, 2))


def check(name, condition):
    ok = np.asarray(condition, dtype=bool)
    if not ok.all():
        raise AssertionError((name, np.argwhere(~ok)[:4].tolist()))
    counts[name] += ok.size


def close(name, left, right, tol=3.e-11):
    a, b = np.broadcast_arrays(left, right)
    err = abs(a-b)/(1+abs(b))
    if not np.isfinite(err).all() or err.max() > tol:
        i = np.unravel_index(np.argmax(err), err.shape)
        raise AssertionError((name, i, a[i], b[i], err[i], tol))
    counts[name] += err.size


def inner(a, b):
    return np.sum(a*b)


def dot(a, b):
    return np.sum(a*b, axis=-1, keepdims=True)


def length(a):
    return np.linalg.norm(a, axis=-1)


def mul(a, b):
    a0, u = a[..., :1], a[..., 1:]
    b0, v = b[..., :1], b[..., 1:]
    return np.concatenate((a0*b0-dot(u, v), a0*v+b0*u+np.cross(u, v)), axis=-1)


def inv(q):
    return q*np.array([1., -1., -1., -1.])


def qexp(v):
    r = length(v)[..., None]
    return np.concatenate((np.cos(r), np.sinc(r/pi)*v), axis=-1)


def adj(u, v):
    q = u[..., 1:]
    p = np.cross(q, v)
    return v+2*(u[..., :1]*p+np.cross(q, p))


def shift(a, i, n=1):
    return np.roll(a, -n, axis=i)


def gauge(u, g):
    return np.stack([mul(mul(g, u[i]), inv(shift(g, i))) for i in axes])


def faces(u):
    return np.stack([mul(mul(u[i], shift(u[j], i)),
                         inv(mul(u[j], shift(u[i], j)))) for i, j in pairs])


def curl(u, v):
    def diff(i, h):
        return adj(u[i], shift(h, i))-h
    return np.stack([diff(i, v[j])-diff(j, v[i]) for i, j in pairs])


def codiff(u, w):
    def back(i, h):
        return shift(adj(inv(u[i]), h), i, -1)-h
    v = np.zeros(u.shape[:-1]+(3,))
    for f, (i, j) in zip(w, pairs):
        v[j] += back(i, f)
        v[i] -= back(j, f)
    return v


def laplace(u, w):
    """w 的首指标为面号，后四个指标为格点。"""
    return sum(2*w-adj(u[i], shift(w, i+1))
               -shift(adj(inv(u[i]), w), i+1, -1) for i in axes)


def d_faces(u, p, velocity):
    out = []
    for h, (i, j) in zip(p, pairs):
        a = velocity[i]+adj(u[i], shift(velocity[j], i))
        b = velocity[j]+adj(u[j], shift(velocity[i], j))
        x = a-adj(h, b)
        out.append(h[..., :1]*x+np.cross(x, h[..., 1:]))
    return np.stack(out)


class Box:
    """真实 4D 盒的零延拓逆。矩阵按顶点、色排列，六个面方向共用。"""

    def __init__(self, u, inside):
        self.inside = inside
        size = int(inside.sum())
        idx = np.full(inside.shape, -1, dtype=int)
        idx[inside] = np.arange(size)
        a = (8*np.eye(3*size)).reshape(size, 3, size, 3)
        for i in axes:
            used = inside & shift(inside, i)
            left, right = idx[used], shift(idx, i)[used]
            rot = np.stack([adj(u[i][used], x) for x in np.eye(3)], axis=-1)
            a[left, :, right, :] -= rot
            a[right, :, left, :] -= rot.transpose(0, 2, 1)
        self.mat = a.reshape(3*size, 3*size)

    def solve(self, source):
        f = source[:, self.inside]
        y = np.linalg.solve(self.mat, f.reshape(len(pairs), -1).T)
        out = np.zeros_like(source)
        out[:, self.inside] = y.T.reshape(f.shape)
        return out


def fourth_norm(w):
    return np.sum(np.sum(w*w, axis=(0, -1))**2)**.25


def readout(u, inside, window, velocity=None):
    p = faces(u)
    field = p[..., 1:]
    z = codiff(u, field)
    norm = sqrt(1+np.sum(z[:, window]**2))
    box = Box(u, inside)
    raw = box.solve(curl(u, z))
    y = raw/norm
    tau = fourth_norm(y)
    square = np.sum(y*y, axis=(0, -1), keepdims=True)
    xi = square*y/tau**3
    g = box.solve(xi)
    x = codiff(u, g)/norm
    if velocity is None:
        return y, tau, xi, x

    close("RD3 双对偶读数", inner(x, z), tau)
    close("RD4 源能量", inner(g, laplace(u, g)), inner(g, xi))
    close("RD6 四范对偶单位球", np.sum(np.sum(xi*xi, axis=(0, -1))**(2/3)), 1.)
    close("RD3 Dirichlet 逆", laplace(u, raw)[:, inside], curl(u, z)[:, inside])
    close("RD3 协变分部", inner(field, curl(u, velocity)), inner(z, velocity))
    dp = d_faces(u, p, velocity)

    def forward(i, v):
        return 2*np.cross(velocity[i], adj(u[i], shift(v, i)))

    def backward(i, v):
        return -2*shift(adj(inv(u[i]), np.cross(velocity[i], v)), i, -1)

    def d_codiff(w):
        a = np.zeros_like(z)
        for f, (i, j) in zip(w, pairs):
            a[j] += backward(i, f)
            a[i] -= backward(j, f)
        return a

    def d_laplace(w):
        return -np.stack([sum(forward(i, f)+backward(i, f) for i in axes) for f in w])

    dz = codiff(u, dp)+d_codiff(field)
    dn = inner(z[:, window], dz[:, window])/norm
    dcurl = np.stack([forward(i, z[j])-forward(j, z[i]) for i, j in pairs])
    dy = (box.solve(dcurl+curl(u, dz)-d_laplace(raw))-dn*y)/norm
    dtau = inner(xi, dy)
    dsquare = 2*np.sum(y*dy, axis=(0, -1), keepdims=True)
    dxi = (dsquare*y+square*dy)/tau**3-3*xi*dtau/tau
    dg = box.solve(dxi-d_laplace(g))
    dx = (d_codiff(g)+codiff(u, dg)-dn*x)/norm
    close("RD7 随场读数方向", dtau, inner(dx, z)+inner(x, dz))
    return (y, tau, xi, x), (dy, dtau, dxi, dx)


def green_checks():
    shape = (5,)*4
    r = np.max(abs(np.indices(shape)-2), axis=0)
    inside, window = r <= 1, r <= 2
    v = rng.normal(size=(4,)+shape+(3,))
    u = qexp(.11*rng.normal(size=v.shape))
    base, deriv = readout(u, inside, window, v)
    h = 1.e-4
    varied = [mul(qexp(k*h*v), u) for k in (2, 1, -1, -2)]

    def finite(a, b, c, d):
        return (-a+8*b-8*c+d)/(12*h)

    sample = [readout(w, inside, window) for w in varied]
    for tag, group, expected in zip(("Y", "tau", "xi", "X"), zip(*sample), deriv):
        close("RD5–7 四阶差分 "+tag, finite(*group), expected, 2.e-9)
    close("RD16 面的一阶项", finite(*[faces(w)[..., 1:] for w in varied]),
          d_faces(u, faces(u), v), 1.e-9)
    omega = qexp(rng.normal(size=shape+(3,)))
    y, t, xi, x = readout(gauge(u, omega), inside, window)
    close("RD3 规变换", y, adj(omega, base[0]))
    close("RD6 模不变", t, base[1])
    close("RD6 变动单位源规变换", xi, adj(omega, base[2]))
    close("RD6 速度规变换", x, adj(omega, base[3]))
    # 若把 xi 固定，所得导数通常不同。用切空间内生变化作反查。
    check("RD7 源导数不可略去", np.linalg.norm(deriv[2]) > 1.e-3)

    # 检查散度中 d xi 的分子迹和分母迹，方向数与位置数分别改变。
    for sites, dim in ((3, 8), (7, 11), (41, 23)):
        value = rng.normal(size=(sites, 18))
        jac = rng.normal(size=(sites, 18, dim))
        fields = rng.normal(size=jac.shape)
        jac /= np.linalg.norm(jac, axis=-1, keepdims=True)
        fields /= np.linalg.norm(fields, axis=-1, keepdims=True)

        def vector(point):
            y = value+jac@point
            s = dot(y, y)
            return np.einsum("ij,ijk->k", s*y/np.sum(s*s)**.75, fields)

        tau = np.sum(dot(value, value)**2)**.25
        xi = dot(value, value)*value/tau**3
        dt = np.einsum("ij,ijk->k", xi, jac)
        num = (dot(value, value)[..., None]*jac
               +2*value[..., None]*np.sum(value[..., None]*jac, axis=1, keepdims=True))
        first = inner(num, fields)/tau**3
        second = -3*inner(dt, vector(np.zeros(dim)))/tau
        div = sum(finite(*[vector(k*h*basis)[i] for k in (2, 1, -1, -2)])
                  for i, basis in enumerate(np.eye(dim)))
        close("RD7 变源的两份迹", div, first+second, 1.e-9)
        check("RD7 按点求和的散度上界", abs(first) <= 54*sqrt(sites)/tau)


def distance_checks():
    """在指定 U 上算出对任何 E(V)≤eta 的距离证书，并与可行 V 比较。"""
    shape = (7,)*4
    grid = np.indices(shape)-3
    rad = np.max(abs(grid), axis=0)
    inside = rad <= 1
    chi = np.maximum(0., 1.-rad/2)
    # 外层是完整 Q_2，截短测试只用内层。比较场仍须在整份外层可行。
    box_support = rad <= 2
    path_shape = (4,)+shape+(3,)
    angle = np.zeros(path_shape)
    angle[1, ..., 2] = .09*grid[0]
    angle[2, ..., 0] = -.045*grid[3]
    curved = qexp(angle)
    flat = qexp(np.zeros_like(angle))
    u = curved
    p = faces(u)
    field = p[..., 1:]
    z = codiff(u, field)
    raw = Box(u, inside).solve(curl(u, z))
    w = field-raw
    close("RD11 逐点消力", laplace(u, w)[:, inside],
          (laplace(u, field)-curl(u, z))[:, inside])
    test = w*chi[..., None]
    cost = inner(laplace(u, w), test*chi[..., None])
    for i in axes:
        jump = (shift(chi, i)-chi)**2
        cost += inner(jump[..., None]*w, adj(u[i], shift(w, i+1)))
    close("RD10 截断乘积式", inner(test, laplace(u, test)), cost)
    check("RD10 四维 Sobolev", fourth_norm(test)**2 <= 9*cost/16)
    maximum = np.max(np.sqrt(np.sum(test*test, axis=(0, -1), keepdims=True)))
    cutoff = .55*maximum
    gamma = test/np.maximum(1., np.sqrt(np.sum(test*test, axis=(0, -1),
                                                keepdims=True))/cutoff)
    check("RD14 非平凡截短", 0 < np.linalg.norm(test-gamma) < np.linalg.norm(test))
    check("RD14 差分压缩", inner(gamma, laplace(u, gamma)) <= cost+1.e-13)
    check("RD14 舍去量", np.sum((test-gamma)**2)*cutoff**2 <= fourth_norm(test)**4)

    mask = np.broadcast_to(box_support, (len(pairs),)+shape)
    chord = length(p-np.array([1., 0., 0., 0.]))
    # 每边至多六面，(四项和)^2 ≤ 4 倍平方和。
    linear = np.linalg.norm(codiff(u, gamma))+3*sqrt(24)*cutoff*np.linalg.norm(chord[mask])
    quad = 12*cutoff
    eta = .01*np.sum(1-p[..., 0][mask])
    gap = inner(gamma, field)-sqrt(2*eta)*np.linalg.norm(gamma)
    check("RD15 配置分离余量", gap > 0)
    lower = 2*gap/(linear+sqrt(linear**2+4*quad*gap))
    minimal_seen = float("inf")
    for magnitude in (0., .01, .2, 1.):
        v = gauge(flat, qexp(magnitude*rng.normal(size=shape+(3,))))
        e_v = np.sum(1-faces(v)[..., 0][mask])
        check("RD15 可行低作用场", e_v <= eta)
        relative = mul(v, inv(u))
        theta = np.arctan2(length(relative[..., 1:]), relative[..., 0])
        # 枚举受测面真正读到的边。其余边在取配置距离时可保持不变。
        active = np.zeros((4,)+shape, dtype=bool)
        for i, j in pairs:
            active[i] |= box_support | shift(box_support, j, -1)
            active[j] |= box_support | shift(box_support, i, -1)
        distance = np.linalg.norm(theta[active])
        minimal_seen = min(minimal_seen, distance)
        check("RD16 对偶下端与可行上端", 0 < lower <= distance)
        check("RD16 二次不等式", abs(inner(gamma, field-faces(v)[..., 1:]))
              <= linear*distance+quad*distance**2)

    # 另用未限制的非交换配置和速度，包括大角度，以检查逐面余项的常数。
    for scale in (1.e-5, .02, .4, 2.1):
        velocity = scale*rng.normal(size=path_shape)
        u = qexp(scale*rng.normal(size=path_shape))
        p = faces(u)
        v = mul(qexp(velocity), u)
        changed = faces(v)[..., 1:]-p[..., 1:]
        exact = d_faces(u, p, velocity)
        uncurved = curl(u, velocity)
        speed = length(velocity)
        for k, (i, j) in enumerate(pairs):
            s = np.stack([speed[i], shift(speed[j], i), shift(speed[i], j), speed[j]])
            err1 = length(exact[k]-uncurved[k])
            err2 = length(changed[k]-exact[k])
            check("RD16 线性换架误差", err1 <= 3*length(p[k]-[1, 0, 0, 0])*s.sum(0)+1.e-13)
            check("RD16 二阶余项", err2 <= 2*np.sum(s*s, axis=0)+1.e-13)
    return lower, minimal_seen


def electric():
    # 独立从 S^3 的纬度积分和调和级数求同一乘子。球面核还在非对易点集上验正序。
    angles = pi*np.arange(1, 385)/385
    t = np.cos(angles)
    weights = 2*np.sin(angles)**2/385
    points = rng.normal(size=(73, 4))
    points /= length(points)[:, None]
    gram = points@points.T

    def harmonic(b, j):
        term = (b/2)**j*exp(-b)/factorial(j+1)
        total = term
        for k in range(1, 160):
            term *= (b/2)**2/(k*(k+j+1))
            total += term
        basis = np.sin((j+1)*angles)/((j+1)*np.sin(angles))
        close("RD18 S^3 积分与级数", weights@(np.exp(b*(t-1))*basis), total, 5.e-14)
        return total

    for b in (.2, 1., 3., 8., 24., 64., 100.):
        coeff = np.array([harmonic(b, j) for j in range(17)])
        for lam in (.125, .5, .875):
            lowered = np.array([harmonic(b*lam, j) for j in range(17)])
            ratio = lowered/coeff
            check("RD18 降系数正序", (ratio[1:] > 0) & (ratio[1:] < ratio[:-1]))
            delta = ratio[0]*np.exp(b*(gram-1))-np.exp(lam*b*(gram-1))
            check("RD18 Gram 主块正半定", np.linalg.eigvalsh(delta) >= -2.e-12)
        if b == 100.:
            check("RD19 全删核的反查", 1/coeff[0] > 100*harmonic(b/2, 0)/coeff[0])


def forest():
    for m in (3, 4, 5):
        shape = (m+2,)*4
        grid = np.indices(shape)
        inner = ((grid >= 1) & (grid <= m)).all(axis=0)
        core = ((grid > 1) & (grid < m)).all(axis=0)
        u = qexp(rng.normal(size=(4,)+shape+(3,)))
        g = np.zeros(shape+(4,))
        g[..., 0] = 1.
        for layer in range(m-1, 1, -1):
            active = core & (grid[0] == layer)
            g[active] = mul(shift(g, 0)[active], inv(u[0][active]))
        fixed = gauge(u, g)
        close("RD22 森林边归一", fixed[0][core], [1, 0, 0, 0])
        close("RD22 含外缘的全部面价", faces(u)[..., 0], faces(fixed)[..., 0])
        d = 0
        for i in axes:
            internal = inner & shift(inner, i)
            d += int(internal.sum())
            close("RD22 外壁固定", fixed[i][~internal], u[i][~internal])
        check("RD22 树和内边计数", d == 4*(m-1)*m**3 and core.sum() == (m-2)**4)

        p = faces(u)
        rebuilt = np.zeros_like(u)
        rebuilt[0] = u[0]
        rebuilt[1:, 1] = u[1:, 1]
        steps = 0
        for k, (_, j) in enumerate(pairs[:3]):
            for layer in range(1, m):
                mask = inner & (grid[0] == layer) & (grid[j] < m)
                # P=A B C^{-1} D^{-1}。由 A、P、D、C 唯一恢复 B。
                value = mul(mul(inv(u[0][mask]), p[k][mask]),
                            mul(rebuilt[j][mask], shift(u[0], j)[mask]))
                rebuilt[j][shift(mask, 0, -1)] = value
                steps += int(mask.sum())
            mask = inner & shift(inner, j)
            close("RD23 逐层反解横边", rebuilt[j][mask], u[j][mask])
        check("RD23 最少层数和面数", steps == 3*(m-1)**2*m**2)

    for m in range(3, 4097):
        d, g, n = 4*(m-1)*m**3, (m-2)**4, 3*(m-1)**2*m**2
        check("RD23 三维余量", d-g-n == 10*m**3-27*m**2+32*m-16)
        check("RD23 不选规的反查", d-n >= m**4 and 0 < d-g-n < 10*m**3)
    for cap in (3, 129, 5000):
        for h in (F(1, 4), F(1, 1000), F(1, 10**9)):
            lam = h/(2*(2*cap+h))
            check("RD24 条件极小值系数", (1-lam)*h-2*lam*cap == h/2)


def envelope():
    """用有理数测试距盒边界、阈值折点、并列最大和跨档覆盖。"""
    for m in (64, 256):
        c1 = 64*m
        q = 2**17
        r = 128*(1+c1+m)*q
        new_r = m*r

        def penalty(x):
            return min(F(1), max(F(0), F(x-3*r, r)))

        for exponent in range(4, 18):
            ell = 2**exponent
            shift_limit = c1*ell
            theta = 2*F(shift_limit, r)
            check("RD25 权重范围", 0 < theta < F(1, 2))
            check("RD29 新盒内满分", new_r+6*r+4*r+shift_limit <= 3*new_r)
            middle = 1-theta
            data = ((F(1, 2), middle, 2*(1-theta)),
                    (F(3, 4), 1-theta/2, 2*theta),
                    (F(7, 8), 1-theta/4, 2*theta),
                    (F(1), F(1), F(0)))
            for where, score, slope in data:
                line1 = 2*(1-theta)*where
                line2 = 1-2*theta*(1-where)
                check("RD25 折线", score == min(1, line1, line2))
                for z in (0, 3*r, 3*r+r//2, 4*r-shift_limit, 4*r-1, 4*r):
                    for offset in (-shift_limit, 0, shift_limit//2, shift_limit):
                        y = abs(z+offset)
                        this = max(0, score-penalty(z))
                        other = max(0, 1-penalty(y))
                        if m*ell <= q and this and this >= other:
                            check("RD28 最大项靠近满分", 1-score <= theta/2)
                            check("RD27 末段导数", slope/ell <= F(4*c1, r))
                        if m*ell > q:
                            check("RD27 大尺度导数", slope/ell <= F(2*m, q))
                        a = max(this, other)
                        b = max(0, score-penalty(z+1), 1-penalty(y+1))
                        check("RD42 相邻格差", abs(a-b) <= F(1, r))
    # 粗化后乘积的亏量和平方差。包括 0、1 和接近端点的分量。
    for size in (1, 2, 4, 19):
        x = rng.random((140, size))
        y = rng.random(x.shape)
        x[:2], y[:2] = 0., 1.
        check("RD44 乘积亏量", 1-np.prod(x, axis=1) <= np.sum(1-x, axis=1)+1.e-15)
        check("RD44 乘积差", (np.prod(x, axis=1)-np.prod(y, axis=1))**2
              <= size*np.sum((x-y)**2, axis=1)+1.e-15)


def budget():
    for power in (2, 5, 13):
        b = 6*power+10
        check("RD40 外壁幂次", power+F(1+3*power-b, 2) < 0)
    for j in (3, 9, 18, 45):
        delta = F(1, 2**j)
        # 两点条件律。最外档的基值取到 delta^2，同时取完整和极小激活。
        for base in (delta, delta**2):
            for rare in (0, delta**5, delta**4):
                for high in (base, F(1, 2), F(1)):
                    z = base*(1-rare)+high*rare
                    second = base**2*(1-rare)+high**2*rare
                    check("RD32 两阶矩和分母", base <= z <= 2*base and second/z <= 2*base)
                    for x, y in ((-7, 2), (0, 19), (1, -1000)):
                        weighted = base*(1-rare)*x+high*rare*y
                        ordinary = (1-rare)*x*x+rare*y*y
                        check("RD32 外导条件均值", weighted**2/z <= 2*base*ordinary)
        # 高激活事件只控制到一阶矩时，二阶收益消失。
        z = delta*(1-delta)+delta
        second = delta**2*(1-delta)+delta
        check("RD32 只给均值的反查", z <= 2*delta and second/z >= F(1, 2))

    for m in (64, 256):
        for n in (0, 1, 2, 6):
            weights = [F(1, m**(4*i)) for i in range(n+1)]
            box_sum = sum(w*m**(2*i) for i, w in enumerate(weights))
            wall_sum = sum(w*m**(3*i) for i, w in enumerate(weights))
            check("RD33 两项几何级数", box_sum <= F(m*m, m*m-1) and wall_sum <= F(m, m-1))
            # 各档非负，故逐个基向量检查等价于检查整个正锥。
            for j in range(n+1):
                transferred = sum(weights[i]*int(i+1 == j)/m**(2*i) for i in range(n))
                check("RD36 跨档正锥", transferred <= m**4*weights[j])
            if n:
                check("RD36 旧档系数不能丢", weights[0] > weights[1])

    for p in (17, 240, 10**6):
        c = 59
        # beta q_n^2/T 取最小允许值，时间轴归一到 [0, 2]。
        ratio = 32*c*c*p
        for tick in range(81):
            time = F(tick, 40)
            pt = p*(1+time/2)
            for score in (F(0), F(1, 3), F(1023, 1024), F(1)):
                slope2 = 4*pt**2*c*c*(1-score)**2/ratio
                time_pay = F(p, 2)*(1-score)**2
                check("RD37 末档时间导数", slope2 <= time_pay)
                if tick == 80 and score < 1:
                    check("RD37 末端取等与反号反查", slope2 == time_pay and slope2 > -time_pay)

    # 时间依赖的参考值量 m_t 在求导时必须整体消去。
    mass = rng.random(13)
    mass /= mass.sum()
    scores = np.linspace(0., 1., len(mass))
    f, v = rng.normal(size=(2, len(mass), 3))

    def variance(t, derivative=False):
        wt = mass*np.exp(-7*(1+t/2)*(1-scores)**2)
        signal = f+t*v
        residual = signal-(wt@signal)/sum(wt)
        if derivative:
            return -3.5*(wt*(1-scores)**2)@(length(residual)**2)+2*wt@dot(residual, v).ravel()
        return wt@(length(residual)**2)

    for t in np.linspace(0., 2., 13):
        h = 2.e-4
        a, b, c, d = [variance(t+k*h) for k in (2, 1, -1, -2)]
        close("RD34 时变条件方差", (-a+8*b-8*c+d)/(12*h), variance(t, True), 5.e-10)

    # 指数写成 beta 次幂、log beta 次幂的二元组。端点 q_n 由常数余量决定。
    q, time = (F(1, 4), F(0)), (F(3, 2), F(-1))
    check("RD2 端点热长", (2*q[0]+1, 2*q[1]-1) == time)
    check("RD2 无损半径", 4*q[0] == 1 and 3*q[0] < 1 and 1-2*q[0] == F(1, 2))
    check("RD2 示例", 2*F(9, 16)-time[0] == -F(3, 8))
    check("RD37 固定权的对数代价", 2*q[1]-2 == time[1]-1)
    check("RD44 端点定点误差", 1-time[0] == -F(1, 2) and -time[1] == 1)
    check("RD44 端点粗化半径", 1-time[0] == -F(1, 2) and -1-time[1] == 0)


def sector():
    """射线内积方向、三线控制和圆盘均方。只模拟抽象有限 Hilbert 空间。"""
    d = rng.normal(size=(9, 7))/3
    eig, basis = np.linalg.eigh(d.T@d)
    f0 = rng.normal(size=(7, 3))+1j*rng.normal(size=(7, 3))
    cost = np.linspace(.05, 1.1, 7)**2
    wrong = []

    def variance(t, phase, compute_rhs=False):
        f = basis@(np.exp(-phase*t*eig)[:, None]*(basis.T@f0))
        h = np.exp(-3*(1+t/2)*cost)
        residual = f-h@f/h.sum()
        if not compute_rhs:
            return h@np.sum(abs(residual)**2, axis=1)
        hterm = -1.5*(cost*h)@np.sum(abs(residual)**2, axis=1)
        # np.vdot 在第一个变量上取共轭。
        pairing = np.vdot(d@(h[:, None]*residual), d@f)
        wrong.append(hterm-2*np.real(np.conjugate(phase)*pairing))
        return hterm-2*np.real(phase*pairing)

    wrong_errors = []
    for angle in np.linspace(-pi/6, pi/6, 9):
        phase = np.exp(1j*angle)
        check("RD40a 余量", 2*phase.real-1.5 > .2)
        for t in np.linspace(.05, 1.95, 8):
            h = .0002
            a, b, c, z = [variance(t+k*h, phase) for k in (2, 1, -1, -2)]
            numerical = (-a+8*b-8*c+z)/(12*h)
            close("RD40a 复时间方差", numerical, variance(t, phase, True), 2.e-9)
            wrong_errors.append(abs(wrong[-1]-numerical))
    check("RD40a 复相位反查", max(wrong_errors) > .01)

    # f=(exp(-z/8)*(1-exp(-z/8))/2)^m 是系数绝对值和为一的热乘子组合。
    # 实轴上至多 8^{-m}，接近条带的另一边时不再有同样的小量。
    m = 9
    rad = np.geomspace(.01, 80., 53)
    arg = np.linspace(-pi/2, pi/2, 51)[:, None]
    e = np.exp(-(1+rad*np.exp(1j*arg))/8)
    values = abs(e*(1-e)/2)**m
    check("RD40b 三线传播", values <= 8.**(-m*(1-2*abs(arg)/pi))+1.e-14)
    check("RD40b 直接搬实轴界的反查", np.max(values) > 10**4*8.**(-m))

    # Jacobi 面积权经 r^2 变元化为常数。径向 Gauss 积分与角向离散平均。
    node, weight = np.polynomial.legendre.leggauss(18)
    unit = np.sqrt((1+node[:, None])/2)*np.exp(2j*pi*np.arange(64)/64)
    spectrum = np.geomspace(.02, 21., 13)
    directions = rng.normal(size=(13, 4))+1j*rng.normal(size=(13, 4))
    for center in (.5, .7, 1., 1.25, 1.5):
        disk = center+unit/8
        check("RD40c 圆盘包含", (abs(disk) < 2) & (abs(np.angle(disk)) < pi/6))
        values = np.exp(-disk[..., None]*spectrum)@directions
        average = weight@np.mean(np.sum(abs(values)**2, axis=-1), axis=1)/2
        taylor = 0.
        for k in range(11):
            derivative = (np.exp(-center*spectrum)*(-spectrum)**k)@directions
            term = np.sum(abs(derivative)**2)/((k+1)*factorial(k)**2*8**(2*k))
            check("RD40c 第 k 热导数", term <= average+1.e-13)
            taylor += term
        close("RD40c 圆盘正交积分", taylor, average)


def radial_cost():
    # 直接按最短距离求和，与先计各半径内总质量的结果比较。
    for size in (1, 2, 17, 107):
        r = 5
        radii = np.arange(size)
        jumps = rng.integers(0, 16, size=size)
        values = jumps[::-1].cumsum()[::-1]
        mass = rng.integers(0, 25, size=size)
        check("RD46 层积分", values@mass == jumps@mass.cumsum())
        check("RD46 精确离散分部", (radii**2)@jumps == (2*radii[1:]-1)@values[1:])
        cost = r*r*values[0]+radii@values
        check("RD46 费用上端", (r*r+radii**2)@jumps <= 2*cost)
    # β=2^{4m}，r=2^m。半径用有理上端，衰减尾按二进段求和。
    for m in (2, 3, 5, 12, 21):
        r, beta = 2**m, 2**(4*m)
        amp = F(2**(2*m), 4*m)
        budget0 = F(beta, 4*m)
        check("RD47 近场系数", r*r*amp == budget0)
        # 指数三时第 j 段长度 2^j r，上端 2^{j+1} r，因子至多 2^{-3j}。
        upper = sum(F(2**(2*j+1)*r*r, 2**(3*j))*amp for j in range(12*m))
        check("RD47 远场几何和", upper < 4*budget0)
        # 指数二时，每个完整段至少付预算的 1/9。
        lower = sum(F(2**(2*j)*r*r, 9*2**(2*j))*amp for j in range(2*m))
        check("RD47 临界次数反查", lower == F(2*m, 9)*budget0)


def main():
    green_checks()
    lower, feasible = distance_checks()
    electric()
    forest()
    envelope()
    budget()
    sector()
    radial_cost()
    print(f"RD seed={SEED} groups={len(counts)} scalar_checks={sum(counts.values())}")
    print(f"RD16 distance lower={lower:.10f} feasible upper={feasible:.10f}")
    for name, count in counts.items():
        print(f"  {name}  {count}")
    print("RD finite checks passed")


if __name__ == "__main__":
    main()
