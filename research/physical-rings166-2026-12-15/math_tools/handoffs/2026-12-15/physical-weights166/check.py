"""第 166 轮 WT 的有限复算。只用 Python 标准库与 NumPy，离线，不读取原史样本。"""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import exp, log, pi, sqrt, tanh
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


SEED = 16620261217
rng = np.random.default_rng(SEED)
counts = Counter()


def check(name, condition):
    condition = np.asarray(condition)
    if not np.all(condition):
        raise AssertionError((name, np.argwhere(~condition)[:3].tolist()))
    counts[name] += condition.size


def close(name, left, right, tol=2.0e-11):
    left, right = np.broadcast_arrays(left, right)
    error = np.abs(left-right)/(1.0+np.abs(right))
    if not np.all(np.isfinite(error)) or np.max(error) > tol:
        at = np.unravel_index(np.argmax(error), error.shape)
        raise AssertionError((name, at, left[at], right[at], error[at], tol))
    counts[name] += error.size


def exponents():
    """只在最终结论用临界指数。加权正部始终先用 alpha<2。"""
    q = Fr
    f = "BA58 与 WT4–26 幂次"
    r0, alpha0, lam = q(3, 16), q(7, 4), q(1, 20)
    check(f, 1-(4+alpha0)*r0 == -q(5, 64))
    check(f, r0*(2-alpha0)-2*lam == -q(17, 320))
    check(f, -q(1, 2)+q(5, 16) == -q(3, 16))
    r, R, eps, B = q(1, 4), q(1, 2), -q(1, 2), q(1, 4)
    h2 = 1-2*r
    e2 = eps-2*r
    check(f, e2 == -1)
    check(f, B+eps/2 == 0)
    check(f, 2*B+eps == 0)
    check(f, 2*B-1 == -q(1, 2))
    check(f, 2-7*q(1, 2) < 0)
    check(f, -8+7 < 0 and -q(1, 2)+q(1, 8) == -q(3, 8))
    for a in (q(7, 4), q(15, 8), q(31, 16), q(1999, 1000)):
        bound = -q(1, 2)+(2-a)/4
        check(f, h2-r*(a+2) == bound)
        check(f, max(h2-1, h2-2*R, r*(2-a)-2*r) <= bound)
        zlimit = -1+(2-a)/4
        check(f, -q(1, 2)-a*B == zlimit)
        check(f, 2*eps+B*(4-a)-q(1, 2) == zlimit)
        check(f, B*(4-a)-q(3, 2) == zlimit)
    costs = [2*eps+2*B-q(1, 2), 2*eps+h2-2*R,
             -2*R+2*B-q(1, 2), -4*R+h2, -q(3, 2)]
    check(f, max(costs) == -1)
    t1, t2, nu = q(1, 12), q(1, 8), q(1, 4)
    check(f, 6*t1-q(1, 2) == 0)
    check(f, 8*t2-1 == 0)
    check(f, 4*t2-q(1, 2) == 0)
    check(f, 2*t2 == nu)
    check(f, 2*q(1, 24)-q(1, 10) < 0)
    g = "WT27–43 幂次与常数"
    errors = [eps+nu, t2+eps+nu/2, 2*t2+2*eps+nu,
              -q(1, 2)+3*nu/2, -q(1, 4)+nu/2]
    check(g, max(errors) < 0)
    check(g, 10*t2 == q(5, 4))
    check(g, 24*nu/8 == q(3, 4))
    check(g, 24*nu**2/64 == q(3, 128))
    check(g, 2*nu/8 == q(1, 16))
    check(g, 2*nu/8*q(4, 5) == q(1, 20))
    check(g, 10*t2*q(4, 5) == 1)

    check("WT43a 最低格动量", 4*10*t2 == 5)
    check("WT43a 最低格动量", 4*q(7, 6)+q(1, 3) == 5)
    check("WT43a 最低格动量", 5*q(4, 5) == 4)
    old = "WT44–45 原时刻指数"
    for r, first, second in ((q(1, 4), -q(1, 2), -1),
                             (q(3, 16), -q(1, 8), -q(1, 2))):
        v = max(1-6*r, -2*r, 1-2*r-2*R)
        check(old, v == first)
        check(old, max(-2*r, 2*r-1) <= v)
        z = max(v-2*r, v+2*r-1, v-1, 1-2*r-4*R)
        check(old, z == second)
        limit = min(-z/8, r/2)
        check(old, limit == (q(1, 8) if r == q(1, 4) else q(1, 16)))
        check(old, max(-2*r+2*limit, -q(1, 2)+3*limit, -r+limit) < 0)
    check(old, 10*limit == q(5, 8))
    check(old, 2*limit/4 == q(1, 32))


def dot(x, y):
    return np.sum(x*y, axis=-1)


def mul(x, y):
    u, v = x[..., :1], x[..., 1:]
    p, q = y[..., :1], y[..., 1:]
    return np.concatenate((u*p-dot(v, q)[..., None], u*q+p*v+np.cross(v, q)), -1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def adj(u, v):
    a, q = u[..., :1], u[..., 1:]
    c = np.cross(q, v)
    return v+2*(a*c+np.cross(q, c))


def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/pi)*v), -1)


def curvature():
    """四维实际 SU(2) 面、协变外微分、无规标量乘积式与窄带路径。"""
    n = 5
    shape = (n,)*4
    idx = range(4)
    pairs = list(combinations(idx, 2))
    triples = list(combinations(idx, 3))
    rng0 = rng.standard_normal((4,)+shape+(3,))

    def shift(x, i, sign=1):
        return np.roll(x, -sign, axis=i)

    def face(u, i, j):
        return mul(mul(u[i], shift(u[j], i)), inv(mul(u[j], shift(u[i], j))))

    for scale in (.03, .005, .0007):
        u = qexp(scale*rng0)
        f = {p: face(u, *p)[..., 1:] for p in pairs}

        def t(i, x, sign=1):
            if sign == 1:
                return adj(u[i], shift(x, i))
            return shift(adj(inv(u[i]), x), i, -1)

        def d(i, x, sign=1):
            return t(i, x, sign)-x

        def ext(v, keys):
            return {p: sum((-1)**a*d(i, v[p[:a]+p[a+1:]])
                           for a, i in enumerate(p)) for p in keys}

        def cod(v, keys):
            def one(p):
                return sum((-1)**sum(j < i for j in p)
                           *d(i, v[tuple(sorted((*p, i)))], -1)
                           for i in idx if i not in p)
            return {p: one(p) for p in keys}

        z = cod(f, [(i,) for i in idx])
        q = ext(f, triples)
        hodge1 = cod(q, pairs)
        hodge2 = ext(z, pairs)
        lap = {p: sum(d(i, d(i, f[p]), -1) for i in idx) for p in pairs}
        comm = {}
        for p in pairs:
            comm[p] = 0.
            for a, i in enumerate(p):
                short = p[:a]+p[a+1:]
                for j in idx:
                    if j == i or j in short:
                        continue
                    sign = (-1)**(a+sum(k < j for k in short))
                    g = f[tuple(sorted((*short, j)))]
                    comm[p] += sign*(d(i, d(j, g, -1))-d(j, d(i, g), -1))
            close("WT9 Hodge 交换子", hodge1[p]+hodge2[p], lap[p]+comm[p])

        mag2 = sum(dot(a, a) for a in f.values())
        a0 = sum(2*mag2-shift(mag2, i)-shift(mag2, i, -1) for i in idx)
        penalty = sum(dot(d(i, y, s), d(i, y, s))
                      for i, s in product(idx, (-1, 1)) for y in f.values())
        close("WT9 模平方", a0, 2*sum(dot(f[p], lap[p]) for p in pairs)-penalty)
        divsum = np.zeros(shape)
        loss = np.zeros(shape)
        for p in pairs:
            terms = [(i, (-1)**a*z[p[:a]+p[a+1:]], 1)
                     for a, i in enumerate(p)]
            terms += [(i, (-1)**sum(j < i for j in p)*q[tuple(sorted((*p, i)))], -1)
                      for i in idx if i not in p]
            for i, y, s in terms:
                prod = dot(f[p], y)
                div = shift(prod, i, s)-prod
                err = -dot(d(i, f[p], s), t(i, y, s))
                close("WT9 散度与梯度分离", dot(f[p], d(i, y, s)), div+err)
                divsum += 2*div
                loss += 2*err
        close("WT9 标量分部", a0,
              divsum+loss-penalty-2*sum(dot(f[k], comm[k]) for k in pairs))
        m = np.max(mag2)**.5
        force = max(np.linalg.norm(a, axis=-1).max() for a in z.values())
        check("WT9 曲率二次项", all(np.max(np.linalg.norm(a, axis=-1)) < 12*m*m
                                       for a in q.values()))
        check("WT9 一侧界", a0-divsum <= 100*(m**3+m**4+force**2))
        speed = rng.normal(size=rng0.shape)

        def energy(h):
            links = mul(qexp(h*speed), u)
            return sum((1-face(links, i, j)[..., 0]).sum() for i, j in pairs)

        step = .00015
        num = (-energy(2*step)+8*energy(step)-8*energy(-step)+energy(-2*step))/(12*step)
        close("WT9 实力方向", num, sum(np.sum(z[i,]*speed[i]) for i in idx), 4.e-8)

        def path(x, rel):
            cur = np.array([1., 0., 0., 0.])
            q0 = np.asarray(x).copy()
            for j, val in enumerate(rel):
                for _ in range(abs(val)):
                    if val < 0:
                        q0[j] -= 1
                    edge = u[(j, *tuple(q0 % n))]
                    cur = mul(cur, edge if val > 0 else inv(edge))
                    if val > 0:
                        q0[j] += 1
            return cur

        ep = max(np.linalg.norm(face(u, i, j)-[1., 0., 0., 0.], axis=-1).max()
                 for i, j in pairs)
        for _ in range(72):
            x = rng.integers(n, size=4)
            v = rng.integers(-3, 4, size=4)
            i = int(rng.integers(4))
            dx = np.eye(4, dtype=int)[i]
            a = path(x, v)
            b = path(x, v+dx)
            c = path(x+dx, v-dx)
            bp = mul(a, u[(i, *tuple((x+v) % n))])
            cp = mul(u[(i, *tuple(x))], c)
            check("WT16 输入窄带", np.linalg.norm(bp-b) <= ep*np.abs(v[i+1:]).sum()+1.e-12)
            check("WT16 输出窄带", np.linalg.norm(cp-a) <= ep*np.abs(v[:i]).sum()+1.e-12)


def two_index():
    """双指标和两轴、逐轴三色。另设一维配置圆，所有导数由有限 Fourier 模式给出。"""
    nt, n = 35, 3
    shape = (nt, n, n, n, n, 2, 2, 3, 3)
    beta = 13.
    s = 2*pi*np.arange(nt)/nt
    phase = s.reshape(nt, *(1,)*8)
    density = np.exp(.17*np.sin(phase))
    freq = (1j*np.fft.fftfreq(nt)*nt).reshape(nt, *(1,)*8)
    sp = np.indices((n,)*4)
    dx = (sp[:2]-sp[2:]+1) % n-1
    f = (1+(dx*dx).sum(axis=0))[None, ..., None, None, None, None]**(-.88)
    x0 = np.arange(n).reshape(1, n, 1, 1, 1, 1, 1, 1, 1)
    x1 = np.arange(n).reshape(1, 1, n, 1, 1, 1, 1, 1, 1)
    y0 = np.arange(n).reshape(1, 1, 1, n, 1, 1, 1, 1, 1)
    chi = (.45+.1*x0-.07*x1+.14*np.sin(phase))**2
    angles = np.zeros((nt, 3, 3))
    angles[:, 0, 0], angles[:, 1, 1] = np.cos(s), np.cos(s)
    angles[:, 0, 1], angles[:, 1, 0] = -np.sin(s), np.sin(s)
    angles[:, 2, 2] = 1.
    base = np.linalg.qr(rng.normal(size=(2, n, n, 3, 3)))[0]
    base[..., 0] *= np.linalg.det(base)[..., None]
    r = {}
    sel = {}
    for a, i in product(range(2), repeat=2):
        dims = [nt, 1, 1, 1, 1, 1, 1, 3, 3]
        dims[1+2*a:3+2*a] = [n, n]
        r[a, i] = (base[i][None] @ angles[:, None, None]).reshape(dims)
        e = [1]*9
        e[5+a] = 2
        sel[a, i] = np.eye(2)[i].reshape(e)

    def diff(v):
        return np.fft.ifft(np.fft.fft(v, axis=0)*freq, axis=0).real

    def adjdiff(v):
        return -diff(v)-.17*np.cos(phase)*v

    def opconf(v):
        return adjdiff(diff(v))/beta

    def inn(v, w):
        return np.sum(density*v*w)/nt

    def roll(v, a, i, direction):
        return np.roll(v, -direction, axis=1+2*a+i)

    def transport(v, a, i, direction):
        rot = r[a, i]
        if direction == 1:
            neighbor = roll(v, a, i, 1)
            return rot@neighbor if a == 0 else neighbor@rot.swapaxes(-1, -2)
        back = rot.swapaxes(-1, -2)@v if a == 0 else v@rot
        return roll(back, a, i, -1)

    def d(v, a, i, direction=1):
        return transport(v, a, i, direction)-v

    def delta(v, a):
        return sum((sel[a, i]*d(v, a, i, -1)).sum(axis=5+a, keepdims=True)
                   for i in range(2))

    def grad(v, a):
        return sum(sel[a, i]*d(v, a, i) for i in range(2))

    def lap(v, a):
        return sum(d(d(v, a, i), a, i, -1) for i in range(2))

    def opspace(v):
        return lap(v, 0)+lap(v, 1)

    def p0(v):
        return opspace(v)+opconf(v)

    rem = .04*(x0+y0+np.sin(phase))

    def opb(v):
        return opspace(v)-sum(grad(delta(v, a), a) for a in range(2))+rem*v

    def random_field():
        u, v, w = rng.normal(size=(3, 1, *shape[1:]))
        return u+v*np.sin(phase)+w*np.cos(phase)

    h, t, dotb = (random_field() for _ in range(3))
    w, m = h-t, chi*(h-t)
    ew, e = opconf(h)+opb(h)+dotb, opb(t)+dotb
    close("WT19 双边自伴", inn(h, opb(t)), inn(opb(h), t))
    close("WT19 配置分部", inn(opconf(h), t), inn(diff(h), diff(t))/beta)
    for a, i in product(range(2), repeat=2):
        close("WT19 搬运伴随", inn(d(h, a, i), t), inn(h, d(t, a, i, -1)))
        g = d(m, a, i)
        ap = 2*f-roll(f, a, i, 1)-roll(f, a, i, -1)
        close("WT19 权乘积式", inn(f*m, d(g, a, i, -1)),
              inn(g, .5*(f+roll(f, a, i, 1))*g)+.5*inn(m, ap*m))
    comm = 0.
    for i, sign in product(range(2), (-1, 1)):
        a1, b1 = chi-roll(chi, 0, i, sign), f*chi-roll(f*chi, 0, i, sign)
        comm -= .5*inn(a1*b1*w, transport(w, 0, i, sign))
    close("WT19 乘子交换权", inn(f*chi**2*w, opspace(w))-inn(f*m, opspace(m)), comm)
    s0 = chi*(ew-e)+sum(grad(chi*delta(w, a), a) for a in range(2))
    s0 += adjdiff(diff(chi)*w-chi*diff(t))/beta
    r0 = -chi*rem*w+lap(chi*w, 0)-chi*lap(w, 0)
    r0 -= grad(chi*delta(w, 0), 0)-chi*grad(delta(w, 0), 0)
    r0 -= diff(chi)*diff(h)/beta
    close("WT22 源与余项逐块", p0(m), s0+r0)

    def di(v, i, sign=1):
        return d(v, 1, i, sign)

    for i in range(2):
        z = di(m, i)
        c1 = lap(z, 1)-di(lap(m, 1), i)
        c2 = np.zeros_like(c1)
        for j in range(2):
            zj = di(m, j)
            c2 += di(di(z, j)-di(zj, i), j, -1)
            c2 += di(di(zj, i), j, -1)-di(di(zj, j, -1), i)
        close("WT26 两步交换子", c1, c2)
        close("WT26 另一指标对易", di(lap(m, 0), i), lap(z, 0))
        c3 = opconf(z)-di(opconf(m), i)
        comm1 = diff(z)-di(diff(m), i)
        comm2 = diff(di(f*z, i, -1))-di(f*diff(z), i, -1)
        close("WT26 配置交换子弱式", beta*inn(c3, f*z),
              inn(comm1, f*diff(z))-inn(diff(m), comm2))
        close("WT26 合并差分", p0(z), di(s0+r0, i)+c2+c3)


def support_solve():
    """显式有限椭圆解。输出与配置决定支撑，输入差分的测试仍在子空间内。"""
    n, c = 11, 3
    grid = np.arange(c*n*n).reshape(c, n, n)
    coords = np.indices(grid.shape)
    it, x, y = coords
    dist = np.abs((x-y+n//2) % n-n//2)
    live = (x+2*it) % 5 != 0
    mask = ((dist <= 4) & live).ravel()
    eye = np.eye(grid.size)
    dx = eye[np.roll(grid, -1, axis=1).ravel()]-eye
    dy = eye[np.roll(grid, -1, axis=2).ravel()]-eye
    dt = eye[np.roll(grid, -1, axis=0).ravel()]-eye
    p0 = dx.T@dx+dy.T@dy+dt.T@dt/9.
    v = np.zeros(grid.size)
    src = rng.normal(size=grid.size)
    sub = p0[mask][:, mask]
    v[mask] = np.linalg.solve(sub, src[mask])
    m = live.ravel()*rng.normal(size=grid.size)
    u = m-v
    z = dy@u
    f = ((dist <= 2)/(1.+dist*dist)).ravel()
    test = dy.T@(f*z)
    close("WT23 局部方程", (p0@v)[mask], src[mask])
    close("WT23 变分恒等式", v@p0@v, src@v)
    close("WT26 测试支撑", test[~mask], 0.)
    close("WT26 输入差分弱式", (f*z)@p0@z, test@(p0@m-src))


def ad(v):
    x, y, z = v
    return 2*np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def sphere4():
    # 24 个单位节点同时积分三球上的二、四次矩
    return np.vstack((np.eye(4), -np.eye(4), .5*np.array(list(product((-1, 1), repeat=4)))))


def flat_kernel():
    eye = np.eye(4)
    nodes = sphere4()
    close("WT29 球面二阶", nodes.T@nodes/len(nodes), eye/4)
    fourth = np.einsum("ai,aj,ak,al->ijkl", nodes, nodes, nodes, nodes)/len(nodes)
    e = np.einsum("ij,kl->ijkl", eye, eye)
    close("WT35 球面四阶", fourth, (e+e.transpose(0, 2, 1, 3)+e.transpose(0, 2, 3, 1))/24)
    for _ in range(16):
        v = rng.normal(size=(4, 3))
        b = np.array([ad(p) for p in v])
        k = rng.uniform(-pi, pi, size=4)
        s = 2*np.sin(k/2)
        r = s@s
        t = -1j*np.cos(k/2)[:, None, None]*b
        w = np.einsum("i,icd->cd", s, t)
        kk = np.kron(r*eye-np.outer(s, s), np.eye(3))
        sym = np.einsum("i,jcd->ijcd", s, t)+np.einsum("j,icd->ijcd", s, t)
        wi = np.einsum("ij,cd->ijcd", eye, w)
        h = ((sym-wi)/r).transpose(0, 2, 1, 3).reshape(12, 12)
        dk = (2*wi-sym).transpose(0, 2, 1, 3).reshape(12, 12)
        close("WT16 平坦 Hessian 方程", kk@h+h@kk, -dk)
        close("WT16 微分 Gauss", h@np.kron(s[:, None], np.eye(3)), t.reshape(12, 3))
        close("WT16 核自伴", h, h.conj().T)
        lead = (np.einsum("ai,jcd->aijcd", nodes, b)
                +np.einsum("aj,icd->aijcd", nodes, b)
                -np.einsum("ij,ak,kcd->aijcd", eye, nodes, b))
        row = np.sum(lead**2, axis=(2, 3, 4)).mean(axis=0)/(2*pi*pi)
        close("WT27 逐行系数", row, 2*((v*v).sum()+dot(v, v))/pi**2)
        close("WT27 合计系数", row.sum(), 10*(v*v).sum()/pi**2)

        # 在一般方向按三球四阶矩独立复核相位系数。
        n0 = np.roll(s/sqrt(r), 1)
        val = (np.sum(lead**2, axis=(1, 2, 3, 4))*(nodes@n0)**2).mean()/(2*pi**2)
        close("WT30 单方向相位", val, (7*np.sum(v*v)+2*np.sum((n0@v)**2))/(3*pi**2))

    # 直接格和与积分比较。平方距离卷积只计壳重数。
    pts = np.arange(-96, 97)
    one = np.bincount(pts**2).astype(float)
    hist = np.fft.irfft(np.fft.rfft(one, n=65536)**4, n=65536)
    m2 = np.arange(24**2+1, 96**2+1)
    shell = np.sum(hist[m2]/m2**2)/log(4.)
    close("WT27 壳系数", shell, 2*pi**2, .001)

    # 先把 k0 解析积掉，再对其余三角作两套独立 Gauss 求积。
    ds = np.array([8, 10, 12, 16, 24, 32, 48, 64])
    def axial(n):
        x, w = np.polynomial.legendre.leggauss(n)
        kk = pi*(1.+x)/2.
        q = 4*np.sin(kk/2)**2
        v = 2*np.arcsinh(.5*np.sqrt(q[:, None, None]+q[None, :, None]+q[None, None, :]))
        coeff = w[:, None, None]*w[None, :, None]*w[None, None, :]/8.
        return np.array([np.sum(np.exp(-d*v)*coeff)*pi*pi*d**3 for d in ds])
    ratio = axial(112)
    close("WT29 轴向两级求积", ratio, axial(96), 1.e-7)
    check("WT29 轴向主项", np.all(np.diff(ratio) < 0.) and abs(ratio[-1]-1.) < .001)
    check("WT29 轴向次项", np.abs(ratio-1.-4./ds**2)*ds**4 < 40.)
    # 在离散周期格上也独立核对 k0 反变换，含横向零频。
    n = 96
    k = 2*pi*np.fft.fftfreq(n)
    q = 4*np.sin(k/2)**2
    for a0 in (0., .003, .11, .33, 2.4):
        fac = np.zeros(n, complex)
        fac[1:] = -1j*np.sin(k[1:])/(q[1:]+a0)
        hh = np.fft.fft(fac)/n
        e = 2*np.arcsinh(.5*sqrt(a0))
        pred = 1.-2*ds/n if a0 == 0. else (np.exp(-ds*e)-np.exp(-(n-ds)*e))/(1.-exp(-n*e))
        close("WT29 周期核反变换", hh[ds], -.5*pred)
        close("WT29 核轴向奇性", hh[1:], -hh[:0:-1])

    # 实际有限路核的奇性、支撑半径与能量。
    n = 26
    k = 2*pi*np.fft.fftfreq(n)
    q, dist = 2-2*np.cos(k), np.rint(abs(k)*n/(2*pi))
    r = sum(np.reshape(q, (1,)*j+(n,)+(1,)*(3-j)) for j in range(4))
    md = sum(np.reshape(dist, (1,)*j+(n,)+(1,)*(3-j)) for j in range(4))
    for N in (2, 4, 6):
        gn = sum((1-r/16)**j for j in range(N))/16
        zh = 1j*np.sin(k)[:, None, None, None]*gn**2/sqrt(log(N))
        z = np.fft.ifftn(zh)
        close("WT31 实路", np.max(abs(z.imag)), 0.)
        z = z.real
        neg = np.roll(z[::-1, ::-1, ::-1, ::-1], (1,)*4, axis=tuple(range(4)))
        close("WT31 空间奇性", np.max(abs(z+neg)), 0.)
        close("WT31 有限支撑", np.max(abs(z[md > 2*N-1])), 0.)
        close("WT32 格差能量", sum(np.sum((np.roll(z, -1, i)-z)**2) for i in range(4)),
              np.mean(r*np.abs(zh)**2))
        test = rng.normal(size=(n,)*4)
        odd = .5*(test-np.roll(test[::-1, ::-1, ::-1, ::-1], (1,)*4, axis=tuple(range(4))))
        close("WT33 奇部配对", np.sum(z*test), np.sum(z*odd))

    # 有限几何级数的精确径向截断，不以硬球代它。
    x, w = np.polynomial.legendre.leggauss(480)
    lograd = 22.5*(x-1)
    logfac = np.log1p(-np.exp(2*lograd)/16)

    def radial(n0, power):
        return 22.5*np.sum(w*(-np.expm1(n0*logfac))**power)

    n1, n2 = 2**13, 2**32
    for power in (2, 4):
        deriv = (radial(n2, power)-radial(n1, power))/log(n2/n1)
        close("WT35 径向系数", deriv, .5, 5.e-6)


def response(v, z):
    return np.sum(2*np.cross(v[None, :, :], z-z.transpose(1, 0, 2)), axis=1) + \
        2*np.cross(v, np.einsum("iia->a", z))


def minors(v, n):
    return np.array([np.linalg.det(v[np.ix_(rows, cols)])
                     for rows in combinations(range(4), n)
                     for cols in combinations(range(3), n)])


def gaussian():
    kappa = 1/(64*pi*pi)
    ag = 8*kappa
    nodes = sphere4()
    eye = np.eye(4)
    b = np.eye(48).reshape(48, 4, 4, 3)
    tr = np.einsum("aiic->ac", b)
    sigma = kappa/6*(5*b-b.transpose(0, 2, 1, 3)-np.einsum("ij,ac->aijc", eye, tr))
    sigma = sigma.reshape(48, 48)
    cov = np.zeros_like(sigma)
    for n in nodes:
        inputs = np.einsum("i,aijc->ajc", n, b)
        projected = np.einsum("ij,ajc->aic", eye-n[:, None]*n, inputs)
        values = projected.reshape(48, 12)
        cov += 4*kappa*values@values.T/len(nodes)
    close("WT35 完整 48 维协方差", cov, sigma)
    close("WT35 协方差谱", np.linalg.eigvalsh(sigma/kappa),
          np.array([0.]*3+[2./3]*27+[1.]*18))
    for _ in range(10):
        z = rng.normal(size=(4, 4, 3))
        v = rng.normal(size=(4, 3))
        direct = np.zeros_like(v)
        for n in nodes:
            zn = np.einsum("i,ijc->jc", n, z)
            direct += (n[:, None]*np.sum(2*np.cross(v, zn), axis=0)
                       +2*np.cross(v, n@zn)-2*np.cross(n@v, zn))
        close("WT35 完整响应", 4*direct/len(nodes), response(v, z))

    for rank in (1, 2, 3):
        v = np.zeros((4, 3))
        v[np.arange(rank), np.arange(rank)] = np.arange(1, rank+1)
        v /= np.linalg.norm(v)
        m = np.array([response(v, z) for z in b])
        perp = m-np.einsum("aij,ij->a", m, v)[:, None, None]*v
        d = perp[:, 3, :].T
        close("WT36 轴反对称响应", d@sigma, kappa*d)
        close("WT41 轴协方差", d@sigma@d.T, ag*(np.eye(3)-v.T@v))
        if rank == 3:
            continue
        order = rank+1
        h = .0005
        # 五点差分保留三阶子式，避免把二、三阶串扰算进导数。
        def df(z):
            return (-minors(v+2*h*z, order)+8*minors(v+h*z, order)
                    -8*minors(v-h*z, order)+minors(v-2*h*z, order))/(12*h)
        mat = np.array([df(zz) for zz in perp]).T
        if rank == 2:
            mat /= np.linalg.norm(minors(v, 2))
        close("WT36 子式纯迹消失", mat@sigma, kappa*mat)
        eig = np.linalg.eigvalsh(mat@sigma@mat.T)/ag
        target = 6 if rank == 1 else 2
        close("WT37–38 子式协方差", eig, [0.]*(len(eig)-target)+[1.]*target)

    for _ in range(100):
        v = rng.normal(size=(4, 3))
        v /= np.linalg.norm(v)
        s = np.linalg.svd(v, compute_uv=False)
        area, vol = np.linalg.norm(minors(v, 2)), np.linalg.norm(minors(v, 3))
        close("WT38 面积奇异值", area**2, sum(s[i]**2*s[j]**2 for i, j in combinations(range(3), 2)))
        close("WT38 体积奇异值", vol, s.prod())
        check("WT38 逃逸判据", s[2]/sqrt(3)-1.e-13 <= vol/area <= s[2]+1.e-13)
        cross = [np.linalg.norm(2*np.cross(v[i], v[j]))**2 for i, j in combinations(range(4), 2)]
        triple = [(v[i]@(2*np.cross(v[j], v[k])))**2 for i, j, k in combinations(range(4), 3)]
        close("WT3 李括号", sum(cross), 4*area**2)
        close("WT3 三色体积", sum(triple), 4*vol**2)
        y, m = rng.normal(size=(2, 3, 2))
        gram = y.T@y
        r = np.linalg.norm(y[:, 0])
        t = (y[:, 0]@y[:, 1])/r
        q = np.linalg.norm(y[:, 1]-t*y[:, 0]/r)
        close("WT39 Gram 坐标", gram, [[r*r, r*t], [r*t, t*t+q*q]])
        jac = np.array([[2*r, 0., 0.], [t, r, 0.], [0., 2*t, 2*q]])
        close("WT39 Gram 体积元", np.linalg.det(jac), 4*r*r*q)
        close("WT39 投影积", sqrt(max(np.linalg.det(gram), 0.)), r*q)
        aa = np.linalg.eigvalsh(m@gram@m.T)
        bb = np.linalg.eigvalsh(m@(gram+.31*np.eye(2))@m.T)
        check("WT39 正锥位移", bb >= aa-3.e-12)
    # 独立径向求积复核两个尾分布和二矩。
    a, w = np.polynomial.legendre.leggauss(440)
    r = (a+1)*7.
    base = 7.*w*sqrt(2/pi)*r**2*np.exp(-r*r/2)
    for s in (0., .03, .1, .5, .9, 2., 8., 19.):
        close("WT40 体积小球", np.sum(base*np.exp(-.5*(s/r)**2)), (1+s)*exp(-s), 3.e-10)
        z = s+.5*(a+1)*100.
        close("WT39 面积小球", 50*np.sum(w*z*z*np.exp(-z/2)/16),
              exp(-s/2)*(1+s/2+s*s/8), 2.e-10)
    x = (a+1)*50.
    close("WT3 体积二矩", 50*np.sum(w*2*x*(1+x)*np.exp(-x)), 6.)
    close("WT3 面积二矩", 50*np.sum(w*(1+x/2+x*x/8)*np.exp(-x/2)), 6.)

    # 2x2 对称阵的极坐标体积，固定特征方向分别增加最小根和根差。
    for _ in range(80):
        t, d, phi = rng.uniform(.01, 3., 3)
        c, u = np.cos(phi), np.sin(phi)
        rot = np.array([[c, -u], [u, c]])
        jac = np.array([[1., c*c, -2*d*c*u], [0., c*u, d*(c*c-u*u)],
                        [1., u*u, 2*d*c*u]])
        close("WT40a 特征根体积", abs(np.linalg.det(jac)), d)
        m = rng.normal(size=(3, 2))
        def eig(a0, b0):
            j = rot@np.diag([a0+b0, a0])@rot.T
            return np.linalg.eigvalsh(m@j@m.T)
        target = eig(t, d)
        check("WT40a 最小根平移", eig(t+.13, d) >= target-2.e-12)
        check("WT40a 根差平移", eig(t, d+.13) >= target-2.e-12)
    for s in (0., .05, .2, .7, 1., 3., 9., 20.):
        q = s*(a+1)/2.
        tail = (1+s/2)*exp(-s/2)+s/2*np.sum(w*(q/4)*np.exp(-s+q/2))
        close("WT41b 第二奇异值尾", tail, s*exp(-s/2)+exp(-s))
    close("WT41b 第二奇异值二矩",
          50*np.sum(w*(x*np.exp(-x/2)+np.exp(-x))), 5.)


def projections():
    """抽根前固定正交列，负部投影逐式重选。"""
    for p in (3, 11, 23):
        w = rng.normal(size=(p, 4, 3, 4*p))
        weight = rng.random(p)
        weight /= weight.sum()
        g = np.einsum("x,xijc,xijd->cd", weight, w, w)
        lam = rng.normal(size=4)
        lam /= np.linalg.norm(lam)
        u = np.einsum("i,xijc->xjc", lam, w)
        k = np.einsum("x,xjc,xjd->cd", weight, u, u)
        check("WT42 非对易系数", np.linalg.norm(k@g-g@k) > .1)
        c = .17
        vals, vecs = np.linalg.eigh(k-c*g)
        basis = vecs[:, vals < 0]
        y = w@basis
        mu = np.einsum("x,xijc,xijc->xc", weight, y, y)
        mass = mu.sum()
        norms = np.sum(y*y, axis=(1, 2), keepdims=True)**.5
        v = y/norms
        observed = np.einsum("i,xijc->xjc", lam, v)
        root = (mu*np.sum(observed**2, axis=1)).sum()/mass
        close("WT42 负部与整表读数", np.sum(np.maximum(-vals, 0.)), (c-root)*mass)
        close("WT42 整表归一", mass, np.trace(basis.T@g@basis))
        check("WT42 系数缩放界", np.linalg.eigvalsh(g-k) >= -1.e-10)
        zeta = rng.uniform(.1, 1., size=(p, 1))
        new = mu*zeta**4
        tv = .5*np.abs(mu/mass-new/new.sum()).sum()
        check("WT6 乘子根律", tv <= 1.-new.sum()/mass+1.e-13)
        close("WT6 根矩阵不变", y*zeta[:, None, None, :]**2 /
              np.linalg.norm(y*zeta[:, None, None, :]**2, axis=(1, 2), keepdims=True), v)
        # 周期边界上直接比较全矩阵相位交换子与最短位移写法。
        l0 = 4*p
        phase = np.exp((2j*pi/l0)*np.arange(l0))
        mid = np.arange(l0)[None, :]-np.arange(l0)[:, None]
        mid = (mid+l0//2) % l0-l0//2
        actual = np.linalg.norm(phase[:, None]*k-k*phase[None, :])**2
        predicted = np.sum(abs(np.expm1((2j*pi/l0)*mid))**2*k*k)
        close("WT43a 相位交换子", actual, predicted)
        # 同一投影下两次分部误差均可先在列和与根上作 Cauchy。
        h = rng.normal(size=y.shape)
        z = rng.normal(size=mu.shape)
        e = rng.normal(size=y.shape)
        a = np.sqrt(weight)[:, None, None, None]
        for l, r in ((a*y*z[:, None, None, :], a*h), (a*e, a*h)):
            check("SU44 总平方 Cauchy", abs(np.sum(l*r)) <= np.linalg.norm(l)*np.linalg.norm(r))


def historical_checks():
    c1, c3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for colors in (1, 3):
        affinity = (2*sqrt(c1*c3)/(c1+c3))**(2*colors)
        check("紧圆群磁读数", 0 < affinity < 1. and 1/affinity**2 > 1.)

    def theta(s):
        nn = np.arange(-160, 161)
        return np.exp(-pi*s*nn**2).sum()

    g = 1.25
    for s in (.004, .01, .04, .5, 1., 91.):
        close("Maxwell Theta 互反", theta(s), theta(1/s)/sqrt(s))

    def log_trace(x, y, clock):
        t = clock*x
        flux = 0.
        for length in (x, y, 1.):
            u = clock*length**2/y
            flux += 3*log(theta(g*g*u)*theta(u/(g*g)))
        m = np.arange(-14, 15)
        waves = np.sqrt((m[:, None, None]/x)**2+(m[None, :, None]/y)**2+m[None, None, :]**2)
        return flux-6*np.log1p(-np.exp(-2*pi*t*waves[waves > 0.])).sum()

    def rank(x, y):
        l1, l2, l3 = (log_trace(x, y, j/2.) for j in (1, 2, 3))
        check("Maxwell 三迹凸性", l1+l3 > 2*l2)
        return exp(2*l1-l2), exp(l1+l3-2*l2)-1.

    square = [rank(x, x) for x in (48, 96)]
    long = [rank(x, 2.) for x in (48, 96)]
    close("Maxwell 方盒", square[1][0]/square[0][0], 8., 1.e-10)
    close("Maxwell 固定 Y", long[1], long[0], 1.e-10)
    for x in (48, 96):
        z0 = np.array([(theta(.5*j*g*g/x)*theta(.5*j/(x*g*g)))**3 for j in (1, 2, 3)])
        close("Maxwell 短边通量", z0[0]*z0[2]/z0[1]**2, 64/27, 3.e-10)
    for y in (2., 64.):
        x = 64.
        a = x/2**18
        close("Maxwell 辅助对根", 8*np.sin(pi*a/x)**2*(y/a)**2, 8*pi*pi*(y/x)**2, 1.e-10)
        close("Maxwell 物理波", 2*pi*y/x, 2*pi if y == x else pi/16.)
    for scale in (1., 4., 64.):
        energies = np.array([0., .7, 1.8, 1.8])/scale
        k = np.array([np.exp(-j*scale*energies).sum() for j in (1, 2, 3)])
        check("共形严格对数凸", k[0]*k[2] > k[1]**2)
        close("共形同放热秩", k[0]**2/k[1], (1+exp(-.7)+2*exp(-1.8))**2/
              (1+exp(-1.4)+2*exp(-3.6)))

    # 正铁磁转移比为 2，端点及五个内点各取三种有界外场。
    for fields in product((1, 3, 5), repeat=7):
        a, b, c, d = 2**fields[0], 0, 0, 2**(6-fields[0])
        for m in fields[1:]:
            u, v = 2**m, 2**(6-m)
            a, b, c, d = (2*a+b)*u, (a+2*b)*v, (2*c+d)*u, (c+2*d)*v
        det = a*d-b*c
        check("Ising 端点行列式", det == 3**6*2**42)
        s = a+b+c+d
        check("Ising 端点协方差", (a+d-b-c)*s-(a+b-c-d)*(a+c-b-d) == 4*det > 0)
    return square[1][0]/square[0][0], long[1][0]/long[0][0]


def green_projection():
    """真实四维 3^4 内点 Dirichlet 盒，放进 5^4 周期格并取零外延。"""
    n = 5
    site_shape = (n,)*4
    dims = tuple(range(4))
    grid = np.indices(site_shape)
    mid = np.array([n//2]*4)
    centre = tuple(mid)
    core = np.max(abs(grid-mid[:, None, None, None, None]), axis=0) <= 1
    xidx = np.full(site_shape, -1, dtype=int)
    xidx[core] = np.arange(core.sum())
    m = int(core.sum())
    rows = {}
    for i in dims:
        good = core & np.roll(core, -1, axis=i)
        rows[i] = (xidx[good], np.roll(xidx, -1, axis=i)[good], good)
    source = np.zeros((m, 3))
    source[xidx[centre], 1] = 1.
    cut = (.42**np.sum((grid-mid[:, None, None, None, None])**2, axis=0))[..., None]
    cut[~core] = 0.
    u = qexp(.12*rng.normal(size=(4,)+site_shape+(3,)))
    speed = rng.normal(size=(4,)+site_shape+(3,))

    def sh(a, i, num=1):
        return np.roll(a, -num, axis=i)

    def rotation(v):
        return np.stack([adj(v, x) for x in np.eye(3)], axis=-1)

    def mv(r, v):
        return np.einsum("...ij,...j->...i", r, v)

    def matrix(rot, diag=8.):
        mat = np.zeros((m, 3, m, 3))
        for i, (a, b, valid) in rows.items():
            val = rot[i][valid]
            mat[a, :, b, :] -= val
            mat[b, :, a, :] -= val.swapaxes(-1, -2)
        return mat.reshape(m*3, m*3)+diag*np.eye(m*3)

    def lift(v):
        out = np.zeros(site_shape+(3,))
        out[core] = v.reshape(m, 3)
        return out

    def lap(v, rot):
        return sum(2*v-mv(rot[i], sh(v, i))
                   -sh(mv(rot[i].swapaxes(-1, -2), v), i, -1) for i in dims)

    def codpair(v, rot, i=0, j=1, sub=True):
        result = np.zeros((4,)+v.shape)
        result[j] = sh(mv(rot[i].swapaxes(-1, -2), v), i, -1)
        result[i] = -sh(mv(rot[j].swapaxes(-1, -2), v), j, -1)
        if sub:
            result[j] -= v
            result[i] += v
        return result

    def four(a, b, c, d):
        return mul(mul(a, b), inv(mul(d, c)))

    def compute(v, differentiate=False):
        rot = rotation(v)
        mat = matrix(rot)
        invmat = np.linalg.inv(mat)
        g = lift(invmat@source.ravel())
        x = codpair(cut*g, rot)
        z = np.zeros_like(x)
        if differentiate:
            dv = mul(np.concatenate((np.zeros_like(speed[..., :1]), speed), -1), v)
            dr = np.stack([2*np.cross(speed, rot[..., i]) for i in range(3)], axis=-1)
            dmat = matrix(dr, diag=0.)
            dg = lift(-invmat@dmat@g[core].ravel())
            dx = codpair(cut*dg, rot)+codpair(cut*g, dr, sub=False)
            dz = np.zeros_like(x)
        for i, j in combinations(dims, 2):
            p = four(v[i], sh(v[j], i), sh(v[i], j), v[j])
            f = p[..., 1:]
            z += codpair(f, rot, i, j)
            if differentiate:
                fp = sum(four(a[i], sh(b[j], i), sh(c[i], j), d[j])[..., 1:]
                         for a, b, c, d in [(dv, v, v, v), (v, dv, v, v),
                                           (v, v, dv, v), (v, v, v, dv)])
                dz += codpair(fp, rot, i, j)+codpair(f, dr, i, j, sub=False)
                if (i, j) == (0, 1):
                    comm = lap(cut*g, rot)-cut*lap(g, rot)
                    close("WT10e Green 截断交换子", f[centre][1],
                          np.sum(lap(f, rot)*cut*g)-np.sum(f*comm))
        norm = sqrt(1+np.sum(z*z))
        y = np.sum(x*z)/norm
        if not differentiate:
            return g, x, y
        dy = (np.sum(dx*z)+np.sum(x*dz))/norm-y*np.sum(z*dz)/norm**2
        close("WT10b 配置导数方程",
              (mat@dg[core].ravel()+dmat@g[core].ravel()).reshape(m, 3), 0.)
        close("WT10a Green 源", lap(g, rot)[core], source)
        energy = sum(np.sum((mv(rot[i], sh(g, i))-g)**2) for i in dims)
        close("WT10b Green 能量", energy, g[centre][1])

        flat = np.broadcast_to(np.eye(3), rot.shape)
        positive = np.linalg.inv(matrix(flat)[::3, ::3])
        check("WT10b 逐点支配", np.linalg.norm(g[core], axis=-1)
              <= positive[:, xidx[centre]]+1.e-13)
        # 所有内部原边的三个方向同时求逆，核对单边导数的能量上端。
        rhs, bounds = [], []
        gc = g[core]
        for i, (a, b, valid) in rows.items():
            rotab = rot[i][valid]
            for color in np.eye(3):
                drab = ad(color)@rotab
                r1 = np.zeros((len(a), m, 3))
                r1[np.arange(len(a)), a] = mv(drab, gc[b])
                r1[np.arange(len(a)), b] = mv(drab.swapaxes(-1, -2), gc[a])
                current = mv(rotab, gc[b])-gc[a]
                upper = 8*(dot(gc[b], gc[b])+positive[b, b]*dot(current, current))
                rhs.append(r1.reshape(len(a), -1))
                bounds.append(upper)
        rhs, bounds = np.vstack(rhs), np.concatenate(bounds)
        grad = rhs@invmat
        check("WT10b 单边一阶能量", dot(rhs, grad) <= bounds+1.e-13)
        close("WT10b 一阶能量合并", dot(rhs, grad), dot(grad@mat, grad))
        # 再核查局部场变换的协变性。保留中心色不变，以便同一源逐点比较。
        omega = qexp(rng.normal(size=site_shape+(3,)))
        omega[centre] = [1., 0., 0., 0.]
        changed = np.array([mul(mul(omega, v[i]), inv(sh(omega, i))) for i in dims])
        gg, xx, yy = compute(changed)
        close("WT10a 局部规变换 Green", gg, adj(omega, g))
        close("WT10a 局部规变换速度", xx, adj(omega[None], x))
        close("WT10a 局部规变换读数", yy, y)
        return dg, dx, dy

    derivative = compute(u, True)
    h = 1.e-4
    vals = [compute(mul(qexp(k*h*speed), u)) for k in (2., 1., -1., -2.)]
    for key, group, der in zip(("Green", "速度", "归一力"), zip(*vals), derivative):
        a, b, c, d = group
        close("WT10b 差分 "+key, (-a+8*b-8*c+d)/(12*h), der, 1.e-9)


def main():
    exponents()
    curvature()
    green_projection()
    two_index()
    support_solve()
    flat_kernel()
    gaussian()
    projections()
    square, long = historical_checks()
    print(f"WT seed={SEED}  groups={len(counts)}  scalar_checks={sum(counts.values())}")
    for name, n in counts.items():
        print(f"  {name}  {n}")
    print(f"X(96)/X(48) square={square:.9f} long={long:.9f}")
    print("WT finite checks passed")


if __name__ == "__main__":
    main()
