"""第 165 轮 BA。只检查有限恒等式、主项、常数和反查，不采样原历史。"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import asinh, exp, log, pi, sin, sqrt, tanh
import numpy as np


counts = Counter()
rng = np.random.default_rng(16520261217)
pairs = list(combinations(range(4), 2))


def check(label, cond):
    cond = np.asarray(cond)
    if not np.all(cond):
        raise AssertionError((label, np.argwhere(~cond)[:3]))
    counts[label] += cond.size


def eq(label, actual, expect, tol=2e-11):
    actual, expect = np.broadcast_arrays(actual, expect)
    err = np.abs(actual - expect) / (1.0 + np.abs(expect))
    if not np.all(np.isfinite(err)) or err.max() > tol:
        k = np.unravel_index(err.argmax(), err.shape)
        raise AssertionError((label, k, actual[k], expect[k], err.max(), tol))
    counts[label] += actual.size


def inner(x, y):
    return np.sum(x * y, axis=-1)


def norm2(x):
    return np.vdot(x, x).real


def bracket(x, y):
    return 2 * np.cross(x, y)


def mul(x, y):
    a, v = x[..., :1], x[..., 1:]
    b, w = y[..., :1], y[..., 1:]
    return np.concatenate((a*b-inner(v, w)[..., None], a*w+b*v+np.cross(v, w)), -1)


def inv(x):
    return x * np.array([1., -1., -1., -1.])


def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/pi)*v), axis=-1)


def transport(x, v):
    z = np.concatenate((np.zeros_like(v[..., :1]), v), axis=-1)
    return mul(mul(x, z), inv(x))[..., 1:]


def raw_face(u, v):
    """四根正边依次在 i, j+i, i+j, j，独立逐段搬运。"""
    a, b, c, d = u
    i, j, k, l = v
    edges = [a, b, inv(c), inv(d)]
    velocities = [i, j, -transport(inv(c), k), -transport(inv(d), l)]
    cur = edges[0]
    us = [velocities[0]]
    for n in range(1, 4):
        us.append(transport(cur, velocities[n]))
        cur = mul(cur, edges[n])
    return cur, sum(us), sum(bracket(us[m], us[n]) for m, n in pairs)


def lattice():
    def shift(v, i):
        return np.roll(v, -1, axis=i)

    n = 5
    shape = (4,) + (n,)*4 + (3,)
    z, w, a = rng.standard_normal((3,)+shape)
    const = rng.standard_normal((4, 1, 1, 1, 1, 3))
    for noise in (1.2, .05, .002, .0001):
        u = qexp(noise*a)
        b = const + noise*w

        def t(i, f):
            return transport(u[i], shift(f, i))

        def d(i, f):
            return t(i, f)-f

        def ds(i, f):
            return np.roll(transport(inv(u[i]), f), 1, axis=i)-f

        def face(v, i, j):
            return v[i], shift(v[j], i), shift(v[i], j), v[j]

        f = {}
        db = np.array([[d(i, b[j]) for j in range(4)] for i in range(4)])
        csq = jsum = ksum = qsum = altsq = 0.
        forceform = derivative = 0.
        delta = sum(ds(i, b[i]) for i in range(4))
        for i, j in pairs:
            fi, bi = face(u, i, j), face(b, i, j)
            p, c, ordered = raw_face(fi, bi)
            c0, F = p[..., 0], p[..., 1:]
            f[i, j], f[j, i] = F, -F
            x, y = b[i], b[j]
            r, s = db[i, j], db[j, i]
            X, Y = bracket(F, x), bracket(F, y)
            eq("BA9 伴随", transport(p, x)-x,
               c0[..., None]*X + bracket(F, X)/2)
            eq("BA9 力", inner(c, F), inner(r-s, F))
            eq("BA10 两路", d(i, d(j, x))-d(j, d(i, x)),
               transport(p, t(j, t(i, x)))-t(j, t(i, x)))
            q = 2*inner(transport(p, t(j, x))-t(j, x), t(i, y))
            qi = inner(x, d(i, ds(j, y))-ds(j, d(i, y)))
            qj = inner(y, d(j, ds(i, x))-ds(i, d(j, x)))
            eq("BA11 配对", q.sum(), (qi+qj).sum(), 1.e-10)
            qsum += q.sum()
            altsq += norm2(r-s)
            eq("BA12 逐段合成", c, x+y+r-transport(p, x+y+s))
            jdot = inner(ordered, F)
            qp = 2*inner(X, y)+2*inner(X, r)-2*inner(Y, s)-inner(X, Y)
            jp = 2*inner(X, y)+inner(2*X+Y, r)-inner(X+2*Y, s)-inner(X+Y, X+Y)
            kp = (-inner(2*X+3*Y, r)+inner(3*X+2*Y, s)
                  + 2*inner(X, X)+2*inner(Y, Y)+3*inner(X, Y))
            if noise <= .002:
                eps = np.linalg.norm(p-np.array([1., 0., 0., 0.]), axis=-1)
                M = sum(np.linalg.norm(v0, axis=-1) for v0 in (r, s, X, Y))
                check("BA12 余项 C", np.linalg.norm(c-(r-s-X-Y), axis=-1)
                      < 8*eps*M + 1.e-13)
                check("BA12 余项 Q", abs(q-qp) < 12*eps*M**2 + 1.e-13)
                check("BA12 余项 J", abs(jdot-jp) < 20*eps*M**2 + 1.e-13)
            eq("BA14 括号消去",
               inner(r-s-X-Y, r-s-X-Y)-inner(r-s, r-s)+qp-jp, kp)
            csq += norm2(c)
            jsum += np.sum(jdot)
            ksum += np.sum(kp)
            # 沿真实四边乘积测地线独立差分，不用有序括号作参考值。
            def action(speed, h):
                q1, q2, q3, q4 = [mul(qexp(h*bb), uu)
                                   for uu, bb in zip(fi, speed)]
                return 1.-mul(mul(q1, q2), mul(inv(q3), inv(q4)))[..., 0]
            h = .0008
            num = (-action(bi, 2*h)+16*action(bi, h)-30*action(bi, 0)
                   +16*action(bi, -h)-action(bi, -2*h))/(12*h*h)
            eq("WF21 测地二阶", num, c0*inner(c, c)+jdot, 1.e-7)
            si = face(z, i, j)
            derivative += np.sum((-action(si, 2*h)+8*action(si, h)
                                  -8*action(si, -h)+action(si, -2*h))/(12*h))
            forceform += np.sum(inner(F, d(i, z[j])-d(j, z[i])))
        eq("BA9 真作用力", derivative, forceform, 2.e-8)
        eq("BA11 空间分部", altsq+norm2(delta), norm2(db)+qsum)
        if noise <= .002:
            err = abs(csq+norm2(delta)-norm2(db)-jsum-ksum)
            check("BA14 总余项", err < 100*noise*norm2(db))
        for i in range(4):
            comm = sum(d(i, ds(j, b[j]))-ds(j, d(i, b[j]))
                       for j in range(4) if j != i)
            eq("BA30 散度恒等式",
               sum(ds(j, db[j, i]-db[i, j]) for j in range(4)) + d(i, delta),
               sum(ds(j, db[j, i]) for j in range(4))+comm)
            force = sum(ds(j, f[j, i]) for j in range(4) if j != i)
            for l in range(4):
                lhs = sum(ds(j, bracket(f[j, i], b[l]))
                          for j in range(4) if j != i)-bracket(force, b[l])
                rhs = sum(bracket(ds(j, f[j, i])+f[j, i], ds(j, b[l]))
                          for j in range(4) if j != i)
                eq("BA10 乘积法则", lhs, rhs)


def ad(v):
    return bracket(v, np.eye(3)).T


def kernel(k, v, start=False):
    s, a = 2*np.sin(k/2), np.cos(k/2)
    r = s@s
    B = np.array([ad(x) for x in v])
    t = -1j * a[:, None, None]*B
    w = np.einsum("i,ijk->jk", s, t)
    h = s[:, None, None, None]*t[None]+s[None, :, None, None]*t[:, None]
    h = (h - np.eye(4)[:, :, None, None]*w) / r
    if start:
        h *= np.exp(.5j*(k[:, None]-k[None, :]))[:, :, None, None]
    return h.transpose(0, 2, 1, 3).reshape(12, 12)


def basis_response(k, v, direct):
    """每个输入都独立保留色。矩阵以输入基向量对应行。"""
    s, a = 2*np.sin(k/2), np.cos(k/2)
    r = s@s
    p = np.eye(4)-np.outer(s, s)/r
    P = np.kron(p, np.eye(3))
    K = r*P
    h = kernel(k, v)
    B = np.array([ad(x) for x in v])
    t = -1j * a[:, None, None]*B
    w = np.einsum("i,ijk->jk", s, t)
    dot = np.block([[(2*w if i == j else np.zeros_like(w))-s[i]*t[j]-s[j]*t[i]
                     for j in range(4)] for i in range(4)])
    eq("BA20 对称", h, h.conj().T)
    eq("BA20 Sylvester", h@K+K@h, -dot)
    eq("BA20 Gauss", h@np.kron(s[:, None], np.eye(3)), t.reshape(12, 3))
    eq("BA20 起点共轭", kernel(-k, v, True), kernel(k, v, True).conj())
    eq("BA20 起点周期", kernel(k+[0., 2*pi, 0., 0.], v, True),
       kernel(k, v, True))
    z = np.eye(12).reshape(12, 4, 3)
    Hz = h.T.reshape(12, 4, 3)
    dz = Hz - bracket(v, z)/2
    d = lambda i, j: 1j*(s[i]*z[:, j]-s[j]*z[:, i])
    Y = lambda i, j, l: -bracket(v[l], d(i, j))
    E = lambda i, j: 1j*s[i]*Hz[:, j]-a[j]*bracket(v[j], z[:, i])+Y(i, j, j)/2
    Q = np.zeros((12, 12), dtype=complex)
    csum = esum = ksum = uv = 0.
    tp = norm2(w)/r
    eq("BA26 H", norm2(h), (2*norm2(t)+2*tp)/r)
    for i in range(4):
        for j in range(4):
            eq("BA21 E 纵", P@E(i, j), E(i, j))
            esum += norm2(E(i, j))/r
    for i, j in pairs:
        d0 = d(i, j)
        Ma = (a[i]*bracket(v[i], z[:, j])-a[j]*bracket(v[j], z[:, i])
              + bracket(v[i]+v[j], d0)/2)
        C = Ma + 1j*(s[i]*Hz[:, j]-s[j]*Hz[:, i])
        C0 = C - bracket(v[i]+v[j], d0)/2
        Q += d0.conj()@Ma.T+Ma.conj()@d0.T
        eq("BA21 C 纵", P@C, C)
        eq("BA21 C 对 E", E(i, j)-E(j, i)-Y(i, j, i)-Y(i, j, j), C)
        for l in range(4):
            eq("BA25 旋度", 1j*np.exp(1j*k[l]/2)*(s[i]*E(j, l)-s[j]*E(i, l)),
               Y(i, j, l))
        X, Y0 = Y(i, j, i), Y(i, j, j)
        eq("BA27 交叉", np.vdot(Y0, E(i, j)).real, norm2(Y0)/2)
        eq("BA27 交叉", np.vdot(X, E(j, i)).real, -norm2(X)/2)
        eq("BA26 C 末项", norm2(C)-norm2(C0),
           2*norm2(v[i]+v[j])*(s[i]**2+s[j]**2))
        ksum += (-np.vdot(2*X+3*Y0, E(i, j))+np.vdot(3*X+2*Y0, E(j, i))
                 + 2*norm2(X)+2*norm2(Y0)+3*np.vdot(X, Y0)).real/r
        csum += norm2(C0)
        jtr = (bracket(v[i]+v[j], C)
               + 2*(a[i]*bracket(v[i], Hz[:, j])-a[j]*bracket(v[j], Hz[:, i]))
               - bracket(v[i], bracket(v[j], d0))/2)
        uv -= np.vdot(d0, jtr).real/r
        if direct:
            # 以面心为原点，先还原右架普通导数，再对四边做真实群乘法。
            phases = np.exp(.5j*np.array([-k[j], k[i], k[j], -k[i]]))
            dirs = [i, j, i, j]
            zz = z[:, dirs].transpose(1, 0, 2)*phases[:, None, None]
            bb = dz[:, dirs].transpose(1, 0, 2)*phases[:, None, None]
            vbase = v[dirs, None]

            def diff(vel, part):
                step = 2.e-6
                def val(x):
                    return raw_face(qexp(x*part(zz)), vbase+x*part(vel))
                vp, vm = val(step), val(-step)
                return [(up-um)/(2*step) for up, um in zip(vp, vm)]

            def complex_diff(vel):
                return [u+1j*v0 for u, v0 in zip(diff(vel, np.real), diff(vel, np.imag))]

            pla, actual_c, actual_j = complex_diff(bb)
            eq("BA19 面导数", pla[:, 1:], d0, 5.e-9)
            eq("BA21 四边核", actual_c, C, 5.e-9)
            parallel = -bracket(vbase, zz)/2
            eq("BA19 平行", complex_diff(parallel)[1], Ma, 5.e-9)
            eq("BA29 色迹", actual_j.reshape(4, 3, 3).trace(axis1=1, axis2=2),
               jtr.reshape(4, 3, 3).trace(axis1=1, axis2=2), 2.e-8)
            eq("BA29 迹配对", np.vdot(d0, actual_j), np.vdot(d0, jtr), 2.e-8)
    eq("BA18 作用三阶", Q, dot)
    eq("BA26 中心旋度", csum, 2*(norm2(t)-tp))
    cross = sum(2*(s[i]**2+s[j]**2)*(norm2(v[i])+norm2(v[j]))
                for i, j in pairs)/r
    eq("BA26 空间项", esum, (4*norm2(t)+2*tp)/r+cross)
    return np.array([norm2(h), csum/r, esum, ksum, uv])


def symbols():
    for i in range(42):
        k = rng.uniform(-pi, pi, 4)
        v = rng.normal(size=(4, 3))
        basis_response(k, v, i < 14)
        h = kernel(k, v)
        r = 4*np.sum(np.sin(k/2)**2)
        filt = 0.
        for n in range(1, 18):
            filt += (1-r/16)**(n-1)/16
            eq("BA22 有限核", filt*r*h, (1-(1-r/16)**n)*h)
        # 以实际起点核的有限差分核对临界对数系数。
        unit = k/np.linalg.norm(k)
        eps, step = .0005, 2.e-8
        grad2 = sum(norm2((kernel(eps*unit+step*e, v, True)-
                           kernel(eps*unit-step*e, v, True))/(2*step))
                    for e in np.eye(4))
        eq("BA34 主系数", eps**4*grad2, 80*norm2(v), 2.e-6)
    # 一整组独立反号平均清除异轴奇项，核对 BA29 及 BA14 的色交叉。
    for _ in range(6):
        k = rng.uniform(.01, pi, 4)
        s, a = 2*np.sin(k/2), np.cos(k/2)
        r = s@s
        v = rng.normal(size=(4, 3))
        vals = [basis_response(k*sign, v, False)
                for sign in product((-1., 1.), repeat=4)]
        _, _, _, kval, uval = np.mean(vals, axis=0)
        ref = sum(4*(s[i]**2+s[j]**2)*norm2(v[i]+v[j])/r for i, j in pairs)
        eq("BA27 K", kval, ref)
        ref = 0.
        for i, j in pairs:
            ref += ((s[i]**2+s[j]**2)/r
                    * (4*(norm2(v[i])+norm2(v[j])+v[i]@v[j])
                       + 16*(a[i]**2*norm2(v[i])+a[j]**2*norm2(v[j]))/r))
        eq("BA29 有向迹", uval, ref)


def conditional_ibp():
    """单球的 BA8、23 分部，测试插入真条件密度的两份力和读场系数。"""
    # 双极角参数，精确积球指标到求积截断阶。
    n = 32
    x, w = np.polynomial.legendre.leggauss(18)
    t, u, v = np.meshgrid((x+1)/2, np.arange(n)*2*pi/n, np.arange(n)*2*pi/n,
                          indexing="ij")
    q = np.stack([np.sqrt(t)*np.cos(u), np.sqrt(t)*np.sin(u),
                  np.sqrt(1-t)*np.cos(v), np.sqrt(1-t)*np.sin(v)], axis=-1)
    pins = qexp(rng.standard_normal((6, 3)))
    # S=6-q·p；D_i 对应左乘 exp(t e_i)。
    p = pins.sum(axis=0)
    tangent = np.eye(4)[1:]
    dq = np.array([mul(e, q) for e in tangent])
    eq("BA8 右架", dq[0], np.stack((-q[..., 1], q[..., 0],
                                      -q[..., 3], q[..., 2]), axis=-1))
    for beta in (.5, 1., 2.5):
        wt = w[:, None, None] * np.exp(beta*(q@p))
        wt /= wt.sum()
        f = q[..., 0]*q[..., 2]+q[..., 1]**2
        def integral(y):
            return (wt*y).sum()
        for i in range(3):
            df = (q[..., 0]*dq[i, ..., 2]+dq[i, ..., 0]*q[..., 2]
                  + 2*q[..., 1]*dq[i, ..., 1])
            zi = -(dq[i]@p)
            eq("BA23 一次分部", beta*integral(f*zi), integral(df), 5.e-12)
            for j in range(3):
                zj = -(dq[j]@p)
                dij = -(mul(tangent[j], dq[i])@p)
                eq("BA23 两力分部", beta*integral(zi*zj*f*f),
                   integral(dij*f*f+zj*2*f*df), 1.e-11)
                reversed_d = -(mul(tangent[i], dq[j])@p)
                eq("BA16 单球 Hessian", (dij+reversed_d)/2, (i == j)*(q@p))


def bessel_g4():
    # t=x/(1-x)，大参数用 I_0 的标准渐近式，另有四维直接积分对照。
    def integrate(n):
        z, w = np.polynomial.legendre.leggauss(n)
        x = (1+z)/2
        t = x/(1-x)
        y = 2*t
        v = np.empty_like(y)
        b = y < 200
        v[b] = np.exp(-y[b])*np.i0(y[b])
        inv8 = 1/(8*y[~b])
        f = term = np.ones_like(inv8)
        for j in range(1, 11):
            term = term*((2*j-1)**2/j)*inv8
            f = f+term
        v[~b] = f/np.sqrt(2*pi*y[~b])
        return np.sum(w/2*v**4/(1-x)**2)
    g = integrate(140)
    eq("BA26 Bessel", g, integrate(86), 2.e-12)
    eq("BA26 g4", g, .1549333902310602, 2.e-12)
    return g


def quadrature(n):
    # 对称积分，使用逐轴反号不变的中点网格。
    k = (np.arange(n)+.5)*pi/n
    s2, c2 = 4*np.sin(k/2)**2, np.cos(k/2)**2
    u = s2[:, None, None]+s2[None, :, None]+s2[None, None, :]
    v = c2[:, None, None]
    vals = np.zeros(11)
    for a, b in zip(s2, c2):
        r_inv = 1/(a+u)
        l = a*r_inv
        g = b*r_inv
        qv = l*g
        vals += np.array([z.sum() for z in (
            r_inv, l, g, qv, (a*b)*r_inv, l*v/2,
            16*(g+qv), 16*(g-qv), 32*g+16*qv+2*(1+2*l),
            (1+2*l)*(4+16*g), 4*(1+2*l))])
    return vals/n**4


def integrated():
    g4 = bessel_g4()
    low, high = quadrature(22), quadrature(44)
    ref = np.array([g4, .25, g4-1/16, (g4-1/8)/2, 0., 0.,
                    24*g4-2, 8*g4, 40*g4, 32*g4+3, 6.])
    mask = np.arange(11) != 4
    mask[5] = False
    eq("BA26 四维积分", high[mask], ref[mask], .0006)
    eq("BA26 外推复核", ((4*high-low)/3)[mask], ref[mask], 2.e-5)
    bstar, astar = high[4], high[5]
    eq("BA32 八边", 6*astar+bstar, .5)
    check("BA32 分离", abs(astar-bstar) > .001)
    # 三个独立积分给 H、C°、空间和括号的系数。
    for g in (Fraction(1), Fraction(9, 58), Fraction(17, 110)):
        T, P = 8*(g-Fraction(1, 16)), 4*(g-Fraction(1, 8))
        check("BA26 H 常数", 2+2*T+2*P == 24*g)
        check("BA26 C 常数", 2*(T-P) == 8*g)
        check("BA26 E 常数", 4*T+2*P+3 == 40*g)
        check("BA29 常数", 6+16*(2*g-Fraction(3, 16)) == 32*g+3)
    print(f"g4={g4:.12f}  32g4+2={32*g4+2:.12f}  "
          f"32g4+3={32*g4+3:.12f}  40g4={40*g4:.12f}")
    print(f"star a*={astar:.9f} b*={bstar:.9f} (44^4 quadrature)")


def radial():
    # 按其余三轴的平方和分组，检查权重是起点距离及其零行。
    def energy(N):
        z = np.arange(-N-1, N+2)
        freq = np.bincount(z*z).astype(float)
        bins = np.convolve(np.convolve(freq, freq), freq)
        rsq = np.arange(len(bins))
        def phi(x):
            return np.maximum(0, log(N)-.5*np.log(np.maximum(x, 1)))
        out = 0.
        for x in z:
            q = rsq+x*x
            diff = phi(q+2*x+1)-phi(q)
            if x == 0:
                eq("BA33 零行", diff[0], 0.)
            out += np.sum(bins*diff**2/np.maximum(1, q))
        return 4*out
    ns = 2**np.arange(2, 7)
    values = np.array([energy(int(n)) for n in ns])
    check("BA33 对数", abs(values-2*pi**2*np.log(ns)) < 30)
    eq("BA33 相邻壳", np.diff(values)[-1]/log(2), 2*pi**2, .015)
    print("radial", [(int(n), round(e, 7)) for n, e in zip(ns, values)])


def fields():
    F = Fraction
    check("BA37 体积幂次", 4*F(7, 24)-2*F(1, 20) == F(16, 15) > 1)
    check("BA38 吸收", -F(1, 6)+(4*F(7, 24)-1)/2 == -F(1, 12) < 0)
    # 直接从非交换的正矩阵乘积和 Hilbert-Schmidt 迹幂检查 U92 的一次 Hölder。
    for q in (2, 3, 4, 7):
        for _ in range(5):
            mats = rng.normal(size=(q, 5, 5))
            mats = mats @ mats.transpose(0, 2, 1)
            lhs, rhs = np.eye(5), 1.
            for a in mats:
                lhs = lhs@a
                rhs *= (np.linalg.eigvalsh(a)**q).sum()**(1/q)
            check("BA37 迹幂", abs(np.trace(lhs)) <= rhs+1.e-11)
    for _ in range(45):
        k = rng.uniform(-pi, pi, 4)
        s = 2*np.sin(k/2)
        r = s@s
        K = r*np.eye(4)-np.outer(s, s)
        cov = K/r**2
        curl = 1j*np.array([s[i]*np.eye(4)[j]-s[j]*np.eye(4)[i] for i, j in pairs])
        eq("BA39 力协方差", K@cov@K, K)
        eq("BA39 力正交", curl@cov@curl.conj().T, curl@curl.conj().T/r)
        def variance(M):
            return 3*np.trace(M@cov@M.conj().T).real
        eq("BA36 自旋计数", variance(curl), 9.)
        for n in (1, 2, 4, 15):
            v = 1-(1-r/16)**n
            stencil = curl @ (np.eye(4)-v/r*K)
            eq("BA36 残差", variance(stencil), 9*(1-v)**2)
            eq("BA47 Sylvester 余项", np.linalg.norm((1-v)*K),
               (1-r/16)**n*r*sqrt(3))


def minors(v, k):
    return np.array([[np.linalg.det(v[np.ix_(I, J)])
                      for J in combinations(range(3), k)]
                     for I in combinations(range(4), k)])


def small_pole(v, n, z):
    return (np.outer(n, bracket(v, z).sum(axis=0))
            + bracket(v, n@z)-bracket(n@v, z))


def cofactor_product(w, y):
    # 对每个三阶子式沿全部九个位置作余子式展开，输入 w 为所有二阶子式。
    rows = list(combinations(range(4), 2))
    cols = list(combinations(range(3), 2))
    result = []
    for idx in combinations(range(4), 3):
        val = 0.
        for r, s in product(range(3), repeat=2):
            i = rows.index(tuple(x for x in idx if x != idx[r]))
            j = cols.index(tuple(x for x in range(3) if x != s))
            val += (-1)**(r+s)*w[i, j]*y[idx[r], s]
        result.append(val)
    return np.array(result)[:, None]


def rank():
    for _ in range(40):
        basis = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        colors = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        x, y, n = basis[:3]
        c, e, w = colors
        a = np.outer(x, c)
        b = np.outer(y, e)
        z = np.outer(x, e)
        d = small_pole(a, n, z)
        eq("BA45 秩一", d, np.outer(n, bracket(c, e)))
        eq("BA45 秩一导数", norm2(minors(a+d, 2)), 4.)
        for r, t in ((1., .5), (.9, .09), (.3, .002), (.0002, .000001)):
            v = (a+r*b+t*np.outer(n, w))/sqrt(1+r*r+t*t)
            Q2, Q3 = minors(v, 2), minors(v, 3)
            sig = np.linalg.svd(v, compute_uv=False)
            eq("BA40 二阶子式", norm2(Q2), sum((sig[i]*sig[j])**2
                                                   for i, j in combinations(range(3), 2)))
            eq("BA40 三阶子式", norm2(Q3), np.prod(sig)**2)
            ratio = sqrt(norm2(Q3)/norm2(Q2))
            check("BA40 归一化", sig[2]/sqrt(3)-1.e-11 <= ratio <= sig[2]+1.e-11)
            direction = rng.standard_normal((4, 3))
            d3 = cofactor_product(Q2, direction)
            h = .000003
            eq("BA45 余子式导数", d3,
               (minors(v+h*direction, 3)-minors(v-h*direction, 3))/(2*h), 5.e-9)
        U = minors(a+b, 2)
        for theta in (0., .00001, .3, pi/4):
            v = np.cos(theta)*a+np.sin(theta)*b
            d = small_pole(v, n, z)
            eq("BA45 两平面", d, np.cos(theta)*np.outer(n, bracket(c, e)))
            eq("BA45 两平面导数", norm2(cofactor_product(U, d)), 4*np.cos(theta)**2)
            eq("BA40 轴组合", n@d, bracket(v, z).sum(axis=0))
            h = 1.e-6
            actual = kernel(h*n, v, True)@z.ravel() - bracket(v, z).ravel()/2
            eq("BA42 奇点", 1j*h*actual, d.ravel(), 6.e-6)
        # 联合高斯试验的特征方程以及对 t 的优化。
        var = rng.uniform(.03, 4.)
        gamma = rng.normal(size=3)
        theta = rng.normal(size=3)
        g = gamma@theta
        t = rng.normal()
        def characteristic(t):
            return exp(-.5*var*(t+g/var)**2-.5*(theta@theta))
        h = 1.e-5
        eq("BA44 特征方程", (characteristic(t+h)-characteristic(t-h))/(2*h),
           -(t*var+g)*characteristic(t), 3.e-9)
        check("BA44 优化", characteristic(0) <= exp(-.5*g*g/var)+2.e-15)


def log_response():
    # 球面二/四阶矩。由独立标准高斯的正交对称和半径矩精确求出。
    F = Fraction
    check("BA48 幂次", F(1, 1000)*2 < F(1, 20)-F(3, 2000))
    check("BA48 核半径", 2*F(1, 10)-F(1, 2) < 0)
    check("BA49 分部误差", 6*F(1, 10000) < F(1, 10))
    check("BA49 球面", 4*F(3, 24)+12*F(1, 24) == 1)
    # 在远离原点的 k 只留下有界项，用两段径向积分之差核对对数系数。
    # 计算四维格动量每个角点的精确乘子，再在 0<|k|<.1 上作 log 半径求积。
    # ±坐标轴与超立方体角点按 1/3、2/3 混合，二、四阶角平均精确。
    axes = np.r_[np.eye(4), -np.eye(4)]
    nodes = np.vstack([axes, np.array(list(product((-.5, .5), repeat=4)))])
    eq("BA49 角平均", (nodes**2).mean(axis=0), 1/4)
    eq("BA49 四次角平均", (nodes**2).T@(nodes**2)/len(nodes),
       (np.ones((4, 4))+2*np.eye(4))/24)
    # 选 v=e_0⊗i，z=e_1⊗j。在输出 1 轴 k 色上的系数为 -2 n_0。
    GLx, GLw = np.polynomial.legendre.leggauss(20)
    tau, weights = [], []
    for left in np.arange(2.5, 38., .5):
        tau.extend(left+.25+.25*GLx)
        weights.extend(.25*GLw)
    rho = np.exp(-np.array(tau))[:, None]
    s = 2*np.sin(rho[:, :, None]*nodes[None]/2)
    r = (s*s).sum(axis=2)
    sk = np.sin(rho*nodes[None, :, 0])
    def values(logn):
        m = -np.expm1(exp(logn)*np.log1p(-r/16))
        tr = -2*sk**2/r**3*m**2
        diag = sk**2/r**3*(1-s[:, :, 0]**2/r)*m**4
        off = sk**2/r**3*(1-s[:, :, 1]**2/r)*m**4
        return np.array([np.dot(weights, (y*rho**4).mean(axis=1))/(8*pi*pi)
                         for y in (tr, diag, off)])
    slopes = (values(56.)-values(36.))/20.
    eq("BA49 径向系数", slopes, np.array([-2/4, 3/24, 5/24])/(16*pi*pi), 2.e-10)
    print("BA49", slopes)


def joint_log_response():
    # 以 BA49 的完全角平均逐个构造 48×48 极限协方差。以下先除去 κ。
    axes = np.r_[np.eye(4), -np.eye(4)]
    nodes = np.vstack([axes, np.array(list(product((-.5, .5), repeat=4)))])
    cov = np.zeros((48, 48))
    for n in nodes:
        cov += 4*np.kron(np.kron(np.outer(n, n), np.eye(4)-np.outer(n, n)), np.eye(3))
    cov /= len(nodes)
    basis = np.eye(48).reshape((48, 4, 4, 3))
    def action(z):
        return (5*z-z.swapaxes(0, 1)-np.eye(4)[:, :, None]*z.trace())/6
    eq("BA51 极化", cov, np.array([action(z).ravel() for z in basis]))
    eq("BA51 谱", np.linalg.eigvalsh(cov), np.repeat([0., 2/3, 1.], [3, 27, 18]))
    kappa = 1/(64*pi**2)
    eq("BA50 指数", 1/(8*kappa), 8*pi**2)
    eq("BA50 轴二矩", 16*kappa, 1/(4*pi**2))
    eq("BA50 秩二矩", 8*kappa, 1/(8*pi**2))
    for _ in range(12):
        x, y, u, l = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        c, e, f = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        # 用单一 n,z 的 BA42 极化，不用已简化的反对称表达。
        def pole(v):
            z = np.eye(12).reshape((12, 4, 3))
            return np.array([small_pole(v, n, t) for n, t in product(np.eye(4), z)])
        def verify(name, d, expect):
            d = d.reshape(48, -1).T
            eq("BA52 只含反对称项", d@cov, d)
            eq(name, d@cov@d.T, expect)
        weights = rng.uniform(.01, 1., 3)
        weights /= np.linalg.norm(weights)
        v = sum(s*np.outer(a, b) for s, a, b in zip(weights, (x, y, u), (c, e, f)))
        d = np.einsum("i,aic->ac", l, pole(v))
        verify("BA52 轴方向", d, 8*(np.eye(3)-v.T@v))
        v = np.outer(x, c)
        d = np.einsum("ji,aic,kc->ajk", [y, u, l], pole(v), [e, f])
        verify("BA52 六维法向", d, 8*np.eye(6))
        a, b = np.outer(x, c), np.outer(y, e)
        U = minors(a+b, 2)
        # 全部四个三阶子式的协方差只有两个非零本征值。
        for angle in (0., .00001, .35, pi/4):
            v = np.cos(angle)*a+np.sin(angle)*b
            d = np.stack([cofactor_product(U, m)[:, 0] for m in pole(v)]).T
            eq("BA52 余子式反对称", d@cov, d)
            eq("BA52 二维法向", np.linalg.eigvalsh(d@cov@d.T), [0., 0., 8., 8.])
        # BA53 的径向 Jacobian 及矩阵平移单调性。
        M, Y = rng.normal(size=(2, 3, 2))
        J = Y.T@Y
        s = rng.uniform(.01, 1.)
        r, h = rng.uniform(.01, 2., 2)
        t = rng.normal()
        jac = np.array([[2*r, 0, 0], [t, r, 0], [0, 2*t, 2*h]])
        eq("BA53 体积元", np.linalg.det(jac), 4*r*r*h)
        J2 = J+s*s*np.eye(2)
        small = np.linalg.eigvalsh(M@J@M.T)
        large = np.linalg.eigvalsh(M@J2@M.T)
        check("BA53 奇异值单调", small <= large+2.e-12)
        eq("BA53 平移指数", (np.trace(J2)-np.trace(J))/(16*kappa), s*s/(8*kappa))
        # Jacobian 恒定时，中心情形还可对三维正定锥直接做一维积分。
        # 写 J 的两个特征值为 m 和 m+d，积分权重是 d exp(-(2m+d)/(16κ))。
        z, w = np.polynomial.laguerre.laggauss(22)
        eq("BA53 中心积分", np.dot(w, z)*np.sum(w)*exp(-s*s/(8*kappa)),
           exp(-8*pi*pi*s*s))


def weighted_matrix():
    F = Fraction
    r = F(3, 16)
    q = 1-2*r
    p = F(1, 1000)
    lam = -F(1, 20)
    alpha = F(7, 4)
    check("BA54 第二档", 4*r-1 == -F(1, 4) and F(29, 48)+2*r-1 == -F(1, 48))
    check("BA55 总量", q == F(5, 8))
    terms = [
        q-r*(alpha+2), -1+2*p+q, r*(2-alpha)+2*lam, -2*p, 4*p+2*lam,
        (2-alpha)*p-3*p, (2-alpha)*p+4*p+2*lam,
    ]
    check("BA58 各项幂次", [v <= -2*p for v in terms])
    check("BA58 外壳", terms[0] == -F(5, 64) and terms[2] == -F(17, 320))
    check("BA58 偏移误差", -2*p+p*(alpha+2)/4 < -p)
    check("BA58 增长路分部", -F(1, 2)+2*p/10+q/2 < 0)
    # BA56。C0=16，检验不带环截断的正格 Laplace 在若干不同半径处的归一值。
    z = np.r_[np.zeros((1, 4)), rng.integers(-150, 151, size=(1200, 4))]
    def h(x):
        return np.sqrt(256.0+(x*x).sum(axis=-1))
    def f(x):
        return h(x)**(-float(alpha))
    action = sum(2*f(z)-f(z+d)-f(z-d) for d in np.eye(4))
    ratio = action*h(z)**(float(alpha)+2)
    check("BA56 超调和", (ratio > .4) & (ratio < 7.1))
    # 有权能量精确式。在两种指标上分别作伴随搬运。
    W = rng.normal(size=(2, 81, 81, 3, 3))
    W[1] = W[0].transpose(1, 0, 3, 2)
    points = np.array(list(product((-1, 0, 1), repeat=4)))
    distance = points[:, None]-points[None]
    weight = f(distance)*rng.uniform(.4, 1.2, size=(81, 81))
    for w, g in zip(W, (weight, weight.T)):
        for _ in range(3):
            nxt = rng.permutation(81)
            adj = np.linalg.qr(rng.normal(size=(81, 3, 3)))[0]
            ww = np.einsum("iab,ijbc->ijac", adj, w[nxt])
            dw = ww-w
            gdw = ww*g[nxt, :, None, None]-w*g[:, :, None, None]
            lhs = np.sum(gdw*dw)
            rhs = .5*np.sum((g[nxt]+g)*np.sum(dw**2, axis=(2, 3)))
            rhs += .5*np.sum((2*g-g[nxt]-g[np.argsort(nxt)])*np.sum(w**2, axis=(2, 3)))
            eq("BA57 双指标能量", lhs, rhs)


def controls():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for colors in (1, 3):
        bound = (2*sqrt(v1*v3)/(v1+v3))**(2*colors)
        check("紧 U(1) 的磁亲和度", 0 < bound < .81)
    def theta(s):
        if s < 1:
            return theta(1/s)/sqrt(s)
        return 1.+2*sum(exp(-pi*s*j*j) for j in range(1, 14))
    def flux(x, y, z, j):
        g, rho = 1.25, .5
        out = 1.
        for w in (x, y, z):
            a = j*rho*w*w/(y*z)
            out *= (theta(a*g*g)*theta(a/(g*g)))**3
        return out
    for x in (96, 192):
        f = [flux(x, x, 1., j) for j in (1, 2, 3)]
        eq("Maxwell 方形通量", f[0]*f[2]/f[1]**2, 64/27, 2.e-11)
        eq("Maxwell 固定横向", flux(x, 2., 1., 1), flux(2*x, 2., 1., 1))
        for y in (x, 2.):
            a = 1/32
            e = 2*asinh(sin(pi*a/x))/a
            aux = 8*(y*sin(pi*a/x)/a)**2
            eq("Maxwell 物理能", y*e, 2*pi*y/x, 1.e-6)
            eq("Maxwell 辅助根", aux, 8*pi*pi*y*y/(x*x), 1.e-6)
    for scale in (1., 2., 32., 256.):
        def heat(j):
            return sum(n*exp(-(w/scale)*(scale*j)) for n, w in
                       ((2, 0.), (3, .55), (5, 1.25)))
        check("共形严格凸", heat(1)*heat(3) > heat(2)**2)
        eq("共形同放", heat(1), 2+3*exp(-.55)+5*exp(-1.25))
    # 整数化的 Ising 路。两端保持自由，七个点六根边。
    for pins in product((-1, 0, 1), repeat=7):
        a, b, c, d = 1, 0, 0, 1
        determinant = 1
        for j, h in enumerate(pins):
            m, n = 2**(1+h), 2**(1-h)
            a, b, c, d = a*m, b*n, c*m, d*n
            determinant *= m*n
            if j < 6:
                a, b, c, d = 3*a+b, a+3*b, 3*c+d, c+3*d
                determinant *= 8
        check("Ising 条件链", a*d-b*c == determinant > 0)


if __name__ == "__main__":
    lattice()
    conditional_ibp()
    symbols()
    integrated()
    radial()
    fields()
    rank()
    log_response()
    joint_log_response()
    weighted_matrix()
    controls()
    print("BA", sum(counts.values()), dict(sorted(counts.items())))
