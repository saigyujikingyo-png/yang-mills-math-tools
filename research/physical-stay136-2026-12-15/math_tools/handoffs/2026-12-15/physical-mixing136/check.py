"""MX1–51 的有限核对。仅 NumPy 和标准库。无外部数据，无文件写入。"""

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

from fractions import Fraction as Q
from itertools import product
from math import exp, log, pi, sqrt, tanh
import numpy as np

RNG = np.random.default_rng(136_1216)
TOL = 3.0e-11
COUNT = 0
WORST = 0.0


def test(condition, label):
    global COUNT
    COUNT += 1
    if not bool(condition):
        raise AssertionError(label)


def cmp(x, y, label, *, upper=False, floor=1.0):
    global COUNT, WORST
    x, y = np.broadcast_arrays(np.asarray(x), np.asarray(y))
    delta = x - y
    scale = np.maximum(floor, np.maximum(np.abs(x), np.abs(y)))
    err = np.maximum(delta, 0) if upper else np.abs(delta)
    peak = float(np.max(err / scale))
    COUNT += delta.size
    if not np.isfinite(peak) or peak > TOL:
        raise AssertionError((label, peak, x, y))
    WORST = max(WORST, peak)


def upper(x, y, label):
    cmp(x, y, label, upper=True)


def projective_family(pairs):
    """计数测度。一个不动点的奇行恰为零，另有 pairs 对交换点。"""
    n = 2 * pairs + 1
    flip = np.arange(n)
    flip[:n-1] ^= 1
    ident = np.eye(n)
    shift = ident[flip]
    conductance = RNG.uniform(0.01, 1.5, (n, n)) / n
    conductance = (conductance + conductance.T) / 2
    h = np.diag(conductance.sum(1) + RNG.uniform(0.0, 1.2, n)) - conductance
    h = (h + shift @ h @ shift) / 2
    e, a = np.linalg.eigh(h)
    odd = (ident[0:n-1:2] - ident[1:n-1:2]).T / sqrt(2.0)
    eo, rotation = np.linalg.eigh(odd.T @ h @ odd)
    psi = odd @ rotation
    eo -= e[0]
    e -= e[0]

    def heat(t):
        if t == 0:
            return ident.copy()
        return (a * np.exp(-t * e)) @ a.T

    def odd_heat(t):
        return (psi * np.exp(-t * eo)) @ psi.T

    return flip, shift, psi, eo, heat, odd_heat


def norm(a):
    return np.linalg.norm(a, axis=-1)


def transfer_checks(pairs, length):
    flip, shift, psi, eo, heat, odd_heat = projective_family(pairs)
    ell = 64
    s = length / 2
    step = length / ell
    d = ell // 8
    n = len(shift)
    tmat = heat(step)
    test(np.min(tmat) > 0, "严格正的一步")
    k = np.trace(heat(length))
    us = np.sqrt(np.diag(odd_heat(s)))
    roots = np.exp(-s * eo / 2)
    v = psi * roots / np.where(us > 0, us, 1.0)[:, None]
    cmp(v[flip], -v, "MX3 变号")
    cmp(v[-1], 0.0, "MX3 零行")
    cmp(norm(v)[:-1], 1, "MX3 单位行")
    a = heat(s) / sqrt(k)
    cmp(1 / np.linalg.norm(a, 2)**2, k, "MX2 对径归一")
    cmp(1 - (a * a[flip]).sum(), 2 * np.trace(odd_heat(length)) / k, "MX2 亲和度")
    rj = {}
    n2 = {}
    for j in range(d, 2*d + 1):
        b = j * step
        t = heat(b)
        do = odd_heat(b)
        be = t - do
        ub = np.sqrt(np.diag(do))

        def with_f(left, right):
            return np.einsum("xi,ia,iy->xya", left, v, right)

        bridge = with_f(t, t)
        cmp(bridge, with_f(do, be) + with_f(be, do), "MX4 奇偶分解")
        upper(norm(bridge), np.outer(ub, t @ ub) + np.outer(t @ ub, ub), "MX4 逐点")
        rj[j] = bridge / heat(2*b)[:, :, None]
        rho = heat(2*b) * heat(length - 2*b) / k
        cmp(rho.sum(), 1, "MX4 真两端律")
        upper(norm(rj[j]), 1, "MX4 条件平均收缩")
        upper(k * (rho * norm(rj[j])).sum(), 2 * np.trace(do), "MX4 一范")
        n2[j] = (rho * norm(rj[j])**2).sum()

    def compress(t):
        return psi.T @ (heat(t) * (v @ v.T)) @ psi

    g = rj[2*d]
    joint = heat(s)**2 / k
    sigma = np.einsum("xy,xya,xyb->ab", joint, g, g)
    cmp(sigma, v.T @ joint @ v, "MX5 反射")
    cmp(sigma, 2 * v.T @ (odd_heat(s) * heat(s)) @ v / k, "MX5 消项")
    upper(2 * np.trace(odd_heat(length))**2 / np.trace(odd_heat(s)), k * np.trace(sigma), "MX6")
    cmp(sigma, 2 / k * np.outer(roots, roots) * compress(s), "MX7")
    upper(np.linalg.eigvalsh(sigma), 2/k, "MX7 方向")
    cmp(np.sum((g.reshape(-1, pairs) @ g.reshape(-1, pairs).T)**2
               * np.outer(joint.ravel(), joint.ravel())), np.trace(sigma @ sigma), "MX7 独立")
    for m in range(1, pairs+1):
        lam = np.linalg.eigvalsh(compress(s)[:m, :m])
        deficit = m - np.trace(compress(step)[:m, :m])
        wmin = roots[m-1]**2
        upper((1 - lam**(2/ell)).sum(), deficit, "MX8 Jensen")
        upper(wmin * deficit, 2 * np.trace(odd_heat(s) - odd_heat(s+step)), "MX8 亏量")
        for cutoff in (0.5, 1, 3, 10, 30):
            bad = np.count_nonzero(np.linalg.eigvalsh(sigma[:m, :m]) < 2*wmin*exp(-cutoff)/k)
            upper(bad, 4 * s * (eo @ roots**2) / (cutoff * wmin), "MX9")

    # j<k 的两对端点取向为 -k,-j,j,k
    for j in range(d, 2*d + 1):
        for l in range(j, 2*d + 1):
            short = heat((l-j)*step)
            law = np.einsum("wi,ix,xy,yw->wixy", short, heat(2*j*step),
                            short, heat((ell-2*l)*step)) / k
            cmp(law.sum(), 1, "四片归一")
            cross = np.einsum("wixy,ixa,wyb->ab", law, rj[j], rj[l])
            cmp(np.trace(cross), n2[l], "MX14 塔律")
            if l == 2*d:
                cmp(cross, sigma, "MX14 全矩阵")
    upper(sum(n2[j] - n2[j+1] for j in range(d+1, 2*d, 2)), n2[d], "MX15 半宽")

    g0 = np.sqrt(np.diag(heat(length)) / k)
    b0 = length / 16
    m0 = ell // 32
    u = np.sqrt(np.diag(odd_heat(b0)))
    scale = np.linalg.norm(u)
    u /= scale
    gv = np.sqrt(np.diag(heat(b0/4)) / np.trace(heat(b0/4)))
    upper(g0 @ u, np.linalg.norm(np.abs(odd_heat(b0/4)) @ g0)
          * sqrt(np.trace(odd_heat(b0/2))) / scale, "MX11")
    upper(np.linalg.norm(g0-gv)**2, 2*(1-sqrt(k/np.trace(heat(b0/4)))), "MX11 对角")
    upper(np.trace(heat(length+step))/k, g0 @ tmat @ g0, "MX11 迹")
    avg = sum(heat(j*step) @ g0 for j in range(ell)) / ell
    env = sum(heat(j*step) @ u for j in range(ell+m0)) / m0
    vals = np.unique(np.round(env / avg, 8))
    for frac in (0.2, 0.6):
        cut = float(np.quantile(vals, frac))
        inside = (env > cut*avg).astype(float)
        upper((inside * g0**2).sum(), 2*np.linalg.norm(g0-avg)**2 + 2*avg@env/cut, "MX10")
        st = inside[:, None] * tmat
        killed = [np.diag(inside)]
        for j in range(ell):
            killed.append(st @ killed[-1])
        for j in (0, 1, 3, d, 2*d, ell):
            loss = heat(j*step) - killed[j]
            telescoping = sum(np.linalg.matrix_power(st, i) @ np.diag(1-inside) @ heat((j-i)*step)
                              for i in range(j+1))
            cmp(loss, telescoping, "MX13 首达")
            for q in (d, d+3, 2*d):
                b = q*step
                ub = np.sqrt(np.diag(odd_heat(b)))
                w = heat(b) @ ub
                upper(heat(j*step) @ ub, scale * env, "MX12 整段支配")
                bound = cut*scale*(w @ avg + (j+1)*np.linalg.norm(w)*np.linalg.norm(tmat @ avg - avg))
                upper(w @ loss @ ub, bound, "MX13 配对")
        for j in range(d, 2*d+1):
            l1, l2 = heat(2*j*step), heat((ell-2*j)*step)
            a1, a2 = killed[2*j], killed[ell-2*j]
            factor = norm(rj[j])
            upper((factor * (l1*l2-a1*a2)).sum(),
                  (factor * ((l2-a2)*l1 + (l1-a1)*l2)).sum(), "MX10 两弧")
            upper(np.sum(((l1-a1)*factor)**2), np.sum((l1-a1)*factor*l1), "MX10 分母")
    filtered_checks(flip, shift, heat, length / 4)


def filtered_checks(flip, shift, heat, r):
    """j=k=1, n=3。两种投影和真实平移缝分别求和。"""
    eye = np.eye(len(shift))
    alpha = np.trace(heat(r)) / np.trace(heat(2*r))
    x = alpha * heat(r)
    x6 = np.linalg.matrix_power(x, 6)
    coeff = np.array([1, 6, 15, 20, 15, 6, 1], dtype=float)
    powers = [alpha**l * heat(l*r) for l in range(6, 13)]
    bfull = sum(c * p for c, p in zip(coeff, powers))
    draw = x6 @ np.linalg.matrix_power(eye-x, 6)
    dalt = sum((-1)**i * c * p for i, (c, p) in enumerate(zip(coeff, powers)))
    cmp(draw, dalt, "MX30 多项式")
    cmp(bfull, x6 @ np.linalg.matrix_power(eye+x, 6), "MX30 正包络")
    # 用归一前的共同尺度，避免将很小的阈值直接当零
    y = x @ np.linalg.matrix_power(eye-x, 4)
    for projection in (eye, (eye+shift)/2):
        d = projection @ draw
        b = projection @ bfull
        dd = d @ d
        aa = np.abs(d)
        j = aa @ aa
        w = b @ b
        trd4 = np.trace(dd @ dd)
        trn4 = np.trace(j @ j)
        trb4 = np.trace(w @ w)
        normb = np.linalg.norm(b, 2)
        limit = normb**2 * np.trace(dd)
        test(trd4 > 0, "MX30 非空窗")
        upper(aa, b, "MX30 包络")
        test(np.trace(projection @ y) > 0, "MX31 四阶和")
        upper(j, w, "MX32 支配")
        upper(trd4 / trn4, 1, "MX32 有号质量")
        upper(trn4 / limit, 1, "MX32 无号质量")
        delta = (trd4 / (4*limit))**2
        f = ((j / w)**2 > delta).astype(float)
        f0 = (j / w)**2
        test(delta > 0, "MX32 正阈值")

        def loop(a, c, e, g):
            return np.einsum("ij,jk,kl,li->ijkl", a, c, e, g)

        mass = loop(b, b, b, b)
        signed = loop(d, d, d, d)
        marked = f[:, None, :, None] * f[None, :, None, :]
        cmp(signed.sum() / trd4, 1, "MX32 有号四圈")
        cmp(np.abs(signed).sum(axis=(1, 3)) / trn4, j**2 / trn4, "MX32 对径")
        cmp((mass.sum(axis=(1, 3)) * f0).sum() / trn4, 1, "MX32 归一")
        upper(0.5, np.sum(marked * np.abs(signed)) / trd4, "MX32 交")
        upper(0.5, np.sum(marked * mass) / trd4, "MX32 真交")
        upper((f*w**2).sum() * delta / trn4, 1, "MX32 上端")
        # 真正的子图应在各步插入同一乘法投影
        inside = np.ones(len(shift))
        inside[0:2] = 0
        s = np.diag(inside)
        unit = s @ heat(r/4) @ s
        bhall = sum(c * alpha**l * np.linalg.matrix_power(unit, 4*l) for l, c in enumerate(coeff, 6))
        bh = projection @ bhall
        wh = bh @ bh
        upper(wh, w, "MX33 保留")
        upper(sqrt(delta)*(f * (w**2-wh**2)).sum(), 2*(j*(w-wh)).sum(), "MX33 漏量")
        u1 = np.sqrt(np.maximum(np.diag(d), 0))
        upper(j / np.linalg.norm(d, 2), np.outer(u1, u1), "MX33 逐点")
        total_weight = 0.0
        for lengths in product(range(7), repeat=4):
            term = np.prod(coeff[list(lengths)])
            total_weight += term * np.trace(projection @ heat((sum(lengths)+24)*r)) * alpha**(sum(lengths)+24)
        cmp(total_weight / trb4, 1, "MX32 四长度混合")
        if not np.array_equal(projection, eye):
            cmp(f[flip], f, "MX32 独立半移")
            # 门槛很小时加测一份非平凡不变测试
            f2 = (np.abs(f0) > np.median(f0)).astype(float)
            f2 = np.maximum(f2, f2[flip])
            f2 = np.maximum(f2, f2[:, flip])
            upper(f2.sum(), f2.size - 1, "MX34 非平凡测试")
            for signal in (f, f2):
                both = signal[:, None, :, None] * signal[None, :, None, :]
                for raw, avg in ((bfull, b), (bhall, bh)):
                    twist = (loop(raw, raw, raw, raw) + loop(raw, raw, raw, raw @ shift)) / 2
                    cmp((twist * both).sum()/trb4, (loop(avg, avg, avg, avg)*both).sum()/trb4,
                        "MX33 合并平移缝")
                for cover in (eye, shift):
                    a, c = powers[0] @ powers[3], powers[2] @ powers[6]
                    a0, c0 = projection @ a, projection @ c
                    a1, c1 = a-a0, c-c0
                    whole = (signal * a * (c @ cover)).sum()
                    t0 = (signal * a0 * c0).sum()
                    t1 = (signal * a1 * (c1 @ cover)).sum()
                    cmp(whole, t0+t1, "MX34 混项")
                    upper(abs(t1), np.linalg.norm(a1)*np.linalg.norm(c1), "MX34 余项")


def ring_heatbath():
    """枚举 16 个周期自旋。热核特征根 1,r。"""
    size = 16
    r = 0.82
    words = np.arange(1 << size)
    spins = 2*((words[None, :] >> np.arange(size)[:, None]) & 1).astype(np.int8) - 1
    weights = np.prod(1.0 + r*spins*np.roll(spins, 1, axis=0), axis=0)
    rho = weights / weights.sum()

    def dot(a, b):
        return rho @ (a*b)

    def predictor(j):
        return (spins[j] + spins[-j]) * (r**j / (1+r**(2*j)))

    def given(f, axes):
        code = np.zeros_like(words)
        for i in axes:
            code = 2*code + (spins[i]+1)//2
        val = np.bincount(code, rho*f) / np.bincount(code, rho)
        return val[code]

    def exterior(j):
        return list(range(j, size-j+1))

    def project(f, i):
        flipped = words ^ (1 << i)
        return (rho*f + (rho*f)[flipped]) / (rho + rho[flipped])

    def energy(f, axes=range(size)):
        total = 0
        for i in axes:
            delta = f - project(f, i)
            total += dot(delta, delta)
        return total

    for j in range(1, 6):
        cmp(given(spins[0].astype(float), exterior(j)), predictor(j), "MX14 真条件")
    d = 1
    odd = np.array([1, 3, 5, -1, -3, -5]) % size
    half = [2, 4]
    z = (predictor(2)+predictor(4))/2
    f = predictor(4)
    cmp(dot(z, f), dot(f, f), "MX14 保二矩")
    gap = z-given(z, odd)
    loss = dot(gap, gap)
    each = [predictor(j)-given(predictor(j), odd) for j in half]
    cmp(loss, sum(dot(x, x) for x in each)/4, "MX15 条件独立")
    bound = dot(predictor(d), predictor(d))/4
    upper(loss, bound, "MX15 望远镜")
    # L_O 更新所有 O 以外的边，L_E 更新 O 上的边。其核包含所需冻结子空间
    free = sorted(set(range(size))-set(odd))
    b = 4.0
    y = z.copy()
    for _ in range(160):
        new = (b*z + sum(project(y, i) for i in free))/(b+len(free))
        resid = np.max(np.abs(new-y))
        y = new
        if resid < 2.0e-14:
            break
    cmp(y+sum(y-project(y, i) for i in free)/b, z, "MX16 预解式")
    upper(dot(y-z, y-z), loss, "MX16 误差")
    ey = energy(y)
    upper(energy(y, odd), energy(y, free), "MX16 交叉项")
    upper(ey, b*loss/2, "MX16 总能量")
    upper(rho @ np.abs(y), rho @ np.abs(z), "MX16 一范")
    cmp(y[::-1], -y, "MX17 交织")
    theta = 0.22
    v = np.sign(y)*np.maximum(np.abs(y)-theta, 0)
    support = np.abs(y) > theta
    upper(dot(v-y, v-y), theta * (rho @ np.abs(y)), "MX17 截断")
    ev = energy(v)
    upper(ev, ey, "MX17 费用")
    test(dot(f, v) > dot(f, f)/2, "MX18 配对")

    def killed(a):
        return support * sum(project(a, i) for i in range(size))/size

    v0 = v.copy()
    alive = support.astype(float)
    vv = dot(v, v)
    for steps in range(1, 8):
        v0 = killed(v0)
        alive = killed(alive)
        upper(dot(v, v0), rho @ alive, "MX19 杀死")
        upper(vv*(1-ev/(size*vv))**steps, dot(v, v0), "MX19 离散 Jensen")

    for order in (list(range(size)), list(RNG.permutation(size))):
        yf = y.copy()
        ff = f.copy()
        for index in order:
            yf = project(yf, index)
            ff = project(ff, index)
        deficit = dot(y, y)-dot(yf, yf)
        upper(deficit, 4*ey, "MX21 任意扫描")
        upper(abs(dot(y, f-ff)), sqrt(ey * dot(f, f)), "MX22")
        fb = ff.copy()
        for index in reversed(order):
            fb = project(fb, index)
        cmp(dot(f, fb), dot(ff, ff), "MX21 往返")
        test(dot(f, fb)>0, "MX21 非零配对")
    return loss, ey


def change_law():
    """两份四点 Ising 圆，精确枚举两张对径片最后复制的联合路径。"""
    n = 4
    space = list(product((-1, 1), repeat=n))

    def weight(s):
        out = 1
        for i in range(n):
            out *= 2+s[i]*s[i-1]
        return out

    def replace(s, i, x):
        return s[:i]+(x,)+s[i+1:]

    def choice(s, i):
        v = {x: weight(replace(s, i, x)) for x in (-1,1)}
        return {x: Q(a, sum(v.values())) for x, a in v.items()}

    rho = {s: Q(weight(s), sum(map(weight, space))) for s in space}
    kernels = {(s, i): choice(s, i) for s in space for i in range(n)}
    order = (0, 2, 1, 3)
    qend = {(a, d): Q(0) for a, d in product(space, repeat=2)}
    pend = dict.fromkeys(space, Q(0))
    count = 0
    for a, b in product(space, repeat=2):
        paths = [(a, b, Q(1), Q(1), Q(1), Q(1))]
        for i in order:
            new = []
            for c, d, prob, alt, lr, renyi in paths:
                first = kernels[c, i]
                other = kernels[d, i]
                if i in (1, 3):
                    factor = sum(first[x]**2/other[x] for x in first)
                    for x in first:
                        new.append((replace(c, i, x), replace(d, i, x),
                                    prob*first[x], alt*other[x], lr*first[x]/other[x], renyi*factor))
                else:
                    for x, y in product(first, other):
                        w = first[x]*other[y]
                        new.append((replace(c, i, x), replace(d, i, y),
                                    prob*w, alt*w, lr, renyi))
            paths = new
        mgf = Q(0)
        for c, d, prob, alt, lr, renyi in paths:
            count += 1
            test(c[1::2] == d[1::2], "共同末片")
            test(prob == alt*lr, "MX24 路径密度比")
            mgf += prob*lr/renyi
            qend[a, d] += rho[b]*alt
            pend[c] += rho[a]*rho[b]*prob
        test(mgf == 1, "MX25 给起点的精确指数矩")
    test(pend == rho, "实验律第一终点真实")
    for (a, d), p in qend.items():
        test(p == rho[d], "MX26 比较律第二终点独立")
    return count


def conj(x):
    return x * np.array([1, -1, -1, -1])


def mult(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return np.array([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e])


def wilson_staples():
    """四维周期 Wilson 原边。六条三边旁路与全作用差直接比较。"""
    dim = 4
    width = 4
    axes = np.eye(dim, dtype=int)
    links = RNG.normal(size=(width,)*dim+(dim,4))
    links /= norm(links)[..., None]

    def edge(x, direction):
        return links[tuple(x % width)+(direction,)]

    def square(x, u, v):
        a = mult(edge(x, u), edge(x+axes[u], v))
        b = mult(edge(x, v), edge(x+axes[v], u))
        return a @ b

    def staple(x, u, v, sign):
        if sign > 0:
            return mult(mult(edge(x, v), edge(x+axes[v], u)), conj(edge(x+axes[u], v)))
        y = x - axes[v]
        return mult(mult(conj(edge(y, v)), edge(y, u)), edge(y+axes[u], v))

    def action():
        total = 0.0
        for x0 in product(range(width), repeat=dim):
            x = np.array(x0)
            for u in range(dim):
                for v in range(u):
                    total += square(x, u, v)
        return total

    base = action()
    for x0 in product(range(width), repeat=dim):
        x = np.array(x0)
        for u in range(dim):
            area = 0.0
            force = np.zeros(4)
            for v in range(dim):
                if v == u:
                    continue
                for sign in (-1, 1):
                    plaquette = square(x if sign > 0 else x-axes[v], u, v)
                    s = staple(x, u, v, sign)
                    cmp(norm(s), 1, "SU2 单位旁路")
                    cmp(edge(x, u) @ s, plaquette, "SU2 旁路方向")
                    force += s
                    area += plaquette
            cmp(edge(x, u) @ force, area, "SU2 六钉")
            if u == 2 and x0 in ((1, 2, 3, 0), (0, 0, 0, 0)):
                old = edge(x, u).copy()
                fresh = RNG.normal(size=4)
                fresh /= norm(fresh)
                edge(x, u)[:] = fresh
                cmp(action()-base, (fresh-old) @ force, "SU2 全作用差")
                edge(x, u)[:] = old

    # 两片生成树配齐。每次新顶点择规，已配边保持完全一致
    sites = list(product(range(width), repeat=3))
    edges = [(x, u) for x in sites for u in range(3)]
    other = RNG.normal(size=links.shape)
    other /= norm(other)[...,None]
    for t in (0, 2):
        root = (0, 0, 0)
        h = {root: np.array([1., 0., 0., 0.])}
        tree = set()
        for x in sites[1:]:
            u = next(i for i, v in enumerate(x) if v)
            parent = tuple(np.array(x)-axes[u, :3])
            test(parent in h, "生成树顺序")
            tree.add((parent, u))
            index = parent+(t,u)
            h[x] = mult(mult(conj(links[index]), h[parent]), other[index])
            cmp(mult(mult(h[parent], other[index]), conj(h[x])), links[index], "MX29a 免费配齐")
        test(len(tree) == len(sites)-1, "树边数")
        test(len(edges)-len(tree) == 2*len(sites)+1, "收费边数")


def quaternion_orbits():
    """用 Q8 子群精确核对轨道平均、反向新边和 Rényi 上端。"""
    group = np.vstack([np.eye(4, dtype=int), -np.eye(4, dtype=int)])
    idx = {tuple(v): i for i, v in enumerate(group)}
    actions = []
    for left, right in ((range(8), False), (range(8), True), ((0, 1, 4, 5), True), ((0, 4), True)):
        maps = []
        for i in left:
            g = group[i]
            row = [mult(g, x) for x in group]
            if right:
                row = [mult(x, conj(g)) for x in row]
            maps.append(tuple(idx[tuple(item)] for item in row))
        actions.append(maps)
    # 平坦中心提供整体变号时，轨道包含原轨道及其负
    actions.append(actions[1] + [tuple((i+4) % 8 for i in row) for row in actions[1]])

    def rational(weights):
        return [Q(w, sum(weights)) for w in weights]

    p = rational([1, 3, 4, 6, 2, 9, 7, 8])
    q = rational([5, 2, 1, 7, 6, 8, 3, 5])
    for maps in actions:
        m = len(maps)
        orbitp = [sum(p[a[i]] for a in maps)/m for i in range(8)]
        orbitq = [sum(q[a[i]] for a in maps)/m for i in range(8)]
        marginal = [Q(0)]*8
        alt = [Q(0)]*8
        renyi = sum(a*a/b for a,b in zip(orbitp, orbitq))
        for a in maps:
            test(renyi <= sum(p[x]**2/q[y] for x, y in enumerate(a)), "MX29a 轨道 Jensen")
            for x, y in enumerate(a):
                # a 表示 R_h 的逆
                lp = p[x]*q[y]/orbitq[x]/m
                lq = p[x]*q[y]/orbitp[x]/m
                test(lp*orbitq[x] == lq*orbitp[x], "MX29a 似然")
                marginal[x] += lp
                alt[y] += lq
        test(p == marginal and q == alt, "MX29a 双边缘")
        test(sum(p[x]*orbitp[x]/orbitq[x] for x in range(8)) == renyi, "MX29a 指数矩")
        if maps is actions[0]:
            test(renyi == 1, "MX29a 传递时免费")
        elif maps is actions[3]:
            test(orbitp == p and orbitq == q, "MX29a 中心化子退化")


def phi_checks():
    """S^3 球面边缘用第二类 Gauss–Chebyshev 求积，并和级数独核。"""
    n = 160
    angle = np.arange(1, n+1)*pi/(n+1)
    node = np.cos(angle)
    weight = 2*np.sin(angle)**2/(n+1)

    def phi(r):
        return log(weight @ np.exp(r*node))

    for r in (0., 0.01, 0.1, 0.5, 2., 4., 7., 12., 40., 90., 160.):
        series = value = 1.0
        for j in range(1, 260):
            value *= (r*r/4)/(j*(j+1))
            series += value
        cmp(phi(r), log(series), "MX24 配分量")
        z = weight * np.exp(r*node-phi(r))
        mean = z @ node
        var = z @ ((node-mean)**2)
        trans = (1-z @ (node**2))/3
        cmp(mean, r*trans, "MX24 分部积分")
        upper(var, trans, "MX24 纵向根")
        upper(trans, min(0.25, 1.0/r if r else 1), "MX24 曲率")
    for _ in range(80):
        f, g = RNG.normal(size=(2,4))*RNG.uniform(0.1,10)
        d = f-g
        slope = np.clip(-(f @ d)/(d @ d), -1, 1)
        minimum = norm(f+slope*d)
        cap = (d @ d)*min(0.25, 1/minimum)/2
        for xi in (0.01, 0.2, 0.5, 1.):
            c = (phi(norm(f+xi*d))-(1+xi)*phi(norm(f))+xi*phi(norm(g)))/(xi*(1+xi))
            upper(0, c, "MX24 非负")
            upper(c, cap, "MX24 延长段")
            simple = max(norm(f)-norm(d), 0)
            upper(cap, (d @ d)*min(0.25, 1/simple if simple else 1)/2, "MX29b 半径")
    test(18*sqrt(1-exp(-0.1**2/4)) < 1 < 18*sqrt(1-exp(-0.2**2/4)), "小裸系数上端")


def same_circle_checks():
    """MX36–41。j=2,k=1,n=3。相对两弧和对径两片有不同的迹公式。"""
    for count in (2, 4, 5):
        flip, shift, psi, eo, heat, _ = projective_family(count)
        eye = np.eye(len(shift))
        r = 0.32
        alpha = np.trace(heat(r))/np.trace(heat(2*r))
        x = alpha*heat(r)
        l0, l1 = 12, 18
        const = (1, 6, 15, 20, 15, 6, 1)
        ls = list(range(l0, l1+1))
        bcoef = dict(zip(ls, const))
        times = list(range(6, 37))

        def true(t):
            return alpha**t * heat(r*t)

        def tr(a):
            return np.trace(a)

        def loop(a, b, c, d):
            return np.einsum("ij,jk,kl,li->ijkl", a, b, c, d)

        def hs(a):
            return np.linalg.norm(a)

        def spectral_root(a):
            vals, vecs = np.linalg.eigh((a+a.T)/2)
            upper(-vals, 0, "MX36 真实正算子")
            return (vecs * np.sqrt(np.maximum(vals, 0))) @ vecs.T

        all_kernels = {l: true(l) for l in times}
        a = sum(bcoef[l]*all_kernels[l] for l in ls)
        root = spectral_root(a)
        inside = np.ones(len(shift))
        inside[0:2] = 0
        if count >= 4:
            inside[-1] = 0
        proj = np.diag(inside)
        elementary = proj @ heat(r/2) @ proj
        kept = {l: alpha**l * np.linalg.matrix_power(elementary, 2*l) for l in times}
        raw_d = true(l0) @ np.linalg.matrix_power(eye-x, 6)

        for p in ((eye+shift)/2, eye):
            rest = eye-p
            b = p @ a
            d = p @ raw_d
            n = np.abs(d)
            test(tr(d @ d)>0, "MX36 非空窗")
            bnorm = np.linalg.norm(b, 2)
            nnorm = np.linalg.norm(n, 2)
            d4 = tr(d @ d @ d @ d)
            n4 = tr(n @ n @ n @ n)
            tau = d4/(4*bnorm*nnorm*tr(d @ d))
            ratio = n/b
            # 门槛取整消除重复端点的最后一位浮点差
            thresholds = [tau, np.quantile(np.unique(np.round(ratio, 14)), 0.4)]
            for i, threshold in enumerate(thresholds):
                f = (ratio > threshold).astype(float)
                if not np.array_equal(p, eye):
                    f = np.maximum(f, f[flip])
                    f = np.maximum(f, f[:, flip])
                f = np.maximum(f, f.T)
                if i == 1:
                    test(0 < f.sum() < f.size, "MX36 非平凡读数")
                j = f*a
                cmp(p @ j, f*b, "MX36 一端投影")
                cmp(j @ p, f*b, "MX36 另一端投影")
                signal = f[:, :, None, None]*f[None, None, :, :]
                joint = np.sum(signal*loop(a, a, a, a))
                cmp(joint, tr(j @ a @ j @ a), "MX36 相对两弧")
                cmp(joint, hs(root @ j @ root)**2, "MX36 反射平方范数")
                part = tr((f*b) @ b @ (f*b) @ b)
                upper(part, joint, "MX36 投影外不抵消")
                left = np.sum(signal*loop(n, n, n, n))
                upper(left/part, 1, "MX36 包络")
                if i == 0:
                    upper(0.5, left/d4, "MX36 有号下端")
                    upper((n4-left)/d4, 2*tau*tr(b @ n @ n @ n)/d4, "MX36 一弧扣除")
                a3 = a @ a @ a
                cmp(np.sum(j*a3), np.sum(f*b*(p @ a3))+np.sum(f*(rest @ a)*(rest @ a3)),
                    "MX36 无混项")
                upper(hs(f*b)*threshold, hs(n), "MX36 逐点截断")
                fixed = 0.0
                majorant = sum(bcoef[l]*alpha**(l-(2*l0-l1)) for l in ls)
                count_weighted = 0
                for l in ls:
                    c = 2*l0-l
                    edge = true(l)
                    connect = true(c)
                    complement = true(4*l0-l)
                    test(c>=6, "MX41 所有弧均离零")
                    jl = f*edge
                    pair = tr(jl @ connect @ jl @ connect)
                    expect = np.sum(signal*loop(edge, connect, edge, connect))
                    cmp(pair, expect, "MX41 固定周长")
                    cmp(tr(edge @ connect @ edge @ connect), tr(true(4*l0)), "MX41 同一周长迹")
                    upper(-np.linalg.eigvalsh(majorant*connect-a), 0, "MX41 谱序")
                    upper(hs(root @ jl @ root), majorant*sqrt(max(pair, 0)), "MX41 矩阵元加权")
                    fixed += bcoef[l]*majorant*sqrt(max(pair, 0))
                    count_weighted += pair
                    marginal = np.sum(f*edge*complement)
                    upper(pair, marginal, "MX41 交的上端")
                    hk, hcomp = kept[l], kept[4*l0-l]
                    leaked = marginal-np.sum(f*hk*hcomp)
                    projected = np.sum(f*(p @ edge)*(p @ complement)-f*(p @ hk)*(p @ hcomp))
                    nonzero = np.sum(f*(rest @ edge)*(rest @ complement)-f*(rest @ hk)*(rest @ hcomp))
                    cmp(leaked, projected+nonzero, "MX37 两块")
                    upper(abs(nonzero), hs(rest @ (edge-hk))*hs(rest @ complement)
                          + hs(rest @ hk)*hs(rest @ (complement-hcomp)), "MX37 非平凡漏量")
                    term = f*(p @ (edge-hk))
                    upper(hs(term)**2, np.sum(f*(p @ edge)*(p @ (edge-hk))), "MX37 逐点")
                upper(sqrt(joint), fixed, "MX41 同一圈菜单")
                test(count_weighted>0, "MX41 正下端")
            for t in times:
                d0 = rest @ true(t)
                dt = rest @ kept[t]
                scalar = tr(d0 @ (true(t)-kept[t]))
                upper(tr(dt @ dt), tr(d0 @ d0), "MX38 压缩")
                upper(0, scalar, "MX38 混迹")
                upper(hs(d0-dt)**2, 2*scalar, "MX38 非平凡核的差")
                bound = np.sqrt(np.maximum(np.diag(d0),0))
                upper(scalar, bound @ (true(t)-kept[t]) @ bound, "MX38 配对")
    for logh in (100, 1000, 10000, 100000):
        logl = logh/10000
        xi = 1/100
        upper(0.97*logh, (logh-3*logl-logl/xi)/(1+xi), "MX40 指数门槛的斜率")


def examples():
    # 对向量碰撞模型直接组装归一半群和桥
    for h, k in ((16, 2), (64, 5), (128, 10)):
        nu = h**-3
        eye = np.eye(h)
        flip = np.arange(h)
        flip[:2*k] ^= 1
        odd = (eye-eye[flip])/2
        uniform = np.ones((h, h))/h
        length = 1.0
        b = length/4

        def kernel(t):
            return uniform + exp(-nu*t)*(eye-uniform-(1-exp(-t))*odd)

        t = kernel(b)
        a = kernel(2*b)
        cmp(t @ t, a, "双点例半群")
        test(np.min(a)>0, "双点例严格正")
        total = np.trace(kernel(length))
        cmp(total, 1+(h-k-1)*exp(-nu*length)+k*exp(-(1+nu)*length), "双点例迹")
        v = (eye[0:2*k:2]-eye[1:2*k:2]).T
        g = np.einsum("xi,ia,iy->xya", t, v, t)/a[:, :, None]
        same = np.trace((a[:2*k,:2*k])**2)/total
        rho = a**2/total
        high = norm(g)>0.5
        upper(same, rho[high].sum(), "双点例高预测")
        upper(rho[high].sum(), same + h**-7, "双点例整圆概率")
        for j in range(k):
            amp = g[2*j, 2*j, j]
            test(amp**2 > 0.5, "双点例同号")
            cmp(g[2*j, 2*j+1], 0, "双点例反号")
        active = g[np.arange(2*k), np.arange(2*k)]
        weights = rho.diagonal()[:2*k]
        cmp(np.sum(np.outer(weights, weights)*(active @ active.T>0.5)), same**2/(2*k),
            "双点例方向碰撞")

    # 非对称两类切换的原始生成元，与块谱相互独立地计算
    for n in (3, 12, 38):
        tau = log(n)**(4/3)
        back = n**-0.5
        generator = np.zeros((4*n,4*n))
        for group, i, sign in product(range(2), range(n), range(2)):
            row = group*2*n+2*i+sign
            generator[row, row] += tau+(1 if group == 0 else back)
            if group == 0:
                generator[row, sign:2*n:2] -= tau/n
            else:
                generator[row, 2*n+2*i:2*n+2*i+2] -= tau/2
            other = (1-group)*2*n+2*i
            generator[row, other:other+2] -= (1 if group == 0 else back)/2
        weight = np.sqrt(np.repeat([back,1.0],2*n))
        sym = (weight[:,None] * generator)/weight[None,:]
        cmp(sym, sym.T, "两类例可逆")
        lam, q = np.linalg.eigh(sym)
        d = 1+tau-back
        diff = 2*back/(sqrt(d*d+4*back)+d)
        low = back-diff
        expect = [0, 1+back, 1] + [back+tau]*n
        expect += [low, 1+tau+diff, 1+tau]*(n-1)
        cmp(lam, np.sort(expect), "两类例块谱")
        t = (q * np.exp(-lam)) @ q.T
        ratio = diff/sqrt(back)
        lower = (1-1/n)*exp(-low)*ratio**2/(2*(1+ratio**2))
        upper(lower, t.diagonal()[:2*n], "两类例低根的对角")
        test(np.min(t)>0, "两类例严格正")
    proxy = []
    for logn in (20,40,80,160):
        tau = logn**(4/3)
        proxy.append(tau**2 * exp(-logn/2))
    test(all(x>y for x,y in zip(proxy, proxy[1:])) and proxy[-1]<1e-24, "两类例单片损失")


def controls():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    one = 2*sqrt(v1*v3)/(v1+v3)
    test(0 < one**6 < one**2 < 1, "真紧圆判据")

    def theta(s):
        if s < 1:
            return theta(1/s)/sqrt(s)
        return 1 + 2*sum(exp(-pi*s*j*j) for j in range(1,16))

    grid = np.arange(-15,16)
    gx, gy, gz = np.meshgrid(grid,grid,grid,indexing="ij")

    def log_osc(freq):
        freq = freq[freq>0]
        return -6*np.log1p(-np.exp(-2*pi*freq)).sum()

    def log_flux(a):
        g = 1.1
        return 3*(log(theta(a*g*g)) + log(theta(a/g/g)))

    def lnk(x,y,z,t):
        modes = t*np.sqrt((gx/x)**2+(gy/y)**2+(gz/z)**2)
        return log_osc(modes) + sum(log_flux(t*a*a/(x*y*z)) for a in (x,y,z))

    for rho in (0.65, 1.0, 1.6):
        x = 100.0
        y, z = 1.3, 1.0
        ksq = lnk(x,x,z,rho*x)
        klong = lnk(x,y,z,rho*x)
        cmp(ksq, 3*log(x/(rho*z)) + log_osc(rho*np.hypot(gx[:,:,0],gy[:,:,0])), "Maxwell 方盒")
        cmp(klong, log_osc(rho*np.abs(grid)) + log_flux(rho*y/z)+log_flux(rho*z/y), "Maxwell 固定横长")
        cmp(lnk(x,y,z,rho*x), lnk(2*x,2*y,2*z,2*rho*x), "Maxwell 同比")
    logks = [lnk(100.,100.,1.,t*100.) for t in (0.7,1.4,2.1)]
    test(logks[0]+logks[2]-2*logks[1] > log(64/27), "Maxwell 方盒凸差")
    k = [1+2*exp(-i)+exp(-2.5*i) for i in range(1,4)]
    test(1<k[0]**2/k[1]<10 and k[0]*k[2]>k[1]**2, "共形窗模型")
    # 固定 s 的有场链，非零端点协方差与整片时钟
    for beta in (0.13,0.22,0.4):
        pair = np.exp(beta*np.array([[1.,-1.],[-1.,1.]]))
        for _ in range(8):
            fields = RNG.uniform(-6*beta,6*beta,7)
            joint = np.diag(np.exp([fields[0],-fields[0]]))
            for val in fields[1:]:
                joint = (joint @ pair)*np.exp([val,-val])
            joint /= joint.sum()
            test(np.linalg.det(joint)>0, "固定短边端点协方差")
    test((1-exp(-4.0))**(2*30**2)<1e-13, "固定短边覆盖")


def quarter_and_walls():
    """四分之一平移的两条四点轨道，中心作用交换两条轨道。"""
    n = 8
    eye = np.eye(n)
    points = np.arange(n)
    v0 = points+1-4*(points % 4 == 3)
    z0 = points ^ 4
    vmat = eye[v0]
    zmat = eye[z0]
    half = vmat @ vmat
    odd = (eye-half)/2
    actions = [np.linalg.matrix_power(vmat,j) @ np.linalg.matrix_power(zmat,k)
               for j,k in product(range(4),range(2))]
    random = RNG.uniform(0.1,1.3,(n,n))/n
    random = (random+random.T)/2
    gen = np.diag(random.sum(1))-random
    gen = sum(a @ gen @ a.T for a in actions)/len(actions)
    e, vec = np.linalg.eigh(gen)
    ell = 64
    d = ell//8
    s = 4*d
    a0 = 0.08

    def heat(t):
        return eye if t==0 else (vec * np.exp(-e*t/ell)) @ vec.T

    def cal(t):
        return exp(a0*t/ell)*heat(t)

    k = np.trace(heat(ell))
    ktilde = np.trace(cal(ell))
    raw = odd @ heat(s/2)
    v = raw/norm(raw)[:,None]
    cmp(v[v0], v @ vmat, "MX46 四分之一移")
    cmp(v[z0], v @ zmat.T, "MX46 中心")
    for h in (vmat, vmat @ zmat):
        cmp(h @ h @ odd, -odd, "MX46 负恒等")
        cmp((h+h.T) @ odd, 0, "MX46 反对称")

    def mid(left, right):
        return np.einsum("wi,ia,iy->wya", heat(left), v, heat(right))

    def predict(j):
        return mid(j,j)/heat(2*j)[:,:,None]

    def second(j):
        return (heat(2*j)*heat(ell-2*j)*norm(predict(j))**2).sum()/k

    g = predict(2*d)
    values = [second(j) for j in range(d,2*d+1)]
    for a in (vmat, vmat @ zmat):
        cmp(norm(g @ a-g)**2, 2*norm(g)**2, "MX46 所有中心作用下的距离")
    z = e-a0
    rhs = np.exp(-z/8)*(1-np.exp(-z/16))**2
    cmp(rhs.sum(), np.trace(cal(8)-2*cal(12)+cal(16)), "MX43 三迹")
    for t in range(d,6*d+1):
        upper(z*z*np.exp(-2*t*z/ell), 400*rhs, "MX43 时间导数")
    for j in range(d,2*d+1):
        jump = 2*d-j
        rj = predict(j)
        tildej = exp(2*a0*j/ell)*mid(j,j)
        a = cal(2*j)
        b = cal(ell-2*j)
        lb = norm(tildej)**2/a
        upper(lb,norm(tildej),"MX43 真分母")
        cmp(ktilde*second(j), (norm(tildej)**2+(b-a)*lb).sum(), "MX43 展开")
        upper(np.linalg.norm(a-b)**2, (4*jump/ell)**2*400*rhs.sum(), "MX43 共同减法")
        upper(second(2*d), second(j), "MX43 塔性质")
        if jump == 0:
            continue
        orig = np.einsum("ab,ax,xy,yb->abxy",heat(2*j),heat(jump),heat(s),heat(jump))/k
        cmp(orig.sum(),1,"MX48 四片")
        total = norm(rj[:,:,None,None,:]-g[None,None,:,:,:])**2
        cmp((orig*total).sum(), second(j)-second(2*d), "MX43 鞅平方差")
        theta = 0.25
        hit = (norm(rj)[:,:,None,None]>theta) & (total<=(theta/2)**2)
        test(np.sum(orig*hit)>0,"MX48 非空事件")
        for action in (v0,z0[v0]):
            alt = orig[action][:,action]
            alt2 = np.einsum("ab,ax,xy,yb->abxy", heat(2*j), heat(jump)[action], heat(s),
                             heat(jump)[:,action])/k
            cmp(alt, alt2, "MX48 只改短弧")
            cmp(alt.sum(axis=(2,3)),orig.sum(axis=(2,3)),"MX48 墙边缘")
            ratio = heat(jump)/heat(jump)[action]
            lr = np.log(ratio[:,None,:,None])+np.log(ratio[None,:,None,:])
            cmp(alt*np.exp(lr),orig,"MX48 比较密度比")
            upper(alt[hit].sum()*(sqrt(2)-0.5)**2*theta**2, second(j)-second(2*d), "MX48 比较律上端")
            # 将真实起点和新端点之间的桥直接积分
            rho_cond = orig/orig.sum(axis=(2,3))[:,:,None,None]
            shifted = np.einsum("abxy,xyi->abi",rho_cond,g)
            cmp(shifted, np.einsum("ax,xyi,yb->abi",heat(jump),g*heat(s)[:,:,None],heat(jump))
                /heat(ell-2*j)[:,:,None],"MX44 冻结两墙")
        joint = np.einsum("uw,wy,yv,vu->uywv",heat(jump),heat(s-jump),heat(jump),heat(s-jump))/k
        cmp(joint.sum(), 1, "MX50 同时平移")
        gbar = mid(j,2*d+jump)/heat(s)[:,:,None]
        one_sided = np.einsum("xya,yb->xba",mid(j,j),heat(2*jump))/heat(s)[:,:,None]
        cmp(gbar,one_sided,"MX50 新端片塔律")
        actual = (joint*norm(g[:,:,None,None,:]-g[None,None,:,:,:])**2).sum()
        bnorm = (heat(s)**2*norm(gbar)**2).sum()/k
        delta = (heat(s)**2*norm(gbar-g)**2).sum()/k
        upper(actual,3*(values[j-d]-values[-1]+values[j-d]-bnorm+delta),"MX50 同场误差")

    for m in range(1,d//2+1):
        low = 2*d-2*m
        loss = sum(second(i)-second(i+1) for i in range(low+1,2*d,2))
        upper(loss,second(low)-second(2*d),"MX45 短段平方差")
    # 测试实际合力保留时间边的换元。用 Q8 取代 Haar，权为有理数
    group = np.vstack([np.eye(4,dtype=int),-np.eye(4,dtype=int)])
    def bond(a,b,u,w):
        score = int(mult(mult(a,w),mult(conj(b),conj(u)))[0])
        return Q(2)**score
    for a,b in product(group,repeat=2):
        c0 = sum(bond(a,b,u,w) for u,w in product(group,repeat=2))
        c1 = sum(bond(a,b,mult(group[1],w),mult(u,group[2])) for u,w in product(group,repeat=2))
        test(c0==c1,"MX49 置换和左右乘")


def color_tests():
    """用 Ising 的单自旋线性空间核对远超精确传播步数的往返。"""
    size = 168
    v = np.arange(size)
    opposite = size//2
    dist = (v[:,None]-v[None,:]) % size
    m = (opposite-1)//4
    for r in (0.85,0.925,0.97):
        gram = (r**dist+r**(size-dist))/(1+r**size)
        colors = []
        for parity in range(2):
            mat = np.eye(size)
            for j in range(parity,size,2):
                mat[:,j] = 0
                mat[(j+1)%size,j] = r/(1+r*r)
                mat[j-1,j] = r/(1+r*r)
            cmp(mat.T @ gram,gram @ mat,"MX41a 组投影自伴")
            cmp(mat @ mat,mat,"MX41a 组投影幂等")
            colors.append(mat)
        w = colors[0] @ colors[1] @ colors[0]
        q = gram[0,opposite]
        limit = int(m*m/log(8/q))
        test(limit>m, "MX41a 超出精确传播步数")
        signal = np.eye(size)[:,opposite]
        for k in range(1,3*limit+1):
            signal = w @ signal
            value = gram[0] @ signal
            if k<=m:
                cmp(value,q,"MX41a 分隔")
            if k<=limit:
                upper(q/2,value,"MX41a 正相关")
            upper(abs(value-q),4*exp(-m*m/k),"MX41a 多项式误差")
    # 八组中的每张基本面各有四种不同颜色
    for coord in product(range(4),repeat=4):
        for i,j in product(range(4),repeat=2):
            if i<j:
                root = np.array(coord)
                ui = np.eye(4,dtype=int)[i]
                uj = np.eye(4,dtype=int)[j]
                boundaries = [(i,root),(j,(root+ui)%4),(i,(root+uj)%4),(j,root)]
                labels = {(direction,int(x.sum())%2) for direction,x in boundaries}
                test(len(labels)==4,"MX41a 同面不同组")


if __name__ == "__main__":
    for dims, rtotal in ((2, 0.85), (3, 1.2), (5, 2.15)):
        transfer_checks(dims, rtotal)
    diff, energy_y = ring_heatbath()
    print(f"16-spin ring  loss={diff:.12g}  energy(Y)={energy_y:.12g}")
    paths = change_law()
    print(f"two-chain paths  exact={paths}")
    wilson_staples()
    quaternion_orbits()
    phi_checks()
    same_circle_checks()
    examples()
    controls()
    color_tests()
    quarter_and_walls()
    print(f"passed={COUNT}  worst_normalized_error={WORST:.6g}  tolerance={TOL:.1e}")
