"""第 103 轮的有限代数和常数复算。不下载、不写文件，不推断无限体积。"""

from itertools import product
from math import atan, log, pi, sqrt

import numpy as np
from scipy.fft import dctn, idctn
from scipy.integrate import quad
from scipy.special import ive, roots_legendre, sici


def close(x, y, tol=1.0e-10):
    err = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    if not err <= tol:
        raise AssertionError((x, y, err, tol))


def qmul(a, b):
    return np.r_[a[0] * b[0] - a[1:] @ b[1:],
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def qinv(x):
    return x * np.array([1., -1., -1., -1.])


def qunit(x):
    return x / np.linalg.norm(x)


def qchain(values):
    answer = np.array([1., 0., 0., 0.])
    for item in values:
        answer = qmul(answer, item)
    return answer


def forest():
    """森林正定性、群乘法顺序、色反对称块。"""
    rng = np.random.default_rng(103)
    roots = np.array([1., 0., 0., 0.])
    qi, qj = np.eye(4)[1:3]
    close(qchain([qinv(qj), qi, qj]), -qi, 0)
    h, x, z = (np.array([qunit(q) for q in rng.normal(size=(5, 4))])
               for _ in range(3))
    lx = [roots] + [qchain(x[:i + 1]) for i in range(5)]
    lz = [roots] + [qchain(z[:i + 1]) for i in range(5)]
    # 把一个左旋转平分给五步。四元数可非交换。
    twist = np.array([np.cos(.11), np.sin(.11), 0., 0.])
    split = [qchain([qinv(lx[i]), twist, lx[i+1]]) for i in range(5)]
    close(qchain(split), qchain([twist]*5+[lx[-1]]))
    v = [qmul(a, qinv(b)) for a, b in zip(lz, lx)]
    terms = []
    hh = roots
    for i in range(5):
        b = qchain([lx[i], z[i], qinv(x[i]), qinv(lx[i])])
        close(b, qmul(qinv(v[i]), v[i + 1]))
        terms.append(b)
        nxt = qmul(h[i], hh)
        changed = qmul(qinv(qmul(v[i], hh)), qmul(v[i + 1], nxt))
        close(changed[0], qmul(h[i], b)[0])
        hh = nxt
    close(qchain(terms), v[-1])
    if np.linalg.norm(qchain(terms[::-1]) - v[-1]) < 0.05:
        raise AssertionError("反向误读未被发现")
    vertices = np.array([[qunit(q) for q in rng.normal(size=(3, 4))]
                         for _ in range(12)])
    shifts = np.array([qunit(q) for q in rng.normal(size=(3, 4))])

    def kernel(row, col):
        a, b, c = [qmul(i, qinv(j)) for i, j in zip(row, col)]
        return np.exp(0.6 * (a[0] + a @ b + b @ c - 3))

    def gram(rows, cols):
        return np.array([[kernel(i, j) for j in cols] for i in rows])

    modified = np.array([[qmul(qinv(u), q) for u, q in zip(shifts, row)]
                         for row in vertices])
    k = gram(vertices, vertices)
    changed = gram(modified, modified)
    if np.max(abs(changed - k)) < .05:
        raise AssertionError("非交换的自核误读未触发")
    b = gram(vertices, modified)
    min_eig = np.linalg.eigvalsh(np.block([[k, b], [b.T, changed]]))[0]
    if min_eig < -1.0e-11:
        raise AssertionError(min_eig)
    for n in range(3, 40):
        d = np.arange(1, n)
        for z in (0., .25, .5, .8, .999, 1.):
            v = np.r_[0., z**(d-1)+z**(n-1-d)]
            if min(np.fft.fft(v).real) < -4.00001:
                raise AssertionError((n, z))
    for _ in range(25):
        d = rng.normal(size=(3, 3))
        l = d - d.T
        g = rng.uniform(0.1, 1)
        close(np.linalg.norm(g * np.eye(3) - l, ord=2)**2,
              g * g + np.linalg.norm(l, ord=2)**2)
    mixed_transfer(vertices, kernel)
    print("森林交叉 Gram 最小特征值 %.9f，逆序反例通过" % min_eig)



def mixed_transfer(vertices, kernel):
    """检查 (1) 的两向导数、(45) 的正项和 (46) 的符号。"""
    rng = np.random.default_rng(134)
    b = np.vstack([qunit(rng.normal(size=3)) for _ in range(3)])
    eb = np.column_stack([np.zeros(3), b])
    beta = .6
    eps = 1/sqrt(beta)
    root = np.array([1., 0., 0., 0.])
    size = len(vertices)
    base, left, right, mixed = (np.empty((size, size)) for _ in range(4))
    for i, row in enumerate(vertices):
        for j, col in enumerate(vertices):
            v = [root] + [qmul(a, qinv(z)) for a, z in zip(row, col)]
            l, r, h = 0., 0., 0.
            for k in range(3):
                g, u = qinv(v[k]), v[k+1]
                l += b[k] @ qmul(g, u)[1:] / eps
                r += b[k] @ qmul(u, g)[1:] / eps
                h -= qchain([eb[k], g, eb[k], u])[0]
            base[i, j] = kernel(row, col)
            left[i, j] = l
            right[i, j] = r
            mixed[i, j] = base[i, j]*(h-l*r)
    m = base*left
    close(m.T, -base*right)
    close(mixed, mixed.T)
    minimum = np.linalg.eigvalsh(np.block([[base, m], [m.T, mixed]]))[0]
    if minimum < -1.e-10:
        raise AssertionError(("混合二导不正", minimum))
    n = 11
    power = [np.linalg.matrix_power(base, j) for j in range(n+1)]
    z = np.trace(power[n])
    mean = lambda a: np.trace((base*a) @ power[n-1])/z
    trace = np.trace(mixed @ power[n-1])/z
    q = (left+right)/2
    d = left-right
    if mean(q**2)+trace > np.sum(b*b) + mean(d**2)/4 + 1.e-10:
        raise AssertionError("混合二导二矩失配")
    k = base*q
    val, vec = np.linalg.eigh(base)
    kk = vec.T @ k @ vec
    check = []
    for diff in range(1, n):
        a = np.trace(k @ power[diff-1] @ k @ power[n-diff-1])/z
        h = -np.sum(kk**2 * val[:, None]**(diff-1)
                    * val[None, :]**(n-diff-1))/z
        check.append(abs(a-h))
        close(a, h)
    print("非交换自核漂移二矩 %.8f，混合 Gram 下端 %.8f，循环谱残差 %.2g"
          % (mean(d*d), minimum, max(check)))


def dyadic_paths():
    """逐条检查自边前缀与直线同轴。半径四的正象限，四维。"""
    count = 0
    for x in product(range(5), repeat=4):
        # 最粗角点直接回根，该层不继续向八格舍入。
        def parents(u, s):
            if s == 4:
                return [(0, 0, 0, 0)]
            return list(product(*([[t] if t % (2*s) == 0 else [t-s, t+s]
                                   for t in u])))
        def trace(u, s, visited):
            nonlocal count
            if s == 8:
                count += 1
                return
            for end in parents(u, s):
                t = list(u)
                used = set(visited)
                for i in range(4):
                    if t[i] == end[i]:
                        continue
                    a, b = sorted((t[i], end[i]))
                    if (a <= x[i] <= b and
                            all(t[j] == x[j] for j in range(4) if j != i)):
                        if used - {i}:
                            raise AssertionError((x, t, i, used))
                    used.add(i)
                    t[i] = end[i]
                trace(end, 2*s, used)
        trace(x, 1, set())
    print("四维插值自边前缀逐路通过，路径数", count)


def neumann():
    """离散余弦谱下的无流盒，按有向无环图递推路径矩。"""
    n = 13
    x, y = (6, 6, 6), (8, 7, 5)
    rhs = np.zeros((n,) * 3)
    rhs[x], rhs[y] = 1, -1
    v = 4 * np.sin(pi * np.arange(n) / (2*n))**2
    lam = v[:, None, None] + v[None, :, None] + v[None, None, :]
    lam[0, 0, 0] = 1
    h = idctn(dctn(rhs, norm="ortho") / lam, norm="ortho")
    energy = h[x] - h[y]
    close(energy, sum(np.sum(np.diff(h, axis=i)**2) for i in range(3)))
    mass = np.zeros_like(rhs)
    mass[x] = 1
    first = np.zeros_like(h)
    second = np.zeros_like(h)
    flow_err, total = 0., 0.
    for i in np.argsort(-h.ravel()):
        u = np.unravel_index(i, h.shape)
        children = []
        for j in range(3):
            for sign in (-1, 1):
                w = list(u)
                w[j] += sign
                if 0 <= w[j] < n:
                    w = tuple(w)
                    if h[u] > h[w]:
                        children.append((w, h[u] - h[w]))
        s = sum(d for _, d in children)
        if not s:
            continue
        flow_err = max(flow_err, abs(s - mass[u]))
        for w, d in children:
            p = d/s
            mass[w] += mass[u] * p
            first[w] += p * (first[u] + mass[u])
            second[w] += p * (second[u] + 2*first[u] + mass[u])
            total += d
    close(mass[y], 1)
    close(flow_err, 0)
    close(first[y], total)
    if second[y] < total**2:
        raise AssertionError("路径二矩")
    print("Neumann 能量 %.10f，路径均长 %.6f，二矩 %.6f，流量残差 %.2g"
          % (energy, total, second[y], flow_err))


def hodge():
    """以支撑在原点的截断核 1/8 检查标量 Hodge 余项的去向。"""
    rng = np.random.default_rng(4301)
    n = 5
    edges = rng.normal(size=(4,) + (n,) * 4)
    faces = list((i, j) for i in range(4) for j in range(i+1, 4))

    def diff(x, i):
        return np.roll(x, -1, axis=i) - x

    def adj(x, i):
        return np.roll(x, 1, axis=i) - x

    def curl(a):
        return np.array([diff(a[j], i) - diff(a[i], j) for i, j in faces])

    def p(f):
        a = np.zeros_like(edges)
        for (i, j), b in zip(faces, f):
            a[j] += adj(b, i)
            a[i] -= adj(b, j)
        return curl(a) / 8

    def tail(f):
        return f - sum(adj(diff(f, i+1), i+1) for i in range(4)) / 8

    b = curl(edges)
    s = np.sin(0.25*b) / 0.25
    phi = b-s
    close(b, p(s) + p(phi) + tail(phi) + tail(s))
    x = np.zeros_like(b)
    x[(0,)*5] = 1
    close(p(x)[(0,)*5], .5)
    missing = np.max(np.abs(b - p(s) - p(phi) - tail(s)))
    if missing < 0.01:
        raise AssertionError("漏项反例未触发")
    # 两个锁在同一角的面有切向投影对角 1/2。
    # 这是小模型的二阶系数核对，不作四维证明。
    lam = 1600.
    log_w = np.log(ive(1, 2*lam)/ive(0, 2*lam))
    correction = 4*lam*(-4*lam*log_w-1)
    close(correction, 1, .001)
    print("光滑尾漏项 %.6f，双面标量二阶系数 %.8f" % (missing, correction))


def greens(order=420, nmax=160):
    # t = (s/(1-s))^2。大实参数用 I_n 的带指数缩放展开。
    s, weights = roots_legendre(order)
    s = (s+1)/2
    t = (s/(1-s))**2
    measure = weights*s/(1-s)**3
    z = 2*t
    k = np.arange(nmax + 1)[None, :]
    b = np.empty((len(t), nmax+1))
    small = z < 1.e7
    b[small] = ive(k, z[small, None])
    zz = z[~small, None]
    out = np.ones((len(zz), nmax+1))
    term = out.copy()
    for j in range(1, 8):
        term *= ((2*j-1)**2-4*k*k)/(j*8*zz)
        out += term
    b[~small] = out/np.sqrt(2*pi*zz)
    g3 = measure @ (b[:, 0]**3)
    g = b.T @ ((measure * b[:, 0]**2)[:, None]*b)
    return g3, g


def shapes():
    g3, g = greens()
    g3b, gb = greens(order=560)
    close(g3, g3b, 1.e-12)
    close(g, gb, 1.e-12)
    close(g3, .252731009858663, 1.e-12)
    close(g[0, 0] - g[0, 1], 1/8, 1.e-13)
    kappa = 1/(4*pi*pi)

    def phi(a, b):
        j = np.arange(a)
        w = (a-j)*np.where(j == 0, 1, 2)
        return w @ (g[j, 0]-g[j, b])

    def e(a, b):
        return phi(a, b) + phi(b, a)

    def cross(a, b):
        j = np.arange(a + 1)
        return np.where(j == 0, 1, 2) @ (g[j, b]-g[j, b+1])

    print("g3 %.14f，基本 SU(2) 交换子常数 %.10f" % (g3, 16*g3))
    for a, b in ((32, 32), (128, 128), (128, 64), (80, 120)):
        mixed = cross(a, b) + cross(b, a)
        close(mixed, e(a+1, b+1) + e(a, b) - e(a, b+1) - e(a+1, b), 2.e-13)
        r = (a+.5)/(b+.5)
        value = (a+.5)*(b+.5)*mixed
        want = 2*kappa*(1+r*atan(r)+atan(1/r)/r)
        pure = -a*a*(e(a+1, b) + e(a-1, b) - 2*e(a, b))
        want_pure = 4*kappa*(b/a)*atan(b/a)
        close(value, want, 3.e-4)
        close(pure, want_pure, 3.e-4)
        print("四维自由核 %3d × %3d，逐格混合差 %.8f / %.8f，同轴曲率 %.8f / %.8f"
              % (a, b, value, want, pure, want_pure))
    # 单侧边常数与角对数。尾部 O(n^{-2})，这里只做数值检查。
    j = np.arange(1, len(g))
    side = -2*kappa*(1+np.euler_gamma)-2*np.sum(j*(g[j, 0]-kappa/j**2))
    asym = 256*g3 - 4*kappa*log(128.) + 2*side - 2*kappa*(pi/2-log(2))
    close(e(128, 128), asym, 1.e-5)
    print("单侧常数近似 %.10f，128 方环角项残差 %.3g" % (side, e(128, 128)-asym))
    # 逐半功率的色指数与 16g3 用卡方分布的一矩核对。
    close(8*g3*2*sqrt(2/pi)*sqrt(pi/2), 16*g3)


def spectral_density():
    kappa = 1/(4*pi*pi)

    def raw(u, y):
        z = u*y
        if z < .02:
            return 2*kappa*(z**3/3-z**5/180+z**7/12600)/y
        return 2*kappa*(z*z*sici(z)[0]-2*z+z*np.cos(z)+np.sin(z))/y

    max_error = 0.
    for x, y in ((.55, 2), (.8, .4), (1, 1), (1.7, 1.1), (2, 3)):
        check = [raw(u, y) for u in np.geomspace(1.e-6, 80., 500)]
        if min(check) < 0:
            raise AssertionError(min(check))
        actual = quad(lambda u: np.exp(-x*u)*raw(u, y), 0, np.inf,
                      epsabs=1.e-12, epsrel=1.e-12, limit=300)[0]
        want = 4*kappa*y*atan(y/x)/x**3
        close(actual, want, 5.e-11)
        max_error = max(max_error, abs(actual-want))
    print("带荷密度五个 Laplace 点最大误差 %.2g" % max_error)


if __name__ == "__main__":
    forest()
    dyadic_paths()
    neumann()
    hodge()
    shapes()
    spectral_density()
    print("有限核对通过。不检验增长尺度上的统一误差。")

