"""第 154 轮 TH。仅作小尺寸独立恒等式检验，不用生产数据。"""
import os

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import itertools
import math

import numpy as np

rng = np.random.default_rng(15420261216)


def shifted(v, i, k=1):
    return v[:i] + (v[i] + k,) + v[i + 1:]


def edges(vertices, n):
    for v in vertices:
        for i in range(len(v)):
            if v[i] < n:
                yield v, i


def signs():
    # 相交、接角的已给粗胞。故意在内部细边和另一处粗线上各放一个缺陷。
    r = 3
    n = 2 * r
    coarse = list(itertools.product(range(3), repeat=4))
    fine = list(itertools.product(range(n + 1), repeat=4))
    obstacles = [(0, 0, 0, 0), (1, 0, 1, 0), (1, 1, 0, 1)]
    pinned = set()
    for base in obstacles:
        box = itertools.product(*(range(x*r, x*r+r+1) for x in base))
        for v in box:
            for i in range(4):
                if v[i] < base[i]*r+r:
                    pinned.add((v, i))

    def floor(v):
        return tuple(x//r for x in v)

    a = {v: int(rng.integers(2)) for v in coarse}
    t = {v: int(rng.integers(2)) if any(x % r for x in v) else 0 for v in fine}
    z = {(v, i): a[floor(v)] ^ a[floor(shifted(v, i))] for v, i in edges(fine, n)}
    h = {(v, i): s ^ t[v] ^ t[shifted(v, i)] for (v, i), s in z.items()}
    inner = ((0, 1, 1, 1), 0)
    wire = ((4, 6, 6, 6), 0)
    assert inner in pinned and wire not in pinned
    h[inner] ^= 1
    h[wire] ^= 1
    c = {}
    for v, i in edges(coarse, 2):
        x = tuple(r*u for u in v)
        line = [(shifted(x, i, j), i) for j in range(r)]
        assert sum(e in pinned for e in line) in (0, r)
        c[v, i] = sum(h[e] for e in line) % 2
    correction = {e: val ^ a[e[0]] ^ a[shifted(*e)] for e, val in c.items()}
    assert sum(correction.values()) == 1

    def face(s, v, i, j):
        return s[v, i] ^ s[shifted(v, i), j] ^ s[shifted(v, j), i] ^ s[v, j]

    defects = 0
    for v in coarse:
        for i, j in itertools.combinations(range(4), 2):
            if max(v[i], v[j]) < 2:
                assert face(c, v, i, j) == face(correction, v, i, j)
                defects += face(c, v, i, j)
    routes = {}
    for v in {u for v, i in pinned for u in (v, shifted(v, i))}:
        u, way = v, []
        for i in range(4):
            while u[i] % r:
                u = shifted(u, i, -1)
                assert (u, i) in pinned
                way.append((u, i))
        routes[v] = way
    phi = {v: sum(h[e] ^ z[e] for e in way) % 2 for v, way in routes.items()}
    bad = 0
    for v, i in pinned:
        w = shifted(v, i)
        rem = h[v, i] ^ z[v, i] ^ phi[v] ^ phi[w]
        route = routes[v] + [(v, i)] + routes[w]
        fix = 0
        if floor(v) != floor(w):
            start = tuple(x*r for x in floor(v))
            extension = [(shifted(start, i, j), i) for j in range(r)]
            assert all(e in pinned for e in extension)
            route.extend(extension)
            fix = correction[floor(v), i]
        assert rem == (sum(h[e] for e in route) % 2) ^ fix
        if rem:
            assert inner in route
        bad += rem
    assert bad > 0
    print("TH4  固定细边、粗缺陷面、修正后固定细边余号", len(pinned), defects, bad)


def qmul(a, b):
    s = a[..., :1]*b[..., :1] - (a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True)
    v = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((s, v), axis=-1)


def inv(a):
    return a * np.array([1., -1., -1., -1.])


def qexp(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), np.sinc(t / np.pi)*v), axis=-1)


def qprod(a):
    return qmul(qmul(a[..., 0, :], a[..., 1, :]), qmul(a[..., 2, :], a[..., 3, :]))


def hodge():
    # 一个四胞上同时核对树规、按柱消掉的微分和实旋度的核。
    r = 2
    vertices = list(itertools.product(range(r+1), repeat=4))
    edge_list = list(edges(vertices, r))
    idx = {e: j for j, e in enumerate(edge_list)}
    tree = set()
    for v in vertices:
        i = next((i for i, t in enumerate(v) if t % r), None)
        if i is not None:
            tree.add((shifted(v, i, -1), i))
    terminal = [(v, i) for v, i in edge_list if v[i] == r-1 and
                all(x % r == 0 for j, x in enumerate(v) if j != i)]
    keep = [idx[e] for e in edge_list if e not in tree]
    faces = {}
    for v in vertices:
        for i, j in itertools.combinations(range(4), 2):
            if max(v[i], v[j]) < r:
                faces[v, i, j] = [idx[v, i], idx[shifted(v, i), j],
                                  idx[shifted(v, j), i], idx[v, j]]
    ids = np.asarray(list(faces.values()))
    signs4 = np.array([1, 1, -1, -1])
    curl = np.zeros((len(faces), len(edge_list)))
    curl[np.arange(len(faces))[:, None], ids] = signs4
    curl = curl[:, keep]
    h0 = curl.T @ curl
    h1 = h0.copy()
    for e in terminal:
        j = keep.index(idx[e])
        h1[j, j] += 1
    assert (np.linalg.eigvalsh(h0) < 1e-10).sum() == 15
    low = np.linalg.eigvalsh(h1)[0]
    assert .069 < low < .070
    # 非交换点。按第一轴方向直接核对 D_{t+1}D_t^{-1} 的微分。
    point = qexp(rng.normal(size=(len(edge_list), 3)))
    tangent = qmul(np.column_stack((np.zeros(len(edge_list)),
                                    rng.normal(size=(len(edge_list), 3)))), point)
    tangent[[idx[e] for e in tree]] = 0
    aa, da = point[ids].copy(), tangent[ids].copy()
    aa[:, 2:] = inv(aa[:, 2:])
    da[:, 2:] = inv(da[:, 2:])
    dp = np.zeros((len(aa), 4))
    for j in range(4):
        arg = aa.copy()
        arg[:, j] = da[:, j]
        dp += qprod(arg)
    pp = qprod(aa)
    unit = np.array([1., 0., 0., 0.])
    err = 0.
    fidx = {e: i for i, e in enumerate(faces)}
    for v in vertices:
        if v[0]:
            continue
        for j in range(1, 4):
            if v[j] == r:
                continue
            a = b = unit
            d0 = point[idx[v, j]]
            d1 = tangent[idx[v, j]]
            for t in range(r):
                u = shifted(v, 0, t)
                h = fidx[u, 0, j]
                e = idx[u, 0]
                e2 = idx[shifted(u, j), 0]
                d2 = qmul(qmul(qmul(a, dp[h]), inv(a)), d0)
                d2 += qmul(qmul(qmul(a, pp[h]), inv(a)), d1)
                an, bn = qmul(a, point[e]), qmul(b, point[e2])
                mid = idx[shifted(u, 0), j]
                d3 = qmul(qmul(qmul(a, tangent[e]), point[mid]), inv(bn))
                d3 += qmul(qmul(an, tangent[mid]), inv(bn))
                d3 += qmul(qmul(an, point[mid]), inv(qmul(b, tangent[e2])))
                err = max(err, np.linalg.norm(d2-d3))
                d0, d1 = qmul(qmul(an, point[mid]), inv(bn)), d2
                a, b = an, bn
    assert err < 2e-12
    print("TH5  自由边、末边、最低根、柱路微分误差",
          len(keep), len(terminal), f"{low:.9g}", f"{err:.3g}")


def convex_extension():
    n = 1024
    k, b = 65536., 5.
    tau = 32*b*b/k
    base = qexp(rng.normal(size=(n, 4, 3)))
    base[:, 3] = inv(qmul(qmul(base[:, 0], base[:, 1]), base[:, 2]))
    x = rng.uniform(-1., 1., (n, 4, 3)) * np.linspace(.1, b-.1, n)[:, None, None]
    w = rng.normal(size=x.shape)
    w /= np.linalg.norm(w.reshape(n, -1), axis=1)[:, None, None]

    def linear(v):
        out = np.zeros((n, 4))
        v = np.concatenate((np.zeros((n, 4, 1)), v), axis=2)
        for i in range(4):
            temp = base.copy()
            temp[:, i] = qmul(v[:, i], base[:, i])
            out += qprod(temp)
        return out

    def energy(a):
        y = k*(qprod(qmul(qexp(a/k), base)) - np.array([1., 0., 0., 0.]))
        u = linear(a)
        r = y-u
        assert np.linalg.norm(r, axis=1).max() < tau
        t = np.linalg.norm(u, axis=1)
        s = np.clip((t-2)/2, 0, 1)
        chi = 1-s**3*(10-15*s+6*s*s)
        e = (y*y).sum(1)/2
        ext = ((u*u).sum(1)+(r*r).sum(1))/2+chi*(u*r).sum(1)+(1-chi)*tau*t
        assert (ext-e).min() > -1e-11
        assert np.max(np.abs((ext-e)[t <= 2])) < 1e-11
        assert (np.linalg.norm(y, axis=1)[t > 2] > 1).all()
        prob = -np.expm1(e-ext)
        assert np.max(np.abs((1-prob)*np.exp(-e)-np.exp(-ext))) < 1e-12
        return ext, t

    e0, t = energy(x)
    counts = np.histogram(t, [0, 2, 4, np.inf])[0]
    assert counts.min() > 50
    h = 1/64
    d2 = (energy(x+h*w)[0] + energy(x-h*w)[0]-2*e0)/h**2
    dbar = (linear(w)**2).sum(1)
    err = np.abs(d2-dbar)
    assert err.max() < .25
    assert np.min(d2-dbar/2) > -.01
    print("TH8–9  三域次数、二阶差与仿射型最大差", *counts, f"{err.max():.6g}")


def neumann():
    nodes, weights = np.polynomial.legendre.leggauss(56)
    u = (nodes+1)/2
    x, y = u[:, None], u[None, :]
    e = 2*x*x + 3*y*y + .6*x*y + x**4/10
    dx, dy = 4*x + .6*y + .4*x**3, 6*y + .6*x
    hxx = 4+1.2*x*x
    p = np.exp(-e)*np.outer(weights, weights)
    p /= p.sum()
    pi = np.pi
    a = np.cos(pi*x)
    b = np.cos(2*pi*y)
    ax = -pi*np.sin(pi*x)
    by = -2*pi*np.sin(2*pi*y)
    gx, gy = ax*(b+.5), by*(a-.3)
    xx, yy = -pi*pi*a*(b+.5), -4*pi*pi*b*(a-.3)
    xy = ax*by
    lx, ly = -xx + gx*dx, -yy + gy*dy
    alpha, beta = .7, 1.9
    lhs = (lx+ly)*(alpha*lx+beta*ly)
    rhs = alpha*(xx**2+xy**2+hxx*gx**2+.6*gx*gy)
    rhs += beta*(yy**2+xy**2+6*gy**2+.6*gx*gy)
    err = abs((p*(lhs-rhs)).sum())
    assert err < 5e-10
    print("DU24  Neumann 加权分部误差", f"{err:.4g}")


def split_log():
    # 隐链积分含三体及以上项，按锚点与支撑拆分。
    n = 5
    pos = [0, 1, 4, 8, 9]
    states = np.arange(1 << n)
    bits = ((states[:, None] >> np.arange(n)) & 1).astype(float)
    spins = 2*bits-1
    h = [.5, -.2, .7, .6, -.4]
    pair = np.array([.23, .32, -.5, .79])
    energy = spins@h+(spins[:, :-1]*spins[:, 1:])@pair
    f = np.log(np.exp(energy[None, :] + 1.11*bits@spins.T).sum(1))
    f0 = np.full_like(f, f[0])
    links, val = [], []
    for i in range(n):
        mask = 0
        ii = 1 << i
        f0 += f[states & ii]-f[0]
        for j in sorted(range(i), key=lambda k: (abs(pos[k]-pos[i]), k)):
            jj = 1 << j
            v = (f[states & (mask | ii | jj)] - f[states & (mask | jj)]
                 - f[states & (mask | ii)] + f[states & mask])
            mask |= jj
            f0 += v
            if abs(pos[i]-pos[j]) > 1:
                links.append(mask | ii)
                val.append(v)
    assert np.max(np.abs(f-f0)) < 1.e-12
    val = np.array(val)
    cap = np.max(np.abs(val), axis=1) + 1e-12
    probs = -np.expm1(-2*cap[:, None]-val-val[:, ::-1])
    assert np.min(probs) > -1e-13 and np.max(probs-4*cap[:, None]) < 1e-13
    base = np.exp(f+f[::-1])
    base /= base.sum()
    hit, total, err, cases = 0., np.zeros_like(f), 0., 0
    for mask in range(1 << len(links)):
        selected = np.array([(mask >> j) & 1 for j in range(len(links))], bool)
        law = base * np.where(selected[:, None], probs, 1-probs).prod(axis=0)
        total += law
        conn = 1
        groups = [3, 24]+[z for z, on in zip(links, selected) if on]
        for _ in range(n):
            for edge in groups:
                if conn & edge:
                    conn |= edge
        if conn & 16:
            hit += law.sum()
        else:
            err = max(err, np.max(np.abs(law-law[states ^ conn])))
            cases += len(states)
    assert np.max(np.abs(base-total)) < 1e-12
    assert 0 < hit < 1 and err < 1.e-12
    assert abs(base@(bits[:, 0]*bits[:, -1])-.25) <= hit
    print("TH12–14  远项数、免穿越对合数、穿越概率、最大权差",
          len(links), cases, f"{hit:.6g}", f"{err:.4g}")



def geometry():
    # 两份横网、共同时间端片。用一个旧断口法向和三种边方向。
    length, r, m0 = 80, 8, 16
    old, new = 32, 52
    assert new-old == m0+4
    via = np.ogrid[0:length+1, 0:length+1, 0:length+1]
    cut0 = [x % r == 0 for x in via]
    cut1 = [(x % r == 4) | (x == 0) | (x == length) for x in via]
    interior = [(x > 0) & (x < length) for x in via]
    common, leftover, wires = [], [], []
    for i in range(3):
        k, j = [v for v in range(3) if v != i]
        eligible = (via[i] < length) & interior[k] & interior[j]
        prev = (via[0] + int(i == 0) <= old)
        later = (via[0] + int(i == 0) <= new)
        b0 = eligible & prev & (cut0[k] | cut0[j])
        # 旧空间臂向外取全给上端，端片内只保留侧边。
        arm = (via[0] >= new)
        b1 = (eligible & later & (cut1[k] | cut1[j])) | (eligible & arm)
        d = b0 & b1
        terminal0 = np.zeros_like(d)
        initial1 = eligible & arm
        assert not np.any(d & (terminal0 | initial1))
        assert not np.any(d & ~later)
        assert np.sum(d) > 0
        common.append(int(d.sum()))
        leftover.append(int((d & (terminal0 | initial1)).sum()))
        straight = eligible & prev & cut0[k] & cut0[j]
        assert not np.any(straight & ~b0)
        wires.append(int(straight.sum()))
    # 确认中间区域保留的纵线和横线以及外边界不会碰其它旧壁。
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            inner_start = 16*i+5
            active = set(range(inner_start, inner_start+6))
            assert not active & set(range(16*j, 16*j+17))
            if j < i:
                assert old + 20*i > old + 20*j + m0
    print("TH15  旧交网三向、删后残留、早份内段横网", common, leftover, wires)


def gram(v, p):
    return (v.T*p)@v


def operator_checks():
    # 真实整步格上的合成正转移，中心用二元置换模拟。
    n = 12
    generator = np.zeros((n, n))
    for i in range(n):
        j = (i+1) % n
        generator[i, j] = generator[j, i] = 1+0.15*(i % 6)
    generator -= np.diag(generator.sum(axis=1))
    w, v = np.linalg.eigh(generator)
    w -= w[-1]
    c = math.log(np.exp(w).sum()/np.exp(2*w).sum())
    w += c
    x = np.exp(w).sum()

    def kernel(t):
        return (v*np.exp(t*w))@v.T

    d = 1/32
    a, b, r = kernel(d/2), kernel(d), kernel(1-d)
    g = np.sqrt(np.diag(r))
    u = kernel((1-d)/2)/g[:, None]
    flat = np.einsum("ij,ik->ijk", u, u).reshape(n, n*n)
    bridge = g[:, None, None] * a[:, :, None] * a[None, :, :] * g[None, None, :] / x
    rho = r[:, None, :] * a[:, :, None] * a[None, :, :] / x
    assert np.max(rho-bridge) < 1.e-13
    assert abs(rho.sum()-1) < 1e-11
    assert bridge.sum() <= math.exp(c*d)*np.trace(r)/x+1e-11
    margin = 1.
    for paired in (False, True):
        y = .5*(flat + np.roll(flat, n//2, axis=0)) if paired else flat
        q = rho.sum(axis=2)
        if paired:
            q = q[:, :n//2] + q[:, n//2:]
        r0 = gram(y, q.sum(axis=1))
        condmean = (q.T@y)/q.sum(axis=0)[:, None]
        left = r0-gram(condmean, q.sum(axis=0))
        diff = (y[:, None, :]-y[None, :, :]).reshape(n*n, n*n)
        right = gram(diff, bridge.sum(axis=1).ravel())
        margin = min(margin, np.linalg.eigvalsh(right-left)[0])
        assert np.trace(right) <= 4*(bridge.sum()-1)+1e-10
    assert margin > -1.e-11

    # 非对称路径的正反交替迹，按全部路径枚举。
    v3 = np.array([[.56, .26, .12], [.17, .68, .08], [.04, .22, .73]])
    err = 0.
    for j in (1, 2, 3, 4):
        s = 0.
        for path in itertools.product(range(3), repeat=2*j):
            value = 1.
            for k in range(j):
                value *= v3[path[2*k], path[2*k+1]] * v3[path[(2*k+2) % (2*j)], path[2*k+1]]
            s += value
        cmp = np.trace(np.linalg.matrix_power(v3.T@v3, j))
        err = max(err, abs(cmp-s))
    assert err < 1e-12
    print("DU47–48  交替迹误差、开段超额、Gram 最低根",
          f"{err:.3g}", f"{bridge.sum()-1:.7g}", f"{margin:.3g}")


def finite_table():
    # 八位真边缘，带距离二及四的弱项。每组两处同时更新。
    n = 8
    ids = np.arange(1 << n)
    bits = ((ids[:, None] >> np.arange(n)) & 1).astype(float)
    spins = 2*bits-1
    e = (.86 * (spins*np.roll(spins, 1, axis=1)).sum(axis=1)
         + .13 * (spins*np.roll(spins, 2, axis=1)).sum(axis=1)
         + .041 * (spins*np.roll(spins, 4, axis=1)).sum(axis=1))
    p = np.exp(e-e.max())
    p /= p.sum()
    full = (1 << n)-1

    def group(mask, v):
        return np.bincount(ids & mask, weights=p*v, minlength=1 << n)[ids & mask]

    def prob(mask):
        return group(mask, np.ones_like(p))

    def proj(mask, v):
        return group(mask, v)/prob(mask)

    def mean(v):
        return float(p@v)

    def variance(v):
        return mean(v**2)-mean(v)**2

    def tv(mask, current, target):
        before = mask
        both = mask | current
        # 这里只用一个二值远变量。
        val = (ids & target) > 0
        return mean(abs(proj(before, val)-proj(both, val)))

    # 逐块揭示的 TH21 与正交平方和。
    hard = (spins.sum(1) > 0).astype(float)
    f = .95*hard + .05*bits[:, 3]
    mask = 0
    total = 0.
    for k in [0, 5, 4, 1, 3, 7, 2, 6]:
        a = 1 << k
        far = 1 << ((k+4) % n)
        dif = mean((proj(mask | a, f)-proj(mask, f))**2)
        out = proj(far, f)
        assert dif <= 2*mean((f-out)**2) + 8*tv(mask, a, far) + 1e-13
        total += dif
        mask |= a
    assert abs(total-variance(f)) < 1e-12

    # 路径 KL，用局部真核与外加核分别算一次。
    g = np.column_stack([f, 1-f])
    chain = np.eye(len(p))
    alternate = chain.copy()
    local_only = chain.copy()
    loc_kl = 0.
    exact_kl = 0.
    excess = 0.
    energy = 0.
    for z in [0, 1, 2, 3]:
        i, j = 1 << z, 1 << (z+4)
        rest = full ^ (i | j)
        same = (ids[:, None] & rest) == (ids[None, :] & rest)
        k = same * (p/prob(rest))[None, :]
        q = same/4
        assert np.max(abs(k.sum(axis=1)-1)) < 2e-14
        assert np.max(abs(p@k-p)) < 1e-13
        assert np.max(abs(k@k-k)) < 1.e-13
        joint = p/prob(rest)
        df = mean(np.log(4*joint))
        exact_kl += df
        dl, extra = 0., 0.
        qlocal = np.ones_like(p)
        for ix, cond in [(z, rest), (z+4, rest | i)]:
            near = (1 << ((ix-1) % n)) | (1 << ((ix+1) % n))
            a = 1 << ix
            lp = prob(near | a)/prob(near)
            cp = prob(cond | a)/prob(cond)
            dl += mean(np.log(2*lp))
            extra += mean(np.log(cp/lp))
            qlocal *= lp
        assert abs(df-dl-extra) < 1e-11 and extra > 0
        loc_kl += dl
        excess += extra
        p_local = same * qlocal[None, :]
        assert np.max(abs(p_local.sum(axis=1)-1)) < 1e-12
        energy += mean(((g-k@g)**2).sum(axis=1))
        chain = chain@k
        alternate = alternate@q
        local_only = local_only@p_local

    err = abs(exact_kl-loc_kl-excess)
    assert err < 1.e-11
    endpoint = p[:, None]*chain
    alt = p[:, None]*alternate
    assert np.min(chain) > 0 and np.min(alternate) > 0
    kl_ends = np.sum(endpoint * np.log(chain/alternate))
    assert kl_ends <= exact_kl+1e-12
    assert np.sum(endpoint*np.log(chain/local_only)) <= excess+1e-12
    score = g@g.T
    true = np.sum(endpoint*score)
    simulated = np.sum(alt*score)
    assert true > simulated
    assert 2*(mean((g*g).sum(axis=1))-true) <= 4*energy+1e-12
    assert true*(-math.log(simulated))-math.log(2) <= kl_ends+1.e-12
    power = np.sum(alt**2/np.outer(p, p))
    assert simulated**2 <= power * np.sum(np.outer(p, p)*score)+1e-12
    print("TH20–26  路径 KL、局部 KL、余项、等式误差",
          f"{exact_kl:.9g}", f"{loc_kl:.9g}", f"{excess:.9g}", f"{err:.3g}")
    print("TH25–26  两路径成功率、首末 KL", f"{true:.6g}",
          f"{simulated:.6g}", f"{kl_ends:.6g}")


def local_rows():
    # 六位上的不相容核。单盒只看左右两邻，左右作用不同。
    n = 6
    k = 1 << n
    ix = np.arange(k)
    bits = ((ix[:, None] >> np.arange(n)) & 1).astype(float)
    spin = 2*bits-1
    shift = np.roll(spin, 1, axis=1)
    q = .5+.086*shift-.035*np.roll(spin, -1, axis=1)+.004*np.arange(n)
    assert q.min() > 0 and q.max() < 1
    odds = np.log(q/(1-q))
    incompat = abs(odds[1, 1]-odds[0, 1]-odds[2, 0]+odds[0, 0])
    assert incompat > .1
    c = np.column_stack([abs(q-q[ix ^ (1 << j)]).max(0) for j in range(n)])
    a = c / np.sqrt((q*(1-q)).min(0))[:, None]
    contraction = c.sum(1).max()
    assert contraction < .25
    b = a@np.linalg.inv(np.eye(n)-c)
    factor = 2+.5*np.linalg.norm(b, 2)**2

    def kernels(prob):
        out = []
        for j in range(n):
            flip = ix ^ (1 << j)
            assert abs(prob[:, j]-prob[flip, j]).max() < 1e-12
            z = np.zeros((k, k))
            z[ix, ix & ~(1 << j)] = 1-prob[:, j]
            z[ix, ix | (1 << j)] = prob[:, j]
            assert np.max(abs(z.sum(1)-1)) < 1.e-13
            out.append(z)
        return np.array(out)

    qp = kernels(q)
    one_pass = np.linalg.multi_dot(list(qp))
    for j in range(1, 6):
        pth = np.linalg.matrix_power(one_pass, j)
        assert np.ptp(pth@bits, axis=0).max() <= contraction**j+1.e-13
        mx = np.abs(pth[:, None]-pth[None, :]).sum(2).max()/2
        assert mx <= n*contraction**j+1.e-13

    # 逐前缀解不同的平稳方程，比较干预后的边缘与最终相乘的表。
    s = np.ones(k)
    for i in range(n):
        step = qp[i:].mean(0)
        for prefix in range(1 << i):
            loc = ix[(ix & ((1 << i)-1)) == prefix]
            block = step[np.ix_(loc, loc)]
            v = np.linalg.solve(np.eye(len(loc))-block.T+1, np.ones(len(loc)))
            assert v.min() > 0 and abs(v.sum()-1) < 1.e-12
            assert abs(v@block-v).max() < 1.e-12
            u = v@bits[loc, i]
            assert abs(u-v@q[loc, i]) < 1.e-12
            s[loc] *= np.where(bits[loc, i], u, 1-u)
    assert s.min() > 0 and abs(s.sum()-1) < 1.e-12

    def entropy(p, r):
        keep = p > 0
        return p[keep]@np.log(p[keep]/r[keep])

    def fullcost(p, rows):
        return sum(entropy(p, p@row) for row in rows)

    ratios = []
    for u in list(np.eye(k))+[rng.dirichlet(np.ones(k)*r)
                              for r in (.03, .5, 10.) for _ in range(100)]:
        # 全条件 KL 直接通过原律与只重抽一盒后的律比较。
        costs = fullcost(u, qp)
        ratios.append(entropy(u, s)/costs)
        assert ratios[-1] <= factor+1.e-12
    print("TH28–30  顺序五轮 TV、前缀熵比最大值、上端",
          f"{mx:.6g}", f"{max(ratios):.6g}", f"{factor:.6g}")

    # 隐号压入两桶，枚举三个原号的全部八种分桶。核对 TH31 两条链式法则。
    p = np.exp(.53*(spin*shift).sum(1)+.021*spin.sum(1))
    p /= p.sum()
    g = np.eye(3)[((bits.sum(1)+1)//3).astype(int)]
    g = .93*g+.07/3
    err, varsum, base = 0., 0., 0.
    for j in range(n):
        flip = ix ^ (1 << j)
        base += np.sum((p*p[flip]/(p+p[flip]))*((g-g[flip])**2).sum(1))/2
    for assignment in itertools.product(range(2), repeat=3):
        h = g@np.eye(2)[list(assignment)]
        w = .78*h+.11
        mass = p@w
        law = (p[:, None]*w/mass).T
        lhs = sum(u*entropy(v, s) for u, v in zip(mass, law))
        rhs = entropy(p, s)+(p[:, None]*w*np.log(w/mass)).sum()
        err = max(err, abs(lhs-rhs))
        for j in range(n):
            flip = ix ^ (1 << j)
            cond = p/(p+p[flip])
            av = cond[:, None]*w+(1-cond[:, None])*w[flip]
            cm = (p[:, None]*w*np.log(w/av)).sum()
            var = np.sum((p*(1-cond))*((h-h[flip])**2).sum(1))/2
            varsum += var/8
            assert cm <= 2/.22*var+1.e-13
            avg = sum(u*entropy(v, v@qp[j]) for u, v in zip(mass, law))
            err = max(err, abs(avg-entropy(p, p@qp[j])-cm))
        assert lhs <= factor*sum(u*fullcost(v, qp) for u, v in zip(mass, law))+1.e-12
    assert err < 1.e-12 and abs(varsum-base/2) < 1.e-12

    # 相容的另一组候选行。直接对共轭对称矩阵求隙，并核转移的 Hellinger 费用。
    pi = np.exp(.098*(spin*shift).sum(1))
    pi /= pi.sum()
    r = np.column_stack([pi[ix | (1 << j)]/(pi+pi[ix ^ (1 << j)]) for j in range(n)])
    qr = kernels(r)
    cap = np.column_stack([abs(r-r[ix ^ (1 << j)]).max(0) for j in range(n)])
    gap_bound = 1-cap.sum(1).max()
    op = n*np.eye(k)-qr.sum(0)
    sym = np.sqrt(pi[:, None]/pi[None, :])*op
    assert abs(sym-sym.T).max() < 1.e-12
    gap = np.linalg.eigvalsh(sym)[1]
    assert gap >= gap_bound-1.e-12
    f = np.sqrt(p/pi)[:, None]*g
    variance = pi@(f*f).sum(1)-np.linalg.norm(pi@f)**2
    hsq = sum(((np.sqrt(p)-np.sqrt(p@row))**2).sum() for row in qr)
    eng = pi@(f*(op@f)).sum(1)
    assert 1e-8 < gap*variance <= eng+1.e-12 <= 2*base+2*hsq+2.e-12
    print("TH31–32  平均链式误差、分桶方差比、相容隙、隙下端",
          f"{err:.4g}", f"{varsum/base:.6g}", f"{gap:.6g}", f"{gap_bound:.6g}")


def anisotropic_and_link():
    # 一只纵横分格不等的周期盒。数横层、纵段、去重原边。
    counts = []
    r = 4
    for h in [1, r, r*r]:
        cells = (4, 3, 4, 5)
        step = (h, r, r, r)
        wires, active, raw = 0, set(), set()
        for cell in itertools.product(*(range(x) for x in cells)):
            start = tuple(x*s for x, s in zip(cell, step))
            for d in range(4):
                wires += 1
                if d:
                    active.add(start[0])
                for k in range(step[d]):
                    raw.add((shifted(start, d, k), d))
        assert wires == 4*math.prod(cells)
        assert len(raw) == math.prod(cells)*(h+3*r)
        assert len(active) == cells[0]
        counts.append(len(raw))
    # 六条三边路，反极变换及一维 Haar 边缘上的积分。
    staple = qexp(.27*rng.normal(size=(6, 3, 3)))
    paths = qmul(qmul(staple[:, 0], staple[:, 1]), staple[:, 2])
    v = inv(paths).sum(0)
    u = qexp(rng.normal(size=(27, 3)))
    prod = qmul(u[:, None, :], paths[None, :, :])
    err = abs(prod[:, :, 0].sum(1)-u@v).max()
    assert err < 1.e-12
    angles = (np.arange(8192)+.5)*np.pi/8192
    x = np.cos(angles)
    haar = np.sin(angles)**2
    haar /= haar.sum()
    t = .61*np.linalg.norm(v)
    p = haar*np.exp(t*x)
    p /= p.sum()
    tv = abs(p-p[::-1]).sum()/2
    assert abs(tv-(1-2*p[x < 0].sum())) < 1.e-12
    assert tv >= 1-(6-np.linalg.norm(v)*(x@p))/3-1.e-12
    # 取一个混合候选并直接比较二端 TV 差与 KL。
    q = p*.19+haar*.81
    gap = tv-abs(q-q[::-1]).sum()/2
    assert p@np.log(p/q) >= .5*gap*gap-1.e-12
    print("TH17a、33–34  三种纵距的去重原边、六面内积误差、反极 TV",
          counts, f"{err:.3g}", f"{tv:.7g}")


def main():
    signs()
    hodge()
    convex_extension()
    neumann()
    split_log()
    geometry()
    operator_checks()
    finite_table()
    local_rows()
    anisotropic_and_link()


if __name__ == "__main__":
    main()
