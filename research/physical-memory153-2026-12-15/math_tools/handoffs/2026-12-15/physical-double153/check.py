"""第 153 轮 DU。固定合成格和有限核，独立于历史文件、私有数据及其他检查。"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations, product
from math import prod
import numpy as np

assert __debug__, "请保留断言"


def rank2(rows):
    """消去主元，每行是一个模二整数位集。"""
    pivots = {}
    for value in rows:
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def topology(room, discard=False):
    """周长 40，时间与旧口切于 1、3、4，另在空间余弧上打点。"""
    axes0 = [-4, -3, -1, 0, 1, 3, 4]
    cuts = {5, 25}
    for center in range(room):
        radii = [4] if center == room - 1 else [1, 3, 4]
        if center != room-1:
            cuts.add(center*10)
        for d in radii:
            cuts.update([(center*10-d) % 40, (center*10+d) % 40])
    axes = [axes0]+[sorted(cuts)]*3
    verts = list(product(*axes))
    ix = {v: i for i, v in enumerate(verts)}
    nxt = [{x: seq[(j+1) % len(seq)] for j, x in enumerate(seq)}
           for seq in axes]

    def next_vertex(v, i):
        return v[:i]+(nxt[i][v[i]],)+v[i+1:]

    # 先标记所有四胞及其闭包。壳和给定记录均为所取四胞闭包的并。
    cells = [set(), set(), set()]
    for v in verts:
        if v[0] == axes0[-1]:
            continue
        x2 = [v[i]+nxt[i][v[i]] + (40 if nxt[i][v[i]] < v[i] else 0)
              for i in range(4)]
        ds = [min(abs((x-20*j+40) % 80-40) for x in x2[1:])
              for j in range(room)]
        h2 = max([abs(x2[0])]+ds[:-1])
        if not discard and max(ds) <= 8:
            cells[0].add(v)
        if 2 <= h2 <= 6:
            cells[1].add(v)
        if h2 <= 6:
            cells[2].add(v)

    def closure(cube):
        edges, faces = set(), set()
        for v in cube:
            for flags in product([0, 1], repeat=4):
                p = tuple(nxt[i][v[i]] if flags[i] else v[i] for i in range(4))
                dirs = [i for i, a in enumerate(flags) if not a]
                edges.update((p, i) for i in dirs)
                faces.update((p, i, j) for i, j in combinations(dirs, 2))
        return edges, faces

    fixed, _ = closure(cells[0])
    e1, f1 = closure(cells[1])
    e2, f2 = closure(cells[2])
    e1 -= fixed
    e2 -= fixed
    assert e1 <= e2 and f1 <= f2
    order = sorted(e1)+sorted(e2-e1)
    col = {e: i for i, e in enumerate(order)}

    def face_row(f):
        p, i, j = f
        row = 0
        for e in [(p, i), (next_vertex(p, i), j), (next_vertex(p, j), i), (p, j)]:
            if e not in fixed:
                row ^= 1 << col[e]
        return row

    def coboundary(edges):
        return rank2((1 << ix[v]) ^ (1 << ix[next_vertex(v, i)]) for v, i in edges)

    r1 = rank2(map(face_row, sorted(f1)))
    r2 = rank2(map(face_row, sorted(f2)))
    r3 = rank2(face_row(f) >> len(e1) for f in sorted(f2-f1))
    c = coboundary(fixed)
    dim1 = len(e1)-r1-coboundary(e1 | fixed)+c
    dim2 = len(e2)-r2-coboundary(e2 | fixed)+c
    return dim1, dim2, r2-r3-r1, len(e1), len(e2), r1, r2, r3


def shift(v, d, n=1):
    return v[:d]+(v[d]+n,)+v[d+1:]


def edges(size):
    for v in product(range(size+1), repeat=4):
        for j in range(4):
            if v[j] < size:
                yield (v, j)


def is_fixed(e, size):
    x, j = e
    return any(x[h] in (0, size) and h != j for h in (1, 2, 3))


def boundary(v, i, j, length=1):
    return [(v, i), (shift(v, i, length), j), (shift(v, j, length), i), (v, j)]


def geometry():
    """纵轴为 0，三套内点各错一格。"""
    n, r = 12, 4
    cuts = []
    for wall in range(3):
        rows = []
        for i in (1, 2, 3):
            offset = [0, 1, -1][(wall-(i-1)) % 3]
            rows.append({0, n, 4+offset, 8+offset})
        cuts.append(rows)
    walls = [set() for _ in range(3)]
    for e in edges(n):
        x, i = e
        if is_fixed(e, n):
            continue
        for w in range(3):
            if any(i != j and x[j] in cuts[w][j-1] for j in (1, 2, 3)):
                walls[w].add(e)
    triple = set.intersection(*walls)
    assert len(triple) == n*6*2**3
    assert all(i == 0 for _, i in triple)
    paths, connectors = {}, {}
    for v in product(range(0, n+1, r), repeat=4):
        for i in range(4):
            if v[i] == n:
                continue
            a = v
            p = []
            if i in (1, 2) and not is_fixed((v, i), n):
                target = min(cuts[i-1][2], key=lambda x: abs(v[3]-x))
            else:
                target = v[3]

            def extend(d, amount):
                nonlocal a
                for _ in range(abs(amount)):
                    step = 1 if amount > 0 else -1
                    old = a
                    a = shift(a, d, step)
                    p.append((old if step > 0 else a, d))

            extend(3, target-a[3])
            extend(i, r)
            if i != 3:
                extend(3, v[3]-a[3])
            assert a == shift(v, i, r)
            paths[v, i] = p
            for e0, (x, d) in enumerate(p):
                for y in (x, shift(x, d)):
                    # 可以在网端点任取一条包含它的短格路作连接。
                    if y not in connectors or e0 == 0 or y == v:
                        connectors[y] = (v, p)
    graph = set(e for path in paths.values() for e in path)
    raw = {e for e in graph if not is_fixed(e, n)}
    assert raw <= walls[0] & walls[1]
    extra = {e for e in raw if e[1] != 0}
    assert raw <= triple | extra
    assert all(x[0] % r == 0 for x, _ in extra)
    print("DU7/8  walls, pair, triple, net, added",
          *map(len, walls), len(walls[0] & walls[1]), len(triple), len(raw),
          len(extra-walls[2]))

    # 令相对号是一个随机点势，外加一根纵边缺陷。
    rng = np.random.default_rng(153)
    g = {v: int(rng.integers(2)) if not any(x in (0, n) for x in v[1:]) else 0
         for v in sorted(connectors)}
    defect = ((5, 4, 4, 4), 0)
    c = {(v, i): g[v] ^ g[shift(v, i)] ^ int((v, i) == defect) for v, i in graph}
    coarse = {e: sum(c[h] for h in p) % 2 for e, p in paths.items()}
    delta = {}
    for v in product(range(0, n+1, r), repeat=4):
        for i, j in combinations(range(4), 2):
            if v[i] < n and v[j] < n:
                delta[v, i, j] = sum(coarse[e] for e in boundary(v, i, j, r)) % 2
    assert sum(delta.values()) == 6
    # 沿 1 轴积分，同一轴上的链值设零。
    repair = {}
    for v, i in coarse:
        repair[v, i] = 0 if i == 1 else sum(
            delta[shift(v, 1, t-v[1]), min(i, 1), max(i, 1)]
            for t in range(0, v[1], r)) % 2
    assert sum(repair.values()) == 1
    assert all(not repair[e] for e in repair if is_fixed(e, n))
    zc = {e: coarse[e] ^ repair[e] for e in coarse}
    assert all(sum(zc[e] for e in boundary(v, i, j, r)) % 2 == 0 for v, i, j in delta)
    z0 = {e: (zc[tuple(a//r*r for a in e[0]), e[1]] if e[0][e[1]] % r == r-1 else 0)
          for e in graph}
    assert all(sum(z0[j] for j in p) % 2 == zc[e] for e, p in paths.items())
    phi = {}
    for v, (u, p) in connectors.items():
        if all(x % r == 0 for x in v) or any(x in (0, n) for x in v[1:]):
            phi[v] = 0
            continue
        phi[v] = 0
        for e in p:
            a, i = e
            b = shift(a, i)
            assert u in (a, b)
            u = a if u == b else b
            phi[v] ^= z0[e] ^ c[e]
            if u == v:
                break
        assert u == v
    count0 = sum(z0[e] ^ c[e] for e in graph)
    mismatches = {e for e in graph if c[e] ^ z0[e] ^ phi[e[0]] ^ phi[shift(*e)]}
    assert mismatches and all(e[1] == 0 and e[0][1:] == defect[0][1:] and
                              4 <= e[0][0] <= 7 for e in mismatches)
    print("DU15–18  coarse defects, repair, unmatched before/after",
          sum(delta.values()), sum(repair.values()), count0, len(mismatches))
    words = [(*w, sum(w) % 5) for w in product(range(5), repeat=3)]
    for j in range(4):
        assert len({w[:j]+w[j+1:] for w in words}) == len(words)
    print("DU9  three-coordinate unique words", len(words))



def qmul(x, y):
    x0, y0 = x[..., :1], y[..., :1]
    u, v = x[..., 1:], y[..., 1:]
    return np.concatenate((x0*y0-np.sum(u*v, axis=-1, keepdims=True),
                           x0*v+y0*u+np.cross(u, v)), axis=-1)


def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/np.pi)*v), axis=-1)


def convexity():
    """在一个 2 格四胞中列出所有自由边，检查固定树后的协方差型及二阶差。"""
    n = 2
    grid = list(edges(n))
    tree = set()
    for x in product(range(3), repeat=4):
        if 1 in x:
            j = x.index(1)
            tree.add((shift(x, j, -1), j))
    free = [e for e in grid if e not in tree]
    ix = {e: i for i, e in enumerate(free)}
    ixall = {e: i for i, e in enumerate(grid)}
    anchor = [e for e in free if e[0][e[1]] == 1 and e[0].count(1) == 1]
    anc = [ix[e] for e in anchor]
    rim = []
    for x in product(range(3), repeat=4):
        for i, j in combinations(range(4), 2):
            if x[i] < n and x[j] < n:
                rim.append(boundary(x, i, j))
    curl = np.zeros((len(rim), len(free)))
    for a, f in enumerate(rim):
        for e, sign in zip(f, [1, 1, -1, -1]):
            if e in ix:
                curl[a, ix[e]] = sign
    h = curl.T @ curl
    null = np.count_nonzero(np.linalg.eigvalsh(h) < 1e-9)
    assert null == 15 and len(anchor) == 32
    h[anc, anc] += 1
    gap = np.linalg.eigvalsh(h)[0]
    assert gap > .001
    rng = np.random.default_rng(2153)
    beta = 1e6
    x0 = rng.uniform(-.1, .1, size=(len(free), 3))
    ys = qexp(rng.uniform(-.009, .009, size=(len(anc), 5, 3))/np.sqrt(beta))
    assert np.linalg.norm(ys[:, :, None]-ys[:, None, :], axis=-1).max() <= .05/np.sqrt(beta)
    edge_ix = [ixall[e] for e in free]
    face_ix = np.array([[ixall[e] for e in f] for f in rim])
    inv = np.array([1., -1., -1., -1.])

    def energy(x):
        u = np.zeros((len(grid), 4))
        u[:, 0] = 1
        u[edge_ix] = qexp(x/np.sqrt(beta))
        p = u[face_ix]
        w = qmul(qmul(p[:, 0], p[:, 1]), qmul(p[:, 2]*inv, p[:, 3]*inv))
        w[:, 0] -= 1
        face = beta*.5*np.sum(w*w)
        delta = u[[ixall[e] for e in anchor]][:, None, :]-ys
        # 用一个小格中的五个等权点专门检验 DU21 的对数积分项。
        unary = -np.log(np.mean(np.exp(-beta*.5*np.sum(delta*delta, axis=2)), axis=1)).sum()
        jac = -2*np.log(np.sinc(np.linalg.norm(x, axis=1)/np.sqrt(beta)/np.pi)).sum()
        return face+unary+jac

    basis = np.linalg.eigh(h)[1]
    directions = [basis[:, 0, None]*np.array([.5, -.3, .9]),
                  basis[:, -1, None]*np.array([.1, .9, .1])]
    directions.extend(rng.normal(size=x0.shape) for _ in range(25))
    eps, err = .01, 0.
    for v in directions:
        v /= np.linalg.norm(v)
        value = (energy(x0+eps*v)+energy(x0-eps*v)-2*energy(x0))/eps**2
        err = max(err, abs(value-np.sum(v*(h @ v))))
        assert value >= .99*gap
    assert err < .002
    u = qexp(rng.normal(size=(len(anc), 3)))
    assert np.linalg.norm(qmul(u, ys[:, 1])-qmul(ys[:, 1], u)) > 1e-6
    a, b = u[:, None, :], ys
    bin_pair = lambda x: (np.exp(-np.sum((x-b)**2, axis=2))+
                           np.exp(-np.sum((x+b)**2, axis=2))).sum(axis=1)
    assert np.allclose(bin_pair(a), bin_pair(-a))
    print("DU20–22  free, anchors, null, min eigen, directional error",
          len(free), len(anc), null, f"{gap:.9f}", f"{err:.3g}")


def boundary_response():
    """积箱 Neumann 恒等式，另算一条紧区间链的四端积分比。"""
    z, weights = np.polynomial.legendre.leggauss(56)
    x, y = np.meshgrid(z, z)
    rho = np.outer(weights, weights)*np.exp(-(.8*x*x+.6*y*y-.7*x*y))
    rho /= rho.sum()
    ax, ay = 1.6*x-.7*y, 1.2*y-.7*x
    bx, by = np.pi/2, np.pi
    cx, cy = np.cos(bx*(1+x)), np.cos(by*(1+y))
    sx, sy = np.sin(bx*(1+x)), np.sin(by*(1+y))
    u = cx*cy+.3*cx
    ux, uy = -bx*sx*(cy+.3), -by*cx*sy
    uxx, uyy, uxy = -bx**2*u, -by**2*cx*cy, bx*by*sx*sy
    lx, ly = -uxx+ax*ux, -uyy+ay*uy
    wx, wy = .8, 1.5
    lhs = (lx+ly)*(wx*lx+wy*ly)
    rhs = wx*(uxx*uxx+uxy*uxy)+wy*(uyy*uyy+uxy*uxy)
    rhs += 1.6*wx*ux*ux+1.2*wy*uy*uy-.7*(wx+wy)*ux*uy
    error = abs(np.sum(rho*(lhs-rhs)))
    assert error < 1e-11

    mass, stiffness = .35, 2.1
    local = weights*np.exp(-mass*z*z/2)
    k = np.exp(-stiffness*.5*(z[:, None]-z[None, :])**2)
    def rim(t):
        return np.exp(-stiffness*.5*(z-t)**2)
    signals = []
    for sites in [2, 4, 8, 12, 24]:
        mat = np.diag(local) @ np.linalg.matrix_power(k*local, sites-1)

        def logz(a, b):
            return np.log(rim(a) @ mat @ rim(b))

        a, b, t = .3, -.1, 1e-3
        joint = rim(a)[:, None]*mat*rim(b)[None, :]
        joint /= joint.sum()
        deriv = stiffness**2*(z @ joint @ z-(joint @ z).sum()*(z @ joint).sum())
        finite = (logz(a+t, b+t)+logz(a-t, b-t)
                  -logz(a+t, b-t)-logz(a-t, b+t))/(4*t*t)
        assert abs(deriv-finite) < 2e-6
        signals.append(abs(logz(.8, -.9)+logz(-.7, .5)-logz(-.7, -.9)-logz(.8, .5)))
    assert all(x > y > 0 for x, y in zip(signals, signals[1:]))
    print("DU23–26  Neumann error, exchange log ratios",
          f"{error:.4g}", *(f"{s:.6g}" for s in signals))


def pair_swap():
    """符号对齐后只固定相对号。高端权不同，交换低组保留低组因子。"""
    tests = 0
    for c, correction, sign1, x1, x2 in product(range(8), repeat=5):
        sign2 = sign1 ^ c
        matched2 = sign2 ^ correction
        # 在对齐坐标中交换两个低位，第三位只作高侧。
        def swap(a, b):
            return ((a & 4) | (b & 3), (b & 4) | (a & 3))
        lo1, lo2 = swap(x1, x2)
        s1, s2 = swap(sign1, matched2)
        assert s1 ^ (s2 ^ correction) == c
        assert swap(s1, s2) == (sign1, matched2)
        assert swap(lo1, lo2) == (x1, x2)
        def weight(x, signs, j):
            low = (2, 3, 8, 5)[x & 3]
            high = ((1, 9), (7, 11))[j][x >> 2]
            return low*high*prod(1+((x ^ signs) >> d & 1) for d in range(3))
        assert weight(x1, sign1, 0)*weight(x2, matched2, 1) == (
            weight(lo1, s1, 0)*weight(lo2, s2, 1))
        tests += 1
    print("DU4  latent-sign pair swaps", tests)


def alternating():
    # 用共同号的真后验。三个读数各有自己的噪声，积核在非常数方向可直接对角化。
    k, m, lam = 11, 47, .002
    pi = np.full(k, 1/k)
    eye = np.eye(k)
    flat = np.broadcast_to(pi, (k, k))
    channels = [(1-a)*eye+a*flat for a in np.array([.2, .45, .8])*lam/m]
    for i, j in combinations(range(3), 2):
        singular = np.linalg.svd(channels[i].T @ channels[j], compute_uv=False)
        assert np.count_nonzero(singular >= 1-2*lam/m) == k
    composite = eye.copy()
    success = 1.
    for index in range(1500):
        kernel = channels[(index*index+index//5) % 3]
        composite = composite @ kernel @ kernel.T
        # 高置信事件为原号，每一步的读出和重抽都须留在号 0。
        success *= kernel[0, 0]**2
        assert 1-success <= 2*(index+1)*lam/m
    modes = np.linalg.svd(composite, compute_uv=False)
    assert modes[-1] >= 1-2*1500*lam/m
    print("DU32–34  1500 stages, min singular, no-error probability",
          f"{modes[-1]:.9f}", f"{success:.9f}")


def short_ring():
    """非均匀正基态。取中点状态或其八元轨道为报告，独算开闭两张联合表。"""
    n, gap = 64, .71
    v = np.sqrt(1+.59*np.cos(np.arange(n)*2*np.pi/(n//8)))
    v /= np.linalg.norm(v)
    ground = np.outer(v, v)
    heat = lambda t: 1+(n-1)*np.exp(-gap*t)
    c = np.log(heat(1)/heat(2))
    xeff = heat(1)**2/heat(2)
    w = lambda t: np.exp(c*t)*(ground+np.exp(-gap*t)*(np.eye(n)-ground))
    for d in (1/32, 1/2048, 1/131072):
        far, near = w(1-d), w(d)
        g = np.sqrt(np.diag(far))
        assert np.ptp(g) > .001
        u = w((1-d)/2)/g[:, None]
        assert np.max(np.abs(np.linalg.norm(u, axis=1)-1)) < 1e-12
        ratio = far/np.outer(g, g)
        assert ratio.min() >= 0 and ratio.max() < 1+1e-13
        real = near*far/xeff
        envelope = near*np.outer(g, g)/xeff
        excess = envelope.sum()-1
        bound = heat(1-d)/heat(1)-1
        assert 0 <= excess <= bound+1e-12
        assert 0 <= np.sum((1-ratio)*real) <= excess+1e-12
        pi = real.sum(axis=1)
        assert abs(pi.sum()-1) < 1e-12
        for nh in (1, 8):
            q = n//nh
            orbit = np.arange(n) % q
            group = np.eye(q)[orbit]
            collapse = group @ group.T/nh
            # 对每个中点轨道分别算两张表和其中端点的条件 TV。
            true, opened = [], []
            for s in range(q):
                t = w(d/2)[:, orbit == s]
                k = (t @ t.T)/xeff
                true.append(k*far)
                opened.append(k*np.outer(g, g)/(1+excess))
            true, opened = np.array(true), np.array(opened)
            assert np.max(np.abs(true.sum(axis=0)-real)) < 1e-12
            def residual(arr):
                x = group.T @ arr @ group
                prod = (x.sum(2)[:, :, None]*x.sum(1)[:, None, :]
                        /x.sum((1, 2))[:, None, None])
                return .5*np.abs(x-prod).sum()
            tv0, tv1 = residual(opened), residual(true)
            assert tv0 < 1e-12 and tv1 < 6*excess+1e-12
            b = collapse @ (u[:, :, None]*u[:, None, :]).reshape(n, -1)
            gram = b @ b.T
            distance = np.diag(gram)[:, None]+np.diag(gram)[None, :]-2*gram
            assert np.sum(real*distance) <= 4*excess+1e-11
            law = true.sum(2)
            cond = law/law.sum(1)[:, None]
            variance = np.sum(pi*np.diag(gram))-np.sum(law*(cond @ gram))
            assert -.0000001 <= variance <= 20*excess+1e-10
            # DU48 用所有矩阵方向的 Gram 压缩。开段给中点轨道后精确分离。
            diff = (2*np.diag(envelope.sum(1))-envelope-envelope.T
                    -np.diag(pi)+law.T @ cond)
            assert np.min(np.linalg.eigvalsh(gram @ diff @ gram)) > -1e-11
            centered = b-pi @ b
            cov = (np.sqrt(pi)[:, None]*centered)
            spectrum = np.linalg.eigvalsh(cov @ cov.T)
            assert np.count_nonzero(spectrum > 1e-10) == q-1
            assert spectrum[-1] <= np.exp(c)/xeff+1e-12
            entropy = -(law*np.log(cond)).sum()
            assert entropy >= np.log(nh)-1e-10
            print("DU36–42  d, orbit, envelope excess, closed TV, variance, rank, entropy",
                  f"{d:.5g}", nh, f"{excess:.6g}", f"{tv1:.6g}",
                  f"{variance:.6g}", q-1, f"{entropy:.7f}")


def cut_reflect():
    # 取非对称的正开段，直接按路径点乘算出交替拼接的迹。
    m = np.array([[.12, .55, .43], [.15, .03, .17], [.70, .04, .11]])
    values = []
    for j in (1, 2, 3):
        direct = sum(prod(m[x[2*k], x[2*k+1]]*m[x[(2*k+2) % (2*j)], x[2*k+1]]
                          for k in range(j)) for x in product(range(3), repeat=2*j))
        assert abs(direct-np.trace(np.linalg.matrix_power(m.T @ m, j))) < 1e-12
        values.append(direct**(1/(2*j)))
    for j in (7, 21, 40):
        values.append(np.trace(np.linalg.matrix_power(m.T @ m, j))**(1/(2*j)))
    assert all(y <= x+1e-13 for x, y in zip(values, values[1:]))
    op = np.linalg.norm(m, 2)
    assert abs(values[-1]-op) < 1e-8
    print("DU47–49  alternating trace roots, op", *(f"{s:.7f}" for s in values), f"{op:.7f}")


def old_results():
    """DO10、30–32 的非均匀小表和 DO33 的逐地址积分。"""
    rng = np.random.default_rng(1153)
    n, k = 9, 7
    p = np.arange(2, n+2, dtype=float)
    p /= p.sum()
    channel = rng.uniform(.72, 1.28, size=(n, k))
    channel /= channel.sum(1)[:, None]
    z = channel.max()/channel.min()
    prior = np.diag(p)-np.outer(p, p)
    for j in range(k):
        q = channel[:, j]*p/(p @ channel[:, j])
        c = np.diag(q)-np.outer(q, q)
        assert np.linalg.eigvalsh(c-prior/z).min() > -1e-12
        t = np.sort(q)[::-1][3:].sum()
        e = rng.normal(size=(n, n))
        e = e.T @ e
        e *= .119*t/np.trace(e)
        assert np.count_nonzero(np.linalg.eigvalsh(np.diag(q)-8*e) > 0) >= 4
    # 三面值各有四种可能。第 2、3 次地址只读历次实值。
    atoms = np.array(list(product(range(4), repeat=5)))
    target = 0.
    for side in (0, 1):
        weights = 1+rng.random(len(atoms))+side*(atoms[:, 2] == atoms[:, 4])
        weights /= weights.sum()
        records = np.zeros((4, 4, 4))
        for x, w in zip(atoms, weights):
            a = x[0]
            b = x[1+a % 2]
            records[a, b, x[3+(a+b) % 2]] += w
        for a, b, value in product(range(4), repeat=3):
            mask = ((atoms[:, 0] == a) & (atoms[:, 1+a % 2] == b)
                    & (atoms[:, 3+(a+b) % 2] == value))
            target = max(target, abs(weights[mask].sum()-records[a, b, value]))
    assert target < 1e-14
    print("DO10/30–33  posterior columns, adaptive record error", k, f"{target:.4g}")


def remote_arc():
    # 非均匀的正转移，保留远处一段两端的完整联合分布。
    # 段内给两端后的核完全相同，端点 TV 就是整段的 TV。
    n, gap = 13, .83
    v = np.sqrt(np.arange(1, n+1, dtype=float))
    v /= np.linalg.norm(v)
    p = np.outer(v, v)
    heat = lambda t: 1+(n-1)*np.exp(-gap*t)
    ce = np.log(heat(1)/heat(2))
    xeff = heat(1)**2/heat(2)
    w = lambda t: np.exp(ce*t)*(p+np.exp(-gap*t)*(np.eye(n)-p))
    errors = []
    for d in (1/16, 1/256, 1/4096):
        a, s = 3/16, 1-d-6/16
        near, far, mid = w(d), w(1-d), w(s)
        g = np.sqrt(np.diag(far))
        gs = np.sqrt(np.diag(w(2*a)))
        val = g/gs
        vs = w(a)/gs[:, None]
        r2 = np.sum((vs[:, None, :]-vs[None, :, :])**2, axis=2)
        estim = np.sum(near*np.outer(gs, gs)*r2)
        budget = 2*(np.exp(ce*d)*np.trace(w(2*a))-np.trace(w(2*a+d)))
        assert 0 < estim <= budget+1e-11
        for x, y in product(range(n), repeat=2):
            assert abs(val[x]-val[y])**2 <= np.exp(ce*s)*r2[x, y]+1e-12
        raw = np.einsum("xi,yj,ij->xyij", w(a), w(a), mid)
        assert np.max(np.abs(raw.sum((2, 3))-far)) < 1e-12
        probs = raw/far[:, :, None, None]
        diag = probs[np.arange(n), np.arange(n)]
        diff = .5*np.abs(probs-diag[:, None, :, :]).sum((2, 3))
        diff2 = .5*np.abs(diag[:, None, :, :]-diag[None, :, :, :]).sum((2, 3))
        assert np.max(np.outer(val, val)*(diff**2+diff2**2)
                      -20*np.exp(ce*s)*r2) < 1e-11
        # 只报近段的中点，比较真实远弧条件核。
        joint = np.einsum("hx,hy,xy->hxy", w(d/2), w(d/2), far)/xeff
        assert abs(joint.sum()-1) < 1e-12
        post = np.einsum("hxy,xyij->hij", joint, probs)/joint.sum((1, 2))[:, None, None]
        tv = .5*np.abs(post[:, None, None]-probs).sum((3, 4))
        errors.append(np.sum(joint*tv**2))
    assert errors[0] > errors[1] > errors[2] > 0
    print("DU44–46  posterior TV squared", *(f"{e:.7g}" for e in errors))


def main():
    for room, expected in enumerate([0, 0, 7, 0], 1):
        row = topology(room)
        assert row[:3] == (expected, expected, 0)
        print("DU13  room", room, *row)
    row = topology(1, True)
    assert row[:3] == (6, 3, 3)
    print("DU13  first room without retained wall", *row)
    geometry()
    convexity()
    boundary_response()
    pair_swap()
    alternating()
    short_ring()
    remote_arc()
    cut_reflect()
    old_results()
    print("DU finite checks passed")


if __name__ == "__main__":
    main()

