"""第137轮的有限代数核验。只用 NumPy。没有采样外部历史或回写文件。"""

from itertools import combinations, product
from math import exp, log, pi, sqrt
from pathlib import Path
import re

import numpy as np


def close(x, y, tol=4e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def kl(p, q):
    p, q = np.broadcast_arrays(p, q)
    nz = p > 0
    assert (q[nz] > 0).all()
    return float(np.sum(p[nz] * np.log(p[nz] / q[nz])))


def links():
    here = Path(__file__).resolve().parent
    doc = (here / "README.md").read_text(encoding="utf-8")
    deps = set(re.findall(r"\]\(([^)]+)\)", doc))
    missing = [s for s in deps if "://" not in s and not (here / s.split("#")[0]).is_file()]
    assert not missing, missing
    tags = re.findall(r"\\tag\{SW([0-9]+[a-z]?)\}", doc)
    assert tags == list(map(str, range(1,26))) + ["25a","25b","25c","25d","25e"] + list(map(str,range(26,38)))
    print(f"相对依赖 {len(deps)} 个，顺序编号 {len(tags)} 条")


def finite_transfer():
    # 真实半移、四分之一移、额外中心位和非齐次的两类点。
    states = list(product(range(4), range(2), range(2)))
    n = len(states)
    U = np.array([states.index(((i+2) % 4, c, j)) for i, c, j in states])
    V = np.array([states.index(((i+1) % 4, c, j)) for i, c, j in states])
    Z = np.array([states.index((i, 1-c, j)) for i, c, j in states])
    close(V[V], U)
    group = [U, V, V[U], V[Z], V[U[Z]]]
    H = np.zeros((n, n))
    for r, (i, c, j) in enumerate(states):
        H[r, V[r]] = H[r, V[U[r]]] = [0.007, 0.023][j]
        H[r, Z[r]] = 0.005
        H[r, states.index((i, c, 1-j))] = 0.003
        H[r, r] = 1 - H[r].sum()
    H = 0.998 * H + 0.002 / n
    close(H, H.T)
    assert H.min() > 0 and np.linalg.eigvalsh(H).min() > 0
    R, b, s = 32, 4, 16
    T = [np.linalg.matrix_power(H, i) for i in range(2 * R + 1)]
    D = [(t - t[U]) / 2 for t in T]
    K, M = np.trace(T[R]), np.trace(D[R])
    psi = D[(R-b)//2]
    close(psi @ psi.T, D[R-b])
    u = np.linalg.norm(psi, axis=1)
    v = psi / u[:, None]
    A = u @ T[b] @ u
    pos = np.maximum(D[R-b], 0)
    N = np.sum(T[b] * pos)
    assert M <= N <= A <= np.trace(D[R-b])
    P = [T[b-i] @ psi / (T[b-i] @ u)[:, None] for i in range(b+1)]
    for i in range(b):
        step = H * (T[b-i-1] @ u)[None, :] / (T[b-i] @ u)[:, None]
        close(step @ P[i+1], P[i])
    for g in group[1:]:
        close(np.sum(v * v[g], axis=1), 0)
        close(v[g[g]], -v)
    dist2 = [np.sum((v[:, None, :] - p[None, :, :])**2, axis=-1) for p in P]
    # 以每个首点为条件，完全求和其余路径，检查全部 8 个网格和 12 个覆盖关系。
    grids = [(0,) + mid + (b,) for r in range(b)
             for mid in combinations(range(1, b), r)]
    edrift, wt, cases = 0., np.zeros(len(group)), 0
    for x in range(n):
        weights = {}
        for mesh in grids:
            idx = [x] + list(np.ogrid[tuple(slice(n) for _ in mesh[1:])])
            den = u[x] * u[idx[-1]] / A
            drift = dist2[0][x, x]
            ratios = np.zeros((len(group),) + (n,)*(len(mesh)-1))
            for i, (l, t) in enumerate(zip(mesh, mesh[1:])):
                a, z = idx[i], idx[i+1]
                h = T[t-l][a, z]
                den = den * h
                drift = np.maximum(drift, dist2[t][x, z])
                for j, g in enumerate(group):
                    ratios[j] += T[t-l][a, g[z]] / h
            weights[mesh] = ratios * (den * (drift <= .04))[None, ...]
            if len(mesh) == b+1:
                edrift += np.sum(den * drift)
            if len(mesh) == 2:
                wt += weights[mesh].sum(axis=1)
        for fine in grids:
            for j in range(1, len(fine)-1):
                coarse = fine[:j] + fine[j+1:]
                gap = weights[coarse] - weights[fine].sum(axis=j)
                assert gap.min() >= -1e-13
                cases += gap.size
    assert edrift <= 8*(1-M/A) + 1e-11 and wt.max() <= 8*(1-M/A) + 1e-11
    # 费舍尔方向的二矩及两片联合密度。单片与两片之间不交换分母。
    F = P[b//2]
    tmid = np.diag(T[2] @ pos @ T[2]) / N
    close(tmid.sum(), 1)
    assert np.linalg.eigvalsh(D[R]/N - F.T @ (F * tmid[:, None])).min() > -1e-12
    x, y, yp, z = np.ogrid[:n, :n, :n, :n]
    base = H[x,y] * T[2][y,yp] * H[yp,z]
    sel = base * pos[x,z] / N
    qstar = T[2] * (H @ pos @ H) / N
    q0 = T[2] * T[R-2] / K
    bridge = base / T[b][x,z]
    close(sel.sum(axis=(0,3)), qstar)
    close(bridge.sum(axis=(1,2)), 1)
    close(q0.sum(), 1)
    good = (H[x,U[y]] <= H[x,y]/2) & (H[yp,U[z]] <= H[yp,z]/2)
    bound = 16 * np.sqrt(np.diag(D[1])[x]*np.diag(D[1])[y]
                         * np.diag(D[1])[yp]*np.diag(D[1])[z])
    assert np.all((H[x,y]*H[yp,z])[good] <= bound[good] + 1e-12)
    for g in group:
        target = H[g[x],y]*T[2][y,yp]*H[yp,g[z]]/T[b][g[x],g[z]]
        close(target / bridge, H[g[x],y]/H[x,y] * H[yp,g[z]]/H[yp,z])

    # ST26 及沿真实原桥内缩。逐个 d 完全枚举两个锚片、两个新读数。
    f = np.maximum(1-T[s][:,U]/T[s], 0)
    m0 = np.sum(f**2 * T[s]**2)/K
    close(m0, 2*M/K)
    out = []
    for d in (1, 2, 3, 4):
        u0 = s-2*d
        fp = np.maximum(1-T[u0][:,U]/T[u0], 0)
        mass = T[s][x,z]*T[d][x,y]*T[u0][y,yp]*T[d][yp,z]/K
        close(mass.sum(), 1)
        fx, fy = f[x,z], fp[y,yp]
        m1 = np.sum(mass*fy**2)
        var = np.sum(mass*(fx-fy)**2)
        assert var <= m1-m0 + 1e-13
        assert (T[d] @ (fp*T[u0]) @ T[d] - f*T[s]).min() > -1e-13
        tau = mass * fx**2 / m0
        taup = mass * fy**2 / m1
        tv = .5*np.sum(abs(tau-taup))
        assert tv <= sqrt(var/m0) + 1e-12
        py, qy = tau.sum(axis=(0,3)), mass.sum(axis=(0,3))
        cost = kl(py, qy)
        assert cost <= -log(m0) + 1e-14
        phi = fp**2 + m0
        assert cost >= np.sum(py*np.log(phi)) - log(np.sum(qy*phi)) - 1e-12
        for p, q in ((py, qy), (py.T, qy.T)):
            ap, aq = p.sum(axis=1), q.sum(axis=1)
            close(cost, kl(ap, aq) + sum(ap[i]*kl(p[i]/ap[i], q[i]/aq[i])
                                         for i in range(n)))
        out.append([m1/m0, tv, cost])

    # 独立核验 MX43、MX46、MX48、MX50 的塔律和对径消元。
    vs = D[s//2] / np.sqrt(np.diag(D[s]))[:, None]
    def sand(a, z):
        return np.einsum("ia,ak,aj->ijk", T[a], vs, T[z], optimize=True)
    def norm2(table, gap):
        return np.sum(T[gap] * T[R-gap] * np.sum(table**2, axis=-1)) / K
    G = sand(8, 8)/T[16][:,:,None]
    g2 = norm2(G, 16)
    assert 2*M*M/np.trace(D[s])/K <= g2 <= 2*np.trace(D[8])/K
    for g in group[1:]:
        Gg = G[g[:, None],g[None, :]]
        close(np.sum((G-Gg)**2, axis=-1), 2*np.sum(G**2, axis=-1))
    for shift in range(5):
        j = 8-shift
        Vq = sand(j,j)/T[2*j][:,:,None]
        numer = Vq*T[2*j][:,:,None]
        outer = np.einsum("ai,ijk,jz->azk", T[shift], numer, T[shift], optimize=True)
        close(outer/T[16][:,:,None], G)
        bar = np.einsum("ijk,jz->izk", numer, T[2*shift], optimize=True)
        bar /= T[16][:,:,None]
        close(bar, sand(j,8+shift)/T[16][:,:,None])
        close(norm2(bar-G, 16), np.sum((sand(j,8+shift)-sand(8,8))**2)/K)
        assert norm2(Vq, 2*j) + 1e-12 >= max(g2, norm2(bar, 16))
        if shift:
            four = T[2*j][x,z]*T[shift][x,y]*T[s][y,yp]*T[shift][yp,z]/K
            close(four.sum(), 1)
            for g in group:
                changed = four * (T[shift][g[x],y] / T[shift][x,y])
                changed *= (T[shift][yp,g[z]] / T[shift][yp,z])
                close(changed.sum(axis=(1,2)), four.sum(axis=(1,2)))
    print(f"离散热核 {n} 点，细分条件不等式 {cases} 项，"
          f"漂移 {edrift:.6g} ≤ {8*(1-M/A):.6g}，MX43/46/48/50 通过")
    print("内缩 d=1..4 的接受率比、TV、两片 KL")
    print(np.round(out, 6))


def cuts_and_forces():
    # 一条双股有限链，端点读奇差。m_f 为两相邻边对任意交换后的最小值。
    a = np.array(list(product((-1., 1.), repeat=8))).reshape(-1, 4, 2)
    dot = np.sum(a[:, :-1]*a[:, 1:], axis=2)
    alt = np.sum(a[:, :-1]*a[:, 1:, ::-1], axis=2)
    val = a[:, :, 0] - a[:, :, 1]
    w = np.exp(.72*dot.sum(axis=1))*abs(val[:, 0]*val[:, -1])
    w /= w.sum()
    closed = np.exp(.72*(np.minimum(dot, alt)-dot))
    d = 1 - np.prod(1-closed, axis=1)
    finite = d < 1
    assert np.all(closed[finite].sum(axis=1) <= -np.log1p(-d[finite]) + 1e-12)
    close(w@d, 1-w@np.sign(val[:, 0]*val[:, -1]))
    cut_rate = w @ d

    # S³ 的一个坐标服从 2 sqrt(1-t²)/π，使用第二类 Chebyshev 求积。
    n = 96
    angle = pi*np.arange(1, n+1)/(n+1)
    t, mass = np.cos(angle), 2*np.sin(angle)**2/(n+1)
    F, G = np.array([-4., 1.4, 5.2]), np.array([-3.1, -.3, 3.])
    coef = np.array([.18, .29, .53])
    def density(h):
        un = np.exp(h[:,None]*t)
        z = un @ mass
        return un * mass / z[:, None], coef/z
    u, c = density(F)
    v, cp = density(G)
    p, q = coef@u, coef@v
    joint = sum(w*kl(ui, vi) for w, ui, vi in zip(coef, u, v))
    assert kl(p, q) <= joint <= (coef@(F-G)**2)/8 + 1e-12
    y, w = np.polynomial.legendre.leggauss(32)
    grid = ((1+y)*t[:,None,None] + (1-y)*t[None,:,None])/2
    def force(h, a):
        x = np.exp(grid[..., None]*h) * a
        return (x@h)/x.sum(axis=-1)
    gamma = force(F,c) - force(G,cp)
    integral = (gamma @ w)*(t[:,None]-t)/2
    logratio = np.log(p/q)
    close(integral, logratio[:,None]-logratio, 2e-9)
    upper = (p @ integral**2 @ q)/2
    assert kl(p,q) <= upper + 1e-12
    print(f"面交换不连通率 {cut_rate:.6g}，"
          f"六钉混合 KL {kl(p,q):.6g}，耦合上端 {joint:.6g}，后验上端 {upper:.6g}")


def qmul(x, y):
    a, b, u, v = x[..., :1], y[..., :1], x[..., 1:], y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(axis=-1, keepdims=True),
                           a*v+b*u+np.cross(u,v)), axis=-1)


def qinv(x):
    return x * np.array([1, -1, -1, -1])


def qexp(x):
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/pi)*x), axis=-1)


def box_check():
    # 4^4 顶点的开盒，非交换面和线性旋度取完全相同的方向。
    n = 4
    points = list(product(range(n), repeat=4))
    ix = {x:i for i,x in enumerate(points)}
    def plus(x, i):
        return x[:i] + (x[i]+1,) + x[i+1:]
    edges = [(x,i) for x in points for i in range(4) if x[i]<n-1]
    ei = {e:i for i,e in enumerate(edges)}
    cells = [(x,i,j) for x in points for i,j in combinations(range(4),2)
             if x[i] < n-1 and x[j] < n-1]
    rims = np.array([[ei[x,i], ei[plus(x,i),j], ei[plus(x,j),i], ei[x,j]]
                     for x,i,j in cells])
    endpoints = np.array([[ix[x],ix[plus(x,i)]] for x,i in edges])
    nv, ne, nf = len(points),len(edges),len(cells)
    d0 = np.zeros((ne,nv))
    d0[np.arange(ne)[:,None],endpoints] = [-1.,1.]
    d1 = np.zeros((nf,ne))
    d1[np.arange(nf)[:,None],rims] = [1.,1.,-1.,-1.]
    close(d1 @ d0, 0)
    inside = np.array([min(x)>0 and max(x)<n-1 for x in points])
    boundary = ~inside[endpoints].any(axis=1)
    obs = rims[cells.index(((1,1,1,1),0,1))]
    assert inside[endpoints[obs]].all()
    def tree(priority):
        parent = list(range(nv))
        def root(x):
            while x != parent[x]:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        used = np.zeros(ne, dtype=bool)
        for i in list(np.flatnonzero(boundary)) + list(priority):
            a,b = map(root,endpoints[i])
            if a != b:
                used[i] = True
                parent[a] = b
        assert used.sum() == nv-1
        assert (used & ~boundary).sum() == inside.sum()
        return used
    ta = tree(list(obs) + list(range(ne)))
    tb = tree(range(ne-1,-1,-1))
    assert np.any(ta != tb)
    rng = np.random.default_rng(137)
    data = np.zeros((ne,3))
    data[boundary & ~ta] = rng.normal(size=((boundary & ~ta).sum(), 3))
    def solve(t):
        free = np.flatnonzero(~(boundary | t))
        C = d1[:,free]
        K = C.T @ C
        ev = np.linalg.eigvalsh(K)
        assert ev[0] > n**-20 and ev[-1] <= 24
        cov = np.linalg.inv(K)
        a = data.copy()
        a[free] = -cov @ C.T @ (d1 @ a)
        close(C.T @ (d1 @ a), 0)
        return free, cov, a
    free, cov, a = solve(ta)
    _, _, b = solve(tb)
    m = d1 @ a
    close(m, d1 @ b)
    assert np.linalg.norm(a-b) > .01
    # 全部非树旋度上的正交分解与删面行列式。
    allcols = d1[:,~ta]
    Kall = allcols.T @ allcols
    covall = np.linalg.inv(Kall)
    P = allcols @ covall @ allcols.T - d1[:,free] @ cov @ d1[:,free].T
    close(P @ P, P)
    close(P @ m, m)
    rank = np.count_nonzero(boundary & ~ta)
    close(np.trace(P), rank)
    eig = np.linalg.eigvalsh(Kall)
    assert eig[0] > n**-20 and eig[-1] <= 24
    penalty = np.diag(boundary[~ta].astype(float))
    ratio = np.linalg.slogdet(Kall + penalty)[1]-np.linalg.slogdet(Kall)[1]
    assert 0 < ratio <= rank*log(1+1/eig[0])
    # 去梯度、局部化、重新固定树规、选中坐标上的高斯平移成本。
    grad = d0[:,1:]
    aperp = a-grad @ np.linalg.solve(grad.T @ grad, grad.T @ a)
    close(d0.T @ aperp, 0)
    close(d1 @ aperp, m)
    assert 4*np.sin(pi/(2*n))**2 * np.sum(aperp**2) <= np.sum(m**2)
    h1 = aperp * inside[endpoints].all(axis=1)[:,None]
    gain = d0[:,inside]
    fixed = ta & ~boundary
    h2 = h1 - gain @ np.linalg.solve(gain[fixed], h1[fixed])
    close(d1 @ h1, d1 @ h2)
    close(h2[ta | boundary], 0)
    close(h2[obs], a[obs])
    chosen = np.flatnonzero(np.isin(free, obs))
    assert len(chosen) == 1
    shift = np.sum(a[free[chosen]]**2)/cov[chosen[0],chosen[0]]
    fullshift = np.sum((d1 @ h2)**2)
    assert 0 < shift <= fullshift + 1e-12

    def faces(u):
        p0,p1,p2,p3 = (u[i] for i in rims.T)
        return qmul(qmul(p0,p1),qmul(qinv(p2),qinv(p3)))
    unit = np.array([1.,0.,0.,0.])
    def S(u):
        return .5*np.sum((faces(u)-unit)**2)
    z = rng.normal(size=(ne,3))
    z[ta] = 0
    quad = .5*np.sum((d1 @ z)**2)
    errors = [abs(beta*S(qexp(z/sqrt(beta)))-quad) for beta in (1.e6,1.e9,1.e12)]
    assert errors[2]<.1*errors[1]<.01*errors[0]
    field = qexp(z*.3)
    gauges = qexp(rng.normal(size=(nv,3)))
    transformed = qmul(qmul(gauges[endpoints[:,0]], field), qinv(gauges[endpoints[:,1]]))
    close(faces(transformed)[:,0], faces(field)[:,0])
    # 对一根内部原边，以四个坐标方向直接恢复六钉合力。
    idx = obs[0]
    touching = np.flatnonzero(d1[:,idx])
    assert len(touching)==6
    def energy(y):
        f = field.copy()
        f[idx]=y
        return faces(f)[touching,0]
    staples = np.array([energy(y) for y in np.eye(4)]).T
    close(np.linalg.norm(staples,axis=1),1.)
    for _ in range(8):
        y = qexp(rng.normal(size=3))
        close(energy(y),staples @ y)
    print(f"开盒 {nv} 点 {ne} 边 {nf} 面，边界余秩 {rank}，"
          f"平移费用 {shift:.6g} ≤ {fullshift:.6g}，四元数二次近似误差 {errors[-1]:.3g}")


def adaptive_check():
    # 按前值选取不同的第二、三位置。枚举整组丢失标签和观测，检查逆向替换。
    states = np.array(list(product((-1,1), repeat=8)))
    prob = np.prod(.5 + .04*states[:, :1]*states[:,1:], axis=1)/2
    close(prob.sum(), 1)
    info = 0.
    for i in range(1,8):
        a = np.delete(states, i, axis=1)
        _,inv = np.unique(a, axis=0, return_inverse=True)
        q = np.bincount(inv, weights=prob)
        info = max(info,kl(prob, q[inv]/2))
    report = np.zeros((2,2,2,2))
    for row,p in zip(states,prob):
        x = ((row+1)//2).astype(int)
        i = x[1]
        j = x[2+i]
        k = x[4+2*i+j]
        report[x[0],i,j,k] += p
    tv = .5*np.abs(report-1/16).sum()
    assert tv <= 3*sqrt(info/2)
    assert kl(2*report[1], report.sum(axis=0)) <= (1+log(2))*tv + 1e-13
    # 抽去禁带使用的树计数。这里用缩小的整数，仍保持各级扩张禁带互斥。
    levels = [2**j for j in range(4,90,12)]
    coords = [0,3*levels[0],25*levels[2],2*levels[3],7*levels[5],4*levels[6]]
    lengths = [b-a for a,b in combinations(coords,2)]
    gaps = np.diff(np.array(coords,dtype=object))
    hit = 0
    for L in levels:
        if any(L<r<=40*L for r in lengths):
            assert any(L/len(coords)<r<=40*L for r in gaps)
            hit += 1
    assert hit <= len(coords)-1
    print(f"自适应逆向替换 TV {tv:.6g} ≤ {3*sqrt(info/2):.6g}，禁带计数 {hit}")


def operator_check():
    # 立方盒底面生根的森林。检验顶面最后一根竖边也能从共同边界比较。
    rng = np.random.default_rng(138)
    l = 5
    one = np.array([1.,0.,0.,0.])
    edges = {}
    chords = []
    for x in product(range(l+1),repeat=3):
        for i in range(3):
            if x[i]==l:
                continue
            boundary = any(x[j] in (0,l) for j in range(3) if j!=i)
            tree = not boundary and i==0 and x[0]!=l-1
            edges[x,i] = one if tree else qexp(rng.normal(size=3)*.035)
            if not (tree or boundary):
                chords.append((x,i))
    def path(x, segments):
        coord = list(x)
        z = one
        for i,dist in segments:
            for _ in range(abs(dist)):
                if dist<0:
                    coord[i] -= 1
                val = edges[tuple(coord),i]
                z = qmul(z,val if dist>0 else qinv(val))
                if dist>0:
                    coord[i] += 1
        return z,tuple(coord)
    costs = {}
    for x in product(range(l+1),repeat=3):
        for i,j in combinations(range(3),2):
            if max(x[i],x[j])<l:
                p,_ = path(x,[(i,1),(j,1),(i,-1),(j,-1)])
                costs[x,i,j] = np.sum((p-one)**2)
    used = {p:0 for p in costs}
    total = 0.
    for x,i in chords:
        u,v,w = x
        if i:
            segments = [(0,-u),(i,1),(0,u)]
            rectangles = [((a,v,w),0,i) for a in range(u)]
        else:
            assert u==l-1
            segments = [(0,-u),(1,-v),(0,l),(1,v)]
            rectangles = [((a,b,w),0,1) for a in range(l) for b in range(v)]
        base,end = path(x,segments)
        assert end==x[:i]+(x[i]+1,)+x[i+1:]
        gap = np.sum((base-edges[x,i])**2)
        assert gap <= len(rectangles)*sum(costs[p] for p in rectangles) + 1e-12
        total += gap
        for p in rectangles:
            used[p]+=1
    assert max(used.values()) <= 2*l
    assert total <= 2*l**3*sum(costs.values())

    # 中央真核的非对角插入。g 是树规自由度，a 是弦边，x 是共同外部。
    g,a,x,d,t = 2,3,2,3,3
    n = a*x
    P = np.kron(np.ones((g,1))/sqrt(g),np.eye(n))
    R = rng.random((n,n))
    R = R @ R.T + 2*np.eye(n)
    R /= np.linalg.eigvalsh(R)[-1]
    good = R*(rng.random((n,n))>.14)
    Q = np.linalg.matrix_power(R,t-1)
    T = Q@R
    kept = Q@good
    jointK = T@T
    K = np.sum(jointK**2)
    A = rng.normal(size=(g*a*d,g*a*d))+1j*rng.normal(size=(g*a*d,g*a*d))
    A /= np.linalg.norm(A,ord=2)
    def lift(U):
        return np.kron(U,np.eye(d))
    # 将辅助矩阵放在最后一个张量位置。
    Aall = np.einsum("iajb,xy->ixajyb",A.reshape(g*a,d,g*a,d),np.eye(x))
    Aall = Aall.reshape(g*n*d,g*n*d)
    Pe = np.kron(np.ones((g,1))/sqrt(g),np.eye(a*d))
    A0 = (Pe.T@A@Pe).reshape(a,d,a,d)
    lifted = lift(P@kept@P.T)
    site = lift(P).T@lifted@Aall@lifted.T@lift(P)
    den = np.zeros((n,n,x))
    val = np.zeros((n,n,x,d,d),dtype=complex)
    for y,z,b in product(range(n),range(n),range(x)):
        den[y,z,b] = R[y,b::x]@R[z,b::x]
        val[y,z,b] = np.einsum("i,iajb,j->ab",good[y,b::x],A0,good[z,b::x])/den[y,z,b]
    law = np.einsum("uv,ui,ijb,jv->uvijb",jointK,Q,den,Q)/K
    close(law.sum(),1)
    walls = law.sum(axis=(2,3,4))
    local = law.sum(axis=(0,1))
    close(walls,jointK**2/K)
    m = np.einsum("uvijb,ijbcd->ucvd",law,val,optimize=True)/walls[:,None,:,None]
    close(site,(m*jointK[:,None,:,None]).reshape(n*d,n*d))
    mean = np.einsum("ijb,ijbcd->cd",local,val)
    info = kl(law,walls[:,:,None,None,None]*local)
    bound = np.linalg.norm(val,ord=2,axis=(-2,-1)).max()*sqrt(2*K*info)
    err = np.linalg.norm(site-np.kron(jointK,mean),ord=2)
    assert err <= bound + 1e-12
    bad = T-kept
    assert np.sum(bad**2) <= np.sum(bad*T)+1e-12
    print(f"盒内弦边 {len(chords)} 根，最大矩形面重数 {max(used.values())}，"
          f"非对角夹核偏差 {err:.6g} ≤ {bound:.6g}")
    # 用同一个有限热核检查 SW25c 里的根密度替换及带辅助矩阵的代换恒等式。
    square = T.reshape(a,x,n)**2
    base = square.sum(axis=0)
    qs = square.sum(axis=2)/base.sum(axis=1)
    ref = qs[:,:,None]*base
    hat = np.sqrt(ref.reshape(n,n))
    chi = np.linalg.norm(T-hat)
    assert chi**2 <= kl(square,ref)+1e-12
    # 给同片余量 x 后由远墙 Y 的一位筛选，检查 SW25d 的条件费用。
    acc = np.linspace(.11,.83,n)
    selected = square @ acc
    ordinary = square.sum(axis=2)
    posterior = selected/selected.sum(axis=0)
    end_cost = np.sum(selected*np.log(posterior/qs))
    close(end_cost,kl(selected,ordinary)-kl(selected.sum(axis=0),ordinary.sum(axis=0)))
    assert 0 <= end_cost <= kl(square,ref)+1e-12
    Aeff = lift(P).T@Aall@lift(P)
    mult = np.zeros_like(Aeff)
    for j in range(x):
        value = np.einsum("i,iajb,j->ab",np.sqrt(qs[:,j]),A0,np.sqrt(qs[:,j]))
        assert np.linalg.norm(value,ord=2) <= 1+1e-12
        for i in range(a):
            index = (i*x+j)*d
            mult[index:index+d,index:index+d] = value
    close(lift(hat.T)@(Aeff-mult)@lift(hat),0)
    score = np.linalg.norm(lift(T)@(Aeff-mult)@lift(T),ord=2)
    assert score <= 2*(2+chi)*chi + 1e-12
    norm = np.sum(T**2)
    def reduced(kernel):
        w = kernel.reshape(a,x,n)
        return np.einsum("ixy,jxy->ij",w,w)/norm
    omega = np.sqrt(qs)@np.diag(base.sum(axis=1)/norm)@np.sqrt(qs).T
    close(reduced(hat),omega)
    assert np.linalg.norm(reduced(T)-omega,ord="nuc") <= 2*chi/sqrt(norm)+1e-12
    close(np.trace(omega),1.)
    print(f"根密度替换误差平方 {chi**2:.6g} ≤ {kl(square,ref):.6g}，"
          f"非对角代换偏差 {score:.6g}")


def slice_check():
    # 边长四格的 3+1 维开盒，先在原空间边、时间键上构造完整精度。
    l,T,t = 4,4,2
    vs = list(product(range(l+1),repeat=3))
    inside = [x for x in vs if min(x)>0 and max(x)<l]
    def plus(x,i,step=1):
        return x[:i]+(x[i]+step,)+x[i+1:]
    es = [(x,i) for x in vs for i in range(3) if x[i]<l]
    free = [e for e in es if e[0] in inside or plus(*e) in inside]
    boundary = [e for e in es if e not in free]
    ps = [(x,i,j) for x in vs for i,j in combinations(range(3),2)
          if max(x[i],x[j])<l]
    curl = np.zeros((len(ps),len(es)))
    for row,(x,i,j) in enumerate(ps):
        for e,sign in [((x,i),1),((plus(x,i),j),1),((plus(x,j),i),-1),((x,j),-1)]:
            curl[row,es.index(e)] = sign
    d1 = curl[:,[es.index(e) for e in free]]
    db = curl[:,[es.index(e) for e in boundary]]
    d0 = np.zeros((len(free),len(inside)))
    for row,(x,i) in enumerate(free):
        for y,sign in ((x,-1),(plus(x,i),1)):
            if y in inside:
                d0[row,inside.index(y)]=sign
    close(d1@d0,0)
    L = d1.T@d1
    P = np.eye(len(free))-d0@np.linalg.solve(d0.T@d0,d0.T)
    lam,V = np.linalg.eigh(L)
    V,lam = V[:,lam>1e-10],lam[lam>1e-10]
    close(V@V.T,P)
    assert np.linalg.eigvalsh(L+d0@d0.T)[0] >= 4*np.sin(pi/(2*l))**2-1e-10
    # 改接顶面下方一根边，外部森林不经过中心点。
    tree = [(plus(x,0,-1),0) if x!=(3,2,2) else (x,0) for x in inside]
    chords = [e for e in free if e not in tree]
    C = np.eye(len(free))[:,[free.index(e) for e in chords]]
    mid = (2,2,2)
    I = [i for i,e in enumerate(chords) if e[0]==mid or plus(*e)==mid]
    O = [i for i in range(len(chords)) if i not in I]
    assert len(I)==5
    Dt = np.diff(np.eye(T+1),axis=0)[:,1:-1]
    dim = (T-1)*len(chords)
    A = np.hstack((np.kron(Dt,C),-np.kron(np.eye(T),d0)))
    full = A.T@A
    full[:dim,:dim] += np.kron(np.eye(T-1),C.T@L@C)
    reduced = full[:dim,:dim]-full[:dim,dim:]@np.linalg.solve(full[dim:,dim:],full[dim:,:dim])
    close(reduced,np.kron(Dt.T@Dt,C.T@P@C)+np.kron(np.eye(T-1),C.T@L@C))
    loc = np.arange((t-1)*len(chords),t*len(chords))
    central = np.linalg.inv(np.linalg.inv(full)[np.ix_(loc,loc)])
    cost = np.array([1/np.linalg.inv(Dt.T@Dt+x*np.eye(T-1))[t-1,t-1] for x in lam])
    H = (V*cost)@V.T
    close(central,C.T@H@C)
    assert np.min(cost-lam)>-1e-12
    # 比较由真实外部指定的均值和仅用同片边界的空间最小值。
    rng = np.random.default_rng(137)
    signal = rng.normal(size=len(chords))
    ext = db @ rng.normal(size=len(boundary))
    A = d1@C
    spatial = -np.linalg.solve(A.T@A,A.T@ext)
    w = H@P@C@(signal-spatial)
    bound = np.max(cost**2/lam)*np.sum((A@signal+ext)**2)
    assert w@w <= bound + 1e-12
    # 改用第二轴的空间森林，投影后的合力不变。
    tr2 = [free.index((plus(x,1,-1),1)) for x in inside]
    def change(y):
        return y-d0@np.linalg.solve(d0[tr2],y[tr2])
    close(w,H@P@(change(C@signal)-change(C@spatial)))
    kii = central[np.ix_(I,I)]
    kio = central[np.ix_(I,O)]
    given = rng.normal(size=len(O))
    def conditional(mean):
        return mean[I]-np.linalg.solve(kii,kio@(given-mean[O]))
    dp = conditional(signal)-conditional(spatial)
    bI = (C.T@w)[I]
    close(kii@dp,bI)
    shift = dp@kii@dp
    assert shift <= 2**3*2*(bI@bI)+1e-12
    print(f"时间键 Schur 补 {full.shape[0]} 维，中央片 {len(chords)} 维，"
          f"条件中心代价 {shift:.6g}，层合力平方 {w@w:.6g} ≤ {bound:.6g}")


def spectral_filter(m, lam):
    out = np.ones_like(lam)
    depth = 16*m
    r = 1/m
    count = 0
    while r <= 2:
        z0 = (12+r*r)/(12-r*r)
        z = (12+r*r-2*lam)/(12-r*r)
        poly = np.where(z>=1, np.cosh(depth*np.arccosh(np.maximum(z,1))),
                        np.cos(depth*np.arccos(np.clip(z,-1,1))))
        out *= poly/np.cosh(depth*np.arccosh(z0))
        r *= 2
        count += 1
    return out, count*depth


def trial(m):
    # m=1 另用超过两倍传播半径的空间周期查严格支撑。
    # m=2..4 在有限空间环面直接核对二次型，允许多项式卷绕。
    _, degree = spectral_filter(m,np.array([0.]))
    n = 2*(degree+m+4)+1 if m==1 else 24*m+1
    b = n//2+1
    wave = 4*np.sin(pi*np.arange(b)/n)**2
    varying = np.where(np.arange(b)==0, 1, 2)/n
    lam = (wave[:,None,None]+wave[None,:,None]+wave[None,None,:]).ravel()
    wt = ((wave[:,None,None]+wave[None,:,None])*varying[:,None,None]
          * varying[None,:,None]*varying[None,None,:]).ravel()
    f,_ = spectral_filter(m, lam)
    close(f[0],1)
    assert np.max(abs(f)) <= 1+1e-12
    Fs = [np.zeros_like(lam),f]
    for _ in range(1,m):
        Fs.append((2+lam)*Fs[-1]-Fs[-2])
    v = np.zeros((3*m+1, b**3))
    for i in range(m):
        v[i] = (i/m)*Fs[m]
        v[m+i] = Fs[m-i]
    vp = v[::-1]
    def laplace(a):
        y = (2+lam)*a
        y[1:] -= a[:-1]
        y[:-1] -= a[1:]
        return y
    def inner(x,y):
        return (x*y).sum(axis=0) @ wt
    def inverse(x):
        # 逐个空间频率解时间方向三对角 Dirichlet 线性方程。
        den = np.empty_like(x)
        z = x.copy()
        den[0] = 2+lam
        for j in range(1,len(x)):
            den[j]=2+lam-1/den[j-1]
            z[j] += z[j-1]/den[j-1]
        z[-1] /= den[-1]
        for j in reversed(range(len(x)-1)):
            z[j] = (z[j]+z[j+1])/den[j]
        return z
    lv = laplace(v)
    W = lv-lv[::-1]
    wl = W.copy()
    wl[m+1:] = 0
    wr = wl[::-1]
    close(W,wl-wr)
    d = inner(lv,v)
    g = (f*Fs[m])@wt
    A = d+g
    close(inner(vp,lv),-g)
    close(inner(v-vp,W),2*A)
    close(inner(v,wl),A)
    assert 0 < g <= d
    inv = inverse(wl)
    close(laplace(inv),wl)
    close(inv-inv[::-1],v-vp)
    c,h = inner(inv,wl),inner(inv,wr)
    close(c-h,A)
    assert c >= A*A/d-1e-12
    # 允许各个试函数相互重叠。校验 K_F 对偶不等式在整个平移矩阵上成立。
    def gram(spectral):
        data = (spectral*wt).reshape(b,b,b)
        def entry(h):
            arr = [np.cos(2*pi*np.arange(b)*m*r/n) for r in h]
            return np.einsum("ijk,i,j,k", data,*arr, optimize=True)
        pts = np.array(list(product(range(2),repeat=3)))
        return np.array([[entry(i-j) for i in pts] for j in pts])
    D = gram((lv*v).sum(axis=0))
    G = gram(f*Fs[m])
    C = gram((inv*wl).sum(axis=0))
    close(np.diag(D),d)
    close(np.diag(G),g)
    close(gram((wl*v).sum(axis=0)),D+G)
    assert abs(D[0,1])>1e-10*d
    assert np.linalg.eigvalsh(C-D-2*G).min() >= -1e-12*A
    if m==1:
        coords = np.minimum(np.arange(n),n-np.arange(n))
        coeff = np.fft.ifftn(wl[m].reshape(b,b,b)[np.ix_(coords,coords,coords)])
        distance = coords[:,None,None]+coords[None,:,None]+coords[None,None,:]
        assert np.abs(coeff[distance>degree+m+1]).max() <= 5e-12
    return d*m**4,g*m**4,A/d,c/A


def seam_check():
    table = np.array([trial(m) for m in range(1,5)])
    assert np.all(table[:,2]>1)
    assert np.all(table[:,3]>=table[:,2]-1e-12)
    print("试函数 m=1..4，m⁴d、m⁴g、A/d、分盒方差与 A 的比")
    print(np.round(table,7))
    # 同一个正交对齐的残差下端。不是以模拟代替条件一致的概率论证。
    rng = np.random.default_rng(137)
    G,H = rng.normal(size=(2,3,123))
    shift = rng.normal(size=(6,123))
    B = np.linalg.qr(shift.T)[0]
    proj = np.eye(G.shape[1])-B@B.T
    U,V = G+shift[:3], H+shift[3:]
    close(U@proj,G@proj)
    close(V@proj,H@proj)
    lower = np.sum((G@proj)**2+(H@proj)**2)-2*sqrt(3)*np.linalg.norm(G@proj@H.T)
    for _ in range(100):
        rot = np.linalg.qr(rng.normal(size=(3,3)))[0]
        rot[0] *= np.linalg.det(rot)
        assert np.sum((U-rot@V)**2)>=lower-1e-9


def entropy_check():
    # 五点热核，八层全枚举。用两个条件投影的四个本征分量精确算预解。
    h,ell,b = 5,8,20.
    act = np.zeros((h,h))
    act[4,4] = 1
    act[:4,:4] = exp(-1/ell)*np.eye(4)+(1-exp(-1/ell))/4
    T = exp(-h**(-3)/ell)*act+(1-exp(-h**(-3)/ell))/h
    U = np.array([2,3,0,1,4])
    s = ell//2
    Tmid = np.linalg.matrix_power(T,s)
    f = np.maximum(1-Tmid[:,U]/Tmid,0)
    z = np.ogrid[tuple(slice(h) for _ in range(ell))]
    rho = np.ones((h,)*ell)
    for i in range(ell):
        rho *= T[z[i-1],z[i]]
    close(rho.sum(), np.sum(Tmid**2))
    rho /= rho.sum()
    def projection(fn,axes):
        value = (rho*fn).sum(axis=axes,keepdims=True)
        return value/rho.sum(axis=axes,keepdims=True)
    def e2(fn):
        return np.sum(rho*fn**2)
    m0 = e2(f[z[0],z[s]])
    Z = np.zeros_like(rho)
    Y = np.zeros_like(rho)
    Zo = np.zeros_like(rho)
    Yo = np.zeros_like(rho)
    for t in range(s):
        ft = f[z[t],z[t+s]]
        a = projection(ft,t)
        c = projection(ft,t+s)
        ac = projection(ft,(t,t+s))
        close(projection(a,t+s)-ac,0)
        yt = ac + b/(b+1)*(a+c-2*ac) + b/(b+2)*(ft-a-c+ac)
        assert 0 <= yt.min() and yt.max()<=1.
        close(yt+(2*yt-projection(yt,t)-projection(yt,t+s))/b-ft,0)
        Z += ft/s
        Y += yt/s
        if t%2:
            Zo += 2*ft/s
            Yo += 2*yt/s
    close(Y.transpose(tuple(range(1,ell))+(0,)),Y)
    loss = e2(Zo-projection(Zo,(1,3,5,7)))
    assert e2(Yo-Zo) <= loss + 1e-12
    energy = sum(e2(Yo-projection(Yo,i)) for i in range(ell))
    assert energy <= b*loss/2 + 1e-12
    F = Y+m0
    ZF = e2(F)
    tilt = rho*F**2/ZF
    entropy = kl(tilt,rho)
    assert -2*log(np.sum(rho*F)/sqrt(ZF)) <= entropy <= log((1+m0)**2/ZF)
    total = 0.
    for D in [(i,) for i in range(ell)] + [(0,1), (1,2,3), (0,1,2,3)]:
        pt,pr = [law.sum(axis=D,keepdims=True) for law in (tilt,rho)]
        p,q = tilt/pt,rho/pr
        close((pt*p),tilt)
        jeff = np.sum(pt*(p-q)*np.log(p/q))
        cross = np.sum(rho*F**2*(np.log(F**2)-projection(np.log(F**2),D)))/ZF
        close(jeff,cross)
        osc = np.max(F,axis=D)/np.min(F,axis=D)
        assert jeff <= (4+2*log(osc.max()))*e2(F-projection(F,D))/ZF + 1e-12
        assert np.max(abs(np.log(p/q)))<=2*log(osc.max())+1e-12
        if len(D)==1:
            total += jeff
    print(f"正密度预解，{h**ell} 路径，熵 {entropy:.6g}，"
          f"全单点双向费用 {total:.6g}，预解损失 {e2(Y-Z):.6g}")

    # SW36 逐段检查，以对数变量构造稀有率，避免非常小的 m0 直接下溢。
    worst = 0.
    for H0,J in product((4., 100., 1000., 1e10, 1e60),(1,2,4,7)):
        theta = .137
        width = theta/J
        L = [1+H0]
        for _ in range(J):
            L.append(1+log(L[-1]))
        alpha = [u**(-.5) for u in L[:-1]]+[1.]
        def ramp(x):
            return sum(a*min(width,max(0.,x-i*width)) for i,a in enumerate(alpha[:-1]))+max(0,x-theta)
        for V in np.linspace(0,1,200):
            W = min(1,V+width/2)
            if W==V:
                continue
            u,v = ramp(W),ramp(V)
            close(max(0,u-W),0)
            assert u>=W-theta-1e-12 and u-v<=W-V+1e-12
            def log_positive(x):
                return np.logaddexp(-H0,log(x)) if x else -H0
            check = (u-v)**2*(1+log_positive(u)-log_positive(v))/(W-V)**2/L[-1]
            assert check <= 3.
            worst=max(check,worst)
    print(f"分段斜率，五个稀有率和四种层数，归一后最大系数 {worst:.6g}")


def masked_counterexample():
    # 四相位分组，固定标签及活动四循环均为等纤维，真平移交织。
    L = 4
    coords = list(product(range(L),repeat=4))
    def rot(x):
        return x[-1:]+x[:-1]
    seen = set()
    buckets = {1:[],2:[],4:[]}
    for x in coords:
        if x in seen:
            continue
        orbit = []
        while x not in seen:
            orbit.append(x)
            seen.add(x)
            x = rot(x)
        buckets[len(orbit)].append(orbit)
    labels = list(zip(*buckets[4][:4])) + buckets[4][4:]
    for r in (1,2):
        parts = buckets[r]
        for i in range(0,len(parts),4//r):
            labels.append(sum(parts[i:i+4//r],[]))
    H = len(labels)
    phi = {x:j for j,p in enumerate(labels) for x in p}
    assert H == L**4//4 and len(phi)==L**4 and all(len(p)==4 for p in labels)
    assert all(phi[rot(x)]==((j+1)%4 if j<4 else j) for x,j in phi.items())
    # 任一相位类留一只未读自旋，任意已读的模和都只平移余下均匀变量。
    for known in ((0,0,0,0),(2,0,3,1)):
        count = np.zeros(H)
        for hidden in coords:
            count[phi[tuple((a+b)%L for a,b in zip(known,hidden))]] += 1
        close(count,4)
    nu = H**-3
    P = np.eye(H)
    P[:4,:4] = exp(-1)*np.eye(4)+(1-exp(-1))/4
    transfer = exp(-nu)*P + (1-exp(-nu))/H
    U = np.arange(H)
    U[:4] = [2,3,0,1]
    close(np.trace(transfer),1+(H-4)*exp(-nu)+3*exp(-1-nu))
    close(np.trace(transfer-transfer[U])/2,2*exp(-1-nu))
    print(f"遮蔽标签表 {H} 类，等纤维和真实四相位交织通过")


def flat_check():
    # 三维构造的二维截面。固定第二个周和为零，枚举两种第一轴周和。
    n = 3
    gauges = np.zeros((2**(n*n-1),n*n),dtype=np.int8)
    gauges[:,1:] = np.array(list(product((0,1),repeat=n*n-1)))
    gauges = gauges.reshape(-1,n,n)
    field = np.stack([gauges^np.roll(gauges,-1,axis=i) for i in (1,2)],axis=-1)
    def curl(a):
        u,v = a[...,0],a[...,1]
        return u ^ v ^ np.roll(u,-1,axis=-1) ^ np.roll(v,-1,axis=-2)
    pick = np.zeros((n,n,2),dtype=bool)
    pick[1,1,:] = True
    pick[0,1,0] = pick[1,0,1] = True
    bits = np.array(list(product((0,1),repeat=4)),dtype=np.int8)
    gains = (2**np.arange(3,-1,-1))
    outsides,matrices = [],[]
    for flux in (0,1):
        x = field.copy()
        x[:,n-1,:,0] ^= flux
        assert not np.any(curl(x))
        close(np.bitwise_xor.reduce(x[:,:,:,0],axis=1),flux)
        group = {}
        for row in x:
            b = row[~pick].tobytes()
            group.setdefault(b,[]).append(row[pick] @ gains)
        outsides.append(set(group))
        omega = np.zeros((16,16))
        for outer,values in group.items():
            candidates = np.zeros((16,n,n,2),dtype=np.int8)
            candidates[:,~pick] = np.frombuffer(outer,dtype=np.int8)
            candidates[:,pick] = bits
            allowed = np.flatnonzero(~curl(candidates).any(axis=(1,2)))
            assert len(allowed)==2
            close(sorted(values),allowed)
            omega[np.ix_(allowed,allowed)] += 1/len(x)
        close(np.trace(omega),1.)
        matrices.append(omega)
    assert not outsides[0].intersection(outsides[1])
    close(matrices[0],matrices[1])
    assert np.max(abs(matrices[0]-np.diag(np.diag(matrices[0]))))>0
    print("平坦场两扇区共 512 个构型，外部识别周和，局部完整密度矩阵相同")


def block_check():
    # 周期二值场上直接查平移重数、带权投影及子块的估计。能量仅用于有限恒等式。
    ell,V = 4,4
    signs = np.array(list(product((-1.,1.),repeat=ell*V))).reshape(-1,ell,V)
    east,south = np.roll(signs,1,axis=1),np.roll(signs,1,axis=2)
    rho = np.exp(.23*(signs*(east+south)).sum(axis=(1,2)))
    rho /= rho.sum()
    Y = ((signs.mean(axis=2)**2).mean(axis=1)+1)/3
    F = .02+Y
    fullshape = (2,)*(ell*V)
    rho = rho.reshape(fullshape)
    F = F.reshape(fullshape)
    ZF = np.sum(rho*F**2)
    def costs(D):
        norm = rho.sum(axis=D,keepdims=True)
        def cond(x):
            return np.sum(x*rho,axis=D,keepdims=True)/norm
        var = np.sum(rho*(F-cond(F))**2)
        J = np.sum(rho*F**2*(np.log(F**2)-cond(np.log(F**2))))/ZF
        return var,J
    for r,v in ((1,2),(1,4),(2,2),(2,4)):
        rows = []
        for x,t in product(range(V),range(ell)):
            D = tuple((t+a)%ell*V+(x+b)%V for a,b in product(range(r),range(v)))
            q,j = costs(D)
            qs,js = costs((D[0],))
            assert qs <= q+1e-12
            ratio = np.max(F,axis=D)/np.min(F,axis=D)
            assert max(j,js) <= (4+2*log(ratio.max()))*q/ZF + 1e-12
            rows.append([q,j])
        rows = np.array(rows)
        close(rows-rows[0],0)
        weighted = rows.sum(axis=0)/(r*v)
        close(weighted*r*v/(ell*V),rows[0])
    print("四种平移块的体积分数、投影单调与双向熵上端通过")


def controls():
    # Maxwell 热积与通量按同一截断分别算。只检验有限算式。
    def theta(t):
        if t<1:
            return theta(1/t)/sqrt(t)
        return 1 + 2*sum(exp(-pi*t*n*n) for n in range(1,20))

    g, rho, Z = .7, .6, 1.3
    def photon(time, shape):
        points = np.array(list(product(range(-9,10),repeat=len(shape))))
        d = np.linalg.norm(points/np.array(shape),axis=1)
        return np.exp(-6*np.log1p(-np.exp(-2*pi*time*d[d>0])).sum())

    def maxwell(time, shape):
        k = photon(time,shape)
        for L in shape:
            s = time*L**2/np.prod(shape)
            k *= (theta(s*g*g)*theta(s/(g*g)))**3
        return k
    x,Y = 130.,1.7
    square, long = [],[]
    for j in (1,2,3):
        t = j*rho
        v = maxwell(t*x,(x,x,Z))
        a = (x/(t*Z))**3*photon(t,(1.,1.))
        close(v/a,1.,2e-10)
        square.append(v)
        v = maxwell(t*x,(x,Y,Z))
        b = photon(t,(1.,))
        for s in (Y/Z,Z/Y):
            b *= (theta(t*g*g*s)*theta(t*s/(g*g)))**3
        close(v/b,1.,2e-10)
        long.append(v)
    def ratio(k):
        return k[0]*k[2]/k[1]**2
    close(ratio(square),64/27*ratio([photon(j*rho,(1.,1.)) for j in (1,2,3)]))
    assert ratio(long)>1.
    v1,v3 = 1/np.tanh(pi*np.array([1.,3.])/32)
    compact = (2*sqrt(v1*v3)/(v1+v3))**2
    assert 0 < compact**3 < compact < 1
    conformal = [1+3*exp(-.8*j)+2*exp(-1.9*j) for j in (1,2,3)]
    assert ratio(conformal)>1
    # 固定 s=6 的 12×3×3 三维周期 Ising，按一层直接构造转移矩阵。
    beta = .24
    spins = np.array(list(product((-1.,1.),repeat=9)))
    plane = spins.reshape(-1,3,3)
    intra = (plane*(np.roll(plane,1,axis=1)+np.roll(plane,1,axis=2))).sum(axis=(1,2))
    T = np.exp(beta*(spins@spins.T+(intra[:,None]+intra[None,:])/2))
    top = np.linalg.eigvalsh(T)[-1]
    half = np.linalg.matrix_power(T/top,6)
    K = np.sum(half**2)
    law = half**2/K
    marg = law.sum(axis=0)
    alpha = np.sum(np.sqrt(law*marg[None,:]*marg[:,None]))
    assert 0<alpha<1 and K >= alpha**(-2/3)
    print(f"紧圆亲和度上端 {compact:.6g} 与 {compact**3:.6g}，"
          f"三 Maxwell 方盒热比 {ratio(square):.6g}、长盒热比 {ratio(long):.6g}，"
          f"有限共形表热比 {ratio(conformal):.6g}，Ising α={alpha:.8g}, K={K:.8g}")


if __name__ == "__main__":
    links()
    finite_transfer()
    cuts_and_forces()
    box_check()
    adaptive_check()
    operator_check()
    slice_check()
    seam_check()
    entropy_check()
    block_check()
    masked_counterexample()
    flat_check()
    controls()
    print("有限核验全部通过。未用有限算例代替原格极限。")
