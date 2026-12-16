"""SH139 复算。仅用 Python 标准库，无网络、无落盘。"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import atanh, cos, exp, fsum, log, pi, prod, sin, sqrt, tanh


def close(x, y, tol=5e-11):
    if abs(x - y) > tol * (1 + abs(x) + abs(y)):
        raise ArithmeticError((x, y, tol))


def require(condition, message="check failed"):
    if not condition:
        raise ArithmeticError(message)


def dot(u, v):
    return fsum(a * b for a, b in zip(u, v))


def mm(a, b):
    bt = list(zip(*b))
    return [[dot(x, y) for y in bt] for x in a]


def power(a, n):
    result = [[float(i == j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            result = mm(result, a)
        n //= 2
        if n:
            a = mm(a, a)
    return result


def trace(a):
    return fsum(a[i][i] for i in range(len(a)))


def choose(row, keys):
    return tuple(row[j] for j in keys)


class Table:
    """全支撑有限表，变量以列号选择。"""

    def __init__(self, rows, weights):
        self.x = rows
        z = fsum(weights)
        self.p = [v / z for v in weights]

    @lru_cache(None)
    def marginal(self, cols):
        out = defaultdict(float)
        for x, p in zip(self.x, self.p):
            out[choose(x, cols)] += p
        return out

    def info(self, aa, bb, cc=()):
        cols = (cc + aa + bb, cc, aa + cc, bb + cc)
        a, b, c, d = (self.marginal(k) for k in cols)
        return [log(a[choose(x, cols[0])] * b[choose(x, cols[1])] /
                    (c[choose(x, cols[2])] * d[choose(x, cols[3])])) for x in self.x]

    def mean(self, v):
        return dot(self.p, v)

    def inner(self, a, b):
        return fsum(p * x * y for p, x, y in zip(self.p, a, b))

    def cond(self, cols, v):
        numer = defaultdict(float)
        for x, p, t in zip(self.x, self.p, v):
            numer[choose(x, cols)] += p * t
        denom = self.marginal(cols)
        return {j: numer[j] / d for j, d in denom.items()}

    def projection(self, cols, v):
        g = self.cond(cols, v)
        return [g[choose(x, cols)] for x in self.x]


def check_pin():
    # 同一端 m 份群和，一个额外的 P 位。半核在标签上取常对角和常非对角。
    q, m = 3, 5
    diag, off = 17, 1
    normal = diag * diag + (q - 1) * off * off
    rows = list(product((0, 1), *([range(q)] * m), range(q)))
    w = [(diag if sum(row[:-1]) % q == row[-1] else off) ** 2 for row in rows]
    tab = Table(rows, w)
    T = (m + 1,)
    P = (0,)
    Z = tuple(range(m + 1))
    all_cols = tuple(range(1, m + 1))
    all_sets = [s for j in range(m + 1) for s in combinations(all_cols, j)]
    marginal_z = tab.marginal(Z)
    for prob in marginal_z.values():
        close(prob, 1 / (2 * q**m))
    pd = diag * diag / normal
    value = pd * log(q * pd) + (1 - pd) * log(q * off**2 / normal)
    info = {s: tab.info(P + s, T) for s in all_sets}
    r = {}
    for s, iv in info.items():
        cond = tab.cond(T, iv)
        for v in cond.values():
            close(v, value if len(s) == m else 0)
        r[s] = cond[(0,)]
    for x in (0, .1, .7, .81, .93, 1):
        close(fsum(x**len(s) * (1-x)**(m-len(s)) * r[s] for s in all_sets),
              value * x**m)
    for j in all_sets[1:]:
        mixed = fsum((-1)**len(v) * r[tuple(i for i in all_cols if i not in v)]
                     for v in all_sets if set(v) <= set(j))
        close(mixed, value)
    cuts = 0
    for aa in all_sets[1:-1]:
        bb = tuple(i for i in all_cols if i not in aa)
        cuts += 1
        lhs = tab.info(aa, bb, P + T)
        base = tab.info(aa, bb, P)
        for a, b, z, pp, pa, pb in zip(lhs, base, info[all_cols], info[()],
                                      info[aa], info[bb]):
            close(a, b + z + pp - pa - pb)
        # SH21 在全部 q 个秩上测试。组和重标后会得到同一个 q 阶核。
        s0 = (diag + (q - 1)*off) / sqrt(q * normal)
        si = (diag - off) / sqrt(q * normal)
        close(s0**2 + (q-1)*si**2, 1)
        thresh = log(q * pd) - .001
        hit = fsum(p for p, i in zip(tab.p, lhs) if i >= thresh)
        close(hit, pd)
        for d in range(q + 1):
            tail = (q - d)*si**2 if d else 1
            require(sqrt(hit) <= sqrt(tail) + sqrt(d * exp(-thresh)) + 1e-12)
    print(f"SH3, SH11-13, SH18-21  masks={len(r)}  ordered_cuts={cuts}  full={value:.9f}")


def check_rows():
    # 行内独立，按全表作非乘积的接受判别。验证带分母的二阶式，另查 SH10。
    s = 6
    L = 4.
    p = [.19, .36, .45]
    cond = [[.18, .69, .13], [.75, .20, .05], [.06, .17, .77]]
    f = [[0., .05, 3.8], [0., 2.1, .2], [1.8, .4, 0.]]
    g = [dot(a, b) for a, b in zip(cond, f)]
    W, avg, M, fluct, weighted = 0., 0., 0., 0., 0.
    for row in product(range(3), repeat=s+1):
        u, z = row[0], row[1:]
        w = p[u] * prod(cond[u][i] for i in z)
        accept = .83 if (sum(z) + u) % 4 in (1, 3) else .21
        bar = fsum(f[u][i] for i in z) / s
        W += w * accept
        avg += w * accept * bar
        M += w * accept * g[u]
        val = w * (bar-g[u])**2 / (1+g[u])
        fluct += val
        weighted += val * accept
    expected = fsum(p[u] * (dot(cond[u], [x*x for x in f[u]]) - g[u]**2)
                    / (s * (1+g[u])) for u in range(3))
    close(fluct, expected)
    require(weighted <= fluct <= L / s)
    require(abs(avg-M) <= sqrt((W+M)*weighted))
    # Y 为一列，Z 为两列，含一般性的 U,T 相关。
    rows = list(product(range(3), range(2), range(3), range(4)))
    tab = Table(rows, [1 + ((5*u + v*t + 3*y*u + t**2 + 2*v*y) % 13)
                       for u, v, y, t in rows])
    U, Y, T, Z = (0,), (2,), (3,), (1, 2)
    rhs_parts = [tab.cond(T, tab.info(*args))
                 for args in ((Y, T), (Y, U), (Y, T, U), (Y, U, T), (Z, T, U))]
    for t in tab.marginal(T):
        a, b, c, d, e = [piece[t] for piece in rhs_parts]
        close(a, b+c-d)
        require(d >= -1e-14 and c <= e+1e-14)
    print(f"SH9-10  rows={3**(s+1)}  weighted_variance={fluct:.9f}")


def check_endpoints():
    # 端点导数和，按 Chebyshev 极值的重心权直接算，不用端点导数公式。
    for d in range(1, 64):
        xs = [cos(pi*j/d) for j in range(d+1)]
        weights = [(-1)**j * (.5 if j in (0, d) else 1.) for j in range(d+1)]
        ds = [weights[j] / (weights[0]*(1-xs[j])) for j in range(1, d+1)]
        ds.insert(0, -fsum(ds))
        require(all((-1)**j * a > 0 for j, a in enumerate(ds)))
        close(fsum(abs(a) for a in ds), d*d)
    print("SH14  endpoint_degrees=1..63")


def minus(a, b):
    return [x-y for x, y in zip(a, b)]


def check_shell():
    # 可逆、正定且首根为一的四态核。时间零的四态拆为两位。
    t = [[24, 3, 4, 1], [3, 22, 5, 2], [4, 5, 20, 3], [1, 2, 3, 26]]
    t = [[v/32 for v in row] for row in t]
    for i, row in enumerate(t):
        close(sum(row), 1)
        require(t[i][i] > .5)
    words = list(product(range(4), repeat=6))
    rows = [w + (w[0]//2, w[0] % 2) for w in words]
    prob = [prod(t[w[j-1]][w[j]] for j in range(6)) for w in words]
    tab = Table(rows, prob)
    Ks = [trace(power(t, j)) for j in range(7)]
    close(fsum(prob), Ks[6])
    Z, A, B, T = (0,), (6,), (7,), (3,)
    W = power(t, 3)
    for (a, b), v in tab.marginal(Z + T).items():
        close(v, W[a][b]**2/Ks[6])
    field = {r: tuple(range(r, 7-r)) for r in (1, 2, 3)}
    inf = tab.mean(tab.info(Z, T))
    require(inf >= log(Ks[6]))
    J = {}
    for r, yy in field.items():
        iby = tab.info(B, yy, A)
        J[r] = tab.cond(T, iby)
        boundary = tuple(sorted({r, 6-r}))
        ibd = tab.info(B, boundary, A)
        for a, b in zip(iby, ibd):
            close(a, b)
        base = tab.mean(tab.info(Z, yy))
        require(base <= log(Ks[r]**2 / Ks[6]) + 1e-12)
        require(base-inf <= 2*log(Ks[r]/Ks[6])+1e-12)
    rr, ra = [tab.cond(T, tab.info(v, T)) for v in (Z, A)]
    for b in rr:
        close(J[3][b], rr[b] - ra[b])
    for r, R in combinations((1, 2, 3), 2):
        sh = tuple(j for j in field[r] if j not in field[R])
        x = tab.cond(T, tab.info(B, sh, A+field[R]))
        for b, z in x.items():
            require(z > -1e-12)
            close(z, J[r][b]-J[R][b])
    print(f"SH22-25  paths={len(rows)}  all={inf:.9f}  t=0",
          *(f"{J[j][(0,)]:.9f}" for j in (1, 2, 3)))
    # 半核列的投影读数与理想重抽，及三条带的条件信息。
    nu = [tab.marginal(Z)[(i,)] for i in range(4)]
    v = [[W[i][j] / sqrt(nu[i]*nu[j]*Ks[6]) for j in range(4)] for i in range(4)]
    cov = [[fsum(nu[z]*v[i][z]*v[j][z] for z in range(4))
            for j in range(4)] for i in range(4)]
    K6 = power(t, 6)
    for i, j in product(range(4), repeat=2):
        close(cov[i][j], K6[i][j]/(Ks[6]*sqrt(nu[i]*nu[j])))
        require(-1e-12 <= 1-cov[i][j] <= 1+1e-12)
    ideal = fsum(nu[i]*nu[j]*(1-cov[i][j])/tab.marginal(A)[(i//2,)]
                 for i, j in product(range(4), repeat=2) if i//2 == j//2)
    projected = 0.
    for z in range(4):
        vv = [v[row[0]][z] for row in rows]
        vv = tab.projection(A, vv)
        projected += nu[z]*tab.inner(vv, vv)
    close(ideal, 1-projected)
    ds = [tab.mean([1-cov[x[0]][x[j]] for x in rows]) for j in range(1, 6)]
    require(max(ds) <= ds[2]+1e-12)
    a0, astar, ai = (0, 1), (2, 3), (4, 5)
    I = lambda *args: tab.mean(tab.info(*args))
    tc = I(a0, astar) + I(a0+astar, ai)
    close(I(a0, astar, ai), tc - I(a0, ai) - I(astar, ai))
    indicator = [float(x[0] % 2) for x in rows]
    error = minus(tab.projection(ai, indicator), tab.projection(astar, indicator))
    require(tab.inner(error, error) <= I(a0, astar, ai)+I(a0, ai, astar)+1e-12)
    print(f"SH42-51  ideal_loss={ideal:.9f}  three_band_TC={tc:.9f}")
    # 共用的根源函数、给定表和相邻层投影。直接逐个状态作热浴。
    f = [1.3*x[0] + .85*x[1] - 1.12*x[5] + .25*x[0]*x[5] for x in rows]
    pinf = tab.projection(A, f)
    H = {s: A + field[s] for s in field}
    p = {r: tab.projection(h, f) for r, h in H.items()}
    norm = lambda v: tab.inner(v, v)/2
    energies = {r: norm(minus(y, pinf)) for r, y in p.items()}
    for r, R in combinations((1, 2, 3), 2):
        close(energies[r]-energies[R], norm(minus(p[r], p[R])))
    # 每一原始自旋的单点热浴。更新中心时固定其第一位。
    # 预先存分组，不要把 B 列留在其余记录中。
    groups = []
    for j in range(6):
        cols = tuple(i for i in range(6) if i != j) + A
        idx = defaultdict(list)
        for i, x in enumerate(rows):
            idx[choose(x, cols)].append(i)
        groups.append([(ii, fsum(tab.p[z] for z in ii)) for ii in idx.values()])

    def sweep(s, v):
        sites = [j for j in range(6) if j not in field[s]]
        out = [0.] * len(v)
        for j in sites:
            for ii, d in groups[j]:
                q = fsum(tab.p[i]*v[i] for i in ii) / (d*len(sites))
                for i in ii:
                    out[i] += q
        return out

    r, R = 1, 2
    shift = [.037 * (1-2*x[6]) for x in rows]
    phi = [a+h for a, h in zip(pinf, shift)]
    S = minus(f, phi)
    F = [.984*x for x in minus(p[r], phi)]
    denom = tab.inner(S, F) - norm(F)
    Bphi = norm(shift)
    require(0 < denom <= energies[r] + Bphi)
    # 人为取一个给外层后零均值的修正，检验分部产生的正交条件。
    aux = [sin(3*x[0]+x[5]) for x in rows]
    null = minus(aux, tab.projection(H[R], aux))
    V = [a - .3*d for a, d in zip(S, null)]
    close(norm(tab.projection(H[R], V)), energies[R]+Bphi)
    vv, prior = V[:], float("inf")
    for n in range(38):
        upper = tab.inner(V, vv)/2
        require(energies[R]+Bphi <= upper + 1e-12 and upper <= prior+1e-12)
        prior = upper
        lam = min(1., upper/denom)
        require(energies[R] <= lam*energies[r]+1e-12)
        vv = sweep(R, vv)
    require(lam < .8)
    # 更新及修正只允许在内层时，N>=D。
    null = minus(aux, tab.projection(H[r], aux))
    V = [a - .3*d for a, d in zip(S, null)]
    close(tab.inner(V, sweep(r, V))/2, energies[r]+Bphi)
    require(tab.inner(V, sweep(r, V))/2 >= denom)
    print(f"SH28-33  finite_ratio={lam:.9f}  optimum={energies[R]/energies[r]:.9f}")


def check_scales():
    # 非整倍截断及多档对数超额。
    points = [17]
    while points[-1] < 1003:
        points.append(min(2*points[-1], 1003))
    for coeffs in ((1.,)*6, (.8, 1.12, 1.1, 1.5, .8, 1.), (1.5,)*6):
        lams = [min(1., a*(x/y)**3) for a, x, y in zip(coeffs, points, points[1:])]
        errs = [max(0., log(q*(y/x)**3)) for q, x, y in zip(lams, points, points[1:])]
        require(prod(lams) <= (points[0]/points[-1])**3 * exp(fsum(errs)) + 1e-14)
    for level in range(4, 30):
        L = float(2**(3*level))
        w = L**(-1/3)
        g = 2*L**(-1/3)
        close(log(L*g**3/w), log(L)/3 + 3*log(2))
    print("SH34-35  shells=", points)


def add(*vectors):
    return tuple(fsum(xx) for xx in zip(*vectors))


def mul(c, vec):
    return tuple(c*x for x in vec)


def unit(vec):
    return mul(1/sqrt(dot(vec, vec)), vec)


def quat(x, y):
    a, b, c, d = x
    p, q, r, s = y
    return (a*p-b*q-c*r-d*s, a*q+b*p+c*s-d*r,
            a*r-b*s+c*p+d*q, a*s+b*r-c*q+d*p)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def tangent(x, u):
    return add(u, mul(-dot(x, u), x))


def check_wilson():
    # 真实非交换三边旁路，单根 Wilson 后验与高斯试观测。
    dirs = [(0., 1., 0., 0.), (0., 0., 1., 0.), (0., 0., 0., 1.)]
    links = [unit((1. + j % 5, sin(1.9*j+.2), cos(.31*j-1), sin(.89*j-.8)))
             for j in range(18)]
    refs = [quat(quat(a, b), conj(c)) for a, b, c in zip(links[::3], links[1::3], links[2::3])]
    require(dot(minus(quat(refs[0], refs[1]), quat(refs[1], refs[0])),
                minus(quat(refs[0], refs[1]), quat(refs[1], refs[0]))) > .01)
    r = refs[0]
    allsix, otherfive = add(*refs), add(*refs[1:])
    beta = 1.63
    c = beta**(-.5)
    y = (.38, .22, -.76, .19)
    n = 80
    worst = 0.
    count = 0
    for a, sign in product((.33, -.56, .8, -.85), (-1., 1.)):
        b = sign * sqrt(1-a*a)
        field = mul(beta, add(allsix, mul(a/(b*b), y)))
        mag = sqrt(dot(field, field))
        rot = unit(field)
        totals = [0.] * 19
        mass = 0.
        for j in range(1, n+1):
            theta = pi*j/(n+1)
            u, v = cos(theta), sin(theta)
            wt = 2 * v*v/(n+1) * exp(mag*(u-1))/6
            for axis, orient in product(dirs, (-1, 1)):
                x = quat(rot, add((u, 0., 0., 0.), mul(v*orient, axis)))
                count += 1
                close(dot(x, x), 1.)
                G = mul(1/(b*c), minus(y, mul(a, x)))
                D = add(mul(b/c, minus(x, r)), mul(-a, G))
                ve = add(mul(a, y), mul(b*b, r))
                F = mul(beta, tangent(x, allsix))
                F5 = mul(beta, tangent(x, otherfive))
                R = mul(c, add(F5, mul(-3, x), mul(dot(x, D), D), mul(dot(D, D)/2, ve)))
                corr = add(mul((3-dot(ve, ve))/2, ve), mul(b*b*c, R))
                residual = add(mul((b*c)**2, minus(F, mul(3, x))), tangent(x, mul(a, y)))
                delta = minus(corr, x)
                for p, z in zip(delta, residual):
                    close(p, z)
                # 球面设计在垂直方向只需二阶矩。19 项分别为 4 个球面修正和
                # 三个左乘方向乘以 1, X_0,...,X_3 的散度积分。
                vals = list(residual)
                for e in dirs:
                    dx = quat(e, x)
                    drift = b*c*beta*dot(dx, allsix) + a*dot(dx, G)
                    vals.append(drift)
                    vals.extend(b*c*h + drift*xx for h, xx in zip(dx, x))
                mass += wt
                for l, q in enumerate(vals):
                    totals[l] += q*wt
        worst = max(worst, max(abs(x)/mass for x in totals))
    require(worst < 2e-12)
    print(f"SH27, SH30  SU(2) points={count}  posterior_IBP_max={worst:.3g}")


def check_gaussian():
    # 标量离散源的独立积分。代精度 lambda=s^2，直接用条件均值的差。
    p = [.25, .44, .31]
    b = [-.56, .16, .85]
    mu = dot(p, b)
    shifts = [atanh(v) for v in b]
    inp = atanh(mu)
    target = fsum(prob * (1+sign*v)/2 * log((1+sign*v)/(1+sign*mu))
                  for prob, v in zip(p, b) for sign in (1, -1))
    ns, nz = 480, 480
    ds, dz = 10/ns, 20/nz
    nodes = [(-10+j*dz, exp(-.5*(-10+j*dz)**2)*dz/sqrt(2*pi)) for j in range(nz+1)]
    terms = []
    for j in range(1, ns+1):
        s = j * ds
        wt = ds/3 * (1 if j == ns else 2 if j % 2 == 0 else 4)
        for sign in (1, -1):
            for z, w in nodes:
                u = s*(s*sign + z)
                base = tanh(u+inp)
                terms.append(wt*s*w*sum(pi0*(1+sign*v)*.5*(tanh(u+h)-base)**2
                                        for pi0, v, h in zip(p, b, shifts)))
    result = fsum(terms)
    close(result, target, 8e-9)
    print(f"SH28  Gaussian integral={result:.10f}  error={abs(result-target):.3g}")


def check_controls():
    # 一份、三份紧圆热比的严格间距，三色通量的两种形状。
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    require(all((2*sqrt(v1*v3)/(v1+v3))**(2*b) < 1 for b in (1, 3)))
    def theta(s):
        cutoff = int(sqrt(50/(pi*s)))+1
        return 1 + 2*fsum(exp(-pi*s*j*j) for j in range(1, cutoff+1))
    def flux(t, x, y, z):
        return prod(theta(t*x*length**2/(x*y*z))**6 for length in (x, y, z))
    k1, k2, k3 = [flux(i, 128., 128., 1.) for i in (1, 2, 3)]
    close(k1/128**3, 1.)
    close(k1*k3/k2**2, 64/27)
    close(flux(1., 128., 2., 1.), flux(1., 256., 2., 1.))
    # 固定形状的有限共形谱对照。
    k1, k2, k3 = [1 + 2*exp(-j) + exp(-3*j) for j in (1, 2, 3)]
    require(k1*k3 > k2*k2)
    # Ising 长度六的带场路径，逐个枚举正负最大外场。
    # 只查 C39 用到的有限路径严格协方差，不估计临界值。
    checked = 0
    for b in (.11, .22, .35):
        for signs in product((1, -1), repeat=7):
            h = [6*b*u for u in signs]
            mat = [[exp(h[0]), 0.], [0., exp(-h[0])]]
            for f in h[1:]:
                mat = mm(mat, [[exp(b+f), exp(-b-f)], [exp(-b+f), exp(b-f)]])
            a, d = mat
            det = a[0]*d[1] - a[1]*d[0]
            require(det > 0)
            close(det, (exp(2*b)-exp(-2*b))**6, 2e-6)
            checked += 1
    print(f"controls  flux={64/27:.9f}  Ising_paths={checked}")


if __name__ == "__main__":
    check_pin()
    check_rows()
    check_endpoints()
    check_shell()
    check_scales()
    check_wilson()
    check_gaussian()
    check_controls()
