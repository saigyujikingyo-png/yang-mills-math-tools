"""第 140 轮。用有限矩阵、穷举实路径及一维差分检查 IS1–27 的代数。"""

from fractions import Fraction as F
from itertools import product
from math import asin, exp, expm1, pi, sqrt, tanh

counts = {}
largest = 0.0


def check(name, condition):
    if not condition:
        raise AssertionError(name)
    counts[name] = counts.get(name, 0) + 1


def close(name, lhs, rhs, tol=2e-11):
    global largest
    err = float(abs(lhs - rhs) / (1 + max(abs(lhs), abs(rhs))))
    largest = max(largest, err)
    check(name, err <= tol)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def tr(x):
    return sum(row[i] for i, row in enumerate(x))


def trans(x):
    return list(zip(*x))


def make(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def eye(n):
    return make(n, lambda i, j: int(i == j))


def mul(x, y):
    cols = trans(y)
    return [[dot(row, col) for col in cols] for row in x]


def power(x, n):
    out = eye(len(x))
    while n:
        if n % 2:
            out = mul(out, x)
        x = mul(x, x)
        n //= 2
    return out


def comb(*terms):
    first = terms[0][1]
    return [[sum(a*b[i][j] for a, b in terms) for j in range(len(row))]
            for i, row in enumerate(first)]


def quad(x, a):
    return dot(x, [dot(x, row) for row in a])


def outer(x):
    return make(len(x), lambda i, j: x[i]*x[j])


def hs2(x):
    return sum(dot(row, row) for row in x)


def normal(x):
    z = sqrt(dot(x, x))
    return [a/z for a in x]


def diff(x, y):
    return [a-b for a, b in zip(x, y)]


def cap(x):
    return tuple(max(0, a - max([0] + [b for j, b in enumerate(x) if j != i]))
                 for i, a in enumerate(x))


def exact_dilation():
    """IS6–10 余量和 IS16 的统一指数。"""
    h_2j = F(1, 16)
    h_volume = F(1, 2*10**8)
    h_ah = F(1, 2) - 3*h_volume
    check("exponents", 6*h_2j + 2*h_volume < F(38, 100))
    check("exponents", F(38, 100) + F(16, 1000) < F(40, 100))
    check("exponents", h_ah-h_2j > F(41, 100))
    check("exponents", 2*h_volume < h_ah-h_2j)
    check("exponents", h_volume+h_2j < h_ah/2)
    check("exponents", F(1, 10**8) < F(1, 16))
    for n in range(1, 41):
        b = 10**4 * (n+6)
        check("exponents", 3+h_2j-F(b, 2000) < -n-3)
    for length in (12, 36, 128, 512, 1024, 4096, 8192):
        for short in (F(1, 256), F(1, 8), F(1, 2)):
            for w in (1, 2, 5, 8*length/(1000*float(short))):
                if 1 <= w <= 8*length/(1000*float(short)):
                    check("exponents", (exp(-float(short)*w)-exp(-w))**2
                          >= .14*exp(-16*length/1000))


def lipschitz_checks():
    pts = list(product(range(-2, 4), repeat=3))
    images = list(map(cap, pts))
    for x, y in zip(pts, images):
        check("truncation", min(y) >= 0 and sum(t != 0 for t in y) <= 1)
        check("truncation", cap([3*t for t in x]) == tuple(3*t for t in y))
    sharp = 0
    for i, x in enumerate(pts):
        for j in range(i):
            d, a = diff(x, pts[j]), diff(images[i], images[j])
            check("truncation", dot(a, a) <= 2*dot(d, d))
            sharp += dot(a, a) == 2*dot(d, d)
    check("truncation", sharp > 0)


def perturbed_projection():
    """将一维低向量向一个高向量作小旋转。投影有负元而一步仍为正核。"""
    n = 8
    base = make(n, lambda i, j: .5*int(i//2 == j//2))
    fixed = make(n, lambda i, j: 1/n)
    u = normal([1, 1, -1, -1, 0, 0, 0, 0])
    v = normal([0, 0, 0, 0, 1, -1, 0, 0])
    for delta in (.0001, .0004, .001, .003, .005, .008, .012):
        w = normal([a+delta*b for a, b in zip(u, v)])
        p = comb((1, base), (-1, outer(u)), (1, outer(w)))
        check("projection", min(map(min, p)) < 0)
        close("projection", hs2(comb((1, mul(p, p)), (-1, p))), 0)
        l = [p[i][i] for i in range(n)]
        r = make(n, lambda i, j: p[i][j]/sqrt(l[i]*l[j]))
        d = [sum(l[j]*x*x*(1-x) for j, x in enumerate(row)) for row in r]
        cost = dot(l, d)
        check("projection", 0 < max(d) < 1/2048)
        for i, row in enumerate(r):
            for j, x in enumerate(row):
                check("projection", x >= .875 if i//2 == j//2 else abs(x) <= .25)
        def psi(x):
            x = max(-1, min(1, x))
            return 2/pi*(sqrt(1-x*x)+x*asin(x)-1)
        cov = make(n, lambda i, j: sqrt(l[i]*l[j])*psi(r[i][j]))
        left = tr(cov)-tr(mul(p, cov))
        check("projection", left >= .5*psi(1)*cost-1e-13)
        for i, row in enumerate(cov):
            check("projection", dot(row, [sqrt(a) for a in l])
                  <= psi(1)*sqrt(l[i])+1e-12)
        f = [[sqrt(l[i]/(l[2*j]+l[2*j+1]))*int(i//2 == j)
              for j in range(4)] for i in range(n)]
        cols = mul(p, f)
        cut = list(map(cap, cols))
        initial = hs2(comb((1, cols), (-1, f)))
        final = hs2(comb((1, cut), (-1, f)))
        check("projection", initial <= 4*cost)
        check("projection", final <= 2*initial+1e-13)
        for lead, rest in ((.55, .08), (.8, .12), (.9, .3)):
            t = comb((rest, eye(n)), (lead-rest, p), (1-lead, fixed))
            check("energy", min(map(min, t)) > 0)
            dmat = comb((1, eye(n)), (-1, t))
            energy = lambda arr: sum(quad(row, dmat) for row in trans(arr))
            check("energy", energy(cols) <= tr(mul(p, dmat))+1e-12)
            check("energy", energy(cut) <= 2*energy(cols)+1e-12)
            for signs in product((-1, 0, 1), repeat=4):
                pieces = [[s*z for z in col] for s, col in zip(signs, trans(cut))]
                check("energy", quad(list(map(sum, trans(pieces))), dmat)
                      <= 2*sum(quad(row, dmat) for row in pieces)+1e-12)


def thermal_test(nblocks, main, hidden, exposed):
    """每组两点同时受半移翻转，最后一组无编号。用分数保持精确。"""
    n = nblocks*2
    g = [(i//2)+1 for i in range(n)]
    d = [hidden if j+1 < nblocks else exposed for j in range(nblocks)]
    p0 = make(n, lambda i, j: F(g[i]*g[j], dot(g, g)))
    p = make(n, lambda i, j: F(i//2 == j//2, 2))
    odd = comb((1, eye(n)), (-1, p))
    t = make(n, lambda i, j: (main*p[i][j]+(1-main)*p0[i][j]
                               + d[i//2]*odd[i][j]))
    check("true-kernel", min(map(min, t)) > 0)
    check("true-kernel", [dot(g, row) for row in t] == g)
    check("true-kernel", mul(p, t) == mul(t, p))
    groups = [list(range(2*a, 2*a+2)) for a in range(nblocks-1)]
    def restrict(block):
        return make(n, lambda i, j: t[i][j] if i in block and j in block else 0)
    partials = [restrict(block) for block in groups]
    theta = [sum(t[block[0]][j] for j in block) for block in groups]
    for x in product((-2, 1), repeat=n):
        y = [((-1)**j)*(j+1) for j in range(n)]
        arr = [[v, w, 1-v] for v, w in zip(x, y)]
        for rows in (arr, list(map(cap, arr))):
            energy = sum(dot(col, col)-quad(col, t) for col in trans(rows))
            direct = sum(t[i][j]*g[i]*g[j] * sum((F(a, g[i])-F(b, g[j]))**2
                         for a, b in zip(rows[i], rows[j]))/2
                         for i in range(n) for j in range(n))
            check("ground-transform", energy == direct)
            if rows is arr:
                original = energy
            else:
                check("ground-transform", energy <= 2*original)
    for r, ell in ((1, 2), (2, 2), (3, 3), (5, 4)):
        k = 2*r*ell
        wr = power(t, r)
        w = power(t, k//2)
        full = mul(w, w)
        circle = tr(full)
        oddmass = tr(mul(odd, full))
        check("true-kernel", oddmass == sum(x**k for x in d))
        check("true-kernel", circle == 1+(nblocks-1)*main**k+oddmass)
        parts = [power(a, r) for a in partials]
        for idx, block in enumerate(parts):
            check("isolation", tr(block) == theta[idx]**r + hidden**r)
            check("isolation", tr(power(block, 2*ell)) == theta[idx]**k + hidden**k)
        au = comb(*[(1, a) for a in parts])
        jmat = comb((1, wr), (-1, au))
        check("rejection", min(map(min, jmat)) >= 0)
        check("rejection", hs2(jmat) <= hs2(wr)-hs2(au))
        tr_defect = tr(mul(p, comb((2, eye(n)), (-1, au), (-1, wr))))
        check("short-arc", hs2(mul(jmat, p)) <= 2*tr_defect)
        check("rejection", tr(mul(odd, au)) == (nblocks-1)*hidden**r)
        check("rejection", tr(mul(jmat, power(t, k-r))) <= circle-hs2(power(au, ell)))
        f = power(jmat, ell)
        check("rejection", hs2(f) <= hs2(jmat))
        of = mul(odd, f)
        check("rejection", hs2(of) == exposed**k)
        check("rejection", hs2(f) >= 2*hs2(of))
        check("rejection", hs2(mul(odd, comb((1, w), (-1, f))))
              == (nblocks-1)*hidden**k)
        for ker in (f, w):
            accepted = sum(max(0, row[j]-row[j^1])**2
                           for row in ker for j in range(n))
            check("acceptance", accepted == 2*hs2(mul(odd, ker)))
        err = sum(abs(max(0, x[j]-x[j^1])**2-max(0, y[j]-y[j^1])**2)
                  for x, y in zip(w, f) for j in range(n))
        check("acceptance", err == 2*(nblocks-1)*hidden**k)
        for z in product((-1, 1), repeat=n):
            check("rejection", quad(z, jmat) >= F(-dot(z, z), 2))
    return t, groups


def enumerate_loops(t, groups, r, ell):
    """只把矩阵当一步，沿裸格闭路直接相乘，核算 IS3、IS17–23。"""
    from math import lcm
    n = len(t)
    k = 2*r*ell
    den = lcm(*(x.denominator for row in t for x in row))
    raw = [[int(x*den) for x in row] for row in t]
    tags = [next((j for j, group in enumerate(groups) if i in group), -1)
            for i in range(n)]
    def resident(states):
        tag = tags[states[0]]
        return tag >= 0 and all(tags[x] == tag for x in states)
    grid = make(n, lambda i, j: 0)
    escaped = make(n, lambda i, j: 0)
    two = [0]*k
    total = good = no_window = first = extra = 0
    for path in product(range(n), repeat=k):
        a = 1
        for i, x in enumerate(path):
            a *= raw[path[i-1]][x]
        total += a
        doubled = path+path
        if resident(path):
            good += a
        first += a*int(not resident(doubled[:r+1]))
        for i, y in enumerate(path):
            if tags[path[0]] < 0 or tags[path[0]] != tags[y]:
                two[i] += a
        misses = [i for i in range(0, k, r) if not resident(doubled[i:i+r+1])]
        check("short-arc", bool(misses) == (not resident(path)))
        if len(misses) == 1:
            i = misses[0]
            check("short-arc", resident(doubled[i+r:i+k+1]))
        extra += a*max(0, len(misses)-1)
        failed = len(misses) == 2*ell
        if failed:
            x, y = path[0], path[k//2]
            grid[x][y] += a
            if any(tags[z] >= 0 for z in path):
                escaped[x][y] += a
        no_run = all(not resident(doubled[i:i+2*r+1]) for i in range(k))
        if no_run:
            no_window += a
        check("bare-loops", not failed or no_run)
    def sub(idx):
        return make(n, lambda i, j: raw[i][j] if i in idx and j in idx else 0)
    a = [sub(group) for group in groups]
    jmat = comb((1, power(raw, r)), *[(-1, power(z, r)) for z in a])
    f = power(jmat, ell)
    check("bare-loops", total == tr(power(raw, k)))
    check("bare-loops", good == sum(tr(power(z, k)) for z in a))
    check("bare-loops", max(two) == two[k//2])
    check("bare-loops", first == tr(mul(jmat, power(raw, k-r))))
    check("short-arc", extra == 2*ell*first - (total-good))
    check("bare-loops", hs2(f) <= no_window <= total-good)
    check("bare-loops", grid == make(n, lambda i, j: f[i][j]**2))
    g = make(n, lambda i, j: max(0, f[i][j]-f[i][j^1]))
    check("bare-loops", hs2(g) == 2*(den*(t[-1][-1]-t[-1][-2]))**k)
    bad = sum(F(escaped[i][j]*g[i][j]**2, f[i][j]**2)
              for i in range(n) for j in range(n) if f[i][j])
    outside = [i for i in range(n) if tags[i] == -1]
    jh = comb((1, power(raw, k//2)), (-1, power(sub(outside), k//2)))
    check("bare-loops", bad <= 2*sum(jh[i][j]*abs(f[i][j]-f[i][j^1])
                                   for i in range(n) for j in range(n)))


def bridges():
    """对两张两态带直接算总变差，对应 IS16。"""
    for q in (F(1, 20), F(1, 4), F(1, 2), F(3, 4), F(99, 100)):
        def b(p, x, y):
            return (1+(1 if x == y else -1)*q**p)/2
        for left, right, gap1, gap2 in product((1, 2, 5), repeat=4):
            size = left+right+gap1+gap2
            actual = approximate = error = 0
            for x, y, z, w in product((0, 1), repeat=4):
                r = b(left, x, y)*b(right, z, w)
                p = r*b(gap1, y, z)*b(gap2, w, x)/(1+q**size)
                independent = r/4
                actual += p
                approximate += independent
                error += abs(p-independent)
            check("bridges", actual == approximate == 1)
            check("bridges", error <= q**gap1 + q**gap2 + q**size)


def sturm_root(n, b, mu, paired):
    """一端归一，按特征递推，取反对称根或 Dirichlet 零端。"""
    conductance = n*b
    def solve(length):
        def residual(lam):
            prev, cur = 1.0, 1-lam/conductance
            for _ in range(1, length):
                prev, cur = cur, (2-lam*mu/conductance)*cur-prev
            return cur+int(paired)
        ideal = (1+int(paired))*conductance/length
        lo, hi = ideal/2, 1.5*ideal
        check("string", residual(lo) > 0 > residual(hi))
        for _ in range(65):
            mid = (lo+hi)/2
            if residual(mid) > 0:
                lo = mid
            else:
                hi = mid
        check("string", lo <= ideal*(1+1e-11))
        check("string", hi >= ideal*(1-4*n*n*mu-1e-11))
        return (lo+hi)/2
    return solve


def sharpness():
    ratios = []
    for n in (3, 5, 7, 9, 13, 21, 31, 63):
        for mu in (1e-8, 1e-7):
            b = 1/(n*n)
            gamma = sturm_root(n, b, mu, True)(n)
            check("string", gamma >= 2*b*(1-8*n*mu-1e-11))
            one = sturm_root(n, b, mu, False)
            roots = [None]+[one(i) for i in range(1, n+1)]
            for i in range(1, n+1):
                for j in range(1, n+2-i):
                    check("string", F(1, i)+F(1, j) >= F(4, n+1))
                    check("string", roots[i]+roots[j] >=
                          4*n*b/(n+1)*(1-4*n*n*mu-1e-11))
        m0 = n**16+1
        b, mu = m0**-.5, float(m0)**-8
        # 无量纲递推避免 b 极小时把 1 与 b 直接相减。
        split = sturm_root(n, b, mu, False)((n+1)//2)
        pair = sturm_root(n, b, mu, True)(n)
        ratio = (-expm1(-split)+.5*expm1(-pair))/(1+.5*expm1(-pair))/b
        close("sharpness", split/b, 2*n/(n+1))
        check("sharpness", abs(ratio-(n-1)/(n+1)) < 4*b+2e-11)
        ratios.append((n, split/b, ratio))
    check("sharpness", all(a[2] < b[2] for a, b in zip(ratios, ratios[1:])))
    for gamma in (1, .5, .1, .01, .001):
        val = (1+exp(-gamma))/(2*exp(-gamma))
        check("reserve", 1 < val < 1+gamma)
        close("reserve", val, (exp(gamma)+1)/2)
    return ratios


def physical_checks():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for copies in (1, 3):
        aff = (2*sqrt(v1*v3)/(v1+v3))**(2*copies)
        check("controls", 0 < aff < 1)
    def theta(z):
        return 1+2*sum(exp(-pi*z*j*j) for j in range(1, 80))
    for rho, coupling in product((.5, 1., 2.), (.75, 1., 1.5)):
        x, length = 128, 1.
        def flux(q, y):
            vals = [theta(rho*q*coupling**power*d*d/(y*length))
                    for d in (x, y, length) for power in (-2, 2)]
            out = 1.
            for v in vals:
                out *= v**3
            return out
        k1, k2, k3 = [flux(q, x) for q in (1, 2, 3)]
        close("controls", k1/(x/rho)**3, 1)
        close("controls", k1*k3/k2**2, 64/27)
        close("controls", flux(1, 2),
              (theta(rho*coupling**2*2)*theta(rho/(coupling**2)*2)
               *theta(rho*coupling**2/2)*theta(rho/(coupling**2)/2))**3)
    for z in (F(1, 5), F(2, 3), F(9, 10)):
        check("controls", (1+z)*(1+z**3)-(1+z*z)**2 == z*(1-z)**2 > 0)
    for constant in (F(1, 16), F(1, 32)):
        for r in (10, 20, 50, 100, 200):
            check("controls", exp(-float((constant*r)**2/72)) >
                  exp(-float((constant*2*r)**2/72)))



def resolvent_rows():
    """异质首函数、真实预解、留空状态，逐行用精确有理数检查 IS12–13a。"""
    for g in ([1, 1, 1, 1], [13, 2, 1, 1, 1], [27, 9, 3, 1, 1, 12],
              [2, 3, 5, 11, 17, 29, 31]):
        n = len(g)
        p0 = make(n, lambda i, j: F(g[i]*g[j], dot(g, g)))
        a = comb((1, eye(n)), (-1, p0))
        for k, speed, tau in product((4, 16), (F(1, 10), F(4, 5)),
                                     (F(1, 20), F(1, 3), F(1), F(10))):
            t = comb((1, eye(n)), (-speed/k, a))
            h = comb((k, eye(n)), (-k, t))
            inverse = comb((1, eye(n)), (tau, h))
            r = comb((1, p0), (1/(1+tau*speed), a))
            check("resolvent", mul(inverse, r) == eye(n))
            for size in (n-1, n):
                # G 是 R 的左上块。正首向量正比于被保留的 g 坐标。
                beta = g[:size]
                rho = 1/(1+tau*speed) + (tau*speed)/(1+tau*speed)*F(
                    dot(beta, beta), dot(g, g))
                total = [dot(beta, row[:size]) for row in r]
                active = [0]*n
                for i in range(size):
                    check("resolvent", total[i] == rho*beta[i] <= beta[i])
                    deficit = 1-r[i][i]
                    u = [2*r[j][i]-total[j]/beta[i] for j in range(n)]
                    z = [max(0, x) for x in u]
                    active = [cnt+int(value > 0) for cnt, value in zip(active, z)]
                    check("resolvent", 1-2*deficit <= z[i])
                    check("resolvent", all(dot(row, u) <= int(j == i)
                         for j, row in enumerate(inverse)))
                    check("resolvent", 0 <= deficit <= tau*quad(eye(n)[i], h))
                    sq = dot(z, z)
                    cost = tau*quad(z, h)
                    check("resolvent", 0 <= cost <= z[i]-sq)
                    check("resolvent", (cost+sq)**2 <= sq <= 1)
                    if deficit <= F(1, 4):
                        check("resolvent", cost/sq <=
                              2*deficit/(1-2*deficit) <= 2*deficit+8*deficit**2)
                check("resolvent", max(active) <= 1)
    # 故意使两列在第三个状态同时为正，检验逐点截断。
    for speed in (F(1, 2), F(2, 3), F(3, 4)):
        for tau in (F(1, 8), F(1, 2), F(1), F(6)):
            h = [[speed, 0, -speed], [0, speed, -speed],
                 [-speed, -speed, 2*speed]]
            p0 = make(3, lambda i, j: F(1, 3))
            antisym = [[F(1, 2), F(-1, 2), 0], [F(-1, 2), F(1, 2), 0],
                       [0, 0, 0]]
            rest = comb((1, eye(3)), (-1, p0), (-1, antisym))
            r = comb((1, p0), (1/(1+tau*speed), antisym),
                     (1/(1+3*tau*speed), rest))
            check("resolvent", mul(comb((1, eye(3)), (tau, h)), r) == eye(3))
            check("resolvent", r[2][0] == r[2][1] > 0)
            z = [max(0, row[0]-row[1]) for row in r]
            check("resolvent", z == [1/(1+tau*speed), 0, 0])
            check("resolvent", tau*quad(z, h) == z[0]*(1-z[0]))


def projection_identity():
    """R6 中每个组的 q 可偏离一，故必须逐组保留 1−q。"""
    x = [F(3, 5), F(4, 5), 0, 0]
    y = [0, 0, F(5, 13), F(12, 13)]
    p = comb((1, outer(x)), (1, outer(y)))
    for members in ((0,), (1,), (0, 1), (0, 1, 2), (0, 1, 2, 3)):
        q = sum(p[i][i] for i in members)
        f = [x[i]+y[i] if i in members else 0 for i in range(4)]
        cost = sum(f[i]*f[j]*(f[i]*f[j]-p[i][j])
                   for i in members for j in members)
        check("weights", 1-quad(f, p)/q == 1-q+cost/q)


def odd_cutoffs():
    """IS24a 的正负本征值分开上控。J 可以有负根，且两矩阵不必对易。"""
    negative = 0
    for b, c1, c2 in product(range(1, 6), repeat=3):
        t = [[F(1, 2), F(b, 10)], [F(b, 10), F(1, 2)]]
        c = [[F(c1, 10), 0], [0, F(c2, 10)]]
        j = comb((1, t), (-1, c))
        if j[0][0]*j[1][1] < j[0][1]**2:
            negative += 1
        for ell in (1, 2, 3, 9):
            f, w = power(j, ell), power(t, ell)
            penalty = tr(power(c, 2*ell))
            short = ell*max(c[0][0], c[1][1])*tr(w)
            check("odd-cut", hs2(f) <= hs2(w)+penalty)
            check("odd-cut", tr(mul(f, w)) >= hs2(w)-short)
            check("odd-cut", hs2(comb((1, f), (-1, w))) <= 2*short+penalty)
    check("odd-cut", negative > 0)
    for u, v, factor in product(range(1, 8), range(-8, 9), range(1, 7)):
        first = F(u, 2)
        second = F(v, 2)
        leak = min(u, factor)
        left = leak*(2*first)**2/u
        upper = 4*factor*abs(second) if first <= 2*abs(second) else 16*(first-second)**2
        check("odd-cut", left <= upper)


def main():
    exact_dilation()
    lipschitz_checks()
    projection_identity()
    resolvent_rows()
    odd_cutoffs()
    perturbed_projection()
    for num, main_ev, hidden_ev, odd_ev in (
        (2, F(4, 5), F(1, 10), F(81, 100)),
        (3, F(7, 8), F(1, 5), F(9, 10)),
        (4, F(9, 10), F(1, 20), F(23, 25)),
    ):
        t, groups = thermal_test(num, main_ev, hidden_ev, odd_ev)
        if num == 2:
            enumerate_loops(t, groups, r=2, ell=2)
        if num == 3:
            enumerate_loops(t, groups, r=1, ell=3)
    bridges()
    ratios = sharpness()
    physical_checks()
    for name in sorted(counts):
        print(name, counts[name])
    print("sharpness (edges, energy/b, escape/b)", ratios[-1])
    print("passed", sum(counts.values()), "largest relative error", largest)


if __name__ == "__main__":
    main()


