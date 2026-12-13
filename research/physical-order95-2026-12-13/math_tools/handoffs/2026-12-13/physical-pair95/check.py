"""离线复核，标准库，无文件读写。

有限矩阵用浮点复核，另用 Fraction 逐项核对随机留存的分解。
不对连续极限、真实 Wilson 上端或 Gamma 随机样本作数值假设。
"""

from fractions import Fraction as F
from itertools import product
from math import comb, exp, expm1, fsum, hypot, log, log1p, sqrt
from random import Random


def close(x, y, tol=1e-9):
    if abs(x-y) > tol * (1+abs(x)+abs(y)):
        raise AssertionError((x, y, tol))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def trans(a):
    return [list(r) for r in zip(*a)]


def mul(a, b):
    cols = trans(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def mpow(a, k):
    out = eye(len(a))
    while k:
        if k & 1:
            out = mul(out, a)
        k //= 2
        if k:
            a = mul(a, a)
    return out


def scale(a, c):
    return [[x*c for x in row] for row in a]


def each(a, b, fn):
    return [[fn(x, y) for x, y in zip(r, s)] for r, s in zip(a, b)]


def had(a, b):
    return each(a, b, lambda x, y: x*y)


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def total(a):
    return sum(map(sum, a))


def vals(a):
    """实对称矩阵的最大非对角元 Jacobi 迭代。"""
    n = len(a)
    w = [row[:] for row in a]
    for _ in range(100*n*n):
        m, i, j = max((abs(w[i][j]), i, j) for i in range(n) for j in range(i))
        if m <= 2e-15*max(1, max(abs(w[k][k]) for k in range(n))):
            break
        t = (w[j][j]-w[i][i])/(2*w[i][j])
        t = (1 if t >= 0 else -1)/(abs(t)+hypot(1, t))
        c = 1/hypot(1, t)
        s = c*t
        w[i][i] -= t*w[i][j]
        w[j][j] += t*w[i][j]
        w[i][j] = w[j][i] = 0.0
        for k in range(n):
            if k not in (i, j):
                x, y = w[k][i], w[k][j]
                w[k][i] = w[i][k] = c*x-s*y
                w[k][j] = w[j][k] = s*x+c*y
    else:
        raise AssertionError("Jacobi did not converge")
    e = [w[i][i] for i in range(n)]
    close(sum(e), trace(a), 2e-12)
    close(sum(v*v for v in e), total(had(a, a)), 2e-12)
    return e


def lp(x, p):
    a = max(x)
    return a*sum((y/a)**p for y in x)**(1/p) if a else 0.0


def schatten(a, p):
    return lp([sqrt(max(0, x)) for x in vals(mul(trans(a), a))], p)


def normed(a, p):
    return scale(a, 1/schatten(a, p))


def positive_norm(a, p):
    return lp([max(0, x) for x in vals(a)], p)


def posterior(l, m, w):
    # 用三个独立输入矩阵直接列三张片。
    n = len(l)
    out = []
    for i, j, k in product(range(n), repeat=3):
        x = l[i][j]*m[i][k]*w[j][k]
        y = l[i][k]*m[i][j]*w[k][j]
        out.append((x-y)**2/(2*(x+y)) if x+y else 0)
    return fsum(out)


def jq(l, m):
    b = mul(trans(l), m)
    j = each(b, trans(b), lambda x, y: (x+y)/2)
    q = [[0.0]*len(j) for _ in j]
    for i, v, w in product(range(len(j)), repeat=3):
        x = l[i][v]*m[i][w]
        y = m[i][v]*l[i][w]
        q[v][w] += 2*x*y/(x+y) if x+y else 0
    assert min(vals(q)) > -1e-11
    return j, q


def eps(p, l, c):
    return max(0.0, 1-total(each(p, had(l, c), lambda x, y: sqrt(x*y))))


def cell_check(p, l, c):
    # 计数测度下的非等大胞，按正交归一的胞指标压缩。
    cells = [[0], list(range(1, len(p)))]
    def comp(z, a, b):
        return sum(z[i][j] for i in a for j in b)/sqrt(len(a)*len(b))
    lower, exact, upper = 0.0, 0.0, 0.0
    for a, b in product(cells, repeat=2):
        weights = [p[i][j] for i in a for j in b]
        m = comp(l, a, b)*comp(c, a, b)
        h = log(max(weights)/min(weights))
        u = sqrt(m*sum(weights))
        upper += u
        lower += exp(-h/2)*u
        exact += sum(sqrt(x*m/len(weights)) for x in weights)
    assert lower <= exact+1e-12 and exact <= upper+1e-12
    assert upper <= 1+1e-9


def pair_checks():
    rng = Random(95131)
    cases, max_tail, strict = 0, 0.0, 0
    for n in (3, 4, 5):
        for R, l, delta in ((12, 5, 1), (17, 2, 3), (20, 4, 1), (23, 3, 4)):
            a = [[(2.8 if i == j else 0)+rng.uniform(.02, .34)
                  for j in range(n)] for i in range(n)]
            t = mul(a, trans(a))
            t = scale(t, trace(mpow(t, R))**(-1/R))
            x, y, z = l, l+delta, R-2*l-delta
            lens = (x, y, z)
            true = [mpow(t, k) for k in lens]
            dual = [mpow(t, R-k) for k in lens]
            p = [had(h, j) for h, j in zip(true, dual)]
            for k, u, v, prob in zip(lens, true, dual, p):
                close(total(prob), 1)
                close(schatten(u, R/k), 1, 1e-8)
                close(schatten(v, R/(R-k)), 1, 1e-8)
            tf = posterior(*true)
            tn = posterior(true[0], dual[1], mpow(t, delta))
            assert tf <= 4*tn+1e-10
            cell_check(p[0], true[0], dual[0])
            for noise in (0, .001, .04, .25, "common", "rows"):
                def pert(mat, k):
                    r = noise if isinstance(noise, (int, float)) else .003
                    return normed([[v*(1+r*rng.uniform(-1, 1)) for v in row]
                                   for row in mat], R/k)
                if noise == 0:
                    trial, rev = true, dual
                else:
                    trial = [pert(q, k) for q, k in zip(true, lens)]
                    rev = [pert(q, R-k) for q, k in zip(dual, lens)]
                if noise in ("common", "rows"):
                    mult = [1 if noise == "common" else rng.uniform(.8, 1.2)
                            for _ in range(n)]
                    trial[1] = normed([[v*mult[i] for v in row]
                                       for i, row in enumerate(trial[0])], R/y)
                e = [eps(a, b, c) for a, b, c in zip(p, trial, rev)]
                for i in range(3):
                    pairs = list(product(range(n), repeat=2))
                    ex = sum(p[i][v][w]*sqrt(trial[i][v][w]/true[i][v][w])
                             for v, w in pairs)
                    assert 1-ex <= 2*e[i]+1e-11
                    score = sum(p[i][v][w]*log(trial[i][v][w]/true[i][v][w])
                                for v, w in pairs)
                    assert score <= 1e-10
                tg = posterior(trial[0], trial[1], true[2])
                tg3 = posterior(*trial)
                b = 2*(sqrt(e[0])+sqrt(e[1]))**2
                assert abs(sqrt(tg)-sqrt(tf)) <= 2*sqrt(2*b)+1e-9
                assert abs(sqrt(tg3)-sqrt(tf)) <= 4*sum(map(sqrt, e))+1e-9
                j, q = jq(trial[0], trial[1])
                close(tg, total(had(true[2], each(j, q, lambda v, w: v-w))))
                if noise in ("rows", "common"):
                    close(tg, 0)
                    assert sqrt(tf) <= 2*sqrt(2*b)+1e-10
                last = 1e10
                for tau in (1, 2, 8, 64, 1024, 65536):
                    h = each(j, q, lambda v, w: tau*v-w)
                    bound = positive_norm(h, R/(x+y))-(tau-1)*max(0, 1-b)**2
                    assert tg <= bound+1e-8
                    if noise == 0:
                        assert bound <= last+1e-8
                        last = bound
                    if tau == 1:
                        assert bound <= 1+1e-10
                        strict += int(sqrt(max(0, bound))+2*sqrt(2*b) < .99)
                if noise == 0:
                    max_tail = max(max_tail, abs(last-tf))
                cases += 1
    assert max_tail < 1e-5 and strict >= 12
    return cases, strict, max_tail


def level_checks():
    # 小半群直接枚举，独立核对层号式。
    R, l, n, M = 6, 2, 3, 8
    Z = 1+n*(1-1/M)
    pts = list(product(range(M), repeat=n))
    root = pts[0]
    def lev(x, y):
        return max([0]+[i+1 for i in range(n) if x[i] != y[i]])
    def kernel(t, j):
        prev, value = 0.0, 0.0
        for i in range(n+1):
            a = 2**(-(n-i)*t/l)
            if j <= i:
                value += (a-prev)*M**(-i)
            prev = a
        return value
    for t in (l, l+1):
        a, b = 2**(-t/l), 2**(-(R-t)/l)
        p = [0.0]*(n+1)
        for x in pts:
            j = lev(x, root)
            p[j] += kernel(t, j)*kernel(R-t, j)*M**n/Z
        close(sum(p), 1)
        for j in range(1, n+1):
            close(p[j], (1-1/M)/Z*(1-a**(n-j+1))*(1-b**(n-j+1)))
    m = R-2*l-1
    f = [[0.0]*(n+1) for _ in range(n+1)]
    af = 0
    for x, y in product(pts, repeat=2):
        j, k = lev(root, x), lev(root, y)
        w = kernel(m, lev(x, y))*M**n/Z
        v1 = w*kernel(l, j)*kernel(l+1, k)
        v2 = w*kernel(l, k)*kernel(l+1, j)
        f[j][k] += v1
        af += sqrt(v1*v2)
    close(total(f), 1)
    close(af, total(each(f, trans(f), lambda x, y: sqrt(x*y))))
    for k in range(2, n+1):
        nj = (1-1/M)*M**(k-1)
        close(f[k-1][k], M**n/Z*nj*nj*M*kernel(l, k-1)*kernel(l+1, k)*kernel(m, k))
    # 大参数采用已证明的相邻层公式，不建巨型原状态表。
    rows = []
    for l in (4, 8, 12, 16, 20):
        n = 4*((2**l+l-1)//l)
        r = l*n
        a, ap, inv = .5, 2**(-1-1/l), 2.0**(-n)
        am = inv/(a*ap)
        z = 1+n*(1-inv)
        def p(j, x):
            return (1-inv)/z*(1-x**(n-j+1))*(1-(inv/x)**(n-j+1))
        def geom(j, t):
            return (1-t**(n-j+1))/(1-t)
        def adj(k, x, y):
            return ((1-inv)**2/z*x*(1-x)*(1-y)*(1-am)
                    *geom(k-1, inv/x)*geom(k, inv/y)*geom(k, a*ap))
        tv = l*l*fsum(abs(p(j, a)-p(j, ap)) for j in range(1, n+1))
        lost = fsum((sqrt(adj(k, a, ap))-sqrt(adj(k, ap, a)))**2
                    for k in range(2, n+1))
        floor = -expm1(l*l*log1p(-lost))
        assert 0 < tv*r/(l*l) < 2 and .004 < floor < .03
        rows.append((l, tv*r/(l*l), floor))
    return af, rows


def retention_checks():
    # 有理参数下，直接给定一个非退化留存分布，核对第 2–4 节的抽取恒等式。
    d, M, R, l = 2, 3, 5, 1
    vs = (F(1, 4), F(1, 2))
    pts = list(product(range(M), repeat=d))
    def p(w, z, x):
        return w*int(z == x)+(1-w)/M
    def prod(z):
        out = F(1)
        for t in z:
            out *= t
        return out
    t = [[sum(prod(p(v, i, j) for i, j in zip(x, y)) for v in vs)/2
          for y in pts] for x in pts]
    lam = [sum(v**k for v in vs)/2 for k in range(d+1)]
    z = trace(mpow(t, R))
    assert z == sum(comb(d, k)*(M-1)**k*lam[k]**R for k in range(d+1))
    m = R-2*l-1
    ka, kb, km = mpow(t, l), mpow(t, l+1), mpow(t, m)
    direct = [[len(pts)*ka[0][i]*kb[0][j]*km[i][j]/z
               for j in range(len(pts))] for i in range(len(pts))]
    mixture = [[F(0)]*len(pts) for _ in pts]
    for steps in product(vs, repeat=R):
        a, h, b = prod(steps[:l]), prod(steps[l:l+m]), prod(steps[l+m:])
        def rem(v, w):
            return ((1-h)*p(a, 0, v)*p(b, 0, w)
                    +h*(M*p(a, 0, v)*p(b, 0, v)*int(v == w)
                        -(M-1)*a*b*int(v == w == 0)))
        r = [[rem(i, j) for j in range(M)] for i in range(M)]
        assert total(r) == 1 and min(map(min, r)) >= 0
        assert sum(r[0]) == (1-b*h)*p(a, 0, 0)+b*h
        for mask in product((0, 1), repeat=d):
            weight = ((M-1)*a*b*h)**sum(mask)/(z*2**R)
            for i, x in enumerate(pts):
                for j, y in enumerate(pts):
                    mixture[i][j] += weight*prod(
                        int(v == w == 0) if flag else r[v][w]
                        for flag, v, w in zip(mask, x, y))
    assert mixture == direct and total(mixture) == 1
    # Gamma 积分的有限乘积消项，以及单步比值。
    for d in (3, 5, 7):
        n = d**4
        previous = None
        for k in range(d+1):
            m = prod(F(j*(j+d), (j+k)*(j+d-k)) for j in range(1, n+1))
            f = prod(F(n+d-k+i, n+i) for i in range(1, k+1))
            assert m == f/comb(d, k)
            if previous is not None:
                assert m/previous == F(k*(n+d-k+1), (d-k+1)*(n+k))
            previous = m
    # 穷举公共均匀分位耦合中可能的首次命中次序。
    d = 5
    law = [F(2**(d-i), 2**(d+1)-1) for i in range(d+1)]
    checked = 0
    for hits in product(range(d+1), repeat=d):
        image = [k+sum(v <= k for v in hits[k:]) for k in range(d+1)]
        assert all(x <= y for x, y in zip(image, image[1:]))
        missing = set(range(d+1))-set(image)
        equal = sum(x == y for x, y in zip(image, image[1:]))
        assert equal == len(missing) and equal <= sum(v <= i for i, v in enumerate(hits))
        pushed = [F(0)]*(d+1)
        for i, j in enumerate(image):
            pushed[j] += law[i]
        assert sum(abs(x-y) for x, y in zip(law, pushed))/2 == sum(law[j] for j in missing)
        checked += 1
    return len(pts)**2, checked


def tail_checks():
    """独立列举真带的四座桥及中段四片，核对两个指数费用。"""
    rng = Random(95137)
    checks, worst = 0, 0
    for n, R, l, delta in ((3, 11, 2, 2), (4, 13, 3, 2), (3, 8, 3, 1)):
        a = [[(1.4 if i == j else 0)+rng.uniform(.01, .33)
              for j in range(n)] for i in range(n)]
        t = mul(a, trans(a))
        t = scale(t, trace(mpow(t, R))**(-1/R))
        m = R-2*l-delta
        k = [mpow(t, j) for j in range(R+delta+1)]
        x, y, p, q = k[l], k[l+delta], k[R-l], k[R-l-delta]
        true_p, true_q = had(x, p), had(y, q)
        tv = total(each(true_p, true_q, lambda v, w: abs(v-w)))/2
        short_log = each(x, y, lambda s, u: log(u/s))
        far = {}
        for z, i, j in product(range(n), repeat=3):
            far[z, i, j] = x[z][i]*k[m][i][j]*y[z][j]
        close(sum(far.values()), 1)
        # (T3) 两份远票与移动试验同在一次条件耦合内。
        for width in range(m+1):
            def bridge(z, u, w):
                return [(y[z][i]/x[z][i],
                         x[z][i]*k[w][i][u]/k[l+w][z][u])
                        for i in range(n) if k[w][i][u] > 0]
            fields = [0.0]*6
            for z, u in product(range(n), repeat=2):
                w1, w2 = width, m-width
                lam = k[l+w1][z][u]*k[l+w2][z][u]
                a = k[l+w1+delta][z][u]/k[l+w1][z][u]
                tables = (bridge(z, u, w1), bridge(z, u, w2),
                          bridge(u, z, w1), bridge(u, z, w2))
                for (s, r1), (v, r2), (sp, r3), (vp, r4) in product(*tables):
                    mass = lam*a*r1*r2*r3*r4*(s/a)*(sp/a)
                    close((s/v)*(sp/vp)*(v/sp), s/vp)
                    for j, value in enumerate((1, v/sp, vp/s, log(s/v), log(sp/vp),
                                               (s-v)/(s+v))):
                        fields[j] += mass*value
            for z in fields[:3]:
                close(z, 1)
            close(fields[3], fields[4])
            close(fields[5], posterior(x, y, k[m]))
            checks += 1
        # (T5) 逐锚点核对余项期望。
        for z in range(n):
            f = [x[z][i]/y[z][i] for i in range(n)]
            g = [x[z][i]/q[z][i] for i in range(n)]
            sums = [0.0]*6
            for i, j, w, ip in product(range(n), repeat=4):
                mass = (x[z][i]*k[delta][i][j]*k[m-delta][j][w]
                        *k[delta][w][ip]*x[z][ip]/k[R][z][z])
                r1, r2 = g[i]/g[j], g[ip]/g[w]
                rf = f[i]/f[w]
                u1 = sqrt(f[i]/f[j])/r1
                u2 = sqrt(f[ip]/f[w])/r2
                u3 = f[j]/f[ip]
                close(u1*u1*u2*u2*u3, rf/(r1*r1*r2*r2))
                for h, v in enumerate((1, u1, u2, u3, (rf/(r1*r1*r2*r2))**.2, 1/rf)):
                    sums[h] += mass*v
            close(sums[0], 1)
            close(sums[3], 1)
            close(sums[5], 1)
            assert max(sums) < 1+1e-10
            worst = max(worst, sums[4])
            checks += 1
        # (T6) 移动截断只用两列边缘。
        for h in (.005, .02, .1, 1):
            J = log(trace(k[R-delta])*trace(k[R+delta]))
            gain, tail = 0, 0
            for (z, i, j), prob in far.items():
                d = short_log[z][j]-short_log[z][i]
                close(d, log(prob/far[z, j, i]))
                if d > h:
                    tail += prob
                if d > 0:
                    gain += prob*(1-exp(-d))*d
            close(gain, total(had(short_log, each(true_q, true_p, lambda a, b: a-b))))
            for cut in (.5, 1, 5):
                assert tail <= 2*exp(-cut)+(J+2*cut+2*h)*tv/(h*(1-exp(-h)))+1e-11
            checks += 1
    return checks, worst


def mask_checks():
    """用 NEUTRAL 的有理双扇区核穷举三栏商报告的所有事件。"""
    a, b = [[4, 1], [1, 4]], [[2, 0], [0, 1]]
    idx = range(4)
    k = [[F(a[i//2][j//2]+(-1)**(i+j)*b[i//2][j//2], 2)
          for j in idx] for i in idx]
    pi = [[F(int(i//2 == j//2), 2) for j in idx] for i in idx]
    k0 = mul(k, pi)
    cnt = 0
    for R, p, q in ((8, 1, 2), (10, 2, 3), (12, 3, 4)):
        ratio = trace(mpow(k, R))/trace(mpow(k0, R))
        for pos in ((p, q), (p, R-q)):
            def report(t):
                x, y = pos
                r, s, u = mpow(t, x), mpow(t, y-x), mpow(t, R-y)
                den = trace(mpow(t, R))
                reps = [F(0)]*8
                for i, j, h in product(idx, repeat=3):
                    reps[(i//2)*4+(j//2)*2+(h//2)] += r[i][j]*s[j][h]*u[h][i]/den
                return reps
            pbar, p0 = report(k), report(k0)
            assert sum(pbar) == sum(p0) == 1 and pbar != p0
            for mask in range(256):
                ordinary = sum(x for j, x in enumerate(pbar) if mask >> j & 1)
                neutral = sum(x for j, x in enumerate(p0) if mask >> j & 1)
                assert ratio*ordinary/2 <= neutral
                assert neutral**2 <= ratio*ordinary
                cnt += 1
            swap = [4*(j//4)+2*(j % 2)+(j//2 % 2) for j in range(8)]
            L = [log(p0[j]/p0[swap[j]]) for j in range(8)]
            assert sum(x*max(0, -y) for x, y in zip(pbar, L)) <= 1+log(2/ratio)
            for h in (0.01, .1, .5, 1):
                assert sum(pbar[j] for j in range(8) if L[j] < -h) <= 2/ratio*exp(-h)
    return cnt


def report_checks():
    rng = Random(95147)
    cases = 0
    for n in (4, 5, 6):
        labels = [i % 3 for i in range(n)]
        for _ in range(4):
            k = [[(2 if i == j else 0)+rng.uniform(.01, .8)
                  for j in range(n)] for i in range(n)]
            k = mul(k, trans(k))
            R, l = 15, 3
            k = scale(k, trace(mpow(k, R))**(-1/R))
            p, q = [had(mpow(k, t), mpow(k, R-t)) for t in (l, l+1)]
            pi = list(map(sum, p))
            s = [[x*y for y in pi] for x in pi]
            def coarse(z):
                out = [[0.0]*3 for _ in range(3)]
                for i, j in product(range(n), repeat=2):
                    out[labels[i]][labels[j]] += z[i][j]
                return out
            def kl(x, y):
                return total(each(x, y, lambda a, b: a*log(a/b)))
            def tv(x, y):
                return total(each(x, y, lambda a, b: abs(a-b)))/2
            def pos(x, y, a):
                return total(each(x, y, lambda u, v: max(0, u-R**a*v)))
            def ent(prob):
                return -sum(x*log(x) for x in prob)
            bp, bq, bs = map(coarse, (p, q, s))
            bpi = list(map(sum, bp))
            mix = each(bp, bq, lambda x, y: (x+y)/2)
            h = each(mix, bs, lambda x, y: x/sqrt(y))
            close(max(vals(h)), 1)
            def trial(a):
                return [[sqrt(pi[i]*pi[j]/(bpi[labels[i]]*bpi[labels[j]]))
                         *bpi[labels[i]]**a*h[labels[i]][labels[j]]
                         for j in range(n)] for i in range(n)]
            D = 0
            for prob, a in ((p, l/R), (q, (l+1)/R)):
                L, C = trial(a), trial(1-a)
                assert schatten(L, 1/a) <= 1+1e-7
                assert schatten(C, 1/(1-a)) <= 1+1e-7
                D += kl(prob, had(L, C))
            ix = kl(p, s)+kl(q, s)
            cond = ent(bpi)-kl(mix, bs)
            close(D, ix-2*ent(bpi)+4*cond)
            assert D <= ix-2*(kl(bp, bs)+kl(bq, bs))+2*ent(bpi)+4*log(2)+1e-10
            v = tv(p, q)
            theta = v/log(R)
            w = total(each(p, s, lambda x, y: x*min(1, max(0, theta*log(x/y)))))
            aff = total(each(p, s, lambda x, y: x**(1-theta)*y**theta))
            assert (1-exp(-1))*w-theta-1e-11 <= 1-aff <= w+1e-11
            assert pos(p, s, sqrt(w)/v) <= sqrt(w)+1e-11
            for a in (0, .01, .1, 1):
                assert w <= (a+1)*v+pos(p, s, a)/(1-1/R)+1e-11
            # 随机还原后的标号可变，在模拟的两栏概率上检查 (A3)。
            mat = [[.97*int(i == j)+.03*pi[j] for j in range(n)]
                   for i in range(n)]
            px = mul(trans(mat), mul(p, mat))
            raw = labels[:]
            raw[-1] = (raw[-1]+1) % 3
            xpi = [sum(pi[t] for t in range(n) if raw[t] == i) for i in range(3)]
            mismatch = sum(pi[i]*mat[i][j] for i in range(n) for j in range(n)
                           if labels[i] != raw[j])
            for hh in (h, eye(3)):
                sh = [[s[i][j]*hh[labels[i]][labels[j]]**2/bpi[labels[j]]
                       for j in range(n)] for i in range(n)]
                lam = [[s[i][j]*(hh[raw[i]][raw[j]]+sqrt(xpi[raw[i]]*xpi[raw[j]]))**2
                        /(4*xpi[raw[j]]) for j in range(n)] for i in range(n)]
                assert total(lam) <= 1+1e-10 and total(sh) <= 1+1e-10
                for a in (0, .02, .2, 1):
                    assert pos(px, scale(lam, 8), a) <= 4*mismatch+pos(p, sh, a)+1e-10
            cases += 1
    # (B10) 三个真密度的联合样本严格使用同一批独立根。
    p0, p1 = [[.4, .1], [.1, .4]], [[.2, .3], [.3, .2]]
    q0, q1 = [[.11, .39], [.39, .11]], [[.41, .09], [.09, .41]]
    s0 = s1 = [[.25, .25], [.25, .25]]
    def cost(z):
        def mix(a, b):
            return each(a, b, lambda u, v: z*u+(1-z)*v)
        x, y, r = mix(p0, p1), mix(q0, q1), mix(s0, s1)
        return 1.05*tv(x, y)+pos(x, r, .05)
    old = 10.0
    for m in range(1, 21):
        val = sum(comb(m, j)*cost(j/m) for j in range(m+1))/2**m
        assert cost(.5)-1e-12 <= val <= old+1e-12
        old = val
    # 有限字母抽样偏差最大点，二项式精确求和。
    for t in (1, 2, 9):
        for a in (.001, .15, .5, .95):
            for m in (1, 3, 10, 20):
                def bias(s):
                    return (sum(comb(m, j)*s**j*(1-s)**(m-j)*max(0, a-t*j/m)
                                for j in range(m+1))-max(0, a-t*s))
                peak = bias(a/t)
                assert peak <= sqrt(t*a/m)/2+1e-11
                assert all(bias(j/80) <= peak+1e-11 for j in range(81))
    return cases, cost(.5), old


def main():
    n, strict, tail = pair_checks()
    print("pair certificates", n, "nontrivial tau=1 bounds", strict,
          "max tau=65536 residual", format(tail, ".3g"))
    count, ceiling = tail_checks()
    print("tail checks", count, "largest exponential mean", format(ceiling, ".9f"))
    print("exact masked events", mask_checks())
    nrep, c0, cn = report_checks()
    print("two-column reports", nrep, "population and 20-root mean upper",
          format(c0, ".6f"), format(cn, ".6f"))
    af, rows = level_checks()
    print("ladder small affinity", format(af, ".10f"))
    print("ell   R*TV_upper/ell^2   far_T_lower")
    for l, tv, floor in rows:
        print(f"{l:3d}   {tv:.9f}        {floor:.9f}")
    cells, masks = retention_checks()
    print("exact retention triple cells", cells, "monotone images", masks)
    print("PASS")


if __name__ == "__main__":
    main()
