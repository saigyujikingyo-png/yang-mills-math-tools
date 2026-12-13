#!/usr/bin/env python3
"""第 98 轮四片比较的有限代数检查。仅标准库，不联网、不写文件。"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log


def matmul(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns]
            for row in a]


def transpose(a):
    return [list(t) for t in zip(*a)]


def powers(t, n):
    out = [[[F(i == j) for i in range(len(t))] for j in range(len(t))]]
    for _ in range(n):
        out.append(matmul(out[-1], t))
    return out


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def rank_one(table):
    return all(table[i][j] * table[0][0] == table[i][0] * table[0][j]
               for i in range(len(table)) for j in range(len(table[0])))


def pearson(table):
    """联合表相对两个边缘乘积的 Pearson 散度。"""
    rows = [sum(row) for row in table]
    cols = [sum(col) for col in zip(*table)]
    assert sum(rows) == 1
    return sum(z * z / (rows[i] * cols[j]) for i, row in enumerate(table)
               for j, z in enumerate(row) if z) - 1


def check_bridge():
    # 对称、严格正、严格对角占优的有理转移，首根为一。
    t0 = [[11, 3, 2], [3, 9, 4], [2, 4, 10]]
    t0 = [[F(z, 16) for z in row] for row in t0]
    assert all(sum(row) == 1 and row[i] > F(1, 2) for i, row in enumerate(t0))
    r, b, h = 13, 2, 1
    ell = b + h
    t = r - b - 2 * ell
    a = powers(t0, 2 * r)
    z = trace(a[r])
    ids = range(3)
    rho = [a[r][i][i] / z for i in ids]
    assert len(set(rho)) == 3
    pair = [[a[b][x][y] * a[r-b][x][y] / z for y in ids] for x in ids]
    assert [sum(row) for row in pair] == rho
    table = {}
    reweight = {}
    chis = {}
    for x, y in product(ids, repeat=2):
        kxy = a[r-b][x][y]
        p = [[a[ell][x][u] * a[t][u][v] * a[ell][v][y] / kxy
              for v in ids] for u in ids]
        p1 = [sum(row) for row in p]
        p2 = [sum(col) for col in zip(*p)]
        assert sum(p1) == 1
        pos = neg = F(0)
        # (A1) 采用以 x,y 为锚的两个单端分布。
        mu = [a[ell][x][u] * a[t][u][y] / a[t+ell][x][y] for u in ids]
        nu = [a[t][x][v] * a[ell][v][y] / a[t+ell][x][y] for v in ids]
        assert sum(mu) == sum(nu) == 1
        high = low = F(0)
        for u, v in product(ids, repeat=2):
            ed = a[t][u][v] * kxy / (a[t+ell][x][v] * a[t+ell][u][y])
            assert ed == p[u][v] / (p1[u] * p2[v])
            pos += p[u][v] * ed
            neg += p[u][v] / ed
            fexp = (a[t][u][v] * a[t][x][y] /
                    (a[t][u][y] * a[t][x][v]))
            high += mu[u] * nu[v] * fexp ** 4
            low += mu[u] * nu[v] / fexp ** 4
            table[x, y, u, v] = p[u][v]
            reweight[x, y, u, v] = p[u][v] * ed
            assert reweight[x, y, u, v] == (
                a[ell][x][u] * a[ell][v][y] * a[t][u][v] ** 2 /
                (a[t+ell][x][v] * a[t+ell][u][y]))
        assert neg == 1 and pos ** 2 <= high * low
        chis[x, y] = pearson(p)
        assert chis[x, y] == pos - 1 > 0

    # 非对称的试边缘。检查反向 χ²、条件乘积和直接 TV 上端。
    mu0 = [F(1, 2), F(1, 3), F(1, 6)]
    nu0 = [F(1, 5), F(2, 5), F(2, 5)]
    w0 = {k: v * mu0[k[0]] * nu0[k[1]] for k, v in table.items()}
    zw = 1 + sum(mu0[x] * nu0[y] * chis[x, y] for x, y in chis)
    w = {k: v * mu0[k[0]] * nu0[k[1]] / zw for k, v in reweight.items()}
    assert sum(w0.values()) == sum(w.values()) == 1
    assert sum(w0[k] ** 2 / w[k] for k in w) == zw
    assert sum(abs(w0[k] - w[k]) for k in w) ** 2 <= zw - 1
    assert not any(rank_one([[w0[x, y, u, v] for y in ids] for x in ids])
                   for u, v in product(ids, repeat=2))
    for u, v in product(ids, repeat=2):
        assert rank_one([[w[x, y, u, v] for y in ids] for x in ids])

    # (G4) 中给两条带后的比。另核对给四端后生长的两条桥。
    total = true_inverse = F(0)
    for x, y, u, v, l, m in product(ids, repeat=6):
        prob = (a[h][l][x] * a[b][x][y] * a[h][y][m] *
                a[b][m][v] * a[t][v][u] * a[b][u][l] / z)
        band = a[h][l][x] * a[b][x][y] * a[h][y][m] * a[r-b-2*h][m][l] / z
        guard = a[t][u][v] * a[r-t][u][v] / z
        exp_lr = a[b][l][u] * a[b][m][v] * z / (
            a[r-t][u][v] * a[r-b-2*h][l][m])
        assert prob == band * guard * exp_lr
        left = a[b][u][l] * a[h][l][x] / a[ell][u][x]
        right = a[h][y][m] * a[b][m][v] / a[ell][y][v]
        assert prob == pair[x][y] * table[x, y, u, v] * left * right
        total += prob
        true_inverse += prob / exp_lr
    assert total == true_inverse == 1

    # (C1) 全部五种分割。逐格检验加权闭合用平方消去根号。
    partitions = [
        [[0, 1, 2]], [[0], [1, 2]], [[1], [0, 2]], [[2], [0, 1]],
        [[0], [1], [2]],
    ]
    tests = []
    for part in partitions:
        tests.append(sum(sum(pair[i][j] for i in c for j in c) /
                         sum(rho[i] for i in c) for c in part))
    assert tests[0] == 1 and max(tests) == tests[-1] >= trace(a[b])
    assert trace(a[b]) * trace(a[2*r-b]) / z ** 2 <= trace(a[b])
    # LEVELS 中在热核上删去若干片对。逐项检验平方范数与真删失量。
    for mask in range(64):
        exposed = list(combinations(ids,2)) + [(i,i) for i in ids]
        deleted = {pair0 for i,pair0 in enumerate(exposed) if mask & (1 << i)}
        err = [[a[b][x][y] if (min(x,y),max(x,y)) in deleted else F(0)
                for y in ids] for x in ids]
        lost = sum(pair[x][y] for x,y in product(ids,repeat=2)
                   if (min(x,y),max(x,y)) in deleted)
        assert trace(matmul(matmul(err,a[r-2*b]),err)) <= z*lost
    print('热初态保留，64 个对称删取全部通过')
    weights = [a[r][x][x] / a[r-b][x][x] for x in ids]
    assert all(0 < wt <= 1 for wt in weights)
    assert sum(weights[x] * pair[x][x] / rho[x] for x in ids) == trace(a[b])
    for i, j in product(ids, repeat=2):
        assert pair[i][j] ** 2 <= pair[i][i] * pair[j][j]

    # (M4) 用整数时刻的幂插值。取逐点截断上端为 1/3。
    cut = [[x / (1 + 3*x) for x in row] for row in a[b]]
    def diagonal(s, i):
        return matmul(matmul(cut, a[s]), transpose(cut))[i][i]
    for i in ids:
        d0 = diagonal(0, i)
        dmax = diagonal(r-2*b, i)
        dm = diagonal(r-3*b, i)
        assert d0 < F(1, 3) and dmax <= a[r][i][i]
        assert dm ** (r-2*b) <= d0 ** b * dmax ** (r-3*b)
    s = (r-3*b)//2
    sp = r-3*b-s
    k = matmul(matmul(cut, a[r-3*b]), transpose(cut))
    f = matmul(cut, a[s])
    g = matmul(cut, a[sp])
    assert matmul(f, transpose(g)) == k
    for j in ids:
        assert rank_one([[f[x][j]*g[y][j] for y in ids] for x in ids])
        assert not rank_one([[f[x][j]*g[y][j]/k[x][y] for y in ids] for x in ids])
    print(f"四片 {len(table)} 项，六片 {len(table)*9} 项，试底 ζ = {float(zw-1):.10g}")
    print(f"三态闭合 {float(tests[-1]):.10f}，加权 {float(trace(a[b])):.10f}")


def check_trimming():
    # W | j 为乘积，D 的接受位同时读两栏，坏集包括仅一边超差和公共超差。
    points = list(product([-1, 1], repeat=2))
    raw = [([70, 15, 14, 1], [12, 20, 67, 1]),
           ([19, 60, 20, 1], [70, 24, 5, 1])]
    w, d = {}, {}
    for j, i, k in product(range(2), range(4), range(4)):
        v = F(raw[j][0][i] * raw[j][1][k], 20000)
        w[j, i, k] = v
        accept = F(1, 10) if (i == 3 or (k == 3 and j == 0)) else F(1)
        if i == 2 and k == 2:
            accept *= F(9, 10)
        d[j, i, k] = v * accept
    assert sum(w.values()) == 1
    eta = 1 - sum(d.values())
    def eligible(j, ix, target):
        keys = [key for key in w if key[0] == j and key[ix] == target]
        return sum(w[k] for k in keys) <= 2*sum(d[k] for k in keys)
    keep = [k for k in w if eligible(k[0], 1, k[1]) and eligible(k[0], 2, k[2])]
    wp = {k: (v if k in keep else F(0)) for k, v in w.items()}
    dp = {k: (v if k in keep else F(0)) for k, v in d.items()}
    assert sum(wp.values()) >= 1-4*eta and sum(dp.values()) >= 1-5*eta
    for j in range(2):
        assert rank_one([[wp[j,i,k] for k in range(4)] for i in range(4)])
        assert not rank_one([[dp[j,i,k] for k in range(4)] for i in range(4)])
        marginal = sum(v for key,v in wp.items() if key[0] == j)
        def mean(ix, coordinate):
            return sum(v*points[key[ix]][coordinate] for key,v in wp.items()
                       if key[0] == j) / marginal
        mean_term = sum(mean(1,k)*mean(2,k) for k in range(2))
        n = {key: sum(a*b for a,b in zip(points[key[1]],points[key[2]])) - mean_term
             for key in wp if key[0] == j}
        assert sum(wp[key] * n[key] for key in n) == 0
        # 所有八种双栏集合的再次删取，核对 (O6) 的有符号消去。
        for mask in range(8):
            def keep2(key):
                s = sum(a*b for a,b in zip(points[key[1]], points[key[2]]))
                return dp[key] * ((mask >> (s//2+1)) & 1)
            assert sum(keep2(k)*n[k] for k in n) == -sum(
                (wp[k] - keep2(k))*n[k] for k in n)
    print(f"共同次概率删取 η = {eta}，保留质量 {sum(dp.values())}")


def check_two_state():
    signs = [-1, 1]
    cases = 0
    def exact(p, q, x, y):
        table = [[(1+p*x*u)*(1+q*u*v)*(1+p*y*v) /
                  (4*(1+p*p*q*x*y)) for v in signs] for u in signs]
        value = pearson(table)
        assert value == (q*(1-p*p)/(1-p*p*q*q))**2
        return value
    for p, q, x, y in product([F(1,5), F(1,2), F(15,16)],
                              [F(1,17), F(2,3), F(7,8)], signs, signs):
        exact(p, q, x, y)
        cases += 1
    print(f"二态条件相关恒等式 {cases} 项")
    for r in [32, 64, 128, 256, 512]:
        ell = r.bit_length() + 1
        t = r - 3*ell + 1
        p = F(r-1,r)**ell
        q = F(r-1,r)**t
        val = exact(p,q,-1,1)
        # 时间单步相关为 1-1/R，保留有理幂。
        assert val <= 16*F(ell, r)**2
        print(f"慢二态 R = {r:>3}，χ²/(ℓ/R)² = {float(val*F(r,ell)**2):.8f}")

    # 二维有限 Z2 Wilson 原转移。空间三边，面权 5 与 1。
    edge = list(product(signs, repeat=3))
    def parity(e):
        return e[0]*e[1]*e[2]
    def transfer(a,b):
        total = 0
        for g in edge:
            weight = 1
            for j in range(3):
                weight *= 5 if a[j]*b[j]*g[j]*g[(j+1)%3] > 0 else 1
            total += weight
        return total
    for x, y in product(edge, repeat=2):
        assert transfer(x,y) == 6**3 + parity(x)*parity(y)*4**3
    # 归一每行并汇总到规不变的两态。
    for x in edge:
        assert sum(transfer(x, y) for y in edge) == 8*6**3
        for s in signs:
            prob = F(sum(transfer(x,y) for y in edge if parity(y)==s),8*6**3)
            assert prob == (1+F(8,27)*parity(x)*s)/2
    q = F(8,27)
    v = exact(q**3,q**5,1,-1)
    print(f"二维三空间边 Z2 Wilson，全部 {len(edge)**2} 个片对，外片 χ² = {float(v):.10g}")


def check_tail_rate():
    # M=t^6，单坐标相关 t^(-4)，R=t²。按相等个数精确求 TV。
    rates = []
    for t in [2, 3, 4]:
        m, k = t**6, t**4
        base = k**m
        den = base << m
        term = (k-1)**m
        num = 0
        for l in range(m+1):
            if term > base:
                num += comb(m,l) * (term - base)
            if l < m:
                term = (term//(k-1)) * (k+1)
        tv = F(num, den)
        assert F(1,4) < t*tv < F(1,2)
        assert 4*tv**2 <= (1+F(1,k*k))**m - 1
        rates.append(round(float(t*tv), 7))
    print(f"点积误差标定，TV/(√M θ) = {rates}")


def check_discrete_criterion():
    # 6 位中恰两位为一，单项 p=1/3，整栏存在依赖。
    states = list(combinations(range(6), 2))
    for n in range(7):
        for selected in combinations(range(6), n):
            p = F(sum(set(selected).issubset(z) for z in states), len(states))
            assert p <= F(1,3)**n
    edges = [(i, (i+j)%6) for j in [0,1] for i in range(6)]
    w = F(9,8)
    def factor(u,v):
        return w**sum(i in u and j in v for i,j in edges)
    joint = [[factor(u,v) for v in states] for u in states]
    norm = sum(map(sum,joint))
    chi = pearson([[a/norm for a in row] for row in joint])
    pos = sum(a**4 for row in joint for a in row)/len(states)**2
    neg = sum(a**-4 for row in joint for a in row)/len(states)**2
    upper = (1+(w**8-1)*F(1,9))**6
    assert (1+chi)**2 <= pos*neg <= upper**2
    # 居中二态，F=log(9/8) uv。以 2 atanh(1/17) 给 2/17 <= log(9/8) <= 1/8。
    table = [[w, 1/w], [1/w, w]]
    norm = sum(map(sum,table))
    moment = (w**2+w**-2)/2
    assert 1+pearson([[a/norm for a in row] for row in table]) <= moment
    assert moment**2 * (1-F(16,289)) <= 1
    print(f"局部变化 {len(states)**2} 项，χ² = {float(chi):.10f}，(A4) 上端 {float(upper-1):.10f}")


def check_dual():
    # (G14) 严格正短桥和非恒定单端势，最优表的四格梯度为零。
    table = [[F(3,8), F(1,8)], [F(1,8), F(3,8)]]
    k = [[F(5), F(3)], [F(3), F(5)]]
    scales = [F(2), F(5)]
    tilted = [[k[i][j]*scales[i]*scales[j] for j in range(2)] for i in range(2)]
    g = [[table[i][j]*k[i][j] for j in range(2)] for i in range(2)]
    z = sum(map(sum,g))
    g = [[a/z for a in row] for row in g]
    assert [sum(row) for row in g] == [sum(row) for row in table]
    assert list(map(sum,zip(*g))) == list(map(sum,zip(*table)))
    egrad = [[tilted[i][j]*table[i][j]/g[i][j] for j in range(2)] for i in range(2)]
    assert rank_one(egrad) and g != table
    # 两式的指数取共同分母的整数幂，比较准确相等。
    lcm = 24
    primal = z**lcm
    dual = F(1)
    for i,j in product(range(2), repeat=2):
        pi, gi = table[i][j], g[i][j]
        assert (lcm*pi).denominator == (lcm*gi).denominator == 1
        primal /= k[i][j]**int(lcm*pi)
        dual *= tilted[i][j]**int(lcm*(gi-pi))*(pi/gi)**int(lcm*gi)
    assert dual == primal > 1
    print(f"熵对偶 exp(24 F) = {primal}")


def check_reset():
    # 对角内片 x=y 时，两外片按五种等号模式汇总。
    records = []
    for r in [16, 32, 64, 128, 256, 512]:
        n, b = 2**r, (r-1).bit_length()
        ell = b+1
        t = r-b-2*ell
        assert t > 0
        def tr(s):
            return 1+F(n-1,2**s)
        def p(s, same):
            return (1+F(n-1 if same else -1,2**s))/n
        def equal(s):
            return n*p(s,True)*p(r-s,True)/tr(r)
        def ent(s):
            c = equal(s)
            return float(c)*log(float(n*p(s, True))) + float(1-c)*log(float(n*p(s, False)))
        def cost(s):
            return ent(s)-ent(s+1)-ent(r-1)+log(float(tr(r)))
        ext = cost(r-b-2)+cost(r-b-1)
        theta = (n*equal(b)-1)/(n-1)
        assert 0 < theta < 1 and (1-theta)/n+theta == equal(b)
        c = p(r-b,True)/p(r-b,False)
        # (G10) 取单端校正，精确单份 Z 与反向矩。
        m = r
        z = 1+(1-theta)*(c-1)/n
        neg = 1+(1-theta)*(1/c-1)/n
        assert 1 <= z*neg <= z <= 1+F(2**b, 2**r-2**b)
        assert 1-z**(-m) <= m*(z-1)
        counts = [(1,1,1,1),(1,0,0,n-1),(0,1,0,n-1),
                  (0,0,1,n-1),(0,0,0,(n-1)*(n-2))]
        value = total = F(0)
        for xu, xv, uv, number in counts:
            joint = p(ell,xu)*p(t,uv)*p(ell,xv)/p(r-b,True)
            mu = p(ell,xu)*p(t+ell,xu)/p(r-b,True)
            nu = p(ell,xv)*p(t+ell,xv)/p(r-b,True)
            value += number*joint**2/(mu*nu)
            total += number*joint
        assert total == 1 and value > 1
        records.append((r, ext, float(value-1), float(m*(z-1))))
    for r, ext, val, bound in records:
        print(f"重置 R = {r:>3}，补带均值 {ext:.8f}，相等内片 χ² = {val:.6g}，校正 TV ≤ {bound:.4g}")


def check_walsh():
    def sign(x,k):
        return (-1)**(((x >> k) & x).bit_count())
    for k in range(1, 5):
        n, s = 4**k, 2**k
        a = [sign(i,k) for i in range(n)]
        assert sum(a) == s
        # 归一 Walsh 核的自卷积与负谱重数。
        assert all(sum(a[i]*a[i^j] for i in range(n)) == (n if j == 0 else 0)
                   for j in range(n))
        hats = [sum(a[i]*(-1)**((i&j).bit_count()) for i in range(n)) for j in range(n)]
        assert set(hats) == {-s,s} and hats.count(-s) == (n-s)//2
    # 选 exp(x)=1+1/(2√n)，使 r=2√n x 趋于一且转移值恰为有理数。
    for s in (64,128,256):
        n = s*s
        u = 1+F(1,2*s)
        dec = u**(-2*s)
        ch, sh = (u+1/u)/2, (u-1/u)/2
        aa, bb = 1-dec*u, dec*s*sh
        assert aa > bb > 0
        # β√n > ℓ，逐点对数在 Walsh 负谱方向为负。
        ratio = (aa+bb)/(aa-bb)
        diagonal = (aa+bb+n*dec*ch)/(aa+bb)
        assert ratio**s > diagonal**2
    print("Walsh 自卷积、重数及三种大字母数下的负号通过")


def check_other_examples():
    for m in [2,3,7,20,64]:
        pmf = [F(comb(m,i)*(m-1)**(m-i),m**m) for i in range(m+1)]
        c = sum(p/(i+1) for i,p in enumerate(pmf))
        assert c == F(m,m+1)*(1-F(m-1,m)**(m+1))
        assert pmf[0]/c > pmf[0] > 0
    # 中点反号高斯的交叉项消去，使用平方和的两倍避免浮点数。
    f, g = [2, 12, 30], [1, 4, -2]
    for i,j in product(range(3), repeat=2):
        twice_h = (f[i]-f[j])**2-(g[i]-g[j])**2
        twice_cost = (f[i]-f[j])**2+(g[i]+g[j])**2
        assert twice_h >= 0
        assert twice_cost == twice_h+2*g[i]**2+2*g[j]**2
    # 折叠后的长弧闭合不能由无速度 TV 控制，验证精确有理数界。
    for k in [2,3,4,5]:
        r = 2**k
        corr = (F(1,4**k)+F(1,4**(r-k)))/(1+F(1,4**r))
        assert F(1,r*r) <= corr <= F(2,r*r)
        assert r**3 * corr**2 <= F(4,r)
        assert r**3 * corr >= r
    # 第三读数方差与原限制之间存在严格的指数余量。
    for j in range(30):
        alpha = F(j,10)
        old = min(3-alpha,(4-alpha)/2,F(3,2))
        new = min(3-alpha,(5-alpha)/2)
        assert new >= old
        assert (new == 3-alpha) == (alpha >= 1)
    print("中点、闭合、选择偏差及 30 档谱窗幂次核对通过")


def check_open_chain():
    # 在一只非均匀三态圆上核对 (P2)、条件信息链及尾端 TV 的单调性。
    kernel = [[F(i,16) for i in row] for row in [[11,3,2],[3,9,4],[2,4,10]]]
    r,b,h = 8,2,1
    a = powers(kernel,r)
    z = trace(a[r])
    ids = range(3)
    rho = [a[r][i][i]/z for i in ids]
    pair = [[a[b][x][y]*a[r-b][x][y]/z for y in ids] for x in ids]
    candidate = [[F(9,10)*pair[x][y]+F(1,10)*rho[x]*rho[y] for y in ids] for x in ids]
    eps = sum(abs(candidate[x][y]-pair[x][y]) for x,y in product(ids,repeat=2))/2
    triples = [[[[F(0) for _ in ids] for _ in ids] for _ in ids] for _ in range(r-2*b)]
    total = mass = F(0)
    for path in product(ids, repeat=r-2*b+2):
        origin,left,right = path[0],path[1],path[-1]
        weight = F(1)
        for x,y in zip(path[1:],path[2:]):
            weight *= kernel[x][y]
        prob = a[b][origin][left]*weight*a[b][right][origin]/z
        # 平方去掉两端 g_* 的根。T_b 的整圆标度 K_R^(-b/R)
        # 与开链内部 K_R^(-(R-2b)/R) 一起合为 1/K_R。
        wstar2 = rho[origin]**2*rho[left]*rho[right]*weight**2
        rat2 = ((a[b][origin][left]*a[b][origin][right])**2 /
                (rho[origin]**2*rho[left]*rho[right]*z**2))
        assert prob**2 == wstar2*rat2
        total += prob
        kept = prob
        # 同时作两个不超过一的稀释，均保证所需支配。
        for j in [left,right]:
            kept *= min(1,candidate[origin][j]/pair[origin][j])
        mass += kept
        for i,(x,y) in enumerate(zip(path[1:],path[2:])):
            triples[i][origin][x][y] += kept
    assert total == 1 and 1 > mass >= 1-2*eps
    for x,y in product(ids,repeat=2):
        assert sum(triples[0][x][y]) <= candidate[x][y]
        assert sum(row[y] for row in triples[-1][x]) <= candidate[x][y]

    def cond_tv(table):
        prod_tv = F(0)
        for y in ids:
            left = [sum(table[o][x][y] for x in ids) for o in ids]
            right = [sum(table[o][x][y] for o in ids) for x in ids]
            for x,o in product(ids,repeat=2):
                prod_tv += abs(table[o][x][y]-left[o]*right[x]/sum(left))
        return prod_tv/2
    true_tv = []
    for s in range(b,r-h):
        p = [[[a[s][o][x]*a[h][x][y]*a[r-s-h][y][o]/z
               for y in ids] for x in ids] for o in ids]
        v = cond_tv(p)
        true_tv.append(v)
        if s < r-b:
            q = triples[s-b]
            norm = sum(q[o][x][y] for o,x,y in product(ids,repeat=3))
            assert norm == mass
            assert abs(cond_tv(q)/mass-v) <= 4*(1-mass)
    assert all(prev >= cur for prev,cur in zip(true_tv,true_tv[1:]))
    ext = F(0)
    for l,x,y,m in product(ids,repeat=4):
        true = a[h][l][x]*a[b][x][y]*a[h][y][m]*a[r-b-2*h][m][l]/z
        sep = (pair[x][y] * a[h][l][x]*a[r-h][l][x]/(z*rho[x])
               * a[h][y][m]*a[r-h][y][m]/(z*rho[y]))
        ext += abs(true-sep)/2
    assert 0 < ext <= true_tv[r-2*b-2*h]+true_tv[r-2*b-h]
    print(f"开链 {3**(r-2*b+2)} 项，保留 {float(mass):.8f}，补带 TV = {float(ext):.8f}")


def check_vacuum():
    # 两态可逆链。真圆与平稳直线在整个条带上的 TV 由两端足够统计量给出。
    for scale in (F(1,2),F(3,4),F(31,32)):
        for r,p in [(8,4),(16,4),(32,8),(64,8)]:
            width = r//p
            theta = scale**r/(1+scale**r)
            diff = (scale**(r-width)-scale**(r+width))/(2*(1+scale**r))
            assert diff**p <= theta**(p-1)
            # 显式算条带两端，并独立校验真空比较。
            def prob(s,x,y):
                return (1+x*y*scale**s)/2
            tot = F(0)
            for x,y in product([-1,1], repeat=2):
                true = prob(width,x,y)*prob(r-width,x,y)/(1+scale**r)
                line = prob(width,x,y)/2
                tot += abs(true-line)
            assert tot == 2*diff
            b = r//4
            correl = (scale**b + scale**(r-b))/(1+scale**r)
            assert 2*theta*2 <= 2*correl
            # (V2) 与均匀乘积的亲和度平方为 (1+√(1-c²))/2。
            assert 1-correl**2 <= (1-2*theta)**2 and 2*theta < 1
            # 含真空归一的完整热迹与主方向之外的尾。
            assert 1/(1-theta) == 1+scale**r
    print("两态真空直线与热圆，12 组整带 TV、亲和度及谱尾通过")


def main():
    if not __debug__:
        raise RuntimeError("本复算使用断言，请去掉 -O。")
    check_vacuum()
    check_open_chain()
    check_bridge()
    check_trimming()
    check_two_state()
    check_tail_rate()
    check_discrete_criterion()
    check_dual()
    check_reset()
    check_walsh()
    check_other_examples()
    print("全部有限测试通过。未认证十月 Wilson 上端。")


if __name__ == "__main__":
    main()
