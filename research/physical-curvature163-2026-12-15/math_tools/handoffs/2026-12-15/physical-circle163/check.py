"""CI163 的离线小表。仅 Python 标准库，读同级 README 及链接是否存在。"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, exp, factorial, isclose, log, pi, sqrt
from pathlib import Path
import re


def near(x, y, tol=2e-11):
    assert isclose(float(x), float(y), rel_tol=tol, abs_tol=tol), (x, y)


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def trans(a):
    return list(map(list, zip(*a)))


def inner(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(a, b):
    c = trans(b)
    return [[inner(x, y) for y in c] for x in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matpow(a, n):
    result = eye(len(a))
    while n:
        if n & 1:
            result = mul(result, a)
        n //= 2
        if n:
            a = mul(a, a)
    return result


def combine(a, b, r=1, s=1):
    return [[r*x + s*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(a, f):
    return [[f*x for x in u] for u in a]


def outer(a, b):
    return [[x*y for y in b] for x in a]


def dot(a, b):
    return sum(inner(x, y) for x, y in zip(a, b))


def emul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return r


def det2(a):
    return a[0][0]*a[1][1] - a[1][0]*a[0][1]


def roots2(a):
    assert a[0][1] == a[1][0] and tr(a) >= 0 and det2(a) >= 0
    u = float(tr(a)) / 2
    v = sqrt(max(0.0, u*u-float(det2(a))))
    return [u+v, max(0.0, u-v)]


def translate(a, g):
    return [[a[i ^ (2*g)][j ^ (2*g)] for j in range(8)] for i in range(8)]


def character(c, g):
    return (-1)**((c & g).bit_count())


def block(a, c):
    return [[sum(character(c, g)*a[i][2*g+j] for g in range(4))
             for j in range(2)] for i in range(2)]


def transfer():
    # 四次平移组成 Klein 群。每一轨道有两个内部指标。
    u = [[[23, 4], [4, 19]], [[3, 1], [1, 2]],
         [[2, 1], [1, 4]], [[1, 2], [2, 2]]]
    a = [[u[g ^ h][i][j] for h in range(4) for j in range(2)]
         for g in range(4) for i in range(2)]
    for c in range(4):
        assert det2(block(a, c)) > 0
    return a


def test_dictionary():
    t = transfer()
    a = matpow(t, 2)
    z = tr(matpow(t, 4))
    cov = scale(mul(a, a), Q(1, z))
    cs = [block(cov, c) for c in range(4)]
    assert sum(map(tr, cs)) == 1
    # 在每个角色下合并四份只差符号的点。积概率给出的有效列为
    # block(A,c) e_j / sqrt(Z)，以下先不除 sqrt(Z)。
    cols = [trans(block(a, c)) for c in range(4)]
    ew = [1]
    spectrum = []
    for c, mat in enumerate(cs):
        v = cols[c]
        assert scale(mul(trans(v), v), Q(1, z)) == mat
        ew = emul(ew, [1, tr(mat), det2(mat)])
        spectrum.extend(roots2(mat))
    spectrum.sort(reverse=True)
    h = dot(cov, cov)
    full = {p: sum(x**p for x in spectrum) for p in (2, 3, 16.5, 32)}
    near(full[2], h)
    near(full[3], tr(matpow(cov, 3)))
    count = 0
    for m in range(9):
        total = cost = 0
        for subset in combinations(range(8), m):
            det, residual, b = Q(1), Q(0), []
            for c in range(4):
                pick = [i for i in (0, 1) if c*2+i in subset]
                v, mat = cols[c], cs[c]
                if not pick:
                    retained = 0
                    piece = []
                elif len(pick) == 2:
                    det *= det2(mat)
                    retained = tr(mat)
                    piece = roots2(mat)
                else:
                    x = v[pick[0]]
                    norm = inner(x, x)
                    det *= Q(norm, z)
                    retained = dot(outer(x, x), mat)/norm
                    # 单次投影读数的加权和与压缩迹独立复算。
                    check = sum(Q(inner(x, y)**2, z*norm) for y in v)
                    assert check == retained
                    piece = [float(retained)]
                residual += tr(mat) - retained
                assert all(x <= y + 1e-13 for x, y in zip(piece, roots2(mat)))
                b.extend(piece)
            r = float(residual)
            assert 0 <= residual <= 1
            near(sum(b)+r, 1)
            total += det
            cost += det*residual
            if m:
                top = max(b)
                for p, s in full.items():
                    lo = sum(x**p for x in b)
                    hi = lo+(top+r)**p-top**p
                    assert lo <= s*(1+1e-11) and hi >= s*(1-1e-10)
                h0 = sum(x*x for x in b)
                up = (sum(x**3 for x in b)+(top+r)**3-top**3-h0*h0)/h0**3
                assert up >= (full[3]-full[2]**2)/full[2]**3-1e-9
                j = .5*log(full[32])-log(full[16.5])
                jplus = .5*log(sum(x**32 for x in b)+(top+r)**32-top**32)
                jplus -= log(sum(x**16.5 for x in b))
                assert jplus >= j-1e-10
            count += 1
        assert total == ew[m]
        assert cost == ((m+1)*ew[m+1] if m < 8 else 0)
        for l in range(m+1):
            assert float(cost/total) <= (m+1)*sum(spectrum[l:])/(m+1-l)+1e-11
    print("CI1–10  带标记列子集", count, "组，行列式和及加权漏迹精确相等")


def test_greedy():
    t = transfer()
    h, k, n = 6, 16, 240
    a = matpow(t, h//2)
    b = mul(a, a)
    b2 = mul(b, b)
    z = tr(b)
    y = scale(b, Q(1, z))
    pi0 = [y[j][j] for j in range(8)]
    r = [scale(outer(a[j], a[j]), Q(1, b[j][j])) for j in range(8)]
    for i in range(8):
        assert tr(r[i]) == 1
        assert pi0[i]*dot(y, r[i]) == Q(b2[i][i], z*z)
        for j in range(8):
            assert pi0[i]*dot(r[i], r[j]) == Q(b[i][j]**2, z*b[j][j])
    # 逐位选片，全用可积的前缀条件平均，不直接求所有点的最小值。
    counts = [0]*8
    responses = [[dot(a0, b0) for b0 in r] for a0 in r]
    avg = [dot(y, x) for x in r]
    for i in range(n):
        scores = [inner(row, counts)-i*mean for row, mean in zip(responses, avg)]
        choices = list(range(8))
        for mask in (4, 2, 1):
            def conditional(v):
                return sum(scores[j]*pi0[j] for j in v)/sum(pi0[j] for j in v)
            left = [j for j in choices if not j & mask]
            right = [j for j in choices if j & mask]
            best = min((left, right), key=conditional)
            assert conditional(best) <= conditional(choices)
            choices = best
        counts[choices[0]] += 1
    yn = scale(y, 0)
    for x, num in enumerate(counts):
        for g in range(4):
            yn = combine(yn, translate(r[x], g), 1, Q(num, 4*n))
    assert tr(yn) == 1
    d = combine(yn, y, 1, -1)
    err2 = dot(d, d)
    assert 0 < err2 <= Q(2, n)
    vals, test = [], []
    for chi in range(4):
        vals += roots2(block(y, chi))
        test += roots2(block(yn, chi))
    assert sum((x-y0)**2 for x, y0 in zip(vals, test)) <= float(err2)+1e-12
    p = k/h
    def heat(v):
        return [x**p/sum(y0**p for y0 in v) for x in v]
    p0, p1 = heat(vals), heat(test)
    exact = matpow(t, k)
    for chi in range(4):
        near(sum(p0[2*chi:2*chi+2]), Q(tr(block(exact, chi)), tr(exact)))
    loss = sum(abs(x-y0) for x, y0 in zip(p0, p1))
    upper = 2*((1+sqrt(float(err2))/max(test))**p-1)
    assert 0 < loss < upper
    print("CI16–22  逐位选点", n, "次，四个角色合计热权误差", format(loss, ".7g"),
          "≤", format(upper, ".7g"))
    test_half_circle(t, a, b, h, y, yn, err2, counts)


def test_half_circle(t, a, b, h, y, yn, err2, counts):
    # 有理等价坐标。把归一分母和重复次数放进对角阵，避免代数数误差。
    weight = [Q(sum(counts[j ^ (2*g)] for g in range(4)),
                4*sum(counts)*b[j][j]) for j in range(8)]
    d = [[weight[i]*int(i == j) for j in range(8)] for i in range(8)]
    assert mul(a, mul(d, a)) == yn
    def unit(f):
        norm = dot(f, f)
        return [[sqrt(Q(x*x, norm)) for x in row] for row in f]
    def columns(f):
        return [[sqrt(Q(x*x, inner(row, row))) for x in row] for row in f]
    def gram(f, i, j, chi):
        return sum(character(chi, g)*inner(f[i], f[j ^ (2*g)]) for g in range(4))/4
    measured = []
    for k in (24, 28, 44, 52, 68, 96):
        s = k//(4*h)
        ell = k//2 - 2*s*h
        assert 0 <= ell < 2*h
        center = matpow(t, ell)
        def full(m):
            side = matpow(m, s)
            return mul(side, mul(center, side))
        f, g = full(y), full(yn)
        assert f == scale(matpow(t, k//2), Q(1, tr(b)**(2*s)))
        assert all(x > 0 for row in g for x in row)
        mid = matpow(t, h+ell)
        assert mid == mul(a, mul(center, a))
        half = mul(matpow(mul(d, b), s-1), d)
        assert half == trans(half)
        coef = mul(half, mul(mid, half))
        assert g == mul(a, mul(coef, a))
        assert dot(g, g) == tr(matpow(mul(coef, b), 2))
        closed = matpow(mul(coef, b), 2)
        raw = matpow(t, k)
        assert tr(raw) == tr(b)**(4*s)*dot(f, f)
        def twist(m, g0):
            return sum(m[j ^ (2*g0)][j] for j in range(8))
        for c in range(4):
            assert twist(closed, c) == twist(mul(g, g), c)
            assert translate(g, c) == g
            assert det2(block(g, c)) >= 0
        diff = combine(f, g, 1, -1)
        rel = sqrt(dot(diff, diff)/dot(f, f))
        assert rel <= (1+sqrt(err2)/float(dot(y, y)))**(2*s)-1
        f0, g0 = unit(f), unit(g)
        x0, y0 = columns(f), columns(g)
        delta = combine(f0, g0, 1, -1)
        epsilon = sqrt(dot(delta, delta))
        assert epsilon <= 2*rel+1e-15
        zratio = Q(tr(b)**(4*s)*tr(closed), tr(raw))
        assert abs(log(zratio)) <= -2*log(1-rel)+1e-14
        for c in range(4):
            assert abs(Q(twist(raw, c), tr(raw))-twist(closed, c)/tr(closed)) <= 2*epsilon+1e-14
        tv = .5*sum(abs(x*x-y1*y1) for z, w in zip(f0, g0) for x, y1 in zip(z, w))
        assert 0 < tv <= epsilon+1e-15
        measured.append(format(tv, ".4g"))
        prob = [inner(v, v) for v in f0]
        cost = sum(prob[i]*sum((x-z)**2 for x, z in zip(x0[i], y0[i])) for i in range(8))
        assert cost <= 4*epsilon**2 + 1e-17
        joint = [[x*x for x in row] for row in f0]
        couplings = [joint]+[[[prob[i]*int(i ^ (2*h0) == j) for j in range(8)]
                               for i in range(8)] for h0 in range(4)]
        for law in couplings:
            coupled = sum(law[i][j]*sum(abs(gram(x0, i, j, c)-gram(y0, i, j, c))
                                         for c in range(4))**2
                          for i in range(8) for j in range(8))
            assert coupled <= 16*epsilon**2 + 1e-17
        # 投影去掉任意一个标记后的漏迹。
        for c in range(4):
            p = sqrt(dot(block(f, c), block(f, c))/dot(f, f))
            q = sqrt(dot(block(g, c), block(g, c))/dot(g, g))
            assert abs(p-q) <= epsilon + 1e-14
    def z(m):
        return tr(matpow(t, m))
    kk = 16
    raw_aff = Q(z(33*kk//2)**2, z(kk)*z(32*kk))
    c = scale(matpow(t, kk), Q(1, z(kk)))
    f = scale(matpow(t, kk//2), Q(1, z(kk)))
    assert raw_aff == Q(tr(mul(matpow(c, 16), f))**2*z(kk), tr(matpow(c, 32)))
    print("CI32–36、40–41  六只普通圆，整数余带等式精确相等，两片 TV", measured)


def double_fact(n):
    prod = 1
    for j in range(n, 0, -2):
        prod *= j
    return prod


def haar(*powers):
    if any(i % 2 for i in powers):
        return Q(0)
    n = sum(powers)//2
    prod = 1
    for i in powers:
        prod *= double_fact(i-1)
    return Q(prod, 2**n*factorial(1+n))


def fcoeff(b, d):
    c = [Q(0)]*(d+1)
    for j in range(d+1):
        for i in range(j+1):
            c[i] += (b/2)**j*comb(j, i)/factorial(j)
    return [v/sum(c) for v in c]


def test_haar():
    # 在真 SU(2) 上用四元数矩积电卷积，另用角色正交性求同一量。
    chars = [[1], [0, 2]]
    for j in range(2, 14):
        chars.append([2*x-y for x, y in zip([0]+chars[-1], chars[-2]+[0, 0])])
    for i, c in enumerate(chars):
        for j, d in enumerate(chars):
            assert sum(x*haar(t) for t, x in enumerate(emul(c, d))) == (i == j)
    count = 0
    for b, d in ((Q(1, 4), 1), (Q(1, 2), 3), (Q(1), 6)):
        f = fcoeff(b, d)
        w = emul(f, f)
        coeff = [sum(v*haar(t) for t, v in enumerate(emul(w, c)))
                 for c in chars[:len(w)]]
        assert all(x > 0 for x in coeff)
        for j in range(-5, 6):
            a, r0 = Q(1-j*j, 1+j*j), Q(2*j, 1+j*j)
            # X=(1,0,0,0)，Z=(a,r0,0,0)。逐边正多项式卷积。
            integral = sum(x*y*comb(t, m)*a**(t-m)*r0**m*haar(s+t-m, m)
                           for s, x in enumerate(w) for t, y in enumerate(w)
                           for m in range(t+1))
            direct = sum(c*c*sum(v*a**l for l, v in enumerate(chars[i]))/(i+1)
                         for i, c in enumerate(coeff))
            assert integral == direct
            count += 1
        # 四边单空间环在 Gauss 投影下只有绕回角色。每条边贡献 c_j/(j+1)。
        rho = [(c/(j+1))**4 for j, c in enumerate(coeff)]
        for t in (2, 4, 10):
            plus = sum(v**t for v in rho[::2])
            minus = sum(v**t for v in rho[1::2])
            twist = sum((-1)**i*x**t for i, x in enumerate(rho))
            assert plus-minus == twist and plus > minus > 0
    print("CI15、24  SU(2) 有理 Haar 卷积", count, "项，角色正交及中心奇偶分块通过")


def test_physical():
    # 真四维开时间带上的每一根自由边。端片空间边固定。
    s, periods = 5, (5, 4, 5, 6)
    nbr = {}
    def move(x, mu):
        y = list(x)
        y[mu] += 1
        if mu:
            y[mu] %= periods[mu]
        return tuple(y)
    for x in product(range(s+1), *(range(p) for p in periods[1:])):
        for mu, nu in combinations(range(4), 2):
            if mu == 0 and x[0] == s:
                continue
            face = [(x, mu), (x, nu), (move(x, mu), nu), (move(x, nu), mu)]
            for edge in face:
                nbr.setdefault(edge, []).extend(f for f in face if f != edge)
    def value(e):
        return 3**(2*e[0][0]+int(e[1] == 0))
    checked = 0
    for edge, adj in nbr.items():
        assert len(set(adj)) == len(adj)
        if edge[1] and edge[0][0] in (0, s):
            continue
        assert len(adj) == 18
        weight = Q(sum(value(f) for f in adj), value(edge))
        assert weight == (Q(250, 9) if edge[1] else 26)
        assert weight < 28
        checked += 1
    k = 44
    v = 1024*k**3
    d = Q(18*22*v, 7*28*9**(k//2-1))
    r = d**2/4
    assert r < Q(649, 10**27)
    assert all(2*r/(1-r)**(j+2) < min(Q(130, 10**26), Q(1, 2**e))
               for j, e in ((8, 53), (2, 69)))
    assert r/(1-r) < Q(1, 2)
    print("CI12–13  自由边", checked, "根，k=44，V =", v, "，漏迹有理上端", format(float(r), ".7g"))


def test_tiling():
    # 空间为三点和六点周期链的正转移。可逐格检查拼接面损失。
    def value(x, y):
        n = len(x)
        changes = lambda a: sum(a[i] != a[(i+1) % n] for i in range(n))
        return 2**(4*n-changes(x)-changes(y)-2*sum(a != b for a, b in zip(x, y)))
    def spinmat(n):
        f = list(product((0, 1), repeat=n))
        return [[value(a, b) for b in f] for a in f]
    a, b = spinmat(3), spinmat(6)
    for i in range(64):
        for j in range(64):
            val = a[i//8][j//8]*a[i%8][j%8]
            assert val <= 16*b[i][j] and b[i][j] <= 16*val
    for l in (2, 3, 6):
        x, y = tr(matpow(a, l))**2, tr(matpow(b, l))
        assert x <= 16**l*y and y <= 16**l*x
    print("CI25–26  4096 组改接权，三种长度闭迹")


def test_windows():
    # 六段非对称开核。两窗各三段，各段用两步。左、右外围再各一整段。
    count = 8
    size = 3
    def step(t):
        return [[Q(3+(7*i+3*j+i*j+t*j+3*t*i+2*t*t) % 13, 17)
                 for j in range(size)] for i in range(size)]
    left = [step(2*i) for i in range(count)]
    right = [step(2*i+1) for i in range(count)]
    exact = [mul(l, r) for l, r in zip(left, right)]
    assert any(a != trans(a) for a in exact)
    def fold(lst):
        a = eye(size)
        for t in lst:
            a = mul(a, t)
        return a
    def close(lst):
        return tr(fold(lst))
    original = close(exact)
    printed = []
    for n in (1, 3, 7):
        approx = [exact[0]]
        anchor = {}
        for i in range(1, 7):
            a, b = left[i], right[i]
            x1, x2 = dot(a, a), dot(b, b)
            cols = trans(a)
            weights = [(inner(u, u)/x1+inner(v, v)/x2)/2 for u, v in zip(cols, b)]
            assert sum(weights) == 1
            terms = [scale(outer(u, v), 1/w) for u, v, w in zip(cols, b, weights)]
            assert all(dot(t, t) <= x1*x2 for t in terms)
            d = scale(exact[i], 0)
            tally = [0]*size
            for j in range(n):
                pick = min(range(size), key=lambda a0: dot(d, terms[a0]))
                assert dot(d, terms[pick]) <= dot(d, exact[i])
                d = combine(combine(d, terms[pick]), exact[i], 1, -1)
                tally[pick] += 1
            assert dot(d, d) <= 4*n*x1*x2
            approx.append(combine(exact[i], d, 1, Q(1, n)))
            for m, v in enumerate(tally):
                if v:
                    anchor[i, m] = Q(v, n)/weights[m]
        approx.append(exact[-1])
        defect = [combine(a, b, 1, -1) for a, b in zip(exact, approx)]
        windows = [combine(fold(exact[i:i+3]), fold(defect[i:i+3]), 1, -1)
                   for i in (1, 4)]
        direct = close([exact[0]]+windows+[exact[-1]])
        signed = absolute = 0
        for mask in range(1, 64):
            if not (mask & 7 and mask & 56):
                continue
            seq = [exact[0]] + [approx[j+1] if mask & (1 << j) else exact[j+1]
                                for j in range(6)] + [exact[-1]]
            val = close(seq)
            signed += (-1)**mask.bit_count()*val
            absolute += val
        assert direct == signed and absolute > direct > 0
        # 中片钉值后的子积分只看一对相邻点。独立实现正向求和。
        def gap(node, end):
            i, x = node
            j, y = end
            inside = exact[i+1:j] if i < j else exact[i+1:]+exact[:j]
            return fold([right[i]]+inside+[left[j]])[x][y]
        path = 0
        for first in anchor:
            if first[0] > 3:
                continue
            memo = {first: -anchor[first]}
            for node in sorted(anchor):
                if node[0] <= first[0]:
                    continue
                memo[node] = -anchor[node]*sum(weight*gap(prev, node)
                                                for prev, weight in memo.items()
                                                if prev[0] < node[0])
                if node[0] >= 4:
                    path += memo[node]*gap(node, first)
        assert path == direct
        assert path != original
        printed.append(format(float(abs(path-original)/original), ".4g"))
    print("CI27–30  两窗逐点求和与 49 项去空集展开精确相等，删项相对误差", printed)


def test_exponents():
    # log(k) 的固定次幂在这张表内省略，逐格检查所有幂。
    a = Q(3, 10)
    cap = Q(21, 10)
    assert 3*(1-a) == cap
    assert a+2*Q(9, 10) == cap
    for m in range(9000, 10001):
        length = Q(m, 10000)
        ell = (a+3*length-3)/4
        assert ell >= 0 and ell <= a
        assert 3+ell-length <= cap
        assert a+2*length-3*ell <= cap
        assert 2*length+ell <= cap
        assert a+length+ell <= cap
    print("CI31  1001 个中间宽度幂，最大 21/10")


def test_complete_circle():
    # 指标用归并同点后的两个取值。先从整段正矩阵求边缘，再逐项枚举指标。
    t = [[7, 1], [1, 4]]
    def prod(xs):
        ret = 1
        for v in xs:
            ret *= v
        return ret
    for h, k in ((2, 12), (4, 20), (4, 28)):
        m = k//(2*h)
        ell = [k-2*h*m] + [0]*(m-1)
        a, b = matpow(t, h//2), matpow(t, h)
        y = scale(b, Q(1, tr(b)))
        den = [Q(5, 7*b[0][0]), Q(2, 7*b[1][1])]
        yn = mul(a, mul([[den[0], 0], [0, den[1]]], a))
        delta = combine(yn, y, 1, -1)
        maxev = (11+sqrt(13))/2
        rho = maxev**h/tr(b)
        g = (1+sqrt(dot(delta, delta))/rho)**2-1
        true = [matpow(t, 2*h+j) for j in ell]
        fake = [mul(yn, mul(matpow(t, j), yn)) for j in ell]
        mid = [matpow(t, h+j) for j in ell]
        interfaces = list(product(range(2), repeat=m))
        exact, trial, mixture = {}, {}, {x: 0 for x in interfaces}
        for x in interfaces:
            exact[x] = prod(true[j][x[j]][x[(j+1)%m]] for j in range(m))
            trial[x] = prod(fake[j][x[j]][x[(j+1)%m]] for j in range(m))
        assert sum(exact.values()) == tr(matpow(t, k))
        zz = 0
        for left, right in product(interfaces, repeat=2):
            label = prod(den[left[j]]*den[right[j]]*mid[j][left[j]][right[j]]
                         *b[right[j-1]][left[j]] for j in range(m))
            zz += label
            for x in interfaces:
                rows = prod(Q(a[right[j-1]][x[j]]*a[x[j]][left[j]],
                              b[right[j-1]][left[j]]) for j in range(m))
                mixture[x] += label*rows
        assert mixture == trial and sum(trial.values()) == zz
        l1 = sum(abs(trial[x]*tr(b)**(2*m)-exact[x]) for x in interfaces)
        assert float(l1)/maxev**k <= ((1+g)**m-1)/float(dot(y, y))
        tv = sum(abs(val/zz-Q(exact[x], sum(exact.values())))
                 for x, val in trial.items())/2
        if k == 12:
            # 更换边缘但重新填写全部内部坐标，枚举 4096 条真实路径。
            whole = weight = 0
            for path in product(range(2), repeat=k):
                vals = path[::2*h]
                mass = prod(t[path[i-1]][path[i]] for i in range(k))
                real = Q(mass, sum(exact.values()))
                filled = trial[vals]/zz * Q(mass, exact[vals])
                weight += filled
                whole += abs(filled-real)/2
            assert weight == 1 and whole == tv
        assert 0 < tv < 1
        print("CI37–39  k =", k, "界面和辅助指标逐项精确相等，TV", format(float(tv), ".7g"))


def test_controls():
    # 单个横极化的 ± 纵模，t=Y/2 和 t=Y log(2)/32。
    def photon(xy):
        w = pi/xy
        k = lambda t: (1-exp(-t*w))**(-2)
        j = .5*log(k(1)*k(32))-log(k(16.5))
        x = k(1)**2/k(2)
        near(x, ((1+exp(-w))/(1-exp(-w)))**2)
        assert exp(-2*pi*log(2)/(32*xy)) > .5
        assert 0 < j and k(1) > k(2)
        return (j, x, 2*w)
    box, long = photon(1), photon(10000)
    near(box[2], 2*pi)
    assert long[2] < .001 and long[1] > 4e7
    near(long[0], log(33**2/128), 5e-6)
    for c in (1, 3):
        assert (box[1]**(2*c)) > 1 and box[0]*2*c > 0
    # 无量纲热表与固定横宽的临界比较只核查量词差异。
    heat = lambda t: 1+3*exp(-2*t)
    assert heat(1)*heat(32) > heat(16.5)**2
    assert [y*(1/y) for y in (1, 2, 4, 8)] == [1]*4
    print("三种限序对照  方盒 J =", format(box[0], ".9f"), "，长盒 YE =", format(long[2], ".7g"))


def check_readme():
    path = Path(__file__).with_name("README.md")
    text = path.read_text(encoding="utf-8")
    tags = [int(t) for t in re.findall(r"\\tag\{CI(\d+)\}", text)]
    assert tags == list(range(1, 42)), tags
    links = re.findall(r"\]\((\.\./[^)]+)\)", text)
    for link in links:
        assert (path.parent/link.split('#')[0]).is_file(), link
    print("稿件  连续式号", len(tags), "，本地链接", len(links))


if __name__ == "__main__":
    test_dictionary()
    test_greedy()
    test_haar()
    test_physical()
    test_tiling()
    test_windows()
    test_exponents()
    test_complete_circle()
    test_controls()
    check_readme()

