"""AX164 的有限表复算。以 python3 -I -B 执行，只读标准库。"""
from cmath import exp as cexp
from fractions import Fraction as Q
from itertools import product
from math import (acos, comb, cos, exp, factorial, log,
                  pi, prod, sin, sqrt)
from pathlib import Path
import re


def near(a, b, tol=1e-9):
    assert abs(a-b) <= tol*max(1, abs(a), abs(b)), (a, b)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(map(list, zip(*a)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mul(a, b):
    t = transpose(b)
    return [[dot(row, col) for col in t] for row in a]


def chain(*args):
    result = args[0]
    for matrix in args[1:]:
        result = mul(result, matrix)
    return result


def power(a, n):
    result = eye(len(a))
    for _ in range(n):
        result = mul(result, a)
    return result


def add(a, b, f=1, g=1):
    return [[f*x+g*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, f):
    return [[f*x for x in row] for row in a]


def outer(a, b):
    return [[x*y for y in b] for x in a]


def flatten(a):
    return [x for row in a for x in row]


def norm(a):
    return sqrt(sum(abs(x)**2 for x in a))


def dist(a, b):
    return norm(x-y for x, y in zip(a, b))


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def inverse(a):
    n = len(a)
    b = [row[:] + v for row, v in zip(a, eye(n))]
    for i in range(n):
        j = max(range(i, n), key=lambda j: abs(b[j][i]))
        b[i], b[j] = b[j], b[i]
        assert b[i][i]
        b[i] = [v/b[i][i] for v in b[i]]
        for j in range(n):
            if j != i:
                b[j] = [x-b[j][i]*y for x, y in zip(b[j], b[i])]
    return [row[n:] for row in b]


def hermitian_roots(a):
    # 实化后 Jacobi 正交旋转，每对实根只计一次。
    n = len(a)
    mat = [[a[i][j].real for j in range(n)] +
           [-a[i][j].imag for j in range(n)] for i in range(n)]
    mat += [[a[i][j].imag for j in range(n)] +
            [a[i][j].real for j in range(n)] for i in range(n)]
    n *= 2
    for _ in range(80*n*n):
        v, i, j = max((abs(mat[i][j]), i, j)
                      for i in range(n) for j in range(i))
        if v < 2e-14:
            break
        d = (mat[j][j]-mat[i][i])/(2*mat[i][j])
        t = (1 if d >= 0 else -1)/(abs(d)+sqrt(1+d*d))
        c, s = 1/sqrt(1+t*t), t/sqrt(1+t*t)
        for k in range(n):
            if k not in (i, j):
                x, y = mat[k][i], mat[k][j]
                mat[k][i] = mat[i][k] = c*x-s*y
                mat[k][j] = mat[j][k] = s*x+c*y
        mat[i][i] -= t*mat[i][j]
        mat[j][j] += t*mat[i][j]
        mat[i][j] = mat[j][i] = 0.0
    else:
        raise AssertionError("Jacobi 未收敛")
    eig = sorted([mat[i][i] for i in range(n)], reverse=True)
    for x, y in zip(eig[::2], eig[1::2]):
        near(x, y)
    return eig[::2]


# 不等权二值顶点，正边权和顶点权各有半份。
p = [Q(2, 5), Q(3, 5)]
r = [Q(4, 5), Q(6, 7)]
edge = [[Q(9, 10), Q(3, 5)], [Q(3, 5), Q(5, 6)]]


def words(n):
    return list(product(range(2), repeat=n))


def prob(v):
    return prod(p[z] for z in v)


def rectangle(j, h):
    # 四角顶点权略掉。返回左右竖边及上下横边内部读数的正积分。
    out = {}
    for val in words((j+1)*(h+1)):
        def get(x, t):
            return val[x*(h+1)+t]
        a = Q(1)
        for x in range(j+1):
            for t in range(h+1):
                z = get(x, t)
                m = int(x in (0, j))+int(t in (0, h))
                a *= r[z]**(2-m)
                if not m:
                    a *= p[z]
                if x < j:
                    a *= edge[z][get(x+1, t)]**(1+(0 < t < h))
                if t < h:
                    a *= edge[z][get(x, t+1)]**(1+(0 < x < j))
        key = (val[:h+1], val[-h-1:],
               tuple(get(x, t) for x in range(1, j) for t in (0, h)))
        out[key] = out.get(key, Q(0))+a
    return out


def cylinder(q):
    seq = words(q)
    def cap(a):
        return prod(r[x]*edge[x][a[(i+1) % q]] for i, x in enumerate(a))
    ends = list(map(cap, seq))
    return [[ends[i]*ends[j]*prod(edge[x][y]**2 for x, y in zip(a, b))*prob(b)
             for j, b in enumerate(seq)] for i, a in enumerate(seq)]


def reflected(j, h):
    q = 2*h
    om = {}
    for v in words(h+1):
        x = v+v[-2:0:-1]
        om[x] = prob(v)/prob(x)/r[v[0]]/r[v[-1]]
    w = [om.get(x, Q(0)) for x in words(q)]
    u = w
    mat = cylinder(q)
    for _ in range(j):
        u = [dot(row, u) for row in mat]
    return dot(u, [z*prob(s) for z, s in zip(w, words(q))])


def test_folding():
    rect = {}
    for j, h in ((1, 2), (2, 2), (3, 2), (2, 3)):
        rect[j] = table = rectangle(j, h)
        a = sum(prob(u+v+w)*x*x for (u, v, w), x in table.items())
        assert reflected(j, h) == reflected(h, j) == a
    # AX8 的正谱推论，直接核算平切长度递减。
    s = cylinder(4)
    sym = [[float(x)*sqrt(float(prob(u)/prob(v))) for x, v in zip(row, words(4))]
           for row, u in zip(s, words(4))]
    ev = hermitian_roots(sym)
    assert min(ev) >= -1e-12
    d = [float(reflected(j, 2))/ev[0]**j for j in range(1, 6)]
    assert all(x >= y > 0 for x, y in zip(d, d[1:]))
    print("AX8–9　四种折叠双向分解逐项精确相等，真空归一值非增")
    return {2: rectangle(2, 2), 3: rect[3]}


def columns_for_cut(table, j, length=5):
    # 每个位置两个外露物理位。在平方根测度中工作。
    def column(tab, width, left, right):
        cut = (left[0], left[-1])
        return [float(tab[left, right, z[2:]]*r[cut[0]]*r[cut[1]]/prob(cut))
                *sqrt(float(prob(z))) if z[:2] == cut else 0.0
                for z in words(2*width)]
    columns = []
    for left, right in product(words(3), repeat=2):
        av = column(table[j], j, left, right)
        bv = column(table[length-j], length-j, right, left)
        columns.append((float(prob(left+right)), av, bv))
    return columns


def choose_columns(cols, f, count):
    na = sum(w*dot(a, a) for w, a, b in cols)
    nb = sum(w*dot(b, b) for w, a, b in cols)
    nf = norm(f)
    psi = [x/nf for x in f]
    qrows, mass, loss = [], [], [0.0]*len(f)
    for w, a, b in cols:
        wy = (dot(a, a)/na+dot(b, b)/nb)/2
        qrow = [x/(nf*wy) for x in flatten(outer(a, b))]
        assert norm(qrow) <= sqrt(na*nb)/nf+1e-12
        qrows.append(qrow)
        mass.append(w*wy)
    near(sum(mass), 1)
    near(dist([dot(mass, v) for v in zip(*qrows)], psi), 0)
    selected = []
    for _ in range(count):
        scores = [dot(loss, q)-dot(loss, psi) for q in qrows]
        prefix = range(len(cols))
        for bit in range(5, -1, -1):
            def value(group):
                return sum(mass[i]*scores[i] for i in group)/sum(mass[i] for i in group)
            halves = [[i for i in prefix if i >> bit & 1 == z] for z in (0, 1)]
            chosen = min(halves, key=value)
            assert value(chosen) <= value(prefix)+1e-12
            prefix = chosen
        idx = prefix[0]
        assert scores[idx] < 1e-10
        a = cols[idx][1]
        selected.append([x/(sqrt(count)*norm(a)) for x in a])
        loss = [x+y-z for x, y, z in zip(loss, qrows[idx], psi)]
    assert norm(loss)/count <= 3*sqrt(na*nb)/nf/sqrt(count)
    return transpose(selected)


def reshape(v, width):
    return [v[i:i+width] for i in range(0, len(v), width)]


def test_train():
    tab = test_folding()
    # 原长五的整条时间核与 AX7 独立复算。
    steps = power(cylinder(5), 2)
    lookup = {u: i for i, u in enumerate(words(5))}
    f = [float(steps[lookup[z[::2]]][lookup[z[1::2]]]/prob(z[1::2]))
         *sqrt(float(prob(z))) for z in words(10)]
    count, ridge = 9, 0.002
    mats = []
    for j in (2, 3):
        cols = columns_for_cut(tab, j)
        rec = [0.0]*len(f)
        for w, a, b in cols:
            rec = [x+w*y for x, y in zip(rec, flatten(outer(a, b)))]
        assert dist(rec, f) < 1e-12*norm(f)
        a = choose_columns(cols, f, count)
        g = mul(transpose(a), a)
        h = inverse(add(g, eye(count), 1, ridge))
        proj = chain(a, h, transpose(a))
        mats.append((a, h, proj))
    a, h, p1 = mats[0]
    b, k, p2 = mats[1]
    def apply(proj, vec):
        return flatten(mul(proj, reshape(vec, len(f)//len(proj))))
    p1f, p2f = apply(p1, f), apply(p2, f)
    direct = apply(p1, p2f)
    assert dist(f, direct) <= dist(f, p1f)+dist(f, p2f)+1e-12
    left = mul(a, h)
    right = chain(k, transpose(b), reshape(f, 16))
    mid = [mul(transpose(a), b[i::4]) for i in range(4)]
    rec = []
    for row in left:
        for core in mid:
            rec.extend(chain([row], core, right)[0])
    near(dist(rec, direct)/norm(f), 0)
    # 提取单步移位，跨界只传一位置。
    fi = {z: i for i, z in enumerate(words(10))}
    shifted = [rec[fi[z[-2:]+z[:-2]]] for z in words(10)]
    pshift = 0.0
    for v0, v1, v2, v3, v4 in product(range(4), repeat=5):
        x = chain([left[4*v0+v1]], mid[v2], right)[0][4*v3+v4]
        y = chain([left[4*v4+v0]], mid[v1], right)[0][4*v2+v3]
        pshift += x*y
    near(pshift/dot(rec, rec), dot(rec, shifted)/dot(rec, rec))
    print("AX7、13–17　两切口、1024 端点，矩阵乘积与直接投影一致，相对误差",
          format(dist(f, rec)/norm(f), ".6g"))


def test_path_sum():
    # S 的步均含终点测度，l=2。每个点权为中点求积相对于原权的倍数。
    s = [[Q(2, 5), Q(1, 5)], [Q(1, 5), Q(2, 5)]]
    weights = [Q(101, 100), Q(99, 100)]
    l, blocks, q = 2, 3, 3
    n = 2+blocks*q*l
    pert = chain(s, [[weights[0], 0], [0, weights[1]]], s)
    diff = add(power(s, l), pert, 1, -1)
    block = add(power(s, q*l), power(diff, q), 1, -1)
    direct = chain(s, power(block, blocks), s)
    table = {}
    times = range(2, n-1, 2)
    for t in times:
        b = (t-2)//(q*l)
        for y in (0, 1):
            z = [Q(0), Q(0)]
            if b == 0:
                z = transpose(power(s, t))[y]
            for (a, x), val in table.items():
                if a >= t or (a-2)//(q*l) not in (b-1, b):
                    continue
                step = power(s, t-a)[x][y]
                z = [u+v*step for u, v in zip(z, val)]
            table[t, y] = [-v*weights[y] for v in z]
    bsum = scale(eye(2), 0)
    for (a, x), val in table.items():
        if (a-2)//(q*l) == blocks-1:
            bsum = add(bsum, outer(val, power(s, n-a)[x]), 1, (-1)**blocks)
    assert bsum == direct
    original = power(s, n)
    err = max(abs(x/y-1) for x, y in zip(flatten(direct), flatten(original)))
    assert 0 < err < Q(1, 10**5)
    print("AX11 后　长臂三块逐块去空集和有向求和精确一致，逐点误差", float(err))



def test_magnetic():
    lengths = (5, 6, 7)
    cells = list(product(*map(range, lengths)))
    pairs = ((0, 1), (0, 2), (1, 2))
    def move(x, i, d):
        a = list(x)
        a[i] = (a[i]+d) % lengths[i]
        return tuple(a)
    def curl(f, x, i, j):
        return f(x, i)^f(move(x, i, 1), j)^f(move(x, j, 1), i)^f(x, j)
    count = 0
    for mask in words(3):
        mu = [[0]*3 for _ in range(3)]
        for (i, j), b in zip(pairs, mask):
            mu[i][j] = mu[j][i] = b
        def face(x, i, j):
            return int(x[i] == x[j] == 0)*mu[i][j]
        def comp(d, x, i):
            return int(x[d] == 1 and x[i] == 0)*mu[d][i]
        for d in range(3):
            for x in cells:
                for i, j in pairs:
                    assert curl(lambda a, b: comp(d, a, b), x, i, j) == (
                        face(x, i, j)^face(move(x, d, -1), i, j))
                for i in range(3):
                    assert sum(comp(d, move(x, d, -z), i)
                               for z in range(lengths[d])) % 2 == mu[d][i]*(x[i] == 0)
                    for a in range(d):
                        def phi(y):
                            return int(y[d] == y[a] == 1)*mu[d][a]
                        diff = (comp(d, x, i)^comp(a, move(x, d, -1), i)
                                ^comp(a, x, i)^comp(d, move(x, a, -1), i))
                        assert diff == phi(x)^phi(move(x, i, 1))
                        count += 1
        for alpha in words(3):
            for d in range(3):
                for m in range(lengths[d]):
                    u = cexp(2j*pi*(m+0.5*(dot(mu[d], alpha) % 2))/lengths[d])
                    near(u**lengths[d], (-1)**dot(mu[d], alpha))
    # AX24 试环有自由平移轨道，唯一的整基面在标记处。
    for alpha in words(3):
        a = (2, 2, 2)
        support = {(a, 0), (a, 1), (move(a, 0, 1), 1), (move(a, 1, 1), 0)}
        for i, flag in enumerate(alpha):
            if flag:
                support.update((move((0, 0, 0), i, t), i) for t in range(lengths[i]))
        assert len(support) == 4+dot(lengths, alpha)
        squares = [(x, i, j) for x in cells for i, j in pairs
                   if {(x, i), (x, j), (move(x, i, 1), j), (move(x, j, 1), i)}
                   <= support]
        assert squares == [(a, 0, 1)]
        for delta in cells[1:]:
            new = {(tuple((x[i]+delta[i]) % lengths[i] for i in range(3)), j)
                   for x, j in support}
            assert support-new
    print("AX6、24　八背景、八电角色，补偿换序", count, "项及标记环支撑通过")


def test_compressed_words():
    n = 6
    t = [[int(i == (j+1) % n) for j in range(n)] for i in range(n)]
    spectrum = [1, .45, .07, .00003, .07, .45]
    spec = [x/sum(spectrum) for x in spectrum]
    y = [[sum(spec[l]*cos(2*pi*l*(i-j)/n) for l in range(n))/n
          for j in range(n)] for i in range(n)]
    assert min(flatten(y)) > 0
    v = [(-1)**i+0.0004*cos(2*pi*i/n) for i in range(n)]
    removed = scale(outer(v, v), 1/dot(v, v))
    p = add(eye(n), removed, 1, -1)
    r0 = chain(p, y, p)
    r = scale(r0, 1/trace(r0))
    delta = dist(flatten(y), flatten(r))
    ops = []
    for j in range(n):
        w = chain(p, power(mul(t, p), j))
        g = power(t, j)
        assert norm(flatten(chain(removed, g, y))) <= delta+1e-10
        e = add(chain(r, w, r), chain(y, g, y), 1, -1)
        nuclear = sum(sqrt(max(0, a)) for a in hermitian_roots(mul(transpose(e), e)))
        assert nuclear < (j+3)*delta
        ops.append(chain(r, w, r))
    bs, zs = [], []
    for chi in range(n):
        projected = scale(eye(n), 0j)
        for j in range(n):
            projected = add(projected, ops[j], 1, cexp(-2j*pi*chi*j/n)/n)
        herm = [[(projected[i][j]+projected[j][i].conjugate())/2
                 for j in range(n)] for i in range(n)]
        bs.extend(max(x, 0) for x in hermitian_roots(herm))
        zs.extend([spec[chi]**2]+[0]*(n-1))
    err = sum(abs(x-y0) for x, y0 in zip(bs, zs))
    assert 0 < err < n*(n+3)*delta
    for exponent in (1, 7/3, 6.25):
        a, b = ([x**exponent for x in v] for v in (bs, zs))
        diff = sum(abs(x-y0) for x, y0 in zip(a, b))/sum(b)
        assert diff <= (1+err/max(zs))**exponent-1+1e-12
        near(sum(b)/sum(spec)**(2*exponent), sum(x**(2*exponent) for x in spec))
        for e in (0, 1):
            coeff = [(-1)**(e*(i//n)) for i in range(n*n)]
            assert abs(dot(coeff, a)/sum(a)-dot(coeff, b)/sum(b)) <= 2*diff+1e-10
    print("AX18–22　六个角色的压缩生成元，重根和非整次幂误差", format(err, ".7g"))


def test_cubature():
    # Hurwitz 单位四元数为一个小球面积分表。扰动重复数后求经验 Gram 修正。
    nodes = [tuple(Q(1 if i == j else 0)*sign for i in range(4))
             for j in range(4) for sign in (-1, 1)]
    nodes += list(product((Q(-1, 2), Q(1, 2)), repeat=4))
    def moment(idx):
        if any(i % 2 for i in idx):
            return Q(0)
        total = sum(idx)//2
        return Q(prod(prod(range(1, i, 2)) for i in idx), 2**total*factorial(total+1))
    def values(idx):
        return [prod(x**i for x, i in zip(row, idx)) for row in nodes]
    indices = [i for i in product(range(6), repeat=4) if sum(i) <= 5]
    for idx in indices:
        assert sum(values(idx))/24 == moment(idx)
    basis = [i for i in indices if sum(i) <= 2 and i != (2, 0, 0, 0)]
    rows = transpose(list(map(values, basis)))
    w = [Q(11 if i == 0 else 10, 241) for i in range(24)]
    g = mul(transpose(rows), [[u*t for u in row] for row, t in zip(rows, w)])
    correction = [dot(row, list(map(moment, basis))) for row in inverse(g)]
    new = [v*dot(row, correction) for v, row in zip(w, rows)]
    assert min(new) > 0 and sum(new) == 1 and new != w
    for idx in indices:
        if sum(idx) <= 2:
            assert dot(values(idx), new) == moment(idx)
    print("AX23 后　有理四元数矩", len(indices), "项和非等权经验 Gram 正修正通过")


def test_feature():
    # 真电核的坐标插入。分别将零至四十阶特征配对及其模方展开。
    for beta in (1, 1.5, 4):
        for z in (-.8, -.1, .3, 1):
            x0 = sqrt(1-z*z)
            first = 0
            length = 0
            for j in range(41):
                phi = sqrt(exp(-beta)*beta**j/factorial(j))
                phi1 = sqrt(exp(-beta)*beta**(j+1)/factorial(j+1))
                coeff = sqrt((j+1)/beta)*phi
                first += phi1*coeff*x0*z**j
                length += coeff**2
            near(first, x0*exp(beta*(z-1)))
            near(length, 1+1/beta)
    # 对整数截断系数逐一检验乘性界，保留 b 与 beta 两个参数。
    def polynomial(beta, d):
        normal = sum(beta**i/factorial(i) for i in range(d+1))
        v = [sum(comb(i, j)*(beta/2)**i/factorial(i) for i in range(j, d+1))
             /normal for j in range(d+1)]
        return [sum(v[i]*v[j-i] for i in range(max(0, j-d), min(d, j)+1))
                for j in range(2*d+1)]
    for d in (3, 8, 20):
        a, b = Q(5, 2), Q(251, 100)
        x, y = polynomial(a, d), polynomial(b, d)
        assert all(abs(log(u/v)) <= 2*(d+1)*float(b-a) for u, v in zip(x, y))
    print("AX25　电核插入范数及截断系数乘性界通过")


def test_seam():
    # 独立二值点规例。某面近最小值当且仅当两端位相同。
    n, a = 6, Q(1, 40)
    seq = words(n)
    def bump(x, y):
        hit = sum(u == v for u, v in zip(x, y))
        return a**(n-hit), hit >= 5
    row = [bump(seq[0], y) for y in seq]
    tau = Q(sum(z for x, z in row), len(seq))
    s2 = sum(x*x for x, _ in row)
    true = sum(x*x for x, yes in row if yes)/s2
    cutnorm = sum(x for x, yes in row)/sqrt(len(seq)*float(s2))
    assert 0 < cutnorm**2 <= tau < true
    for y in seq:
        other = [bump(x, y) for x in seq]
        assert sorted(other) == sorted(row)
    for beta in (1e4, 1e8, 1e12):
        v = log(beta)**2/beta
        theta = acos(1-v)
        cap = (theta-cos(theta)*sin(theta))/pi
        assert 0 < cap < v**1.5
    print("AX26–27　跨口面小表的真概率", format(float(true), ".6g"),
          "与独立上端", str(tau))


def test_exponents():
    h, ell, w = Q(1, 3), Q(1, 9), Q(2, 3)
    assert 3*(1-h) == 2
    assert 1+w+h == 2
    assert 2+h-3*ell == 2
    assert 2+h+ell-w < 2
    assert 1+h < 2 and h+ell < 2
    for width in [Q(i, 99) for i in range(34)]:
        windows, cuts = width, 1-2*width
        assert windows <= cuts and 3*(1-width)-cuts <= 2
        assert 1+2*width < 2
    # 旧的上端中层宽和时间选点都达到 21/10。
    assert 3*(1-Q(3, 10)) == Q(3, 10)+2*Q(9, 10) == Q(21, 10)
    print("AX1　时间列、短臂宽、横热迹均为 2，精度摊销为", 2+h+ell-w)


def test_physics():
    # 一个横极化的正负纵波数。这里另核对三色通量的 Poisson 求和系数。
    for x in (1, 4, 16, 64):
        e = 2*pi/x
        assert exp(-e*log(2)/32) > .5
        near(e*x, 2*pi)
        near(exp(-e*x/4), exp(-pi/2))
    def theta(t):
        return sum(exp(-pi*t*i*i) for i in range(-200, 201))
    def flux(n, x):
        return (theta(n/x)*theta(n/x))**3
    x = 64
    near(flux(1, x), x**3)
    near(flux(1, x)*flux(3, x)/flux(2, x)**2, 64/27)
    for table in ((1, .7, .2), (1, .6)):
        p0 = [a/sum(table) for a in table]
        def m(t):
            return sum(a**t for a in p0)
        j = .5*log(m(32))-log(m(16.5))
        v0 = (m(3)-m(2)**2)/m(2)**3
        assert j > 0 and v0 > 0
        near(sum(j for _ in range(16)), 16*j)
    print("物理反查　纵光子权、三色通量 64/27、共形和临界固定表通过")



def test_signed_sampler():
    def generated(v):
        if len(v) == 1:
            return [Q(1)]
        if sum(v) <= 0:
            return [Q(1)]+[Q(0)]*(len(v)-1)
        sides = (v[:len(v)//2], v[len(v)//2:])
        mass = [max(Q(0), sum(s)) for s in sides]
        return [x*t/sum(mass) for t, side in zip(mass, sides) for x in generated(side)]
    p0 = list(map(Q, [9, 6, 0, 8, 0, 4, 0, 3]))
    for v in ([9, 5, -1, 8, 2, 2, -3, 2], [-3]*8, [0]*8, p0):
        s = list(map(Q, v))
        q = generated(s)
        assert min(q) >= 0 and sum(q) == 1
        if sum(s) > 0:
            assert all(x*sum(s) <= max(y, 0) for x, y in zip(q, s))
        e = sum(abs(x-y) for x, y in zip(p0, s))
        assert sum(abs(x-y*sum(p0)) for x, y in zip(p0, q))/2 <= 4*e
    print("AX29　有负叶、负父、零总和及正表的逐边抽取均通过")


def tensor(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def test_paired_cut():
    # 两臂各有一个外露位，每个空间小段在同一位置插入秩一权。
    # 有限计数测度。小段的误差刻意不取零。
    exact, chosen, vectors = {}, {}, {}
    for r in (0, 1):
        for i in range(4):
            for bit in (0, 1):
                left = [Q(4+i+r, 9), Q(2+bit+r, 8)]
                right = [Q(7-i+bit, 11), Q(3+i+r, 10)]
                v = (r, i, bit)
                vectors[v] = left, right
                chosen[v] = outer(left, right)
                exact[v] = add(chosen[v], [[1, -2], [2, 1]], 1,
                               Q((-1)**(i+r+bit), 110))
    def pair(i, bit, which):
        return tensor(which[0, i, bit], which[1, i, bit])
    def pref(bits):
        full, cut = [], []
        for i in range(4):
            opts = [bits[i]] if i < len(bits) else (0, 1)
            for values, tab in ((full, exact), (cut, chosen)):
                m = scale(eye(4), 0)
                for bit in opts:
                    m = add(m, pair(i, bit, tab))
                values.append(m)
        prod0 = trace(chain(*full))
        compressed = []
        for i in (0, 2):
            residual = mul(add(full[i], cut[i], 1, -1),
                           add(full[i+1], cut[i+1], 1, -1))
            compressed.append(add(mul(full[i], full[i+1]), residual, 1, -1))
        return prod0, trace(chain(*compressed))
    # 从各入点往后到下一入点，最终缝合。此求和不调用上面的块公式。
    def rank_one(bits):
        total = Q(0)
        for subset in words(4):
            if not any(subset[:2]) or not any(subset[2:]):
                continue
            value = (-1)**sum(subset)
            points = [i for i, yes in enumerate(subset) if yes]
            for x, y in zip(points, points[1:]+points[:1]):
                for r in (0, 1):
                    row = vectors[r, x, bits[x]][1]
                    for step in range(1, (y-x) % 4):
                        j = (x+step) % 4
                        row = mul([row], exact[r, j, bits[j]])[0]
                    value *= dot(row, vectors[r, y, bits[y]][0])
            total += value
        return total
    leaves = {s: pref(s) for s in words(4)}
    for z in leaves:
        assert rank_one(z) == leaves[z][1]
        direct = prod(trace(chain(*(exact[r, i, z[i]] for i in range(4))))
                      for r in (0, 1))
        assert direct == leaves[z][0]
    for i in range(5):
        for v in words(i):
            for j in (0, 1):
                assert pref(v)[j] == sum(x[j] for z, x in leaves.items() if z[:i] == v)
    # 未识别两臂外露位时先估二范，最后再收成同一中片的一范。
    def arm(mat, r, i):
        return norm(x for bit in (0, 1) for x in flatten(mat[r, i, bit]))
    raw, residual = [], []
    dif = {v: add(exact[v], chosen[v], 1, -1) for v in exact}
    for i in range(4):
        raw.append(arm(exact, 0, i)*arm(exact, 1, i))
        residual.append(arm(dif, 0, i)*arm(exact, 1, i)
                        +arm(chosen, 0, i)*arm(dif, 1, i))
    upper = (prod(raw[:2])*prod(residual[2:])+prod(residual[:2])*prod(raw[2:])
             +prod(residual))
    loss = float(sum(abs(x-y) for x, y in leaves.values()))
    assert 0 < loss < upper
    print("AX31–35　双臂同位切口、31 份有号前缀和及二范乘积界通过，误差",
          format(loss, ".6g"), "≤", format(upper, ".6g"))



def test_half_kernel():
    # 六点上保留四个不同实谱值，把极小根删去并轻旋转它和常数的二维平面。
    n = 6
    spec = [1, .40, .11, 1e-5, .11, .40]
    spec = [v/sum(spec) for v in spec]
    smaller = [v/(1-spec[3]) if i != 3 else 0.0 for i, v in enumerate(spec)]
    def circ(v, p):
        return [[sum(x**p*cos(2*pi*l*(i-j)/n) for l, x in enumerate(v))/n
                 for j in range(n)] for i in range(n)]
    def unit(vec):
        return [x/norm(vec) for x in vec]
    def hs(a):
        return norm(flatten(a))
    def normalized(a):
        return scale(a, 1/hs(a))
    v, w = unit([1]*n), unit([(-1)**i for i in range(n)])
    theta = 0.0007
    plane = add(outer(v, v), outer(w, w))
    rotation = add(outer(w, v), outer(v, w), 1, -1)
    q = add(add(eye(n), plane, 1, cos(theta)-1), rotation, 1, sin(theta))
    def perturbed(p):
        return chain(q, circ(smaller, p), transpose(q))
    delta = hs(add(perturbed(1), circ(spec, 1), 1, -1))
    proj = chain(q, add(eye(n), outer(w, w), 1, -1), transpose(q))
    g = [[int(i == (j+1) % n) for j in range(n)] for i in range(n)]
    for p in (1.0, 1.25, 13/6):
        amp, new = normalized(circ(spec, p)), normalized(perturbed(p))
        eps = hs(add(amp, new, 1, -1))
        assert eps < 2*p*(delta/spec[0])*(1+delta/spec[0])**(p-1)
        assert hs(mul(add(eye(n), proj, 1, -1), amp)) <= eps
        assert sum(abs(x*x-y*y) for x, y in zip(flatten(amp), flatten(new))) <= 2*eps
        law = [dot(x, x) for x in amp]
        rows, app = list(map(unit, amp)), list(map(unit, new))
        assert sum(d*dist(x, y)**2 for d, x, y in zip(law, rows, app)) <= 4*eps**2
        err = {}
        for s in range(n):
            h = power(g, s)
            comp = mul(proj, power(mul(g, proj), s))
            err[s] = add(chain(rows, h, transpose(rows)),
                         chain(app, comp, transpose(app)), 1, -1)
        def loss(i, j):
            return sum(abs(sum(err[s][i][j]*cexp(-2j*pi*k*s/n)/n for s in range(n)))
                       for k in range(n))
        for weight in (outer(law, law), [[x*x for x in v] for v in amp]):
            total = sum(weight[i][j]*loss(i, j)**2 for i in range(n) for j in range(n))
            assert sqrt(total) < n*(n+5)*eps
    print("AX36–38　非整数半核、行误差、两种真边缘耦合及逐步投影通过")



def test_su2_fold():
    # SU(2) 的 x,t 单格、Y 周期一格。三条树边规成单位元。
    # 四角各有一条 Y 环。用 f(z)=(3+z)/4 检查真实群积分的折叠。
    nodes = [tuple(Q(int(i == j)*sign) for i in range(4))
             for j in range(4) for sign in (-1, 1)]
    nodes += list(product((Q(-1, 2), Q(1, 2)), repeat=4))
    h = [[int(6+2*dot(u, v))**2 for v in nodes] for u in nodes]
    h3 = power(h, 3)
    # 余下非树边 q 的实部 z。先固定 q 沿第一虚轴，对角环求积。
    def spin_sum(z, t):
        assert z*z+t*t == 1
        c, s = 2*z*z-1, 2*z*t
        v1 = [(v[0], v[1], c*v[2]-s*v[3], s*v[2]+c*v[3]) for v in nodes]
        return sum(h3[i][j]*(6+2*dot(u, v))**2
                   for i, u in enumerate(nodes) for j, v in enumerate(v1))
    points = [(Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13))]
    values = [spin_sum(*pair) for pair in points]
    basis = [[Q(1), z*z, z**4] for z, _ in points]
    coeff = [dot(row, values) for row in inverse(basis)]
    assert dot(coeff, [1, 1, 1]) == spin_sum(Q(1), Q(0))
    def moment(i):
        return Q(comb(2*i, i), 4**i*(i+1))
    # g(z)=((3+z)/4)^4 乘以 z^(2i) 的积分。
    mu = [(81*moment(i)+54*moment(i+1)+moment(i+2))/256 for i in range(3)]
    z_direct = dot(coeff, mu)/24**4/64**4
    # 折成沿 x 的两步 t 横圈。先把法向 q 积掉，余下四个角环。
    # q 的虚轴 n 在 S² 上均匀，二次和四次矩分别给 1/3、1/15。
    def weighted(a, b=0, c=0):
        return a*mu[0]+b*mu[1]+c*mu[2]
    def transfer_entry(u, v):
        l = 6+2*u[0]*v[0]
        a = dot(u[1:], v[1:])
        c = (1-u[0]**2)*(1-v[0]**2)
        mean = a*weighted(-1, 4)/3
        square = (a*a*(weighted(1, -4, 4)+2*weighted(-2, 6, -4)/3)
                  +(c+2*a*a)*weighted(4, -8, 4)/15
                  +(c-a*a)*weighted(0, 4, -4)/3)
        return l*l*mu[0]+4*l*mean+4*square
    transfer = [[transfer_entry(u, v) for v in nodes] for u in nodes]
    z_folded = trace(chain(h, transfer, h, h))/24**4/64**4
    assert 0 < z_direct == z_folded < 1
    assert z_folded != trace(power(h, 4))*mu[0]/24**4/64**4
    print("AX8　SU(2) 一格横圈的两个积分次序精确一致，折叠配分", z_folded)



def test_entropy():
    # 独立相关二值跨口的精确 Schmidt 权。熵按口数加法，核范按口数乘法。
    a = .06
    u = (1+a)**2/(2*(1+a*a))
    v = 1-u
    for n in range(2, 11):
        weights = sorted((prod(v if x else u for x in w) for w in words(n)), reverse=True)
        s = -sum(x*log(x) for x in weights)
        half = sum(sqrt(x) for x in weights)
        near(sum(weights), 1)
        near(s, -n*(u*log(u)+v*log(v)))
        near(half, (sqrt(u)+sqrt(v))**n)
        assert s <= 2*log(half)+1e-10
        r = 2**(n//2)
        assert s >= sum(weights[r:])*log(r)
    print("AX39　空间谱熵、奇异值和及漏量下端通过")


def test_links():
    path = Path(__file__).resolve().with_name("README.md")
    src = path.read_text(encoding="utf-8")
    names = re.findall(r"\]\(([^)]+\.md)\)", src)
    assert names
    for name in names:
        assert (path.parent/name).is_file(), name
    tags = [int(z) for z in re.findall(r"\\tag\{AX(\d+)\}", src)]
    assert tags == list(range(1, 40)), tags
    print("文档　39 个式号和", len(set(names)), "个本地引用通过")


if __name__ == "__main__":
    test_links()
    test_exponents()
    test_train()
    test_su2_fold()
    test_path_sum()
    test_magnetic()
    test_compressed_words()
    test_cubature()
    test_feature()
    test_seam()
    test_signed_sampler()
    test_paired_cut()
    test_half_kernel()
    test_entropy()
    test_physics()
