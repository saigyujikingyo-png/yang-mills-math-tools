"""独立检查 DA 的有限代数、幂次及反例。只用标准库，不读写数据文件。"""

from fractions import Fraction as Q
from itertools import product, permutations
from math import prod


counts = {}


def confirm(name, pred):
    if not pred:
        raise AssertionError((name, counts.get(name, 0)))
    counts[name] = counts.get(name, 0) + 1


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def tp(a):
    return list(map(list, zip(*a)))


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def mat(a, *rest):
    for b in rest:
        if len(a[0]) != len(b):
            raise ValueError((len(a[0]), len(b)))
        bt = tp(b)
        a = [[dot(row, col) for col in bt] for row in a]
    return a


def mv(a, v):
    return [dot(row, v) for row in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def times(x, a):
    return [[x * t for t in row] for row in a]


def plus(*args):
    return [[sum(t) for t in zip(*r)] for r in zip(*args)]


def diff(a, b):
    return plus(a, times(-1, b))


def zeros(n, m):
    return [[0] * m for _ in range(n)]


def mpow(a, n):
    b = eye(len(a))
    while n > 0:
        if n % 2:
            b = mat(b, a)
        n //= 2
        if n:
            a = mat(a, a)
    return b


def inverse(a):
    n = len(a)
    aug = [list(map(Q, x + y)) for x, y in zip(a, eye(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if aug[j][i] != 0)
        aug[i], aug[j] = aug[j], aug[i]
        v = aug[i][i]
        aug[i] = [t / v for t in aug[i]]
        for j in range(n):
            if i != j:
                v = aug[j][i]
                aug[j] = [x - v * y for x, y in zip(aug[j], aug[i])]
    return [r[n:] for r in aug]


def block(a, m=3):
    return [[v for component in row for v in component[i]]
            for row in a for i in range(m)]


def cross(x):
    a, b, c = x
    return [[0, -c, b], [c, 0, -a], [-b, a, 0]]


def parts(a, n=3):
    return [a[i:i+n] for i in range(0, len(a), n)]


def vadd(a, b, fac=1):
    return [x + fac * y for x, y in zip(a, b)]


def reflection():
    name = "DF6 及 DA53 原周期"
    t = [[3, 1], [1, 2]]
    a = [[1, 2], [2, 0]]
    non_sym = [[[0, 1], [0, 0]], [[2, 1], [0, 1]], [[1, 0], [1, 2]]]
    for d in range(1, 9):
        for n in range(2*d, 2*d+23):
            k = 2 * (n // (2*d))
            z = tr(mpow(t, n))
            lhs = tr(mat(a, mpow(t, n-d)))
            confirm(name, lhs ** (k*n) <= tr(mpow(a, k)) ** n * z ** (k*(n-d)))
            ta = mpow(t, n//2-d)
            f = mat(a, ta)
            g = mpow(t, n//2)
            mid = mpow(t, n % 2)
            sq = lambda x, y: tr(mat(x, mid, tp(y)))
            confirm(name, sq(f, g) == lhs and sq(g, g) == z)
            confirm(name, sq(f, g)**2 <= z * sq(f, f))
    for d in range(1, 8):
        for n in range(4*d, 4*d + 35):
            k = 1 << ((n // (2*d)).bit_length() - 1)
            z = tr(mpow(t, n))
            w = Q(n, k) - d
            confirm(name, d <= w < 3*d and Q(n, 4) < k*d <= Q(n, 2))
            for count in range(1, min(n//(4*d), len(non_sym))+1):
                gaps = [3*d] * count
                gaps[-1] += n - 4*d*count
                total = eye(2)
                rhs = z ** (k-count)
                for kernel, gap in zip(non_sym, gaps):
                    total = mat(total, kernel, mpow(t, gap))
                    mirror = mpow(mat(tp(kernel), kernel), k//2)
                    rhs *= tr(mat(mirror, mpow(t, n-k*d)))
                confirm(name, tr(total) ** k <= rhs)
    # 非自伴段若直接重复而不取镜像，非零概率会被上控到零。
    a = non_sym[0]
    confirm(name, tr(mat(a, mpow(t, 12))) > 0 and mpow(a, 4) == zeros(2, 2))


def gauge_trace():
    name = "DF14 非平坦点规"
    e = eye(3)
    z3 = zeros(3, 3)
    c, s = Q(3, 5), Q(4, 5)
    rot = [
        [[c, -s, 0], [s, c, 0], [0, 0, 1]],
        [[1, 0, 0], [0, c, -s], [0, s, c]],
        [[c, 0, s], [0, 1, 0], [-s, 0, c]],
    ]
    edges = [(0, 1, rot[0]), (1, 2, rot[1]), (0, 2, rot[2]), (2, 0, e)]
    d = block([[e if j == x else times(-1, r) if j == y else z3
                for j in range(3)] for x, y, r in edges])
    p = tp([eye(9)[i] for i in (0, 2, 3, 7)])
    ht = tp(mat(d, p))
    ni = inverse(mat(ht, d, p))
    solve = mat(p, ni, ht)
    pi = diff(eye(9), mat(solve, d))
    v = [Q((i*i + 3*i + 1) % 11 - 4, 7) for i in range(12)]
    w = [Q((5*i + 2) % 7 - 3, 9) for i in range(9)]
    z = vadd(mv(pi, w), mv(solve, v), -1)
    y = vadd(v, mv(d, z))
    confirm(name, not any(mv(ht, y)) and tr(pi) == 5 and mat(pi, pi) == pi)

    def db(h):
        result = []
        for hi, (x, end, r) in zip(parts(h), edges):
            m = times(-1, cross(hi))
            result.append([m if j == x else mat(m, r) if j == end else z3
                           for j in range(3)])
        return block(result)

    def dz(xi):
        h = mv(d, xi)
        dv = []
        for hi, vi, (x, _, _) in zip(parts(h), parts(v), edges):
            dv.extend(mv(cross(vadd([2*q for q in parts(xi)[x]], hi, -1)), vi))
        return [-a for a in mv(solve, vadd(dv, mv(db(h), z)))]

    grad = tp([dz(xi) for xi in eye(9)])
    ad = block([[times(2, cross(zi)) if i == j else z3
                 for j in range(3)] for i, zi in enumerate(parts(z))])
    k = plus(grad, ad)
    dn = mat(ht, db(y), p)
    confirm(name, dn == times(-1, mat(ht, d, k, p)))
    small = tr(mat(pi, k))
    confirm(name, small == tr(mat(ni, dn)) + tr(grad))
    confirm(name, small != 0 and tr(ad) == 0 and tr(grad) != 0)
    print("DF14 低维迹", small)


def schur():
    name = "DA11–14 精确压缩"
    d = [[3, 0, 0], [4, 0, 0], [0, 2, 0], [0, 0, Q(1, 7)], [0, 0, 0]]
    h = tp([[Q(3, 5), Q(4, 5), 0, 0, 0], [0, 0, 1, 0, 0]])
    t = tp([[-Q(4, 5), Q(3, 5), 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]])
    p = tp(eye(3)[:2])
    b = [[Q((2*i + 3*j + i*j) % 7 - 3, 5) for j in range(5)] for i in range(4)]
    var = plus(d, [[Q((2*i + j) % 5 - 2, 19) for j in range(3)] for i in range(5)])
    for s2 in map(Q, (1, 2, 4, 7)):
        g = plus(mat(tp(b), b), mat(d, tp(d)), times(s2, eye(5)))
        q = inverse(g)
        cg = mat(t, inverse(mat(tp(t), g, t)), tp(t))
        ps = mat(t, tp(t))
        gmix = mat(cg, tp(b), b, h)
        sq = mat(gmix, tp(h), q, h, tp(gmix))
        confirm(name, diff(mat(ps, q, ps), cg) == sq and tr(sq) > 0)
        zz = mat(inverse(plus(mat(tp(d), d), times(s2, eye(3)))), tp(d))
        m = plus(mat(tp(d), var), times(s2, eye(3)))
        zv = mat(inverse(m), tp(d))
        confirm(name, zv == mat(inverse(plus(eye(3), mat(zz, diff(var, d)))), zz))
        zp = mat(p, inverse(mat(tp(p), m, p)), tp(p), tp(d))
        confirm(name, mat(tp(p), m, diff(zv, zp)) == zeros(2, 5))
        e = Q(1, 73)
        new = mat(inverse(plus(m, times(e, eye(3)))), tp(d))
        confirm(name, diff(new, zv) == times(-e, mat(inverse(m), new)))
    # 矩阵元按不同方式重复，覆盖 DA12 的非方阵情形。
    vecs = [[Q(3, 5), Q(4, 5)], [Q(5, 13), -Q(12, 13)], [0, 1], [Q(1, 2), Q(1, 3)]]
    gram = mat(vecs, tp(vecs))
    for j in range(31):
        x = [[(j + i*i + i*l + l*3) % 11 - 5 for l in range(5)] for i in range(7)]
        hx = [[v * gram[(i+j)%4][(l*j+2)%4] for l, v in enumerate(row)] for i, row in enumerate(x)]
        norm4 = lambda m: tr(mpow(mat(tp(m), m), 2))
        confirm(name, norm4(hx) <= norm4(x))



def matjet(a):
    n, m = len(a), len(a[0])
    return a, zeros(n, m), zeros(n, m)


def jadd(*items):
    return tuple(plus(*terms) for terms in zip(*items))


def jscale(c, a):
    return tuple(times(c, v) for v in a)


def jt(a):
    return tuple(tp(k) for k in a)


def jm(a, *items):
    for item in items:
        a = tuple(plus(*(mat(a[i], item[k-i]) for i in range(k+1))) for k in range(3))
    return a


def ji(a):
    x = inverse(a[0])
    y = times(-1, mat(x, a[1], x))
    return x, y, times(-1, mat(x, plus(mat(a[1], y), mat(a[2], x))))


def qmul(a, b):
    x, y = a[1:], b[1:]
    return [a[0]*b[0] - dot(x, y)] + [
        a[0]*v + b[0]*u + r for u, v, r in zip(x, y, mv(cross(x), y))]


def qjmul(a, *items):
    for item in items:
        a = tuple([sum(t) for t in zip(*(qmul(a[i], item[k-i]) for i in range(k+1)))]
                  for k in range(3))
    return a


def qexp(v):
    return [1, 0, 0, 0], [0]+v, [-Q(dot(v, v), 2), 0, 0, 0]


def qconst(v):
    return v, [0]*4, [0]*4


def qdiff(a, b):
    return tuple(vadd(x, y, -1) for x, y in zip(a, b))


def qadj(q):
    star = tuple([a[0]] + [-v for v in a[1:]] for a in q)
    cols = [qjmul(q, qconst([0]+u), star) for u in eye(3)]
    return tuple(tp([c[k][1:] for c in cols]) for k in range(3))


def wilson_jet():
    name = "DA15–21 单面二阶展开"
    edges = [(0, 1), (1, 3), (0, 2), (2, 3)]
    ws = [[2, 1, -1], [-1, -2, 0], [0, 1, 2], [1, 0, 0]]
    av = [[1, -2, 3], [0, 2, 1], [1, 1, 0], [2, 1, -1]]
    ref = [qexp(v) for v in ws]
    star = [qjmul(qexp(a), q) for a, q in zip(av, ref)]
    rotations = []
    for v in av:
        m = cross(v)
        rotations.append((eye(3), m, times(Q(2, 3), mat(m, m))))
    blk0 = matjet(zeros(3, 3))
    w = tuple(block([[r[k] if i == j else blk0[k] for j in range(4)]
                     for i, r in enumerate(rotations)]) for k in range(3))

    def gradient(us):
        a = [qadj(q) for q in us]
        return tuple(block([[matjet(eye(3))[k] if j == x else
                             times(-1, adj[k]) if j == y else zeros(3, 3)
                             for j in range(4)] for adj, (x, y) in zip(a, edges)])
                     for k in range(3))

    def bmatrix(us):
        cols = []
        for i in range(4):
            for v in eye(3):
                vals = us[:]
                vals[i] = qjmul(qconst([0]+v), vals[i])
                start = (i // 2)*2
                out = qjmul(vals[start], vals[start+1])
                cols.append(out if i < 2 else tuple([-x for x in u] for u in out))
        return tuple(tp([c[k] for c in cols]) for k in range(3))

    d, ds = gradient(ref), gradient(star)
    b0 = bmatrix(ref)
    area = qdiff(qjmul(ref[0], ref[1]), qjmul(ref[2], ref[3]))
    zero = qconst([0]*4)
    fg = []
    for v in eye(12):
        parts_v = parts(v)
        left = qjmul(qconst([0]+parts_v[0]), area)
        right = qjmul(area, qconst([0]+parts_v[3]))
        fg.append(qdiff(left, right))
    target = tuple(tp([col[k] for col in fg]) for k in range(3))
    confirm(name, jm(b0, d) == target and area != zero)
    ident = matjet(eye(12))
    b = jm(bmatrix(star), w)
    var = jm(ji(w), ds)
    mass = jscale(Q(3, 2), ident)
    zd = jm(ji(jadd(jm(jt(d), d), mass)), jt(d))
    zm = jm(ji(jadd(jm(jt(d), var), mass)), jt(d))
    alt = jm(ji(jadd(ident, jm(zd, jadd(var, jscale(-1, d))))), zd)
    confirm(name, zm == alt)
    pi = jadd(ident, jscale(-1, jm(d, zd)))
    g = jadd(jm(jt(b), b), jm(d, jt(d)), mass)
    q = ji(g)
    cm = jm(pi, q, pi)
    confirm(name, jm(q, g) == ident)
    confirm(name, jm(jt(d), pi) == jm(mass, zd))
    confirm(name, cm == jt(cm))
    confirm(name, any(v for row in cm[1] for v in row))
    for x in (cm, jm(zm, d), jm(cm, cm), jm(cm, jt(zm), zm)):
        confirm(name, tr(x[1]) == 0 and tr(x[2]) != 0)
    # 两端各取一次颜色行列式，三根一同收缩。
    def sign(idx):
        return (-1) ** sum(x > y for i, x in enumerate(idx) for y in idx[i+1:])
    perms = list(permutations(range(3)))
    coeffs = []
    for k in range(3):
        coeff = Q(0)
        for a, f in product(perms, repeat=2):
            for k0 in range(k+1):
                for k1 in range(k+1-k0):
                    k2 = k-k0-k1
                    coeff += (sign(a)*sign(f)*cm[k0][a[0]][3+f[0]]
                              * cm[k1][3+a[1]][6+f[1]]*cm[k2][6+a[2]][f[2]])
        coeffs.append(coeff)
    confirm(name, coeffs[0] != 0 and coeffs[1] == 0 and coeffs[2] != 0)
    print("单面 tr C 二次系数", tr(cm[2]), "三根收缩二次系数", coeffs[2])


def gaussian():
    # 各标准高斯用有理七点公式，逐项重验零至七阶后使用。
    name = "DF42–44 与 DA24–27"
    weights = [Q(7, 18), Q(1, 4), Q(1, 20), Q(1, 180)]
    nodes = range(-3, 4)
    for k, target in enumerate([1, 0, 1, 0, 3, 0, 15, 0]):
        confirm(name, sum(weights[abs(i)] * i**k for i in nodes) == target)
    t = [[[Q([2, -3, 1, -4][i+j+k], 5) for k in range(2)] for j in range(2)]
         for i in range(2)]
    a = [[tr(mat(x, y)) for y in t] for x in t]
    d = [[Q(-1, 7), Q(2, 3)], [Q(2, 3), Q(4, 5)]]
    s = Q(1, 9)
    confirm(name, mat(d, a) != mat(a, d) and d[0][0] * d[1][1] < d[0][1]**2)
    b = lambda y: [dot(y, mv(h, y))-tr(h) for h in t]
    bp = lambda y: times(2, [mv(h, y) for h in t])
    cubic = lambda x: dot(x, mv(d, b(x)))
    grad = lambda x: vadd(mv(d, b(x)), mv(bp(x), mv(d, x)))
    tot = [Q(0)]*10
    eg = [Q(0)]*2
    for i, j in product(nodes, repeat=2):
        w = weights[abs(i)] * weights[abs(j)]
        x = [i, j]
        z = b(x)
        ge = grad(x)
        trial = vadd(x, z, -s)
        eg = vadd(eg, ge, w)
        p3z = dot(z, mv(d, [dot(z, mv(h, z)) for h in t]))
        values = [dot(ge, z), dot(ge, ge), dot(z, mv(d, z)), p3z, cubic(trial),
                  tr(mpow(bp(x), 3)), dot(z, z), tr(mpow(bp(x), 2)),
                  dot(mv(bp(x), z), mv(bp(x), z)),
                  dot(x, mv(bp(x), z))]
        tot = vadd(tot, values, w)
    confirm(name, tot[0] == 6*tr(mat(d, a)) == 3*tot[2])
    confirm(name, tot[1]-dot(eg, eg) <= 20*tr(mat(d, d, a)) and dot(eg, eg) > 0)
    confirm(name, tot[4] == -s*tot[0]-s**3*tot[3] and tot[3] != 0)
    confirm(name, tot[5] == 0 and tot[6] == 2*tr(a) and tot[7] == 4*tr(a))
    confirm(name, tot[8] <= 40*tr(mat(a, a)) and tot[9] == 2*tot[6])
    wick = sum(8*d[i][l]*t[l][j][k]*tr(mat(t[i], t[j], t[k]))
               for i,l,j,k in product(range(2), repeat=4))
    confirm(name, tot[3] == wick)
    print("DF44 梯度配对及三次试点", tot[0], tot[3])



def prox():
    # λ=8, b=64 log 2. 先固定极小点再由一阶式产生输入，全程有理数。
    name = "DA40–45 凸极小化"
    ell = [[1, 1], [2, -1], [0, 1], [1, -2]]
    reference = [[Q(i, 3), Q(j, 3)] for i, j in product(range(-1, 2), repeat=2)]
    # 2 artanh(1/3)=log 2，首项和以几何级数为上端。
    log_lo, log_hi = Q(2, 3), Q(3, 4)
    confirm(name, log_hi == log_lo / (1 - Q(1, 9)))
    for i, j in product(range(-4, 5), repeat=2):
        v = [i, j]
        c = mv(ell, v)
        if max(map(abs, c)) > 6:
            continue
        exp = [Q(2)**(x*x-16) for x in c]
        phi_p = [2*x*y for x, y in zip(c, exp)]
        r = mv(tp(ell), phi_p)
        y0 = vadd(v, r)
        a0 = dot(c, phi_p)
        confirm(name, a0 == dot(v, r) >= 0)
        confirm(name, max(dot(r, r), dot(v, v)) <= dot(y0, y0))
        # λ/4=2，整数样本中小坐标至多为一。
        small = Q(len(c), 2**14)
        confirm(name, sum(map(abs, phi_p)) <= a0/2 + small)
        hess = []
        for log2 in (log_lo, log_hi):
            deriv = [2*(1+2*x*x*log2)*w for x, w in zip(c, exp)]
            h = mat(tp(ell), [[a*z for z in row] for a, row in zip(deriv, ell)])
            rprime = diff(eye(2), inverse(plus(eye(2), h)))
            confirm(name, 0 <= tr(rprime) <= min(2, tr(h)))
            confirm(name, mat(plus(eye(2), h), rprime) == h)
            confirm(name, tr(h) <= 5*((16+128*log2)*a0/64 + 3*small))
            hess.append(rprime)
        delta = diff(hess[1], hess[0])
        confirm(name, min(delta[0][0], delta[1][1]) >= 0
                and delta[0][0]*delta[1][1] >= delta[0][1]**2)
        # r' 的夹逼用正逆的反序性，不假定各 Hessian 对易。
        for z in reference:
            confirm(name, max(map(abs, mv(ell, z))) <= 1)
            confirm(name, abs(dot(r, z)) <= a0/2 + small)
            e = vadd(y0, z, -1)
            confirm(name, dot(r, r) + a0 <= dot(e, e)+2*small)


def powers():
    name = "DA4–6, 27–33, 45–49 尺度"
    # 每个变量记在 s 中的实际幂；error, target 用负幂的绝对值。
    half, cap = Q(1, 2), Q(6, 25)
    knots = {Q(i, 120) for i in range(241)} | {
        Q(1, 5), Q(23, 100), Q(3, 8), Q(1, 3), Q(5), Q(20)}
    knots |= {x+d for x in knots for d in [Q(-1, 10001), Q(1, 10001)] if x+d >= 0}
    for a in sorted(knots):
        for kind in ("zero", "lip", "smooth"):
            lip = kind == "lip"
            u = min(half, (half+2*a)/3 if lip else (1+a)/3)
            t0 = min(cap, (half+2*a)/4 if lip else (1+a)/5 if kind == "smooth" else cap)
            target = min(2, 1+2*a, half+3*a if lip else 2)
            confirm(name, u-t0 >= Q(1, 24))
            confirm(name, 4*t0 <= Q(24, 25))
            if lip:
                confirm(name, 4*t0 <= half + 2*a)
            elif kind == "smooth":
                confirm(name, 5*t0 <= 1+a)
            for t in {t0, min(u, max(t0, a)), u}:
                j = max(0, t-a)
                v = 3*t+min(t, a)
                m = 2*min(t, a)
                error = min(2-3*j, 1+m, half+3*a if lip else 2)
                confirm(name, -1+2*t+j <= 0 and t <= half)
                confirm(name, v <= error)
                confirm(name, v+max(2*t, 0) <= 3)
                confirm(name, -3+2*j+2*t <= -2+3*j)
                confirm(name, -1-m <= -error)
                if t == u:
                    confirm(name, v == target == error)
                    confirm(name, 2*u-target/2 <= j/2)
                    d1 = max(u-target/2, -half+3*j/2)
                    confirm(name, -1+2*d1 <= -target)
                    confirm(name, u+d1 <= j)
                    confirm(name, -1+u-target/2+d1 <= -target)
                    confirm(name, -3*half + max(j/2+d1, j+u-target/2, -half+2*j)
                            <= -target)
                    confirm(name, -2+2*j <= -target)
            if a <= half:
                confirm(name, 4*a-target <= 0 and (4*a==target) == (a==half))
    # b1 的正幂，η=1 是空间根块，η<1 是路径。
    for j in range(1, 101):
        eta = Q(j, 100)
        root = eta / 40000
        u_r = Q(2, 3) - eta/4
        confirm(name, u_r > 3*root and 30*root < eta)
        confirm(name, 3*u_r-2+2*eta == 5*eta/4)
        confirm(name, 10*root == eta/4000)
    # 唯一带负号的项用压力错误和斜率长度分别计算。
    confirm(name, -Q(3, 2)-2+1 == -Q(5, 2))
    confirm(name, 1-Q(3, 2)-2 == -Q(5, 2))
    confirm(name, -2+Q(3, 2) == -Q(1, 2))


def coverage():
    name = "DA53–55 稀疏与偏移镜像铺"
    for d in (32, 64, 128, 256):
        for n in (13*d+1, 21*d-3, 32*d-1, 32*d, 32*d+1, 77*d+11):
            cells = (4*n+d-1)//d
            starts = [j*n//cells for j in range(cells)]
            gaps = [b-a for a, b in zip(starts, starts[1:]+[n])]
            confirm(name, min(gaps)*5 >= d and max(gaps)*3 <= d)
            confirm(name, max(sum(min(abs(b-a), n-abs(b-a)) < 4*d for b in starts)
                              for a in starts) <= 41)
            k = 1 << ((n//(2*d)).bit_length()-1)
            for small in (1, d//4, d//2, d):
                for offset in {0, (d-small)//2, d-small}:
                    left = [j*d+(offset if j%2 == 0 else d-offset-small)
                            for j in range(k)]
                    keep = left[::4]
                    confirm(name, 4*len(keep) == k)
                    ends = keep[1:] + [keep[0]+n]
                    confirm(name, all(v-u >= 4*small for u, v in zip(keep, ends)))
                    kp = 1 << ((n//(2*small)).bit_length()-1)
                    confirm(name, n < 4*kp*small <= 2*n)
    # 右端时间缝翻号，比较核沿奇空间的缩小。x 是 exp(-2s A) 的有理样本。
    for m in range(1, 32):
        x = Q(1, m)
        for y in (x, 1, 1/x, (1+x)/2):
            confirm(name, abs(1-y) <= (1-x)*(1+y)/(1+x))


def chain():
    name = "DA65 二态链"
    for n in (32, 64, 128, 256):
        # e^h = 1+1/N，与正文在幂首项一致。D P 和 P D 的迹相等。
        p = [[1, Q(1, n*n)], [Q(1, n*n), 1]]
        for base in (1, 1+Q(1, n), 1/(1+Q(1, n))):
            t = mat(p, [[1, 0], [0, base]])
            occ = []
            for length in (n, 2*n):
                power = mpow(t, length)
                z = tr(power)
                extra = z-1-base**length
                confirm(name, 0 <= extra <= Q(20, n*n))
                occ.append(power[1][1]/z)
                confirm(name, base**length / (z*z) >= Q(1, 12))
            scaled = Q(3, 2)*(occ[0]-occ[1])
            if base == 1:
                confirm(name, scaled == 0)
            elif base > 1:
                confirm(name, -Q(1, 4) <= scaled <= -Q(1, 5))
            else:
                confirm(name, Q(1, 5) <= scaled <= Q(1, 4))
    # λ=1+δ 归一，实幂导数符号由熵给出。这里检查两个整数之间的值单调。
    for n in (2, 3, 4, 7, 16, 31):
        for x in (Q(1, 2), Q(2, 3), Q(13, 17), Q(1023, 1024)):
            confirm(name, (1+x**(n+1))**n < (1+x**n)**(n+1))


def twisted_trace():
    name = "DA66–68,74 扭缝奇偶迹"
    a = [[7, 1], [1, 5]]
    b = [[1, 1], [1, 2]]
    t = block([[a, b], [b, a]], 2)
    g = eye(4)[2:] + eye(4)[:2]
    sign = [[1, 0], [0, -1]]
    k = [[2, 1], [0, 1]]
    l = [[1, 0], [0, 1]]
    e = block([[k, l], [l, k]], 2)
    deriv = block([[sign, l], [l, sign]], 2)
    confirm(name, mat(g, g) == eye(4)
            and mat(g, t) == mat(t, g) and mat(g, e) == mat(e, g))
    confirm(name, tp(e) != e)
    for n in range(8, 50):
        ts = mpow(t, n)
        ds = times(n, mat(deriv, mpow(t, n-1)))
        z, zt = tr(ts), tr(mat(g, ts))
        dz, dzt = tr(ds), tr(mat(g, ds))
        ze, zo = tr(mpow(plus(a, b), n)), tr(mpow(diff(a, b), n))
        confirm(name, 0 < zt < z and z+zt == 2*ze and z-zt == 2*zo)
        r = Q(zt, z)
        delta = Q(dzt, zt)-Q(dz, z)
        lhs = Q(dz+dzt, z+zt)-Q(dz-dzt, z-zt)
        confirm(name, lhs == 2*r*delta/(1-r**2))
        for d in (1, 2):
            nk = 1 << ((n//(2*d)).bit_length()-1)
            mir = tr(mat(mpow(mat(tp(e), e), nk//2), mpow(t, n-nk*d)))
            for m in range(1, min(4, n//(4*d))+1):
                left = tr(mat(g, mpow(mat(e, mpow(t, 3*d)), m), mpow(t, n-m*4*d)))
                confirm(name, left**nk <= mir**m * z**(nk-m))


def crossing():
    name = "DA55,66 反周期轮廓"
    widths = (4, 3, 3)
    points = list(product(*(range(n) for n in widths)))
    edges = [(x, d) for x in points for d in range(3)]

    def step(x, d):
        y = list(x)
        y[d] = (y[d]+1) % widths[d]
        return tuple(y)

    faces = []
    for x in points:
        for i, j in ((0, 1), (0, 2), (1, 2)):
            faces.append({(x, i), (step(x, i), j), (step(x, j), i), (x, j)})
    lines = [{((a, y, z), 0) for a in range(widths[0])}
             for y, z in product(range(widths[1]), range(widths[2]))]
    # 逐列允许界面有两个位置的所有 2^9 种组合；再加有气泡的确定性样本。
    labels = [{(a, y, z): int(a >= 1+((state >> (3*y+z)) & 1)) for a,y,z in points}
              for state in range(1 << 9)]
    labels += [{x: int(((i*i*13+u*(i+5)+u*u*(i+1)**2) % 67) % 5 < 2)
                for i, x in enumerate(points)} for u in range(67)]
    labels.append({x: 1 for x in points})
    for idx, spins in enumerate(labels):
        for twist in ((1, 0) if idx % 4 == 0 else (1,)):
            boundary = {(x, d) for x, d in edges if
                        spins[x] ^ spins[step(x, d)] ^
                        (twist and d == 0 and x[0] == widths[0]-1)}
            neighbors = {edge: set() for edge in boundary}
            good = True
            for face in faces:
                cut = face & boundary
                good = good and len(cut) % 2 == 0
                for edge in cut:
                    neighbors[edge].update(cut)
            confirm(name, good)
            odd = []
            while boundary:
                stack = [boundary.pop()]
                comp = set(stack)
                while stack:
                    edge = stack.pop()
                    new = boundary & neighbors[edge]
                    comp.update(new)
                    stack.extend(new)
                    boundary.difference_update(new)
                parities = [len(comp & line) % 2 for line in lines]
                confirm(name, min(parities) == max(parities))
                if parities[0]:
                    odd.append(comp)
                    confirm(name, len(comp) >= widths[1]*widths[2])
            confirm(name, len(odd) % 2 == twist)


def plaquette_flip():
    # 二维 3×2 离散中心群，按起点区分二格边。穷举 2^12 份原场。
    name = "DA66,75 单面翻号及平移"
    lengths = (3, 2)
    cells = list(product(*[range(i) for i in lengths]))
    q = Q(1, 7)  # exp(-2s)
    m = len(cells)
    weight = [Q(0) for _ in range(m+1)]
    fail = [[Q(0)]*m for _ in range(m+1)]
    energy = [[Q(0)]*m for _ in range(m+1)]
    counts0 = {}
    for bits in product((0, 1), repeat=2*m):
        link = lambda x,y,d: bits[2*((x%3)*2+(y%2))+d]
        action = [link(x, y, 0) ^ link(x+1, y, 1) ^
                  link(x, y+1, 0) ^ link(x, y, 1) for x, y in cells]
        counts0[tuple(action)] = 1+counts0.get(tuple(action), 0)
    confirm(name, len(counts0) == 2**(m-1)
            and set(counts0.values()) == {2**(m+1)})
    for action, count in counts0.items():
        for marker in range(m+1):
            actual = [a ^ int(i == marker) for i, a in enumerate(action)]
            w = q**sum(actual)*count
            weight[marker] += w
            for i, flag in enumerate(actual):
                fail[marker][i] += w*flag
                energy[marker][i] += w*flag*sum(actual)
    for marker in range(m):
        confirm(name, weight[marker] == weight[0])
        confirm(name, set(fail[marker]) == {fail[0][0]})
        confirm(name, set(energy[marker]) == {energy[0][0]})
        confirm(name, q <= weight[marker]/weight[-1] <= 1)
    confirm(name, weight[0]/weight[-1]
            == ((1+q)**m-(1-q)**m)/((1+q)**m+(1-q)**m))


def strong_field():
    name = "DA69–73,78 中心响应"
    for n in (3, 4, 5, 6):
        # 离散中心对称测度，极限中心饱和值 ±1，另有中间值 0。
        q = Q(1, n**2+1)
        configurations = {}
        for spin in product((-1, 0, 1), repeat=n):
            cost = sum((x != y)+(x == 0) for x, y in zip(spin, spin[1:]+spin[:1]))
            configurations[spin] = q**cost
        z = sum(configurations.values())
        bad = {}
        for spin, w in configurations.items():
            pattern = tuple(i for i,x in enumerate(spin) if x < 1)
            bad[pattern] = bad.get(pattern, Q(0)) + w
        for marks in bad:
            confirm(name, bad[marks] <= (3/q**3)**len(marks)*bad[()])
        eps = sum(w*(n-abs(sum(spin))) for spin,w in configurations.items())/(n*z)
        confirm(name, 0 < eps < 1 and 2*bad[()] <= z)
        for u in (Q(1), Q(21, 20), Q(3, 2), Q(2), Q(7)):
            # z_field=n log u. 以下所有 hyperbolic 表达式以 u 的整数幂计算。
            num, den = Q(0), Q(0)
            for spin,w in configurations.items():
                h = sum(spin)
                num += Q(h, n)*w*u**h
                den += w*u**h
            cosh = (u**n+u**(-n))/2
            tanh = (u**n-u**(-n))/(2*cosh)
            confirm(name, 2*bad[()]*cosh <= den <= z*cosh)
            confirm(name, 0 <= tanh-num/den <= 2*eps)
            confirm(name, 1-den/(z*cosh) <= n*(u-1)*eps)
        confirm(name, sum((Q(sum(spin), n)**2)*w for spin,w in configurations.items())
                >= (1-2*eps)*z)



def multiscale():
    # 每个点到立方均值的线性望远镜，与非负权对照。每个维度按整数求和。
    name = "DA79–84 分层平均与面权"
    for d in (2, 4, 8, 16, 32):
        vertices = list(product(range(d), repeat=3))
        edges = []
        for x in vertices:
            for axis in range(3):
                if x[axis]+1 < d:
                    y = tuple(a+int(i == axis) for i,a in enumerate(x))
                    edges.append((x,y))
        for idx in (0, 1, 2, 3):
            phi = {x: (13*x[0]+7*x[1]+5*x[0]*x[2]+x[2]**2+3*idx) % 17
                   if idx < 3 else int(x[0] < d//2) for x in vertices}
            point = (0, 0, 0) if idx == 0 else tuple((3*idx*j+1)%d for j in range(3))
            n = len(vertices)
            a0 = Q(sum(phi.values()), n)
            var = sum(v*v for v in phi.values())-n*a0*a0
            gradsq = sum((phi[x]-phi[y])**2 for x,y in edges)
            confirm(name, var <= d*d*gradsq)
            if idx == 3:
                confirm(name, var == Q(d**3,4) and gradsq == d*d)
            halfmean = phi[point]
            bound = Q(0)
            weights = {}
            l = 2
            while l <= d:
                lo = [j//l*l for j in point]
                inside = {x for x in vertices if all(c <= y < c+l for c,y in zip(lo, x))}
                inner = [(x,y) for x,y in edges if x in inside and y in inside]
                wholemean = Q(sum(phi[x] for x in inside), l**3)
                unit = Q(8, l**2)
                charge = unit * sum(abs(phi[x]-phi[y]) for x,y in inner)
                confirm(name, abs(halfmean-wholemean) <= charge)
                for e in inner:
                    weights[e] = weights.get(e, 0)+unit
                bound += charge
                l *= 2
                halfmean = wholemean
            confirm(name, halfmean == a0 and abs(phi[point]-a0) <= bound)
            confirm(name, sum(weights.values()) <= 48*d)
            # 所有权都是 8/d² 的整数倍。
            w0 = Q(8, d*d)
            sqsum = sum(int(v/w0)**2 for v in weights.values())*w0*w0
            confirm(name, sqsum <= 1200)
    for num in range(26):
        a = Q(num, 100)
        exponent_d = Q(1, 2)-a
        p1 = 3*(exponent_d-a)
        p2 = 1-a
        # 每根混合块的梯度费用、熵损耗、所需中间角费用。
        confirm(name, 1+exponent_d-a == a+3*exponent_d >= p1)
        confirm(name, p1-2*exponent_d == Q(1, 2)-4*a)
        confirm(name, min(p1,p2) >= 0 and (p1>=p2) == (a<=Q(1, 10)))
    # 逐对列出坐标路，核对父子路径次数上端 d^4。
    for d in (2,4,6):
        points = list(product(range(d), repeat=3))
        small = list(product(range(d//2), repeat=3))
        traffic = {}
        for x,y in product(small, points):
            start = list(x)
            for axis in range(3):
                step = 1 if start[axis] < y[axis] else -1
                while start[axis] != y[axis]:
                    v = tuple(start)
                    start[axis] += step
                    key = (min(v, tuple(start)), axis)
                    traffic[key] = 1+traffic.get(key, 0)
        confirm(name, max(traffic.values()) <= d**4)



def ramp():
    name = "DA85–90 扭缝逐面换元"
    one = [1, 0, 0, 0]
    minus = [-1, 0, 0, 0]
    axes = [one, minus]
    for i,j in ((3,4), (5,12), (8,15)):
        d = {3:5, 5:13, 8:17}[i]
        axes.extend([[Q(i,d)]+[Q(j,d)*v for v in row] for row in eye(3)])
    def star(v):
        return [v[0]]+[-x for x in v[1:]]
    def dist2(v,w):
        x = vadd(v,w,-1)
        return dot(x,x)
    for v in axes:
        confirm(name, qmul(v, star(v)) == one)
    for j in range(139):
        x, y, v, u = [axes[(j*a+b) % len(axes)] for a,b in ((2,1),(3,2),(5,3),(7,4))]
        for hx, hy, sign in ((minus, one, -1), (axes[(11*j+3)%9+2], axes[(7*j+1)%11], 1)):
            raw1, raw2 = qmul(v,y), qmul(x,u)
            new1 = [sign*q for q in qmul(v,qmul(hy,y))]
            new2 = qmul(qmul(hx,x),u)
            align = qmul(hx,raw1)
            delta2 = dist2(hx,[sign*q for q in qmul(qmul(v,hy),star(v))])
            confirm(name, dist2(new1,align) == delta2)
            confirm(name, dist2(new2,align) == dist2(raw1,raw2))
            confirm(name, dist2(new1,new2) <= 2*dist2(raw1,raw2)+2*delta2)
            if sign < 0:
                confirm(name, delta2 == 0 and dist2(new1,new2) == dist2(raw1,raw2))
    for scale in range(1, 6):
        # 三角帽的一轴差平方比，三轴乘积时另两轴在分子分母中消去。
        hat = [max(scale-abs(j),0) for j in range(-scale,scale+1)]
        norm2 = dot(hat,hat)
        grad2 = sum((a-b)**2 for a,b in zip(hat,hat[1:]))
        confirm(name, scale*scale*grad2 <= 3*norm2)
    for alpha in (Q(1, 4), Q(1, 3), Q(5, 12), Q(1, 2)):
        confirm(name, 1+alpha+max(-1, -2*alpha) == 1-alpha)
    # φ 单面轴规可取 l=s^(1/4)，d_l²=l²/s。
    confirm(name, 1+Q(1, 4)+max(-1, -Q(1,2), 2*Q(1,4)-1) == Q(3,4))



if __name__ == "__main__":
    for group in (reflection, gauge_trace, schur, wilson_jet, gaussian,
                  prox, powers, coverage, chain, twisted_trace, crossing,
                  plaquette_flip, strong_field, multiscale, ramp):
        group()
    for label, count in counts.items():
        print(label, count)
    print("合计通过", sum(counts.values()))

