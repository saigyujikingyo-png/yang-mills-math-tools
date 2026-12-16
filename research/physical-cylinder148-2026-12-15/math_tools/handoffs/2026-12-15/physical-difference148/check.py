"""第 148 轮 DF 的确定性有限复算，Python 3.9+，无外部输入和文件写入。"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod


checks = 0


def check(condition, message=""):
    global checks
    if not condition:
        raise AssertionError(message)
    checks += 1


def trans(A):
    return list(map(list, zip(*A)))


def add(A, B):
    return [[a+b for a, b in zip(row, other)] for row, other in zip(A, B)]


def scale(a, A):
    return [[a*x for x in row] for row in A]


def sub(A, B):
    return add(A, scale(-1, B))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def times(A, B):
    return [[dot(r, c) for c in trans(B)] for r in A]


def mv(A, v):
    return [dot(r, v) for r in A]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def power(A, n):
    R = identity(len(A))
    while n:
        if n % 2:
            R = times(R, A)
        A = times(A, A)
        n //= 2
    return R


def inv(A):
    n = len(A)
    B = [list(map(F, x+y)) for x, y in zip(A, identity(n))]
    for j in range(n):
        i = next(i for i in range(j, n) if B[i][j])
        B[i], B[j] = B[j], B[i]
        B[j] = [t/B[j][j] for t in B[j]]
        for i in range(n):
            if i != j:
                B[i] = [x-B[i][j]*y for x, y in zip(B[i], B[j])]
    return [row[n:] for row in B]


def vsum(*vectors):
    return [sum(xs) for xs in zip(*vectors)]


def vscale(a, v):
    return [a*x for x in v]


def check_exponents():
    # 小量 ε。u=ε^(-3/4), J=ε^(-j)。每个乘积指数是 j 的仿射式。
    u = -F(3, 4)
    for j in (F(0), F(1, 4)):
        J = -j
        e = 3+2*J
        a = e/2
        for exponent in [3+J, 4, 6+4*u, 4+J, 3+2*J]:
            check(exponent >= e, ("DF22,26", exponent))
        check(2+J+2*u > 0, "DF32 二次吸收")
        check(1+u+J/2 > 0, "DF32 配方")
        for exponent in [2+3*J/2, 3+2*u]:
            check(exponent >= F(3, 2), "DF31 试点")
        for exponent in [4+3*J, 6+2*u+4*J, 6+4*u+J, 3+2*J,
                         4+3*J, 4+u+3*J/2, 6+4*u+J]:
            check(exponent >= e, ("DF32,34 无 D 项及配方", exponent))
        # 对展开后的各个乘积分别检验，不能先在中点合并主幂。
        for v in (a, 1+J/2):
            check(2+3*J/2+v >= e, "DF32 梯度")
            for lv in (u+a, 1+J):
                check(2+u+v+lv >= e, "DF32 三线性")
        for lv in (u+a, 1+J):
            check(2+J+2*lv >= e, "DF32 二次")
            check(2+2*lv >= e, "DF33")
            check(u+lv >= 3*J/2, "DF40 J4")
        for err in (u+a, 1+3*J/2, 2+2*u+J/2, 1+J):
            check(err >= F(1, 2)+J, "DF36")
            check(2+u+a+err >= e, "DF40 QF")
        check(3+3*J/2+J/2 == e, "DF40 J4 配对")
        for err in (1+3*J/2, 2+2*u+J/2):
            check(err >= F(1, 2)+J, "DF42 试点")
        check(F(3, 2)+J+a == e, "DF43")
        check(1+u+e > e, "DF43 Hessian")
        check(4+u+3*J/2 >= e, "DF44")
    for r in [F(1, 4), F(5, 16), F(1, 3), F(37, 100), F(3, 8)]:
        err = F(3, 2)-2*max(0, F(3, 8)-r)
        check(err == min(F(3, 2), F(3, 4)+2*r))
        check((err > 4*r) == (r < F(3, 8)))
    for eta in [F(1, 7), F(1, 100), F(1, 1000)]:
        delta = eta/4
        check((3-eta)/2+delta < F(3, 2), "DF50")
        check((F(5, 2)-eta)/2+delta < F(5, 4), "U2 + DF50")


def check_sources():
    # 以 s 的正幂为记号。η 取闭包端点，c1 取最坏的 10η。
    # 短档和长档分别把幂次检到 R=s^r 的两端，u=s^(r+η)。
    for eta in [F(0), F(1, 10000)]:
        for short in [True, False]:
            endpoints = [F(0), F(6, 25)] if short else [F(6, 25), F(3, 8)-10*eta]
            for r in endpoints:
                m = F(0) if short else max(F(-1, 2), -2*r)
                u = r+eta
                e_terms = [-4*r-3*eta, -1+m+2*eta, -F(1, 2)-3*r, -4*r-10*eta]
                for val in e_terms:
                    check(4*r+val <= -3*eta, "DF59 放大到热尺度")
                    check(2*u+val <= -eta, "DF59 耦合代价")
                e = max(e_terms)
                check(e >= -F(3, 2)+2*eta)
                check(u <= F(3, 8))
                check(-1+2*u+eta < 0)
                if short:
                    check(-1+4*r+3*eta < 0)
                    check(-F(1, 2)+2*r+4*eta < 0)
                else:
                    check(-F(3, 2)+4*r+3*eta <= -37*eta)
                    check(-1+2*r+3*eta < 0)
                    check(-F(1, 2)+r+3*eta < 0)
                check(-1+m+2*eta <= e)
                check(-1+eta-4*u-2*m <= e, "DF61 低秩费用")
                check(-1+u+e/2+max(u+e/2, -F(1, 4)+eta) <= e, "DF40 源与曲率")
                check(-F(3, 2)+eta/2+max(3*eta/2, 2*u+e/2) <= e, "DF40 源与 J4")


def check_uniform_shorter():
    # 所有指数为 s 的幂。两条 u 公式以及 m 的交点均为 r=1/4。
    # 在分段端点检查，等幂处 b 的余量另见正文。
    eps = -F(1, 2)
    for r in (F(0), F(1, 4), F(3, 8)):
        u = min((1+r)/3, -eps-r/3)
        J = u-r
        m = max(eps, -2*r)
        e = 2*eps+m
        check(-r-3*u == e, "DF64")
        check(u <= F(5, 12) and J >= 0)
        check(2*eps+2*u+J <= 0, "DF65 二次吸收")
        check(2*eps+3*J <= m, "DF65 六次配对")
        check(J-u <= m/2)
        check(2*u+e/2 <= J/2)
        check(4*eps+J <= e, "DF22 行费")
        check(e+J+2*u <= m, "DF66,67 秩费")
        check(2*eps-m <= m, "DF67 二次型")
        check(eps+2*J-u <= m, "DF67 压缩")
        check(3*eps+u+2*J <= 2*eps+3*J/2, "DF69 试点")
        check(eps+J <= u+e/2)
        for term in (u+e/2, eps+3*J/2, 2*eps+u+2*J):
            check(term <= m/2, "DF69 和 DF42")
        for term in (2*eps+3*J/2+e/2, 2*eps+J+2*u+e, 4*eps+3*J,
                     4*eps+2*J, 2*eps+u+e/2+m/2, 3*eps+J/2+u+e/2,
                     3*eps+J+u+e/2, eps+u+e):
            check(term <= e, ("DF70 和末端", r, term))
        check(eps+u+3*J/2 <= J, "DF40")
        check(eps+m/2+e/2 == e, "DF43")
        check(-2*e == min(2+4*r, 3), "DF63")


def check_reflections():
    T = [[5, 2], [2, 4]]
    A = [[2, 2], [2, 0]]
    for n in range(4, 30):
        for width in range(1, n//2+1):
            t = n//2
            # 让已有事件贴近点片反射面，奇周期多出的一步在对面的空白端。
            K = times(power(A, width), power(T, t-width))
            P = power(T, n % 2)
            empty = power(T, t)
            left = trace(times(times(K, P), trans(empty)))
            right = trace(times(times(K, P), trans(K)))
            Z = trace(power(T, n))
            check(left**2 <= Z*right, "DF6 前奇偶反射")
            check(right == trace(times(power(A, 2*width), power(T, n-2*width))))
            m = 2*(n//(2*width))
            short = width*m
            check(n <= 2*short <= 2*n)
            projected = trace(times(A, power(T, n-width)))
            bound = trace(power(A, m))
            # A 表整个宽 width 段的有事件核，由 F40 直接清分母。
            check(projected**(m*n) * Z**short <= bound**n * Z**(m*n))
    for width in range(1, 14):
        for n in range(4*width, 160):
            size = width
            while 4*size < n:
                size *= 2
            check(n <= 4*size <= 2*n, "空间原周期保留比例")


def cross(x, y):
    return [x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2],
            x[0]*y[1]-x[1]*y[0]]


def qprod(x, y):
    return [x[0]*y[0]-dot(x[1:], y[1:])] + vsum(
        vscale(x[0], y[1:]), vscale(y[0], x[1:]), cross(x[1:], y[1:]))


def qconj(x):
    return [x[0]] + vscale(-1, x[1:])


def unitq(a):
    m = dot(a, a)
    return [(1-m)/(1+m)] + vscale(F(2)/(1+m), a)


def check_smoothing():
    one = [1, 0, 0, 0]
    directions = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 1]]
    for u in [8, 32, 128, 512]:
        h = F(1, u**2)
        gauges = [unitq(vscale(h, v)) for v in directions]
        edges = [qprod(qconj(a), b) for a, b in zip(gauges, gauges[1:]+gauges[:1])]
        raw = one
        for edge in edges:
            raw = qprod(raw, edge)
        check(raw == one, "平坦运输")
        for weights in [[F(1, 3)]*4, [F(1, 3)+F(i, 8*u) for i in [0, 1, 3, 1]]]:
            loop = one
            n2 = 1
            for edge, t in zip(edges, weights):
                mix = vsum(vscale(1-t, one), vscale(t, edge))
                n2 *= dot(mix, mix)
                loop = qprod(loop, mix)
            check(dot(loop, loop) == n2)
            # 混合后逐边归一。用实部平方严格核验弦距，免开根。
            expected = h**2 if len(set(weights)) == 1 else h**2+h/u
            check(loop[0] > 0 and loop[0]**2 >= n2*(1-(100*expected)**2/2)**2)
            if len(set(weights)) != 1:
                check(dot(loop[1:], loop[1:]) > n2*(h/(20*u))**2)


def check_orbit_derivative():
    # 三根边，两个点。原场在图中心，Ad(U) 均为真正三维旋转。
    rotations = [identity(3), [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
                 [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]]
    p = scale(F(3, 5), identity(3)) + scale(F(4, 5), identity(3))
    D = [a+vscale(-1, b) for R in rotations for a, b in zip(identity(3), R)]
    Ht = trans(times(D, p))
    N = times(Ht, times(D, p))
    lift = times(times(p, inv(N)), Ht)
    small = sub(identity(6), times(lift, D))
    check(times(small, small) == small and trace(small) == 3)
    vel = [F(3), 2, -1, 0, 7, 5, -3, 5, 1]
    zlow = [0, 0, 0, 4, -2, -6]
    z = vsum(vscale(-1, mv(lift, vel)), mv(small, zlow))
    a_dot = vsum(vel, mv(D, z))
    check(mv(Ht, a_dot) == [0]*3)
    # a=0 时 B'(r) ξ = -[r, ξ_x + Ad(U) ξ_y]/2，李括号为 2 倍叉积。
    def dB(r, xi):
        return [v for i, R in enumerate(rotations)
                for v in cross(vsum(xi[:3], mv(R, xi[3:])), r[3*i:3*i+3])]
    dN = times(Ht, trans([dB(a_dot, pi) for pi in trans(p)]))
    columns = []
    brackets = []
    for i, xi in enumerate(identity(6)):
        r = mv(D, xi)
        dv = [v for k in range(0, 9, 3)
              for v in cross(vsum(vscale(2, xi[:3]), vscale(-1, r[k:k+3])), vel[k:k+3])]
        # 允许低向量随点规变化。高向量由 H* (v_a+Bz)=0 隐微分。
        extra = [0, 0, 0, i+1, 2*i-3, 1-i]
        dz = vsum(vscale(-1, mv(lift, vsum(dv, dB(r, z)))), mv(small, extra))
        check(mv(Ht, vsum(dv, dB(r, z), mv(D, dz))) == [0]*3)
        ad = vscale(2, cross(z[:3], xi[:3])+cross(z[3:], xi[3:]))
        columns.append(dz)
        brackets.append(vsum(dz, ad))
    K = trans(brackets)
    check(dN == scale(-1, times(Ht, times(D, times(K, p)))), "DF14 括号")
    left = trace(times(inv(N), dN))+trace(trans(columns))
    check(left == trace(times(small, K)), "DF14 投影迹")
    check(trace(times(inv(N), dN)) == F(-71624, 13659))
    check(trace(trans(columns)) == F(6935, 4553))
    check(left == F(-50819, 13659))


def check_covariances():
    A = [[3, 0, 1], [0, 5, -1], [2, 1, 2], [0, 0, 1]]
    K2 = add(times(trans(A), A), [[0, 0, 0], [0, 0, 0], [0, 0, F(1, 7)]])
    C = inv(K2)
    high = inv([r[:2] for r in K2[:2]])
    high = [r+[0] for r in high]+[[0]*3]
    low = sub(C, high)
    check(low[2][2] > 0)
    for i, j in product(range(3), repeat=2):
        check(low[i][j]*low[2][2] == low[i][2]*low[2][j], "DF21 秩一低块")
    # 压缩逆比逆的压缩小，单向低维补可独立估计。
    check(times(times(K2, C), K2) == K2)
    for u in [2, 4, 12, 64, 256]:
        L = [[u, 0], [0, 1]]
        W = [[0, 1], [1, 0]]
        LW = times(L, W)
        trace_norm = 2*u
        check(times(LW, L) == scale(u, W))
        check(trace(times(LW, trans(LW))) == u*u+1 > trace_norm)
        check(times(W, W) == identity(2))


def check_gaussian():
    # 每坐标独立，支持为 0, ±1, ±2, ±3。精确复现所有 0 到 7 阶标准正态矩。
    measure = {0: F(7, 18)}
    for k, mass in enumerate([F(1, 4), F(1, 20), F(1, 180)], start=1):
        measure[k] = measure[-k] = mass
    for n, moment in enumerate([1, 0, 1, 0, 3, 0, 15, 0]):
        check(sum(p*x**n for x, p in measure.items()) == moment)
    I = range(3)
    def sym(i, j, k):
        a, b, c = sorted([i, j, k])
        return F((-1)**(i+j+k) * (2+3*a-2*b+c), 17)
    tensor = [[[sym(i, j, k) for k in I] for j in I] for i in I]
    A = [[trace(times(tensor[i], tensor[j])) for j in I] for i in I]
    W = scale(F(1, 13), [[4, 2, -1], [2, -2, 3], [-1, 3, 5]])
    check(times(A, W) != times(W, A))
    def t(v, w):
        return [dot(v, mv(mat, w)) for mat in tensor]
    def Bp(v):
        return scale(2, [mv(mat, v) for mat in tensor])
    def B(v):
        return vsum(t(v, v), [-trace(mat) for mat in tensor])
    def contraction(v):
        return dot(v, mv(W, B(v)))
    variance = [[F(0)]*3 for _ in I]
    wick = [[[F(0)]*3 for _ in I] for _ in range(2)]
    grad_mean = [F(0)]*3
    z2 = bp2 = grad_second = R1 = R3 = gauss_pair = gauss_shift = F(0)
    eps = F(1, 11)
    for point in product(measure, repeat=3):
        g = list(point)
        mass = prod(measure[x] for x in g)
        z = B(g)
        Wg = mv(W, g)
        Wz = mv(W, z)
        grad = vsum(Wz, mv(Bp(g), Wg))
        grad_mean = vsum(grad_mean, vscale(mass, grad))
        grad_second += mass*dot(grad, grad)
        shifted = vsum(g, vscale(-eps, z))
        gauss_pair += mass*dot(z, Wz)
        gauss_shift += mass*contraction(shifted)
        R1 += mass*dot(grad, z)
        R3 += mass*dot(Wz, t(z, z))
        check(mv(Bp(Wz), z) == mv(Bp(z), Wz), "DF68 插入的对称性")
        z2 += mass*dot(z, z)
        bp2 += mass*trace(power(Bp(g), 2))
        mixed = [mv(Bp(g), Wz), mv(Bp(Wg), z)]
        for i, j in product(I, repeat=2):
            variance[i][j] += mass*z[i]*z[j]
            for a in (0, 1):
                wick[a][i][j] += mass*mixed[a][i]*g[j]
        check(B(shifted) == vsum(z, vscale(-eps, mv(Bp(g), z)),
                                    vscale(eps**2, t(z, z))), "DF31")
        check(contraction(shifted) == contraction(g)-eps*dot(grad, z)
              +eps**2*(dot(g, mv(W, t(z, z)))+dot(Wz, mv(Bp(g), z)))
              -eps**3*dot(Wz, t(z, z)), "DF44 Taylor")
    check(variance == scale(2, A))
    check(bp2 == 2*z2)
    estimate = [[F(0)]*3 for _ in I]
    for mat in tensor:
        estimate = add(estimate, scale(4, times(mat, times(W, mat))))
    check(wick[0] == estimate and wick[1] == estimate, "DF28 线性收缩")
    check(grad_second-dot(grad_mean, grad_mean) <= 20*trace(times(power(W, 2), A)))
    check(dot(grad_mean, grad_mean) > 0, "DF42 未扣均值")
    check(gauss_pair == 2*trace(times(W, A)))
    check(R1 == 3*gauss_pair and R3 != 0)
    check(R1 == F(-1242, 3757) and R3 == F(-627824, 1085773))
    left2 = right2 = pairing = F(0)
    for j, k, a, b in product(I, repeat=4):
        left = sum(W[i][l]*tensor[l][j][k]*tensor[i][a][b]
                   for i, l in product(I, repeat=2))
        right = sum(tensor[j][b][c]*tensor[k][c][a] for c in I)
        left2 += left**2
        right2 += right**2
        pairing += left*right
    check(8*pairing == R3, "DF68 六次配对")
    check(left2 == trace(power(times(A, W), 2)))
    check(right2 == trace(power(A, 2)))
    check(gauss_shift == -eps*R1-eps**3*R3, "DF44 系数")
    scalar = sum(p*(x-eps*(x**2-1))**3 for x, p in measure.items())
    check(scalar == -6*eps-8*eps**3)
    return R1, R3


def check_pressure_example():
    # 每层两个权各为 1 的胞。真实场取 log(r_t^2), log(s_t^2)，
    # 平均场因子 r_t s_t。用 P diag(1,f) 与对称核的迹循环等价。
    rho = F(1, 9)
    P = [[1, rho], [rho, 1]]
    def step(f):
        return times(P, [[1, 0], [0, f]])
    for n in [2, 3, 4, 5, 6, 7]:
        for seed in range(1, 8):
            factors = [(F(1+(i+seed) % 3, 2), F(1+(2*i+seed) % 5, 3))
                       for i in range(n)]
            mixed = identity(2)
            uniform_bound = F(1)
            for r, s in factors:
                mixed = times(mixed, step(r*s))
                uniform_bound *= trace(power(step(r*r), n))*trace(power(step(s*s), n))
            exact = F(0)
            for bits in product(range(2), repeat=n):
                exact += prod(P[bits[i-1]][bits[i]]*(factors[i][0]*factors[i][1])**bits[i]
                              for i in range(n))
            check(exact == trace(mixed))
            check(exact**(2*n) <= uniform_bound, "DF54 非均匀格胞")
    # 在有限圆上求平均斜率。每步场相同，独立枚举复核导数。
    n, f = 9, F(13, 12)
    D = times(P, [[0, 0], [0, f]])
    derivative = n*trace(times(D, power(step(f), n-1)))
    direct = sum(sum(bits)*f**sum(bits)*prod(P[bits[i-1]][bits[i]] for i in range(n))
                 for bits in product([0, 1], repeat=n))
    check(derivative == direct)
    # DF52 的共同部分耦合，在两个离散条件行上作精确检查。
    mu, nu = [F(1, 3), F(2, 9), F(4, 9)], [F(1, 6), F(1, 3), F(1, 2)]
    common = list(map(min, mu, nu))
    residual = 1-sum(common)
    joint = [[int(i == j)*common[i]+(mu[i]-common[i])*(nu[j]-common[j])/residual
              for j in range(3)] for i in range(3)]
    check(list(map(sum, joint)) == mu and list(map(sum, trans(joint))) == nu)
    check(trace(joint) == 1-sum(abs(a-b) for a, b in zip(mu, nu))/2)


def check_crossing():
    with localcontext() as ctx:
        ctx.prec = 100
        one = Decimal(1)
        limit = Decimal("1.5")/(1+one.exp())
        finite_limit = limit-Decimal("1.5")/(1+Decimal(2).exp())
        previous = one
        for k in [4, 6, 8, 12, 20, 32, 64]:
            N = Decimal(2)**k
            h = one/N
            rho = N**(-2)
            f = h.exp()
            gap = ((f-1)**2+4*rho**2*f).sqrt()
            plus = (1+f+gap)/2
            minus = (1+f-gap)/2
            r = minus/plus
            rN = r**int(N)
            dh = (f-1)/gap
            scaled = Decimal("1.5")*rN*dh/(1+rN)
            check(0 < r < 1 and abs(plus*minus-f*(1-rho*rho)) < Decimal("1e-85"))
            check(abs(r.ln()+h) <= 3*h**3)
            check(abs(dh-1) <= 3*h**2)
            err = abs(scaled-limit)
            check(err < previous and err <= 3*h**2, "DF55")
            finite = scaled-Decimal("1.5")*dh*rN**2/(1+rN**2)
            check(abs(finite-finite_limit) < 5*h**2 and finite > Decimal("0.2"), "DF56")
            previous = err
        for n in (4, 6, 8, 16, 24, 32):
            p = F(1, n*n)
            for m in [n, 2*n]:
                off = (1+p)**m+(1-p)**m-2
                check(0 < off <= F(6, n*n), "DF56 非恒链")
        return str(+scaled)[:22], str(+limit)[:22], str(+finite)[:22]


def check_decorated():
    # DF73–75 的隐链仅按根求值，原 Wilson 项在三种 d 下相同。
    with localcontext() as ctx:
        ctx.prec = 95
        one = Decimal(1)
        for k in (5, 12, 32, 64):
            N = Decimal(2)**k
            rho = N**(-2)
            shifts = []
            for d in (-1, 0, 1):
                field = (d/N).exp()
                gap = ((field-1)**2+4*rho**2*field).sqrt()
                ratio = (1+field-gap)/(1+field+gap)
                vals = []
                for t in (1, 2):
                    q = ratio**(t*int(N))
                    change = -Decimal("1.5")*(field-1)/gap*q/(1+q)
                    asymptotic = -Decimal("1.5")*d/(1+Decimal(t).exp())
                    check(abs(change-asymptotic) < 6/N**2, "DF73")
                    # E(X-X')²/2 只保留两份恒链交叉项。
                    Z = ((1+field+gap)/2)**(t*int(N))*(1+q)
                    check(Decimal(t*d).exp()/Z**2 > Decimal("0.09"), "DF75")
                    vals.append(change)
                shifts.append((vals[0], vals[0]-vals[1]))
            for i in range(3):
                for j in range(i):
                    check(min(abs(x-y) for x, y in zip(shifts[i], shifts[j]))
                          > Decimal("0.20"), "DF74")


def check_windows():
    # DF76 用同一个有限正转移的全和与任意胞权作反测。
    rho = F(1, 8)
    field = F(5, 4)
    for n in range(2, 9):
        states = list(product((0, 1), repeat=n))
        base = [rho**sum(bits[i] != bits[i-1] for i in range(n))*field**sum(bits)
                for bits in states]
        Z = sum(base)
        def variance(weights):
            vals = [dot(w, weights) for w in states]
            return dot(base, [x*x for x in vals])/Z-(dot(base, vals)/Z)**2
        top = variance([1]*n)/n
        for j in range(n):
            # 由极化直接核对每行之和。
            v = [int(i == j) for i in range(n)]
            check(variance(vsum(v, [1]*n))-variance(v)-n*top == 2*top, "DF76 常值")
        for j in range(1, 7):
            v = [((j+1)*k+j) % 7-3 for k in range(n)]
            check(variance(v) <= dot(v, v)*top, "DF76 任意胞权")
    for r in [F(1, 4), F(3, 8), F(1), F(3)]:
        check(max(-F(1, 2), -2*r) == -F(1, 2), "DF77")
        if r < F(3, 8):
            continue
        for width in [-F(1, 4), F(0), F(3, 4), F(1)]:
            slope = max(-F(5, 4), width-2)
            n = r+F(11, 8)+width-max(0, width-F(3, 4))
            check(1-width-F(9, 8)-r+slope+n == 0, "U2 独立版 DF81")
        for width in [-F(1, 2), F(0), F(1, 2), F(1)]:
            slope = max(-F(3, 2), width-2)
            for volume in [r, 2*r]:
                integral = 1-width-F(9, 8)-volume+slope
                n = volume+F(13, 8)+width-max(0, width-F(1, 2))
                check(integral+n == 0, "DF80 与 DF81")
                check(integral <= -volume-F(9, 8), "DF80 最窄窗口")
            check(1-F(3, 2)-width == -F(1, 2)-width, "DF82")


if __name__ == "__main__":
    check_exponents()
    check_sources()
    check_uniform_shorter()
    check_reflections()
    check_smoothing()
    check_orbit_derivative()
    check_covariances()
    linear, cubic = check_gaussian()
    check_pressure_example()
    current, limit, difference = check_crossing()
    check_decorated()
    check_windows()
    print(f"DF28/44  E[grad R(g)·B(g)] = {linear}, E[B(g)·W t(B(g),B(g))] = {cubic}")
    print(f"DF55  N=2^64 gives {current}, limit {limit}")
    print(f"DF56  N=2^64 gives {difference}")
    print(f"{checks} checks passed")

