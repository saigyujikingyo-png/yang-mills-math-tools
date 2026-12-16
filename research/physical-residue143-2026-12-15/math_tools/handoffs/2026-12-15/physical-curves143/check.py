"""第 143 轮的确定性有限复算。标准库，不取文件输入或随机样本。"""

from cmath import exp as cexp
from fractions import Fraction as F
from math import ceil, comb, cos, exp, factorial, floor, gcd, log, log1p, pi, sin, sinh, sqrt


def close(x, y, tol=2e-10):
    if abs(x-y) > tol * (1 + abs(x) + abs(y)):
        raise AssertionError((x, y))


def phase(x):
    return cexp(1j*x)


def prodpoly(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, s in enumerate(a):
        for j, t in enumerate(b):
            c[i+j] += s*t
    return c


def diff(a, j, m):
    return sum((-1)**(m-b)*comb(m, b)*a[j+b] for b in range(m+1))


def bases_and_classes():
    n = n2 = 0
    for p in range(2, 70):
        for b in range(1, p):
            if gcd(b, p) > 1:
                continue
            a = pow(b, -1, p)
            k = (1-a*b)//p
            assert k*p+a*b == 1 and k+a*F(b, p) == F(1, p)
            assert p*F(b, p)-b == 0
            n += 1
    # 有复相位的同一份倒根表，按标记 Fourier 投影读正幂和。
    roots = [(m, (1+m*m)/81*phase(.17*m)) for m in range(-8, 9)]
    for p in range(2, 15):
        for j in range(1, 33):
            sums = [sum(z**j*phase(2*pi*c*m/p) for m, z in roots)
                    for c in range(p)]
            for r in range(p):
                u = sum(phase(-2*pi*r*c/p)*v for c, v in enumerate(sums))/p
                close(u, sum(z**j for m, z in roots if m % p == r))
                n2 += 1
    for v in [1, 5, 11, 51, 101, 500, 5000]:
        width = 8*(v+3)
        for y in (2, 3, 4, 5, 6):
            lower = sin(pi*(y-1)/width)*sinh(pi*(1-(v+1)/width))/sinh(pi)
            assert lower*(1+v) > .08
    for p in range(2, 300):
        for ratio in (F(1), F(33, 32), F(17, 16)):
            rho = F(17, 64)
            assert rho*ratio+(1-rho)/(ratio*p*p) < F(3, 5)
    print("CR2–5、9 换基", n, "余类投影", n2)


def determinant():
    n = n2 = 0
    for j0 in range(1, 7):
        roots = [F(j, j0+1) for j in range(1, 2*j0+2)]
        new = [s*s*(1-s)**2 for s in roots]
        coefs = [1]
        for w in new:
            coefs = prodpoly(coefs, [1, -w])
        platform = 10**43 + j0
        # 任意大整数平台可直接附加，实际扣除值允许非整数。
        h = F(platform)+F(1, 31)
        a = [platform-h+sum(s**j for s in roots) for j in range(4*len(coefs)+2)]
        pk = [0]
        for j in range(1, len(coefs)+1):
            pk.append(diff(a, 2*j, 2*j))
            assert pk[-1] == sum(s**j for s in new)
            d = coefs[j] if j < len(coefs) else 0
            assert -j*d == sum(pk[b]*coefs[j-b] for b in range(1, j+1))
            assert abs(d)*factorial(j) <= pk[1]**j
            n += 1
        # 同一层只对整组差分，余类权可以有符号。
        for m in (2, 4, 6, 8):
            signs = [(-1)**(j//2) for j in range(len(roots))]
            u = [platform-h+sum(b*s**k for b, s in zip(signs, roots))
                 for k in range(49)]
            bases = [diff(u, m, b) for b in range(m)]
            rem = [diff(u, k, m) for k in range(m, len(u)-m)]
            for k, r in enumerate(rem, m):
                assert r == sum(b*s**k*(s-1)**m for b, s in zip(signs, roots))
                assert abs(r) <= max(roots)**(k-m)*sum(f**(m//2) for f in new)
            for k in range(2*m, len(u)):
                first = sum(comb(k-m, b)*s for b, s in enumerate(bases))
                tail = sum(comb(k-1-i, m-1)*rem[i-m] for i in range(m, k-m+1))
                assert first+tail == u[k]
                n2 += 1
    # 检查实底边正则化的线性和二次扣除。
    for u in (.15+.3j, -.44+.2j, .08-.8j):
        svals = [.03, .5, .87, 1., 1., 1., 1.04]
        h = 3.11
        w, a = 1-cexp(-u), u-(1-cexp(-u))*cexp(u)
        left = 1.
        right = cexp(h*u)
        for s in svals:
            left *= (1-w*s)*cexp(u*s-a*s*(s-1))
            right *= (1-w*s)
        right *= cexp(u*(sum(svals)-h)-a*sum(s*(s-1) for s in svals))
        close(left, right)
    print("CR6–8、14 精确 Newton 系数", n, "精确高阶差分", n2)


def gaussian_moment(r, var, j):
    return sum(comb(j, 2*k)*r**(j-2*k)*var**k
               * F(factorial(2*k), (2**k)*factorial(k))
               for k in range(j//2+1))


def slope_filter():
    n = 0
    for b in range(2, 10):
        # r=(s+3)/2。两种斜率在 0、1，首组有两份不同曲率。
        p = [0]*(2*b)
        for k in range(b, 2*b):
            for j in range(2*b-k):
                p[k+j] += comb(2*b-1, k)*comb(2*b-1-k, j)*(-1)**j
        for r in (0, 1):
            for order in range(b):
                assert sum(comb(j, order)*p[j]*r**(j-order)
                           for j in range(order, len(p))) == (r if order == 0 else 0)
        for t in (100, 400, 1600):
            total = F()
            for r, curve in ((0, 2), (0, 3), (1, 5)):
                var = F(curve, 4*t)
                total += sum(s*gaussian_moment(F(r), var, j) for j, s in enumerate(p))
            assert abs(total-1) < 10**(2*b)*F(1, t)**((b+1)//2)
            n += 1
    print("CR16–17 精确 Hermite 选择与高斯矩", n)


def phases_and_transport():
    # 两种分步速度若平均已正确，二阶的热权恢复仍然失败。
    x, a_top, v = 4., 1.5, 2.75
    w = a_top/x
    for departures in ((0., 0.), (-.25, .25), (-.25, .125, .125)):
        speeds = [w+r for r in departures]
        var = sum(r*r for r in departures)/len(departures)
        for j in range(2, 13):
            a = 2.**(-j)
            angles = [phase(v*r*a) for r in speeds]
            for z, r in zip(angles, speeds):
                close(z**(2**j), phase(v*r))
            mean = sum(angles)/len(angles)
            close(mean.imag/v, a*w, tol=2*a**3)
            close(2*(1-mean.real)/v**2, a*a*(w*w+var), tol=.25*a**4)
            heat = sum(exp(-x*r*a) for r in speeds)/len(speeds)
            if not var:
                close(heat, exp(-a_top*a))
            else:
                assert heat > exp(-a_top*a)
                if j == 12:
                    close((heat-exp(-a_top*a))/a**2, x*x*var/2, tol=.0002)
    # AL28 的固定步数格。谱相位在非零频率完全恢复，连续时间比较在这里缺失。
    for t in (8, 16, 32):
        v0 = 2*pi/log(2.)
        offset = 64*log(1+16*2.**(-t))
        for i in range(64*t+1):
            close(phase(v0*(offset-i*log(2))), phase(v0*offset))
        assert 64*log(2)/4 > 0 > -32*log(2)
    print("CR18–22 分步速度与回归", 33, "固定微观格频率恢复", 3)


def marks():
    # 正的连续能量律：R=0、1 的条件密度分别乘 1±cos(Hu)，
    # 母密度为归一化 sinc(u/4)^4。频率支撑 [-1,1]，H>1。
    def hat(u):
        # 四个 [-1/4,1/4] 均匀随机数之和的密度除以中心密度。
        if abs(u) >= 1:
            return F(0)
        return sum((-1)**j*comb(4, j)*max(F(), 2*u+2-j)**3
                   for j in range(5))/F(4)

    n = 0
    for t in (8, 32, 64):
        high = t//2
        assert hat(F()) == 1 and hat(F(high)) == 0
        for i in range(-8*t, 8*t+1):
            v = F(i, 8)
            signed = (hat(v+high)+hat(v-high))/2
            if abs(v) <= high-1:
                assert signed == 0
            if abs(v) == high:
                assert signed == F(1, 2)
            assert not signed*hat(F(4*v, t))
            n += 1
    # 两个余类的格偏移给精确相位。加上带限噪声以前不能跳过频率条件。
    for q in range(2, 19):
        delta = 0.037
        for l in range(1, q):
            for m in range(-q, q+1):
                mu = .31+delta*(7-l*m/q)
                close(phase(2*pi*((mu-.31)/delta+l*m/q)), 1.)
    print("CR10–13 有理带限噪声和越界频率", n)


def modular_windows():
    # 第 85 轮 EXAMPLES 的二维函数 F(t/x)，仅检查未带标记的系数。
    # 用对数导数恢复每个有限幂次的全部整数副本。
    x, ell, c = 4., .5, pi/12
    slope, top, curvature = -c/(x*x), c/x, 2*c/(x**3)
    left, right = -.24, .18
    n = 5600
    sigma = [0]*(n+1)
    for d in range(1, n+1, 2):
        for k in range(1, 1+n//d):
            sigma[k*d] += 2*d*(1 if k % 2 else -1)
    p = [1]
    for j in range(1, n+1):
        r = sum(p[j-i]*sigma[i] for i in range(1, j+1))
        assert r % j == 0 and r >= 0
        p.append(r//j)
    # 用直接乘积反查前 100 项，包含某些小整数无表示的情形。
    direct = [1]
    for d in range(1, 100, 2):
        fact = [1]+[0]*(d-1)+[1]
        direct = prodpoly(prodpoly(direct, fact), fact)[:101]
    assert direct == p[:101]
    dens = 1/sqrt(2*pi*curvature)
    out = []
    for t in (128, 256, 512, 1024):
        lo = ceil((c-t*(t*slope+right))/pi)
        hi = floor((c-t*(t*slope+left))/pi)
        assert 0 <= lo <= hi <= n
        mass, norm = 0., 0.
        for j in range(lo, hi+1):
            mu = (c-pi*j)/t
            mass += p[j]*exp(x*mu-t*top)*(1-exp(ell*mu))**2
        for b, coef in enumerate([1, -2, 1]):
            y = x+b*ell
            correction = 2*sum(log1p(exp(-pi*k*t/y)) for k in range(1, 100, 2))
            norm += coef*exp(t*(c/y-top)+correction)
        mass_ratio = sqrt(t)*mass/norm/(dens*(right-left))
        count_ratio = (sqrt(t)*sum(p[lo:hi+1])*exp(-t*(top-x*slope))*x
                       / (exp(-x*left)-exp(-x*right))/dens)
        assert max(abs(1-mass_ratio), abs(1-count_ratio)) < .06
        out.append((round(mass_ratio, 6), round(count_ratio, 6)))
    assert max(abs(1-u) for u in out[-1]) < .01
    print("CR23–24 固定硬窗概率与计数除以各自主项", out)


def walls():
    # 循环群随机游走的热核。正步矩阵逐点正，特征值显式。
    n = 0
    for p in (3, 5, 7, 9):
        eig = [cos(2*pi*j/p)-1 for j in range(p)]
        d, ell, tau = .8, .3, .1
        h = [exp(d*x) for x in eig]
        g = [1-exp(ell*x) for x in eig]
        z = sum(x*x for x in h)
        coefs = [.2+.1j, -.4j, .3-.25j, -.1+.2j]

        def kernel(s, dist):
            return sum(exp(s*x)*phase(2*pi*i*dist/p)
                       for i, x in enumerate(eig))/p

        for l in range(p):
            mean = second = 0.
            for a in range(p):
                for b in range(p):
                    r = kernel(d, a-b)
                    assert r.real > 0 and abs(r.imag) < 1e-13
                    value = sum(u*(kernel(d+j*tau, a+l-b)-kernel(d+j*tau+ell, a+l-b))
                                for j, u in enumerate(coefs))/r
                    prob = abs(r)**2/z
                    # 用精确核差作检验内积，不将它当作有限格事件指示。
                    mean += prob*value*(1-kernel(d+ell, a-b)/r).conjugate()
                    second += prob*abs(value)**2
                    n += 1
            polys = [sum(u*exp(j*tau*x) for j, u in enumerate(coefs)) for x in eig]
            amps = [(u*v)**2/z for u, v in zip(h, g)]
            close(mean, sum(s*u*phase(2*pi*j*l/p)
                            for j, (s, u) in enumerate(zip(amps, polys))))
            close(second, sum(s*abs(u)**2 for s, u in zip(amps, polys)))
    print("CR26–27 两墙核二范数与复内积", n)


def controls():
    def theta(v):
        if v < 1:
            return theta(1/v)/sqrt(v)
        return 1+2*sum(exp(-pi*v*i*i) for i in range(1, 10))

    def flux(x, y, z, rho, g):
        f = 1.
        for s in [x, y, z]:
            a = rho*s*s/(y*z)
            f *= (theta(a*g*g)*theta(a/g**2))**3
        return f

    z, rho, g = 1., .7, 1.3
    for x in (100., 200., 400.):
        square = [flux(x, x, z, rho*r, g) for r in (1, 2, 3)]
        close(square[0]/(x/(rho*z))**3, 1.)
        close(square[0]*square[2]/square[1]**2, 64/27)
        tube = flux(x, 2., z, rho, g)
        close(tube, flux(2*x, 2., z, rho, g))
        close(x*(2*pi/x), 2*pi)
        assert 2*2*pi/x < .15
    print("Maxwell 方盒通量比、固定横宽极限", round(64/27, 8), round(tube, 7))


if __name__ == "__main__":
    bases_and_classes()
    determinant()
    slope_filter()
    phases_and_transport()
    marks()
    modular_windows()
    walls()
    controls()
    print("全部有限复算通过。")
