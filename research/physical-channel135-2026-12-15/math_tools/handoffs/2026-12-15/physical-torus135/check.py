#!/usr/bin/env python3
"""核对第 135 轮的有限等式、误差指数与反向样本。"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, exp, expm1, factorial, fsum, log, log1p, pi, sin, sinh, sqrt, tan, tanh
from pathlib import Path
import re

COUNT = 0
ERROR = 0.0


def require(ok, msg=None):
    global COUNT
    if not ok:
        raise AssertionError(msg)
    COUNT += 1


def near(x, y, tol=4e-11):
    global ERROR
    err = float(abs(x-y) / max(1, abs(x), abs(y)))
    ERROR = max(ERROR, err)
    require(err < tol, (x, y, err))


def integrate(f, a, b, n=256):
    h = (b-a)/(2*n)
    return h/3*(f(a)+f(b)+fsum((2+2*(j % 2))*f(a+j*h) for j in range(1, 2*n)))


def references():
    path = Path(__file__).with_name("README.md")
    data = path.read_text(encoding="utf-8")
    require(sorted(map(int, re.findall(r"\\tag\{T(\d+)\}", data))) == list(range(1, 33)))
    require(re.findall(r"\\tag\{T(\d+a)\}", data) == ["15a", "16a"])
    for name in re.findall(r"\]\(([^)]+)\)", data):
        require((path.parent / name).is_file(), name)


def geometry():
    # 斜轴实际坐标整体乘 sqrt(2)，以有理数核对两个周期。
    for t, x in product([Q(i, 7) for i in range(1, 20)], [Q(i, 5) for i in range(1, 20)]):
        first, second = (t, -t), (0, x)
        to_diagonal = lambda u: (u[0]+u[1], u[1]-u[0])
        period, seam = to_diagonal(first), to_diagonal(second)
        require(period == (0, -2*t))
        require(seam == (x, x))
        require(-seam[1]/period[1] == x/(2*t))
        require(-period[1]*seam[0]/2 == t*x)
        # 半圈缝的真实换基。
        y = (t, x/2)
        z = (2*y[0]-second[0], 2*y[1]-second[1])
        require(z == (2*t, 0) and y[0]/z[0] == Q(1, 2))
    w = log(2)/2
    for j in range(101):
        u = w*(2+j/100)/5
        v = w-u
        t, x = 2**.2*exp(-u), 2**.2*exp(u)
        require(t <= 1+1e-14 and x <= sqrt(2)+1e-14)
        near(x/sqrt(2), 2**.2*exp(-v))
        near(sqrt(2)*t, 2**.2*exp(v))
    # 所有大整数有解析积分下端。有限小整数直接核对。
    for k in range(1, 128):
        require(.01-(sin(1.01*pi*k)-sin(pi*k))/(pi*k) > 1e-6)
    require(.01-2/(128*pi) > 0)
    require(2**(-3/5)-.01 > 5/8)


def narrow_arc():
    # T15a 的区间以 1/s 缩小，不能沿用固定区间的余弦下端。
    w = log(2)/2
    for s in (32, 61, 100, 511, 1024, 4096):
        delta = 1/s
        u1, u2 = w/2-delta, w/2+delta
        r0 = 2**(-.25)*exp(-delta)*s
        near(u1+u2, w)
        near(r0*exp(u2), s)
        near(r0*exp(-u1), s/sqrt(2))
        near(r0*exp(-u2), s*exp(-2*delta)/sqrt(2))
        for j in range(51):
            a = 1+delta*j/50
            t, x = s*a/sqrt(2), s*sqrt(2)
            near(t*x, a*s*s)
            near(t/x, a/2)
            near(x/sqrt(2), s)
            near(sqrt(2)*t, s*a)
        for k in (1, 2, 3, 4, 10, s//2, s-1, s, s+1, 4*s+1):
            y = pi*k*delta
            avg = 1-(-1)**k*sin(y)/y
            require(avg >= .3*delta**2)
            if k <= s:
                near(avg, integrate(lambda u: 1-(-1)**k*cos(y*u), 0, 1))
        require(exp(-2/s)/sqrt(2) - 1/s >= 1/sqrt(2) - 3/s)
        require(2/(1+delta)*(.025-.005) > 7/200)
    # 没有达到截点时，除以当前尺度后迭代。
    for t in (4096., 5000., 10**5):
        b = t**.4*10
        lower = b/(2*t)
        for j in range(64):
            s = t*sqrt(2)**j
            b = (sqrt(2)-1/s)*b-log(s)
            require(b/(s*sqrt(2)) > lower)


def exponents():
    tau, stem, axis = Q(1, 20), Q(1, 120), Q(1, 1000)
    require(Q(1, 16)-Q(1, 200) > tau)
    require(1-4*(Q(1, 8)+Q(1, 200)) == Q(48, 100))
    require(3*stem == tau-3*stem == Q(1, 40))
    require(3*stem-3*axis >= Q(1, 50))
    require((Q(5, 8)/Q(101, 200))**4 > 2)
    require(Q(1, 50)/Q(101, 200) > Q(3, 100))
    require(Q(3, 100)/16 == Q(3, 1600))
    require(tau-5*axis > Q(3, 1600))
    require(2*(Q(1, 40)-5*axis) > Q(7, 200) > Q(3, 100))
    require(Q(1, 1000)+Q(5, 4096) < Q(1, 200))
    require(Q(9, 4*10000) < Q(1, 4096))
    require(4096*tau-148 > 40)
    require(4096*Q(3, 1600) > 7)
    require(4096*Q(3, 3200) > Q(7, 2))
    require(5*8-96 < -2 and 100-6*96 < -40)
    require(2-Q(5, 4) < 1)
    # 反向检验，不能把上述传递原样用在 DL1 的快速长度上。
    require(Q(9, 4*4) > Q(1, 4096))
    for j in range(12, 161):
        # 从已知 b(s) 的最低允许值迭代，截点先后均可取。
        length = 2**j
        c0, constant = 20, 1
        for cap in (1000, 10000, 10**7):
            base = min(c0*length**.25, .03*cap)
            step = min(125*base/101, 4*cap/101)-constant
            require(step >= min(c0*(2*length)**.25, .03*cap))


def derivatives():
    # 对称核 Z(t,x)=exp(-btx)+exp(-at)+exp(-ax)，第三项权重依赖 x，
    # 这里只检验 T10 的两个微分算式和积分，不把它当作整数谱。
    a, b = .83, .27
    J = lambda t, x: a*exp(-a*t)-x*a*exp(-a*x)/t
    Jt = lambda t, x: -a*a*exp(-a*t)+x*a*exp(-a*x)/t**2
    Jtt = lambda t, x: a**3*exp(-a*t)-2*x*a*exp(-a*x)/t**3
    for x in (.8, 1.3, 2.1):
        for t in (.7, 1.1, 1.8):
            d = J(t, x)/(x*(x-t))
            near(d, J(x, t)/(t*(t-x)))
            near(d, -integrate(lambda u: Jt(x+u*(t-x), x), 0, 1, 640)/x)
            near((Jt(t, x)*(x-t)+J(t, x))/(x*(x-t)**2),
                 -integrate(lambda u: u*Jtt(x+u*(t-x), x), 0, 1, 1024)/x)
            zt = -b*x*exp(-b*x*t)-a*exp(-a*t)
            zx = -b*t*exp(-b*x*t)-a*exp(-a*x)
            near(x*zx-t*zt, 2*(x*t)**1.5*sinh(.5*log(x/t))*d)
    for t in (1, 2, 7):
        for a, d in product((-.01, 0, .07, .55, 1.25), repeat=2):
            lhs = lambda r: (exp(-r*a)-exp(-r*d))/r
            diff = -t*(lhs(1.25*t)-2*lhs(t)+lhs(.75*t))
            kernel = lambda u: 4*exp(-u)*sinh(u/8)**2
            near(diff, integrate(kernel, t*d, t*a, 1024))
            for j in range(8):
                u = t*d+(t*a-t*d)*j/8
                require(kernel(u) >= exp(-u)*u*u/16-1e-14)
    for x, tau, q in product((Q(1), Q(2), Q(101)), (Q(1, 100), Q(1, 5)), (Q(0), Q(1, 11))):
        B = tau/19
        for v in (Q(1), Q(3, 2), -q*x-B):
            D = v+q*x+B
            largest = D/(x-tau)-q
            require(v-x*largest == -(tau*(v+q*x)+x*B)/(x-tau))
            growth = (2*x-tau)/(x-tau)
            double = growth*D-2*q*x-B
            require(double/2-v == (tau*(v+q*x)+x*B)/(2*(x-tau)))


def analytic_kernel():
    # w^7/(1+w)^104 按 1+w 展开并积分，低次数相消以有理数核对。
    def primitive(w):
        return sum(Q((-1)**(7-j)*comb(7, j), 103-j)*
                   (1-(1+w)**(j-103)) for j in range(8))
    limit = sum(Q((-1)**(7-j)*comb(7, j), 103-j) for j in range(8))
    require(limit == Q(factorial(7)*factorial(95), factorial(103)))
    for i in range(1, 32):
        w = Q(i, 11)
        require(0 < primitive(w) < limit)
        require(primitive(w) <= w**8/8)
        require(limit-primitive(w) <= w**-96/96)
        require(sum(Q((-1)**(7-j)*comb(7, j), (1+w)**(104-j)) for j in range(8))
                == w**7/(1+w)**104)
    # T19 角界的使用和 Poisson 核的统一正上下界。
    theta = pi/(64*104)
    require(sinh(pi*(1-tan(pi/100)))/sinh(pi) > .5)
    for j in range(21):
        for k in range(21):
            r = 10**(-3+.3*k)
            phi = -4*theta*j/20
            z = r*complex(cos(phi), sin(phi))
            val = z**7*(1/(1+z))**104
            require(val.real > 0)
    for i, j in product(range(-20, 21), range(101)):
        h, phi = i/40, j*pi/100
        factor = (1-h*h)/(1-2*h*cos(phi)+h*h)**2
        require(1/8 < factor < 17)
    for j in range(1, 31):
        coeffs = [(-1)**k*comb(2*j, k) for k in range(2*j+1)]
        require(sum(coeffs) == 0)
        lam = Q(2, 3)
        require(sum(c*lam**(2*j+k) for k, c in enumerate(coeffs)) == (lam*(1-lam))**(2*j))


def shells():
    # T26 保留三次翻倍后的时间单位，误差取正端和负端。
    for j in range(3, 65):
        for sign in (-1, 1):
            e = 16.0**(-j)
            v = 1.9*e
            for k in range(j-2):
                v = 16*v*(1+sign*2*v)
                require(.5*16**(k+1)*e <= v <= 4*16**(k+1)*e)
    for length in (16, 64, 256, 1024):
        for k in range(1, 20):
            v = Q(k, 21*length)
            for x in (1, 2, length//2, length):
                require(x*v/x == v)
                require((2*x)*v/2 == x*v)
        k, power = 0, 1
        while power*16 <= length:
            power *= 16
            k += 1
        w = power/length
        require(length*w*w*exp(-w) >= length*exp(-1)/256)
    for v in (.1, 1, 3.8, 6.1):
        def volume(u):
            return fsum(expm1(-u*16.**j) for j in range(-24, 0))+fsum(
                exp(-u*16.**j) for j in range(12))
        near(volume(16*v), volume(v)-1)


def projected_moments():
    # 大秩、二阶量 L^2、线性量 L 同时保留。只构造单表数值对照。
    with localcontext() as ctx:
        ctx.prec = 92
        D = Decimal
        for length in map(D, (16, 64, 256, 1024)):
            h = length**10
            r = length**-4
            spectrum = [(h/2, -r), (h/2, r), (length, D(1))]
            Z = lambda p: sum(count*(-p*v).exp() for count, v in spectrum)
            norm = Z(1)+D(7)
            trace = lambda p: Z(p)/norm**p
            a = trace(1)/trace(2)
            for order in (3, 4):
                combo = sum((-1)**j*comb(order, j)*a**(j+1)*trace(j+1) for j in range(order+1))
                direct = D(0)
                for count, v in spectrum:
                    y = a*(-v).exp()/norm
                    direct += count*y*(1-y)**order
                near(combo, direct, 1e-54)
                expected = D(-1).exp()*(1-D(-1).exp())**order
                require(abs(combo/length-expected) <= D(12)*length**-7)
            base = sum((-1)**(j-1)*comb(4, j)*Z(j) for j in range(1, 5))
            expected = h+length*(1-(1-D(-1).exp())**4)
            require(abs(base-expected) < 2*length**-6)
            for t in map(D, (1, 2, 7)):
                weighted = sum(n*(-t*v).exp()*abs(1-(-v).exp())**3 for n, v in spectrum[:2])
                require(weighted < 2*length**-2)


def physical_controls():
    for colors in (1, 3):
        a, b = 1/tanh(pi/32), 1/tanh(3*pi/32)
        affinity = (2*sqrt(a*b)/(a+b))**(2*colors)
        require(.4 < affinity < .8)
    theta = lambda x: 1+2*fsum(exp(-pi*x*j*j) for j in range(1, 801))
    for scale in (.001, .15, .5, 1, 3, 50):
        near(theta(scale), theta(1/scale)/sqrt(scale))
    def logphot(d, rho):
        return -6*fsum(log1p(-exp(-2*pi*rho*sqrt(sum(v*v for v in ks))))
                       for ks in product(range(-13, 14), repeat=d) if any(ks))
    rho, g = .5, 1.25
    for x in (96, 192):
        for y in (2, x):
            factors = [rho*g**j*s*s/y for s in (x, y, 1) for j in (-2, 2)]
            flux = 3*fsum(log(theta(s)) for s in factors)
            if y == x:
                near(flux, 3*log(x/rho))
            else:
                near(flux, 3*fsum(log(theta(rho*s*g**j)) for s in (2, .5) for j in (-2, 2)))
    require(log(64/27)+logphot(2, rho)+logphot(2, 3*rho)-2*logphot(2, 2*rho) > 0)
    for gap in (.1, 1., 4., 10.):
        heat = lambda t: 1+2*exp(-gap*t)
        require(heat(1)*heat(3) > heat(2)**2)
    for coupling in (.05, .22, .5, 1):
        # 直链端点权行列式为正，不使用极限临界参数。
        for field in (-3, 0, 6):
            a, b = exp(coupling*(1+field)), exp(coupling*(-1+field))
            c, d = exp(coupling*(-1-field)), exp(coupling*(1-field))
            near(a*d-b*c, 2*sinh(2*coupling))
            require(a*d > b*c)


if __name__ == "__main__":
    for suite in (references, geometry, narrow_arc, exponents, derivatives, analytic_kernel, shells,
                  projected_moments, physical_controls):
        suite()
    print(f"通过 {COUNT:,} 项有限核对，最大归一误差 {ERROR:.3e}。")
