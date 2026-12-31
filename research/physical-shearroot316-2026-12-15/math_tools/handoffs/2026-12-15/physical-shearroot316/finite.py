"""Finite checks of C1, C2, C3 and C8. No Wilson data."""
from fractions import Fraction as Q
from math import pi, exp, cos, sin, fsum, log, tanh, isclose
from cmath import exp as cexp


def tangent():
    # Work in x=sE and A=sL.
    n = 0
    for A in [1.01, 1.9, 2.5, 4, 11]:
        def cutoff(x):
            return exp(-x) if x <= A else exp(-A) * max(1+A-x, 0)
        grid = sorted({j/100 for j in range(20+int(100*(1+A)))} |
                      {A, A+1, A-1e-6, A+1e-6, A+1-1e-6, A+1+1e-6})
        grid = [v for i,v in enumerate(grid) if not i or v-grid[i-1] > 1e-10]
        for x in grid:
            assert -1e-14 <= cutoff(x) <= exp(-x) + 1e-14
        for a in [0, exp(-1)/2]:
            def fun(x):
                return cutoff(x) - a * max(1-x,0)**2
            slopes = [(fun(y)-fun(x))/(y-x) for x,y in zip(grid,grid[1:])]
            assert max(slopes) <= 1e-10
            for u,v in zip(slopes,slopes[1:]):
                assert u <= v + 1e-8
                n += 1
    return n


def center():
    n = 0
    K = 2
    for L in [5,12,20,40]:
        for s in [1/2, 1/7, 1/20]:
            for j in range(L*5+1, L*5+201):
                E = j/5
                a = K-E
                tail = exp(-s*E) - exp(-s*L)*max(1-s*(E-L),0)
                price = exp(-s*(L+K)/2) * exp(a*s/2) * (1-exp(a))**2/(1-exp(-1))**2
                assert -1e-14 <= tail <= price+1e-14
                n += 1
    return n


def poisson():
    n = 0
    steps = 4096
    for rho in [0.02, 0.5, 1, 3, 9]:
        for ratio in [-5, -1.5, -1.1, -.8, -.1, .2, .75, .95, 1.2, 3]:
            t = ratio*rho
            def kernel(a):
                return rho*sin(a)/(t*t+rho*rho-2*t*rho*cos(a))
            q = pi/steps
            avg = q/3/pi**2 * fsum((4 if j%2 else 2)*kernel(j*q)
                                    for j in range(1,steps))
            theory = log(abs((t+rho)/(t-rho)))/pi**2/t
            assert isclose(avg, theory, rel_tol=1e-8), (avg, theory)
            n += 1
    # t p_rho(t) = log(coth(abs(log(t/rho))/2))/pi^2.
    # Substitute x^2=abs(log(t/rho)) and integrate both halves.
    steps = 200000
    q = 7/steps
    def scaled(x):
        return -4*x*log(tanh(x*x/2))/pi**2
    mass = q*fsum(scaled(q*(j+0.5)) for j in range(steps))
    assert abs(mass-0.5) < 1e-8, mass
    return n, mass


def phases():
    n = 0
    for j in range(2,17):
        s = Q(1,j)
        for k in range(-6,7):
            b = Q(k, 300)
            u = s*(1-b)
            assert s*(b-1)+u == 0
            assert s*(1-b)+u*b == s*(1-b*b)
            for m in range(-8,9):
                z = complex(-0.3,0.9-2*pi*m)
                w = z.imag + 2*pi*(1-float(b))*m
                vertical = cexp(float(s)*z+2j*pi*m*float(u))
                gap = exp(float(s)*z.real) - vertical.real
                rhs = exp(float(s)*z.real)*(1-cos(float(s)*w))
                assert abs(gap-rhs) < 1e-12
                assert gap <= 2*min(1,float(s)**2*w*w)*exp(float(s)*z.real)+1e-12
                n += 1
    return n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for case in (tangent, center, poisson, phases):
        print(case.__name__, case())
