#!/usr/bin/env python3
"""Independent checks of the time-dependent projection inequalities. No field data."""
from fractions import Fraction as F
from math import ceil, log, sqrt
from random import Random


def dot(v, w):
    return sum(a*b for a, b in zip(v, w, strict=True))


def quadratics():
    rng = Random(121264)
    r, s = F(4, 5), F(3, 5)
    f, g = (F(1), F(0), F(0)), (r, s, F(0))
    for trial in range(200):
        n = trial % 20 + 1
        x = g
        for _ in range(n):
            a, b = F(rng.randint(1, 17)), F(rng.randint(-9, 9))
            d = (F(0), a, b) if rng.randrange(2) else (-s*a, r*a, b)
            assert not dot(d, f) or not dot(d, g)
            coeff = dot(d, x)/dot(d, d)
            x = tuple(x[i]-coeff*d[i] for i in range(3))
        c = dot(x, f)
        assert (1+r)*(1-c) <= (n+1)*(1-r)*(1+c)
        assert 1-c <= (n+1)*(1-r)
    print("200 exact variable projections pass the two-sided angle inequality")
    n, t = 6, F(1, 10)
    c = r**(n-3)*(r*r+s*s*t)**2-s*s*t*(1-t)
    assert r**7 + 7*r**6*(-1-r) <= -1
    assert c == F(201571712, 10**9) < r**7 == F(2097152, 10**7)
    print("six-step changing-kernel value", c, "<", r**7)
    for trial in range(1, 81):
        e = F(1, trial+1)
        epsilon, alpha, lam = e**2, 1-e**2, 2/e**2-1
        x = (F(1), F(0))
        for m in range(1, 10):
            v = F(rng.randint(-4, 4)), F(rng.randint(1, 7))
            a = e*x[0], x[1]
            coeff = dot(a, v)/dot(v, v)
            b = coeff*v[0], coeff*v[1]
            y = alpha*x[0]+e*b[0], b[1]
            assert lam*(y[0]-x[0])**2+(y[1]-x[1])**2 == dot(x,x)-dot(y,y)
            assert y[0] >= (lam-m)/(lam+m)
            x = y
    print("720 exact compressed projection checks of (106) and (107)")


def schedule(L, tau):
    m = round(L*tau)
    epsilon = 1/L
    e, alpha, lam = sqrt(epsilon), 1-epsilon, 2*L-1
    length = m if tau <= 2 else m-1
    p = length**(-1/3) if tau <= 2 else 1-lam/length
    d = 2/((1+p)*length+lam)
    w, x, z = 0., 1., 0.
    for i in range(length):
        rad = w*w+2*((1+p)*length-2*i-1)
        assert rad >= 0.
        w = (w+sqrt(rad))/2
        c, y = 1-d*(i+1), d*w
        a, b = (e*x,z), ((c-alpha*x)/e,y)
        den = dot(b,b)
        assert abs(dot(a,b)-den) < 2e-12
        coeff = dot(a,b)/den if den else 0.
        assert max(abs(c-alpha*x-e*b[0]*coeff), abs(y-b[1]*coeff)) < 1e-10
        assert abs(lam*(c-x)**2+(y-z)**2-x*x-z*z+c*c+y*y) < 2e-12
        x, z = c, y
    if tau > 2:
        assert abs(x) < 1e-13
        x, z = alpha*x, 0.
    floor = max(0.,(lam-m)/(lam+m))**2
    assert floor <= x*x+z*z+1e-12 <= 1+2e-12
    return x*x+z*z


def blocks(alpha):
    count = ceil(log(6)/(-log(alpha)))
    lo, hi = 0., .5
    for _ in range(75):
        t = (lo+hi)/2
        ell = alpha/(1+(1-alpha)*t*t)
        if ell**count > t*(1-t)/(1+t):
            lo = t
        else:
            hi = t
    x,y = 1.,0.
    for sign in [1,-1]:
        u,v = sign*t/sqrt(1+t*t), 1/sqrt(1+t*t)
        for _ in range(count):
            z = (1-ell)*(u*x+v*y)
            x,y = ell*x+z*u,ell*y+z*v
    assert abs(x) < 2e-12 and abs(y) > 0
    x,y = alpha*x,0.
    assert x*x+y*y < 1e-22 and alpha**(4*count+3) > 0
    print("alpha",alpha,"two blocks plus last projection",2*count+1,"steps")


if __name__ == "__main__":
    quadratics()
    for tau in [.5,1.,1.5,2.,2.5,3.]:
        values = [schedule(L,tau) for L in [500,5000,50000]]
        predicted = (max(0,2-tau)/(2+tau))**2
        assert abs(values[-1]-predicted) < .04
        print("tau",tau,"finite schedules",*(f"{v:.6f}" for v in values),"limit",f"{predicted:.6f}")
    for alpha in [.5,.8,.95,.99,.999]:
        blocks(alpha)
