"""An interval around the scalar ceiling, using integer square roots only."""
from math import isqrt, factorial
from fractions import Fraction as F
from collections import Counter


def atan(x):
    p = F(1,x)
    a = sum((-1)**j*p**(2*j+1)/(2*j+1) for j in range(30))
    return a, a+p**61/61


def inv_exp(x):
    """Bracket exp(-x) when x >= 0."""
    assert 0 <= x < 100
    a = F(1)
    b = F(1)
    for j in range(1,21):
        b = -b*x/(128*j)
        a += b
    H = 10**31
    hi = -((-a.numerator*H)//a.denominator)
    p = a-b*x/(128*21)
    lo = (p.numerator*H)//p.denominator
    assert 0 < lo <= hi <= H
    for j in range(7):
        lo, hi = lo*lo//H, -((-hi*hi)//H)
    return F(lo,H), F(hi,H)


def ceiling():
    a,b = atan(5)
    c,d = atan(239)
    pi0, pi1 = 16*a-4*d, 16*b-4*c
    assert F(3141592653589,10**12) < pi0 <= pi1 < F(314159265359,10**11)
    r, H = 8, 10**26
    lengths = Counter()
    for i in range(-r,r+1):
        for j in range(-r,r+1):
            for k in range(-r,r+1):
                lengths[i*i+j*j+k*k] += 1
    assert lengths.pop(0) == 1
    a = b = F(3,4)
    for s,count in lengths.items():
        y = isqrt(s*H**2)
        p0,p1 = 2*pi0*y/H, 2*pi1*(y+1)/H
        q0, q1 = inv_exp(p1)[0], inv_exp(p0)[1]
        lo = count*p0*q0/(1-q0)
        hi = count*p1*q1/(1-q1)
        a += F(lo.numerator*H//lo.denominator,H)
        b += F(-((-hi.numerator*H)//hi.denominator),H)
    # At max norm j >= 9 there are 24j^2+2 points, p/(exp(p)-1) decreases.
    assert sum(F(6)**k / factorial(k) for k in range(15)) > 400
    # Summand <= 26j^2 * 6j/(400^j-1), successive envelope ratio < 1/100.
    b += F(156*(r+1)**3,400**(r+1)-1)*F(100,99)
    assert F(83753,100000)<a<=b<F(83754,100000)
    return dict(lower15=a.numerator*10**15//a.denominator,
                upper15=-((-b.numerator*10**15)//b.denominator), shells=len(lengths))


if __name__ == '__main__':
    print(ceiling())
