"""Positive series enclosures. No floating point is used for a bound."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
import json


@lru_cache(None)
def positive(x, kind):
    """kind=-1 gives exp, 0 gives Z, and 1 gives 4Z'/x."""
    x = Q(x)
    assert x > 0
    def ratio(k):
        return x / k if kind == -1 else x*x/(4*k*(k+1+kind))
    s = u = Q(1)
    for k in range(1, 99):
        u *= ratio(k)
        s += u
    q = ratio(99)
    assert q < 1
    return s, s + u*q/(1-q)


def ex(x):
    return positive(x, -1)


def z(x):
    return positive(x, 0)


def down(x, digits=8):
    return str(int(x*10**digits)) + '/10^' + str(digits)


def pi():
    def atan(d):
        v = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(40))
        return v, v+Q(1, 81*d**81)
    a,b = atan(5)
    c,d = atan(239)
    return 16*a-4*d, 16*b-4*c


def rows(beta):
    x = Q(beta)
    a = x*positive(x,1)[0]/(4*z(x)[1])
    r = z(x)[0]*z(5*x)[0]/z(6*x)[1]
    d2 = min((ex(5*x)[1]/z(5*x)[0])**2,
             max((ex(1)[1]/z(1)[0])**2,
                 (ex(5*x)[1]/z(5*x)[0])**2/(5*x*ex(1)[0])))
    c = pi()[0]**2*a**4*r**7/(32*d2)
    return a,r,c


def report(data):
    print(json.dumps(data, sort_keys=True, indent=2))


betas = (Q('2.299188'), Q('2.510363'))
