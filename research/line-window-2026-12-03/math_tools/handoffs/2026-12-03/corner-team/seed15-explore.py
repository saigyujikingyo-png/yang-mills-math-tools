"""Offline checks for the one-plaquette character argument. Standard library only."""

from fractions import Fraction as F
from math import ceil, cos, exp, factorial, fsum, log, pi, sin, sqrt
from random import Random


def log_bounds(x):
    """Rational enclosures via 2 atanh after reduction to [1, 2]."""
    x = F(x)
    assert x >= 1
    k = 0
    while x > 2:
        x /= 2
        k += 1

    def part(y):
        u = (y - 1) / (y + 1)
        a = 2 * sum(u**j / j for j in range(1, 41, 2))
        return a, a + 2 * u**41 / (41 * (1 - u*u))
    a, b = part(x)
    c, d = part(F(2))
    return a+k*c, b+k*d


def constants():
    q = F(1, 2881)
    margin = 8*q*68**2 - F(72, 25)*(4+3*q)
    slope = 8*q*34**2 - F(72, 25)*(1+q)
    assert margin == F(94856, 72025) > 1
    assert slope == F(23696, 72025) > F(1, 4)
    assert log_bounds(2)[1] < F(7, 10)
    assert 1 + log_bounds(135)[1] + log_bounds(136)[1] < F(135, 10)
    assert log_bounds(F(135, 2))[0] > 4
    assert log_bounds(138)[1] < 5
    assert 24 + 342*5 + F(25, 2) < 1750
    print("margin, general slope, exponent budget", margin, slope, 1746.5)


def bessel(n, b):
    term = (b/2)**n / factorial(n)
    terms = [term]
    for k in range(1, 100):
        term *= (b/2)**2 / (k*(n+k))
        terms.append(term)
        if term < terms[0]*1e-22:
            break
    return fsum(terms)


def character():
    # Two separate evaluations of the S^3 class integral. The four factors
    # are independent left convolutions in the same spin representation.
    worst = 0.0
    for b in (2.0, 2.299188, 4.0, 7.5):
        n = 1024
        angles = [(i+.5)*pi/n for i in range(n)]
        def moment(j):
            return 2/n * fsum(exp(b*cos(t))*sin(t)*sin((j+1)*t) for t in angles)
        c = moment(0)
        for j in range(1, 10):
            r = bessel(j+1, b)/bessel(1, b)
            y = moment(j)/(c*(j+1))
            worst = max(worst, abs(y-r), abs(y**4-r**4))
            assert bessel(j, b)/bessel(j+1, b) > 2*(j+1)/b
            assert r >= exp(-b)*(b/2)**j/factorial(j+1)
    assert worst < 2e-14
    print("character and four-factor convolution error", worst)


def jensen():
    rng = Random(914)
    for j in (135, 136, 157, 211, 501, 777):
        b = j/68
        assert j/b >= 67.5
        bound = (log(j+1)+j+log(factorial(j))-j*log(b/2))/(b*log(j/b))
        assert bound < 1.2*j/b
        for _ in range(20):
            terms = [rng.random()**3 for _ in range(40)]
            mean = fsum(i*v for i,v in enumerate(terms))/fsum(terms)
            growth = fsum(v*(j/b)**i for i,v in enumerate(terms))/fsum(terms)
            assert mean*log(j/b) <= log(growth)+1e-13
    for b in (2, 2.299188, 2.510363, 10, 32.8, 1000):
        ell = ceil(68*b)
        assert ell-1 >= 135 and (ell-1)/b >= 67.5
        assert ell+1 <= 69*b and 5*ell-1 <= 342*b
        assert 24*b+(5*ell-1)*log(138)+5*log(ell+1) < 1750*b
    print("growth and rounding checks passed")


def spectral():
    rng = Random(501)
    count = 0
    for _ in range(200):
        p = [rng.random() for _ in range(6)]
        p = [v/sum(p) for v in p]
        x = [rng.uniform(.03, .98) for _ in p]
        def ev(k):
            return fsum(w*t**k for w,t in zip(p,x))
        g = ev(2)-ev(1)**2
        for n in (1, 2, 3, 5):
            pair = .5*fsum(u*v*(s*t)**n*(s**n-t**n)**2
                             for u,s in zip(p,x) for v,t in zip(p,x))
            det = ev(n)*ev(3*n)-ev(2*n)**2
            assert abs(det-pair) < 5e-16
            assert pair >= n*n*g*(2*g/ev(-1))**(4*n-2)
            count += 1
    print("spectral determinant checks", count)


if __name__ == "__main__":
    constants()
    character()
    jensen()
    spectral()
