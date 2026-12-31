"""Continuous SU(2) one-site slice. Rational bounds, no sampling or input files."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


@lru_cache(None)
def haar(k, l):
    """Integral of x^(2k) (1-x^2)^l for x = Re(Haar SU(2))."""
    if k:
        return F(2*k-1, 2*(k+l+1)) * haar(k-1, l)
    if l:
        return F(2*l+1, 2*(l+1)) * haar(0, l-1)
    return F(1)


def integral(alpha, degree=14):
    """Z(P), Z(I), and projected numerator for squared full-width chord.
    All have the common factor exp(-2) removed, beta=1 and alpha=8a.
    """
    assert 0 <= alpha <= F(1,4)
    lo = [F(0), F(0), F(0)]
    for j in range(degree+1):
        t = F(4**j, factorial(2*j))
        for k in range(degree+1):
            m, m1 = (sum(alpha**l / factorial(l) * haar(j,k+l+b)
                         for l in range(degree+1)) for b in [0,1])
            c = F(4**k, factorial(2*k+1))
            lo[0] += t*c*m*m/(k+1)
            lo[1] += t*c*m*m
            c_chord = F(2**(2*k+3)*(2*k+3), factorial(2*k+4))
            assert 0 < c_chord <= c
            lo[2] += t*c_chord*2*m*m1
    # Union bound on four positive series tails. exp(2*alpha+4) < 243.
    err = 486*(alpha**(degree+1)/factorial(degree+1)
               + F(2**(2*degree+2), factorial(2*degree+2)))
    assert err < F(1,10**16)
    return tuple((v,v+d*err) for v,d in zip(lo,(1,1,2)))


def divide(a, b):
    assert 0 < a[0] <= a[1] and 0 < b[0] <= b[1]
    return a[0]/b[1], a[1]/b[0]


def display(title, pair):
    scale = 10**13
    lower = int(pair[0]*scale)
    upper = int(pair[1]*scale)+1
    assert upper-lower <= 2
    print(f'{title}: [{lower}, {upper}] * 10^-13')


if __name__ == '__main__':
    assert haar(1,0) == F(1,4) and haar(0,2) == F(5,8)
    off = integral(F(0))
    on = integral(F(1,4))
    for z in (off,on):
        assert 0 < z[0][0] <= z[0][1] < z[1][0]
    proj = divide(on[0], off[0])
    full = divide(on[1], off[1])
    chord = divide(on[2], on[0])
    assert 1 < proj[0] <= proj[1] < full[0] and chord[0] > 1
    for name, value in [('Z0(P) * exp(2)',off[0]), ('Z0(I) * exp(2)',off[1]),
                        ('Za(P)/Z0(P)',proj), ('Za(I)/Z0(I)',full),
                        ('full-width chord^2 (P)',chord)]:
        display(name, value)
