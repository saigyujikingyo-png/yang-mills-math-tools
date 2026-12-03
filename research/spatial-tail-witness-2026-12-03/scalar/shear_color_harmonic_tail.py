"""Rational upper bounds on the discarded conditional SU(2) harmonics."""

from fractions import Fraction as F
from math import ceil


def exp_upper(t):
    term = total = F(1)
    n = 0
    while True:
        n += 1
        term *= t/n
        total += term
        if n > 2*t and term < total/F(10**18):
            return total + term*t/(n+1)/(1-t/(n+2))


def remaining_sum(J, q):
    # sum_{j>J} (j+1)^3 q^j
    n = J+1
    t = 1-q
    return q**n*((n+1)**3/t + 3*(n+1)**2*q/t**2
                  + 3*(n+1)*q*(1+q)/t**3 + q*(1+4*q+q*q)/t**4)


def prefactor(beta, r):
    phase = beta*(r-1/r)/2
    assert 0 <= phase <= F(3,2)
    cosine_lower = 1-phase**2/2+phase**4/24-phase**6/720
    return exp_upper(2*beta*(r+1/r))/cosine_lower**2


def certify(beta, color_size, d, tolerance):
    r = 1+F(1,ceil(2*beta)+1)
    choices = {r} | {1+F(i,32) for i in range(1,33)}
    pref = [(u,4*d*color_size*prefactor(beta,u)) for u in choices
            if beta*(u-1/u)/2 <= F(3,2)]
    lo,hi = -1,1
    def best(J):
        return min((c*remaining_sum(J,1/u**2),u) for u,c in pref)
    while best(hi)[0] > tolerance:
        hi *= 2
    while hi-lo > 1:
        mid=(lo+hi)//2
        if best(mid)[0] <= tolerance:
            hi=mid
        else:
            lo=mid
    bound,r=best(hi)
    assert bound <= tolerance
    return hi,str(r),float(bound)


if __name__ == "__main__":
    for q in (F(1,2), F(8,9)):
        for j in range(12):
            assert remaining_sum(j,q)-remaining_sum(j+1,q)==(j+2)**3*q**(j+1)
    for beta in (F("2.299188"),F("2.510363")):
        for side,d in ((4,1),(6,1),(6,64)):
            print(str(beta),side,d,*certify(beta,side**3//2,d,F(1,1000)))
