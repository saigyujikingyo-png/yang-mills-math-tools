#!/usr/bin/env python3
"""Certified character sums, then independent finite examples for the kernel estimates."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

S=10**48

def up(x):
    return F(-((-x.numerator*S)//x.denominator),S)


def low(x):
    return F((x.numerator*S)//x.denominator,S)


@lru_cache(None)
def bessel(t,n):
    a=z=(t/2)**n/factorial(n)
    for j in range(1,96):
        a*=t*t/(4*j*(n+j))
        z+=a
    r=t*t/(4*96*(n+96))
    assert 0<=r<1
    return low(z),up(z+a*r/(1-r))


def moment(beta,k,t):
    s=F(0)
    for n in range(1,26):
        u=up(bessel(6*beta,n)[1]/bessel(6*beta,1)[0]) if n>1 else F(1)
        assert 0<u<=1
        s+=up(n*n*2/t*bessel(t,n)[1]*u**k)
    # A uniform tail independent of the conditional orientation.
    rate=F(27**2,26**2)*t/(2*27)
    assert rate<1
    return up(s+26*26*2/t*bessel(t,26)[1]/(1-rate))


def log_lt(y,x):
    assert x>0
    return y<sum(x**j/factorial(j) for j in range(26))


def test():
    for beta,t,target,large in [(F(2299188,10**6),F(3,5),F(37176,10**5),F(129,100)),
                                (F(2510363,10**6),F(31,50),F(40085,10**5),F(137,100))]:
        r=low(bessel(beta,2)[0]/bessel(beta,1)[1])
        j=F(4,5)
        assert log_lt(moment(beta,9,j),r*j-F(43,1000))
        assert log_lt(moment(beta,12,t),t*target-F(33,1000))
        assert log_lt(moment(beta,12,large),r*large-F(133,1000))
        print("beta",beta,"k=9 cost > .043, k=12 cost > .133, target implies corr <",target)
    # Fourier multiplier comparison on SU(2), exact outward ratios.
    count=0
    for t in [F(1,5),F(1),F(3),F(8),F(15),F(26)]:
        for n in range(2,32):
            ratio=bessel(t,n)[1]/bessel(t,1)[0]
            assert ratio**2*(1+F(n*n-1,1)/t)<1
            count+=1
    print(count,"single density angular inequalities, exact")
    # Accepted two-sign correction on a finite uniform grid with a
    # reversible pair map. This checks only mass bookkeeping, not a Lie Hessian.
    for n in [5,7,9]:
        weights=[F((i+2)**2,1) for i in range(n)]
        vals=[x/sum(weights) for x in weights]
        for z in range(n):
            mass=F(0)
            c=min(vals)/max(vals)
            for j in range(n):
                p,m=vals[(z+j)%n],vals[(z-j)%n]
                a=2*c*vals[z]/(p+m)
                assert 0<=a<=1
                mass+=p*a
            assert mass==c*n*vals[z]
    print("21 conditional two-sign mass checks, exact")


if __name__=="__main__":
    test()
