#!/usr/bin/env python3
"""A local obstruction for three-link posterior sweeps, rational bounds throughout."""
from fractions import Fraction as F
from math import comb,factorial,isqrt
from functools import lru_cache


S=10**75


def up(x):
    return F(-((-x.numerator*S)//x.denominator),S)


def down(x):
    return F((x.numerator*S)//x.denominator,S)


def upper(x,n=21):
    m=10**n
    k=-((-m*x.numerator)//x.denominator)
    return str(k//m)+"."+str(k%m).zfill(n)


def sqrt_up(x):
    return F(isqrt(x.numerator*S*S//x.denominator)+1,S)


@lru_cache(maxsize=None)
def In(z,n):
    t=(z/2)**n/factorial(n)
    s=t
    for k in range(1,108):
        t=t*z*z/(4*k*(n+k))
        s+=t
    r=z*z/(4*108*(n+108))
    assert r<1
    return down(s),up(s+t*r/(1-r))


def exp_hi(x):
    t=s=F(1)
    for i in range(1,95):
        t=t*x/i
        s+=t
    r=x/95
    assert r<1
    return up(s+t*r/(1-r))


def ratio(z,n):
    return up(In(z,n)[1]/In(z,1)[0])



def lower(x,n=13):
    i=10**n
    k=(i*x.numerator)//x.denominator
    return str(k//i)+"."+str(k%i).zfill(n)


def main():
    a=F(17,100)
    s=F(59,1000)
    tau=F(32,100)
    cut=F(82,100)
    peak=F(5,3)
    # Machin identity. Only elementary alternating-series bounds are needed.
    def atan(x,n):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    pilo=16*atan(F(1,5),10)-4*atan(F(1,239),3)
    assert pilo>F(31415,10000)
    for beta in (F(2299188,1000000),F(2510363,1000000)):
        v=6*beta
        lo=In(v,2)[0]/(v*In(v,1)[1])
        assert lo>s
        X=2*beta*beta*lo
        elo=sum(X**i/factorial(i) for i in range(21))
        tt=(elo-1)/(elo+1)
        assert tt>tau
        # sinh(r) <= exp(r)/2.
        hh=exp_hi(v)/(2*pilo*In(v,1)[0])
        assert hh<peak
        def sech2(x):
            # 4e^(2x)/(1+e^(2x))^2 decreasing for x>=0
            u=exp_hi(2*x)
            return 4*u/(1+u)**2
        assert sech2(beta*a)>cut and sech2(beta)>cut*a*a
        print("beta",str(beta),"s >=",lower(lo),"tanh >=",lower(tt),
              "peak <=",upper(hh,11),"end sech^2 >=",lower(sech2(beta)))
    trunc=a*a*(1-F(4,3)*peak*a)
    cost=s*tau*tau*cut*trunc/2
    assert cost>F(4454,10**8)
    # Either public q=8 or q=10. ROTATE.txt gives 6914 v < .000459.
    vcap=F(459,10**6*6914)
    budget=F(33,1000)
    assert 864*(cost-vcap)>budget
    assert 1/(1+2*budget+2*budget**2)<F(93724,10**5)
    print("per chord >=",cost,lower(cost,16))
    print("864 chords >=",lower(864*cost,15),"3457 chords >=",lower(3457*cost,15))
    print("864 chords, private part alone >=",lower(864*(cost-vcap),15))
    print("target cost < .033 for purity .93724")
    print("OK obstruction for estimators leaving both outside and distance-two link fixed")


if __name__=="__main__":
    main()
