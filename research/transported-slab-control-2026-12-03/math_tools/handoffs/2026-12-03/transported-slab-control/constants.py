"""Rational verification of the weak-magnetic estimates and support threshold."""
from fractions import Fraction as R
from math import isqrt


def check_constants():
    pi=R(22,7)
    sigma=R(1,10**8)
    beta=24
    bs=sigma/beta
    n=10000*beta
    K=R(1,10000)+4*bs*(R(n,3)+R(1,6*n))
    assert K<R(1,4000)
    K=R(1,4000)
    assert 16*(pi*pi*K+4*bs)<R(1,25)
    assert 2*pi*pi*K+16*bs<R(1,100)
    ratio=1/(1-R(1,25))
    assert ratio==R(25,24)
    assert R(100,99)*48**2<49**2
    assert ratio*12==R(25,2)
    assert 8*ratio*12==100
    response=12*(1-ratio/4)-2*pi*K*10
    assert response==R(71,8)-R(11,700)
    cost=ratio*(144+(12+16*sigma/6)*12)
    assert cost<R(300000001,10**6)
    err=24*53*sigma/6
    assert err**2*ratio<R(1,100000)**2
    assert cost+2*18*R(1,100000)+R(1,100000)**2<301
    assert response**2/301>R(26075,100000)>R(1,4)
    print("weak magnetic response / W >=",response,
          "cost / W < 301, certificate / W >",response**2/301)


def quarter(p,q):
    # s=p/q. For y=sqrt(p^2+q^2),
    # (4*F)^p = (4p/(q+y))^p * (q/(p+y))^q.
    scale=10**10
    y=isqrt((p*p+q*q)*scale*scale)
    def sign(z):
        a=(4*p*scale)**p*(q*scale)**q
        b=(q*scale+z)**p*(p*scale+z)**q
        return (a>b)-(a<b)
    lo,hi=sign(y+1),sign(y)
    assert lo==hi
    return lo


def raw_noise():
    for beta in (R(2299188,10**6),R(2510363,10**6)):
        s=1/(4+6*beta)
        c=3*s/(3+12*beta)
        rho=1/(1+2*beta*c*(s+c))
        gain=1/(1-rho*rho)
        scale=10**6
        u=isqrt(scale*scale*gain.numerator//gain.denominator)+1
        assert R(u-1,scale)**2 <= gain < R(u,scale)**2
        print("raw beta",float(beta),"gain <",u/scale,"one-parity floor",float(4*beta*beta*c*(s+c)))


def run():
    check_constants()
    raw_noise()
    assert quarter(196,125)==-1 and quarter(1569,1000)==1
    print("critical physical support ratio strictly between 1.568 and 1.569")


if __name__=="__main__":
    run()
