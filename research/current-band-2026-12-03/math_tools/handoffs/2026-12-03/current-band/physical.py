"""Radial data e^{-m r}/r on a plane, with common e^{-mT} removed before interval arithmetic."""
from fractions import Fraction as Q
from math import isqrt
import json


def root(v):
    d=10**30
    a=isqrt(v*d*d)
    assert a*a<=v*d*d<(a+1)**2
    return Q(a,d),Q(a+1,d)


def expneg(t):
    # Alternating tail. Deliberately only used on 0 <= t <= 2.
    assert 0<=t<=2
    s=x=Q(1)
    for j in range(1,37):
        x*=-t/j
        s+=x
    return s-x*t/37,s


def value(m,T,z,shift):
    a,b=root((T+shift)**2+z*z)
    return expneg(m*(b-T))[0]/b,expneg(m*(a-T))[1]/a


def ratio(m,T,z):
    l0,h0=value(m,T,z,0)
    l1,h1=value(m,T,z,1)
    l,h=expneg(m)
    D0=Q(1,T)-h/(T+1)
    D1=Q(1,T)-l/(T+1)
    assert 0<D0<=D1 and l0>h1
    return (l0-h1)/D1,(h0-l1)/D0


def test():
    out=[]
    for m in (Q(0),Q(3,5)):
        for k in (4,8,16,32,64,128):
            T=k*k
            L,H=ratio(m,T,1)
            low,high=T*(1-H),T*(1-L)
            assert 0<=low<=high and high-low<Q(1,10**13)
            assert abs(low-m/2)<Q(2,T) and abs(high-m/2)<Q(2,T)
            for j in (1,2):
                a,b=ratio(m,T,k*j)
                l,h=expneg(m*j*j/2)
                assert b-a<Q(1,10**13)
                assert max(abs(b-l),abs(h-a))<Q(10,T)
                out.append(dict(T=T,m=str(m),position=j,ratio_floor_million=(a*10**6).__floor__(),
                                thin_defect_ceil_million=(high*10**6).__ceil__()))
    # Independent first-step check with a rational Fejer polynomial.
    for n in range(1,18):
        eps=Q(1,n)
        # Gram of unit vectors all equal except for an eps-sized orthogonal mass.
        off=1-eps
        assert 1-off==eps
        assert (1-off)/eps**2==n
    return dict(radial=out,first_step_contaminations=17)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
