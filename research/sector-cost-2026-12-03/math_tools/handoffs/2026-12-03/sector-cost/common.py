"""Uniform real scale for the Wilson three-column estimate. Rational throughout."""
from fractions import Fraction as Q
from math import isqrt
import json


def cheb(n,x):
    a,b=Q(1),x
    for _ in range(n):
        a,b=b,2*x*b-a
    return a


def tay(n,s):
    d,e,b,c=1,3,Q(0),Q(4)
    for _ in range(n):
        d,e,b,c=e,6*e-d,c,2*(4*s-1)*c-b+8*e
    return b/d


def test():
    b,e,a,k,T=Q(5,24),Q(3,44),2,3,3
    rho=(b*b-5*e*e/3)/(Q(319,4)-b*b)
    assert rho==Q(2485,5555231)
    h=(b-e)**4*(1+rho)**2*rho**(2*T)/(2*k*a*a)
    g=2*h/(k*a*a)
    c=Q(353553390593273762,10**18)
    assert 8*c*c<1
    x=Q(isqrt(int(c*g*10**68)),10**34)
    assert x*x<=c*g<(x+Q(1,10**34))**2
    data={}
    for n in range(17,26):
        d=cheb(n,Q(3))
        err=1/d
        ratio=max(0,1-err/x)
        B=2*(1+err)**2
        scale=ratio*g/B
        gain=c*g*ratio**2/B
        for j in range(65):
            s=Q(j,128)
            z=tay(n,s)
            assert 1-(1-s)*z==cheb(n,4*s-1)/d
            assert abs(1-(1-s)*z)<=err and (1-s)*z*z<=B
        for j in range(65):
            y=Q(j,32)*g/c
            assert 2*scale*ratio*max(c*y,g)-B*scale**2>=gain*y
        assert B*scale==ratio*g and gain==scale*ratio*c
        data[n]=dict(chebyshev=str(d),t=str(scale),lower_1e33=int(gain*10**33))
    assert data[17]['lower_1e33']==0 and data[18]['lower_1e33']>1455800
    assert data[24]['lower_1e33']>3798200
    assert (x-Q(1,2**422))**2/2>Q(3798,10**30)
    assert (x-Q(1,2**45))**2/2>Q(17249,10**31)
    return dict(rho=str(rho),h=str(h),g=str(g),x=str(x),c=str(c),samples=9*65,
                old='Z421',new_exact_conditionals=data,production_chain=False)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
