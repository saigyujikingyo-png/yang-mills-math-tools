"""Exact constants in the four probes and narrow aperture. Quadrature is diagnostic."""
from fractions import Fraction as F
from math import factorial as fac,prod,sqrt,exp,erf,pi
from scipy.special import eval_genlaguerre,gamma
from scipy.integrate import quad
import json
def main():
    v=F(2944,10**5)
    assert (17-v)**2 < 288
    A=lambda k: prod(F(5+2*i,2*i+2) for i in range(k))
    assert A(5)/A(4)==F(13,10)
    rem=A(4)*v**4/(1-F(13,10)*v)
    # exp(18) lower, sqrt(18) upper, sqrt(pi) lower
    e=sum(F(18**j,fac(j)) for j in range(61))
    assert F(42427,10000)**2>18 and F(1772,1000)**2<F(3141,1000)
    tail=18*F(42427,10000)/(e*F(11,12)*F(3,4)*F(1772,1000))
    assert tail<F(1,10**6) and tail+rem<F(806,10**8)
    assert F(8,9)**5>F(863,1000)**4
    loss=F(836,10**8)/F(863,1000)
    assert loss<F(1,10**5)
    jensen=32*(F(4,9)*F(61,64))**4
    assert jensen>1 and 1-F(1,2)*F(9,32)/3==F(61,64)
    worst=0.
    for i in range(21):
        t=1+i/20;z=(sqrt(2)-t)/(sqrt(2)+t)
        for k in range(4):
            c=sqrt(2)/t
            val=quad(lambda x:x**1.5*exp(-x*(1+c)/2)*eval_genlaguerre(k,1.5,x),
                  0,160,epsabs=5.e-13,epsrel=5.e-13,limit=120)[0]
            val*=c**1.25/gamma(2.5)/sqrt(float(A(k)))
            exact=(1-z*z)**1.25*sqrt(float(A(k)))*z**k
            worst=max(worst,abs(val-exact))
    assert worst<1.e-10
    for t in range(101):
        v=(3+t/100)/3
        for i in range(1,61):
            b=1.5*i/60/(2*sqrt(2))
            assert (2*v-1)**1.25/v**2.5*erf(b*sqrt(v))>=erf(b)-1.e-13
    print(json.dumps(dict(gamma_bound=float(tail),laguerre_bound=float(rem),
          upper_loss=float(loss),jensen_fourth=str(jensen),radial_checks=84,
          quadrature_tol=1.e-10,aperture_checks=6060,physical_bound=False),indent=2))
if __name__=='__main__':main()
