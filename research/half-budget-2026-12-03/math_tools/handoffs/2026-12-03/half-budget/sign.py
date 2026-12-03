"""Order 100 audit and the weighted 192-mode conditional correction."""
from fractions import Fraction as F
from math import isqrt
import json


def zupper(s):
    t=F(1)
    z=t
    for i in range(1,55):
        t*=s*s/(4*i*(i+1))
        z+=t
    ratio=s*s/(4*55*56)
    assert ratio<1
    return z+t*ratio/(1-ratio)


def coshhalf():
    s=t=F(1)
    for j in range(1,8):
        t/=4*(2*j-1)*(2*j)
        s+=t
    return s+t/F(4*15*16-1)


def upperroot(x):
    return isqrt(x.numerator//x.denominator)+1


def main():
    # m multiple of two. The signed half integral equals m/(m^2-1).
    m=100
    assert -F(1,2)*(F((-1)**49,99)-F((-1)**50,101))==F(m,m*m-1)
    assert 8*F(1,1024)*3**16*F(1,64)**99*F(64,63)<F(1,10**160)
    assert F(1,1024*3**16)*(F(100,9999)-F(4,4095))>F(1,10**13)
    assert F(257,256)*(F(11,4))*(F(16,15))<4  # e^1 and e^(1/16)
    K=32
    l=F(1,32)
    S=F(3,32*K)
    modes=list(range(4*K,16*K,2))
    assert coshhalf()<F(8,7)
    assert F(1,7)+F(8,7)*17*l**2<F(1,5)
    assert F(8,7)*F(11,7)<2
    for m in modes:
        j=m//2
        assert F((-1)**(j+1),2)*(F((-1)**(j-1),m-1)-F((-1)**j,m+1))==F(m,m*m-1)
    assert sum(F(1,m*m) for m in modes)>S
    dk=4*l*3**28*F(16,15)*sum(F(1,m*16**(m-1)) for m in modes)
    assert dk<F(1,10**142)
    table=[]
    for beta,s,den,u,g in [(F('2.299188'),F('13.8'),24000,14311,48),
                           (F('2.510363'),F('15.07'),75000,25299,15)]:
        assert 6*beta<s<16
        z=zupper(s)
        d0=F(1,den)
        assert F(7,11)/z>d0
        h=F(8,5)*l*d0*S
        assert upperroot(2/(F(8,5)**2*l*d0*S))==u
        e=F(1,10**142)/h
        low=((1-e)/10**125-3*e)/(1+u)
        assert low>0 and low**2>F(g,10**260)
        table.append(dict(beta=str(beta),Z_lt=int(z)+1,d0=str(d0),response=str(h),
                          cost_factor_lt=u,variance_lower_unit_1e_260=g))
    print(json.dumps(dict(old_order=100,orders=[modes[0],modes[-1]],count=len(modes),
                          leak_below='1e-142',production=table),indent=2))


if __name__=='__main__':main()
