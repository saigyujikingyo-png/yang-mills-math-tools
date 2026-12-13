"""An integer-certificate check of the beta-map filter, plus independent complex checks."""
from fractions import Fraction as F
from math import isqrt
from cmath import sqrt as csqrt, asin, cosh, exp
import math


def root(x,k):
    x=F(x)
    d=10**35
    val=x.numerator*d**k//x.denominator
    if k==2:
        p=isqrt(val)
    else:
        lo,hi=0,d
        while hi**k<=val:
            hi*=2
        while hi-lo>1:
            mid=(lo+hi)//2
            if mid**k<=val:
                lo=mid
            else:
                hi=mid
        p=lo
    a,b=F(p,d),F(p+1,d)
    assert a**k<=x<b**k
    return a,b


def pi_range():
    def term(x):
        # Alternating arctangent 0<x<1.
        s=sum((-1)**n*x**(2*n+1)/(2*n+1) for n in range(24))
        return s,s+x**49/49
    a,b=term(F(1,5))
    c,d=term(F(1,239))
    return 16*a-4*d,16*b-4*c


def abel(x,alpha,nu):
    """The integral of t^(alpha−1) (1−xt)^(-nu) from zero to one."""
    x,alpha,nu=map(F,(x,alpha,nu))
    assert 0<x<1 and 0<alpha<1 and 0<nu<1
    coef,lo=F(1),F(0)
    n=140
    for j in range(n):
        lo+=coef/(j+alpha)
        coef*=x*(nu+j)/(j+1)
    return lo,lo+coef/((n+alpha)*(1-x))


def certificate():
    # B_0 at 1/3 via both convergent halves.
    b=F("1.9374")
    half=F(1,2)
    plu,phi=pi_range()
    assert F("3.141592653589793")<plu<phi<F("3.141592653589794")
    a1,a2=abel(half,F(1,3),half)
    c1,c2=abel(half,half,F(2,3))
    p,q=root(half,3)
    r,s=root(half,2)
    blo=a1*p+c1*r
    bhi=a2*q+c2*s
    tlo=(plu/bhi)**3
    thi=(phi/blo)**3
    hlo=(blo/phi)**4/3
    hhi=(bhi/plu)**4/3
    assert F('1.071')<hlo<hhi<F('1.072')
    assert 2 < b*hlo < b*hhi < 3
    v=F(6423,10000)
    lo,hi=abel(v,F(1,3),half)
    zlo=b*v*lo/(3*phi*thi)
    zhi=b*v*hi/(3*plu*tlo)
    # asin(sqrt(v))=sqrt(v) integral_(0,1) (1-v*x^2)^(-1/2) dx
    _,asin_int=abel(v,half,half)
    sqrt_hi=root(v,2)[1]
    gain=(4*tlo/sqrt_hi-1)*zlo - b*sqrt_hi*asin_int/plu
    assert zlo>F('1.06279') and zhi<F('1.063')
    assert gain>F('.00015')
    assert gain/(2*zhi)>F('.00006')
    assert F(1,2)*b*hlo-b*F('.26')>F('.06252')
    assert F('1.26')**3>2
    return float(blo),float(tlo),float(hlo),float(zlo),float(gain)


def powers():
    # Modular, Fejer and direction estimates. Keep strict margins.
    delta=F(1,16)
    big,small=F('0.000001'),F(1,10**12)
    assert 1+2*(1+delta)+288*big<F('3.126')
    assert (1+delta)/2 + 128*big <1
    assert 3+delta+256*big<F('3.0628')<2*F('1.532')
    assert delta+32*big<F('.0626') and 3*F('.0626')<F('.188')
    assert 32*10**6*small<F('.0001')
    assert (2*10**6-1)*big>1+delta
    assert F('3.0628')-2*F('1.032')<=F('.9988')
    assert F('.9999')-F('.1252')>F('.8746')>F('1.032')-F('.159')
    assert F('1.063')*2 > F('3.0628')+1+delta-2
    assert F('.249')-delta>F('.181')
    assert F('.37')-F('.188')>F('.181')
    assert 2-2*F('.37')-F('1.063')>=F('.197')
    # log(2) > 69/100 from the first two terms of 2 atanh(1/3).
    assert 2*(F(1,3)+F(1,81))>F('.69')
    assert 11*F('.04')*F('.69')-delta>F('.238')
    a=F('.7')
    assert 1+a+a*a/2+a**3/6>2
    assert F('.4')-3*a*F('.04')-delta>F('.238')
    assert 2-2*(F('.12')+F('.159'))-F('1.063')>F('.055')
    assert F('.12')-delta>F('.055')
    assert F('.18')-3*F('.004')>F('.16')
    assert (8*4*3*2**180) < F('.0039')*2**200
    assert 180*F('.69')*F('.0039')-delta>F('.16')
    assert F('.16')-2*F('.07')>F('.019')>32*big
    assert F('.07')-F('.0626')==F('.0074')
    # d=2 and 3.
    p=F('1.06251')
    assert 3*F('.99998')-p>F('1.9374')
    assert 2*F('.99998')-p>F('.9374')
    h0=F('24.99999')
    c=F('.9374')
    assert 9**100 < 10**99 and F('.97')**100<F('.1')
    assert 8*c>F('7.4') and (F('7.4')+c)**2<4*F('.97')*h0*c
    assert F('4.5')*F(22,14)+F('.001')<F('7.4')
    assert all(F('4.5')**2*2*x/25>(x+F('.001'))**2 for x in (F(1,2),p))
    assert 1+3*F('.3333')-2*F('.99')>0


def numerical():
    # These checks are diagnostics; all endpoint signs above use rationals.
    import numpy as np
    import mpmath as mp
    _,t,h,_,_=certificate()
    b=1.9374
    def mapping(v):
        with mp.workdps(30):
            return complex(b/(mp.pi*t)*v*mp.hyp2f1(mp.mpf(1)/3,mp.mpf(1)/2,mp.mpf(4)/3,v))
    def zf(v):
        z=mapping(v)
        s=csqrt(v)
        return z,4*t*z/s-2*b/math.pi*asin(s)
    tol_slope=tol_boundary=0.
    for rr in (.15,.67,1.2,3.,50.,300.):
        for a in np.linspace(.1,math.pi-.01,111):
            v=rr*exp(1j*a)
            e=1e-5*rr
            u,w=zf(v-e)
            x,y=zf(v+e)
            err=abs((y-w)/(x-u)-t/csqrt(v))
            tol_slope=max(err,tol_slope)
            assert u.imag>0 and x.imag>0 and err<2e-6
    for x in np.geomspace(1.00001,1e4,180):
        z,f=zf(x+1e-10j)
        S=b*h*x**(2/3)
        d=b*(4/3*(3*S/b)**.25-1)
        err=max(abs(z.real-S),abs(f.real-d))
        tol_boundary=max(err,tol_boundary)
        assert z.imag>0 and err<1.e-6
    # Cauchy inversion of the even function around an interior loop.
    # Check each side of the square-root branch cut.
    n=512
    loop=[]
    for j in range(n):
        v=.74*exp(2j*math.pi*(j+.5)/n)
        z,f=zf(v)
        dzv=2/3*z+b/(3*math.pi*t)*v/csqrt(1-v)
        loop.append((z,f,dzv))
    worst=0.
    for left in (-.35,-.01,.002,.05,.2,.5):
        z0,f0=zf(left+0j)
        L=2.7
        target=(1+cosh(L*f0))/(1-z0/3)**2
        total=0j
        for z,f,dzv in loop:
            total+=dzv/(z-z0)*(1+cosh(L*f))/(1-z/3)**2/n
        err=abs(total-target)
        worst=max(worst,err)
        assert err<1e-9
    return tol_slope,tol_boundary,worst


def run():
    print("B0,t0,H,z*,gain (exact rational bounds checked)",certificate())
    powers()
    print("complex diagnostics (slope, boundary, Cauchy)",numerical())


if __name__=="__main__":
    run()
