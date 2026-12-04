"""Geometric band bounds and exact four-dimensional massless stress control."""
from fractions import Fraction as F
from math import exp, expm1, isfinite, log, sqrt

def quotient(t,h=1,b=1):
    def second(z2):
        return sum(a*F(1,((t+k*b)**2+z2)**4) for k,a in enumerate((1,-2,1)))
    return second(2*h*t+h*h)/second(0)

def weight_bounds(t,h,b,energy,ratio):
    if not all(map(isfinite,(t,h,b,energy,ratio))) or min(h,b,energy,ratio)<=0 or t<=h:
        raise ValueError("require finite inputs, positive h,b,E and ratio, and t>h")
    z2=2*h*t+h*h
    low=1-4*z2/(3*(t*t+z2))
    high=1-z2/((t+2*b)**2+z2)
    last=z2/(sqrt((t+2*b)**2+z2)+(t+2*b))
    k=exp(-last*energy)
    log_upper=h*energy+log(ratio)-log(low)
    return max(0.,(ratio/high-k)/(-expm1(-last*energy))),exp(min(0.,log_upper))

def run():
    import sympy as sp
    t=sp.symbols('t')
    def second(z):
        return sum(a/((t+i)**2+z)**4 for i,a in enumerate((1,-2,1)))
    frac=sp.cancel(second(2*t+1)/second(0))
    a,b=[sp.Poly(x,t,domain=sp.ZZ) for x in sp.fraction(frac)]
    assert a.degree()==b.degree()==26 and a.LC()==b.LC()==36
    assert (b-a).degree()==25 and (b-a).LC()==440
    assert all(x>0 for x in b.shift(1).all_coeffs())
    assert min((4*a-3*b).shift(41).all_coeffs())==36
    assert all(quotient(n)<F(3,4) for n in range(1,41))
    from scipy.special import gammainc
    tested=0
    for n in (2,3,5,15,40,41,110):
        for e in (.01,.125,.5,1.):
            total=0.
            for k,coef in enumerate((1,-2,1)):
                total+=coef*gammainc(8,(n+k)*e)/(n+k)**8
            total/=sum(coef/(n+k)**8 for k,coef in enumerate((1,-2,1)))
            lo,hi=weight_bounds(n,1,1,e,float(quotient(n)))
            assert lo-5e-11<=total<=hi+5e-11
            tested+=1
    return dict(last_false=40,q40=float(quotient(40)),q41=float(quotient(41)),
                asymptotic_coefficient=str(F(440,36)),band_cases=tested)
if __name__=='__main__':
    print(run())
