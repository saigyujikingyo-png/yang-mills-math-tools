"""Dirichlet propagation of physical-time residuals and interval checks on a gapless trace."""

import math
from fractions import Fraction

import mpmath as mp


def green(period,n,j,rate):
    """Inverse of 2 cosh(rate) - forward shift - backward shift, with zero endpoints."""
    if rate<=0 or not 0<n<period or not 0<j<period:
        raise ValueError("Positive rate and two interior indices required.")
    small,large=sorted((n,j))
    return (math.sinh(rate*small)*math.sinh(rate*(period-large))/
            (math.sinh(rate)*math.sinh(rate*period)))


def model_residual(n,delta,probe):
    """Certified dimensionless residual divided by the positive central correlation.

    k=1, step=1/2, t_0=1, rho_Theta(s)=s^2 ds.
    """
    if n<1 or delta<=0 or probe not in ("trace","mixed"):
        raise ValueError("An interior time, positive trial mass squared and known probe are required.")
    iv=mp.iv
    d=Fraction(delta)
    kappa=iv.sqrt(1+iv.mpf(d.numerator)/d.denominator)
    h=iv.mpf(1)/2
    t=1+n*h
    def polynomial(u):
        if probe=="mixed":
            return 2/u**2+2/u**3
        return 8/u**3+24/u**4+24/u**5
    lhs=(iv.exp(h)*polynomial(t-h)+iv.exp(-h)*polynomial(t+h))/polynomial(t)
    return lhs-iv.exp(h*kappa)-iv.exp(-h*kappa)


def first_failure(delta,probe):
    n=1
    while True:
        value=model_residual(n,delta,probe)
        if value.b<0:
            return n,float(value.a),float(value.b)
        if not value.a>0:
            raise ValueError("Increase interval precision for an ambiguous sign")
        n+=1


if __name__=="__main__":
    mp.iv.dps=40
    for delta in (Fraction(1),Fraction(1,4),Fraction(1,16)):
        for probe in ("trace","mixed"):
            print(delta,probe,*first_failure(delta,probe))
