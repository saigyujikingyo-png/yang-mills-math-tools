"""Conservative arithmetic bounds for the SU(2) heat-bath series and the full reader."""
from fractions import Fraction as F
from math import prod, factorial

def run():
    beta=F(2299188,1000000)
    # Every omitted character coefficient times its sup norm is bounded this way.
    j=23
    first=(j+1)*(beta/2)**(j-2)/factorial(j-2)
    quotient=(beta/2)*F(j+2,(j+1)*(j-1))
    assert quotient<F(3,50)
    tail=first/(1-quotient)
    # |R_i-R'_i| <= product of (r/[2(k+1)])^2 times the last error <= 1.
    r=5*beta
    elementary=prod(max(F(1),(r/(2*(i+1)))**2) for i in range(1,24))
    elementary*=prod((r/(2*(i+1)))**2 for i in range(24,57))
    mode_error=24*3**23*elementary # both individual adjacent ratios <=3
    assert mode_error<F(1,10**37)
    # Each product is within 4*2^3 times one mode error from the true product.
    # Centre factors also come from the finite continued fraction.
    scalar_error=10000000*mode_error
    assert 2*(tail+scalar_error)/F(9,1000)<F(1,10**13)
    # e^(2 beta) < 100 by e^(23/5) < 100, using the exponential series.
    x=F(23,5)
    z=sum((x**i/factorial(i) for i in range(31)),F(0))+x**31/factorial(31)/(1-x/32)
    assert z<100 and 2*beta<x
    abs_err=F(1819,10**10)
    size=4
    qnorm2=(F(64,25)*size)**2
    d_max=4*size**3*F(301,256)**2
    frac=abs_err**2/(qnorm2*d_max)
    return dict(character_ratio_error_bound=float(2*(tail+scalar_error)/F(9,1000)),
            working_response_floor=float(abs_err),full_J_relative_floor=float(frac),
            full_J_absolute_floor=float(abs_err**2/qnorm2),uniform_quotient=float(quotient))
if __name__=='__main__':print(run())
