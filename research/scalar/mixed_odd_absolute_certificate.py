"""Exact rational certificates for a full four-dimensional Wilson step."""
from fractions import Fraction as Fr
from math import gcd


def dyadic(x, up=False):
    scaled = (1<<96)*x
    integer = -(-scaled.numerator//scaled.denominator) if up else scaled.numerator//scaled.denominator
    return Fr(integer,1<<96)


def sphere(x, cut=40):
    # Z(x)=2 I_1(x)/x and Z'(x) have positive power series.
    z, derivative, term = Fr(1), Fr(0), Fr(1)
    for j in range(1,cut+1):
        term *= x*x/(4*j*(j+1))
        z += term
        derivative += 2*j*term/x
    i = cut+1
    first = term*x*x/(4*i*(i+1))
    rz = x*x/(4*(i+1)*(i+2))
    rd = x*x/(4*i*(i+2))
    assert 0 < rz < 1 and 0 < rd < 1
    return (dyadic(z), dyadic(z+first/(1-rz),True),
            dyadic(derivative), dyadic(derivative+2*i*first/(x*(1-rd)),True))


def exp_upper(x, cut=64):
    term, total = Fr(1), Fr(1)
    for i in range(1,cut+1):
        term *= x/i
        total += term
    ratio = x/(cut+2)
    assert 0 <= ratio < 1
    return dyadic(total+term*x/((cut+1)*(1-ratio)),True)


def verify(side, shift, beta_string, coefficient, exponent):
    beta, vol = Fr(beta_string), side**3
    edges, lines = 3*vol, side**2
    zlo,zhi,dlo,dhi = sphere(beta)
    lambda_low, lambda_high = dyadic(dlo/zhi), dyadic(dhi/zlo,True)
    high_zlo,_,_,high_dhi = sphere(4*beta)
    mean_high = dyadic(high_dhi/high_zlo,True)
    cov_low = dyadic(1-mean_high**2-3*mean_high/(4*beta))
    assert cov_low > 0
    electro_upper = sphere(edges*beta/(vol-1))[1]**(vol-1)
    twist_cost = exp_upper(dyadic(beta*lines*lambda_high**(side-1),True))
    electro_lower = max(Fr(1), zlo**(vol-lines)/twist_cost)
    rho = electro_lower/electro_upper
    assert 0 < rho < 1
    order = side//gcd(side,shift)
    group_factor = Fr(1) if order==2 else Fr(9,16)
    floor = ((4*rho/(1+rho)**2) * (electro_lower*zlo**edges/electro_upper**2)**2
             * lambda_low**8 * cov_low**4 * group_factor)
    target = Fr(coefficient,10**exponent)
    assert floor > target
    print(f"L={side}, beta={beta_string}, absolute loss > {coefficient}e-{exponent}")


if __name__ == "__main__":
    for row in ((2,1,"2.299188",8,66),(2,1,"2.510363",8,73),
                (5,1,"2.299188",1,752),(6,2,"2.510363",1,1437)):
        verify(*row)
