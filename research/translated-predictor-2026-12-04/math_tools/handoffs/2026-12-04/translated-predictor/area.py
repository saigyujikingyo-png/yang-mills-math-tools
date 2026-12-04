"""Certified lower bounds from the normalized orbit likelihood, with rational Bessel tails."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, floor, log
from sympy import integer_nthroot

BETA=F(574797,250000)
UNIT=10**75


def outward(x):
    n=x.numerator*UNIT//x.denominator
    return F(n,UNIT),F(n+1,UNIT)


@lru_cache(None)
def coefficient(r,d):
    # SU(2), dimension d. The character coefficient divided by d is 2 I_d(r)/r.
    term=(r/2)**(d-1)/factorial(d)
    value=term
    for j in range(1,111):
        term*=r*r/(4*j*(j+d))
        value+=term
    ratio=r*r/(4*111*(111+d))
    assert ratio<1
    return outward(value)[0],outward(value+term*ratio/(1-ratio))[1]


def torus(n,r):
    pieces=[coefficient(r,d) for d in range(1,49)]
    lo=sum(x**n for x,_ in pieces)
    hi=sum(x**n for _,x in pieces)
    ratio=r/(2*50)
    assert 0<ratio<1
    return lo,hi+coefficient(r,49)[1]**n/(1-ratio**n)


def bracket(x,power=10):
    # Seven significant decimal digits on the root of a positive rational, even below binary64.
    estimate=(log(x.numerator)-log(x.denominator))/(log(10)*power)
    exponent=floor(estimate)-6
    factor=F(10)**exponent
    z=x/factor**power
    n=int(integer_nthroot(z.numerator//z.denominator,power)[0])
    assert (n*factor)**power<=x<((n+1)*factor)**power
    return {"lower_integer":n,"upper_integer":n+1,"decimal_exponent":exponent}


def report():
    out=[]
    for l,c in ((4,F(76930,10**12)),(6,F(22097,10**12))):
        n=l*l
        dlo,dhi=torus(n,BETA); hlo,hhi=torus(n,20*BETA)
        zlo,zhi=coefficient(F(80,19)*BETA,1)
        # For two independent time sheets after exterior conditioning, epsilon^10.
        lo=dlo**20/(hhi*zhi**(38*n))
        hi=dhi**20/(hlo*zlo**(38*n))
        assert 0<lo<hi<1
        lower=bracket((4*c/3)**10*lo);upper=bracket((4*c/3)**10*hi)
        assert lower["decimal_exponent"]==upper["decimal_exponent"]
        guaranteed=(F(736,100)*F(10)**-186 if l==4 else F(497,100)*F(10)**-409)
        assert guaranteed**10<(4*c/3)**10*lo
        out.append(dict(side=l,minorant=bracket(lo),two_sheets=2,old_to_full_prefactor=str(c),
                        translated_three_V_over_D_floor=lower,formula_upper=upper,
                        V_over_N_floor=bracket(lo/3**10)))
    return out


if __name__=="__main__":
    import json
    print(json.dumps(report(),indent=2))
