"""Orthogonal input cutoffs for a contractive Wilson midpoint measurement."""
import argparse
from decimal import Decimal, localcontext, ROUND_FLOOR
from fractions import Fraction as Q
import json
from math import isqrt


def sqrt_enclosure(x, digits=16):
    x = Q(x)
    if x<0:
        raise ValueError('negative radicand')
    scale = 10**digits
    n = isqrt((x.numerator*scale**2)//x.denominator)
    lower = Q(n,scale)
    return lower, lower if lower**2==x else Q(n+1,scale)


def angular_budget(eta, epsilon, digits=16):
    eta, epsilon = Q(eta), Q(epsilon)
    if not 0<=eta<=1 or not 0<=epsilon<1:
        raise ValueError('require 0 <= eta <= 1 and 0 <= epsilon < 1')
    a = sqrt_enclosure(eta*(1-epsilon**2), digits)
    b = sqrt_enclosure(1-eta, digits)
    corrected=max(0,a[0]-epsilon*b[1])**2
    old=max(0,a[0]-epsilon)**2
    with localcontext() as ctx:
        ctx.prec = 60
        def low_decimal(x):
            value=(Decimal(x.numerator)/Decimal(x.denominator)).quantize(Decimal(1).scaleb(-digits),rounding=ROUND_FLOOR)
            return format(value,'f')
        return {'lower':str(corrected),'decimal_lower':low_decimal(corrected),
                'previous_triangle_decimal_lower':low_decimal(old),
                'possible_positive_from_exact_inputs':epsilon**2<eta}


def controls():
    # Unit vectors and rank-one effects give rational equality cases on both sides of the threshold.
    circle = [(Q(1),Q(0)),(Q(0),Q(1))]
    for t in (Q(1,6),Q(1,4),Q(1,3),Q(1,2),Q(2,3),Q(3,4)):
        circle.append(((1-t*t)/(1+t*t),2*t/(1+t*t)))
    count = 0
    for c,s in circle:
        for a,b in circle:
            if s==1:
                continue
            p, q = a*a, (a*c-b*s)**2
            expected=max(0,a*c-b*s)**2
            assert Q(angular_budget(p,s)['lower'])<=expected<=q
            if a*c>=b*s:
                assert expected==q
            else:
                # Project onto the direction perpendicular to the original input.
                # Its acceptance on the retained unit input is s^2 >= p.
                assert s*s>=p and expected==0
            count+=1
    return {'rational_angle_pairs':count,'worked_example':angular_budget('1/4','12/25')}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--budget',nargs=2,metavar=('ETA_CUT','EPSILON'))
    args=parser.parse_args()
    print(json.dumps(angular_budget(*args.budget) if args.budget else controls(),indent=2))
