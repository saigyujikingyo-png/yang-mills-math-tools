"""Sharp lower support for the folded fifth Wilson time at fixed second and third times."""
import argparse
from fractions import Fraction as F
import json


def d(u):
    return u**4-4*u*u+2


def p(u):
    return u**3-3*u


def tangent(t):
    if t<2:
        raise ValueError("The folded spectral coordinate must be at least two")
    h=t**6-5*t**4+6*t*t+6
    return (3*t**4-4*t*t-2)/h, -2*t**3/h


def floor_for_ratio(ratio):
    """Enclose min W5/W2 at specified ratio W3/W2 on the closed paired cone."""
    if not 0<ratio<=1:
        raise ValueError("Expected 0 < W3/W2 <= 1")
    low,high=F(2),F(3)
    while p(high)>ratio*d(high):
        high*=2
    for _ in range(55):
        middle=(low+high)/2
        if p(middle)>ratio*d(middle):
            low=middle
        else:
            high=middle
    return low,high,high/d(high),low/d(low)


def report():
    a,b=tangent(F(19,8))
    assert (a,b)==(F(18582720,15787961),-F(7023616,15787961))
    central=a/72+b/40
    low,high,lo,hi=floor_for_ratio(F(5,9))
    assert central<lo/40<=hi/40
    # The vacuum one-way kernel lacks the reflected exponential.
    x=F(5,9)
    vacuum=x**5-a*x**3-b*x**2
    assert vacuum<0 and F(1,40)<F(1,4)<1/high
    return {"tangent_parameter":"19/8","W3_coefficient":str(a),"W2_coefficient":str(b),
            "calibrated_rational_lower":str(central),"calibrated_optimal_bracket":[str(lo/40),str(hi/40)],
            "folded_frequency_bracket":[str(low),str(high)],
            "positive_vacuum_atom_breaks_the_folded_row":str(vacuum)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--W3-over-W2",type=F)
    args=parser.parse_args()
    if args.W3_over_W2 is None:
        print(json.dumps(report(),indent=2))
    else:
        _,_,lo,hi=floor_for_ratio(args.W3_over_W2)
        print(json.dumps({"W5_over_W2_floor_interval":[str(lo),str(hi)]}))
