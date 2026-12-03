"""Rational arithmetic for the shared-coin variance correction and its sharp endpoint."""
from fractions import Fraction as F
from itertools import product
import json


LO=F(6,25)
HI=F(109,200)
THETA=F(91,291)


def controls():
    a=1-HI
    split=F(3,5)
    ratio=4*LO*HI/(LO+HI)**2
    assert THETA==a/(1+a)
    assert ratio*split/(1+split)>THETA
    assert split**2<a and split*(1+a)*(split-a)<(1-split)**2
    assert LO<F("0.2402907280") and F("0.2402907280")+F(19,1000)*(16-F(1,64))<HI
    grid=(LO,F(1,3),F(1,2),HI)
    count=0
    for p1,p2,q1,q2 in product(grid,repeat=4):
        p=(p1+p2)/2
        q=(q1+q2)/2
        c=(p1*q1+p2*q2)/2
        h=p+q-c
        first=1/p-1/h
        second=1/q-1/h
        shared=c/(p*q)-1/h
        assert first>0 and second>0 and shared<=0
        assert first*second>=(THETA-shared)**2
        for left,right in ((1,1),(1,-1),(3,2),(-2,1),(0,3)):
            ht=left*left/p+right*right/q+2*c*left*right/(p*q)
            best=(left+right)**2/h
            assert ht-best>=2*THETA*abs(left*right)
            direct=F(0)
            for a1,a2 in ((p1,q1),(p2,q2)):
                for z1,z2 in product((0,1),repeat=2):
                    mass=(a1 if z1 else 1-a1)*(a2 if z2 else 1-a2)/2
                    direct+=mass*(z1*left/p+z2*right/q)**2
            assert ht==direct
            count+=1
    # Equality for a single pair of equal centered products with both rates at HI.
    assert 2/HI+2-4/(2*HI-HI**2)==2*THETA
    # The normalized wave is XY for two independent symmetric signs; each score is XY.
    return dict(grid_pairs=count,theta=str(THETA),sharp_rate=str(HI),
        two_signs={"true_D":"3/4","unjustified_diagonal_bound":"1",
                   "full_cost_bound":"2/3","union_bound":"3/4"},
        shared_future_sign={"true_response":"0","product_using_same_innovation":"1"})


if __name__=="__main__":
    print(json.dumps(controls(),indent=2))
