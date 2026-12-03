"""Rational enclosure of the conditional bound Delta*s^2 for fixed p and odd order."""
from fractions import Fraction as Q
from math import prod
import json
import argparse
from even import pi_bounds,one

def compare(v,r,p):
    """Sign of G_r(sqrt(8v))-p. Taylor with integral remainder, no floating CDF."""
    assert v>=0 and p>Q(1,2)
    norm=prod(range(1,2*r,2))
    for n in (18,38,78,158,318):
        pl,ph=pi_bounds(n//3+2)
        a=1
        high=Q(0)
        for j in range(n+1):
            high+=a/Q(2*r+2*j+1)
            a*=(-4*v)/(j+1)
        low=max(Q(0),high+a/Q(2*r+2*n+3))
        assert high>=low
        fac=(8*v)**(2*r+1)/(2*norm**2)
        if fac*high**2 < pl*(p-Q(1,2))**2:return -1
        if fac*low**2 > ph*(p-Q(1,2))**2:return 1
    raise ArithmeticError('Increase quadrature order to separate this rational test.')

def bracket(r,p,digits):
    if (r==0 and p<=one(10)) or p<=Q(1,2):
        return dict(order=r,share=str(p),conclusion='no positive lower bound from this gate')
    scale=10**digits
    a,b=0,scale
    while compare(Q(b,scale),r,p)<0:
        a,b=b,2*b
    while b>a+1:
        k=(a+b)//2
        if compare(Q(k,scale),r,p)<0:a=k
        else:b=k
    assert compare(Q(a,scale),r,p)<0<compare(Q(b,scale),r,p)
    return dict(order=r,share=str(p),strict_bound_Delta_times_s_squared=str(Q(a,scale)),
                upper_on_inverted_threshold_only=str(Q(b,scale)),conditional=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,help='0 for the original eighth derivative, or a fixed positive odd stencil order')
    parser.add_argument('--share',type=Q)
    parser.add_argument('--digits',type=int,default=6)
    a=parser.parse_args()
    if a.order is not None or a.share is not None:
        if (a.order is None or a.order<0 or (a.order>0 and a.order%2==0) or
            a.share is None or not 0<a.share<1 or not 1<=a.digits<=12):
            parser.error('Use order 0 or positive odd, share in (0,1), and digits from 1 to 12.')
        print(json.dumps(bracket(a.order,a.share,a.digits),sort_keys=True))
        return
    rows=[bracket(r,p,6) for r in [0,1,3,5] for p in [Q(1,2),Q(11,20),Q(3,5),Q(3,4),Q(9,10)]]
    assert compare(Q(3541,10000),3,Q(11,20))<0
    assert compare(Q(73,1000),1,Q(11,20))<0
    assert 'conclusion' in bracket(0,one(10),6)
    print(json.dumps(dict(rows=rows),sort_keys=True))

if __name__=='__main__':main()
