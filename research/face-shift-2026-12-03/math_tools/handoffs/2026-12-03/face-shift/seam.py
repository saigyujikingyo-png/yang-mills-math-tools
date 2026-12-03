"""One-sided rational inverse of the absolute chord envelope. No Wilson data fitting."""
from fractions import Fraction as F
from math import ceil,exp,log,pi
from cut import exp_up
import argparse,json

def atan_recip(k,n):
    return sum((F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n)),F(0))
pi_lo=16*atan_recip(5,14)-4*atan_recip(239,5)
pi_hi=16*atan_recip(5,15)-4*atan_recip(239,6)
assert F(314159265358979,10**14)<pi_lo<pi_hi<F(314159265358980,10**14)

def bound(d,l):
    assert 0<=d<=100 and 1<=l<=256
    # At the limiting Gaussian every cosine moment is positive.
    n=F(4)
    unit=10**38
    for j in range(1,l+1):
        x=d*j*j/2
        if x>90:break
        den=exp_up(x,unit)
        lower=F((unit*den.denominator)//den.numerator,unit)
        n-=8*lower/(4*j*j-1)
    return n/pi_lo

def certify(eta,s=F(1),l=32,precision=10**8):
    if eta<=0 or s<=0 or eta*pi_hi>=4:raise ValueError('positive s and 0<eta<4/pi needed')
    lo,hi=0,100*precision
    if bound(F(0),l)>=eta:raise ValueError('increase the prefix length')
    while lo+1<hi:
        t=(lo+hi)//2
        if bound(F(t,precision),l)<eta:lo=t
        else:hi=t
    d=F(lo,precision)
    b=bound(d,l)
    assert b<eta
    return dict(eta=str(eta),s=str(s),terms=l,d_lower=str(d),gap_lower=str(d/(s*s)),
                G_upper_ceil_1e12=ceil(b*10**12),
                first_moment_floor_1e12=int(pi_lo*eta**2/(2*s*s)*10**12))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eta',type=F)
    p.add_argument('--s',type=F,default=F(1))
    p.add_argument('--terms',type=int,default=32)
    a=p.parse_args()
    print(json.dumps(certify(a.eta,a.s,a.terms),indent=2))
