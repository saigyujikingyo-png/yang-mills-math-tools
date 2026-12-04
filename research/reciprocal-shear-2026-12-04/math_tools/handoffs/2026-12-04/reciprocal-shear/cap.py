"""Compute outward bounds on the sharp finite-circle W2 and W0 suprema."""
import argparse
from fractions import Fraction as F
import json

from algebra import folded


def sharp_cap(n, contact, separated, bits=48):
    if n%2 or n<8 or not separated or bits<1:
        raise ValueError("an even period >=8, a separated upper bound and positive precision are required")
    if contact<0 or any(j<2 or j>n//4 or s<0 for j,s in separated.items()):
        raise ValueError("use nonnegative upper bounds and even lags 4 through N/2")
    if contact==0:
        value=min(separated.values())
        return {k:(value,value) for k in ("W0","W2")}
    if min(separated.values())==0:
        # Closure includes s=0, i.e. a positive semidefinite transfer.
        return {"W0":(contact,contact),"W2":(F(0),F(0))}
    low,high=F(0),F(1)
    def excess(s):
        forward=(1-s**2)*(1-s**(n-2))
        return max(contact*(s**(2*j)+s**(n-2*j))-upper*forward
                   for j,upper in separated.items())
    while high==1 or high-low>F(1,2**bits):
        mid=(low+high)/2
        error=excess(mid)
        if error==0:
            low=high=mid
            break
        if error>0:
            high=mid
        else:
            low=mid
    def endpoints(s):
        x=folded(s,n,2)
        return contact/(1-x),contact*x/(1-x)
    lower,upper=endpoints(low),endpoints(high)
    return {"W0":(lower[0],upper[0]),"W2":(lower[1],upper[1]),
            "extremizing_s":(low,high)}


def outward_decimal(x,upper,places=15):
    den=10**places
    scaled=x*den
    a=-((-scaled.numerator)//scaled.denominator) if upper else scaled.numerator//scaled.denominator
    return f"{a//den}.{a%den:0{places}d}"


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("period",type=int)
    p.add_argument("contact",type=F,help="upper bound for beta^2 (W0-W2)")
    p.add_argument("rows",nargs="+",help="even-lag=upper, e.g. 6=5971968/6926689")
    p.add_argument("--bits",type=int,default=48,help="bisection precision on the folded spectral point")
    args=p.parse_args()
    bounds={}
    for value in args.rows:
        lag,upper=value.split("=",1)
        lag=int(lag)
        if lag%2:
            p.error("each lag must be even")
        j=lag//2
        bounds[j]=min(F(upper),bounds.get(j,F(upper)))
    out=sharp_cap(args.period,args.contact,bounds,args.bits)
    print(json.dumps({k:[outward_decimal(lo,False),outward_decimal(hi,True)] for k,(lo,hi) in out.items()},indent=2))
