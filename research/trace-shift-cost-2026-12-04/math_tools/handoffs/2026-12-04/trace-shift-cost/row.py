"""Compile the scalar physical-shift lower bound into a signed rational row of ordinary correlators."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from math import comb

def compile_row(T, d, R, r, h, order=1, target=Q(0)):
    T,d,R,r,h,target=map(Q,(T,d,R,r,h,target))
    if not (0 < d < T and R > 0 and r > R and h > 0 and order >= 0 and target >= 0):
        raise ValueError("require T>d>0, r>R>0, h>0, nonnegative order and target")
    alpha=2*order
    K=Q((5+alpha)*(4+alpha),5)*(r*r+R*R/12)/(T*d*d)
    terms={T-d:-K,T:1/d+2*K-target,T+d:-1/d-K}
    raw=defaultdict(Q)
    for t,coeff in terms.items():
        for i in range(2*order+1):
            raw[t+i*h]+=coeff*(-1)**i*comb(2*order,i)
    return terms,{t:v for t,v in sorted(raw.items()) if v}

def interval(weights, points):
    if weights.keys()!=points.keys():raise ValueError("missing or extra observation times")
    low=high=Q(0)
    for t,v in weights.items():
        a,b=points[t]
        a,b=Q(a),Q(b)
        if a>b:raise ValueError("invalid enclosure")
        low+=min(v*a,v*b)
        high+=max(v*a,v*b)
    return low,high

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("T","step","R","r","h"):
        p.add_argument("--"+flag,type=Q,required=True)
    p.add_argument("--order",type=int,default=1)
    p.add_argument("--target",type=Q,default=Q(0))
    p.add_argument("--raw-intervals",nargs="*",metavar="TIME,LOW,HIGH",help="joint enclosures in rational units")
    a=p.parse_args()
    try:
        source,raw=compile_row(a.T,a.step,a.R,a.r,a.h,a.order,a.target)
        for name,terms in (("fixed source",source),("original scalar",raw)):
            print(name,[(str(t),str(v)) for t,v in terms.items()])
        if a.raw_intervals is not None:
            pars=[list(map(Q,z.split(","))) for z in a.raw_intervals]
            bounds={t:(x,y) for t,x,y in pars}
            if len(bounds)!=len(pars):raise ValueError("repeated measurement time")
            lo,hi=interval(raw,bounds)
            print(f"lower {lo}  upper {hi}  passes {lo>=0}")
    except (ValueError,ZeroDivisionError) as e:p.error(str(e))
if __name__=="__main__":main()
