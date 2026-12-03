"""Rational certificate from a simultaneous single-edge lower and mixed-pair upper.
Inputs are exact fractions or decimals. No independence or statistical event is inferred.
"""
from fractions import Fraction as F
import argparse,json,math

def bound(c,L,pair,N,d,m,r=None,eta=F(1,4)):
    c,L,pair,N,eta=map(F,(c,L,pair,N,eta))
    if not (0<c<=1 and L>=0 and pair>=0 and N>0 and d>0 and m>0 and 0<=eta<=1):
        raise ValueError("Need positive c <= 1, N,d,m, nonnegative L and pair, eta in [0,1]")
    ell=c*L/N
    p=pair/N
    if r is None:
        r=min(m,max(1,(2*p/ell).__ceil__())) if ell else 1
    if not 1<=r<=m:raise ValueError("Require 1 <= r <= m")
    W=max(ell/m,2*(ell-p/r)/(r+1))
    sd=(F(d**d,(d+1)**(d+1)) if d<=512 else
        1/((d+1)*sum(F(math.comb(d,j),d**j) for j in range(13))))
    required=ell*max(F(0),ell/sd-1)/2
    feasible=(W<=sd and p>=required and ell<=m*sd)
    return dict(r=r,compatible_with_smoothing=feasible,normalized_W_lower=W,
                physical_loss_lower=2*d*W,physical_target=eta,
                certified=feasible and 2*d*W>=eta,order_loss_over_Nplus_upper=p/(2*r-1),
                order_loss_over_Nplus_lower=max(F(0),ell-r*sd),
                necessary_pair_over_Nplus_lower=required,
                maximum_pair_for_r_line_over_Nplus=r*(ell-eta*(r+1)/(4*d)))
def check():
    count=0
    for m in (1,2,4,7,15):
        for i in range(1,13):
            for j in range(12):
                c=F(2,5);L=F(i,32);p=F(j,17)
                v=bound(c,L,p,1,4,m)
                best=max(bound(c,L,p,1,4,m,k)['normalized_W_lower'] for k in range(1,m+1))
                assert v['normalized_W_lower']==best
                count+=1
    assert bound(1,F(1,16),0,1,2,4)["certified"]
    assert not bound(1,1,0,1,4,10)["compatible_with_smoothing"]
    return count
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("c","single-lower","pair-upper","norm-upper"):
        ap.add_argument("--"+name,type=F,required=True)
    for name in ("d","m","r"):
        ap.add_argument("--"+name,type=int,required=name!="r")
    ap.add_argument("--eta",type=F,default=F(1,4))
    a=ap.parse_args()
    out=bound(a.c,a.single_lower,a.pair_upper,a.norm_upper,a.d,a.m,a.r,a.eta)
    print(json.dumps(out,default=str,indent=2))
