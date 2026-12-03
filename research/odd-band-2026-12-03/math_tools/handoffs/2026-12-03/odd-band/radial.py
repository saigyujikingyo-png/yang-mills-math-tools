"""Sharp scalar harmonic small-ball constant, using only nonnegative rational series."""
from fractions import Fraction as F
from math import comb, factorial, ceil, floor
import argparse
import json


def interval(beta, R, K=48, L=64):
    """P(|G|^2<=R). Beta and R are exact. K, L control two independent tails."""
    beta,R=F(beta),F(R)
    if beta<=0 or R<=0 or K<0 or L<0:
        raise ValueError("require positive arguments and nonnegative series orders")
    X=R/2
    K=max(K,ceil(8*beta)+32)
    L=max(L,ceil(2*X),K+8)
    # exp(-X) by inverting a positive series.
    total=sum(X**i/factorial(i) for i in range(L+1))
    high=total+(X**(L+1)/factorial(L+1))/(1-X/(L+2))
    lo=hi=den=F(0)
    w=F(1)
    partial=1+X
    for k in range(K+1):
        assert w==(beta/2)**k*comb(2*k+2,k+1)/((k+2)*factorial(k))
        lo+=w*max(0,1-partial/total)
        hi+=w*min(1,1-partial/high)
        den+=w
        w*=beta*(2*k+3)/((k+3)*(k+1))
        partial+=X**(k+2)/factorial(k+2)
    assert high>partial
    tail=w/(1-2*beta/(K+2))
    return lo/(den+tail),min(1,(hi+tail)/den)


def report(beta,R):
    lo,hi=interval(beta,R)
    assert lo<=hi
    return dict(beta=str(beta),R=str(R),lo_e14=floor(lo*10**14),hi_e14=ceil(hi*10**14),
                path_base_upper_e10=ceil(5*hi*10**10),
                root_cluster_upper_base_e10=ceil((1+5*hi)**5/6*10**10))


def test():
    points=[]
    for b in [F(2299188,10**6), F(2510363,10**6), F(2), F(4), F(8), F(16)]:
        a,c=interval(b,b)
        x,y=interval(b,b,ceil(8*b)+48,90)
        assert a<=x<=y<=c and c-a<F(1,10**22)
        assert c<F(1,20)
        points.append(report(b,b))
    assert points[0]['hi_e14']<38319714*10**5 and points[1]['hi_e14']<35930250*10**5
    assert max(item['root_cluster_upper_base_e10'] for item in points[:2])<41*10**8
    for k in range(41):
        s=sum(F(1,factorial(i)*factorial(i+1)*factorial(k-i)*factorial(k-i+1))
              for i in range(k+1))
        assert s*factorial(k+1)==F(comb(2*k+2,k+1),(k+2)*factorial(k))
    return dict(points=points,convolutions=41,domain="one mirrored Gaussian cut")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--ball',nargs=2,metavar=('BETA','R'))
    args=cli.parse_args()
    print(json.dumps(report(*map(F,args.ball)) if args.ball else test(),indent=2))
