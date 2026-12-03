"""Outward rational SU(2) character tails for conditional profiles, with no equilibrium estimate."""
from fractions import Fraction as F
from functools import lru_cache
import math,json

@lru_cache(None)
def ratio_table(b):
    # Perron recurrence I_(l+1)/I_l=x/(2(l+1)+x I_(l+2)/I_(l+1)).
    lo=F(0);hi=F(1);rows={}
    for j in range(150,0,-1):
        lo,hi=b/(2*(j+1)+b*hi),b/(2*(j+1)+b*lo)
        rows[j]=(lo,hi)
    bound=[F(1)]
    for j in range(1,101):
        v=bound[-1]*rows[j][1]
        bound.append(F(math.ceil(v*10**65),10**65))
    return bound
def tail(b,m,k):
    v=ratio_table(b)
    assert 0<=k<100 and m>0
    u=sum((j+1)**2*v[j]**m for j in range(k+1,101))
    r=F(102,101)**2*(b/204)**m
    assert r<1
    return u+101**2*v[100]**m*r/(1-r)
def row(b,n):
    size=4*n**3+2
    # For a two-sided affinity, cap the error of one cumulative profile by 1/N^4.
    K=next(k for k in range(100) if 8*tail(b,1,k)*(1+tail(b,1,k))*(size*n**4)**2<=1)
    eps=tail(b,1,K)
    assert 8*eps*(1+eps)*(size*n**4)**2<=1
    return dict(N=n,B=float(b),cut=K,real_coefficients=(K+1)*(K+2)*(2*K+3)//6,
                profile_error=float(eps),product_error_at_most='1/'+str(n**4))
def run():
    out={}
    for b in (6*F('2.299188'),6*F('2.510363')):
        e=tail(b,6,12);s=1+tail(b,6,0)
        out[str(b/6)]=dict(rows=[row(b,n) for n in (6,12,24,64,256,1024)],
                            line_remainder=float(e),pair_remainder=float(2*s*e),
                            pair_bound_passed=(2*s*e<F(1,10**8)))
        assert 2*s*e<F(116,10**15)
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2))
