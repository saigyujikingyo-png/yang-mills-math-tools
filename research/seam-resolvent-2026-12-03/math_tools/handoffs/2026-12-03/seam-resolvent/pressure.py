"""Rational checks of the clipped pressure sum and the path error debit."""
from fractions import Fraction as Q
import json
def log_bounds(x,k=32):
    assert x>=1
    y=(x-1)/(x+1)
    lo=sum((2*y**(2*i+1)/(2*i+1) for i in range(k)),Q(0))
    return lo,lo+2*y**(2*k+1)/((2*k+1)*(1-y*y))
def run():
    p=lambda r:(1+r*r)/(1+r)**2
    pm=p(Q(1,40));pc=p(Q(3,400));pp=p(Q(1,4096))
    assert pm==Q(1601,1681) and pc==Q(160009,162409) and pp==Q(16777217,16785409)
    l2,u2=log_bounds(Q(2))
    l40=5*l2+log_bounds(Q(5,4))[0]
    u133=7*u2+log_bounds(Q(25,24))[1]
    assert l40-Q(7,2)*Q(257,256)>Q(7,40)
    assert u133<Q(7,2)+8*Q(7,40)
    assert 12*u2<Q(7,2)+32*Q(7,40)
    lo,hi=log_bounds(pc/pm)
    assert lo>0 and 3/lo<89 and pp-pc>Q(14,1000)
    # Both sides of the clipped linear upper bound survive interval truncation.
    # The signed credit is deliberately not part of the ordinary purity here.
    def clip(t):return min(Q(1),max(Q(0),t))
    cases=0
    for i in range(1025):
        r=Q(i,1024)
        h=pm+r*(pc-pm)
        s=log_bounds(pc/h,5)
        assert (i==0 or s[1]<=lo*(1-r)) and s[0]>=0
        for eps in [Q(0),Q(1,1000),Q(7,500)]:
            v=clip(((1-h+eps)-(1-pc))/(pc-pm))
            assert v>=1-r
            cases+=1
    return dict(threshold=str(pm),cut=str(pc),cold=str(pp),
                log_width=float(lo),weight_upper=float(3/lo),chord_slope=float(1/(pc-pm)),
                path_allowance=float(pp-pc),transition_levels=3,chord_samples=cases,
                observed_pressure_bound=None,ordinary_purity_only=True)
if __name__=='__main__':print(json.dumps(run(),indent=2))
