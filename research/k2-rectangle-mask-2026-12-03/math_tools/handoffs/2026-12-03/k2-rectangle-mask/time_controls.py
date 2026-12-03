"""Rational witnesses for the all-time cost, hit weighting and a missing spatial word."""
from fractions import Fraction as F
from itertools import product
import json


def controls():
    count=0
    cases=[]
    for p,r in product([F(0),F(1,3),F(3,5),F(4,5)],[F(1,4),F(1,2),F(1)]):
        # X_t is a symmetric stationary sign chain of correlation p.
        # S_t = X_t - c(X_{t-1}+X_{t+1}) has conditional mean zero.
        c=p/(1+p*p)
        d=(1-p*p)/(1+p*p)
        G=H=j=F(0)
        marg={x:F(0) for x in (-1,1)}
        for a,b,e,f in product((-1,1),repeat=4):
            mass=(1+p*a*b)*(1+p*b*e)*(1+p*e*f)/16
            s=b-c*(a+e)
            G+=mass*s*s
            H+=mass*s*(e-c*(b+f))
            j+=mass*s*b
            marg[b]+=2*mass*s
        assert marg=={-1:-d,1:d} and j==d and G==d and H==-c*d
        assert (G+2*H)*(G-2*H)==d**4
        excess=d*d*(1/r-1)
        assert j*j/(d*d+excess)==r
        # Geometric controls with central coefficient 1. Two tails have length n.
        for n in range(13):
            cost=G*(1+2*sum(p**(2*k) for k in range(1,n+1)))
            cost+=4*H*sum(p**(2*k+1) for k in range(n))
            assert cost==d*d+(G-d*d)*p**(2*n)
            assert j*j/(cost+excess)<=r
            count+=1
        cases.append((str(p),str(r)))
    # Under iid symmetric X,Y, additive words miss XY. Make the missing XY a
    # separate word. The optimal estimator of its full-field mean is hit/h * XY.
    p1,p2,q1,q2=F(1,4),F(1,2),F(1,2),F(1,3)
    hit=1-((1-p1)*(1-q1)+(1-p2)*(1-q2))/2
    cross=[F(0),F(0)]
    direct=norm=F(0)
    for x,y in product((-1,1),repeat=2):
        restored=F(0)
        for p,q in ((p1,q1),(p2,q2)):
            for i,k in product((0,1),repeat=2):
                prob=(p if i else 1-p)*(q if k else 1-q)/2
                witness=(i or k)*x*y/hit
                restored+=prob*witness
                norm+=prob*witness*witness/4
                direct+=prob*int(i or k)/4
        assert restored==x*y
        cross[0]+=restored*x
        cross[1]+=restored*y
    assert cross==[0,0] and 1/norm==direct==hit
    return dict(sign_models=len(cases),finite_tails=count,additive_certificate=0,
                product_certificate=str(1/norm),actual_D=str(direct))


if __name__=="__main__":
    print(json.dumps(controls(),indent=2))
