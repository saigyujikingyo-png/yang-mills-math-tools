"""Rational controls for folded signed tails, an adaptive geometric mean and an explicit massless control."""
from fractions import Fraction as F
from math import factorial
import json

def constants():
    # Keep the conditional first sign at lag w. The two-to-one folding is charged once.
    assert F(7,2)+F(4,39)<F(29,8)
    assert 32*F(29,8)**6 < 270**2
    c0=270*8
    assert (F(61,10)-2)**2>F(65,4)
    assert c0/4+F(61,10)**3<767
    c1=767
    assert c0+F(13,2)*c1<=7146
    # pi>3.14 and e>2.7. For E<=1/2 use the full three-momentum cone.
    pi=F(314,100)
    assert 16*(F(1,5)-F(1,3*5**3))-F(4,239)>pi
    assert sum(F(1,factorial(k)) for k in range(6))>F(27,10)
    ratio=1+sum(F(1,4**(2*j)*factorial(2*j+1)) for j in range(1,6))+F(2,4**12*factorial(13))
    assert ratio**2<F(1025,1000)
    assert F(26,100)-F(26,100)**3/6>ratio/4
    assert (1-F(26,100)**2/6)**2>F(977,1000)
    assert 1-3*F(1025,1000)/32>F(9,10)
    assert F(1025,1000)/4/F(9,10)<F(285,1000)
    assert F(1025,1000)/(1-F(285,8000))/F(977,1000)<F(21,20)**2
    assert F(21,20)**3/(6*pi*pi)<F(1,50)
    e=F(27,10)
    pred=c0*(49/(400*e)+20**4/e**20)
    assert pred<99
    bounds=[]
    for j,rad,gain in [(10,F(995,10000),F(99,100)),(64,F(243,100000),F(999994,1000000))]:
        sq=F(99,j**4)
        assert sq<rad**2
        err=F(1,10**6)
        assert 1-err**2-(rad+err)**2>gain
        bounds.append(dict(ratio=j,old_upper=str(sq),new_lower=str(gain)))
    return dict(raw4=c0,tangent=c1,resolvent=7146,propagation=99,tests=bounds)

def geometric():
    checks=0
    for n in range(1,21):
        for q in [F(i,13) for i in range(14)]:
            # For arbitrary q, a=min(q,sqrt(n/(n+1))). Verify the rational branch.
            if q*q>F(n,n+1):continue
            for i in range(21):
                t=i*q/20
                assert n-(n+1)*q*t>=0
                assert t**(2*n)*(1-q*t)**2<=q**(2*n)*(1-q*q)**2
                checks+=1
    return checks

def massless():
    # Two disjoint rectangular momentum boxes, uniform Haar-volume costs.
    area=F(1,6)*F(1,3)*F(1,3)
    g0=area/12/12**2
    d=g0*(F(1,6)-F(1,8))**2/4
    assert d==F(1,214990848)
    assert F(4**2*3,1)<(F(9,4)*F(314,100))**2
    N=1536
    ratio=9*5*F(9,4)**2/(N+1)**4/d
    assert ratio<F(1,100)
    n_norm=4864
    bound_norm2=9*5*F(9,4)**2/(n_norm+1)**4/d
    assert bound_norm2<F(1,10000)
    return dict(gram=str(d),degree=N,width=2*N+2,error2=str(ratio),
                for_norm=dict(degree=n_norm,width=2*n_norm+2,error2=str(bound_norm2)))

if __name__=='__main__':
    print(json.dumps(dict(constants=constants(),rational_tests=geometric(),gaussian=massless()),indent=2))
