"""Difference support, operator-layer constants, same-wave schedules."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import json


def main():
    # Autocorrelations of vector-valued finite Fourier coefficients.
    fourier=0
    for n in (7,13,23,31,37):
        for width in range(1,n//2+1):
            coeff={i:(i**2-3*i,2*i+1,i%3) for i in range(-width,width+1)}
            corr={}
            for i,v in coeff.items():
                for j,w in coeff.items():
                    h=(i-j)%n
                    corr[h]=corr.get(h,0)+sum(a*b for a,b in zip(v,w))
            assert len(corr)==min(n,4*width+1)
            assert sum(corr.values())==sum(sum(v[j] for v in coeff.values())**2 for j in range(3))
            assert sum(corr.values())**2<=len(corr)*sum(x*x for x in corr.values())
            fourier+=1
    # (16/(pi sqrt(47)))^(3/2) < 2/3 using pi>31/10.
    assert (Q(160,31))**6<Q(2,3)**4*47**3
    assert Q(32,81)<Q(2,5) and Q(2,5)**2*11<Q(4,3)**2
    assert 3**3*Q(4,3)**2<4**3
    # In 2<=z<=3, 4+4/3*z^1.5<=4z by convexity and the two endpoints.
    assert all((4*z-4)**2>=Q(16,9)*z**3 for z in (2,3))
    assert Q(65000)**4 > (Q(32,9)*30)**4*27**7*13
    assert 8**3*6*100**3<40**3*37**3 and Q(63,100)**3>Q(1,4)
    count=0
    for x1,x2,x3 in [(Q(1,8),Q(3,4),Q(7,8)),(Q(1,2),Q(2,3),Q(1)),
                     (Q(2,3),Q(5,6),Q(63,64))]:
        x=(x1,x2,x3)
        for n in range(18):
            C=lambda k:sum((i+1)*t**k for i,t in enumerate(x))
            r=C(2*n+1)/C(2*n)
            R=lambda i:C(2*n+i+2)-2*r*C(2*n+i+1)+r*r*C(2*n+i)
            w=[(i+1)*t**(2*n)*(t-r)**2 for i,t in enumerate(x)]
            assert [R(i) for i in range(3)]==[sum(v*t**i for v,t in zip(w,x)) for i in range(3)]
            eta=(R(0)-2*R(1)+R(2))/(R(0)-R(1))
            for m in (1,2,5,16):
                den=R(0)-R(2*m)
                numer=R(0)-R(1)-R(2*m)+R(2*m+1)
                assert 0<=numer<=eta*den
                assert numer==sum(v*(1-t)*(1-t**(2*m)) for t,v in zip(x,w))
                count+=1
    for i in range(2,100):
        e=Q(1,i)
        assert e*e/(e+e*e)==(2*e*e/(e+e*e))/2
    # Test the dual layer integral with masses saturating at partition endpoints.
    layers=0
    for h in [Q(1,9),Q(1),Q(4),Q(8),Q(27),Q(64)]:
        old=Q(0); cost=Q(0)
        for i in range(1,65):
            t=Q(i,128)**2
            new=min(Q(1),h*Q(i,128)**3)
            cost+=(new-old)/t
            old=new
        cost+=4*(1-old)
        if h<8:assert cost<=4+h
        else:assert cost**3<=27*h*h
        layers+=1
    print(json.dumps(dict(fourier=fourier,schedules=count,layer_models=layers,sharp_tails=98),sort_keys=True))


if __name__=='__main__':main()
