"""Rational checks for the lag filters, reflected circle and signed cyclic terms."""
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
from certify import R


def weights(mode):
    def keep(a,b):
        return [a==b,True,b>=a+2,b>=a+4,a<4 and b>=7,a==0 and b==10][mode]
    pairs=[(a,b) for a,b in product(range(11),repeat=2) if keep(a,b)]
    return pairs


def poly(k,t):
    pairs=weights(k)
    return sum(t**abs(a-b) for a,b in pairs)/len(pairs)


def power(p,j):return np.linalg.matrix_power(p,j)


def circle():
    # Nonuniform equilibrium. Use a whole-bridge refresh with hold probability q.
    pi=np.array([Q(1,3),Q(2,3)],object)
    p=np.array([[Q(2,3),Q(1,3)],[Q(1,6),Q(5,6)]],object)
    Y=np.array([Q(2),Q(-1)],object)
    D=np.diag(pi);Dinv=np.diag(1/pi)
    f=p@Y
    cases=0;worst=Q(0);minimum=None
    for L,r,k,lag in product((2,3,5,9),(Q(0),Q(1,2),Q(7,8)),range(6),(0,1,4)):
        mean=power(p,L)
        mu=(p@np.diag(Y)@power(p,L-1))/mean
        mu2=(p@np.diag(Y**2)@power(p,L-1))/mean
        A=mean*(mu**2+poly(k,r)*(mu2-mu**2))
        assert (A.sum(axis=1)>=f*f).all()
        B=power(p,lag)@A
        adj=Dinv@B.T@D
        predicted=pi@(B.sum(axis=1)**2)
        truth=pi@((power(p,lag)@(f*f))**2)
        assert predicted>=truth
        for spare in [0,1,4,10]:
            observed=np.trace(B@power(p,spare)@adj)
            # A is entrywise non-negative here. The norm bound also holds for signed paths.
            assert predicted<=observed<=predicted+16*Q(1,2)**spare
            worst=max(worst,observed-truth)
            if L==9 and r==0 and spare==10:
                minimum=observed-truth if minimum is None else min(minimum,observed-truth)
            cases+=1
    return dict(cases=cases,largest_excess=str(worst),long_refreshed_minimum=str(minimum))


def run():
    for a in range(-80,81):
        t=Q(a,80)
        for k in range(6):assert 0<=poly(k,t)<=1
        for k,s in ((2,2),(3,4)):
            m=11-s
            assert poly(k,t)==sum((11-j)*t**j for j in range(s,11))/Q(m*(m+1),2)
        assert poly(4,t)==t**4*(1+t+t**2+t**3)**2/16 and poly(5,t)==t**10
    t=-Q(3,4)
    off=sum((11-i)*t**i for i in range(1,11))/55
    assert -1<off<0 and (1+off)**2<1
    # Pure three-axis sum-zero and a mixed alternating component.
    for a,b,u in product(range(-4,5),repeat=3):
        w=[a,b,-a-b];c=sum(v*v for v in w)
        assert 2*sum(v**4 for v in w)==c*c
        assert 2*sum((v+u)**4 for v in w)==6*u**4+12*u*u*c+24*u*w[0]*w[1]*w[2]+c*c
    for name,params in R.items():
        l,a,d,e,b=map(Q,params)
        for n in range(1,41):
            t=Q(n,40);x=1/(t*t)-1
            for k,h in product(range(6),range(10)):
                X=x*k/5;A=Q(h,2)
                B=min(b*X,A)
                assert (A-B)*t>=l*A-a*A*A-d*X-e*(x-X),name
    return dict(circle=circle(),negative_off_diagonal=str(off),square_false_upper=str((1+off)**2),
                counts=[len(weights(k)) for k in range(6)],lag_checks=161*6,
                cyclic_checks=9**3,dual_grid=len(R)*40*60)


if __name__=="__main__":print(json.dumps(run(),indent=2))
