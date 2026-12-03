"""Reflection geometry, contact loss and conditional independent arms."""
from fractions import Fraction as Q
from math import sqrt,exp
from itertools import product
import json
def dot(a,b,p):
    return sum(x*y*w for x,y,w in zip(a,b,p))
def mix(a,b,s=Q(1)):
    return [x+s*y for x,y in zip(a,b)]
def test():
    exact=0
    for a,b,c,d in product(range(-2,3),repeat=4):
        p=[Q(1,6),Q(1,3),Q(1,2)]
        A=[a,b,c];B=[d,c,b];P=[a,c,d];Z=[b,d,a]
        H=mix(A,B,-1)
        D=dot(P,P,p);C=(dot(A,A,p)+dot(B,B,p))/2-D
        # Divide every raw difference and trial by sqrt(2).
        for noise in (0,1,2):
            K=(dot(Z,Z,p)+noise**2)/2
            L=Q(0)
            for u,v in product((-1,1),repeat=2):
                L+=dot([z+noise*u for z in Z],[h+(d+1)*v for h in H],p)/8
            residual=(dot(mix(H,Z,-1),mix(H,Z,-1),p)+noise**2)/2
            assert L==dot(Z,H,p)/2
            assert 2*L-K-C==D-dot(A,B,p)-residual
            assert residual>=noise**2/2
            exact+=1
    angles=0
    for u,v,k in product(range(2,21),range(1,15),range(-4,5)):
        if u<=v:continue
        T=u*u-v*v;R=2*u*v;s=u*u+v*v
        x=Q(k,7)
        assert R*Q(R,s+T)==s-T
        assert (T+2*x*Q(T,s))**2+(R+2*x*Q(R,s))**2==(s+2*x)**2
        if k:assert (T+2*x)**2+R**2!=(s+2*x)**2
        angles+=1
    def G(t):return exp(-2*t)/t-exp(-2*sqrt(t*t+1))/sqrt(t*t+1)
    c=[G(4+2*x*.8)-G(4+2*x) for x in (-.25,.25)]
    assert c[0]<0<c[1]
    print(json.dumps(dict(conditional=exact,rotations=angles,C_signs=[-1,1],
            unprojected_same_arm_false_positive=1),indent=2))
if __name__=='__main__':test()
