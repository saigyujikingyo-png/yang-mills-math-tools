"""Independent even costs, wedge domination and finite time geometry checks."""
from fractions import Fraction as Q
from math import prod,factorial
import json


def sech():
    # Integrate the two ways. The second uses
    # int_0^infty x^(2k) sech^2 x dx = 2^(1-2k) (2k)! (1-2^(1-2k)) zeta(2k).
    I=2*prod(Q(2*i,2*i+1) for i in range(1,9))
    J=prod(Q(2*i-1,2*i) for i in range(1,5))
    J10=2*prod(Q(2*i,2*i+1) for i in range(1,5))
    first=J10/(2*J)
    vals=[Q(1)]
    for j in [1,3,5,7]:
        vals=[a+b*Q(4,j*j) for a,b in zip(vals+[0],[0]+vals)]
    zetas=[0,Q(1,6),Q(1,90),Q(1,945),Q(1,9450)]
    second=1+sum(vals[k]*factorial(2*k)*Q(2,4**k)*(1-Q(2,4**k))*zetas[k] for k in range(1,5))
    assert first==second==Q(16384,11025)
    L=I/J**2
    def atan(z,n):
        return sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(n))
    pi_upper=16*atan(Q(1,5),9)-4*atan(Q(1,239),2)
    assert pi_upper<Q(355,113)
    eta=Q(1,2)-(Q(355,226)+first)/(4*L)
    assert eta==Q(392750814303,970662608896)>Q('0.40462')
    return dict(I=I,J_over_pi=J,L=L,integral=first,lower=eta)


def projection():
    # a=e^(-2 theta omega), b=e^(-2(pi-theta)omega), r^2=ab.
    n=0
    for u in range(1,15):
        for v in range(1,u+1):
            a,b=Q(u,15)**2,Q(v,15)**2
            r=Q(u*v,225)
            assert r*r==a*b
            assert 1+r*r-r*r/a-a==(1-a)*(1-b)>=0
            for x,y in [(2,1),(-7,2),(1,-9),(0,1)]:
                for eps in (1,-1):
                    assert (r*x+eps*y)**2/(1+r*r)<=a*x*x+y*y/a
                    n+=1
    return n


def slope():
    n=0
    for t in range(1,121):
        for h in range(1,50):
            # if 4 (4h/11-1)_+^2 >= 2h+h^2/t then radial shift covers time h
            delta=max(0,4*h-11)
            lhs=t*(4*delta*delta)-121*(2*h*t+h*h)
            rhs=121*t*t+4*t*delta*delta-121*(t+h)**2
            assert lhs==rhs
            if t>=64 and h*7>=t:
                assert lhs>=0
            n+=1
    return n


if __name__=='__main__':
    print(json.dumps(dict(sech=sech(),wedge=projection(),geometries=slope()),
                     default=str,indent=2,sort_keys=True))
