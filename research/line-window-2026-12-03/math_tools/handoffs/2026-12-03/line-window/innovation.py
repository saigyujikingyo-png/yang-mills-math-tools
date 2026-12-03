"""Single new x layer after the first input has disappeared. Retrospective event only."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from scipy.stats import t
import json
import numpy as np

HERE=Path(__file__).resolve().parent
UP=HERE.parent/'line-transfer'
UNIT=10**14
CRIT=Q(63,20)


def lower(x):
    return (UNIT*x)//1


def ceilroot(q):
    a=isqrt(q.numerator//q.denominator)
    return a if a*a==q else a+1


def geom(r,h,eta):
    # eta <= 1-h, and sqrt(r)>sqrt((1-eta)*h)+sqrt(eta*(1-h)).
    u=r-(1-eta)*h-eta*(1-h)
    return 0<=eta<=1-h and u>0 and u*u>4*eta*(1-eta)*h*(1-h)


def certified(r,h):
    assert 0<=h<1 and 0<r<=1
    if not geom(r,h,Q(0)):return 0
    a,b=0,10**8
    while b-a>1:
        mid=(a+b)//2
        if geom(r,h,Q(mid,10**8)):a=mid
        else:b=mid
    return a


def one(L):
    a=np.load(UP/f'box{L}.npz',allow_pickle=False)['x'][:,:,1]
    assert a.shape==(64,56,5,4)
    N,s,b,B,u=(224,Q(43,100),8,Q(695,1000),Q(45,1000)) if L==4 else (
                132,Q(27,100),6,Q(58,100),Q(58,1000))
    def endpoint(i,r,direction):
        x=[sum(map(Q.from_float,chain))/56 for chain in a[:,:,i,r]]
        mean=sum(x)/64
        se2=sum((z-mean)**2 for z in x)/(64*63)
        fee=2*s**((N-i)//b)
        spread=ceilroot(UNIT**2*CRIT**2*se2)
        # direction = +1 upper, -1 lower
        return -direction*(lower(-direction*mean-fee)-spread)
    raw={name:endpoint(j,k,sign) for name,j,k,sign in (
        ('G',0,0,1),('H',0,2,1),('L1',1,0,-1),('L2',2,0,-1),('L3',3,0,-1),
        ('D1',2,0,1),('D2',4,0,1))}
    g,h,l1,l2,l3,d1,d2=[Q(i,UNIT) for i in raw.values()]
    d3=(B**2+2*B*u+3*u*u)*d2-2*u*(B+u)**2*l3+B*(B+2*u)*u**2*d1
    assert min(g,h,l1,l2,l3,d1,d2,d3)>0
    levels=[certified(l*l/(d*g),h/g) for l,d in zip((l1,l2,l3),(d1,d2,d3))]
    assert levels[0]>(62000000 if L==4 else 59300000) and levels[1]>10300000
    if L==6:assert levels[2]>9000
    # An infinite nonnegative tail after time 2 with discounted mass at most 1/2.
    combined=certified(min(l1*l1/(d1*g),l2*l2/(d2*g*Q(9,4))),h/g)
    assert combined>3600000
    return dict(endpoints_e14=raw,upper_x=str(B),tangent=str(u),upper_C6=str(d3),
                innovation_e8=levels,half_tail_e8=combined)


def check():
    assert t.isf(.02/14,63)<float(CRIT)
    assert 2*Q(15,1000)+14*(Q(2,100)/14)==Q(1,20)
    count=0
    for B,u in [(Q(695,1000),Q(45,1000)),(Q(58,100),Q(58,1000))]:
        for i in range(121):
            x=B*i/120
            diff=(B**2+2*B*u+3*u*u)*x*x-2*u*(B+u)**2*x+B*(B+2*u)*u*u-x**4
            assert diff==(B-x)*(x-u)**2*(x+B+2*u)>=0
            count+=1
    return dict(tails=14,critical=float('%.12g'%t.isf(.02/14,63)),used=str(CRIT),
                tangent_checks=count,boxes={str(L):one(L) for L in (4,6)})


if __name__=='__main__':print(json.dumps(check(),indent=2))
