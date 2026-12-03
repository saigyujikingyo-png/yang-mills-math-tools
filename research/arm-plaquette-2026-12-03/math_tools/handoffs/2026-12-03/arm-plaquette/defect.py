"""Exact matrix controls and numerical checks of the representation comparison.
The Bessel inequality for every order is proved by a differential barrier in DEFECT.md.
"""
from fractions import Fraction as Q
from math import prod,factorial,log,ceil
from itertools import product
from random import Random
import numpy as np
from scipy.special import ive
import json

def mul(a,b):
    x,y,z,w=a;p,q,r,s=b
    return x*p+y*r,x*q+y*s,z*p+w*r,z*q+w*s
def tr(x):return x[0]+x[3]
def power(x,n):
    y=(1,0,0,1)
    for _ in range(n):y=mul(y,x)
    return y
def trace_controls():
    # T=UU^t with U=((2,1),(1,2)), A=Uvv^tU^t, 0 <= A <= |v|² T.
    T=(5,4,4,5)
    rng=Random(873401)
    tested=0;noncommuting=0
    for L in range(4,13):
        for _ in range(160):
            mats=[];c=[]
            for k in range(L):
                a=b=0
                while not (a or b):a,b=rng.randint(-4,4),rng.randint(-4,4)
                x,y=2*a+b,a+2*b
                mats.append((x*x,x*y,x*y,y*y));c.append(a*a+b*b)
            M=(1,0,0,1)
            for v in mats:M=mul(M,v)
            assert abs(tr(M))**L<=prod(tr(power(x,L)) for x in mats)<=(prod(c)*tr(power(T,L)))**L
            noncommuting+=int(mul(*mats[:2])!=mul(*mats[1::-1]))
            tested+=1
    neg=tr(mul(mul((1,0,0,0),(1,1,1,1)),(1,-2,-2,4)))
    assert neg==-1
    return [tested,noncommuting,neg]
def rounding():
    # A random systematic shift of the unit grid selects each interval with its length.
    trials=0
    for q in (5,7,17,31,43):
        for m in range(1,49):
            weights=[(13*i+7*m*i+3)%(q+1) for i in range(m)]
            ids=[[] for i in range(q)]
            l=0
            for i,a in enumerate(weights):
                for t in range(l,l+a):ids[t%q].append(i)
                l+=a
            assert max(map(len,ids))<=ceil(Q(l,q))
            assert all(len(row)==len(set(row)) for row in ids)
            assert all(sum(i in row for row in ids)==weights[i] for i in range(m))
            trials+=1
    return trials
def tests():
    D=Q(24**9)*Q(10,9)**36*Q(5,2)**6
    def exp_lower(a,n):return sum(a**i/factorial(i) for i in range(n+1))
    assert D<2863*10**13 and D<exp_lower(Q(379,10),95)
    assert 2<exp_lower(Q(347,500),8)
    assert 8*Q(379,10)+Q(75,2)*Q(347,500)+5<335
    # Exact algebraic budgets for light multipliers.
    count=0
    for j in range(2,301):
        for i in range((2*j+2)//3,j+1):
            l=Q(i,j);d=1/(l*l)-1;g=4*d/5
            assert 0<=g<=1 and g<=3*(1-l) and Q(5,3)*g==d/Q(3,4)
            count+=1
    checks=0
    for beta,n in product((.0625,.25,1,2,2.299188,2.510363,8,64,512),range(1,41)):
        def ratio(x):return ive(n+1,x)/ive(n,x)
        r=ratio(beta);p=2*n+1;d=beta*(1/r-r)-p
        B=np.hypot(p+d,2*beta)
        assert 0<d<1 and B-3-p/d<0
        for l,eta in product((.1,.4,2/3,.7,.9,.99),(1.05,1.2,2,4)):
            left=-log(ratio(l*beta)/r)
            right=(l**-2-1)/(1-eta**-2)*log(ratio(eta*beta)/r)
            assert 0<=left<=right+1e-12
            checks+=1
    return dict(schatten_tests_noncommuting_negative=trace_controls(),mixture_vectors=rounding(),light_rationals=count,bessel_floating_pairs=checks,
                 D_upper=2863*10**13,log_budget=335,light_log_budget='225/16')
if __name__=='__main__':print(json.dumps(tests(),indent=2))
