"""Orbit budgets, signed cancellations, regularization and exact two-end pullback."""
from fractions import Fraction as F
from itertools import product
from math import sqrt, log
import numpy as np

def mul(x,y):
    # Unit basis quaternions encoded by signed labels 1 through 4.
    a,b=abs(x)-1,abs(y)-1
    sign=(1 if x*y>0 else -1)
    if a and b and (a==b or (a-b)%3==1):
        sign=-sign
    return sign*((a^b)+1)

def inverse(x):
    return (x if abs(x)==1 else -x)

def law(q,s):
    return tuple((1+s*q*F(i,4))*F(1,5) for i in range(-2,3))

def hs(a,b):
    return sum((sqrt(x)-sqrt(y))**2 for x,y in zip(a,b))

def orbit():
    group=[i for i in range(-4,5) if i]
    def relative(x,y):
        r=mul(x,inverse(y))
        return r if abs(r)==1 else 0
    def act(a,b,x):
        return mul(mul(a,x),inverse(b))
    n=0
    for a,b,x,y in product(group,repeat=4):
        assert relative(act(a,b,x),act(a,b,y))==relative(x,y)
        n+=1
    vals=[relative(x,y) for x,y in product(group,repeat=2)]
    assert sum(vals)==0 and sum(x*x for x in vals)*4==len(vals)
    print("O1 parallel edges, Q8 tests",n)
    # g -> h g on the input, followed by true frame pullback.
    c=0
    for s in (F(1,5),F(2,3),F(1)):
        pk={h:(1+s*relative(h,1))/8 for h in group}
        for x,y,u in product(group,repeat=3):
            p=[law(relative(mul(x,g),1),s) for g in group]
            q=[law(relative(mul(mul(y,g),u),-1),s) for g in group]
            avg=lambda h:tuple(sum(pk[g]*v for g,v in zip(group,vs)) for vs in zip(*h))
            b=avg([law(relative(mul(mul(y,u),g),-1),s) for g in group])
            assert b==avg(q)
            assert hs(avg(p),b) <= sum(float(pk[g])*hs(a,d) for g,a,d in zip(group,p,q))+1e-13
            c+=1
    print("O3 Q8 simultaneous regularization checks",c)

def logmoment():
    rng=np.random.default_rng(280987)
    g=2*log(2)/log(1.839286755214161)
    for n in range(4096):
        j=np.exp(rng.uniform(0,78,12))+.75
        v=rng.exponential(1,size=12)
        v=v/(sum(v)+1)
        vv=sum(v)
        l=np.log(2+j)
        h=sum(v*l**(-g))
        z=sum(j*v)
        assert vv<=h*log(2+z/vv)**g+1e-13
        s=(1+n%21)/5
        assert vv<=h**(s/(s+g))*sum(l**s*v)**(g/(s+g))+1e-13
        assert vv<=h*log(2+z/h)**g+1e-13
    print("O2 dyadic and mixed powers",4096)

if __name__=="__main__":
    orbit()
    logmoment()
