"""Standard-library only. Certify a conditional-information envelope, without SVD.

Integer positive table, delta as a fraction, integer left/right vectors,
threshold as a fraction, and entries of the positive damping matrix in (0,1].
Returned interval is for the optimal worst-case singular value. Its LOWER
endpoint squared is a bound on 1/K. The upper endpoint is NOT a bound on 1/K.
"""
from fractions import Fraction as F
from math import isqrt
import json

UNIT=10**30


def require(test,msg="invalid certificate"):
    if not test:
        raise ValueError(msg)


def rational(x):
    require(type(x) in (int,str,F), "integer or quoted rational required")
    return F(x)


def sqrt_down(x):
    return F(isqrt((x*UNIT**2)//1),UNIT)


def log_pair(x):
    # 1<=x<=2. log(x) = 2 atanh((x-1)/(x+1)).
    x=F(x)
    require(1<=x<=2)
    z=(x-1)/(x+1)
    q=z*z
    l=u=F(0)
    for j in range(34):
        v=2*z/(2*j+1)
        l+=F((v*UNIT)//1,UNIT)
        u-=F((-v*UNIT)//1,UNIT)
        z*=q
    return l,u+F(-((-2*z*UNIT)//(69*(1-q))),UNIT)


LOG2=None
def log_pos(x):
    global LOG2
    x=F(x)
    require(x>=1)
    if LOG2 is None:
        LOG2=log_pair(F(2))
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<2**k:
        k-=1
    y=x/2**k
    if y.denominator.bit_length()>160:
        # The argument may come from an exponentially large exact power.
        # Use monotonicity before evaluating the series with small operands.
        g=10**36
        lo=log_pair(F((y*g)//1,g))[0]
        hi=log_pair(F(-((-y*g)//1),g))[1]
    else:
        lo,hi=log_pair(y)
    return lo+k*LOG2[0],hi+k*LOG2[1]


def measure(record):
    tab=record["weights"]
    x,y=record["x"],record["y"]
    t,delta=rational(record["threshold"]),rational(record["delta"])
    damp=record["damping"]
    n,m=len(x),len(y)
    require(n>0 and m>0 and len(tab)==len(damp)==n and delta>=0 and t>0)
    require(all(type(z) is int and z>0 for z in x+y))
    require(all(len(a)==len(b)==m for a,b in zip(tab,damp)))
    require(all(type(z) is int and z>0 for a in tab for z in a))
    tot=sum(map(sum,tab))
    nx,ny=sum(z*z for z in x),sum(z*z for z in y)
    a,b=[F(0)]*n,[F(0)]*m
    used=F(0)
    lo=-t*delta/2
    for i in range(n):
        for j in range(m):
            p=F(tab[i][j],tot)
            w2=F((x[i]*y[j])**2,nx*ny)/p
            if w2<=t*t:
                lo+=p*sqrt_down(w2)
            else:
                lo+=p*t*(1+log_pos(w2/(t*t))[0]/2)
            r=rational(damp[i][j])
            require(0<r<=1)
            used+=p*2*log_pos(1/r)[1]
            value=(sqrt_down(p)+F(1,UNIT))*r
            a[i]+=value*y[j]
            b[j]+=value*x[i]
    require(used<=delta,"cost above indicated budget")
    hi2=max(u/v for u,v in zip(a,x))*max(u/v for u,v in zip(b,y))
    hi=min(F(1),sqrt_down(hi2)+F(1,UNIT))
    lo=max(F(0),lo)
    require(lo<=hi)
    return lo,hi


def enclosure(row,scale=10**15):
    lo,hi=measure(row)
    return [int(scale*lo//1),-int((-scale*hi)//1)]


if __name__=="__main__":
    import sys
    with open(sys.argv[1],encoding="utf-8") as f:
        for row in json.load(f):
            print(enclosure(row))
