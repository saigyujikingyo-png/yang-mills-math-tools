"""Propagate certified simultaneous bounds on thermal traces at scale changes."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json


def rational(x):
    if type(x) not in (int,str,F):
        raise ValueError("use an integer or an exact rational string")
    return F(x)


def power_down(x,n,g):
    """Round toward zero. Returns a certified lower bound with O(log n) products."""
    if not 0<=x<=1 or type(n) is not int or n<0 or g<1:
        raise ValueError("power out of range")
    u=x*g//1
    v=g
    while n:
        if n%2:
            v=v*u//g
        n//=2
        u=u*u//g
    return F(v,g)


def retained(n,Smin=0,Smax=1,Tmin=0,Dmax=1,g=10**40):
    """Smin<=S<=Smax, T>=Tmin, S-T<=Dmax. T refers to the adjacent insertion."""
    a,b,t,d=map(rational,(Smin,Smax,Tmin,Dmax))
    if type(n) is not int or n<1 or not 0<=a<=b<=1 or not 0<=t<=b or not 0<=d<=1:
        raise ValueError("incompatible single-circle bounds")
    if n==1:
        if t or d!=1:
            raise ValueError("n=1 uses S alone")
        return a
    lo,hi=max(a,t),min(b,t+d)
    if lo*lo>=t or lo>=hi:
        u=lo
    elif hi*hi<=t:
        u=hi
    else:
        # At the interior crossing S=sqrt(t), the exact minimum is t^(n/2).
        v=power_down(t,n//2,g)
        if n%2:
            v*=F(isqrt((g*g*t)//1),g)
        return v
    if not u:
        return F(0)
    return u*power_down(max(u,t/u,1-d/u),n-1,g)


def solve(record,bits=180):
    """Each row refers to the thermal state BEFORE that particular reduction.
    Order is coarse-to-fine. No assumption on independent statistical failures.
    """
    if type(bits) is not int or not 40<=bits<=4096:
        raise ValueError("invalid precision")
    grid=2**bits
    rows=record['levels']
    if not rows:
        raise ValueError("no rows")
    b=F(1)
    payouts=[]
    for j,row in enumerate(rows):
        if row.get("n")!=2**j:
            raise ValueError("expected one row per dyadic layer, starting at n=1")
        v=retained(**row,g=grid)
        payouts.append(v*10**15//1)
        b=F(b*v*grid//1,grid)
    k=rational(record["compressed_K_upper"])
    p=rational(record.get("compressed_purity_lower",0))
    m=rational(record["aspect"])
    if k<1 or not 0<=p<=1 or m<=0:
        raise ValueError("invalid trace inputs")
    # K_comp<=1/p_comp if the latter is available.
    if p:
        k=min(k,1/p)
    ok=m*b>=2**22*k
    return dict(status="conditional arithmetic only",per_level_floor_e15=payouts,
                retained_floor_e15=b*10**15//1,
                K_upper_e15=None if not b else -((-10**15*k/b)//1),
                purity_floor_e15=10**15*b*b*p//1,linear89_numerical_test=ok)


def verify():
    ntested=0
    for i,j in product(range(13),repeat=2):
        if j>i or i*i>12*j:
            continue
        s,t=F(i,12),F(j,12)
        for l in (2,3,6,9,15):
            exact=s*(t/s)**(l-1) if s else F(0)
            for e in [F(0),F(1,30),F(1,3)]:
                v=retained(l,max(0,s-e),min(1,s+e),max(0,t-e),min(1,s-t+e))
                assert 0<=v<=exact
                if not e:
                    assert exact-v<F(1,10**36)
                ntested+=1
    for i in (1,2,3,4,32,12345,10**6):
        a=F(4,5)
        if i==1:
            continue
        v=retained(i,a,a,0,F(1,20*i))
        assert F(3,4)<v<=a
    x=retained(10**6,F(4,5),F(4,5),0,F(1,20*10**6))
    assert F("0.75153049")<x<F("0.75153051")
    for bad in [(2,0,0,1,1),(2,0,1,1.0,1),(1,0,1,1,1)]:
        try:
            retained(*bad)
        except ValueError:
            continue
        raise AssertionError("invalidly signed bound accepted")
    return dict(count=ntested,million_floor_e15=x*10**15//1)


if __name__=="__main__":
    import sys
    if len(sys.argv)==2:
        with open(sys.argv[1],encoding="utf-8") as f:
            print(json.dumps(solve(json.load(f)),indent=2))
    else:
        print(verify())
