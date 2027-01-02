"""TA1-3 and outward integration of a supplied simultaneous enclosure.
Use: python3 -I -B thermal.py table.json ; no argument runs finite controls.
"""
from fractions import Fraction as F
from math import exp, log1p
from random import Random
from pathlib import Path
import json
import sys

def up(v):
    return sum((max(F(0),b-a) for a,b in zip(v,v[1:])),F(0))

def exact(x):
    if type(x) not in (int,str):
        raise ValueError("endpoints must be integers or decimal/fraction strings")
    return F(x)

def integrate(data):
    if data.get("joint_enclosure") is not True or not data.get("common_action_id"):
        raise ValueError("joint enclosure and common action identifier required")
    if data.get("quantity")!="mean_plaquette_deficit":
        raise ValueError("expected all-orientation average 1-ReTr/2")
    base=data["s0"]
    depth=data["doublings"]
    if type(base)!=int or base<4 or type(depth)!=int or depth<1:
        raise ValueError("invalid chain")
    if len(data["spatial"])!=3 or not all(type(x)==int and x>=4 for x in data["spatial"]):
        raise ValueError("three common spatial periods required")
    steps=[base*2**i for i in range(depth+1)]
    b=2*steps[-1]
    beta=[exact(x) for x in data["beta"]]
    if not (len(beta)>=2 and beta[0]==0 and all(x<y for x,y in zip(beta,beta[1:]))):
        raise ValueError("strictly increasing grid beginning at zero required")
    box={}
    for t in steps+[b]:
        v=data["d"][str(t)]
        if len(v)!=len(beta):
            raise ValueError("missing coupling rows")
        lo,hi=zip(*[(exact(x),exact(y)) for x,y in v])
        if not lo[0]<=1<=hi[0]:
            raise ValueError("Haar anchor absent")
        l=list(lo)
        u=list(hi)
        l[0]=u[0]=F(1)
        for i in reversed(range(len(beta)-1)):
            l[i]=max(l[i],l[i+1],F(0))
        l[-1]=max(l[-1],F(0))
        for i in range(1,len(beta)):
            u[i]=min(u[i-1],u[i])
        if any(x>y for x,y in zip(l,u)):
            raise ValueError("infeasible monotone data")
        box[t]=(l,u)
    lows,highs=[],[]
    for s in steps[:-1]:
        low=high=F()
        for i,(x,y) in enumerate(zip(beta,beta[1:])):
            low+=(y-x)*(box[s][0][i+1]-16*box[2*s][1][i]+15*box[b][0][i+1])
            high+=(y-x)*(box[s][1][i]-16*box[2*s][0][i+1]+15*box[b][1][i])
        lows.append(6*s**4*low)
        highs.append(6*s**4*high)
    # Anchor A(s0) = 12*s0^4 integral (d_{2s0}-d_{s0}).
    anchor_hi=12*base**4*sum((y-x)*(box[2*base][1][i]-box[base][0][i+1])
                              for i,(x,y) in enumerate(zip(beta,beta[1:])))
    if anchor_hi<0:
        raise ValueError("contradiction to positive trace")
    positive=lambda v:sum(max(F(0),x) for x in v)
    return dict(s=steps[:-1],cold=b,delta_lo=list(map(str,lows)),delta_hi=list(map(str,highs)),
                PZ_lo=str(positive(lows)),PZ_hi=str(positive(highs)),anchor_hi=str(anchor_hi),
                PA_lo=str(F(15,8)*positive(lows)),PA_hi=str(F(17,8)*positive(highs)+anchor_hi/8),
                qualification="one finite chain only; conditional on all supplied Wilson data")

def test():
    rng=Random(125)
    for _ in range(150):
        b=128
        s=[4,8,16,32,64]
        f=sorted([F(rng.randrange(1,10000),100) for i in range(b+1)],reverse=True)
        g=lambda i:f[i]+i*F(-333,10)
        Z=lambda i:i**3*(g(i)-F(i,b)*g(b))
        d=lambda i:g(i)-F(i,b)*g(b)
        I=lambda i:(i+1)**3*(d(i)-d(i+1))-(3*i**2+3*i+1)*d(i)
        a=[i**3*(2*g(i)-g(2*i)) for i in s]
        z=[Z(i) for i in s]
        assert all(x==2*Z(i)-Z(2*i)/8 for x,i in zip(a,s))
        assert up(z)<=F(8,15)*up(a) and up(a)<=F(17,8)*up(z)+a[0]/8
        for i in s[:-1]:
            assert Z(2*i)-Z(i)==-sum(I(j) for j in range(i,2*i))
            for j in range(i,2*i):
                assert -I(j)<=(j+1)**3*(3*d(j)/j-d(j)+d(j+1))
    # Two-level transfer with one excited state and a common extensive term.
    V=64
    g=lambda t,v:log1p(exp(-v*t))-v*t/5
    diff=lambda t:g(t,1)-g(t,0)
    for s in [4,8,16]:
        b=64
        f=lambda t:t**3*(diff(t)-t*diff(b)/b)/V
        integ=lambda t: (log1p(1)-log1p(exp(-t))+t/5)/(6*t*V)
        assert abs(f(2*s)-f(s)-6*s**4*(integ(s)-16*integ(2*s)+15*integ(b)))<1e-9
    # Constant exact deficits: all extensive contributions vanish.
    grid=dict(quantity="mean_plaquette_deficit",common_action_id="toy",joint_enclosure=True,
              s0=4,doublings=2,spatial=[4,4,4],beta=["0","1/2","1"],
              d={str(t):[[1,1]]*3 for t in (4,8,16,32)})
    assert integrate(grid)["PA_hi"]=="0"
    grid["d"]["4"]=[[1,1],["0.5","0.6"],["0.7","0.8"]]
    try:
        integrate(grid)
    except ValueError:
        pass
    else:
        raise AssertionError("monotonicity violation accepted")
    print("150 cold subtractions; 600 dyadic sums; 3 thermal derivatives; 2 grid controls")

if __name__=="__main__":
    if len(sys.argv)==1:
        test()
    else:
        print(json.dumps(integrate(json.loads(Path(sys.argv[1]).read_text())),indent=2))
