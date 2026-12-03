"""One-sided neutral cycle tests with an optional short-circle interval."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import argparse,json
from floors import ROOT
from scalar.shear_rotation_pair import double_exclude, packed

def inv_mass(a):
    k=int(a)
    return k+(a-k)**2

def branch(x,a,b,u,p):
    # Need p * max(A+2u, A/b, 2u/(1-a))^2 > x+2u^2
    # A=k+sqrt(v) and a <= (1+2R1)/3 <= b.
    k=int(x);v=x-k;t=(x+2*u*u)/p
    def gt(C,Z):
        d=Z-C*C-v
        return d<0 or d*d<4*C*C*v
    return gt(k+2*u,t) or gt(k,b*b*t) or (2*u)**2>t*(1-a)**2

def exclude(p,r2,low=F(0),high=F(1),u=F(4,5)):
    p,r2,low,high,u=map(F,(p,r2,low,high,u))
    if not (0<p<=1 and F(1,2)<=u<=1 and 0<=r2<=1 and 0<=low<=high<=1):
        raise ValueError("probabilities or target out of range")
    first=double_exclude(p,r2,u)
    if first or (low==0 and high==1):
        return dict(double_only=first,excluded=first,extra_candidates=[])
    if low==1:return dict(double_only=False,excluded=True,extra_candidates=[])
    a,b=(1+2*low)/3,(1+2*high)/3
    x0=u*u*(1+2*r2)/(1-r2)
    xl=inv_mass(2*u*a/(1-a))
    c={x0,max(x0,xl),F(int(max(x0,xl))+1)}
    if b<1:c.add(max(x0,inv_mass(2*u*b/(1-b))))
    return dict(double_only=False,excluded=all(branch(x,a,b,u,p) for x in c),
                extra_candidates=list(map(str,sorted(c))))

def report():
    u=F(4,5)
    assert F(106,175)==2*(7-u**2)/21
    r=F(106,175)/(2*(1-F(106,175)))
    assert not exclude(F(207,1849),r)['excluded']
    assert exclude(F(3,25),r)['double_only']
    assert F(7,32)/(2*(1-F(7,32)))==F(7,50)
    assert F(1,3)/(2*(1-F(1,3)))==F(1,4)
    # Positive six-state test. All powers of this discrete-time chain are Markov.
    x,y,a=F(72,100),F(15,100),F(1,10)
    assert min(1+a*t+c*(x+y*t) for t,c in product((-1,1),(-1,2)))>0
    p,r,r2=packed(([F(1),a],[x,y]))
    assert p>F(1,4) and r<F(1,10) and r2>F(9,50)
    new=exclude(F(1,4),F(9,50),high=F(1,10))
    assert not new["double_only"] and new["excluded"]
    assert 3*u*u*p*(1+2*r2)**2<=(1-r2)*(1+2*r)**2
    count=0
    for v in (F(1,2),F(2,3),F(4,5),F(1)):
        for t in (v,(v+1)/2,F(1)):
            for i,j,k in product(range(1,10),repeat=3):
                pr,s,h=packed(([F(1),F(i,10),F(j,10)],[t,F(k,10)]))
                if not (0<=s<=1 and 0<=h<=1):continue
                assert not exclude(pr,h,s,s,v)['excluded']
                assert not exclude(pr*F(99,100),h*F(99,100),max(0,s-F(1,100)),min(1,s+F(1,100)),v)['excluded']
                count+=2
    return dict(slow_null_cases=count,six_state=[str(p),str(r),str(r2)],
                optional_interval=new,double_threshold="207/1849",label_threshold="106/175")

def label(x):
    b=F(x)
    if not 0<=b<=F(2,3):raise ValueError("Use label endpoints within [0,2/3]")
    return b/(2*(1-b))

if __name__=="__main__":
    ps=argparse.ArgumentParser(description=__doc__)
    ps.add_argument("--purity",type=F)
    ps.add_argument("--double-label-low",type=F)
    ps.add_argument("--short-label-low",type=F,default=F(0))
    ps.add_argument("--short-label-high",type=F,default=F(2,3))
    ps.add_argument("--u",type=F,default=F(4,5))
    a=ps.parse_args()
    if a.purity is None and a.double_label_low is None:out=report()
    elif a.purity is None or a.double_label_low is None:ps.error("Supply purity and double-label-low together")
    else:out=exclude(a.purity,label(a.double_label_low),label(a.short_label_low),label(a.short_label_high),a.u)
    print(json.dumps(out,sort_keys=True,indent=2))
