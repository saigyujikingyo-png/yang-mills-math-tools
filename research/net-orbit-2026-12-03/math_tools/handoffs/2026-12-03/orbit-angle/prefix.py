"""Exact prefix and signed spatial subtraction on a reversible positive two-bit kernel."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json

def sqrtq(x):
    a=F(isqrt(x.numerator),isqrt(x.denominator))
    assert a*a==x
    return a

def check(r,s):
    # Square root amplitudes from two independent circles; translations move bit 0.
    xs=list(product([0,1],repeat=2))
    # Rational unit circle. Each channel has amplitudes u>=v>0.
    def uv(t):return ((1-t*t)/(1+t*t),2*t/(1+t*t))
    a,b=uv(r); c,d=uv(s)
    assert a>b>0 and c>d>0 and a*a+b*b==c*c+d*d==1
    v=lambda x,y:(a if x[0]==y[0] else b)*(c if x[1]==y[1] else d)
    u=lambda x,y:v(x,y)**2
    q=(a-b)**2/2
    C0=(a-b)**2/2+(c-d)**2/2
    exact=1-((a+b)*(c+d)/2)**2
    gamma=F(329,1000)
    S=lambda x,y:gamma*(1-(v(x,y)+v(x,(1-y[0],y[1])))/(2*v(x,y)))
    sub=sum(u(x,y)*S(x,y)/4 for x in xs for y in xs)
    assert sub==gamma*q and C0-exact==q*(c-d)**2/2
    net=prod_h=weighted=0
    for i in [0,1]:
        for eth in product([0,1],repeat=i):
            ys=[y for y in xs if y[:i]==eth]
            for x,xp in product(xs,repeat=2):
                px=lambda state:sum(u(state,y) for y in ys)
                den=px(x); other=px(xp)
                pin=lambda state,k:sum(u(state,y) for y in ys if y[i]==k)/px(state)
                h=sum((sqrtq(pin(x,k))-sqrtq(pin(xp,k)))**2/2 for k in (0,1))
                # Actual branch prefixes. The subtraction reads completions from x alone.
                conditional=sum(u(x,y)*S(x,y) for y in ys)/den
                net+=den*(2*h-conditional)/32
                prod_h+=sqrtq(den*other)*h/16
                weighted+=den*(2*sqrtq(other/den)*h-conditional)/32
    assert prod_h==exact
    assert net==C0-sub and weighted==exact-sub
    # The invariant spectator bit can change while every translation score is fixed.
    return q,net,weighted

def main():
    rows=[]
    for i in range(3,15):
        group=set()
        for j in range(3,13):
            q,net,corr=check(F(1,i),F(1,j))
            group.add(q)
            rows.append((q,net,corr))
        assert len(group)==1
    return dict(dual_checks=len(rows),fixed_charge=str(rows[0][0]),
                first_two_costs=[list(map(str,t[1:])) for t in rows[:2]],
                nonzero_majorant_slacks=sum(n>w for q,n,w in rows))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(main(),indent=2))
