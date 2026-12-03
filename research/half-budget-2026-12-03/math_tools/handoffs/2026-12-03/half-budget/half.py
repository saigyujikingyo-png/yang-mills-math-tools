"""An independent Cauchy-Binet calculation of the sign and weight in H2."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from row import det


def audit():
    count=0
    for d in (6,7,9):
        xs=[F(i,d) for i in range(d+1)]
        w=[F(2*(d-i+1),(d+1)*(d+2)) for i in range(d+1)]
        assert sum(w)==1
        c=lambda u:sum(a*x**u for a,x in zip(w,xs))
        for k in range(1,5):
            for start in (k,k+1,k+5):
                C=[[c(i-j)-c(i+j) for i in range(start,start+k)] for j in range(1,k+1)]
                direct=(-1)**(k*(k-1)//2)*det(C)
                rhs=F(0)
                for I in combinations(range(len(xs)),k):
                    a=prod(w[i]*xs[i]**(start-k)*(1-xs[i]**2) for i in I)
                    b=prod((xs[j]-xs[i])**2*(1-xs[i]*xs[j]) for i,j in combinations(I,2))
                    rhs+=a*b
                assert direct==rhs>0
                if start-k<=1:
                    H=lambda t:sum(a*x**(t+2)*(1-x*x)*(1-x)**(2*k-2) for x,a in zip(xs,w))
                    assert direct>=det([[H(i+j) for j in range(k)] for i in range(k)])>0
                count+=1
    # The compressed counterexample: compute both coefficients of det(alpha).
    ts=[F(1,5),F(7,20),F(11,20),F(7,10)]
    U=[x+F(1,100)/x for x in ts]
    A=[[sum((x**(2+j-1-i)-x**(2+j+1+i))*r**(s+t)
        for x,r in zip(ts,U)) for j in range(2) for t in range(2)]
        for i in range(2) for s in range(2)]
    mean=lambda j:2*(F(3,4)**(j+1)-F(1,4)**(j+1))/(j+1)
    B=[[(mean(2+j-1-i)-mean(2+j+1+i))*[1,0,F(1,2)][s+t]
        for j in range(2) for t in range(2)] for i in range(2) for s in range(2)]
    plus=lambda q:[[a+q*b for a,b in zip(u,v)] for u,v in zip(A,B)]
    assert det(A)<0<det(B)
    low,hi=F(0),F(1)
    while det(plus(hi))<=0:hi*=2
    for _ in range(28):
        mid=(low+hi)/2
        if det(plus(mid))<=0:low=mid
        else:hi=mid
    assert det(plus(low))<0<det(plus(hi))
    print(json.dumps(dict(H2=count,compressed=str(det(A)),large=str(det(B)),
                         root_bracket=[str(low),str(hi)]),indent=2))


if __name__=='__main__':audit()
