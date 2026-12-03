"""Finite codebooks, conditional likelihoods, exact spectral residuals."""
import json
from fractions import Fraction as Q
from itertools import combinations
from math import factorial


def area(a,b,A):
    pieces=sorted({a,b}|{v for v in A if a<v<b}|
                  {(x+y)/2 for x,y in zip(A,A[1:]) if a<(x+y)/2<b})
    d=lambda t:min(abs(t-v) for v in A)
    return sum((y-x)*(d(x)+d(y))/2 for x,y in zip(pieces,pieces[1:]))


def main():
    code=0
    for m in range(1,6):
        for A in combinations([Q(k,4) for k in range(-3,4)],m):
            for left,right in combinations([Q(i,3) for i in range(-3,4)],2):
                assert area(left,right,A)>=(right-left)**2/(4*m)
                code+=1
        assert area(Q(0),Q(1),[Q(2*i+1,2*m) for i in range(m)])==Q(1,4*m)
    # Alternating-series bounds in Machin's identity.
    at=lambda x,n:sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
    upper=16*at(Q(1,5),5)-4*at(Q(1,239),2)
    assert 81*upper**2<800
    el=sum(Q(1,factorial(n)) for n in range(7))
    assert Q(8)/(1-1/el)**2<Q(81,4)
    offsets=[{(0,0,0),(0,0,1)}]*2+[{(0,0,0),(1,0,0),(0,1,0)}]
    shifts={tuple(x-y for x,y in zip(a,b)) for S in offsets for a in S for b in S}
    assert len(shifts)==9 and max(len(S) for S in offsets)==3
    # Vary X while the old arm is fixed. Future law transforms by normalized tilt.
    posterior=0
    for w in [1,3,7]:
        for y in [2,5,8]:
            for x in [1,4,9]:
                p=[Q((w+x)*(x+y)*t*x**i) for i,t in enumerate([1,4,3])]
                q=[v/sum(p) for v in p]
                assert q==[Q(t*x**i,1+4*x+3*x*x) for i,t in enumerate([1,4,3])]
                mean=sum(i*v for i,v in enumerate(q))
                var=sum((i-mean)**2*v for i,v in enumerate(q))
                assert var<=x*x*Q(7,16)
                posterior+=1
    rows=0
    for atoms in [((Q(1),3),(Q(3,4),2),(Q(1,2),5),(Q(0),1)),
                  ((Q(7,8),2),(Q(1,16),1)),((Q(2,3),2),),
                  ((Q(1),1),(Q(1,2),1),(Q(1,4),10**9))]:
        C=lambda n:sum(w*x**n for x,w in atoms)
        top,W=atoms[0]
        b=atoms[1][0] if len(atoms)>1 else Q(0)
        for n in range(2,27):
            r=C(2*n+1)/C(2*n)
            R=lambda j:C(2*n+j+2)-2*r*C(2*n+j+1)+r*r*C(2*n+j)
            z=R(0)*C(2*n)
            d=(r*(C(n-1)-C(n+1))-C(n)+C(n+2))*C(2*n)
            u=v=0
            for (x,a),(y,c) in combinations(atoms,2):
                if not y:continue
                bracket=1-y*y-(y/x)**(n+1)*(1-x*x)
                assert x*x-y*y<=bracket<=1
                u+=a*c*(x*y)**(2*n)*(x-y)**2
                v+=a*c*(x-y)*x**(2*n)*y**(n-1)*bracket
            assert (u,v)==(z,d)
            assert top-r<=top*C(0)*(b/top)**(2*n)/W
            if not b:assert R(0)==d==0
            else:assert z>0 and d>0 and R(0)>R(1)
            rows+=1
    print(json.dumps(dict(intervals=code,sign_offsets=len(shifts),posterior=posterior,residual=rows),sort_keys=True))


if __name__=="__main__":main()
