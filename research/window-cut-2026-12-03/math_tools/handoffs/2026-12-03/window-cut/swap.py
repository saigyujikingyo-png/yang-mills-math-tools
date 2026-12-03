"""Exact sign-switch and positive-transfer checks for the two-wall argument."""
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac,prod
import json
from rational import mul,tr,add,psd,sc


def signs():
    total=0
    for n in range(4,10):
        for shift in range(5):
            t=[Q(((i+shift)*5)%13-6,8) for i in range(n-1)]
            v=list(product([-1,1],repeat=n))
            p=[prod(1+u*x*y for u,x,y in zip(t,s,s[1:]))/2**n for s in v]
            assert sum(p)==1
            for j in range(1,n//2):
                for h in range(j+1,(n+1)//2+1):
                    if 2*h>n:
                        continue
                    def coeff(z):
                        # Difference of a function on two coordinates is odd.
                        def f(a,b):
                            return (3*z+1)*a+(5*z-2)*b+z*a*b+2
                        vals={(a,b):f(a,b)-f(-a,-b) for a,b in product([-1,1],repeat=2)}
                        a,b=[sum(Q(w[i]*e,4) for w,e in vals.items()) for i in range(2)]
                        assert all(e==a*x+b*y for (x,y),e in vals.items())
                        return {z-1:a,n-z:b}
                    a,b=coeff(j),coeff(h)
                    value=sum(w*sum(v*s[i] for i,v in a.items())*sum(v*s[i] for i,v in b.items())
                              for w,s in zip(p,v))
                    rhs=sum(x*y*prod(t[min(i,k):max(i,k)]) for i,x in a.items() for k,y in b.items())
                    assert value==rhs
                    total+=1
    return total


def diameter():
    count=0
    for n in range(1,12):
        for x in [Q(11,10),Q(3,2),Q(4),Q(8)]:
            T=[[x,1],[1,x]]
            A=T
            for j in range(1,n):
                A=mul(mul(A,[[Q(j+1,5),0],[0,Q(2*j+7)]]),T)
            t=((x-1)/(x+1))**n
            ratio=A[0][0]*A[1][1]/(A[1][0]*A[0][1])
            assert 1<=ratio<=((1+t)/(1-t))**2
            # Double segment and convert to the oscillator coefficient.
            assert (ratio-1)/(ratio+1)<=2*t/(1+t*t)
            count+=1
    return count


def group():
    # Non-commuting separators on a finite state grid: insert only one ordered layer.
    checks=0
    for r in range(1,12):
        X=[[Q(r+4),1,1],[1,Q(r+5),2],[1,2,Q(r+3)]]
        U=[[Q(r+1),1,0],[1,Q(r+2),1],[0,1,Q(3)]]
        S=[[Q(1),1,1],[0,1,r],[1,0,1]]
        assert psd(U) and psd(add(X,U,-1))
        A=mul(mul(tr(S),X),S)
        B=mul(mul(tr(S),U),S)
        assert psd(add(A,B,-1))
        P=A
        for _ in range(7):
            assert sum(mul(P,add(A,B,-1))[i][i] for i in range(3))>=0
            P=mul(P,A)
            checks+=1
    return checks


if __name__=='__main__':
    assert sum(Q(3,10)**n/fac(n) for n in range(5))>Q(4,3)
    assert Q(4,3)**3<4
    assert Q(1,2)-Q(3,2)*Q(3,10)==Q(1,20)
    print(json.dumps(dict(sign_pairs=signs(),double_segments=diameter(),trace_tests=group()),indent=2))
