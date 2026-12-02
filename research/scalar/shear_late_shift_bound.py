"""Both signed Gram endpoints and the uniform late-order four-leg ceiling."""
from fractions import Fraction as F
import json

import sympy as sp


def bridge():
    transition=sp.Matrix([[6,2,0],[2,5,1],[0,1,7]])/8
    result=[]
    for source in ((1,-4,3),(3,-2,-1)):
        v=sp.Matrix(source)
        propagated=transition**4*v
        z=propagated-v*(v.dot(propagated)/v.dot(v))
        cols=sp.Matrix.hstack(z,transition*z,transition**2*z)
        # Fix the same pair of outside sites, then sum over two independent midpoint draws.
        W=sp.zeros(3)
        for x in range(3):
            for y in range(3):
                weights=[transition[x,u]*transition[u,y] for u in range(3)]
                for u in range(3):
                    for s in range(3):
                        delta=(cols.row(u)-cols.row(s)).T
                        W+=weights[u]*weights[s]/(6*sum(weights))*delta*delta.T
        D=W[0,0]+2*W[1,1]+W[2,2]
        C=W[0,2]-W[1,1]
        plus,minus=D+2*C,D-2*C
        assert 0<=min(plus,minus)<=max(plus,minus)<=z.dot((sp.eye(3)-transition**4)*z)/3
        result.append({'source':source,'C':str(C),'D':str(D),'plus':str(plus),'minus':str(minus),
                       'relative_improvement':float(2*abs(C)/D)})
    return result


def dot(x,y): return sum(a*b for a,b in zip(x,y))


def finite_bound_tests():
    p=(F(3,4),F(4,5),F(7,8))
    v=(F(2,3),F(2,3),F(-1,3))
    A=tuple((1-x*x)/(1+x*x) for x in p)
    def apply(x,k):return tuple(c*b**k for c,b in zip(x,p))
    counts=0
    for d in (1,3,5,7):
        m=(d-1)//2
        B=max(p)**(4*d)
        for n in (1,3,9):
            y=apply(v,4*d*n)
            z=tuple(a-b*dot(y,v) for a,b in zip(y,v))
            L=dot(z,z);R=dot(z,apply(z,4*d))
            absolute=F(0)
            for i in range(d+1):
                e=(1,(-1)**i,(-1)**(i//2))
                ae=tuple(a*b for a,b in zip(A,e))
                def V(x,y):return dot(x,ae)*dot(y,ae)/dot(e,ae)
                x=apply(z,i)
                absolute+=abs(V(x,apply(x,d))-V(apply(x,m),apply(x,m+1)))
            xi=1-R/(B*L); ratio=2*absolute/L  # V_i-A/2 has half the form bound.
            assert ratio<=xi or (ratio-xi)**2<=xi
            counts+=1
    return counts


def atomless(n):
    # Spectral measure 2(1-x)dx on [0,1]; inverse first gap moment is exactly two.
    def c(k): return F(2,(k+1)*(k+2))
    L=c(2*n)-c(n)**2
    R=c(2*n+1)-2*c(n)*c(n+1)+c(n)**2*c(1)
    xi=1-R/L
    assert L>=F(4)**(n-1)*(c(2)-c(1)**2)**n
    return {'n':n,'ratio':str(R/L),'xi':str(xi),'relative_cross_ceiling':(float(xi)**.5+float(xi))/2}


def random_kernel_midpoint():
    p=(F(1,5),F(3,4),F(7,8));b=max(p)
    A=tuple((1-x*x)/(1+x*x) for x in p); z=(F(2,3),F(-1),F(3,5));L=dot(z,z)
    count=0
    for d in (1,2,3,5,12):
        T=tuple(x**(4*d) for x in p);B=b**(4*d);y=tuple(1-x/B for x in T)
        loss=sum((1-t)*v*v for t,v in zip(T,z)); xiL=sum(yy*v*v for yy,v in zip(y,z))
        exact_budget=sum((1-t)*yy**2*v*v for t,yy,v in zip(T,y,z))
        S=M=scaled=dist=F(0)
        mid=tuple(x**d*v for x,v in zip(p,z))
        for i in range(2*d+1):
            w=1 if i in (0,2*d) else 2
            e=(1,(-1)**i,F(i+1,d+1));ae=tuple(a*v for a,v in zip(A,e));den=dot(ae,e)
            def V(x):return dot(x,ae)**2/den
            leg=tuple(x**i*v for x,v in zip(p,z));adj=b**(i-d)
            S+=w*V(leg);M+=w*V(mid);scaled+=w*adj**2*V(mid)
            dist+=w*V(tuple(u-adj*v for u,v in zip(leg,mid)))
        assert max(S,M)<=loss and dist<=exact_budget<=xiL<=L
        assert b**(2*d)*M<=scaled<=M/b**(2*d)
        assert S+scaled-dist<=0 or (S+scaled-dist)**2<=4*S*scaled
        count+=1
    return count


if __name__=='__main__':
    print(json.dumps({'both_signs':bridge(),'finite_exact_checks':finite_bound_tests(),
                      'midpoint_different_kernels_exact_checks':random_kernel_midpoint(),
                      'atomless_control':[atomless(n) for n in (4,16,64,256,4096)]},indent=2))
