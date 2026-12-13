"""Two energy weights and the full Hilbert–Schmidt product, in integer Z2 Wilson examples."""
from functools import lru_cache
from fractions import Fraction as Rat
import json
import numpy as np


def fixed(x,y,bits=12):
    assert x>=0 and y>0
    return int(10**bits*x//y)


def matrix(base):
    # Two-by-two spatial lattice, two spatial axes, a third time axis. One physical edge per origin.
    edges=[]
    for site in range(4):
        for direction in (1,2):
            edges.append((site,site^direction))
    gauge=sorted({sum((((s>>a)^(s>>b))&1)<<e for e,(a,b) in enumerate(edges))
                   for s in range(16)})
    reps=[x for x in range(256) if x==min(x^g for g in gauge)]
    assert len(reps)==32 and len(gauge)==8
    face=[(3<<(u*2))|(2<<((u^1)*2))|(1<<((u^2)*2)) for u in range(4)]
    sign=lambda x,f: (-1)**((x&f).bit_count())
    assert all(sign(g,f)==1 for g in gauge for f in face)
    pl=np.array([[sign(x,f) for x in reps] for f in face],dtype=object)
    mag=[base**sum(sign(x,f)==1 for f in face) for x in reps]
    el=[sum(base**(2*(8-(x^g).bit_count())) for g in gauge) for x in range(256)]
    # beta=log(base), the common factors cancel in all equal-total-length comparisons.
    T=np.array([[mag[i]*mag[j]*el[x^y] for j,y in enumerate(reps)]
                for i,x in enumerate(reps)],dtype=object)
    assert np.all(T==T.T)
    return T,pl


def trprod(a,b):
    return int((a*b.T).sum())


def example(base,rho):
    T,pl=matrix(base)

    @lru_cache(None)
    def X(k):
        return np.linalg.matrix_power(T,k)

    @lru_cache(None)
    def Z(k):
        return int(X(k).trace())

    w=3
    # Three kinds of words, each has two insertions. Products within a band must use the same field.
    tokens=[(i,i^rho) for i in range(4)]
    family=[]
    for i,j in tokens:
        family.append((pl[i],pl[j]))
    for j in (1,2,3):
        family.append((pl[0]*pl[j],pl[rho]*pl[j^rho]))
    kernels=[(T*v)@T@(u[:,None]*T) for v,u in family]
    assert any(np.any(B!=B.T) for B in kernels)
    family_sizes=(1,4,7)
    checks=0
    rows=[]
    for R in (16,20,24):
        U=X(R//2-2*w)
        for n in family_sizes:
            arr=kernels[:n]
            Q=sum(B.T@U@B for B in arr)
            Q2=trprod(Q,Q)
            assert Q2==sum(trprod(U@B@C.T,U@C@B.T) for B in arr for C in arr)
            assert Q2<=n*n*Z(R)
            baseline=sum(trprod(B@B.T,X(R-2*w)) for B in arr)
            assert 0<baseline<=n*Z(R)
            for r in (1,2,3):
                mixed=sum(trprod(X(R-2*w-r)@B,X(r)@B.T) for B in arr)
                assert 0<mixed<=n*Z(R)
                for t in range(4*r,R+1,2):
                    s=R-t
                    hi=trprod(Q,X(t//2))
                    lo=sum(trprod(X(R+s//2-2*w),B@B.T) for B in arr)
                    assert hi**2<=Q2*Z(t)
                    assert lo**2<=n**2*Z(R)*Z(2*R-t)
                    assert mixed**t<=(hi*lo)**(2*r)*baseline**(t-4*r)
                    # J >= 2 log n - log(Q2 / Z(R)) + (t/r) log(mixed/(n Z(R))).
                    assert (Z(t)*Z(2*R-t)*Q2)**r*(n*Z(R))**t >= (n*n*Z(R)**3)**r*mixed**t
                    checks+=1
            if n==7 and R==20:
                r=1
                mixed=sum(trprod(X(R-2*w-r)@B,X(r)@B.T) for B in arr)
                rows=[base,rho,n,fixed(mixed,n*Z(R)),fixed(Q2,n*Z(R)),
                      fixed(Z(R)**2,Z(4)*Z(2*R-4))]
    return checks,rows


def check():
    vals=[example(b,r) for b in (2,3,4) for r in (1,3)]
    return dict(equalities_and_inequalities=sum(c for c,_ in vals),
                scale=10**12,
                rows_R20_t4_r1=[v for _,v in vals])


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
