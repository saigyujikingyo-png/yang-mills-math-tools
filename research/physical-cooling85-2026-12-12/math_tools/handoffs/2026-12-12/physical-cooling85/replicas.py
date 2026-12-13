"""Rational tests for REPLICAS, including the conditional path upper bound."""
from fractions import Fraction as Q
from itertools import permutations, product, combinations
from functools import lru_cache
from math import prod, factorial
from random import Random
from exterior import elementary

@lru_cache(None)
def signs(h):
    return [(p,(-1)**sum(p[i]>p[j] for i in range(h) for j in range(i+1,h)))
            for p in permutations(range(h))]

def amps(a,X,Y):
    return [prod(a[i][Y[p[j]]] for j,i in enumerate(X)) for p,_ in signs(len(X))]

def sign_sum(amp,h):
    return sum(v*s for v,(_,s) in zip(amp,signs(h)))

def check_obstacles():
    for a,zero in (([[3,4,5],[4,3,12],[5,5,13]],False),
                   ([[1,1,1],[1,2,3],[2,3,4]],True)):
        p=amps(a,range(3),range(3))
        assert (sign_sum(p,3)==0)==zero
        assert (sign_sum([v*v for v in p],3)==0)!=zero
        assert sum(v*v for row in a for v in row)<32**2
    print("two parity-observation obstructions")

def endpoint():
    # Periodic Z2 Wilson: spatial 1^3 has three spatial loops, temporal length 2.
    # Polarities of the three loops evolve by independent 2 by 2 matrices.
    X=list(product((-1,1),repeat=3))
    count=0
    for r in (1,2,5):
        a=[[r**sum(i==j for i,j in zip(u,v)) for v in X] for u in X]
        Z2=sum(t*t for row in a for t in row)
        nu=[(r+1)**(2*v.count(1))*(r-1)**(2*v.count(-1)) for v in X]
        assert sum(nu)==Z2
        for h in (2,3,4):
            x=list(combinations(range(8),h))
            # Repeated endpoints have zero determinant. Each remaining pair of
            # unordered subsets occurs h!^2 times, cancelling (80)'s denominator.
            obs=sum(sign_sum(amps(a,s,t),h)**2 for s in x for t in x)
            assert obs==elementary(nu,h)
            count+=len(x)**2
    print("full integer Z2 endpoint minors",count)

def finite(K,y):
    return [sum(a*b for a,b in zip(row,y)) for row in K]

def cond(amp,h):
    """Multiplying (81)-(83) by the common squared amplitude normalization."""
    n=factorial(h)
    m=n//2
    assert len(amp)==n and min(amp)>0
    s=[r for _,r in signs(h)]
    z=sum(u*u for u in amp)
    p=[Q(u*u,z) for u in amp]
    D=sign_sum(amp,h)
    if D<0:
        D=-D
        s=[-r for r in s]
    phi=Q(D**2,n)
    c=[v-r*Q(D,n) for v,r in zip(amp,s)]
    assert not sum(ci*r for ci,r in zip(c,s))
    assert sum((Q(u)-v)**2 for u,v in zip(amp,c))==phi
    # Tangency can involve strictly negative coefficients.
    if m>=2:
        S=sum(v for v,r in zip(amp,s) if r>0)
        t=Q(D,m+1)
        b=[Q(v)*(1-t/S) if r>0 else Q(v)+t for v,r in zip(amp,s)]
        assert min(b)>0 and sum(bi*r for bi,r in zip(b,s))==0
        val=sum((Q(v*v)/bi-bi)**2 for v,bi in zip(amp,b))
        assert phi<=val<=Q(4*n,m+1)*phi
    else:
        assert Q((amp[0]**2-amp[1]**2)**2,z)<=4*phi
    return p,c,phi,z

def updates(amp):
    h=3
    p,c,phi,z=cond(amp,h)
    n=len(p)
    pos={q:i for i,(q,_) in enumerate(signs(h))}
    K=[[Q(0) for _ in p] for _ in p]
    for i,(q,_) in enumerate(signs(h)):
        for u,v in combinations(range(h),2):
            a=list(q)
            a[u],a[v]=a[v],a[u]
            j=pos[tuple(a)]
            for w in (i,j):
                K[i][w]+=p[w]/(3*(p[i]+p[j]))
    assert all(sum(row)==1 for row in K)
    assert all(K[i][j]*p[i]==K[j][i]*p[j] for i in range(n) for j in range(n))
    prev=None
    # L is an unbiased control with both signs allowed, r=p.
    cost=[phi]*4
    for i in range(n):
        a=[Q(j-2,4+i) for j in range(n)]
        v=[int(i==j)+x-y for j,(x,y) in enumerate(zip(a,finite(K,a)))]
        for t in range(4):
            assert sum(u*q for u,q in zip(v,p))==p[i]
            cost[t]+=max(c[i],0)*z**2/amp[i]**3*sum(q*(u-p[i])**2 for u,q in zip(v,p))
            v=finite(K,v)
    assert all(x>=y>=phi for x,y in zip(cost,cost[1:]))
    return int(min(c)<0)

def run():
    check_obstacles()
    endpoint()
    rng=Random(1059)
    count=0
    neg=0
    for h in range(2,6):
        for i in range(60):
            a=[rng.randrange(1,1000) for _ in signs(h)]
            if h==3:
                neg+=updates(a)
            else:cond(a,h)
            count+=1
    assert neg>0
    print("posterior checks",count,"conditional updates",60,"negative projections",neg)

if __name__=="__main__":run()
