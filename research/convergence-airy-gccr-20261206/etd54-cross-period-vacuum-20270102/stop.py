"""Deterministic controls of the moving stop, recursion and observability caveat."""
from fractions import Fraction as Q
from math import log, ceil
from random import Random

rng=Random(5471)
pairs=0
for N in range(1,70):
    L=[1]+[rng.choice([3,5,7,11]) for _ in range(N)]
    prefix=[1]
    for v in L[1:]:
        prefix.append(prefix[-1]*v)
    n=prefix[-1]
    B=[16+log(v) for v in prefix]
    T=[8*b**(1/16) for b in B]
    D=[n//v for v in prefix]
    for j in [4,8,n,3*n,max(4,n//331)] + [max(4,n//(2**i)) for i in range(1,N+1)]:
        if j<4:
            continue
        k=next((i for i in range(N+1) if j>=2*T[i]*D[i]),None)
        if k is None:
            assert j<2*T[N]
            continue
        h=4*(j//(4*D[k]))
        r=h*D[k]
        assert j<=2*r<=2*j and h>=T[k]
        if k:
            assert j/D[k]<2*T[k-1]*L[k]
        assert abs(B[k]-(16+log(n/j)+log(j/D[k])))<1e-10
        for i in range(k,N+1):
            assert r%D[i]==0 and (r//D[i])%4==0 and r//D[i]>=T[i]
        pairs+=1
# Compare two very unequal lengths in both directions. Charge only the targets.
tracks=0
for P,H in [(1,1),(1,5),(5,1),(10**10,1),(1,10**10)]:
    s=min(P,H)*16
    for N in (1,3,7,20,55):
        p=[s]
        for _ in range(N):
            p.append(p[-1]*rng.choice([3,5,11]))
        d=Q(1,p[N]**12)
        loss=Q(0)
        for i in range(N,0,-1):
            L=p[i]//p[i-1]
            delta=L**4*p[i-1]*d+Q(1,p[i-1]**12)
            loss+=p[i-1]**4*delta
            d=3*d+Q(1,p[i-1]**12)
            assert d<=Q(2,p[i-1]**12)
        assert loss<=Q(4,p[0]**7)
        tracks+=1
# Error exponent and exact dyadic weights.
assert 4*Q(1,16)+5*Q(1,128)==Q(37,128)
assert 2-Q(37,128)==Q(219,128)>1
assert sum((d+1)**(-219/128) for d in range(10000))<1+128/91
# Enlarging the first projection to identity can lower a two-reading probability.
# x=(1,-1)/sqrt2, P=e1 e1^T, Q=|+><+|. QP x has norm^2 1/4, Qx vanishes.
x=(Q(1),Q(-1))
proj=lambda x: (sum(x)/2,)*2
norm=lambda v: sum(i*i for i in v)/2
assert norm(proj((x[0],0)))==Q(1,4) and norm(proj(x))==0
print("admitted moving stops",pairs,"recursion tracks",tracks,
      "dyadic exponent 219/128; noncommuting test 1/4 to 0")
