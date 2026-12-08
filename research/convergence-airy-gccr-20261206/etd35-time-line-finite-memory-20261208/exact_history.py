"""Exact rational finite-chain replay: time-local normalizer, caps and cross ratios."""
from fractions import Fraction as F
from random import Random
from itertools import product
rng=Random(35035)
def mm(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def diag(a):return [[v if i==j else F(0) for j in range(len(a))] for i,v in enumerate(a)]
def norm(v):s=sum(v);return [x/s for x in v]
def mat(K,g,i,j):
    a=diag(g[i]);z=F(1,2)
    for t in range(i,j):a=mm(mm(a,K[t]),diag([z*x for x in g[t+1]]))
    return a
# Fix all initial and final weights, keep actual normalization; measured cross-ratios.
def envelope(A):
    return max(A[i][j]*A[k][l]/(A[i][l]*A[k][j]) for i,j,k,l in product(range(2),repeat=4))
count=0
for _ in range(120):
    N=8;r=3;K=[[[F(rng.randint(1,9)) for j in range(2)] for i in range(2)] for t in range(N)]
    g=[[F(rng.randint(1,9)) for i in range(2)] for t in range(N+1)]
    A=mat(K,g,0,N);Z=sum(map(sum,A))/2;A=[[x/(2*Z) for x in row] for row in A]
    L=[sum(row) for row in A];R=[sum(col) for col in zip(*A)];c=envelope(A)
    for i,j in product(range(2),repeat=2):assert L[i]*R[j]/c<=A[i][j]<=c*L[i]*R[j]
    Zhat=sum(g[0])/2;bud=F(1)
    for t in range(1,N+1):
        s=max(0,t-1-r);M=mat(K,g,s,t-1);p=norm([sum(col) for col in zip(*M)])
        Zhat*=sum(p[i]*K[t-1][i][j]*g[t][j]/2 for i,j in product(range(2),repeat=2))
        if s:bud*=envelope(M)
    assert Z/bud<=Zhat<=Z*bud
    # Two arbitrary caps, and actual endpoint marginals. Cross ratio unchanged.
    u=[F(rng.randint(1,9)) for i in range(2)];v=[F(rng.randint(1,9)) for i in range(2)]
    A=[[A[i][j]*u[i]*v[j] for j in range(2)] for i in range(2)];z=sum(map(sum,A));A=[[x/z for x in row] for row in A]
    assert envelope(A)==c
    L=[sum(row) for row in A];R=[sum(col) for col in zip(*A)]
    for i,j in product(range(2),repeat=2):assert L[i]*R[j]/c<=A[i][j]<=c*L[i]*R[j]
    count+=1
print('PASS',count,'exact Fraction chains; cross-ratio, capped marginals and cumulative normalizer')
