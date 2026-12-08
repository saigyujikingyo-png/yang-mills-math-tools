"""Exact rational midpoint and repeated-pin kernel identities on finite models."""
from fractions import Fraction as F
from random import Random
rng=Random(34034)

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a):return sum(row[i] for i,row in enumerate(a))
def ident(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def power(a,n):
    b=ident(len(a))
    for _ in range(n):b=mm(b,a)
    return b
def restrict(a,ix):return [[a[i][j] for j in ix] for i in ix]
def sector(a,s):
    h=len(a)//2
    return [[a[i][j]+s*a[i][j+h] for j in range(h)] for i in range(h)]
def envelope(a,b,c):
    assert all(x/c<=y<=c*x for row,col in zip(a,b) for x,y in zip(row,col))

count=points=traces=0
# 2 center labels, 2 retained coordinates, 2 pin coordinates, uniform reference.
for case in range(24):
    n=8;h=4;ix=[0,2,4,6]
    X=[[F(rng.randrange(1,10),10) for j in range(3)] for i in range(n)]
    A=mm(X,list(zip(*X)))
    A=[[(A[i][j]+A[i^h][j^h])/2 for j in range(n)] for i in range(n)]
    # Pointwise two-step single-slice conditional ratio, c=e^Lambda.
    c=F(1)
    for k in ix:
        for i in range(n):
            for j in range(n):
                r=2*A[i][k]*A[k][j]/(A[i][k]*A[k][j]+A[i][k+1]*A[k+1][j])
                c=max(c,r,1/r)
    Ap=[[2*x for x in row] for row in restrict(A,ix)]
    for m in (1,2,3):
        R=power(A,m);R2=mm(R,R)
        B=[[2*sum(R[i][k]*R[k][j] for k in ix) for j in range(n)] for i in range(n)]
        C=[[2*x for x in row] for row in restrict(R2,ix)]
        D=power(Ap,2*m)
        envelope(R2,B,c);envelope(C,D,c**(2*m-1))
        points+=n*n+len(ix)**2
        for s in (-1,1):
            Bs,Cs=sector(B,s),sector(C,s)
            for k in (1,2,3):
                assert tr(power(Bs,k))==tr(power(Cs,k))
                traces+=1
        count+=1
print('PASS',count,'rational bridge cases;',points,'pointwise checks;',traces,'sector trace identities')
