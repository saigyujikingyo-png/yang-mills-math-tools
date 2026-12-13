"""Exact finite comparisons of product generators, operator tails and ring placement."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json

def mat(T,S):
    return [[sum(a*b for a,b in zip(row,column)) for column in zip(*S)] for row in T]

def power(T,k):
    n=len(T)
    V=[[F(i==j) for j in range(n)] for i in range(n)]
    while k:
        if k%2:
            V=mat(V,T)
        T=mat(T,T)
        k//=2
    return V

def trace(T):
    return sum(row[i] for i,row in enumerate(T))

def normsquared(T):
    return sum(v*v for row in T for v in row)

def plus(T,S,alpha=F(1)):
    return [[a+alpha*b for a,b in zip(x,y)] for x,y in zip(T,S)]

def w(T,s):
    return prod(T[a][b] for a,b in zip(s,s[1:]+s[:1]))

def rank_one(T,x):
    return [[len(T)*T[i][x]*T[x][j] for j in range(len(T))] for i in range(len(T))]

def matrix(n,a):
    return [[a*int(i==j)+(1-a)/n for i in range(n)] for j in range(n)]

def compare(q,a,r,n):
    P=matrix(q,a)
    T=power(P,r)
    H=power(P,r//2)
    assert mat(H,H)==T and all(v>=0 for row in T for v in row)
    # Constant diagonal gives a uniform law for quadrature.
    K=1+(q-1)*a**r
    assert K==trace(T)
    B=[rank_one(H,i) for i in range(q)]
    assert all(normsquared(U)==K**2 for U in B)
    assert all(sum(U[i][j] for U in B)==q*T[i][j] for i in range(q) for j in range(q))
    err=F(1,8)
    den=pow(2,10)
    # n terms on the circle, and a deliberately unbalanced positive grid.
    # Take den equally weighted copies of a full uniform grid plus one extra atom.
    C=[[ (den*q*T[i][j]+B[0][i][j])/(den*q+1) for j in range(q)] for i in range(q)]
    residual=normsquared(plus(C,T,-1))
    assert residual<=K*K/(den*q+1)
    delta=2*K/(den*q+1)
    assert residual<=delta**2
    e1=F(0)
    tt=trace(power(T,n))
    cc=trace(power(C,n))
    tv=F(0)
    for z in product(range(q),repeat=n):
        actual=w(T,z)
        test=w(C,z)
        tv+=abs(actual/tt-test/cc)/2
        e1+=abs(actual-test)
    # The diagonal is constant. The envelope in (I4) is exact pointwise on the diagonal.
    assert q**n*T[0][0]**n==K**n
    assert tt==1+(q-1)*a**(r*n)
    cap=n*delta*K+(1+delta)**n-1-n*delta
    assert tv<=e1/tt<=cap and cap<err
    return tv

def shared(a,r,N):
    p=matrix(2,a)
    v=power(p,r)
    z=power(p,N-r)
    q=power(p,r//2)
    b=power(p,(N-r)//2)
    k=trace(power(p,N))
    shared=0
    chi=F(0)
    for i,j in product(range(2),repeat=2):
        total=0
        for x,y in product(range(2),repeat=2):
            h=q[x][i]*q[i][y]*b[y][j]*b[j][x]
            assert h/k <= (trace(q)*trace(b))**2/(16*k)
            total+=h
        # Given i,j the x and y factors separate.
        chi+=sum(4*(q[x][i]*q[i][y]*b[y][j]*b[j][x])**2/(total*k)
                 for x,y in product(range(2),repeat=2))
        shared+=total
    assert shared==k
    for x,y in product(range(2),repeat=2):
        assert sum(q[x][i]*q[i][y]*b[y][j]*b[j][x]
                   for i,j in product(range(2),repeat=2))==v[x][y]*z[y][x]
    assert chi<=(trace(q)*trace(b))**2/k
    return chi

def main():
    if not __debug__:
        raise RuntimeError("run with assertions")
    ts=[compare(q,F(i,8),r,n) for q in (2,3) for i in (1,3,5,7)
        for r in (2,4,6) for n in (2,3,4,5,6)]
    xs=[shared(F(i,8),r,N) for i in (1,3,5,7) for r in (2,4,6) for N in (12,20,24)]
    print(json.dumps(dict(ring_cases=len(ts),max_tv_high_1e9=int(max(ts)*10**9)+1,
                          shared_cases=len(xs),max_chi_high_1e9=int(max(xs)*10**9)+1),indent=2))

if __name__=="__main__":
    main()
