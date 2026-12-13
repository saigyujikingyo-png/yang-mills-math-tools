"""Exact finite tests of the return identity and overlapping ring comparison."""
from fractions import Fraction as F
from itertools import product
from math import prod, comb
import json


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def add(a,b,k=1):
    return [[x+k*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def scale(a,t):
    return [[t*x for x in row] for row in a]


def inv(a):
    n=len(a)
    q=[r+s for r,s in zip(a,eye(n))]
    for i in range(n):
        assert q[i][i]
        q[i]=[v/q[i][i] for v in q[i]]
        for j in range(n):
            if j!=i:
                q[j]=[v-q[j][i]*u for v,u in zip(q[j],q[i])]
    z=[r[n:] for r in q]
    assert mm(a,z)==eye(n)
    return z


def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def dot(p,a,b):
    return sum(u*x[0]*y[0] for u,x,y in zip(p,a,b))


def duration(seed):
    A=[[F(1+((i+11)*(j+11)+i*j*seed+seed*seed+(i+j)*seed)%17)
                for i in range(5)] for j in range(5)]
    P=[[x/sum(row) for x in row] for row in A]
    # plus is the largest three marginal states
    order=sorted(range(5),key=lambda i:sum(A[i]),reverse=True)
    P=[[P[i][j] for j in order] for i in order]
    pi=[sum(A[i])/sum(map(sum,A)) for i in order]
    R=sum(pi[3:])/sum(pi[:3])
    assert 0<R<=1
    nup=[p/sum(pi[:3]) for p in pi[:3]]
    h=[[-R]]*3+[[F(1)]]*2
    T=add(eye(5),P,-1)
    f=mm(inv(add(T,[pi]*5)),h)
    assert mm(T,f)==h
    C=[x[:3] for x in P[:3]]
    U=[x[3:] for x in P[:3]]
    D=[x[3:] for x in P[3:]]
    E=[x[:3] for x in P[3:]]
    J=inv(add(eye(2),D,-1))
    V=mm(J,E)
    K=add(C,mm(U,V))
    J2=mm(J,J)
    B=mm(U,mm(J2,E))
    B2=mm(U,mm(mm(add(eye(2),D),J2),V))
    assert min(map(sum,K))==max(map(sum,K))==1
    a,b,c=eye(3),scale(eye(3),0),scale(eye(3),0)
    g=f[:3]
    for n in range(1,16):
        # independent calculation by the first two raw moments of
        # P_++ + z P_+- (I-z P_--)^(-1) P_-+
        c=add(add(mm(c,K),mm(b,B),2),mm(a,B2))
        b=add(mm(b,K),mm(a,B))
        a=mm(a,K)
        assert sum(mm([nup],b)[0])==n*R
        var=sum(mm([nup],c)[0])-(n*R)**2
        cost=(1+R)*dot(pi,h,mm(add(eye(5),P),f))
        assert var==n*cost-2*dot(nup,g,mm(add(eye(3),a,-1),g))
        assert 0<=var<=n*cost


def rings(k,d):
    # rare flags. For even k the only successful orientations alternate.
    u=F(1,4)
    p=u*u/2
    m=(p*(1-p))**(k//2)
    law=[F(comb(d,j))*p**j*(1-p)**(d-j) for j in range(d+1)]
    first=second=0
    for rows in product(range(d+1),repeat=k):
        a=prod(rows[i] if i%2 else d-rows[i] for i in range(k))
        b=prod(d-rows[i] if i%2 else rows[i] for i in range(k))
        z=F(a+b,d**k)
        w=prod(law[i] for i in rows)
        first+=w*z
        second+=w*z*z
    assert first==2*m
    assert 1<=second/first**2<=(1+1/(d*p*(1-p)))**k


def run():
    for seed in range(17):
        duration(seed)
    for k,d in [(2,3),(2,6),(4,4),(6,2),(8,2)]:
        rings(k,d)
    return {'return_variances':255,'intersecting_rings':5}


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
