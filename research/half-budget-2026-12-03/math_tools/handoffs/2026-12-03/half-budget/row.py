"""Exact tilted residuals. All examples have explicitly known moments."""
from fractions import Fraction as F
from math import factorial
from itertools import combinations
import json


def solve(A, y):
    m = [list(map(F, row)) + [F(rhs)] for row, rhs in zip(A, y)]
    for i in range(len(m)):
        assert m[i][i] > 0
        m[i] = [a / m[i][i] for a in m[i]]
        for j in range(len(m)):
            if i != j:
                m[j] = [a - m[j][i] * b for a, b in zip(m[j], m[i])]
    return [r[-1] for r in m]


def rise(a,k):
    v=F(1)
    for i in range(k):
        v*=F(a+i,i+1)
    return v


def one(C,n,r,d,k):
    A=[[C(n+r+d*(i+j)) for j in range(k)] for i in range(k)]
    p=solve(A,[-C(n+r+d*(i+k)) for i in range(k)])+[F(1)]
    def read(u):return sum(c*C(u+d*i) for i,c in enumerate(p))
    def norm(u):return sum(c*read(u+d*i) for i,c in enumerate(p))
    assert all(read(n+r+d*i)==0 for i in range(k))
    J=(-1)**k*(read(n-1)-read(n+1))
    N=norm(2*n)
    a,c=F(r+1,d),F(r-1,d)
    g=min(F(1),F(2,r+1))*min(F(1),rise(a,k))
    assert J>=g*norm(n-1)>=g*N>0
    assert J>=(rise(a,k)-rise(c,k))*N
    if n>=2:assert norm(2*n-4)>=N
    return p,N,J,read(n)


def det(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**i*b*det([r[:i]+r[i+1:] for r in a[1:]]) for i,b in enumerate(a[0]))


def main():
    def atoms(xs):
        return lambda u: sum(x**u for x in xs)/len(xs)
    sources = [atoms([F(i,6) for i in range(7)]),atoms([F(i,7) for i in range(1,7)]),
               lambda u:F(1,u+1),lambda u:F(2,u+2)]
    count=sparse=0
    for C in sources:
        for n in (1,2,3,7,14):
            for r in sorted({0,n//2,n}):
                for d in (1,2,5):
                    for k in (1,2,3,4):
                        one(C,n,r,d,k)
                        count+=1
        for k in (1,2,3,4):
            for times in combinations(range(k,k+6),k):
                H=[[C(i-j)-C(i+j) for i in times] for j in range(1,k+1)]
                assert (-1)**(k*(k-1)//2)*det(H)>0
                sparse+=1
    C=atoms([F(1,4),F(3,4)])
    n=3
    rho=(C(n)-C(n+2))/(C(n-1)-C(n+1))
    N=C(2*n+2)-2*rho*C(2*n+1)+rho*rho*C(2*n)
    assert N>0 and C(n)-C(n+2)-rho*(C(n-1)-C(n+1))==0
    uniform=[]
    for n in (1,4,16,64,256):
        p,N0,J,w=one(sources[2],n,n,1,1)
        assert N0==F(1,(2*n+2)**2*(2*n+3))
        assert w*w/N0==F(n*n*(2*n+3),(n+1)**2*(n+2)**2)
        uniform.append([n,str(w*w/N0),str(J)])
    print(json.dumps(dict(tilted=count,sparse=sparse,zero_row=[str(rho),str(N)],
                          uniform=uniform),indent=2))


if __name__=='__main__':main()
