"""Exact checks except the explicitly floating analytic-disk diagnostics."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod, pi, ceil, log
from cmath import exp, phase
from itertools import product
from pathlib import Path
from random import Random
import numpy as np
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def budget():
    count=0
    for d in (3,5,7,13,101,65537):
        L=4*d
        for c,lo,hi,bmax in ((F(1,2),F(1,4),1,L//3),(2,1,3,L//2)):
            for b in sorted({0,1,bmax//2,bmax-1,bmax}):
                a=F(b,L)
                u=(c-a)/(1-a)
                assert lo <= u <= hi and a+F(c-a,u)==1
                theta=(hi-u)/(hi-lo)
                assert a+(1-a)*(theta*lo+(1-theta)*hi)==c
                if c==2: assert (1-a)*(1-theta)==F(1,2)
                else: assert (1-a)*theta==F(2,3)
                count+=1
    return count

def matrix(seed):
    r=Random(seed)
    n=16+4*(seed%3)
    m=2+2*(seed%2)
    k=3+seed%3
    ell=1
    h=n//2-2*ell
    vals=[F(1)]+[F(r.randrange(1,9),9) for _ in range(k-1)]
    op=lambda j: np.diag(np.array([x**j for x in vals],dtype=object))
    tr=lambda j: sum(x**j for x in vals)
    av=lambda v: sum(v,F(0))/len(v)
    # The kernels are not spatial translates. Diagonal responses need not coincide.
    A=[np.array([[F(r.randrange(-6,7),8) for _ in vals] for _ in vals],
                dtype=object) for x in range(5)]
    R=lambda j: av([a@op(j)@a.T for a in A])
    z=tr(n)
    K=lambda i: np.trace(R(h-i)@R(h+i))/z
    K0=K(0)
    assert K0<=K(n//4)
    F4=av([np.trace(op(n-4*ell)@a.T@a@a.T@a) for a in A])/z
    X=tr(2*m)*tr(2*n-2*m)/z**2
    nu=lambda i,j: vals[i]**(n-2*ell)*av([a[j,i]**2 for a in A])/z
    C=lambda s: sum(nu(i,j)*(vals[j]/vals[i])**s for i,j in product(range(k),repeat=2))
    assert C(m//2)**4 <= F4*X*K0
    P=[x**n/z for x in vals]
    Q=[x**(2*m)/tr(2*m) for x in vals]
    for cutoff in (F(3,4),F(1),F(6,5)):
        mass=sum(nu(i,j) for i,j in product(range(k),repeat=2) if vals[j]>=cutoff*vals[i])
        assert mass**4*cutoff**(2*m)<=F4*X*K0
        for B in (F(1,2),F(1),F(3)):
            loss=F4*sum(p for p,q in zip(P,Q) if p>B*q)
            rhs=B*K0/cutoff**(2*m)
            assert mass**2<=loss+rhs or (mass**2-loss-rhs)**2<=4*loss*rhs
    return K0<K(n//4)

def spins(n):
    return tuple(product((-1,1),repeat=n))

def mat(n,tilted):
    s=spins(n)
    def wt(x,y):
        return 1 << sum((x[i]==y[i]) + ((x[i]==y[(i+1)%n]) if tilted
                       else (x[i]==x[(i+1)%n])) for i in range(n))
    return np.array([[wt(x,y) for y in s] for x in s],dtype=object)

power=np.linalg.matrix_power
@lru_cache(None)
def rect(m,n):
    return int(np.trace(power(mat(min(m,n),False),max(m,n))))

def square(n):
    z=rect(n,n)
    K=mat(n,True)
    L=power(K@K.T,n//4)
    states=spins(n)
    shift=[states.index(x[n//2:]+x[:n//2]) for x in states]
    assert all(shift[j]==i for i,j in enumerate(shift))
    assert int(np.sum(L*L[:,shift]))==z
    zd=int(np.sum(L*L))
    a,b,c=rect(n//4,2*n),rect(3*n,n),rect(n//4,n)
    W6=F(a**4*b,z**5)
    ux,u3,u4,u=F(a,c**2),F(b,z**3),F(z,c**4),F(rect(n//2,n),c**2)
    assert 1 < F(zd,z)**6 <= W6 == ux**4*u3/u4**2 <= 1/u**6
    assert 1>=ux and 1>=u3 and 1>=u and u4>=u**3
    # Add a signed spin pair at separated layers before taking a reflected norm.
    A=np.diag([x[0] for x in states])@L@np.diag([x[-1] for x in states])
    cross=int(np.sum(A*L[:,shift]))
    assert cross**2<=int(np.sum(A*A))*zd
    # Common degeneracy and a bulk factor, each checked without logarithms.
    for bulk,g in ((3,1),(1,17),(2,10**30)):
        zp=z*g*bulk**(n*n)
        ap=a*g*bulk**(n*n//2)
        bp=b*g*bulk**(3*n*n)
        assert F(ap**4*bp,zp**5)==W6
    return {'N':n,'Z':str(z),'Zdiagonal':str(zd),'W6':str(W6),
            'strict_twist':zd>z,'Zdiagonal_over_Z':float(F(zd,z)),'W':float(W6)**(1/6)}

def caps():
    count=0
    for m in (1,2,3,6,9):
        for i in range(1,101):
            w=i/202
            for h in range(1,20):
                z=w*exp(1j*pi*h/20)
                H=2/pi*phase((1+z)/(1-z))
                assert 0<=H<=2*w+1e-14
                assert abs(exp(-1j*m*z))<=exp(m*H).real+1e-12
                count+=1
    return count

def forest():
    # In one coordinate choose all 2k labels from an integer grid.
    out=[]
    for a,k,b in ((5,1,0),(5,2,0),(5,2,1),(4,3,0),(4,4,0),(4,4,1)):
        count=0
        for v in product(range(a),repeat=2*k):
            u=sorted(v)
            if any(min(u[i]-u[i-1] if i else a, u[i+1]-u[i] if i+1<len(u) else a)>b
                   for i in range(len(u))):continue
            count+=1
            assert sum(t-s<=b for s,t in zip(u,u[1:]))>=k
        assert count<=comb(2*k-1,k)*(2*b+1)**k*a**k*prod(range(1,2*k+1))
        out.append([a,k,b,count,a**(2*k)])
    return out

def tubes():
    q=F(352,1023)
    rows=[]
    for n in (16,32,64,128):
        t=2*ceil(log(n))
        cost=F(n**4,8)*q**n
        upper=F(t*n**3,2)*q**(4*t)
        rows.append([n,t,str(cost),str(upper),float(cost),float(upper)])
    return rows

def layer():
    f=lambda t,x,n:t+x+2*n
    for n in range(4,132,4):
        for t in range(1,n):
            assert f(t,n,n)+f(2*n-t,n,n)==2*f(n,n,n)
        assert 4*f(n//4,2*n,n)+f(3*n,n,n)-5*f(n,n,n)==3*n
    return 32

def data():
    return dict(budgets=budget(),matrix_strict=sum(matrix(i) for i in range(36)),
                spin_squares=[square(i) for i in (4,8)],caps=caps(),forests=forest(),
                tubes=tubes(),layers=layer())

if __name__=='__main__':print(json.dumps(data(),indent=2))

