"""Signed and positive rank certificates on ordinary finite circles.

Every assertion is integer or rational. No external packages.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]


def powers(a,n):
    v=[list(map(int,[i==j for j in range(len(a))])) for i in range(len(a))]
    ps=[v]
    for i in range(n):
        ps.append(mm(ps[-1],a))
    return ps


def pair(a,b):
    return tuple(x*y for r,s in zip(a,b) for x,y in zip(r,s))


def theta(a):
    return sum(t*t for t in a)


def scaled(u,prec=10**9):
    return [u*prec//1,-((-u*prec)//1)]


def square_le(u,s,t):
    """u <= sqrt(s)+sqrt(t)."""
    a=u*u-s-t
    return a<=0 or a*a<=4*s*t


def signed():
    # True p = diagonal mixture with independent uniform remainder.
    count=0
    exact=0
    for n,t in product([3,4,5],[F(0),F(1,4),F(1,2),F(3,4),F(1)]):
        p=[[(1-t)+t*n*(i==j) for j in range(n)] for i in range(n)]
        for pattern in range(1,1<<n):
            active=[i for i in range(n) if pattern>>i&1]
            r=len(active)
            for s in [0,1,2]:
                # Rank <= r. s=2 has cancellations and negative entries.
                if s==0:
                    q=[[n*int(i==j and i in active) for j in range(n)] for i in range(n)]
                else:
                    q=[[F(sum(((i+z)%3-1)*((j*z+1)%4-2) for z in active),s)
                        for j in range(n)] for i in range(n)]
                err=sum(abs(p[i][j]-q[i][j]) for i,j in product(range(n),repeat=2))/n**2
                for width in range(1,n+1):
                    E=[(i,j) for i,j in product(range(n),repeat=2) if (i-j)%n<width]
                    mass=sum(p[i][j] for i,j in E)/n**2
                    assert mass<=err+F(r*width,n)
                    exact+=int(mass==err+F(r*width,n) and mass and width<n and r<n)
                    count+=1
    assert exact
    # A root with an auxiliary direction at each nonzero (i,j).
    # Delta family for equality plus a signed 2x2 auxiliary test.
    root=0
    for n in range(2,7):
        for r in range(1,n+1):
            for s in [1,2,4]:
                vec=[[[sum((((i+2*z+a)%5)-2)*((j*z+g+2)%3-1) for z in range(r))
                           for a,g in product(range(2),repeat=2)] for j in range(n)] for i in range(n)]
                norm=sum(theta(x) for row in vec for x in row)
                # Counting base, sqrt P is 1/sqrt(n) on the diagonal.
                # By Cauchy the aligned overlap is at most sqrt(r/n)*norm**.5.
                # Verify by outward integer square roots.
                bits=10**18
                top=sum(isqrt(theta(vec[i][i])*bits**2)+1 for i in range(n))
                if r<n and norm:
                    assert top**2<=r*norm*bits**2
                # Test epsilon + sqrt(r/n) >= 1 using an outward lower on epsilon^2.
                eps=1+F(norm,s*s)-F(2*top,s*isqrt(n*bits*bits))
                if r<n:
                    assert eps>0 and square_le(F(1),eps,F(r,n))
                root+=1
    return dict(signed=count,sharp=exact,auxiliary=root)


def greedy(columns,mu,Q,r=12):
    """Q and atoms use the original reference. Measure-weighted HS norm."""
    n=len(mu)
    I=range(n)
    weights=[F(1,mu[i]*mu[j]) if mu[i]*mu[j] else F(0)
             for i,j in product(I,repeat=2)]
    def sq(x):
        return sum(w*v*v for v,w in zip(x,weights))
    cost=[sum(F(y*y,mu[i]) for i,y in enumerate(v) if mu[i])
          for v in columns]
    L=sum(cost)
    if not L:
        assert not sum(Q)
        return None
    atoms=[]
    for v,c in zip(columns,cost):
        if c:
            atoms.append(tuple(L*a*b/c-u for (a,b),u in zip(product(v,repeat=2),Q)))
    residual=tuple(F(0) for _ in Q)
    chosen=[]
    for z in range(1,r+1):
        def option(j):
            v=tuple(x+y for x,y in zip(residual,atoms[j]))
            return sq(v),j,v
        dist,j,residual=min(option(j) for j in range(len(atoms)))
        assert dist<=z*L**2
        chosen.append(j)
    loss=sum(abs(x) for x in residual)/r
    assert loss**2*r<=L**2
    return loss,L,chosen


def circle(a,R,b,cost,do_greedy):
    assert 0<4*b<=R and R%2==0
    mats=powers(a,R)
    T=mats[b]
    Z=tr(mats[R])
    diag=[row[i] for i,row in enumerate(mats[R])]
    I=range(len(a))
    # U_b=T^b / Z^(b/R), g_x^2=diag[x]/Z. Threshold exp(tau)=cost.
    B=[[T[i][j]*int(T[i][j]**R * Z**(R-b) <=
                     cost**R * (diag[i]*diag[j])**(R//2)) for j in I] for i in I]
    C=mm(B,B)
    D=mm(mm(B,mats[R-4*b]),B)
    P=tuple(F(x,Z) for x in pair(mats[2*b],mats[R-2*b]))
    Q=tuple(F(x,Z) for x in pair(C,D))
    loss=F(sum(pair(T,mats[R-b]))-sum(pair(B,mats[R-b])),Z)
    assert sum(P)==1 and all(0<=q<=p for p,q in zip(P,Q))
    assert 0<=1-sum(Q)<=4*loss
    # Log-convexity after clearing the common powers of Z.
    assert tr(C)**R<=cost**R*Z**(2*b)
    assert tr(D)**R<=cost**(4*b)*Z**(R-2*b)
    assert F(tr(C)*tr(D),Z)**R<=cost**(R+4*b)
    left=mm(mats[R//2-2*b],B)
    columns=[[B[u][x]*left[v][x] for x in I] for u,v in product(I,repeat=2)]
    full=[[T[u][x]*mats[R//2-b][v][x] for x in I] for u,v in product(I,repeat=2)]
    true=[mats[R//2][u][v] for u,v in product(I,repeat=2)]
    assert sum(t*t for t in true)==Z
    for row,f,t in zip(columns,full,true):
        assert sum(f)==t and all(0<=x<=y for x,y in zip(row,f))
    for coll,X in [(columns,Q),(full,P)]:
        assert tuple(F(sum(y[i]*y[j] for y in coll),Z)
                     for i,j in product(I,repeat=2))==X
    noncommute=int(mm(B,a)!=mm(a,B))
    evidence=None
    if tr(C) and do_greedy:
        mu=[F(C[i][i],tr(C)) for i in I]
        # Use unnormalized c and Q here to avoid any square root of Z.
        result=greedy(columns,mu,tuple(q*Z for q in Q))
        if result:
            err,L,selection=result
            assert L<=tr(C)*tr(D)
            evidence=dict(R=R,b=b,cut=str(cost),omega_nano=scaled(loss),
                          greedy_nano=scaled(err/Z),indices=selection)
    return noncommute,int(loss>0),evidence


def check():
    inputs=[[[3,1],[1,2]],[[5,1,2],[1,6,1],[2,1,5]],
            [[8,1,2,1],[1,6,1,1],[2,1,9,2],[1,1,2,7]]]
    sums=[0,0,0]
    selected=[]
    for n,a in enumerate(inputs,2):
        assert all(a[i][i]>sum(a[i])-a[i][i] for i in range(n))
        for R in [6,8,12,16,20,24,32]:
            for b in range(1,R//4+1):
                for cost in [F(1),F(5,4),F(3,2),F(2),F(4),F(10)]:
                    h,p,e=circle(a,R,b,cost,R==12 and b==2 and cost in (F(3,2),F(4)))
                    sums[0]+=1
                    sums[1]+=h
                    sums[2]+=p
                    if e:
                        e["states"]=n
                        selected.append(e)
    assert sums[1]>0 and len(selected)>=3
    return dict(rank=signed(),circles=sums[0],noncommuting=sums[1],
                discarded=sums[2],positive_greedy=selected)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
