"""Deterministic finite tests for PTH1–22 and CB1–8, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import exp, sqrt, log, isclose
from random import Random


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return [x-y for x,y in zip(a,b)]


def norm(a):
    return dot(a,a)


def margin(a,keep,cut=0):
    return [max(0,x-max([0]+[a[j] for j in keep if j!=i])-cut)
            if i in keep else 0 for i,x in enumerate(a)]


def masks(n,p):
    for mask in range(1<<n):
        keep=[i for i in range(n) if mask>>i&1]
        yield keep,p**len(keep)*(1-p)**(n-len(keep))


def slope():
    cases=sharp=0
    rng=Random(140)
    for m in range(2,8):
        for p in [Q(1,10),Q(1,3),Q(3,5),Q(9,10),Q(1)]:
            choices=list(masks(m,p))
            for j in range(27):
                u=[rng.randrange(14) for _ in range(m)]
                v=[rng.randrange(14) for _ in range(m)]
                if j==0:
                    u=[4*m-3*i for i in range(m)]
                    v=[u[0]+1,u[1]-1]+u[2:]
                cost=0
                for keep,w in choices:
                    a,b=margin(u,keep),margin(v,keep)
                    cost+=w*norm(sub(a,b))
                    x,y=rng.randrange(5),rng.randrange(5)
                    t=norm(sub(margin(u,keep,x),margin(v,keep,y)))
                    assert sqrt(t)<=sqrt(norm(sub(a,b)))+abs(x-y)+1e-12
                assert cost<=p*(1+p)*norm(sub(u,v))
                if j==0:
                    assert cost==p*(1+p)*norm(sub(u,v))
                    sharp+=1
                cases+=1
    return cases,sharp


def transpose(A):
    return list(zip(*A))


def mm(A,B):
    Bt=transpose(B)
    return [[dot(row,col) for col in Bt] for row in A]


def ident(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def trace(A):
    return sum(row[i] for i,row in enumerate(A))


def power(A,k):
    out=ident(len(A))
    while k:
        if k&1:
            out=mm(out,A)
        A=mm(A,A)
        k//=2
    return out


def mv(A,x):
    return [dot(row,x) for row in A]


def energy(T,x):
    return dot(x,sub(x,mv(T,x)))


def heat():
    rng=Random(6140)
    cases=0
    for n in range(3,9):
        for test in range(9):
            # Nonconstant Perron amplitude, T = D^(-1/2) A A* D^(-1/2).
            A=[[rng.randrange(1,7)+(6*n if i==j else 0)
                for j in range(n)] for i in range(n)]
            B=mm(A,transpose(A))
            d=list(map(sum,B))
            T=[[B[i][j]/sqrt(d[i]*d[j]) for j in range(n)] for i in range(n)]
            k=4+2*(test%5)
            W=power(T,k//2)
            Z=trace(mm(W,W))
            G=[[x/sqrt(Z) for x in row] for row in W]
            tags=[j%3 for j in range(n)]
            eta=sum(G[i][j]**2 for i in range(n) for j in range(n)
                    if tags[i]!=tags[j])
            g=[sqrt(norm(row)) for row in G]
            f=[[sqrt(sum(x*x for x,t in zip(row,tags) if t==s))
                for s in range(3)] for row in G]
            labels=[row.index(max(row)) for row in f]
            X=Z**2/trace(power(T,2*k))
            for selection in ([0,1],[0,2],[0,1,2]):
                e0=k*sum(energy(T,row) for row,t in zip(G,tags) if t in selection)
                e=k*sum(energy(T,row) for row in G)
                p=.62
                theta=.07
                win=cost=ret=0.
                for idx,wt in masks(len(selection),p):
                    keep=[selection[i] for i in idx]
                    w=[margin(row,keep,theta*gi) for row,gi in zip(f,g)]
                    lab=[row.index(max(row)) if max(row)>0 else a
                         for row,a in zip(w,labels)]
                    assert sum(x*x for x,y,z in zip(g,lab,labels) if y!=z)<=eta/theta**2+1e-10
                    for j,col in enumerate(transpose(w)):
                        if j not in keep:
                            continue
                        mass=norm(col)
                        fee=k*energy(T,col)
                        cost+=wt*fee
                        ret+=wt*min(mass,1/X)
                        J=[i for i,t in enumerate(lab) if j==t]
                        Tj=[[T[a][b] for b in J] for a in J]
                        value=trace(power(Tj,k))
                        win+=wt*value
                        if mass>1e-12:
                            assert value+1e-10>=(1-fee/k/mass)**k
                cap=(sqrt(p*(1+p)*e0)+theta*sqrt(e))**2
                assert cost<=cap+1e-10
                if ret>1e-10:
                    assert win+1e-10>=X*ret*max(0,1-cap/k/ret)**k
                cases+=1
    return cases

def survival():
    rng=Random(141)
    cases=0
    for _ in range(240):
        n=rng.randrange(3,12)
        weights=[rng.randrange(1,11) for _ in range(n)]
        mu=[Q(t,sum(weights)) for t in weights]
        active=[rng.randrange(2) for _ in range(n)]
        active[0]=1
        d=dot(mu,active)
        f=active
        for k in range(1,8):
            blocks=[rng.randrange(4) for _ in range(n)]
            Pf=[]
            for i in range(n):
                js=[j for j in range(n) if blocks[i]==blocks[j]]
                Pf.append(active[i]*sum(f[j]*mu[j] for j in js)/sum(mu[j] for j in js))
            assert sum(mu[i]*f[i]/Pf[i] for i in range(n) if active[i])<=1
            f=Pf
            assert dot(mu,f)>=d**(k+1)
            cases+=1
    return cases


def cable():
    # Each ordered pair of lengths adds to at most q+1 if the labels differ.
    rng=Random(142)
    cases=0
    for m in range(3,21):
        q=m
        for _ in range(35):
            c=rng.choice([.1,.31,1.,2.,4.])
            lab=[rng.randrange(max(2,m-1)) for _ in range(m)]
            r=max(lab.count(i) for i in lab)
            t=[0.]*m
            for i in range(m):
                for j in range(i):
                    if lab[i]==lab[j]:
                        continue
                    s=rng.randrange(1,q+1)
                    h=rng.randrange(1,q+2-s)
                    assert (q+1-s)*(q+1-h)>=s*h
                    t[i]+=(q+1)/s-1
                    t[j]+=(q+1)/h-1
            coeff=c/((m-1)*(1+1/q))
            a=[coeff*z for z in t]
            P=sum(exp(-z) for z in a)
            Y=sum(exp(-z/2) for z in a)
            x=Y**2/(m*P)
            assert 2*P*log(Y/P)+1e-10>=dot(a,[exp(-z) for z in a])
            assert P/m<=x*exp(-coeff*(m*x-r))+1e-10
            cases+=1
    # Diagonalise the matrix of endpoint degrees in the two Schur sectors.
    # Eliminate q-1 interior sites via the tridiagonal recurrence.
    for m in [7,11,19,41,101]:
        for c in [.25,.5,1.,2.,4.]:
            eps=log(m)**(-4/3)
            def schur(a,ratio):
                z=2-a*eps/(c*m*m)
                x,y=0.,1.
                for _ in range(1,m):
                    x,y=y,z*y-x
                slope=(x+ratio)/y
                return c*m*(1-slope)-a
            assert abs(schur(0.,1.))<1e-12
            a=c*m/(m-1)
            lo=a/(1+2*eps+2*eps*a/c)
            assert schur(lo,-1/(m-1))>=-1e-10
            assert schur(a,-1/(m-1))<=1e-10
    return cases,25


if __name__=="__main__":
    print("PTH9 margin",slope(),"PTH5–15",heat(),"PTH21–22",survival())
    print("CB6–8 assignment, CB2–4 spectra",cable())

    from verify import posteriors, interpolation, transverse, meeting, product_masks
    print("TP9,14",posteriors(),"TP10,15",interpolation(),"TP16",transverse())
    print("MT2–5",meeting(),"MT6",product_masks())
