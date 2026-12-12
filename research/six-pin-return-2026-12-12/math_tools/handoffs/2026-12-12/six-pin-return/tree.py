#!/usr/bin/env python3
"""Exact finite-field determinant diagnostics and rational bounds on two integrals."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from random import Random


def log_upper(x):
    assert x>0
    z=(x-1)/(x+1)
    n=48
    return 2*sum(z**(2*i+1)/(2*i+1) for i in range(n))+2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z))


def counts(n):
    # Return to the origin at time 2n on the cubic grid.
    b=c=1
    for j in range(n):
        c=(2*(2*j+1)*(n-j)**2*c)//((j+1)**3)
        b+=c
    return b*comb(2*n,n)


def integrals():
    N=22**2
    t0,t1=F(2),F(36*132,62**2)
    m=F(36**2,62**2)
    scale=10**24
    small=big=0
    for n in range(1,N+1):
        p=F(counts(n),36**n)
        if n<=4:assert p*36**n==[6,90,1860,44730][n-1]
        # floor the terms to underestimate the amount subtracted, even when negative
        v=p*(t1-F(9,16)**n-F(1,2))/(2*n)
        small+=(v*scale).__floor__()
        if n<=18:
            big+=(p*F(9,25)**n*scale/(4*n)).__floor__()
        t0,t1=t1,F(36*132,62**2)*t1-m*t0
    a,b=F("3.1252"),F("3.11111")
    upper=log_upper(49/(6*a*a))/2-F(small,scale)+F(1,6*22**3)
    second=log_upper(10/(b*b))/2-F(big,scale)
    assert upper<0 and second<0
    for q,rate in [(a,F("2.0386")),(b,F("2.0522"))]:
        g=log_upper(6/(6-q))
        assert 3/(2*g)>rate
        # Check the tangent support through x=log q up to r=21/4.
        x=F(21,4)
        # g0 positive, f(x)=1/(-log(1-x/6)), derivative wrt log x
        g0=log_upper(6/(6-q))
        gl=g0-F(1,10**16)
        assert (2*sum((q/(12-q))**(2*i+1)/(2*i+1) for i in range(48)))>gl
        z=x/q
        t=(z-1)/(z+1)
        lb=2*sum(t**(2*i+1)/(2*i+1) for i in range(10))
        assert 1/gl-q/(6-q)*lb/(g0*g0)<1/log_upper(F(8))
        assert F(2)*q/6>g0
        print("geometric mean <",q,"mean-depth coefficient >",rate)
    print("484 walk counts, two log bounds and two supporting tangents checked with rationals")


P=65537
w=256
L=4
cells=list(product(range(L),repeat=3))
V=len(cells)
edges=[(x,i) for x in cells for i in range(3)]


def determinant(a):
    t=1
    for j in range(len(a)):
        r=next(i for i in range(j,len(a)) if a[i][j]%P)
        if j!=r:
            a[j],a[r]=a[r],a[j]
            t=-t
        t=t*a[j][j]%P
        inv=pow(a[j][j],-1,P)
        for i in range(j+1,len(a)):
            f=a[i][j]*inv%P
            if f:
                a[i][j:]=[(x-f*y)%P for x,y in zip(a[i][j:],a[j][j:])]
    return t


def chords(seed):
    parent={x:x for x in cells}
    def find(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    r=Random(seed)
    out=[]
    for x,i in r.sample(edges,len(edges)):
        y=tuple((x[j]+(i==j))%L for j in range(3))
        a,b=find(x),find(y)
        if a==b:out.append((x,i))
        else:parent[a]=b
    assert len(out)==2*V+1
    return out


def modal(h):
    assert w*w%P==P-1
    kernel={(x,i,j):0 for x in cells for i in range(3) for j in range(3)}
    tree=pow(V,-1,P)
    det=1
    for k in cells:
        u=[pow(w,v,P)-1 for v in k]
        y=[pow(w,(-v)%4,P)-1 for v in k]
        lam=sum(a*b for a,b in zip(u,y))%P
        t=0
        for _ in range(h):
            t=pow(lam+2-t,-1,P)
        q=(lam+2-2*t)%P
        if lam:
            tree=tree*lam%P
            det=det*q*q%P
        else:
            det=det*q**3%P
        inv=pow(lam,-1,P) if lam else 0
        for x in cells:
            phase=pow(w,sum(a*b for a,b in zip(x,k))%4,P)*pow(V,-1,P)%P
            for i,j in product(range(3),repeat=2):
                kernel[x,i,j]=(kernel[x,i,j]+q*phase*((i==j)-u[i]*y[j]*inv))%P
    target=det*pow(tree,-1,P)%P
    for seed in range(4):
        order=chords(seed)
        a=[[kernel[tuple((c-d)%4 for c,d in zip(x,y)),i,j] for y,j in order] for x,i in order]
        assert all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(i))
        assert determinant(a)==target
    print("half width",h,"4 trees, determinant mod 65537 =",target)


if __name__=="__main__":
    integrals()
    for h in (1,2,4):
        modal(h)
