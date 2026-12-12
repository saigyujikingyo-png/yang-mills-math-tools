#!/usr/bin/env python3
"""Exact scalar, group, circle and geometry diagnostics. No input files."""
from fractions import Fraction as Q
from itertools import product
from math import prod, comb
from collections import Counter

def mul(A,B):
    BT=list(zip(*B))
    return [[sum(x*y for x,y in zip(a,b)) for b in BT] for a in A]

def tr(A):
    return sum(a[i] for i,a in enumerate(A))

def identity(n):
    return [[int(i==j) for i in range(n)] for j in range(n)]

def powers(T,k):
    p=[identity(len(T))]
    for _ in range(k):
        p.append(mul(p[-1],T))
    return p

def one_direction(A,B,r):
    return sum(A[i][j]*B[j][i]*r[i]/r[j]
               for i in range(len(r)) for j in range(len(r)))

def quat(a,b):
    s=1 if a*b>0 else -1
    a,b=abs(a),abs(b)
    if a==1 or b==1:
        return s*a*b
    if a==b:
        return -s
    return s*(1 if (a,b) in ((2,3),(3,4),(4,2)) else -1)*(9-a-b)

def inv(x):
    return x if abs(x)==1 else -x

def re(x):
    return x if abs(x)==1 else 0

def act(h,x):
    return tuple(quat(quat(h,u),inv(h)) for u in x)

def group_case(g):
    assert all(quat(quat(u,v),w)==quat(u,quat(v,w))
               for u,v,w in product(g,repeat=3))
    # Two loops at one vertex, projected by common conjugation. Matrix in
    # orbit-indicator coordinates. No Gauss-sector degeneracy is dropped.
    orbits=sorted(set(tuple(sorted({act(h,x) for h in g}))
                      for x in product(g,repeat=2)))
    assert sum(map(len,orbits))==len(g)**2
    rep=[x[0] for x in orbits]
    def magnetic(x):
        a,b=x
        comm=quat(quat(quat(a,b),inv(a)),inv(b))
        return 2**(1+re(comm))
    def dot(x,y):
        return sum(re(quat(inv(a),b)) for a,b in zip(x,y))
    def F(x):
        u,v=map(re,x)
        return [Q(u),Q(2*v*v-v,3)]
    f=[F(x) for x in rep]
    n=len(rep)
    tests=0
    for j in (1,2,4):
        # beta=j log 2 >= 2j/3; constants independent of Haar normalization.
        T=[[magnetic(x)*magnetic(y[0])*sum(2**(j*(2+dot(x,z))) for z in y)
            for y in orbits] for x in rep]
        assert all(len(orbits[i])*T[i][l]==len(orbits[l])*T[l][i]
                   for i in range(n) for l in range(n))
        t=powers(T,8)
        v=Q(3,2*j)
        d=[(v, Q((4*re(x[1])-1)**2,9)*v+Q(8,9)*v*v) for x in rep]
        D=[max(r[l] for r in d) for l in range(2)]
        for u in ((Q(1,9),-Q(1,8)),(Q(1,12),Q(1,16)),(-Q(1,5),Q(1,7))):
            ell=[prod((1+s*a)/(1-s*a) for s,a in zip(u,row)) for row in f]
            C=prod(1+2*a*a*p/(1-abs(a))**2 for a,p in zip(u,D))
            tilt=[]
            for sign in (1,-1):
                scale=[prod(1+2*a*a*z/(1+sign*a*w)**2
                            for a,z,w in zip(u,row,fr)) for row,fr in zip(d,f)]
                T1=[[x*scale[i] for x in row] for i,row in enumerate(T)]
                tilt.append(powers(T1,8))
            for N in (4,6,8):
                Z=tr(t[N])
                Z2=Q(tr(tilt[0][N])*tr(tilt[1][N]),Z*Z)
                for k in range(1,N):
                    r=one_direction(t[k],t[N-k],ell)/Z
                    assert 1<r<=C**min(k,N-k)
                    assert r**(2*N)<=Z2**min(k,N-k)<=C**(2*N*min(k,N-k))
                    tests+=1
    print("order",len(g),"group:",n,"Gauss orbits,",tests,"exact closed ratios with two supports and both charges")

def feature():
    tests=0
    # Polynomial F(x)=(2x^2-x)/3. Direct derivative of K F(y) with
    # respect to y, independently compare with factorial contraction.
    for x,y,beta,u in product([Q(j,3) for j in range(-3,4)],
              [Q(j,4) for j in range(-4,5)],(Q(2,3),Q(8,7),Q(5)),
              (Q(1,5),Q(-3,7))):
        f=lambda p:(2*p*p-p)/3
        d=lambda p:(4*p-1)/3
        X,Y=f(x),f(y)
        one=x*Y+d(y)/beta
        two=x*x*Y+2*x*d(y)/beta+Q(4,3)/(beta*beta)
        WW=(2*two-one)/3
        D=d(x)*d(y)/beta+Q(8,9)/(beta*beta)
        assert WW==X*Y+D
        ab=(1+u*X-u*Y-u*u*WW+u*u*D)/((1-u*X)*(1+u*Y))
        assert ab==(1+u*X)*(1-u*Y)/((1-u*X)*(1+u*Y))
        aa=(1-u*Y-u*X+u*u*WW+u*u*D)/((1-u*X)*(1-u*Y))
        assert aa==1+2*u*u*D/((1-u*X)*(1-u*Y))
        tests+=1
    print(tests,"rational half-kernel contractions including repeated differentiation")

def arc():
    tests=0
    T=[[4,1,1],[1,6,1],[1,1,5]]
    t=powers(T,24)
    for N in (16,20,24):
        Z=tr(t[N])
        def insertion(terms,u,v):
            return [[sum(c*t[s+u][i][p]*F[p]*t[v-s][p][j]
                       for c,s,F in terms for p in range(3))
                       for j in range(3)] for i in range(3)]
        def D(terms,u,v):
            B=insertion(terms,u,v)
            d=u+v
            return sum(Q(B[i][j]**2*t[N-d][i][j],Z*t[d][i][j])
                     for i in range(3) for j in range(3))
        def pair(terms,a):
            return sum(Q(c*h*t[s+a+l][i][j]*t[N-s-a-l][j][i]*F[i]*G[j],Z)
                for c,s,F in terms for h,l,G in terms
                for i in range(3) for j in range(3))
        for F,G in [([1,-1,0],[0,1,-1]),([1,0,1],[1,-1,-1])]:
            U=[(Q(1,2),1,F),(-Q(1,2),2,F)]
            H=[(Q(-1,7),1,G),(Q(1,7),3,G)]
            assert D(U+H,0,N//2)==pair(U+H,0)
            for u in range(N//4+1):
                for v in range(N//2,3*N//4-u+1):
                    assert D(U+H,u,v)<=pair(U+H,0)
                    assert D(U,u,v)>=pair(U,u)**2
                    tests+=1
    print(tests,"two-end placements: exact reflected error, outward contraction and exterior copy")

def derivative():
    tests=0
    for t in range(1,9):
        for y in (1,2):
            tang=0
            for js in product((2,3,4),repeat=t):
                x=y
                for j in js:
                    x=quat(j,x)
                tang+=re(x)**2
            assert 4*tang==3**t+(-1)**t*(4*re(y)**2-1)
            tests+=1
    print(tests,"quaternion tangent contractions through order eight")
    for b in (Q(2299188,10**6),Q(2510363,10**6)):
        D=((1+4/b)**4-1)/4
        K=2*D/9+Q(1,45)
        r=Q(1,1024)
        bound=max(1,2*K)*r/(1-r)
        up=lambda x: Q(-((-x*10**10)//1),10**10)
        assert up(bound)-Q(1,10**10)<bound<=up(bound)
        print("beta",float(b),"D <=",str(up(D)),"Q(1/1024) <=",str(up(bound)),
              "= %.10f"%float(up(bound)))

def tables():
    n=0
    for c in product(range(-2,3),repeat=5):
        if sum(c) or not any(c):
            continue
        L=sum(map(abs,c))
        a=[sum(c[:j]) for j in range(1,len(c)+1)]
        assert all(2*abs(x)<=L for x in a)
        assert -sum(x*y*abs(i-j) for i,x in enumerate(c)
                    for j,y in enumerate(c))==2*sum(x*x for x in a)
        n+=1
    for m in range(1,257):
        x=Q(2*m**2+1,12*m)
        assert Q(m*m+2*sum(j*j for j in range(m)),4*m*m)==x
        assert 4*m*x==Q(2*m*m+1,3)
    print(n,"signed zero-sum tables and 256 pairs of alternating and step heights")

if __name__=="__main__":
    tables()
    feature()
    group_case([-1,1])
    group_case([-1,1,-2,2,-3,3,-4,4])
    arc()
    derivative()
    print("all rational checks passed")
