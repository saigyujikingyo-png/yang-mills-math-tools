"""Tests for (475)-(479) and transverse face terms. stdlib only, no posterior sampling."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import sqrt
from random import Random

rng=Random(470485)


def d(a,b):
    return abs(a[0]-b[0])+Q(1,4)*max(abs(x-y) for x,y in zip(a[1],b[1]))


def fee(a,b):
    return max(0,d(a,b)-a[2]-b[2])


def solve(e,nodes,cut):
    nodes=[p for p in nodes if max(abs(x-y) for x,y in zip(e[1],p[1])) <= cut]
    dist=[p[0]-p[2] for p in nodes]
    for _ in nodes:
        old=dist
        dist=[min([old[i]]+[fee(p,z)+t for z,t in zip(nodes,old)]) for i,p in enumerate(nodes)]
    return max(e[0]-cut,min([e[0]]+[fee(e,p)+t for p,t in zip(nodes,dist)]))


def brute(e,nodes):
    z=e[0]
    for length in range(1,len(nodes)+1):
        for seq in permutations(nodes,length):
            p=seq[-1]
            z=min(z,p[0]-p[2]+sum(fee(x,y) for x,y in zip((e,)+seq,seq)))
    return z


def edge(x,i):
    j=min(x[0],3000-x[0],x[0]+int(i==0),3000-x[0]-int(i==0))
    return (j,x,Q())


def run():
    total=plateaus=0
    for trial in range(120):
        x=(rng.choice([800,1500,2200]),0,0,0)
        i,j=rng.sample(range(4),2)
        def add(v,k):
            return tuple(n+(b==k) for b,n in enumerate(v))
        edges=[edge(x,i),edge(x,j),edge(add(x,i),j),edge(add(x,j),i)]
        group=[(edges[0][0],x,Q(5 if trial%2 else 0))]
        for r in (8,25,340,650):
            y=tuple(t+rng.randint(-r,r) for t in x)
            group.append((edge(y,0)[0],y,Q(rng.randint(0,16),4)))
        vals=[]
        assert 2*sum(p[2] for p in group)<Q(300-4,4)
        for e in edges:
            y=solve(e,group,300)
            assert y==brute(e,group)
            assert y==solve(e,[g for g in group if g[2]],300)
            assert 0 <= e[0]-y <= 2*sum(p[2] for p in group)
            vals.append(y)
        for a,b in product(range(4),repeat=2):
            assert abs(vals[a]-vals[b])<=d(edges[a],edges[b])
            total+=1
        if trial%2:
            assert len(set(vals))==1
            plateaus+=1
    print("gate: 480 exhaustive-vs-shortest paths, local differences",total,"forced plateaus",plateaus)


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0],-x[1],-x[2],-x[3])


def quat():
    x=[rng.gauss(0,1) for _ in range(4)]
    n=sqrt(sum(y*y for y in x))
    return tuple(y/n for y in x)


def faces():
    # A B C^-1 D^-1=1. X and Z=Ad_D h_C use the common starting frame.
    # Exact mixed directional derivative d_B(H_{D,A}X+H_{D,C}h_C).
    basis=[tuple(int(i==j) for i in range(4)) for j in (1,2,3)]
    err=0
    for t in range(500):
        A,B,D=quat(),quat(),quat()
        C=mul(inv(D),mul(A,B))
        X=(0,)+quat()[1:]
        Z=X if t%2 else (0,)+quat()[1:]
        U=mul(inv(D),mul(Z,D))
        z2=0
        for b,y in product(basis,repeat=2):
            Y=mul(mul(A,b),inv(A))
            P=mul(mul(A,mul(b,B)),inv(C))
            v=-mul(mul(X,P),mul(inv(D),y))[0]+mul(mul(P,U),mul(inv(D),y))[0]
            target=-mul(mul(tuple(x+z for x,z in zip(X,Z)),Y),y)[0]
            err=max(err,abs(v-target))
            z2+=v*v
        err=max(err,abs(z2-2*sum((x+z)**2 for x,z in zip(X,Z))))
    assert err<1.e-11
    print("mixed flat plaquette, 500 gauge frames, max error",err)


if __name__=="__main__":
    run()
    faces()
