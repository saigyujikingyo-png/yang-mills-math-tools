#!/usr/bin/env python3
"""Finite combinatorial checks for the four-arm construction, entirely rational."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

def weights(word):
    # Marginal of one or two signs, summing out the common scale 2 bias.
    assert len(word)<=2
    return 1 if len(word)==1 else 784+3*word[0]*word[1]

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def arm(j,ys,zs):
    path=[(0,0,0)]
    def walk(i,s):
        w=list(path[-1]);w[i]+=s;path.append(tuple(w))
    for a,b in zip(ys,zs):
        for _ in range(4):
            walk(j,1)
        walk(1-j,a)
        walk(2,b)
    for _ in range(4):
        walk(j,1)
    assert len(set(path))==len(path)
    for tip in [path[0],path[-1]]:
        for p in path:
            assert 4*max(abs(p[i]-tip[i]) for i in range(3) if i!=j)<=abs(p[j]-tip[j])
    return path

def loops(m):
    letters=list(product((-1,1),repeat=m))
    shapes={}
    for j,y,z in product((0,1),letters,letters):
        shapes[j,y,z]=arm(j,y,z)
    for a,b,c,d in product(letters,repeat=4):
        A=shapes[0,a,b]
        B=shapes[1,c,d]
        points=A+[add(A[-1],p) for p in B[1:]]
        points.extend(add(B[-1],p) for p in A[-2::-1])
        points.extend(B[-2::-1])
        assert len(points)==24*m+17 and points[0]==points[-1]
        assert len(set(points))==24*m+16
        area=sum(x[0]*(y[1]-x[1]) for x,y in zip(points,points[1:]))
        assert area==16*(m+1)**2-sum(a)*sum(c)
        assert 15*m*m<=area<=65*m*m
        for origin in product(range(m),repeat=3):
            p=[add(origin,x) for x in points]
            assert -2*m<=min(map(min,p)) and max(map(max,p))<=6*m+4
            edges=frozenset(tuple(sorted(v)) for v in zip(p,p[1:]))
            assert len(edges)==24*m+16
            yield edges,prod(weights(w) for w in (a,b,c,d)) if m<=2 else 1

def test_pairs(m):
    ids={}
    masks=[]
    for E,w in loops(m):
        z=sum(1<<ids.setdefault(edge,len(ids)) for edge in E)
        masks.append((z,w))
    total=sum(w for _,w in masks)
    if m==1:
        assert total==16
    elif m==2:
        assert total==3136**4*8
    hist=Counter()
    for i,(x,w) in enumerate(masks):
        hist[x.bit_count()]+=w*w
        for j in range(i):
            y,v=masks[j]
            hist[(x&y).bit_count()]+=2*w*v
    assert sum(hist.values())==total**2
    mean=Q(sum(j*n for j,n in hist.items()),total**2)
    beta=40000000
    overlap=sum(n*((1+Q(4,beta))**j-1) for j,n in hist.items())/(4*total**2)
    assert overlap<=Q(55000,m*beta)
    assert mean<=Q(16*121,m)
    print("m",m,"loops",len(masks),"ordered pairs",len(masks)**2,
          "mean intersection %.8f"%float(mean),"overlap upper %.11g"%float(overlap))

def scalar():
    assert Q(6,7)**4>Q(1,2)
    assert 16**4*4**3<48**4
    assert 1+1600+2*25*48**2/40<4500
    a=Q(336,10**7)
    assert a/(1-a)<=2*a<Q(1,9000)
    assert 2*672//3==448 and 448*121<55000
    assert 256*121<55000
    for s in range(1,1025):
        n=1 if s==1 else 2**((s//2).bit_length()-1)
        assert 4*n>=s
        for b in range(n):
            start=((b+n-1)//n)*n
            assert b<=start and start+n<=b+s
    print("dyadic inclusion, probability constants and cost prefactor verified")

if __name__=="__main__":
    scalar()
    test_pairs(1)
    test_pairs(2)
    print("m 3 exhaustive simple closed paths",sum(1 for _ in loops(3)))
    print("all path checks passed")
