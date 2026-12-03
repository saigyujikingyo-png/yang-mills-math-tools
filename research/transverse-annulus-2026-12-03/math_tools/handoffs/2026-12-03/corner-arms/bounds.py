"""Deterministic checks of geometry, Hermite moments, constants and a low-frequency obstruction."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod,factorial
import json

def geometry(L):
    def st(x,i,t=1):return tuple((v+t*(i==j))%L[j] for j,v in enumerate(x))
    def active(e):
        i,(x,y,z)=e
        return (i==0 and z%2==1 and y%2==0) or (i==1 and z%2==0 and x%2==0)
    def face(x,i,j):
        return {(i,x),(j,x),(i,st(x,j)),(j,st(x,i))}
    pairs=set()
    counts=Counter()
    for x in product(*map(range,L)):
        for i,j in ((0,1),(0,2),(1,2)):
            assert sum(map(active,face(x,i,j)))<=1
        for a,b in product((1,-1),repeat=2):
            A=face(st(x,0,min(0,a)),0,2)
            B=face(st(x,1,min(0,b)),1,2)
            assert A&B=={(2,x)}
            counts.update(A|B)
            p=frozenset(filter(active,A|B))
            if x[0]%2==x[1]%2==0:
                assert len(p)==2 and p not in pairs
                pairs.add(p)
            else: assert len(p)<=1
    assert len(pairs)==prod(L) and len(counts)==3*prod(L)
    assert all(counts[e]==(8,8,12)[e[0]] for e in counts)
    return dict(shape=L,distinct_pairs=len(pairs),max_overlap=max(counts.values()))

def hermite():
    # Symmetric three-node Gaussian quadrature integrates each coordinate through degree five.
    out=[]
    for a in (Q(1,5),Q(1),Q(6,5)):
        t=a*a/3
        M=[[0]*4 for _ in range(4)]
        for z in product((-1,0,1),repeat=4):
            w=prod(Q(1,6) if x else Q(2,3) for x in z)
            v=[int(i==0)+a*x for i,x in enumerate(z)]
            n=sum(x*x for x in v)
            for i,j in product(range(4),repeat=2):
                M[i][j]+=w*((n-3*t)**2*int(i==j)+(6*t-n)*v[i]*v[j])
        expected=[3*t+9*t*t]+[1+5*t+9*t*t]*3
        assert all(M[i][j]==expected[i]*int(i==j) for i,j in product(range(4),repeat=2))
        out.append(str(t))
    return out

def constants():
    L=Q(1,1024)
    lam=Q(1,24000000)
    u=L*lam**2
    delta=u/100000
    q,r=Q(12,25),Q(7,20)
    a=(1-r)/(1+r)
    d0=(1-q)/(1+q)*a**2
    B=2*q/(1-q*q)
    assert 18+26*Q(25,2)+169*21==3892
    assert lam*(1+11676/L)<Q(1,2)
    assert 14400*delta<u/4
    floor=B*a*a*u*delta**2/128
    assert 0<floor and d0+floor<Q(2,5)
    # A transverse pi mode aliases under R=2; adding 1/1000 at p1=pi/3 is still insufficient.
    control=d0+Q(3,2000)*B*a*a
    assert d0+floor<control<Q(2,5)
    assert Q(9,20)/sum(Q(1,factorial(j)) for j in range(9)) < Q(16555,100000)
    return dict(d0=str(d0),axis_control=str(control),n2_floor=str(floor),n2_decimal=float(floor),
                scaled_noise=11676,cut_fraction=str(lam*(1+11676/L)))

def envelopes():
    # Unit disk in squared radius, a two-step extremizer with ratio r^2.
    for r in (Q(1),Q(3,2),Q(2),Q(7)):
        b=1/(1+r)
        assert r*r*b*b+1-b*b==2*b*(r*r*b+1-b)
    return 4

def chord():
    # e^-2 via the positive expansion of e^2 and a geometric tail.
    a=sum(Q(2**k,factorial(k)) for k in range(25))
    b=a+Q(2**25,factorial(25))/(1-Q(2,26))
    lo,hi=1/b,1/a
    upper=(13*hi+22*hi**8)/35
    slope=8*(lo-hi**8)/7
    # Lower endpoints rounded down one additional digit from the frozen report.
    margin=(1-upper)*Q('0.0003433247956')+slope*Q('0.00004535016528')
    assert upper<Q('0.050267462') and margin>Q('0.00033308098')
    return dict(heat_ratio_upper=float(upper),difference_lower=float(margin))

if __name__=='__main__':
    print(json.dumps(dict(lattices=[geometry(L) for L in ((4,4,4),(6,6,6),(4,6,8))],
                          quadrature=hermite(),bounds=constants(),disk_checks=envelopes(),chord=chord()),indent=2))
