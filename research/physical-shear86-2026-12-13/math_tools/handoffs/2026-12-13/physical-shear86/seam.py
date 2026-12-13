"""Exact helical seams in a Z/2 Wilson action with magnetic and electric faces.

Each face has weight 2 for +1 and 1 for -1. The integers below leave out the
common Haar divisor. Not a calculation on a continuum Yang–Mills ensemble.
"""
from functools import lru_cache
from itertools import product
from math import gcd
from fractions import Fraction as F
import numpy as np


def span(rows):
    v=[0]
    for z in rows:
        v += [a^z for a in v]
    return v


def gauge_slice(x,y):
    """Spatial gauge fix. No temporal link is fixed."""
    n=x*y
    bit=lambda i,j,k: 1 << (k*n+(j%y)*x+i%x)
    stars=[bit(i,j,0)^bit(i-1,j,0)^bit(i,j,1)^bit(i,j-1,1)
           for i,j in product(range(x),range(y))]
    gauge=span(stars)
    # Global inversion of all temporal site variables is redundant but counted.
    assert len(set(gauge))==2**(n-1) and len(gauge)==2**n
    free=([bit(x-1,j,0) for j in range(y)]+
          [bit(i,j,1) for i,j in product(range(x),range(y))
           if i!=0 or j==y-1])
    faces=[bit(i,j,0)^bit(i+1,j,1)^bit(i,j+1,0)^bit(i,j,1)
           for i,j in product(range(x),range(y))]
    shift=[[bit(i+d,j,k).bit_length()-1 for k in range(2)
            for j in range(y) for i in range(x)] for d in range(x)]
    reps=span(free)
    assert len(reps)==2**(n+1)
    mag={z:1 << sum((z&f).bit_count()%2==0 for f in faces) for z in reps}
    def tau(z,d):
        return sum(((z>>k)&1) << r for k,r in enumerate(shift[d%x]))
    return reps,mag,tau,gauge


@lru_cache(None)
def wilson(t,x,y,r):
    n=x*y
    assert n<=12 and (t==1 or n<=6)
    reps,mag,tau,gauge=gauge_slice(x,y)
    @lru_cache(None)
    def score(d):
        return sum(1 << (2*n-(d^g).bit_count()) for g in gauge)
    if t==1:
        total=sum(mag[i]*score(i^tau(i,r)) for i in reps)
    else:
        a=np.array([[mag[i]*score(i^j) for j in reps] for i in reps],
                   dtype=object)
        b=np.array([[mag[i]*score(i^tau(j,r)) for j in reps] for i in reps],
                   dtype=object)
        total=int(np.trace(np.linalg.matrix_power(a,t-1)@b))
    return 2**((n-1)*t)*total


def dual_wall(t,x,y,r):
    # Closed plaquette surfaces are dual flat systems of signs. A dual spin
    # and 3 independent twists generate all systems, twice each. Test tiny boxes.
    N=x*y*t
    assert N<=18
    def key(i,j,k):
        a,i=divmod(i,t)
        b,j=divmod(j-a*r,x)
        c,k=divmod(k,y)
        return (i*x+j)*y+k, (a%2)+2*(b%2)+4*(c%2)
    def step(i,j,k):
        return (key(i+1,j,k),key(i,j+1,k),key(i,j,k+1))
    e=[(key(i,j,k)[0],v,z) for i,j,k in product(range(t),range(x),range(y))
       for v,z in step(i,j,k)]
    root=np.arange(2**(N-1),dtype=np.int64)
    total=0
    for mask in range(8):
        cnt=np.zeros_like(root)
        for i,j,b in e:
            cnt += 1-(((root>>i)^(root>>j)^((mask&b).bit_count()))&1)
        total+=sum(int(k)*3**m for m,k in enumerate(np.bincount(cnt)))
    return total  # 3 per positive dual bond. The original link and face counts agree.


def scalar(t,x,r):
    # Ising on the same quotient. One spectator cycle of length 1 in Wilson
    # reduces to this factor times the 2-dimensional topological weight.
    n=t*x
    assert n<=18
    v=np.arange(1<<n,dtype=np.int64)
    counts=np.zeros_like(v)
    for i in range(t):
        for j in range(x):
            s=i*x+j
            h=i*x+(j+1)%x
            k=(i+1)*x+j if i+1<t else (j-r)%x
            counts+=2-(((v>>s)^(v>>h))&1)-(((v>>s)^(v>>k))&1)
    return sum(int(k)<<m for m,k in enumerate(np.bincount(counts)))


def run():
    checks=0
    for t,x,y in ((2,3,2),(3,2,2)):
        for r in range(x):
            a=wilson(t,x,y,r)
            assert a==dual_wall(t,x,y,r)
            assert a<=wilson(t,x,y,0)
            if r and gcd(x,r)==1:
                j=pow(r,-1,x)*t%(x*t)
                b=wilson(1,x*t,y,j)
                assert a==b==dual_wall(1,x*t,y,j)
                assert a<=wilson(1,x*t,y,0)
                checks+=1
    a,b,c=wilson(2,3,2,1),wilson(2,3,2,0),wilson(1,6,2,0)
    assert a<b and a<c
    print("3D Z2 gauge and dual walls, seam reversals",checks)
    print("physical, first untwisted, swapped untwisted (common integer units)",a,b,c)
    print("fractional seam ratio",F(a,b))
    # Check not only the order but the inverse of the shift numerator.
    for x in (3,4,5,7):
        t=2
        for r in range(1,x):
            q=x//gcd(r,x)
            ri=pow(r//gcd(r,x),-1,q)
            lhs=scalar(t,x,r)
            rhs=scalar(x//q,q*t,ri*t)
            assert lhs==rhs
            if x==7 and r==2:
                wrong=scalar(1,q*t,r*t)
                assert wrong!=rhs
                print("x=7 scalar, inverse residue vs unchanged residue",rhs,wrong)
    # Direct one-slice gauge transfer including nontrivial x momentum.
    x,y=3,2
    reps,mag,tau,gauge=gauge_slice(x,y)
    rep={a^g:i for i,a in enumerate(reps) for g in gauge}
    labels=np.array([rep[tau(a,1)] for a in reps])
    assert np.all(labels[labels[labels]]==np.arange(len(reps)))
    def kernel(i,j):
        return sum(1 << (2*x*y-(i^j^g).bit_count()) for g in gauge)
    h=np.array([[kernel(i,j)*(mag[i]*mag[j])**.5 for j in reps] for i in reps])
    h/=np.linalg.eigvalsh(h)[-1]
    assert np.linalg.eigvalsh(h)[0]>0
    assert np.max(np.abs(h[np.ix_(labels,labels)]-h))<1e-13
    for time in (1,2,5,10):
        full=np.linalg.matrix_power(h,time)
        ratio=np.trace(full[:,labels])/np.trace(full)
        assert abs(ratio-float(F(wilson(time,x,y,1),wilson(time,x,y,0))))<1e-12
    print("Gauss transfer order and twisted moments",len(labels),4)
    return h,labels


if __name__=='__main__':
    run()
