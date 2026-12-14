"""Finite matrices for complementary realignment.
Uses numpy only. Integer and Fraction checks are marked separately.
"""
from fractions import Fraction as F
from itertools import product
import math
import numpy as np


def adj(x):
    return x.conj().T


def fro(x):
    return float(np.sum(np.abs(x)**2))


def reduce_pair(w,d):
    v=w.reshape(d,-1,d,w.shape[0]//d)
    return np.einsum('ijkj->ik',v),np.einsum('ijil->jl',v)


def reshuffle(w,d):
    return w.reshape(d,-1,d,w.shape[0]//d).transpose(0,2,1,3).reshape(d*d,-1)


def factors(a, alpha):
    v,u=np.linalg.eigh(a)
    g=np.zeros_like(v)
    mask=v>1e-12
    g[mask]=v[mask]**alpha
    return (u*g)@adj(u)


def binom(a,n):
    v,u=np.linalg.eigh(a)
    g=np.ones_like(v)
    t=np.ones_like(v)
    for j in range(1,n+1):
        t*=(1-v)*(j-.875)/j
        g+=t
    return (u*g)@adj(u)


def moment(w,d,q=2,n=None):
    a,b=reduce_pair(w,d)
    if n is None:
        e=-(1-1/q)/4
        f,h=factors(a,e),factors(b,e)
    else:
        assert q==2
        f,h=binom(a,n),binom(b,n)
    l=np.kron(f,h)
    g=reshuffle(l@w@l,d)
    return float((np.linalg.svd(g,compute_uv=False)**(2*q)).sum())


def exact_four():
    # Literal matchings on the A,B sides, with no operator inverses.
    w=np.array([[3,1,1,2],[1,4,0,1],[1,0,5,2],[2,1,2,6]],dtype=object)
    g=reshuffle(w,2)
    right=np.trace((g@g.T)@(g@g.T))
    left=0
    for av in product(range(2),repeat=4):
        for bv in product(range(2),repeat=4):
            left+=math.prod(w[2*av[i]+bv[i],2*av[i^1]+bv[3-i]] for i in range(4))
    assert left==right
    return int(right)


def gauge():
    # The embeddings have boundary dimensions (1,2,3) and retain
    # coherence between inequivalent labels. Multiplicity = 1 here.
    dims=(1,2,3)
    d=sum(dims)
    iso=np.zeros((d*d,3))
    i=0
    for j,r in enumerate(dims):
        for k in range(i,i+r):
            iso[d*k+k,j]=1/math.sqrt(r)
        i+=r
    m=np.array([[5,1+1j,1],[1-1j,4,-1j],[1,1j,3]])/12
    w=iso@m@adj(iso)
    prob=np.outer(m.diagonal().real,m.diagonal().real)
    for q in (1,1.5,2,3,4):
        right=(prob*(np.abs(m)**2/prob)**q).sum()
        assert abs(moment(w,d,q)-right)<4e-12
    return 5


def random_cases():
    rng=np.random.default_rng(230155)
    j=0
    for d,e in ((2,3),(3,4),(4,4),(2,6)):
        for r in (1,2,3,7,d*e):
            x=rng.standard_normal((d*e,r))+1j*rng.standard_normal((d*e,r))
            w=x@adj(x)/fro(x)
            p=fro(w)
            for q in (1,1.5,2,3,4):
                h=moment(w,d,q)
                assert p**q-2e-10<=h<=p+2e-10
                j+=1
            a,b=reduce_pair(w,d)
            t=np.kron(factors(a,-.25),factors(b,-.25))
            c=reshuffle(t@w@t,d)
            assert abs(np.linalg.norm(c,ord=2)-1)<2e-10
            g=reshuffle(w,d)
            u=g@adj(c)
            h=moment(w,d)
            assert abs(np.trace(u@u)-h)<2e-10
            seq=[moment(w,d,n=i) for i in [0,1,4,13,55,230]]+[h]
            assert all(x<=y+1e-10 for x,y in zip(seq,seq[1:]))
    return j


def extremes():
    # Exact finite ratios in the last section of SQUARE.
    v=[]
    for k,d in ((3,8),(7,10000),(173,10**6)):
        wrong=F(1+F(k-1,d*d),(1+F(k-1,d))**2)
        assert wrong>F(1,k)
        v.append(int(wrong*10**6))
    for h in (2,4,8,16,32):
        d=h**6
        p=F(1,d)+F(d-1,d*h*h)
        n=F(1,d)+F(d-1,d*h**4)
        assert p*p<=n<=p and n/(p*p)<1+F(1,h*h)
    return v


def run():
    return dict(exact_four=exact_four(),gauge=gauge(),matrix=random_cases(),
                false_ratios_micro=extremes())


if __name__=='__main__':
    print(run())

