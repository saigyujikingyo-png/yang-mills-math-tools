"""Exact chain, parity and chord checks. Entropy comparisons are numerical diagnostics."""
from fractions import Fraction as F
from itertools import product,combinations
import json
import math
from pathlib import Path
import numpy as np

def trees():
    triples=[(3,4,5),(5,12,13),(8,15,17),(7,24,25),(20,21,29)]
    n=0
    for j in range(64):
        states=[(F(1),F(1),F())]
        expected=F()
        for i in range(6):
            nxt=[]
            for b,(p,q,c) in enumerate(states):
                a=triples[(j+b+3*i)%5];d=triples[(j//3+2*b+i)%5]
                f=[F(x,a[2]) for x in a[:2]]
                g=[F(x,d[2]) for x in d[:2]]
                if (j+b+i)%3:g.reverse()
                h=1-sum(x*y for x,y in zip(f,g))
                expected+=p*q*h
                for x,y in zip(f,g):
                    nxt.append((p*x,q*y,c+h))
            states=nxt
        assert sum(p*p for p,q,c in states)==sum(q*q for p,q,c in states)==1
        loss=1-sum(p*q for p,q,c in states)
        assert loss==expected
        cap=sum(p*p*min(1,c) for p,q,c in states)
        assert 2*cap<=15*loss and 2*loss<=21*cap and loss<=6*cap
        n+=1
    return n

def parity():
    # Average every projection reading strictly fewer than d coordinates per slice.
    count=0
    for d in (2,3,4,5):
        n=2*d
        spins=list(product((-1,1),repeat=n))
        a=[math.prod(x[::2])-math.prod(x[1::2]) for x in spins]
        for k in range(d):
            for ix in combinations(range(n),k):
                levels={}
                for x,y in zip(spins,a):
                    v=levels.setdefault(tuple(x[j] for j in ix),[0,0,0])
                    v[0]+=1;v[1]+=y;v[2]+=y*y
                assert all(v[1]==0 and v[2]==2*v[0] for v in levels.values())
                count+=1
    r=F(1,3)
    dt=(r**2-r**3)**2/((1+r**4)*(1+r**6))
    shift=2*r**6/(1+r**6)
    assert dt>0 and shift>0
    return dict(subsets=count,D=str(dt),delta=str(shift))

def chords():
    tested=0
    for k in range(1,31):
        spec=(F(1),F(k,31),F(1,4),F(1,6))
        Z=lambda n:sum(x**n for x in spec)
        f=lambda n,m:Z((n+m)//2)**2/(Z(n)*Z(m))
        for t in (4,6,8):
            for N in (10,12,16,20):
                u=2*N-t;a=(N+t)//2;b=(3*N-t)//2
                X=Z(t)*Z(u)/Z(N)**2
                assert X*f(t,N)*f(a,b)**2*f(N,u)==1
                assert 0<=1-f(t,N)<=1-1/X
                tested+=1
    return tested

def entropy(A,B):
    return (A*np.log(A/B)).sum()
def chain(A,B):
    a=A.sum(axis=1);b=B.sum(axis=1)
    return entropy(a,b)+sum(r*entropy(x/r,y/s) for x,y,r,s in zip(A,B,a,b))
def kernels():
    tested=0
    for size in (4,6,8):
        tv=np.roll(np.eye(size),size//2,axis=0)
        for i in range(1,13):
            x=i/64;y=(13-i)/64
            T=(1-x-y)*np.eye(size)+x*tv+y*np.ones((size,size))/size
            Z=lambda r:np.trace(np.linalg.matrix_power(T,r))
            F=lambda r:np.linalg.matrix_power(T,r//2)**2/Z(r)
            P=F(6)
            for Q in (F(4),np.roll(P,1,axis=1)):
                M=np.sqrt(P*Q)
                H=M.sum()
                M=M/H
                assert abs(-2*math.log(H)-chain(M,P)-chain(M,Q))<1.e-12
                assert abs(chain(P,Q)-entropy(P,Q))<1.e-12
                assert -2*math.log(H)<=chain(P,Q)+1.e-12
            assert np.allclose(np.sqrt(P*F(4)),np.linalg.matrix_power(T,3)*np.linalg.matrix_power(T,2)/math.sqrt(Z(6)*Z(4)))
            Q=np.roll(P,1,axis=1)
            assert 1-np.sqrt(P*Q).sum()<=chain(P,Q)/4+1.e-12
            assert np.allclose(P.sum(axis=1),Q.sum(axis=1))
            tested+=1
    return tested

def growth():
    assert F(17,7)**3<15
    root=Path(__file__).resolve().parent.parent
    prior=json.loads((root/'adaptive-seed'/'verify.json').read_text())['growth'][0]
    assert F(prior['lattice_rate_lower'])>F(3017,100000)
    total=0
    for t in range(146,8193,2):
        L=(44*t-22)//25
        k=(25*L+22)//44
        assert t<=L<2*t and L>=256 and t-1<=k<=t and F(L,k)>F(17,10)
        total+=1
    return total

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    print(json.dumps(dict(binary=trees(),parity=parity(),five_chords=chords(),
                          numerical_kernels=kernels(),geometry=growth()),indent=2,sort_keys=True))
