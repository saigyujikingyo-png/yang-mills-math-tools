"""Independent Q8 and positive matrix tests of the five-slice affinity."""
from itertools import product
from functools import lru_cache
import math
import numpy as np


def q8(b):
    """Single spatial vertex, three loops. Integrate all time links."""
    # Q8 = (sign,Pauli-axis). Use i j = k, j i = -k.
    def mul(i,j):
        a, c = abs(i), abs(j)
        if a == 1 or c == 1:
            return i*j
        sign = 1 if i*j > 0 else -1
        if a == c:
            return -sign
        return sign*(9-a-c)*(1 if (c-a)%3 == 1 else -1)
    def inv(i):
        return i if abs(i)==1 else -i
    def sc(i):
        return i if abs(i)==1 else 0
    group = [-4,-3,-2,-1,1,2,3,4]
    def act(t,x):
        return tuple(mul(mul(t,i),inv(t)) for i in x)
    def density(x):
        return b**sum(1+sc(mul(mul(i,j),inv(mul(j,i)))) for i,j in
                      ((x[0],x[1]),(x[1],x[2]),(x[2],x[0])))
    def pair(x,y):
        return b**sum(1+sc(mul(i,inv(j))) for i,j in zip(x,y))
    states = list(product(group,repeat=3))
    orbits = sorted(set(tuple(sorted(set(act(t,x) for t in group))) for x in states))
    assert len(orbits) == 176
    # Sum over final triples in each orbit, no gauge fixing a temporal link.
    weights = np.array([len(A)*density(A[0]) for A in orbits],float)
    pairs = np.array([[sum(pair(A[0],y) for y in B)/len(B) for B in orbits]
                      for A in orbits])
    assert np.array_equal(pairs,pairs.T)
    symmetric = np.sqrt(weights[:,None]*weights[None,:])*pairs
    # Compare one-step trace against a sum over every x, every time link.
    assert abs(np.trace(symmetric)*8 - sum(density(x)*pair(x,act(t,x))
                                          for x in states for t in group))<1e-4
    return symmetric


def kernel(M):
    assert np.min(M)>0 and np.max(abs(M-M.T))<1e-11
    eig = np.linalg.eigvalsh(M)
    assert eig[0] > -eig[-1]*1e-11
    M=M/eig[-1]
    @lru_cache(maxsize=None)
    def T(s):
        return np.linalg.matrix_power(M,s)
    @lru_cache(maxsize=None)
    def K(s):
        return np.trace(T(s))
    return T,K


def density(T,K,L,d):
    """H_d from endpoint columns, diagonal kernel allowed on complement."""
    A=T(d)
    B=T(L-2*d)/K(L)
    n=len(A)
    H=np.zeros_like(A)
    # Index copies u,v, with the same u through a block.
    for u in range(n):
        V=np.sqrt(A[:,u,None]*A*B[u,:])
        H += V@V.T
    assert abs(H.trace()-1)<1e-10 and np.linalg.eigvalsh(H)[0]>-1e-10
    if L==2*d:
        assert np.max(abs(H-A@A/K(L)))<1e-11
    return H


def instance(T,K,L,d,s,full=True):
    R=L+s
    h=s//2
    assert s==2*h and d*2<=L
    H=density(T,K,L,d)
    score=np.sum(H*T(s))/K(s)
    ideal=K(R)/K(L)/K(s)
    def ell(j):
        return np.sum(T(j)*T(R-j)*np.log(T(j)))/K(R)
    def cond(j):
        return ell(j)-ell(j+h)-ell(R-h)+ell(R)
    c=cond(d)
    assert 0<=score<=ideal+1e-10 and ideal<=1/K(s)+1e-10
    assert c>-1e-10 and score>=ideal*math.exp(-2*c)-1e-10
    if d>=h and d%h==0:
        assert (d//h)*c<=math.log(K(s)/K(R))+1e-9
        assert score>=K(s)**(-1-s/d-s/L)-1e-9
    if full:
        # Compute the independent conditional form (4) without using H.
        joint=0
        direct=0
        for w in range(len(H)):
            q=T(d+h)[w]
            p=T(d)*T(h)[w,None,:]/q[:,None]
            nu=q[:,None]*T(L-2*d)*q[None,:]/K(R)
            assert np.max(abs(p.sum(1)-1))<1e-10
            sp=np.sqrt(p)
            joint+=np.sum(nu*(sp@sp.T)**2)
            marginal=nu.sum(1)
            avg=(marginal@p)/marginal.sum()
            direct+=np.sum(marginal[:,None]*p*np.log(p/avg))
        assert abs(direct-c)<1e-9 and abs(joint-score/ideal)<1e-9
    return [round(x,10) for x in (K(s),score,ideal,c)]


def run():
    rows={}
    for beta in (2,12):
        T,K=kernel(q8(beta))
        if beta==12:
            marks=[]
            for d,ref in ((1,.119147020415221),(6,.747684975474638),(12,.932726422990266)):
                a=np.linalg.eigvalsh(density(T,K,24,d))[-1]
                marks.append(round(a,10))
                assert abs(a-ref)<1e-10,(d,a,ref)
        for s in (4,12):
            prev=0
            for k in (1,2,4,7,8):
                row=instance(T,K,16*s,k*s,s,full=(k in (1,7)))
                assert row[1]>=prev-1e-9
                prev=row[1]
                rows[f'{beta}/{s}/{k}']=row
    count=0
    for n in (2,4,7):
        for seed in range(4):
            rng=np.random.default_rng(seed)
            B=rng.uniform(0,1,(n,n))
            T,K=kernel(B@B.T+(seed+1)*np.eye(n))
            for m,s in product((4,8,16),(2,4,6)):
                prev=0
                for d in range(1,m*s//2+1):
                    ans=instance(T,K,m*s,d,s)
                    assert ans[1]>=prev-1e-9
                    prev=ans[1]
                    count+=1
    return dict(Q8=rows,leading=marks,small=count)


if __name__=='__main__':
    print(run())
