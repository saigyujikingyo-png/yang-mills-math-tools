"""Checks for PATH.md, FOREST.md, finite models only."""
from math import ceil, log2
from itertools import combinations,product
from collections import deque
from random import Random
import numpy as np

def dist(G,D):
    d={i:0 for i in D}
    r=deque(d)
    while r:
        i=r.popleft()
        for j in G[i]:
            if j not in d:
                d[j]=d[i]+1
                r.append(j)
    return d

def residual(G,D,K):
    G=[set(v) for v in G]
    steps=[0,0]
    while True:
        v=next((i for i in range(len(G)) if i not in D and len(G[i])==1),None)
        if v is not None:
            steps[0]+=1
            G[G[v].pop()].remove(v)
            continue
        deleted=False
        for i in range(len(G)):
            for j in list(G[i]):
                p=[i,j]
                while len(p)<=K and p[-1]!=i and p[-1] not in D and len(G[p[-1]])==2:
                    p.append(next(x for x in G[p[-1]] if x!=p[-2]))
                    assert p[-1]==i or p[-1] not in p[:-1]
                if len(p)==K+1:
                    steps[1]+=1
                    for u,v in zip(p,p[1:]):
                        G[u].remove(v)
                        G[v].remove(u)
                    deleted=True
                    break
            if deleted:break
        if not deleted:break
    return G,steps

def graph_tests():
    rng=Random(267)
    count=0
    deleted=[0,0]
    def one(G,D,K):
        nonlocal count
        count+=1
        H,steps=residual(G,D,K)
        deleted[0]+=steps[0]
        deleted[1]+=steps[1]
        r=K*(ceil(log2(len(G)+1))+2)+2
        A=set(D)
        for i in range(len(G)):
            for j in list(G[i]):
                if j<=i:continue
                G[i].remove(j);G[j].remove(i)
                if dist(G,{i}).get(j,10**12)<=2*r:
                    A.update([i,j])
                G[i].add(j);G[j].add(i)
        d=dist(H,A)
        assert all(not nbr or d.get(i,10**12)<=r for i,nbr in enumerate(H))
    n=5
    e=list(combinations(range(n),2))
    for mask in range(1<<len(e)):
        G=[set() for _ in range(n)]
        for k,(a,b) in enumerate(e):
            if mask>>k&1:
                G[a].add(b);G[b].add(a)
        for d in range(1<<n):
            D={i for i in range(n) if d>>i&1}
            one(G,D,3)
    for n in [50,120,200]:
        for mode in range(4):
            G=[set() for _ in range(n)]
            for i in range(1,n):
                j=i-1 if mode<2 else rng.randrange(i)
                G[i].add(j);G[j].add(i)
            if mode%2:
                G[0].add(n-1);G[n-1].add(0)
            for k in [2,3,5,8]:
                for d in [{0,n-1},set(),set(rng.sample(range(n),max(3,n//12)))]:
                    one(G,d,k)
    print('graphs',count, 'leaf and chain deletions',deleted)

def path_tests():
    rng=np.random.default_rng(267)
    def randq():
        q=rng.normal(size=4)
        return q/np.linalg.norm(q)
    def inv(a):
        return a*np.array([1,-1,-1,-1])
    def mul(a,b):
        return np.r_[a[0]*b[0]-np.dot(a[1:],b[1:]),a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
    def ad(a,h):
        return mul(mul(a,np.r_[0,h]),inv(a))[1:]
    def normalize(h):
        return h/np.linalg.norm(h)
    for i in range(256):
        p,q,a,b,u=[randq() for _ in range(5)]
        v=mul(mul(a,u),inv(b))
        d=p[1:] @ ad(u,q[1:])
        assert abs(d-ad(a,p[1:])@ad(v,ad(b,q[1:])))<1e-13
        assert abs(d-q[1:]@ad(inv(u),p[1:]))<1e-13
        assert abs(normalize(p[1:])@ad(mul(u,a),q[1:])-normalize(p[1:])@ad(u,ad(a,q[1:])))<1e-13
    x,w=np.polynomial.legendre.leggauss(160)
    for beta in np.geomspace(.001,110,100):
        z=np.sinh(beta)/beta
        den=(np.exp(beta*x)@w)/2
        m=(np.exp(beta*x)*x@w)/(2*den)
        assert abs(z/den-1)<1e-11
        assert abs(m-(1/np.tanh(beta)-1/beta))<1e-11
        assert 0<=m<=1 and 1-m<=1/beta
    print('quaternion and inversion checks',256,'normalized integrals',100)
if __name__=='__main__':
    graph_tests()
    path_tests()
