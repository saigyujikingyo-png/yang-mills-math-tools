"""Periodic incidence checks and quaternion-basis polarization for paired Gaussian costs."""
from itertools import product,combinations
from collections import Counter
from math import comb
import json


def shift(x,i,t,L):
    return tuple((y+t*(j==i))%L[j] for j,y in enumerate(x))


def face(x,i,j,L):
    return frozenset([(x,i),(x,j),(shift(x,i,1,L),j),(shift(x,j,1,L),i)])


def touching(e,L):
    x,i=e
    return {face(shift(x,j,t,L),i,j,L) for j in range(4) if j!=i for t in (0,-1)}


def staple(x,i,j,t,L):
    r=shift(x,j,min(t,0),L)
    return [(r,j),(shift(x,j,t,L),i),(shift(r,i,1,L),j)]


def geo(L):
    counts=Counter()
    for direction in range(3):
        x=tuple(j-1 for j in L)
        edges=[]
        for time in (0,1):
            o=shift(x,3,time,L)
            for j in range(3):
                if j==direction:
                    continue
                for t in (1,-1):
                    path=staple(o,direction,j,t,L)
                    allp=[touching(e,L) for e in path]
                    assert all(len(ps)==6 for ps in allp)
                    assert len(set.union(*allp))==16 and len(set.intersection(*allp))==1
                    assert len(set.union(*allp[:2]))==11
                    edges.append((time,j,t,path,allp))
        for (a,j,t,u,U),(b,k,r,v,V) in combinations(edges,2):
            assert not set(u)&set(v)
            shared={(i,l) for i,p in enumerate(U) for l,q in enumerate(V) if p&q}
            assert all(len(p&q)<=1 for p in U for q in V)
            if a==b and j!=k:
                kind='bend'
                assert shared=={(0,0),(2,2)}
                assert not (set.union(*U[:2])&set.union(*V[1:]))
            elif a!=b and (j,t)==(k,r):
                kind='copy'
                assert shared=={(0,0),(1,1),(2,2)}
            else:
                kind='independent'
                assert not shared
            counts[kind]+=1
        f=face(x,direction,3,L)
        assert len(set.union(*(touching(e,L) for e in f)))==21
    assert counts==dict(bend=24,copy=12,independent=48)
    faces=[face(x,i,j,L) for x in product(*(range(m) for m in L[:3]),[0]) for i,j in combinations(range(3),2)]
    pairs=[frozenset(p) for f in faces for p in combinations(f,2)]
    assert len(set(pairs))==len(pairs)
    return dict(L=L,pairs=len(pairs),path_cases=dict(counts))


# Signed indices +1,+2,+3,+4 stand for 1,i,j,k.
def mul(a,b):
    basis=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    return (1 if a*b>0 else -1)*basis[abs(a)-1][abs(b)-1]


def component(v):
    a,b,c,d=v
    return int(mul(mul(a,b),mul(c if abs(c)==1 else -c,d if abs(d)==1 else -d))==1)-int(mul(mul(a,b),mul(c if abs(c)==1 else -c,d if abs(d)==1 else -d))==-1)


def tensor(S,v):
    out=[]
    for x in product(range(1,5),repeat=len(S)):
        a=list(v)
        for i,b in zip(S,x):
            a[i]=b
        out.append(component(a))
    return out


def check():
    count=0
    for r in range(1,5):
        for S in combinations(range(4),r):
            for v in product(range(1,5),repeat=4-r):
                z=[1]*4
                for i,y in zip([l for l in range(4) if l not in S],v):
                    z[i]=y
                f=tensor(S,z)
                assert sum(x*x for x in f)==4**(r-1)
                if r<4:
                    j=next(l for l in range(4) if l not in S)
                    for y in range(1,5):
                        w=z.copy()
                        w[j]=y
                        assert sum(x*t for x,t in zip(f,tensor(S,w)))==(z[j]==y)*4**(r-1)
                        count+=1
    return dict(crosses=count, mixed=[comb(4,j)*4**(j-1) for j in (2,3,4)])


if __name__=='__main__':
    print(json.dumps(dict(geometry=[geo(L) for L in ((4,4,4,4),(4,6,8,4),(6,6,6,8))],
                          harmonics=check()),sort_keys=True,indent=2))
