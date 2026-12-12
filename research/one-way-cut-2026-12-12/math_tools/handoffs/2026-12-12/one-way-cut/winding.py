#!/usr/bin/env python3
"""Tree chords, sign symmetry, a one-bit probe and a hidden far slice."""
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random


def span_add(row, pivots, p):
    a=list(row)
    for i in sorted(pivots):
        c=a[i]
        a=[(x-c*y)%p for x,y in zip(a,pivots[i])]
    if not any(a):
        return False
    i=next(i for i,x in enumerate(a) if x)
    inv=pow(a[i],-1,p)
    pivots[i]=[(x*inv)%p for x in a]
    return True


def trial(L,seed,p):
    rand=Random(seed)
    points=list(product(range(L),repeat=3))
    origin=(0,0,0)
    def step(v,i):
        return tuple((t+1)%L if k==i else t for k,t in enumerate(v))
    edges=[(v,i) for v in points for i in range(3)]
    graph={v:[] for v in points}
    for e in edges:
        v,i=e
        w=step(v,i)
        graph[v].append((w,e,1))
        graph[w].append((v,e,-1))
    if seed:
        for v in points:
            rand.shuffle(graph[v])
    def crossing(e):
        v,i=e
        return tuple(int(k==i and v[i]==L-1) for k in range(3))
    # Breadth first, random depth first and the tree used on old fields.
    root={origin:origin}
    tovisit=deque([origin])
    tree=set()
    if seed<0:
        for v in sorted(points,key=sum):
            if v==origin:
                continue
            i=next(k for k,t in enumerate(v) if t)
            w=tuple(t-int(i==k) for k,t in enumerate(v))
            tree.add((w,i))
            root[v]=root[w]
    else:
        while tovisit:
            v=tovisit.pop() if seed%2 else tovisit.popleft()
            for w,e,d in graph[v]:
                if w not in root:
                    tree.add(e)
                    root[w]=tuple((a+d*b)%p for a,b in zip(root[v],crossing(e)))
                    tovisit.append(w)
    assert len(tree)==L**3-1
    rows={}
    for e in edges:
        v,i=e
        w=step(v,i)
        rows[e]=tuple((a+b-c)%p for a,b,c in zip(root[v],crossing(e),root[w]))
        if e in tree:
            assert not any(rows[e])
    rest=[e for e in edges if e not in tree]
    assert len(rest)==2*L**3+1
    if seed:
        rand.shuffle(rest)
    seen=set(tree)
    basis={}
    count=0
    for e in rest:
        if span_add(rows[e],basis,p):
            v,i=e
            old=[rows[f] for f in seen]
            def dot(c,r):
                return sum(x*y for x,y in zip(c,r))%p
            c=next(c for c in product(range(p),repeat=3)
                   if dot(c,rows[e])==1 and all(not dot(c,row) for row in old))
            for j in range(3):
                if i==j:
                    continue
                # Current Z is first in the plaquette. W is the opposite ordered path.
                complement=[((v,j),1),((step(v,j),i),1),((step(v,i),j),-1)]
                for k in range(3):
                    assert (sum(d*rows[f][k] for f,d in complement)-rows[e][k])%p==0
                assert any(f not in seen and dot(c,rows[f]) for f,d in complement)
            count+=1
        seen.add(e)
    assert len(basis)==count==3
    return count


def limits():
    r=F(47916,100000)
    # phi(r) positive partial sum, natural logarithms.
    phi=sum(r**(2*j)/(2*j*(2*j-1)) for j in range(1,8))
    a=4*r/(3*F(22,7))
    assert phi>F(1196,10000)
    assert 2*a*a>F(8264,100000)
    assert a>F(129,1000) and (a-F(129,1000))**2>F(33,6000)
    assert (r-F(3308,10000))**2>F(22,1000)
    for j in range(50):
        assert F(1,4**j*factorial(j)*factorial(j+1))<=F(1,8**j*factorial(j))
    print("whole witness > .1196, one random bit > .08264, mean sign change required > .0645")
    # One new Z_2 coordinate, with X also charged. Flipping Z and W alone fails.
    P={(x,w,z):F((5+3*x*z)*(5+2*w*z),200) for x,w,z in product((-1,1),repeat=3)}
    assert sum(P.values())==1
    assert all(P[-x,-w,-z]==v for (x,w,z),v in P.items())
    assert sum(z*v for (x,w,z),v in P.items())==0
    assert 2*sum(z*v for (x,w,z),v in P.items() if x==1)==F(3,5)
    assert sum(w*z*v for (x,w,z),v in P.items())==F(2,5)
    print("far-slice conditioning changes the centred mean from 0 to 3/5")
    # For a true posterior split on a Bernoulli observation, do not drop the root.
    for move in (F(0),F(1,4),F(1,2),F(1)):
        corr=F(2,5)*(1-move)
        assert abs(F(2,5)-corr)<=2*move
    print("OK, signs and threshold bounds")


def main():
    n=0
    k=0
    for L,p,seed in product((4,5,6,8,12),(2,3,5),range(-1,6)):
        k+=trial(L,seed,p)
        n+=1
    print(n,"tree/order/prime checks,",k,"rank increases,",2*k,"oriented face checks")
    limits()


if __name__=="__main__":
    main()
