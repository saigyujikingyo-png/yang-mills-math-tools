#!/usr/bin/env python3
"""Combinatorial tests of shared walls, shell coordinates and joint restrictions."""
from collections import defaultdict
from itertools import product
import random


def lattice(L,shift):
    def step(x,i,d=1):
        return tuple((z+d)%L if j==i else z for j,z in enumerate(x))
    def key(x,i,sign):
        return (x,i,1) if sign>0 else (step(x,i,-1),i,-1)
    def box(x):
        z=[(u-shift)%L for u in x]
        return None if any(v%4==0 for v in z) else tuple(v//4 for v in z)
    pts=list(product(range(L),repeat=4))
    roots={x:box(x) for x in pts}
    bonds={}
    for x in pts:
        for i in range(4):
            y=step(x,i)
            q={roots[x],roots[y]}-{None}
            assert len(q)<=1
            bonds[x,i]=next(iter(q),None)
            assert key(y,i,-1)==(x,i,-1)
    total=0
    walls=defaultdict(set)
    for x in pts:
        for i in range(4):
            for j in range(i):
                e=((x,i),(step(x,i),j),(step(x,j),i),(x,j))
                t={bonds[p] for p in e}-{None}
                assert len(t)<=1
                total+=1
                if t:
                    for p in e:
                        if bonds[p] is None: walls[p].update(t)
    # Every shell point touches a wall coordinate; two shell endpoints
    # of an edge are both globally outside every interior.
    n=0
    for b in product(range(L//4),repeat=4):
        outer=[tuple((4*i+j+shift)%L for i,j in zip(b,off))
               for off in product(range(5),repeat=4) if 0 in off or 4 in off]
        S=set(outer)
        for x in S:
            assert roots[x] is None
            for i in range(4):
                if step(x,i) in S:
                    assert bonds[x,i] is None
                    n+=1
    common=sum(len(v)>1 for v in walls.values())
    assert common
    return total,n,common


def flow(L,r,temporal,rng):
    # L internal vertices in each coordinate, one box, walls outside.
    internal=set(product(range(1,L+1),repeat=4))
    def move(x,i,d):
        return tuple(v+d*(j==i) for j,v in enumerate(x))
    def edge(x,i):
        return x,move(x,i,1)
    bonds={(u,v) for x in internal for i in range(4)
           for u,v in (edge(x,i),edge(move(x,i,-1),i))}
    # Use arbitrary integer flows on the full active graph. Obtain a
    # realizable restriction by adding compensating flows to the boundary.
    f={e:rng.randrange(-5,6) for e in sorted(bonds)}
    def div(F):
        d=defaultdict(int)
        for (u,v),val in F.items():
            d[u]+=val
            d[v]-=val
        return {x:d[x] for x in internal}
    b=div(f)
    for x,a in b.items():
        z=x
        while z[-1]<=L:
            p=edge(z,3)
            f[p]-=a
            z=p[1]
    assert not any(div(f).values())
    start=(L-r)//2+1
    times=set(range(start,start+r))
    chosen={(u,v):w for (u,v),w in f.items() if u[-1] in times and v[-1] in times
            and (temporal or u[-1]==v[-1])}
    b=div(chosen)
    # Collapse all external vertices into one unconstrained root.
    other=bonds-set(chosen)
    adj=defaultdict(list)
    for u,v in sorted(other):
        x=u if u in internal else None
        y=v if v in internal else None
        adj[x].append((y,(u,v),1))
        adj[y].append((x,(u,v),-1))
    work=dict(chosen)
    seen=set()
    closed=0
    for root in [None]+sorted(internal):
        if root in seen:continue
        seen.add(root)
        order=[root]
        par={}
        for u in order:
            for v,e,sign in adj[u]:
                if v not in seen:
                    seen.add(v)
                    order.append(v)
                    par[v]=(u,e,sign)
        for v in reversed(order[1:]):
            u,e,sign=par[v]
            work[e]=b[v]*sign
            if u is not None:b[u]+=b[v]
        if root is not None:
            closed+=1
            assert b[root]==0
    assert not any(div(work).values())
    assert all(work[e]==f[e] for e in chosen)
    norm=lambda F:sum(z*z for z in F.values())
    assert norm(work)<=(1+16*(L**4)**2)*norm(chosen)
    if temporal and r>=3:
        assert closed>0
    return len(chosen),closed


def main():
    rng=random.Random(6301)
    counts=[lattice(8,s) for s in (0,1,3,6)]
    assert len(set(counts))==1
    print("one 8^4 tiling, plaquettes / shell incidences / shared wall edges",*counts[0])
    seen=[]
    for L in (3,4,5):
        for r in range(1,L+1):
            for temporal in (False,True):
                for _ in range(2):seen.append(flow(L,r,temporal,rng))
    print("restrictions",len(seen),"max selected bonds",max(x for x,_ in seen),
          "max closed components",max(y for _,y in seen))
    print("OK shared geometric constraints and exact integer divergence extensions")


if __name__=="__main__":
    main()
