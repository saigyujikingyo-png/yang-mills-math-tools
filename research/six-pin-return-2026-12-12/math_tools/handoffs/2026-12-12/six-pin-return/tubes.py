#!/usr/bin/env python3
"""Verify the two 12-cube tree orders with the actual fundamental walks."""
from itertools import product
from collections import defaultdict,deque,Counter

L=12
nodes=list(product(range(L),repeat=3))
def move(v,i,n=1):
    return tuple((v[j]+(n if i==j else 0))%L for j in range(3))
def edge(v,w):
    for i in range(3):
        if move(v,i)==w:return v,i
        if move(w,i)==v:return w,i
    raise ValueError((v,w))

edges=[(v,i) for v in nodes for i in range(3)]
def faces(e):
    v,i=e
    return {(u,min(i,j),max(i,j)) for j in range(3) if j!=i for u in (v,move(v,j,-1))}


def case24():
    for z in range(L):
        for color in (0,1):
            v=((color-1)%L,color,z)
            loop=[v]
            for j in range(6):
                for i,n in [(0,-1)]*10+[(1,1)]*2:
                    v=move(v,i,n)
                    loop.append(v)
            assert len(loop)==73 and loop[0]==loop[-1]
            yield loop,{edge(v,w) for v,w in zip(loop,loop[1:]) if v[0]!=w[0]}


def case18():
    for y0 in range(0,L,2):
        for z0 in range(0,L,4):
            cols=[(y0,z) for z in range(z0,z0+4)]+[(y0+1,z) for z in range(z0+3,z0-1,-1)]
            loop=[(0,*cols[0])]
            for i in range(8):
                for _ in range(11-i%2):loop.append(move(loop[-1],0))
                loop.append((loop[-1][0],*cols[(i+1)%8]))
            assert len(loop)==93 and loop[0]==loop[-1]
            cand={edge(v,w) for v,w in zip(loop,loop[1:]) if v[0]!=w[0]}
            keep=set()
            for x in range(L):
                missing=[c for c in cols if ((x,*c),0) not in cand]
                assert len(missing)==1
                keep.update(((x,*c),0) for c in cols if (sum(c)+sum(missing[0]))%2)
            assert keep<=cand
            yield loop,keep


def verify(cases,number,private):
    # Contract the disjoint circuits, keep remaining vertices as singletons.
    keep={}
    roots={}
    removed={}
    tree=set()
    targets={}
    for num,(loop,k) in enumerate(cases):
        assert len(k)==private and len(set(loop))==len(loop)-1
        assert len(set.union(*(faces(e) for e in k)))==4*private
        cycle={edge(v,w) for v,w in zip(loop,loop[1:])}
        removed[num]=min(k)
        keep[num]=k
        targets[num]=cycle
        tree.update(cycle-{removed[num]})
        for v in loop[:-1]:
            assert v not in roots
            roots[v]=num
    assert len(removed)==number
    coverage=len(roots)
    for j,v in enumerate(nodes):roots.setdefault(v,number+j)
    graph=defaultdict(list)
    for v,i in edges:
        a,b=roots[v],roots[move(v,i)]
        if a!=b:
            graph[a].append((b,(v,i)))
            graph[b].append((a,(v,i)))
    used={0}
    todo=deque([0])
    order=[]
    while todo:
        a=todo.popleft()
        if a<number:order.append(a)
        for b,e in graph[a]:
            if b not in used:
                todo.append(b)
                used.add(b)
                tree.add(e)
    assert len(tree)==len(nodes)-1 and len(order)==number
    adj=defaultdict(list)
    for v,i in sorted(tree):
        w=move(v,i)
        adj[v].append(w)
        adj[w].append(v)
    root=min(v for v in roots if roots[v]==0)
    ways={root:[]}
    todo=deque([root])
    while todo:
        a=todo.popleft()
        for b in adj[a]:
            if b not in ways:
                todo.append(b)
                ways[b]=ways[a]+[edge(a,b)]
    assert len(ways)==L**3
    read=set()
    for j in order:
        e=removed[j]
        assert e not in tree
        v,i=e
        path=ways[v]+[e]+ways[move(v,i)]
        mult=Counter(path)
        assert {k for k in mult if mult[k]==1}==targets[j]
        assert not (read & keep[j])
        read.update(path)
    print(number,"loops,",coverage,"covered vertices,",len(tree),"tree links,",len(edges)-len(tree),"chords")
    print(private,"non-coplaquette links per loop; all occur once, previous rooted paths checked")


if __name__=="__main__":
    verify(case18(),18,48)
    verify(case24(),24,60)
