"""Exact Haar cofactor squares, six-cycle geometry and polynomial budgets."""
from fractions import Fraction as Q
from itertools import combinations
import json

ARMS=(3,-3,-2,1)
PINS=(2,-1)
PAIRS=[(a,b) for a,b in combinations(ARMS+PINS,2) if a!=-b and a in ARMS]
O=(0,0,0)

def step(v,a):
    w=list(v)
    w[abs(a)-1]+=1 if a>0 else -1
    return tuple(w)

def vertices(path):
    v=O
    seq=[v]
    for a in path:
        v=step(v,a)
        seq.append(v)
    return seq

def edges(path):
    pts=vertices(path)
    return tuple(sorted(tuple(sorted(e)) for e in zip(pts,pts[1:])))

def forest(selected, omitted):
    nodes=set(ARMS)
    if omitted is not None:nodes.remove(omitted)
    # Both pinned vertices and an omitted free vertex have the same Dirichlet value.
    root=0
    forest={p:p for p in nodes|{root}}
    def find(a):
        a=a if a in nodes else root
        while forest[a]!=a:a=forest[a]
        return a
    for a,b in (PAIRS[i] for i in selected):
        r,s=find(a),find(b)
        if r==s:return False
        forest[r]=s
    return len(selected)==len(nodes)

def counts():
    inds=set(range(11))
    trees=[frozenset(c) for c in combinations(range(11),4) if forest(c,None)]
    ans={}
    for a in ARMS:
        n=sum(forest(inds-t-u,a) for t in trees for u in trees if not (t&u))
        ans[a]=n
    return ans

def geometry():
    dirs=ARMS+PINS
    rings={}
    def walk(path,pts):
        if len(path)==6:
            if pts[-1]==O:rings[edges(path)]=path
            return
        for a in dirs:
            q=step(pts[-1],a)
            if q in pts and not (len(path)==5 and q==O):continue
            if sum(abs(x) for x in q)>5-len(path):continue
            walk(path+(a,),pts+[q])
    walk((),[O])
    pp=[(a,b,-a,-b) for a,b in PAIRS]
    known_edges=set().union(*(edges(w) for w in pp))
    local=known_edges.union(*(edges(w) for w in rings.values()))
    assert len(known_edges)==28
    for path in rings.values():
        adapted=False
        for flip in (path,tuple(-a for a in reversed(path))):
            for i in range(6):
                v=flip[i:]+flip[:i]
                if abs(v[0])==abs(v[-1]):continue
                if max(sum(abs(y) for y in x) for x in vertices(v))!=3:continue
                adapted=True
        assert adapted
    assert len(rings)==132
    # Minimum possible polynomial comparison with a single degree table for all local rings.
    ds=[sum(e in edges(w) for w in pp)+1 for e in sorted(local)]
    assert max(ds)<=5
    disjoint=[set(edges(w))-known_edges for w in ((3,3,2,-3,-3,-2),(3,1,2,-3,-1,-2))]
    assert all(disjoint)
    return dict(rings=len(rings),local_edges=len(local),total_single_link_degree=sum(ds),
                max_degree=max(ds),histogram={d:ds.count(d) for d in sorted(set(ds))},private=[len(s) for s in disjoint])

def main():
    n=counts()
    assert n[3]==768
    moment=Q(3*n[3],4**11)
    assert moment==Q(9,16384)
    return dict(haar_z=str(moment),component_colour_counts=n,geometry=geometry())

if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,indent=2))
