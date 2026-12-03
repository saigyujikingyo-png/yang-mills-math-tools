"""Check the double conditional law, pin geometry and path multiplicities."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

def arms():
    # Nonuniform reversible three-state kernel, exact rational arithmetic.
    checked=0
    for j in range(1,12):
        M=[[3*j+4,2,1],[2,4*j+5,3],[1,3,5*j+4]]
        p=[sum(row) for row in M];pi=[F(t,sum(p)) for t in p]
        P=[[F(t,z) for t in row] for row,z in zip(M,p)]
        I=range(3)
        for g in product([-2,0,1,4],repeat=3):
            avg=lambda i,h:sum(P[i][x]*h[x] for x in I)
            L=[avg(i,[x*x for x in g])-avg(i,g)**2 for i in I]
            total=sum(pi[i]*L[i] for i in I)
            for U in [(0,),(1,2)]:
                cap=0;alt=0
                for y,z in product(I,repeat=2):
                    law=[pi[i]*P[i][y]*P[i][z] for i in I]
                    hit=sum(law[i] for i in U)
                    cap=max(cap,hit/sum(law))
                    alt+=hit*(g[y]-g[z])**2/2
                assert sum(pi[i]*L[i] for i in U)==alt<=cap*total
                checked+=1
    return checked

def move(y,j,t,L):
    return tuple((q+(i==j)*t)%L for i,q in enumerate(y))

def side(s,L,i):
    origin=(0,0,0)
    pair=[u for u in range(3) if u!=i]
    pins=set();loops=[]
    congestion=Counter()
    longest=0
    for u in product(range(s),repeat=3):
        x=tuple(4*r for r in u)
        for j in pair:
            pin=(move(x,j,1,L),i)
            assert pin not in pins
            pins.add(pin)
            forward=[(a,1) for a in range(3) for _ in range(x[a])]
            loop=[(i,1),(j,1),(i,-1),(j,-1)]
            backward=[(a,-t) for a,t in reversed(forward)]
            v=origin
            path=forward+loop+backward
            longest=max(longest,len(path))
            visited=[]
            for t,(a,sign) in enumerate(path):
                if t==len(forward):assert v==x
                if sign<0:v=move(v,a,sign,L)
                congestion[a]+=1
                if len(forward)<=t<len(forward)+4:visited.append((v,a))
                if sign>0:v=move(v,a,sign,L)
            assert v==origin
            loops.append((pin,set(visited)))
    for (v,a),edges in loops:
        assert edges&pins=={(v,a)}
        for j,sgn in product(pair,[-1,1]):assert (move(v,j,sgn,L),a) not in pins
    assert len(pins)==2*s**3
    assert longest==24*s-20 and max(congestion.values())<=2*s**3*longest
    return max(congestion.values())

def main():
    geom=[]
    for s in range(1,8):
        z=[side(s,L,i) for i,L in product(range(3),[4*s,4*s+1,4*s+4])]
        geom.append(dict(s=s,longest=24*s-20,max_congestion=max(z),cap=2*s**3*(24*s-20)))
    controls=[]
    for t in range(2,15):
        eps=F(1,2**t)
        loss=1-(1-eps)**2
        assert loss==eps*(2-eps)
        controls.append(str(loss))
    print(json.dumps(dict(two_arm_inequalities=arms(),geometries=63,paths=geom,
                          spectator_losses=controls),indent=2))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
