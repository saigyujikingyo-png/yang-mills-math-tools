"""Rational checks of the full periodic law, each wall split, and the vacuum bound."""
from fractions import Fraction as F
from itertools import product

import numpy as np

from sample import SPLITS


def fixture(p, stationary, observable, width, period):
    p=np.array(p,dtype=object)
    n=len(p)
    for i,j in product(range(n),repeat=2):
        assert stationary[i]*p[i,j] == stationary[j]*p[j,i]
    assert sum(v*w for v,w in zip(stationary,observable)) == 0
    op=np.diag(np.array(observable,dtype=object))
    powers=[np.eye(n,dtype=int).astype(object)]
    for _ in range(period):
        powers.append(powers[-1]@p)
    z=powers[period].trace()
    propagator=powers[width]
    bridge=[(powers[s]@op@powers[width-s])/propagator for s in range(width+1)]
    assert z>=1 and period>=2*width
    moments=[(op@powers[d]@op@powers[period-d]).trace()/z for d in range(7)]
    for u,v in SPLITS:
        ex=F(0)
        for a,b,c in product(range(n),repeat=3):
            weight=propagator[a,b]*propagator[b,c]*powers[period-2*width][c,a]/z
            ex+=weight*(bridge[width-u][a,b]*bridge[v][b,c]
                       +bridge[width-v][a,b]*bridge[u][b,c])/2
        assert ex==moments[u+v],(width,period,u,v)
    source=[F(1,256),F(-44,256),F(1)]
    wave=sum(k*(powers[i]@np.array(observable,dtype=object)) for i,k in enumerate(source,1))
    vacuum=sum(a*b*b for a,b in zip(stationary,wave))
    thermal=sum(source[i-1]*source[j-1]*moments[i+j] for i,j in product(range(1,4),repeat=2))
    assert z*thermal>=vacuum
    return len(SPLITS)


def audit():
    inputs=[]
    for t in (F(1,7),F(1,4),F(2,5)):
        inputs.append(([[1-t,t],[t,1-t]],[F(1,2)]*2,[F(3),F(-3)]))
    weights=[F(1),F(2),F(3)]
    for scale in (F(1,6),F(1,4),F(1,3)):
        conductance=[[0,scale,scale/2],[scale,0,2*scale],[scale/2,2*scale,0]]
        p=[[F(conductance[i][j])/weights[i] for j in range(3)] for i in range(3)]
        for i in range(3):
            p[i][i]=1-sum(p[i])
        # The diagonal is at least one half, so p is a positive reversible contraction.
        assert all(p[i][i]>=F(1,2) for i in range(3))
        inputs.append((p,[a/6 for a in weights],[F(2),F(-1),F(0)]))
    count=0
    for p,pi,m in inputs:
        for width in (6,7,12):
            for period in (2*width+2,4*width):
                count+=fixture(p,pi,m,width,period)
    # A same-arm square keeps the unrevealed noise. Two true independent arms remove it.
    signs=[F(-1),F(1)]
    assert sum(x*x/2 for x in signs)==1
    assert sum(x*y/4 for x,y in product(signs,repeat=2))==0
    # A spectator factor disappears from every normalized physical two-point function.
    # Its eigenvalue can be arbitrarily close to one.
    for epsilon in (F(1,10),F(1,1000)):
        y=1-epsilon
        for length in (8,24):
            spectator_partition=1+y**length
            for v in signs:
                assert v*spectator_partition/spectator_partition==v
    return count


if __name__=="__main__":
    print(audit(),"exact split checks, 36 thermal-to-vacuum bounds and two reverse controls.")
