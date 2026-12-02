"""Geometry, time-link projection and axial-gauge checks for expanding Wilson boxes."""

from fractions import Fraction
from itertools import combinations, product
from math import cos, exp, sin

import numpy as np

from scalar.column_pair import conjugate, multiply
from scalar.strong_layers import edges_of_face


def wall_fraction(length,width):
    pieces=length//width
    if width<2 or pieces<2:
        raise ValueError("At least two boxes of side two or more are needed")
    walls=[i*length//pieces for i in range(pieces)]
    labels={x:j for j,start in enumerate(walls)
            for x in range(start+1,(walls+[length])[j+1])}
    def owner(point):
        return tuple(labels[p] for p in point) if all(p in labels for p in point) else None
    def step(point,i):
        shifted=list(point)
        shifted[i]=(shifted[i]+1)%length
        return tuple(shifted)
    points=list(product(range(length),repeat=3))
    spatial={}
    for x in points:
        for i in range(3):
            neighbors={owner(x),owner(step(x,i))}-{None}
            assert len(neighbors)<=1
            spatial[x,i]=next(iter(neighbors),None)
    for x in points:
        for axes in combinations(range(3),2):
            assert len({spatial[e] for e in edges_of_face(x,axes,length)}-{None})<=1
        for i in range(3):
            assert len({spatial[x,i],owner(x),owner(step(x,i))}-{None})<=1
    retained=sum(v is None for v in spatial.values())+sum(owner(x) is None for x in points)
    fraction=Fraction(retained,4*length**3)
    if length%width==0:
        edge=Fraction(2,width)-Fraction(1,width**2)
        time=1-(1-Fraction(1,width))**3
        assert fraction==(3*edge+time)/4
    return fraction


def projection_check():
    # Two spatial edges from wall to interior to wall. A wall transport at
    # each end and a magnetic potential of the product make the test noncentral.
    group=[tuple(s*int(i==j) for i in range(4)) for j in range(4) for s in (1,-1)]
    states=list(product(group,repeat=2))
    indices={x:i for i,x in enumerate(states)}
    avg=np.zeros((len(states),len(states)))
    for i,(u,v) in enumerate(states):
        for g in group:
            moved=(multiply(u,conjugate(g)),multiply(g,v))
            avg[i,indices[moved]]+=1/len(group)
    def layer(beta,a,b,gamma):
        raw=np.empty_like(avg)
        integrated=np.empty_like(avg)
        for i,(x,y) in enumerate(states):
            for j,(u,v) in enumerate(states):
                wall=exp(gamma*(multiply(x,y)[0]+multiply(u,v)[0])/2)
                au=multiply(a,u)
                vb=multiply(v,conjugate(b))
                raw[i,j]=wall*exp(beta*(np.dot(x,au)+np.dot(y,vb)))
                total=sum(exp(beta*(multiply(multiply(au,conjugate(g)),conjugate(x))[0]+
                                    multiply(multiply(g,vb),conjugate(y))[0])) for g in group)
                integrated[i,j]=wall*total/len(group)
        assert np.allclose(integrated,raw@avg,atol=1e-13,rtol=0)
        assert np.allclose(avg@raw,raw@avg,atol=1e-13,rtol=0)
        return raw,integrated
    k1,p1=layer(.7,group[2],group[5],.31)
    k2,p2=layer(.4,group[6],group[3],-.22)
    # The entire periodic holonomy is accounted for by the final projector.
    return abs(np.trace(p1@p2)-np.trace(k1@k2@avg))/np.trace(p1@p2)


def axial_check(spatial=3,time=5):
    rng=np.random.default_rng(2026112841)
    shape=(time,spatial,spatial,spatial)
    points=list(product(*(range(x+1) for x in shape)))
    def step(x,i):
        result=list(x)
        result[i]+=1
        return tuple(result)
    def unit(d):
        v=rng.normal(size=d)
        return v/np.linalg.norm(v)
    gauges={x:unit(4) for x in points}
    links={}
    for x in points:
        for i in range(4):
            if x[i]==shape[i]:
                continue
            small=(cos(.012),*(sin(.012)*unit(3)))
            links[x,i]=multiply(multiply(conjugate(gauges[x]),small),gauges[step(x,i)])
    face_error=0.
    for x in points:
        for i,j in combinations(range(4),2):
            if x[i]==shape[i] or x[j]==shape[j]:
                continue
            a=multiply(links[x,i],links[step(x,i),j])
            b=multiply(links[x,j],links[step(x,j),i])
            face_error=max(face_error,np.linalg.norm(np.subtract(a,b)))
    tree={}
    for x in points:
        start=(0,0,0,0)
        hol=(1.,0.,0.,0.)
        for i,n in enumerate(x):
            for _ in range(n):
                hol=multiply(hol,links[start,i])
                start=step(start,i)
        tree[x]=hol
    link_error=max(np.linalg.norm(np.subtract(multiply(tree[x],v),tree[step(x,i)]))
                   for (x,i),v in links.items())
    assert link_error<=3*spatial*face_error+1e-12
    return link_error,face_error


if __name__=="__main__":
    for length,width in ((8,2),(12,3),(15,4),(18,6)):
        print(f"L={length} target width={width} retained links {wall_fraction(length,width)}")
    error=projection_check()
    assert error<5e-14
    print(f"Nonabelian periodic time projection relative error {error:.3g}")
    print("Axial tree maximum link and plaquette chordal errors",axial_check())
