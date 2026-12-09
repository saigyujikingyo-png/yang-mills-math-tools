#!/usr/bin/env python3
"""Exact original spatial incidence/gauge controls for MN3, not Wilson sampling.

Q8-valued deterministic test configurations are used only to verify algebraic
identities in the stated cubic geometry.  They do NOT replace continuous Haar
in the theorem or certificate, and are NOT a full4D Gibbs simulation.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import random

ROOT=Path(__file__).resolve().parent
ONE=(1,0,0,0)
Q8=[tuple(s*(i==j) for i in range(4)) for j in range(4) for s in [-1,1]]


def mul(a,b):
    w,x,y,z=a;v,i,j,k=b
    return (w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,
            w*j-x*k+y*v+z*i,w*k+x*j-y*i+z*v)


def inv(a): return (a[0],-a[1],-a[2],-a[3])
def neg(a): return tuple(-x for x in a)


def main():
    side=4
    sites=list(product(range(side),repeat=3))
    links=[(x,d) for x in sites for d in range(3)]
    def step(x,d): return tuple((v+1)%side if i==d else v for i,v in enumerate(x))
    faces=[[(x,d,1),(step(x,d),e,1),(step(x,e),d,-1),(x,e,-1)]
           for x in sites for d in range(3) for e in range(d+1,3)]
    incidence=Counter((x,d) for f in faces for x,d,_ in f)
    assert set(incidence.values())=={4}
    assert all(len({(x,d) for x,d,_ in f})==4 for f in faces)
    def defect(U):
        out=0
        for f in faces:
            q=ONE
            for x,d,s in f:q=mul(q,U[x,d] if s==1 else inv(U[x,d]))
            out+=1-q[0]
        return out
    def gauge(U,g):return {(x,d):mul(mul(g[x],U[x,d]),inv(g[step(x,d)])) for x,d in links}
    def chord2(U,V):return sum(1-sum(a*b for a,b in zip(U[e],V[e])) for e in links)
    def center(U,bits):return {(x,d):neg(U[x,d]) if bits[d] and x[d]==0 else U[x,d] for x,d in links}
    def winding(U,d):
        q=ONE;x=(0,0,0)
        for _ in range(side):q=mul(q,U[x,d]);x=step(x,d)
        return q[0]
    identity={e:ONE for e in links}
    rng=random.Random(20261209)
    counts={"link_face_incidence":len(links),"plaquette_distinct_link_checks":len(faces),
            "gauge_invariance":0,"center_invariance":0,"curvature_chord_bound":0,
            "pure_gauge_flatness":0,"flat_center_toron_controls":0}
    for trial in range(128):
        U={e:rng.choice(Q8) for e in links}
        V={e:U[e] for e in links}
        for e in rng.sample(links,1+trial%12):V[e]=mul(rng.choice(Q8),V[e])
        g={x:rng.choice(Q8) for x in sites}
        du,dv=defect(U),defect(V)
        Ug,Vg=gauge(U,g),gauge(V,g)
        assert defect(Ug)==du and defect(Vg)==dv
        assert chord2(Ug,Vg)==chord2(U,V)
        counts["gauge_invariance"]+=2
        # |sqrt(du)-sqrt(dv)|<=4 sqrt(chord2), with no irrational arithmetic.
        w=du+dv-16*chord2(U,V)
        assert w<=0 or w*w<=4*du*dv
        counts["curvature_chord_bound"]+=1
        for bits in product([0,1],repeat=3):
            assert defect(center(U,bits))==du
            counts["center_invariance"]+=1
        pure=gauge(identity,g)
        assert defect(pure)==0
        assert all(winding(pure,d)==1 for d in range(3))
        counts["pure_gauge_flatness"]+=1
    for bits in product([0,1],repeat=3):
        toron=center(identity,bits)
        assert defect(toron)==0
        assert all(winding(toron,d)==(-1 if bits[d] else 1) for d in range(3))
        counts["flat_center_toron_controls"]+=1
    # Infimal-convolution algebra: 9(a²+2b²)-(a+4b)²=2(2a-b)².
    for a in range(13):
        for b in range(13):assert 9*(a*a+2*b*b)-(a+4*b)**2==2*(2*a-b)**2
    counts["D_over_9_quadratic_identities"]=169
    result={"status":"PASS_EXACT_INTEGER_ALGEBRA_AND_GEOMETRY",
            "geometry":{"periods":[4,4,4],"vertices":len(sites),"links":len(links),"faces":len(faces)},
            "counts":counts,"total_checks":sum(counts.values()),
            "scope":"Q8 test values verify original cubic SU2 algebra; theorem remains continuous Haar; not Wilson sampling or a4D spectral certificate",
            "new_etd_events":0}
    (ROOT/"GAUGE-CURVATURE-EXACT.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":main()
