"""Rational fixed-background upper bound on the curvature at an empty cross seam."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

try:
    from .mixed_paired_winding_seam import bessel, ceil_grid
    from .mixed_paired_winding_seam_probe_run import DIR
except ImportError:
    from mixed_paired_winding_seam import bessel, ceil_grid
    from mixed_paired_winding_seam_probe_run import DIR


def endpoints(L):
    torus=[(x,y,z) for x in range(L) for y in range(L) for z in range(L)]
    def moved(x,k,d):
        y=list(x); y[k]=(y[k]+d)%L; return tuple(y)
    def comp(x):
        return ((x[0]+x[1])%L//2,x[2])
    cycles=defaultdict(list)
    for u in torus:
        cycles[comp(u)].append(u)
    pos={}
    for points in cycles.values():
        start=min(points); prev=None; u=start
        for j in range(2*L):
            assert u not in pos
            pos[u]=j
            options=[moved(u,k,d) for k in (0,1) for d in (-1,1)]
            options=[w for w in options if comp(w)==comp(u) and w!=prev]
            prev,u=u,min(options)
        assert u==start
    edges=defaultdict(list)
    for u in torus:
        for k in range(3):
            y=moved(u,k,1)
            ca,cb=comp(u),comp(y)
            if ca==cb: continue
            if ca<cb: edges[(ca,cb)].append((pos[u],pos[y]))
            else: edges[(cb,ca)].append((pos[y],pos[u]))
    assert len(edges)==L*L
    counts=Counter()
    for group in edges.values():
        assert len(group)==2*L
        for i,j in group:
            for k,l in group:
                di,dj=abs(i-k),abs(j-l)
                counts[min(di,2*L-di),min(dj,2*L-dj)]+=1
    return counts


def certify(L,beta):
    counts=endpoints(L)
    rlo=bessel(1,beta)[0]
    cut=14
    upper=[(n,ceil_grid(bessel(n,beta)[1]/rlo,10**22)) for n in range(2,cut+1)]
    def eta(j):
        result=F(0)
        for n,r in upper:
            item=n*n*r**j
            if n==cut:
                ratio=F((cut+1)**2,cut**2)*(beta/(2*(cut+1)))**j
                assert ratio<1
                item/=1-ratio
            result+=item
        return ceil_grid(result,10**20)
    s=2*L
    e=[None]+[eta(j) for j in range(1,s+1)]
    assert e[s]<1
    f=[F(1)]
    for d in range(1,L+1):
        rough=(e[d]+e[s-d]+e[d]*e[s-d])/(1-e[s])
        f.append(min(F(1),ceil_grid(rough,10**18)))
    bound=sum(count*f[d]*f[r] for (d,r),count in counts.items())
    assert sum(counts.values())==L*L*(2*L)**2
    return {"L":L,"beta":str(beta),"eta_cycle_upper":float(e[s]),
            "one_seam_variance_upper":float(ceil_grid(bound,1000)),
            "abs_entropy_curvature_upper":float(ceil_grid(2*bound,1000)),
            "dist_factors_upper":[float(x) for x in f],
            "ordered_face_pair_counts":{f"{i},{j}":v for (i,j),v in sorted(counts.items())}}


if __name__=="__main__":
    result=[certify(L,b) for L,b in [(12,F("2.299188")),(24,F("2.510363"))]]
    for q in result:
        print(q["L"],q["one_seam_variance_upper"],q["abs_entropy_curvature_upper"])
    (DIR/"zero_bound.json").write_text(json.dumps(result,indent=2)+"\n")
