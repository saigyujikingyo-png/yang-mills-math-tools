"""Exterior third-slice shear tests retaining the midpoint spatial cancellation."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product

from .wilson_shear_force_range import face_edges


def exterior_geometry(equal_time_blocks=False,odd_times=None):
    periods = (12,4,4,4)
    origin = (0,0,0,0)
    incident = defaultdict(set)
    source = set()
    for site in product(*(range(n) for n in periods)):
        for i,j in combinations(range(4),2):
            edges = face_edges(site,i,j,1,periods)
            for e in edges:
                incident[e].update(edges)
            if site == origin or (site == (1,0,0,0) and i > 0):
                source.update(edges)
    assert len(source) == 22
    dist = dict.fromkeys(source,0)
    todo = deque(source)
    while todo:
        e = todo.popleft()
        for f in incident[e]:
            if f not in dist:
                dist[f] = dist[e]+1
                todo.append(f)
    def separation(t, x):
        shift = (t,*x)
        return min(dist[tuple((v+d)%n for v,d,n in zip(site,shift,periods)),axis]
                   for site,axis in source)
    sites = list(product(range(4),repeat=3))
    if equal_time_blocks:
        sep = {w:separation(0,w) for w in sites}
        return {r:[w for w in sites if sep[w]>r] for r in (1,2,3)}
    diff = lambda x,y:tuple((v-w)%4 for v,w in zip(x,y))
    if odd_times is not None:
        t,u=odd_times
        if not (0<t<3 and u==6-t):
            raise ValueError("choose the reflected pair (1,5) or (2,4)")
        sep={k:{w:separation(k,w) for w in sites} for k in (t,u,(t-6)%12,(u-6)%12,6)}
        out={}
        for z in sites:
            radius=(sep[6][z]-2)//2
            choices=[w for w in sites if min(sep[k][w] for k in (t,u))>radius
                     and min(sep[(k-6)%12][diff(w,z)] for k in (t,u))>radius]
            if choices:
                out[z]=choices
        return out
    dist3 = {x:separation(3,x) for x in sites}
    dist9 = {x:separation(9,x) for x in sites}
    exterior = {}
    for z in sites:
        r = (separation(6,z)-2)//2
        exterior[z] = [w for w in sites if min(dist3[w],dist9[diff(w,z)]) > r]
    return exterior


def geometry():
    selected = {}
    raw = Counter()
    add = lambda x,y:tuple((v+w)%4 for v,w in zip(x,y))
    diff = lambda x,y:tuple((v-w)%4 for v,w in zip(x,y))
    for z,sites in exterior_geometry().items():
        if not any(z):
            continue
        allowed = [w for w in sites if add(w,z) in sites]
        if not allowed:
            continue
        w = min(allowed,key=lambda x:(sum(min(i,4-i) for i in x),x))
        selected[z] = w
        raw[w] += 2
        raw[add(w,z)] -= 1
        raw[diff(w,z)] -= 1
    assert sum(raw.values()) == 0
    return selected, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ruler",type=F,help="print coefficients for a common rational ruler")
    args = parser.parse_args()
    selected, raw = geometry()
    print("external third-slice differences",len(selected),"of 63")
    print("coefficient of same-site third-time correlator",raw[0,0,0])
    x = F(1,2)
    c3 = (x**3+x**9)/(1+x**12)
    ell = raw[0,0,0]*c3
    print("signed improvement on spatially independent check",float(ell**2/(4*len(selected))))
    if args.ruler is not None:
        correction = Counter({(3,*w):a*args.ruler for w,a in raw.items()})
        correction[0,0,0,0] -= args.ruler**2*len(selected)
        for z in selected:
            correction[0,*z] += args.ruler**2
        for index,weight in sorted(correction.items()):
            if weight:
                print(*index,weight)
