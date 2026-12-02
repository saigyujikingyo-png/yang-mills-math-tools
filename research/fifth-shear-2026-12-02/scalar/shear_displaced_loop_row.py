"""Compile the frozen even and odd exterior test into a single ordinary SU(2) Wilson loop row."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from .energy_range_loop_bound import bessel_upper, incident, links, round_up
from .energy_range_wilson_loops import connector, loop_products, parse_reader
from .shear_displaced_cert import SITES, ZERO, geometry, odd_placements, offset
from .shear_displaced_scores import DATA, column, load, odd_grids, odd_ruler_coefficients, pair_scores
from .ward_overlap_attack.indirect import glue, reader, reduced


def displaced_row(folder):
    pilot,_ = load(folder/"displaced-midpoint.json")
    l,h,_,digest = odd_ruler_coefficients(pilot,odd_placements())
    row = defaultdict(F)
    for z,w in geometry()[0].items():
        weight=F(2154 if w==ZERO else 153,10**7)
        row[3,w] += 2*weight
        for sign in (-1,1):
            row[3,offset(w,z,sign)] -= weight
        row[0,ZERO] -= weight**2
        row[0,z] += weight**2
    for w,lin,quad in zip(SITES,l,h):
        a,b = F(int(lin),10**7),F(int(quad),10**14)
        for perm in permutations(w):
            for sign in (-1,1):
                site = tuple(sign*x%4 for x in perm)
                row[2,site] += (a-b)/12
                row[4,site] -= a/12
                row[0,site] += b/12
    raw = {k:v for k,v in row.items() if v}
    third,_ = load(folder/"displaced-target.json")
    cross,cov = odd_grids(third)
    scores = pair_scores(third)+cross@(l/10**7)+cov@(h/10**14)
    check = sum(float(a)*column(third[k],w) for (k,w),a in raw.items())
    assert np.max(abs(scores-check))<1e-16
    return raw,digest


def compile_terms(raw):
    raw={key:F(weight) for key,weight in raw.items()}
    # The reader supplies component 1. Averaging the displacement over the six permutations
    # converts that reader to the normalized three-component dot pairing in the Wilson law.
    symmetric = defaultdict(F)
    for (k,w),value in raw.items():
        for v in permutations(w):
            symmetric[k,v] += value/6
    spec = reader("shear")
    spec["periods"] = [4,4,4,12]
    _,periods,left,right = parse_reader(spec)
    coefficients = defaultdict(F)
    for (t,w),weight in symmetric.items():
        if not weight:
            continue
        translated = [(tuple(a+b for a,b in zip(site,(*w,0))),path,v) for site,path,v in right]
        layer = defaultdict(F)
        for origin,a,alpha in left:
            for dest,b,beta in translated:
                for word in glue(a,b,connector(origin,dest,t,periods)):
                    layer[word] += alpha*beta/2
        if w in (ZERO,(0,1,2)):
            independent = defaultdict(F)
            for word,v in loop_products(left,translated,t,periods).items():
                independent[reduced(word)] += v
            assert {j:v for j,v in layer.items() if v}=={j:v for j,v in independent.items() if v}
        for word,v in layer.items():
            coefficients[word] += weight*v
    terms = [[list(word),str(value)] for word,value in sorted(coefficients.items()) if value]
    assert sum(F(v) for _,v in terms)==0
    return {"periods":periods,
            "pair_coefficients":[[t,*w,str(v)] for (t,w),v in sorted(raw.items())],
            "loop_terms":terms}


def compile_row(folder):
    raw,digest=displaced_row(folder)
    return {**compile_terms(raw),"ruler_sha256":digest}


def termwise_bounds(row):
    """Condition on independent links occurring once, retaining the signed constant exactly."""
    periods=tuple(row["periods"])
    @lru_cache(None)
    def faces(edge):
        return incident(edge,periods)
    strengths=defaultdict(F)
    histogram=Counter()
    constant=F(0)
    for word,value in row["loop_terms"]:
        if not word:
            constant+=F(value)
            continue
        candidates={edge for edge,n in Counter(links(word,periods)).items() if n==1}
        chosen=0
        while candidates:
            # Low incidence first. Coordinates break every tie reproducibly.
            edge=min(candidates,key=lambda e:(sum(not faces(e).isdisjoint(faces(j))
                                                   for j in candidates),e))
            candidates={j for j in candidates if faces(edge).isdisjoint(faces(j))}
            chosen+=1
        strengths[chosen]+=abs(F(value))
        histogram[chosen]+=1
    a=bessel_upper(6*F("2.299188"))
    radius=sum(v*a**power for power,v in strengths.items())
    return {"constant":str(constant),"independent_link_counts":dict(sorted(histogram.items())),
            "lower":str(-F(round_up(radius-constant,12))),"upper":round_up(constant+radius,12)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--write",type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--bounds",action="store_true",help="also enclose the full signed row term by term")
    options=parser.parse_args()
    row=compile_row(options.data)
    data=json.dumps(row,sort_keys=True,separators=(",",":")).encode()
    if options.write:
        options.write.write_bytes(gzip.compress(data,mtime=0))
    if options.verify and gzip.decompress(options.verify.read_bytes())!=data:
        raise ValueError("the archived Wilson row differs from the recomputation")
    result={"displaced_coefficients":len(row["pair_coefficients"]),"nonzero_loops":len(row["loop_terms"])}
    if options.bounds:
        result["termwise"]=termwise_bounds(row)
    print(json.dumps(result,indent=2))
