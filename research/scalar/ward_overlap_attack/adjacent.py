"""Pay signed thermal overlap rows with a bounded adjacent-block amplitude."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from pathlib import Path
import gzip
import json

from scalar.energy_range_loop_bound import bessel_upper, incident, links, round_up
from scalar.ward_overlap_attack.attack import as_ratio
from scalar.ward_overlap_attack.indirect import RAW, reader


HERE=Path(__file__).resolve().parent
CUBIC=tuple((*p,3) for p in permutations(range(3)))


@cache
def pair_orbit(a,b,disp):
    # Individual axis reflections remove all signs of the doubled center
    # displacement. Pair exchange reverses it again, and swaps the planes.
    reps=[]
    for perm in CUBIC:
        planes=sorted((tuple(sorted(perm.index(i) for i in a)),
                       tuple(sorted(perm.index(i) for i in b))))
        reps.append((planes[0],planes[1],tuple(disp[i] for i in perm)))
    return min(reps)


def grouped(channel,periods,h,k=1):
    source=[]
    for term in reader(channel)["left"]:
        axes=tuple(sorted({abs(x)-1 for x in term["path"]}))
        source.append((axes,h*term["offset"][3],F(term["weight"])))
    out=defaultdict(F)
    # Full volume convention (L_spatial/h)^3 times native-slice averages.
    for a,ta,wa in source:
        for b,tb,wb in source:
            coefficient=wa*wb/h**3
            offs=[h*(int(j in b)-int(j in a)) for j in range(4)]
            offs[3]+=2*(k*h+tb-ta)
            for d in product(*(range(n) for n in periods[:3])):
                positive=[]
                for j,shift in enumerate((*d,0)):
                    q=(2*shift+offs[j])%(2*periods[j])
                    positive.append(min(q,2*periods[j]-q))
                out[pair_orbit(a,b,tuple(positive))]+=coefficient
    assert sum(out.values())==0
    return {key:v for key,v in out.items() if v}


@cache
def independent_subset(adjacency):
    @cache
    def solve(mask):
        if not mask:
            return 0
        bits=[i for i in range(len(adjacency)) if mask&(1<<i)]
        v=max(bits,key=lambda i:(mask&adjacency[i]).bit_count())
        if not mask&adjacency[v]:
            return mask
        remaining=mask^(1<<v)
        keep=(1<<v)|solve(remaining&~adjacency[v])
        drop=solve(remaining)
        return keep if keep.bit_count()>=drop.bit_count() else drop
    return solve((1<<len(adjacency))-1)


@cache
def link_faces(edge,periods):
    return incident(edge,periods)


def independent_edges(key,periods,h):
    a,b,dist=key
    even=[d+h*(int(j in a)-int(j in b)) for j,d in enumerate(dist)]
    assert all(n%2==0 for n in even)
    shift=tuple((n//2)%p for n,p in zip(even,periods))
    def square(axes,base):
        d,e=(axis+1 for axis in axes)
        path=[v for v in (d,e,-d,-e) for _ in range(h)]
        return {(tuple((k+y)%n for k,y,n in zip(p,base,periods)),i)
                for p,i in links(path,periods)}
    first=square(a,(0,0,0,0))
    last=square(b,shift)
    candidates=sorted(first^last)
    neighborhoods=[link_faces(e,periods) for e in candidates]
    adjacency=tuple(sum(1<<j for j,b in enumerate(neighborhoods) if i!=j and not a.isdisjoint(b))
                    for i,a in enumerate(neighborhoods))
    mask=independent_subset(adjacency)
    chosen=[e for i,e in enumerate(candidates) if mask&(1<<i)]
    touched=set()
    for e in chosen:
        assert touched.isdisjoint(link_faces(e,periods))
        touched.update(link_faces(e,periods))
    return chosen


def amplitude(channel,periods,h,beta):
    coeffs=grouped(channel,periods,h)
    a=bessel_upper(6*beta)
    by_edges=defaultdict(F)
    cert=[]
    for (u,v,dist),amount in sorted(coeffs.items()):
        selected=independent_edges((u,v,dist),periods,h)
        by_edges[len(selected)]+=abs(amount)
        cert.append([u,v,dist,str(amount),[[*p,i+1] for p,i in selected]])
    upper=sum(c*a**m for m,c in by_edges.items())
    return upper,{"channel":channel,"native_periods":periods,"primitive_side":h,
               "beta":str(beta),"bessel_upper":str(a),"orbits":len(cert),
               "coefficient_l1_by_independent_edge_count":{m:str(c) for m,c in sorted(by_edges.items())},
               "W1_upper_exact":str(upper),"W1_upper_round_up":round_up(upper)},cert


def envelope(raw,n):
    num=defaultdict(F)
    for k,c in raw.items():
        num[int(k)-1]+=c
        num[n-int(k)-1]+=c
    den={0:F(1),n-2:F(1)}
    u,cell,index,_,x,wit=as_ratio(num,den)
    return u,{"paired_numerator":{k:str(v) for k,v in sorted(num.items()) if v},
              "denominator":{k:str(v) for k,v in den.items()},"upper_per_W1_exact":str(u),
              "bernstein_interval_of_16":cell,"bernstein_index":index,
              "positive_pair_x":str(x),"pair_value_per_W1":str(wit)}


def main():
    cases=[("mixed",(4,4,4,12),1,F("2.299188")),
           ("shear",(4,4,4,12),1,F("2.299188")),
           ("mixed",(12,)*4,1,F("2.299188")),("mixed",(24,)*4,2,F("2.510363")),
           ("mixed",(16,)*4,1,F("2.299188"))]
    readings=json.loads((HERE/"rows.json").read_text())["rows"]
    refs,full=[],[]
    for channel,periods,h,beta in cases:
        upper,info,cert=amplitude(channel,periods,h,beta)
        rows=[]
        if periods[0]==4:
            sources=[("R0-K3/2-z1/4",RAW)]
        else:
            sources=[(r["id"],{int(k):F(v) for k,v in r["raw_W_coefficients"].items()})
                     for r in readings if r["length"]==periods[0] and r["two_strictly_free_arcs"]]
        for name,raw in sources:
            u,proof=envelope(raw,periods[3]//h)
            assert u>=0
            rows.append({"id":name,"upper_exact":str(upper*u),"upper_round_up":round_up(upper*u),
                         "moment_proof":proof})
        info["signed_rows"]=rows
        refs.append(info)
        full.append({"native_periods":periods,"channel":channel,"side":h,"orbit_certificates":cert})
        print(channel,periods,info["orbits"],info["W1_upper_round_up"],rows[0]["upper_round_up"],flush=True)
    (HERE/"adjacent.json").write_text(json.dumps(refs,indent=2)+"\n")
    (HERE/"adjacent_face_certificates.json.gz").write_bytes(
         gzip.compress(json.dumps(full,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    main()
