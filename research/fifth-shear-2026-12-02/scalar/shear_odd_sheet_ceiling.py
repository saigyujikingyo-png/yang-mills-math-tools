"""Bound all scalar-weighted even and odd exterior shear combinations in one working event."""

from itertools import product
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import DATA
from .shear_displaced_cert import odd_placements
from .shear_displaced_scores import load
from .shear_spatial_cancel import exterior_geometry


def ceiling(path,alpha=.05):
    arrays,frames=load(path)
    f={k:np.fft.fftn(v,axes=(1,2,3)).real for k,v in arrays.items()}
    with np.load(DATA/"midpoint-source.npz") as ar:
        near=ar["midpoint"][:len(f[0]),:frames,0].mean(axis=1)*184528125/111889600832
    keys={}
    for k in product(range(4),repeat=3):
        orbit=min(tuple(sorted(k)),tuple(sorted((-i)%4 for i in k)))
        keys.setdefault(orbit,[]).append(k)
    placements=odd_placements()
    allowed=list(placements)
    assert len(keys)==13 and len(allowed)==57
    def weight(k):
        twice_cos=(2,0,-2,0)
        return sum(2+twice_cos[sum(a*b for a,b in zip(k,z))%4] for z in allowed)
    # Compute the actual orbit-pair coefficients before allocating simultaneous tails.
    def site_key(k):
        return min(tuple(sorted(k)),tuple(sorted((-i)%4 for i in k)))
    pair_counts={}
    for z,sites in placements.items():
        for w in sites:
            pair=tuple(sorted((site_key(w),site_key(tuple((a-b)%4 for a,b in zip(w,z))))))
            pair_counts[pair]=pair_counts.get(pair,0)+1
    assert sum(pair_counts.values())==961
    even_pairs={}
    for z,sites in exterior_geometry().items():
        if not any(z):
            continue
        for w in sites:
            pair=tuple(sorted((site_key(w),site_key(tuple((a-b)%4 for a,b in zip(w,z))))))
            even_pairs[pair]=even_pairs.get(pair,0)+1
    assert sum(even_pairs.values())==2538
    even_pairs={p:count for p,count in even_pairs.items() if p[0]!=p[1]}
    tails=51+2*(len(pair_counts)+len(even_pairs))
    crit=student.ppf(1-alpha/tails,len(near)-1)
    def endpoint(series,sign):
        return series.mean()+sign*crit*series.std(ddof=1)/np.sqrt(len(series))
    even,odd,zero=0.,0.,0.
    gram_floor=float("inf")
    for orbit,points in keys.items():
        def avg(field):
            return np.mean([field[(slice(None),*k)] for k in points],axis=0)
        hi=endpoint(avg(f[2]-f[4]),1)
        lo=endpoint(avg(f[0]-f[2]),-1)
        gram_floor=min(gram_floor,lo)
        if hi<0 or lo<=0:
            raise ValueError(f"odd mode {orbit} lacks consistent bounds")
        contribution=sum(weight(k) for k in points)/(4*64)*hi**2/lo
        odd+=contribution
        if any(orbit):
            hi,lo=endpoint(avg(f[3]),1),endpoint(avg(f[0]),-1)
            if hi<0 or lo<=0:
                raise ValueError(f"even mode {orbit} lacks consistent bounds")
            even+=len(points)*hi**2/lo
        else:
            zero=contribution
    delta=arrays[2]-arrays[4]
    position={key:np.mean([delta[(slice(None),*k)] for k in points],axis=0) for key,points in keys.items()}
    envelope=0.
    for (k,l),count in pair_counts.items():
        values=position[k]+position[l]
        magnitude=max(abs(endpoint(values,-1)),abs(endpoint(values,1)))
        envelope+=count*magnitude**2
    local=envelope/(4*gram_floor)
    position3={key:np.mean([arrays[3][(slice(None),*k)] for k in points],axis=0) for key,points in keys.items()}
    even_envelope=0.
    for (k,l),count in even_pairs.items():
        values=position3[k]-position3[l]
        magnitude=max(abs(endpoint(values,-1)),abs(endpoint(values,1)))
        even_envelope+=count*magnitude**2
    even_local=even_envelope/(2*gram_floor)
    best=min(local,odd)+min(even,even_local)
    anchor=endpoint(near,-1)
    return dict(chains=len(near),frames=frames,directed_endpoints=tails,unrestricted_even_upper=float(even),
                placed_even_upper=float(even_local),nonzero_even_orbit_pairs=len(even_pairs),
                unrestricted_odd_upper=float(odd),unrestricted_odd_zero_upper=float(zero),
                orbit_pairs=len(pair_counts),gram_floor=float(gram_floor),placed_odd_upper=float(local),
                combined_upper=float(best),anchor_lower=float(anchor),
                fraction_upper=float(best/anchor) if anchor>0 else None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--held",type=Path,help="folder with the three separately replayed odd training/validation archives")
    args=p.parse_args()
    path=Path(__file__).with_name("shear_cancel_odd_midpoint.json")
    report=ceiling(path,.025 if args.held else .05)
    if args.held:
        from .shear_displaced_scores import analyze
        result=analyze(args.held)["full_odd_and_even"]
        report["held_ruler_lower"]=result["one_sided_working_lower"]
        report["total_working_failure"]=.05
    print(json.dumps(report,indent=2))
