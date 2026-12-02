"""Combine an ordinary short-period purity and the same Wilson shear midpoint."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil, floor, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import DATA, collect, generate
from .midpoint_purity_haar import CUT, ETA
from .midpoint_purity_transfer import cooling, sqrt_bounds


OBS=DATA/"midpoint-source.npz"
DESIGN=DATA/"midpoint-source-design.json"
GRID=10**12


def exact(q):
    return str(q)


def source(archive):
    design=json.loads(DESIGN.read_text())
    with np.load(archive,allow_pickle=False) as arrays:
        data=arrays["midpoint"]
        assert data.shape==(design["chains"],design["frames_per_chain"],12) and np.isfinite(data).all()
        means=data.mean(axis=1)
    w1,w6=means[:,0],means[:,11]
    v=w6-float(ETA)*w1
    def endpoint(series,alpha):
        return float(series.mean()+student.ppf(1-alpha,len(series)-1)*series.std(ddof=1)/sqrt(len(series)))
    return {"sha256":sha256(archive.read_bytes()).hexdigest(),"chains":len(means),
            "contrast_mean":float(v.mean()),"contrast_upper_98":endpoint(v,.02),
            "W6_upper_9975":endpoint(w6,.0025),"W6_mean":float(w6.mean()),
            "midpoint_ratio_estimate":float(w6.mean()/w1.mean()),
            "cold_hot_contrast":[float(v[::2].mean()),float(v[1::2].mean())]}


def power_root_upper(value,power):
    lo,hi=0,GRID
    while hi-lo>1:
        mid=(lo+hi)//2
        if F(mid,GRID)**power<value:
            lo=mid
        else:
            hi=mid
    return F(hi,GRID)


def overlap_lower(a,s):
    if s==1:
        return a
    lo,hi=F(0),a
    for _ in range(64):
        mid=(lo+hi)/2
        if mid<=4*(a-mid)**s:
            lo=mid
        else:
            hi=mid
    return lo


def fixed_source_control(s):
    a,b=F(1,10),F(1,5)
    # Two cubic E copies. Keep B and its vacuum vector fixed, rotate the copies of T.
    target=a**s/(a**s+b**s)
    f=lambda x:x*(1-x)**2
    eps=target*f(a)/((1-target)*f(b)+target*f(a))
    w0,w1=(1-eps)*f(a),eps*f(b)
    assert w1/(w0+w1)==target
    c=lambda n:(w0*a**n+w1*b**n)/(w0+w1)
    eta=c(s)**2/c(2*s)
    assert eta==4*(a*b)**s/(a**s+b**s)**2
    assert b<CUT and 2*b**5/(1+b**10)<ETA and c(1)>=a
    z=lambda n:1+2*a**n+2*b**n
    assert z(48)/z(24)**2>F(999999,1000000)
    return {"s":s,"eta":exact(eta),"common_purity_24":exact(z(48)/z(24)**2)}


def combine(midpoint):
    seam=json.loads((DATA/"midpoint-purity-seam.json").read_text(),parse_float=F)
    short=seam["rounded_lower_6dp"]
    assert F(1,2)<short<=seam["one_sided_985_lower"]
    # Exact cubic form of P(r^3) in terms of P(r).
    u=1-(1-short)**3/(3*short-1)**2
    assert cooling(short,3)<=u and u>F(13,18)
    root=sqrt_bounds(2*short-1)[0]
    r=(1-root)/(1+root)
    zn12=1+r*sqrt_bounds(r)[1]
    tau=power_root_upper(r,8)
    delta=sqrt_bounds(2*u-1)[0]
    alpha=(1-delta)/(2*u)
    fifth=json.loads((DATA/"fifth-statistics.json").read_text(),parse_float=F)["results"]
    rows={n:fifth[f"circle{n}"]["C"] for n in (24,48)}
    lower=lambda n,v:F(floor(rows[n][str(v)]["interval"][0]*GRID),GRID)
    upper=lambda n,v:F(ceil(rows[n][str(v)]["interval"][1]*GRID),GRID)
    vacuum={v:lower(48,v)-alpha*upper(24,v) for v in (1,2)}
    anchor=vacuum[2]/upper(48,1)
    assert all(v>0 for v in vacuum.values()) and 0<anchor<tau<1
    middle=F(ceil(F(str(midpoint["W6_upper_9975"]))*GRID),GRID)
    def fast_share(cut):
        result={}
        for v in (1,2):
            lost=zn12*middle*(1-cut)**2*cut**(v-5)/2
            result[str(v)]=exact(max(F(0),1-lost/vacuum[v]))
        return result
    floors={str(s):exact(overlap_lower(anchor/tau,s)) for s in (1,2,4)}
    return {"u8_working_lower":exact(short),"u24_working_lower":exact(u),
            "short_excited_odds_upper":exact(r),"Z12_vacuum_normalized_upper":exact(zn12),
            "transfer_excited_upper":exact(tau),"thermal_excited_coefficient_upper":exact(alpha),
            "vacuum_anchor_lower":exact(anchor),"absolute_C_vacuum_lowers":{str(k):exact(v) for k,v in vacuum.items()},
            "vacuum_fast_share_lower":fast_share(CUT),
            "secondary_fast_share_lower_cut_2_over_3":fast_share(F(2,3)),
            "same_source_overlap_lower":floors,
            "directed_old_endpoints":5,"combined_working_failure_budget":".05",
            "midpoint":midpoint,"positive_spectra_control":[fixed_source_control(s) for s in (2,8,32,128)]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-to",type=Path,help="regenerate the 24-chain midpoint sample")
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    path=OBS
    if args.replay_to:
        directory=args.replay_to
        if directory.exists():
            raise FileExistsError(directory)
        groups={"midpoint":("mid",json.loads(DESIGN.read_text()))}
        generate(directory,args.workers,groups)
        path=directory/OBS.name
        collect(directory,path,groups)
    print(json.dumps(combine(source(path)),indent=2))
