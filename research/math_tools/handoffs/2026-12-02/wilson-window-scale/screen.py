"""Retrospective linear bounds on genuine compact thermal windows, preserving chain covariance."""

import argparse
import hashlib
import json
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from windows import BOX_RADIUS, DEFAULT_A, DEFAULT_C, F, parameters, window


DATA=Path(__file__).resolve().parents[3]/"frontier_2026"
OUTER=[F(1,k) for k in (2048,1024,512,256,128,64,32)]
INNER=[F(1,k) for k in (12,10,8,7,6,5,4)]
LAGS=(1,2,3)
ARCHIVES = {
    "fifth-chains.npz": "3bdb0db5f1653ccb9419f9735e71de5d0ba7704734c28a6da05566d5a7dcb850",
    "fifth-window.npz": "fa0ba67038e5e81b7aacb824a67ab77dfde3b5afd6bac79251830524b8383abd",
    "midpoint-purity-ladders.zip": "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697",
}


def get_groups(directory):
    for name, expected in ARCHIVES.items():
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen Wilson archive differs: {name}")
    with np.load(directory/"fifth-chains.npz",allow_pickle=False) as ar:
        data={g:ar[g].mean(axis=1) for g in ("confirm","target","circle24","circle48")}
    with np.load(directory/"fifth-window.npz",allow_pickle=False) as ar:
        data["window"]=ar["window"].mean(axis=1)
    return data


def sufficient_statistics(means,k):
    w=means[:,6:12]
    def W(t):
        return w[:,min(t,12-t)-1]
    c0=w[:,0]-2*w[:,1]+w[:,2]
    if means.shape[1]==12:
        def C(v):
            return W(v+1)-2*W(v+2)+W(v+3)
        return c0,C(k),C(2*k)
    direct=dict(zip((1,2,3,5,9),means[:,17:22].T,strict=True))
    if 2*k in direct:
        end=direct[2*k]
    else:
        # On a paired circle each exponential is convex, including the returning arc.
        left=max(t for t in direct if t<2*k)
        right=min(t for t in direct if t>2*k)
        frac=(2*k-left)/(right-left)
        end=(1-frac)*direct[left]+frac*direct[right]
    return c0,direct[k],end


def bounds(data,a,c,critical):
    c0,ck,c2k=data
    _,d,A,B=parameters(a,c)
    upper=float(A)*c2k-float(B)*ck+float(B*a)*c0
    lower=-float(d)*ck
    se=lambda v:float(v.std(ddof=1)/np.sqrt(len(v)))
    mean_up,mean_low=float(upper.mean()),float(lower.mean())
    err_up,err_low=se(upper),se(lower)
    return {"chains":len(upper),"upper":mean_up,"upper_se":err_up,"lower":mean_low,"lower_se":err_low,
            "working_upper":mean_up+critical*err_up,"working_lower":mean_low-critical*err_low,
            "C0":float(c0.mean()),"upper_over_C0_point":mean_up/float(c0.mean())}


def run(directory, full):
    groups=get_groups(directory)
    # 1,470 window endpoints plus four primary vacuum endpoints and seven for the envelope.
    comparisons=2*len(OUTER)*len(INNER)*len(LAGS)*len(groups)+11
    critical={g:float(student.ppf(1-.035/comparisons,len(data)-1)) for g,data in groups.items()}
    inputs={(g,k):sufficient_statistics(means,k) for g,means in groups.items() for k in LAGS}
    def up(v,g):
        return float(v.mean()+critical[g]*v.std(ddof=1)/np.sqrt(len(v)))
    def outward(x):
        return F(ceil(10**12*x),10**12)
    higher0=outward(up(inputs["circle48",1][0],"circle48"))
    short_upper={k:outward(up(inputs["circle24",k][1],"circle24")) for k in LAGS}
    u8=F(583473,10**6)
    u24=1-(1-u8)**3/(3*u8-1)**2
    alpha=F(2,25)
    assert u24>F(871671879,10**9) and (1-2*alpha*u24)**2 < 2*u24-1
    zero48=inputs["circle48",1][0]
    lo_zero48=F(floor(-10**12*up(-zero48,"circle48")),10**12)
    hi_zero24=outward(up(inputs["circle24",1][0],"circle24"))
    vacuum_norm_lo=lo_zero48-alpha*hi_zero24
    assert vacuum_norm_lo>0
    delays=(1,2,3,5,9)
    moments={k:outward(up(col,"circle48"))/vacuum_norm_lo
             for k,col in zip(delays,groups["circle48"][:,17:22].T,strict=True)}
    moments[0]=F(1)
    envelope={}
    for k in (1,2,3,7,9,10,20,30,40,44,45):
        best_lag,coef=min(((ell,cap/BOX_RADIUS**ell) for ell,cap in moments.items() if ell<=k),
                         key=lambda item:item[1])
        edge=coef*window(DEFAULT_A,BOX_RADIUS**k)
        envelope[k]={"lag_used":best_lag,"upper":str(edge),"upper_approx":float(edge)}
    rows=[]
    for a in OUTER:
        for c in INNER:
            gamma,d,_,B=parameters(a,c)
            for k in LAGS:
                estimates={g:bounds(inputs[g,k],a,c,critical[g]) for g in groups}
                score=min(-v["upper"]/v["upper_se"] for v in estimates.values())
                numerator=outward(estimates["circle48"]["working_upper"])+B*alpha*short_upper[k]
                root=(c*(1-a)-d*a*(1-c))/((1-a)-d*(1-c))
                normalized=numerator/higher0 if numerator<0 else None
                band=-normalized/(B*(c-a)) if normalized is not None else F(0)
                rows.append({"a":str(a),"c":str(c),"lag":k,"gamma":str(gamma),"d":str(d),
                             "min_negative_se":score,
                             "working_negative_groups":[g for g,v in estimates.items() if v["working_upper"]<0],
                             "vacuum":{"numerator_upper":str(numerator),"numerator_approx":float(numerator),
                                       "normalized_upper":None if normalized is None else float(normalized),
                                       "band_right_in_x_power_k":str(root),
                                       "band_mass_lower":str(band),"band_mass_approx":float(band)},
                             "estimates":estimates})
    default=[r for r in rows if r["a"]==str(DEFAULT_A) and r["c"]==str(DEFAULT_C)]
    best=[max((r for r in rows if r["lag"]==k),key=lambda r:r["min_negative_se"]) for k in LAGS]
    result={"threshold_pairs":len(OUTER)*len(INNER),"one_sided_comparisons":comparisons,
            "whole_chain_t_critical":critical,
            "working_budgets":{"shear_family":.035,"existing_purity":.015},
            "C48_0_upper":str(higher0),"C24_lag_upper":{k:str(v) for k,v in short_upper.items()},
            "long_ground_probability_times_vacuum_C0_lower":str(vacuum_norm_lo),
            "vacuum_moment_upper":{k:str(v) for k,v in moments.items()},
            "default_outer_window_envelope":envelope,
            "all_five_working_negative":{k:sum(len(r["working_negative_groups"])==len(groups) for r in rows if r["lag"]==k) for k in LAGS},
            "vacuum_working_negative":{k:sum(r["vacuum"]["band_mass_approx"]>0 for r in rows if r["lag"]==k) for k in LAGS},
            "default":default,"best_by_lag":best}
    if full:
        result["candidates"]=rows
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--full",action="store_true")
    args=p.parse_args()
    print(json.dumps(run(args.data,args.full),indent=2,allow_nan=False))
