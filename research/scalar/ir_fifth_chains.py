"""Recompute the rectangular Wilson shear experiments from per-frame observations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from .ir_two_link_window import RAW, moment_twins
from .ir_fifth_fold import report as folded_bounds

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"math_tools"/"frontier_2026"
ARCHIVE=DATA/"fifth-chains.npz"


def samples():
    confirmation=json.loads((DATA/"fifth-confirmation-design.json").read_text())
    target=json.loads((DATA/"fifth-target-design.json").read_text())
    circles=json.loads((DATA/"fifth-dyadic-design.json").read_text())
    pilot=dict(confirmation,chains=12,frames_per_chain=144,warmup_sweeps=600,outer_stride=10,
               slab_sweeps=64,seed_base=confirmation["pilot_seed_base"])
    groups={"pilot":("chain",pilot),"confirm":("confirm",confirmation),"target":("target",target)}
    for period in circles["periods"]:
        run=dict(circles,time_period=period,chains=circles["chains_per_period"],
                 seed_base=circles["seed_bases"][str(period)])
        groups[f"circle{period}"]=(f"circle{period}_",run)
    return groups


def generate(directory,workers,groups=None):
    directory.mkdir(parents=True,exist_ok=True)
    for prefix,run in (samples() if groups is None else groups).values():
        period=run["time_period"]
        binary=directory/f"fifth{period}"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",f"-DIR_FIFTH_PERIOD={period}",
                        ROOT/"scalar"/"ir_fifth_box.cpp","-o",binary],check=True)
        def chain(i):
            filename=directory/f"{prefix}{i:02d}.csv"
            args=[str(run[k]) for k in ("frames_per_chain","warmup_sweeps","slab_sweeps","outer_stride","seed_base")]
            if period>12:
                args.append("dyadic")
            with filename.open("w") as f:
                subprocess.run([binary,str(i),*args],stdout=f,check=True)
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(chain,range(run["chains"])))


def collect(directory,destination,groups=None):
    stored={}
    for name,(prefix,run) in (samples() if groups is None else groups).items():
        columns=12 if run["time_period"]==12 else 22
        series=[]
        for i in range(run["chains"]):
            data=np.loadtxt(directory/f"{prefix}{i:02d}.csv",delimiter=",")
            assert data.shape==(run["frames_per_chain"],columns+2) and np.isfinite(data).all()
            assert np.all(data[:,0]==i) and np.array_equal(data[:,1],np.arange(len(data)))
            series.append(data[:,2:])
        stored[name]=np.stack(series)
    np.savez_compressed(destination,**stored)


def interval(series,comparisons=1):
    count=len(series)
    center=float(np.mean(series))
    se=float(np.std(series,ddof=1)/np.sqrt(count))
    half=student.ppf(1-.05/(2*comparisons),count-1)*se
    return {"mean":center,"standard_error":se,"interval":[center-half,center+half]}


def assess_12(data,group):
    means=data.mean(axis=1)
    raw,slab=means[:,:6],means[:,6:]
    # W1 is the all-origin raw quantity fixed in the confirmation design.
    w1=raw[:,0]
    models=moment_twins()["thermal_measures"]
    ratios=[float(F(q["W_over_W1"][4])) for q in models]
    signed=np.sum(slab[:,1:]*np.array(RAW,dtype=float),axis=1)/12
    contrasts={"W5-W1/96":slab[:,4]-w1/96,
               "W5-r_minus*W1":slab[:,4]-ratios[0]*w1,"W5-r_plus*W1":slab[:,4]-ratios[1]*w1,
               "W2-W1/40":slab[:,1]-w1/40,"W3-W1/72":slab[:,2]-w1/72,
               "W1-1/16":w1-1/16,"L":signed}
    names=["L"] if group=="target" else list(contrasts)
    return {"chains":len(means),"frames_per_chain":data.shape[1],
            "family":{k:interval(contrasts[k],len(names)) for k in names},
            "ratio_of_means_W5_over_W1":float(slab[:,4].mean()/w1.mean()),
            "raw_means":[float(v) for v in raw.mean(axis=0)],"slab_means":[float(v) for v in slab.mean(axis=0)],
            "cold_hot_L":[float(signed[::2].mean()),float(signed[1::2].mean())],
            "raw_minus_slab_nominal":[interval(raw[:,k]-slab[:,k]) for k in range(6)]}


def assess_circle(data):
    means=data.mean(axis=1)
    times=(1,2,3,5,9)
    rows={str(v):interval(means[:,17+i],10) for i,v in enumerate(times)}
    ratios={}
    inherited={}
    lower_mid=F(0)
    upper_start=F(rows["1"]["interval"][1])
    for s in (1,2,4):
        mid=rows[str(1+s)]["interval"][0]
        start=rows["1"]["interval"][1]
        end=rows[str(1+2*s)]["interval"][1]
        ratios[str(s)]=mid**2/(start*end) if min(mid,start,end)>0 else None
        lower_mid=max(lower_mid,F(mid))
        if lower_mid>0 and min(upper_start,F(end))>0:
            next_lower=lower_mid**2/upper_start
            inherited[str(s)]=float(next_lower/F(end))
            lower_mid=next_lower
        else:
            inherited[str(s)]=None
            lower_mid=F(0)
    return {"chains":len(means),"frames_per_chain":data.shape[1],"C":rows,
            "thermal_overlap_joint_lower":ratios,
            "thermal_overlap_lower_with_log_convexity":inherited,
            "raw_minus_slab_nominal":{str(v):interval(means[:,12+i]-means[:,17+i]) for i,v in enumerate(times)}}


def holdout_calibration():
    here=ROOT/"scalar"/"ward_overlap_attack"
    outer=json.loads((here/"twin_slab_holdout.json").read_text())
    temporal=json.loads((here/"twin_time_layer.json").read_text())
    assert [row["chain"] for row in outer["chains"]]==[row["chain"] for row in temporal["chains"]]==list(range(12))
    w1=np.array([(r["even"][0]+r["odd"][0])/2 for r in temporal["chains"]])
    w5=np.array([r["raw_4sweeps_16sweeps"]["5"][2] for r in outer["chains"]])
    lo=interval(w1,3)["interval"][0]
    up=interval(w5,3)["interval"][1]
    assert lo>0 and 0<up/lo<float(F(folded_bounds()["calibrated_rational_lower"]))
    return {"period":12,"spatial_length":12,"chain_count":len(w1),"W1_joint_lower":lo,"W5_joint_upper":up,
            "ratio_working_upper":up/lo,"posthoc_comparison_with_folded_floor":True}


def report(path):
    out={}
    with np.load(path,allow_pickle=False) as groups:
        for name,(_,run) in samples().items():
            data=groups[name]
            columns=12 if run["time_period"]==12 else 22
            assert data.shape==(run["chains"],run["frames_per_chain"],columns) and np.isfinite(data).all()
            out[name]=assess_12(data,name) if columns==12 else assess_circle(data)
    return {"data_sha256":sha256(path.read_bytes()).hexdigest(),"results":out,
            "main_12_cubed_holdout":holdout_calibration()}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,help="observations to read, or archive destination during a replay")
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--pack-from",type=Path,help="pack the simulated CSVs at this location")
    action.add_argument("--replay-to",type=Path,help="compile the C++ observer and regenerate all chains in this directory")
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    archive=args.archive or ARCHIVE
    if args.replay_to:
        archive=args.archive or args.replay_to/"fifth-chains.npz"
        generate(args.replay_to,args.workers)
        collect(args.replay_to,archive)
    elif args.pack_from:
        archive=args.archive or args.pack_from/"fifth-chains.npz"
        collect(args.pack_from,archive)
    print(json.dumps(report(archive),indent=2))
