"""Conditional bridge autocorrelations and paired mean-force denominator reductions."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_bridge_relax_data"
DESIGN="6d83c24f8fadaf56fe957252836ab00e79eef89636acef4edede0340075bc863"
BATCH={"a":(1214701582000,2048),"b":(1342652471000,4096)}
MASK=(0,0x8598a82df834c713,0x44a25091be03d937,0xca4611df85f730aa)
COUNT,STRIDE,BLOCK,CHAINS=32768,32,8,4
COLS="F0 F0sq F2 F2sq F0F2 G1 F4 F4sq F0F4 G2 F8 F8sq F0F8 G4 F16 F16sq F0F16 G8".split()
I=np.eye(len(COLS))


def parameters(batch,c,i):
    base,warm=BATCH[batch]
    return dict(seam=c,warm=warm,count=COUNT,stride=STRIDE,block=BLOCK,
                seed=base+20000018*c+104729*i)


def filename(batch,c,i):return DATA/batch/f"seam{c}-chain{i}.csv.gz"


def read(batch,c,i):
    with gzip.open(filename(batch,c,i),"rt") as f:
        hdr=f.readline().split()[1:];meta=dict(zip(hdr[::2],hdr[1::2]))
        if f.readline().split()[2:]!=COLS:raise ValueError("unknown fields")
        raw=np.loadtxt(f,ndmin=2)
    wanted={**parameters(batch,c,i),"L":6,"N":6,"k":2,"beta":2.510363,"hot":i%2}
    if any(float(meta[k])!=v for k,v in wanted.items()) or not np.isfinite(raw).all():raise ValueError("wrong ensemble")
    if raw.shape!=(COUNT//(BLOCK*STRIDE),len(COLS)+1):raise ValueError("incomplete archive")
    np.testing.assert_array_equal(raw[:,0],STRIDE*BLOCK*np.arange(1,len(raw)+1))
    r=raw[:,1:]
    for j in (2,6,10,14):
        tol=1e-13
        assert np.min(r[:,j+3])>=0 and np.all(r[:,j+2]**2<=r[:,1]*r[:,j+1]+tol)
        np.testing.assert_allclose(r[:,j+3],(r[:,1]+r[:,j+1])/2-r[:,j+2],atol=1e-13,rtol=1e-12)
    return dict(meta=meta,batch=batch,m=r[:,None,:])


def read_orbit(batch,c,i):
    orig=read(batch,c,i)
    path=DATA/"orbit"/batch/filename(batch,c,i).name
    with gzip.open(path,"rt") as f:
        header=f.readline().split()[1:];meta=dict(zip(header[::2],header[1::2]))
        names=f.readline().split();r=np.loadtxt(f,ndmin=2)
    if (orig["meta"]!=meta or names!=["#","sweep","previously_sampled_F0sq","orbit_F0sq"]
            or r.shape!=(len(orig["m"]),3)):raise ValueError("orbit stream mismatch")
    np.testing.assert_array_equal(r[:,0],STRIDE*BLOCK*np.arange(1,len(r)+1))
    np.testing.assert_allclose(r[:,1],orig["m"][:,0,1],rtol=0,atol=1e-13)
    if not np.isfinite(r).all():raise ValueError("nonfinite orbit readout")
    return dict(orig,m=np.concatenate((orig["m"],r[:,None,2:3]),axis=2),
                maximum_replay_error=float(np.max(abs(r[:,1]-orig["m"][:,0,1]))))


def run(binary,workers,orbit=False):
    if not 1<=workers<=4:raise ValueError("one to four workers")
    def job(args):
        batch,c,i=args;path=filename(*args);check=read
        if orbit:path=DATA/"orbit"/batch/path.name;check=read_orbit
        path.parent.mkdir(parents=True,exist_ok=True)
        if path.exists():check(*args);return
        start=monotonic();cmd=[binary,*map(str,parameters(*args).values())]
        if orbit:cmd.append("--orbit")
        out=subprocess.run(cmd,check=True,capture_output=True)
        with NamedTemporaryFile(dir=path.parent,delete=False) as f:
            tmp=Path(f.name);f.write(gzip.compress(out.stdout,mtime=0))
        tmp.replace(path);check(*args);print(batch,c,i,round(monotonic()-start,2),"s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job,[(b,c,i) for i in range(CHAINS) for b in BATCH for c in range(3)]))


def analyze():
    cal=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    cs=[[read(b,c,i) for b in BATCH for i in range(CHAINS)] for c in range(3)]
    est=Estimator(6,cs,cal)
    full=rows(est)
    reference=json.loads((ROOT/"mixed_band_smooth_data/summary.json").read_text())["full"]["raw"]["1"]["D"]
    def reference_minus(coeff):
        x=est.linear(0,coeff)
        means=np.asarray(reference["by_class"])-x["by_class"]
        mc=math.hypot(reference["mc_se"],x["mc_se"])
        calibration=float(np.linalg.norm((means@est.dw)*est.log_se))
        return dict(value=reference["value"]-x["value"],se=math.hypot(mc,calibration),
                    mc_se=mc,ratio_se=calibration)
    full["archived_raw_D"]=reference
    full["archived_minus_current_raw_D"]=reference_minus(I[1])
    for m,j in zip((1,2,4,8),(5,9,13,17)):
        full["lags"][str(m)]["archived_raw_minus_gain"]=reference_minus(I[j])
    def choose(fn):return [[z for z in group if fn(z)] for group in cs]
    def split_groups(left,right,paired=None):
        a,b=Estimator(6,left,cal),Estimator(6,right,cal)
        summary={}
        for label,v in contrasts().items():
            diff=paired.linear(0,v) if paired else b.linear(0,v,other=a)
            summary[label]=dict(first=a.linear(0,v),second=b.linear(0,v),difference=diff)
        return summary
    l=choose(lambda z:z["batch"]=="a");r=choose(lambda z:z["batch"]=="b")
    cold=choose(lambda z:int(z["meta"]["hot"])==0);hot=choose(lambda z:int(z["meta"]["hot"])==1)
    halves=[[[dict(z,m=np.array_split(z["m"],2)[k]) for z in group] for group in cs] for k in (0,1)]
    paired=[[dict(z,m=np.array_split(z["m"],2)[1]-np.array_split(z["m"],2)[0]) for z in group] for group in cs]
    outer=[int(z["meta"]["seed"]) for group in cs for z in group];seeds={v^mask for v in outer for mask in MASK}
    old={int(z["seed"]) for p in cal["paths"] for z in p["per_chain"]}
    for key in ("mixed_band_current_data","mixed_band_checkerboard_data","mixed_magnetic_current_data","mixed_band_smooth_data"):
        j=json.loads((ROOT/key/"summary.json").read_text());old.update(j["seeds"])
    if len(seeds)!=4*24 or not seeds.isdisjoint(old):raise ValueError("overlapping samples or random streams")
    return dict(design=DESIGN,L=6,N=6,k=2,beta=2.510363,weights=est.w.tolist(),df=est.df,
                samples=len(outer)*COUNT//STRIDE,blocks=len(outer)*COUNT//(BLOCK*STRIDE),
                inner_sweeps=16*len(outer)*COUNT//STRIDE,outer_seeds=outer,rng_masks=MASK,columns=COLS,full=full,
                batches=split_groups(l,r),starts=split_groups(cold,hot),
                second_minus_first=split_groups(*halves,Estimator(6,paired,cal)),
                chain_means=[dict(seed=z["meta"]["seed"],seam=c,values=z["m"].mean(axis=0)[0].tolist())
                             for c,group in enumerate(cs) for z in group])


def contrasts():
    return dict(raw=I[1],D8=I[1]-I[17],cross8=I[16],gain1=I[5],gain8=I[17],
                gain8_minus4=I[17]-I[13],endpoint=I[15]-I[1])


def orbit_summary():
    cal=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    cs=[[read_orbit(b,c,i) for b in BATCH for i in range(CHAINS)] for c in range(3)]
    est=Estimator(6,cs,cal);unit=np.eye(len(COLS)+1)
    sampled,full=unit[1],unit[-1]
    def stats(e):
        return dict(orbit_raw=e.linear(0,full),sampled_raw=e.linear(0,sampled),
                    sampled_minus_orbit=e.linear(0,sampled-full))
    def subset(test):return Estimator(6,[[z for z in g if test(z)] for g in cs],cal)
    def differences(a,b,paired=None):
        def calc(v):return paired.linear(0,v) if paired else b.linear(0,v,other=a)
        return dict(first=stats(a),second=stats(b),orbit_difference=calc(full),
                    sampled_minus_orbit_difference=calc(sampled-full))
    summary=stats(est);summary["df"]=est.df
    summary["maximum_replay_error"]=max(z["maximum_replay_error"] for group in cs for z in group)
    summary["lags"]={};d0=summary["orbit_raw"]["value"]
    for m,j in zip((1,2,4,8),(5,9,13,17)):
        g=est.linear(0,unit[j])["value"];frac=g/d0
        summary["lags"][str(m)]=dict(orbit_minus_gain=est.linear(0,full-unit[j]),
            fraction=frac,fraction_se=est.linear(0,(unit[j]-frac*full)/d0)["se"])
    summary["batches"]=differences(subset(lambda z:z["batch"]=="a"),subset(lambda z:z["batch"]=="b"))
    summary["hot_minus_cold"]=differences(subset(lambda z:int(z["meta"]["hot"])==0),subset(lambda z:int(z["meta"]["hot"])==1))
    h=[[[dict(z,m=np.array_split(z["m"],2)[k]) for z in g] for g in cs] for k in (0,1)]
    paired=[[dict(z,m=np.array_split(z["m"],2)[1]-np.array_split(z["m"],2)[0]) for z in g] for g in cs]
    summary["second_minus_first"]=differences(Estimator(6,h[0],cal),Estimator(6,h[1],cal),Estimator(6,paired,cal))
    ref=json.loads((ROOT/"mixed_band_smooth_data/summary.json").read_text())["full"]["raw"]["1"]["D"]
    cur=summary["orbit_raw"];means=np.array(cur["by_class"])-ref["by_class"]
    mc=math.hypot(cur["mc_se"],ref["mc_se"])
    ratio=float(np.linalg.norm((means@est.dw)*est.log_se))
    summary["orbit_minus_archived_raw"]=dict(value=cur["value"]-ref["value"],se=math.hypot(mc,ratio),mc_se=mc,ratio_se=ratio)
    return summary


def rows(est):
    def get(a):return est.linear(0,a)
    result={"D0":get(I[1]),"F0":get(I[0]),"lags":{}}
    last=np.zeros(len(I));gain_list=[]
    for m,j in zip((1,2,4,8),(2,6,10,14)):
        gain=I[j+3];gain_list.append(gain)
        d0=result["D0"]["value"];g=get(gain)["value"];percent=g/d0
        xy=I[j+2];d=I[1]-gain
        entry={name:get(a) for name,a in dict(F_end=I[j],F_end2=I[j+1],direct=xy,paired=d,
                      gain=gain,increment=gain-last,endpoint_drift=I[j+1]-I[1],closure=xy-d).items()}
        entry.update(fraction=percent,fraction_se=get((gain-percent*I[1])/d0)["se"])
        entry["paired95"]=[entry["paired"]["value"]+sign*student.ppf(.975,est.df)*entry["paired"]["se"] for sign in (-1,1)]
        result["lags"][str(m)]=entry;last=gain
    # The paired increment rows above use the whole same-origin covariance.
    # Here the four-lag matrices additionally expose the correlation structure.
    mats=[]
    for c in range(3):
        w=np.stack(gain_list)
        mats.append([ (w@a[0]@w.T).tolist() for a in est.cov[c]])
    result["gain_class_covariance_by_blocking"]=mats
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("command",choices=["run","analyze","replay","orbit-summary"])
    parser.add_argument("--binary");parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if args.command in ("run","replay"):
        orbit=args.command=="replay"
        run(args.binary or ("/tmp/ym-band-bridge-relax-orbit" if orbit else "/tmp/ym-band-bridge-relax"),args.workers,orbit)
    elif args.command=="orbit-summary":
        summary=orbit_summary();(DATA/"orbit/summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        print(summary["orbit_raw"]["value"],summary["sampled_minus_orbit"]["value"])
    else:
        summary=analyze();(DATA/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        for m,x in summary["full"]["lags"].items():print(m,x["direct"]["value"],x["paired"]["value"],x["paired"]["se"],x["fraction"])
