"""Preregistered, physical-scale 3D APE test on three positive SU(2) Wilson ensembles."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student
if __package__:
    from .mixed_slice_measure import Estimator
else:
    from mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_slice_smearing_data"
PREREG="4ed2dba0b65853060250543578825192e37d6e57505370e84c483382ab48b4cb"
BASE={"pilot3":12697338440,"pilot6":13804185262,"a3":15831461242,"b3":16871348028,
      "a6":17982450680,"b6":19203175666}
NAMES=("m","G","v","M")
COEFFICIENTS=np.eye(8)


def settings(batch):
    length=int(batch[-1])
    pilot=batch.startswith("pilot")
    return dict(L=length,N=length,beta={3:2.299188,6:2.510363}[length],shift=length//3,
                warm=2048 if pilot else 4096 if batch.startswith("a") else 8192,
                count=16384 if pilot else 65536 if length==3 else 131072,
                stride=4,block=8 if pilot else 16)


def seed_for(batch,class_id,index):
    return BASE[batch]+20000018*class_id+104729*index


def coefficients_file(length):
    return DATA/f"frozen{length}.json"


def read_archive(path,batch,class_id,index):
    with gzip.open(path,"rt") as stream:
        parts=stream.readline().split()[1:]
        meta=dict(zip(parts[::2],parts[1::2]))
        raw=np.loadtxt(stream,ndmin=2)
    target=settings(batch)
    expected={**target,"seed":seed_for(batch,class_id,index),"class":class_id,"alpha":.4,
              "steps":1 if target["L"]==3 else 4,"b":target["shift"],"side":target["shift"],
              "hot":index%2}
    if any(float(meta[k])!=v for k,v in expected.items()):
        raise ValueError(f"unexpected registered parameter in {path}")
    width=target["stride"]*target["block"]
    if (raw.shape!=(target["count"]//width,10) or not np.array_equal(raw[:,0],np.arange(1,len(raw)+1)*width)
            or not np.isfinite(raw).all() or (raw[:,[3,5,7,9]]<0).any()):
        raise ValueError(f"incomplete or invalid archive {path}")
    if class_id!=1 and np.any(raw[:,[4,8]]):raise ValueError(f"nonzero non-axial numerator in {path}")
    if np.any(np.abs(raw[:,1])>1+1e-12):raise ValueError(f"invalid raw plaquette in {path}")
    for offset in (2,6):
        m,g,v,m2=raw[:,offset:offset+4].T
        if np.any(m*m>g+1e-12) or np.any(v*v>4*m2+1e-12) or np.any(m2>4*g+1e-12):
            raise ValueError(f"Cauchy inequality failed within a covariance block in {path}")
    return dict(meta=meta,batch=batch,m=raw[:,None,2:],p=raw[:,1])


def collect(batches):
    return [[read_archive(DATA/batch/f"seam{c}-chain{i:02d}.txt.gz",batch,c,i)
             for batch in batches for i in range(6)] for c in range(3)]


def run(batch,binary,workers):
    cfg=settings(batch);length=cfg["L"]
    if not batch.startswith("pilot") and not coefficients_file(length).exists():
        raise ValueError("freeze independent pilot coefficients before the confirmatory run")
    folder=DATA/batch;folder.mkdir(parents=True,exist_ok=True)
    def worker(job):
        c,i=job;seed=seed_for(batch,c,i)
        path=folder/f"seam{c}-chain{i:02d}.txt.gz"
        if path.exists():
            read_archive(path,batch,c,i)
            return
        cmd=[binary,length,length,cfg["beta"],cfg["shift"],c,cfg["warm"],cfg["count"],cfg["stride"],cfg["block"],seed]
        start=time.monotonic()
        data=subprocess.run(list(map(str,cmd)),capture_output=True,check=True).stdout
        with tempfile.NamedTemporaryFile(dir=folder,suffix=".tmp",delete=False) as stream:
            temporary=Path(stream.name)
            stream.write(gzip.compress(data,mtime=0))
        temporary.replace(path)
        print(f"{batch}/{path.name} {time.monotonic()-start:.1f}s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(worker,[(c,i) for i in range(6) for c in range(3)]))


def freeze(length):
    raw=collect([f"pilot{length}"])
    means=np.array([[z["m"][:,0].mean(axis=0) for z in strata] for strata in raw]).mean(axis=1)
    center=np.array([.25,.5,.25])@means
    result=dict(L=length,preregistration_sha256=PREREG,class_weights=[.25,.5,.25],
                raw_by_class=means.tolist(),coefficients={})
    for name,start in (("ape",0),("raw",4)):
        m,g,v,m2=center[start:start+4]
        result["coefficients"][name]=dict(c=m/g,eta=v/m2,m=m,G=g,v=v,M=m2)
    path=coefficients_file(length)
    serialized=json.dumps(result,indent=2)+"\n"
    if path.exists() and path.read_text()!=serialized:raise ValueError("changed independent pilot")
    if not path.exists():path.write_text(serialized)
    print(path.name,result["coefficients"],flush=True)


def stratum_gain(est):
    """All possible positive class weights for the optimal one-loop projection."""
    means=est.mean[:,0]
    sx,rx=means[1,2],means[1,6]
    if min(abs(sx),abs(rx))==0:return None
    q=sx/rx
    strata=[]
    for c in range(3):
        factor=means[c,7]/means[c,3]
        gradients=np.zeros((3,8))
        gradients[1,2]=2/sx;gradients[1,6]=-2/rx
        gradients[c,7]+=1/means[c,7];gradients[c,3]-=1/means[c,3]
        variance=0.
        for j,v in enumerate(gradients):
            variance+=max(0.,np.einsum("i,kij,j->k",v,est.cov[j][:,0],v).max())
        se=math.sqrt(variance);value=q*q*factor
        strata.append(dict(second_moment_ratio=factor,ratio=value,log_se=se,
                           delta_lcb95=value*math.exp(-student.ppf(.95,est.mc_df)*se)))
    # Eight elementary moment tails; use a two-sided magnitude upper endpoint
    # for the potentially signed raw axial numerator.
    t=student.ppf(1-.05/8,est.mc_df)
    t_two=student.ppf(1-.05/16,est.mc_df)
    ses=[est.linear(0,v)["by_class_mc_se"] for v in COEFFICIENTS]
    q_lower=max(0.,abs(sx)-t_two*ses[2][1])/(abs(rx)+t_two*ses[6][1])
    m_lower=min(max(0.,means[c,7]-t*ses[7][c])/(means[c,3]+t*ses[3][c]) for c in range(3))
    return dict(axial_v_ratio=q,by_class=strata,
                all_weights_point_range=[min(z["ratio"] for z in strata),max(z["ratio"] for z in strata)],
                delta_lcb95=min(z["delta_lcb95"] for z in strata),moment_box_lcb95=q_lower*q_lower*m_lower)


def analyse(length):
    name="calibrated-t3.json" if length==3 else "refine-t6.json"
    ratio=json.loads((ROOT/"mixed_wilson_measure_data"/name).read_text())
    fit=json.loads(coefficients_file(length).read_text())
    batches=[f"a{length}",f"b{length}"]
    direct=collect(batches)
    partition_seeds={int(z["seed"]) for p in ratio["paths"] for z in p["per_chain"]}
    seeds={seed_for(batch,c,i) for batch in BASE for c in range(3) for i in range(6)}
    if len(seeds)!=len(BASE)*18 or (seeds&partition_seeds):
        raise ValueError("overlapping direct and partition trajectories")
    est=Estimator(length,direct,ratio)
    t95=student.ppf(.95,est.df);t975=student.ppf(.975,est.df)
    output=dict(L=length,shift=length//3,smear_steps=1 if length==3 else 4,ratio=name,alpha=.4,
                preregistration_sha256=PREREG,fit=fit["coefficients"],df=est.df,
                class_weights=est.w.tolist(),u=est.u,se_u=est.se_u,
                u_upper975=est.u+t975*est.se_u,features={},diagnostics={},streams={})
    vectors={}
    optimal_vectors={}
    for feature,offset in (("ape",0),("raw",4)):
        coeff=fit["coefficients"][feature]
        vector_l=2*coeff["c"]*COEFFICIENTS[offset]-coeff["c"]**2*COEFFICIENTS[offset+1]
        vector_b=coeff["eta"]*COEFFICIENTS[offset+2]-.5*coeff["eta"]**2*COEFFICIENTS[offset+3]
        vectors[feature]=vector_b
        row={k:est.linear(0,COEFFICIENTS[offset+i]) for i,k in enumerate(NAMES)}
        row["L"]=est.linear(0,vector_l);row["B"]=est.linear(0,vector_b)
        row["V_from_B_and_u"]=est.linear(0,vector_b,class_offset=[1,-1,1])
        for k in ("L","B","V_from_B_and_u"):
            val=row[k]
            val["lcb95"]=max(0.,val["value"]-t95*val["se"])
            val["lcb975"]=max(0.,val["value"]-t975*val["se"])
        lower=row["B"]["lcb975"]
        row["relative_lcb95"]=lower/(lower+output["u_upper975"])
        # A descriptive projection point and its first-order uncertainty.
        coeff_opt=row["v"]["value"]/row["M"]["value"]
        optimal=coeff_opt*COEFFICIENTS[offset+2]-.5*coeff_opt**2*COEFFICIENTS[offset+3]
        optimal_vectors[feature]=optimal
        row["B_plugin_delta"]=est.linear(0,optimal)
        output["features"][feature]=row
    vectors["paired"]=vectors["ape"]-vectors["raw"]
    output["paired"]=est.linear(0,vectors["paired"])
    output["paired_plugin_delta"]=est.linear(0,optimal_vectors["ape"]-optimal_vectors["raw"])
    output["partition_free_projection_gain"]=stratum_gain(est)
    a_value=output["features"]["ape"]["B"]["value"]
    r_value=output["features"]["raw"]["B"]["value"]
    if min(a_value,r_value)>0:
        fold=a_value/r_value
        log_se=est.linear(0,vectors["ape"]/a_value-vectors["raw"]/r_value)["se"]
        output["paired_fold"]=dict(value=fold,log_se=log_se,
                                   delta_ci95=[fold*math.exp(s*t975*log_se) for s in (-1,1)])
    for vals in (output["paired"],output["paired_plugin_delta"]):
        vals["ci95"]=[vals["value"]-t975*vals["se"],vals["value"]+t975*vals["se"]]

    def groups(key):
        samples=[[[z for z in strata if key(z)==i] for strata in direct] for i in range(2)]
        e0,e1=[Estimator(length,rows,ratio) for rows in samples]
        return {label:[e0.linear(0,v),e1.linear(0,v),e1.linear(0,v,e0)] for label,v in vectors.items()}
    output["batches"]=groups(lambda z:int(z["batch"]==batches[1]))
    output["starts"]=groups(lambda z:int(z["meta"]["hot"]))
    halfdiff=[]
    for c,strata in enumerate(direct):
        halfdiff.append([]);chain_means=[]
        for z in strata:
            h=len(z["m"])//2
            halfdiff[c].append(dict(z,m=z["m"][-h:]-z["m"][:h]))
            mean=z["m"][:,0].mean(axis=0)
            chain_means.append(dict(seed=int(z["meta"]["seed"]),batch=z["batch"],hot=int(z["meta"]["hot"]),
                                    plaquette=float(z["p"].mean()),moments=mean.tolist()))
        output["streams"][c]=chain_means
        plaq=[r["plaquette"] for r in chain_means]
        output["diagnostics"][c]=dict(plaquette=np.mean(plaq),plaquette_se=np.std(plaq,ddof=1)/math.sqrt(len(plaq)))
    he=Estimator(length,halfdiff,ratio)
    output["late_minus_early"]={label:he.linear(0,v) for label,v in vectors.items()}

    # A same-functional comparison to the older independent raw chains.
    previous=json.loads((ROOT/"mixed_slice_data"/("coarse.json" if length==3 else "fine.json")).read_text())
    old_seeds={i for diagnostic in previous["diagnostics"].values() for i in diagnostic["seeds"]}
    if seeds&old_seeds:raise ValueError("new and archival path samples overlap")
    old=previous["lags"][str(length//3)]["plaquette" if length==3 else "square2"]
    eta=old["eta_pilot"]
    current=est.linear(0,eta*COEFFICIENTS[6]-.5*eta**2*COEFFICIENTS[7])
    previous_b=old["B_heldout"]
    derivative=(np.array(current["by_class"])-previous_b["by_class"])@est.dw
    difference_se=math.hypot(current["mc_se"],previous_b["mc_se"],np.linalg.norm(derivative*est.log_se))
    output["old_raw_check"]=dict(eta=eta,previous=previous_b["value"],new=current["value"],
                                 difference=current["value"]-previous_b["value"],se=difference_se)
    (DATA/f"summary{length}.json").write_text(json.dumps(output,indent=2)+"\n")
    for key,row in output["features"].items():
        print(length,key,row["B"]["value"],row["B"]["se"],"lower975",row["B"]["lcb975"],
              "relative lower95",row["relative_lcb95"],flush=True)
    print("paired",output["paired"]["value"],output["paired"]["se"],flush=True)


def main():
    parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest="mode",required=True)
    r=sub.add_parser("run");r.add_argument("batch",choices=BASE);r.add_argument("--workers",type=int,default=6)
    r.add_argument("--binary",default="/tmp/ym-slice-ape")
    f=sub.add_parser("freeze");f.add_argument("L",type=int,choices=[3,6])
    a=sub.add_parser("analyse");a.add_argument("L",type=int,choices=[3,6])
    sub.add_parser("audit")
    args=parser.parse_args()
    if hashlib.sha256((DATA/"preregistration.md").read_bytes()).hexdigest()!=PREREG:
        raise ValueError("preregistration mismatch")
    if args.mode=="run":run(args.batch,args.binary,args.workers)
    elif args.mode=="freeze":freeze(args.L)
    elif args.mode=="audit":
        seeds=set();rows=0
        for batch in BASE:
            chains=[z for strata in collect([batch]) for z in strata]
            blocks=sum(len(z["m"]) for z in chains)
            new={int(z["meta"]["seed"]) for z in chains}
            if len(new)!=18 or new&seeds:raise ValueError("duplicate chain seed")
            seeds.update(new);rows+=blocks
            print(f"{batch}: {len(chains)} archived chains, {blocks} blocks")
        print(f"{len(seeds)} independent seeds, {rows} blocks")
    else:analyse(args.L)


if __name__=="__main__":main()
