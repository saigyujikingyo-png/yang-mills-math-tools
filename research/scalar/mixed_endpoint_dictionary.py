"""Train on A, freeze both endpoint witnesses, then evaluate them only on B."""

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
from scipy.stats import t
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_endpoint_dictionary_data"
DESIGN="eddb789b858af37b01c681ab9c258ee67d6e391c4c5db2812ab81bbb9708a559"
COUNTS={3:65536,6:49152,5:98304}
BATCH={"a":(1627105234000,4096),"b":(1841327146000,8192)}
TRI=np.triu_indices(4)
NAMES=["fundamental","adjoint","clover_energy","axial_product"]
COLS=["m"+str(i) for i in range(4)]+["M"+str(i)+str(j) for i,j in zip(*TRI)]
CHAINS,STRIDE,BLOCK=6,8,16


def parameters(batch,l,c,i):
    base,warm=BATCH[batch]
    return (l,c,warm,COUNTS[l],STRIDE,BLOCK,base+1000000007*l+20001072*c+104729*i+l%2)


def path(batch,l,c,i):
    return DATA/batch/f"L{l}-seam{c}-chain{i}.csv.gz"


def read(batch,l,c,i):
    with gzip.open(path(batch,l,c,i),"rt") as f:
        head=f.readline().split()[1:];meta=dict(zip(head[::2],head[1::2]))
        if f.readline().split()[2:]!=COLS:raise ValueError("unknown observable")
        raw=np.loadtxt(f,ndmin=2)
    args=parameters(batch,l,c,i)
    expected=dict(zip(("L","seam","warm","count","stride","block","seed"),args))
    expected.update(N=l,beta=2.510363 if l==6 else 2.299188,side=2 if l==6 else 1,
                    shift=2 if l==6 else 1,b=1 if l==3 else 2,alpha=.4,steps=4 if l==6 else 1,hot=i%2)
    if raw.shape!=(COUNTS[l]//(STRIDE*BLOCK),15) or any(float(meta[k])!=v for k,v in expected.items()):
        raise ValueError("incomplete or incompatible chain")
    if not np.isfinite(raw).all():raise ValueError("nonfinite moments")
    np.testing.assert_array_equal(raw[:,0],128*np.arange(1,len(raw)+1))
    m=raw[:,1:];gram=matrix(m[:,4:])
    diag=np.diagonal(gram,axis1=1,axis2=2)
    scale=np.sqrt(diag)
    if (diag<=0).any() or np.linalg.eigvalsh(gram/scale[:,:,None]/scale[:,None,:]).min()<-1e-11:
        raise ValueError("broken Gram positivity")
    if c!=1 and np.count_nonzero(m[:,:4]):raise ValueError("uncancelled equal signs")
    if np.any(m[:,:4]**2>4*diag+1e-15):raise ValueError("broken Cauchy bound")
    return dict(m=m[:,None,:],meta=meta,batch=batch)


def matrix(upper):
    out=np.empty((*upper.shape[:-1],4,4))
    out[...,TRI[0],TRI[1]]=upper
    out[...,TRI[1],TRI[0]]=upper
    return out


def raw(batch,l):
    return [[read(batch,l,c,i) for i in range(CHAINS)] for c in range(3)]


def run(binary,batch,workers):
    if not 1<=workers<=4:raise ValueError("at most four workers")
    def job(entry):
        l,c,i=entry;p=path(batch,l,c,i);p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():read(batch,l,c,i);return
        start=monotonic()
        out=subprocess.run([binary,*map(str,parameters(batch,l,c,i))],check=True,capture_output=True)
        with NamedTemporaryFile(dir=p.parent,delete=False) as f:
            tmp=Path(f.name);f.write(gzip.compress(out.stdout,mtime=0))
        tmp.replace(p);read(batch,l,c,i)
        print(batch,l,c,i,round(monotonic()-start,2),"s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job,[(l,c,i) for i in range(CHAINS) for c in range(3) for l in (6,5,3)]))


def fit(l):
    cs=raw("a",l)
    means=np.stack([np.stack([z["m"] for z in g]).mean(axis=(0,1,2)) for g in cs])
    m=np.array([.25,.5,.25])@means
    gram=matrix(m[4:]);sd=np.sqrt(np.diag(gram));corr=gram/sd[:,None]/sd[None,:]
    coeff=np.linalg.solve(corr+.001*np.eye(4),m[:4]/sd)/sd
    base=np.zeros(4);base[0]=m[0]/gram[0,0]
    return dict(L=l,features=NAMES,reference=base.tolist(),combination=coeff.tolist(),
                scales=sd.tolist(),scaled_eigenvalues=np.linalg.eigvalsh(corr).tolist(),
                means_by_seam=means.tolist(),training_seeds=[int(z["meta"]["seed"]) for g in cs for z in g])


def freeze():
    payload=dict(design=DESIGN,fit={str(l):fit(l) for l in COUNTS})
    p=DATA/"frozen.json";encoded=json.dumps(payload,indent=2)+"\n"
    if p.exists() and p.read_text()!=encoded:raise ValueError("frozen training result changed")
    if not p.exists():p.write_text(encoded)


def shape_control():
    payload=json.loads((DATA/"frozen.json").read_text());fits=payload["fit"]
    direction=np.asarray(fits["3"]["combination"])
    result={}
    for size,f in fits.items():
        moments=np.array([.25,.5,.25])@np.asarray(f["means_by_seam"])
        scale=float((direction@moments[:4])/(direction@matrix(moments[4:])@direction))
        result[size]=dict(alpha=scale,reference=f["reference"],combination=(scale*direction).tolist())
    out=dict(description="Additional shape diagnostic using A only. Its sole target-box parameter is amplitude.",
             training_design=DESIGN,by_box=result)
    p=DATA/"shape-control.json";encoded=json.dumps(out,indent=2)+"\n"
    if p.exists() and p.read_text()!=encoded:raise ValueError("shape control changed")
    if not p.exists():p.write_text(encoded)
    return result


def calibration(l,volume_file="combined.json"):
    if l!=5:
        file=ROOT/"mixed_wilson_measure_data"/("calibrated-t3.json" if l==3 else "refine-t6.json")
        p=json.loads(file.read_text());df=min(len(v["per_chain"]) for v in p["paths"])-1
        return p,df,None,file
    file=ROOT/"mixed_volume_partition_data"/volume_file;p=json.loads(file.read_text())
    cov=np.asarray(p["log_covariance"]);np.testing.assert_array_equal(cov,np.diag(np.diag(cov)))
    logs=p["log_ratios"];logs=list(logs.values()) if isinstance(logs,dict) else logs
    # Both independent bridge paths have exactly the eight archived ladders.
    paths=[dict(log_ratio=v,se_working=math.sqrt(cov[j,j]),per_chain=p["paths"][j]["ladders"])
           for j,v in enumerate(logs)]
    return dict(paths=paths),min(p["df_by_path"]),p["u_bounds"]["97.5"]["upper"],file


def functional(coef):
    c=np.asarray(coef)
    return np.r_[c,-.5*c[TRI[0]]*c[TRI[1]]*(1+(TRI[0]!=TRI[1]).astype(int))]


def rows(est,cal_df,cal_u_upper,fit_value):
    crit=t.ppf(.975,est.df);u=est.u
    upper=cal_u_upper if cal_u_upper is not None else max(0.,u+t.ppf(.975,cal_df)*est.se_u)
    vec=[functional(fit_value[k]) for k in ("reference","combination")]
    result=dict(u=u,u_se=est.se_u,u_upper975=upper,df=est.df,cal_df=cal_df)
    for key,v in zip(("reference","combination"),vec):
        value=est.linear(0,v);b=value["value"]
        value["ci95"]=[b-crit*value["se"],b+crit*value["se"]]
        positive=max(0.,value["ci95"][0])
        value["absolute_lcb975"]=positive
        value["relative_lcb95"]=positive/(positive+upper) if positive+upper>0 else 0.
        if b>0 and u>0:
            scale=(b+u)**2
            value["relative_point"]=b/(b+u)
            value["relative_point_se"]=est.linear(0,(u/scale)*v,class_offset=(-b/scale)*np.array([1,-1,1]))["se"]
        result[key]=value
    paired=est.linear(0,vec[1]-vec[0]);y=paired["value"];se=paired["se"]
    paired["ci95"]=[y-crit*se,y+crit*se];result["paired"]=paired
    a,b=result["reference"]["value"],result["combination"]["value"]
    if min(a,b)>0:
        ratio=b/a
        logse=est.linear(0,vec[1]/b-vec[0]/a)["se"]
        result["fold"]=dict(value=ratio,log_se=logse,ci95=[ratio*math.exp(i*crit*logse) for i in (-1,1)])
    return result


def archived_anchor(l,est,calibration_input,results,coeff):
    from scalar import mixed_slice_smearing, mixed_volume_witness
    groups=(mixed_volume_witness.collect(["a","b"]) if l==5 else
            mixed_slice_smearing.collect([f"a{l}",f"b{l}"]))
    old=Estimator(l,groups,calibration_input);v=np.zeros(old.mean.shape[-1])
    v[2],v[3]=coeff,-.5*coeff**2
    ref=old.linear(0,v);difference=results["paired"]
    by=np.array(ref["by_class"])+np.array(difference["by_class"])
    mc=math.hypot(ref["mc_se"],difference["mc_se"])
    part=float(np.linalg.norm((by@est.dw)*est.log_se));se=math.hypot(mc,part)
    value=float(est.w@by);df=min(old.df,est.df);low=max(0.,value-t.ppf(.975,df)*se)
    seeds={int(z["meta"]["seed"]) for g in groups for z in g}
    if any(parameters(batch,l,c,i)[-1] in seeds for batch in BATCH for c in range(3) for i in range(CHAINS)):
        raise ValueError("archival control overlaps the new chains")
    return dict(value=value,se=se,mc_se=mc,ratio_se=part,df=df,absolute_lcb975=low,
                relative_lcb95=low/(low+results["u_upper975"]),
                reference_with_same_coefficient=ref,old_seeds=sorted(seeds))


def analyze():
    frozen=json.loads((DATA/"frozen.json").read_text())
    if frozen["design"]!=DESIGN or frozen["fit"]!={str(l):fit(l) for l in COUNTS}:raise ValueError("fit provenance")
    shape=shape_control()
    out=dict(design=DESIGN,features=NAMES,columns=COLS,boxes={},coarse_coefficients_across_boxes={})
    newseeds=set();oldseeds=set()
    for l in COUNTS:
        cr,cal_df,upper,file=calibration(l);groups=raw("b",l);est=Estimator(l,groups,cr)
        local=frozen["fit"][str(l)]
        for p in cr["paths"]:oldseeds.update(int(v["seed"]) for v in p["per_chain"])
        for batch in BATCH:
            for c in range(3):
                for i in range(CHAINS):newseeds.add(parameters(batch,l,c,i)[-1])
        est_a=Estimator(l,raw("a",l),cr)
        comp=rows(est,cal_df,upper,local);x=dict(holdout=comp,fit=local,weights=est.w.tolist(),
             calibration=str(file.relative_to(ROOT)),training_descriptive=rows(est_a,cal_df,upper,local))
        x["independent_anchor"]=archived_anchor(l,est,cr,comp,local["reference"][0])
        fixed=rows(est,cal_df,upper,frozen["fit"]["3"])
        x["coarse_transport"]=fixed
        x["shape_control"]=rows(est,cal_df,upper,shape[str(l)])
        x["local_minus_shape"]=est.linear(0,functional(local["combination"])-functional(shape[str(l)]["combination"]))
        x["transport_minus_local"]={k:est.linear(0,functional(frozen["fit"]["3"][k])-functional(local[k]))
                                    for k in ("reference","combination")}
        h=[[[z for z in g if int(z["meta"]["hot"])==state] for g in groups] for state in (0,1)]
        cold,hot=[Estimator(l,r,cr) for r in h]
        split=[[dict(z,m=np.array_split(z["m"],2)[1]-np.array_split(z["m"],2)[0]) for z in g] for g in groups]
        diff=Estimator(l,split,cr);vec=[functional(local[k]) for k in ("reference","combination")]
        x["diagnostics"]={}
        for k,v in zip(("reference","combination","paired"),[*vec,vec[1]-vec[0]]):
            x["diagnostics"][k]=dict(hot_minus_cold=hot.linear(0,v,other=cold),later_minus_earlier=diff.linear(0,v),
                                      training_minus_holdout=est_a.linear(0,v,other=est))
        x["holdout_means_by_seam"]=est.mean[:,0,:].tolist()
        x["holdout_chain_means"]=[dict(seed=int(z["meta"]["seed"]),hot=int(z["meta"]["hot"]),seam=c,
            moments=np.mean(z["m"][:,0],axis=0).tolist()) for c,g in enumerate(groups) for z in g]
        # Omission is evaluated as a descriptive contrast with the remaining
        # coefficients fixed. No coefficient is reestimated on the test data.
        actual=np.array(local["combination"]);x["frozen_omission"]={}
        for i,name in enumerate(NAMES):
            dropped=actual.copy();dropped[i]=0
            x["frozen_omission"][name]=est.linear(0,functional(actual)-functional(dropped))
        if l==5:
            x["partition_sensitivity"]={}
            for name in ("batch-a.json","batch-b.json"):
                alt,df,up,_=calibration(l,name);other=Estimator(l,groups,alt)
                x["partition_sensitivity"][name]=rows(other,df,up,local)
        out["boxes"][str(l)]=x
    if len(newseeds)!=108 or newseeds&oldseeds:raise ValueError("reused trajectory")
    out["seeds"]=sorted(newseeds)
    for label in ("reference","combination"):
        a=out["boxes"]["3"]["coarse_transport"][label];comp={}
        for target in (6,5):
            test=out["boxes"][str(target)]["coarse_transport"][label]
            ratio=test["value"]/a["value"]
            se=math.hypot(test["se"],ratio*a["se"])/a["value"]
            comp[str(target)]=dict(ratio=ratio,se=se,difference=test["value"]-a["value"],
                                   difference_se=math.hypot(test["se"],a["se"]))
        out["coarse_coefficients_across_boxes"][label]=comp
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("task",choices=["run","freeze","shape-control","all","analyze"])
    parser.add_argument("batch",choices=BATCH,nargs="?");parser.add_argument("--workers",default=4,type=int)
    parser.add_argument("--binary",default="/tmp/ym-endpoint-dictionary")
    parser.add_argument("--data",type=Path,default=DATA,help="directory containing the unchanged preregistration")
    args=parser.parse_args()
    DATA=args.data.resolve()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("preregistration changed")
    if args.task=="run":
        if args.batch=="b" and not (DATA/"frozen.json").exists():raise ValueError("training must be frozen")
        run(args.binary,args.batch,args.workers)
    elif args.task=="freeze":freeze()
    elif args.task=="shape-control":shape_control()
    elif args.task=="all":
        run(args.binary,"a",args.workers);freeze();run(args.binary,"b",args.workers)
    else:
        summary=analyze();(DATA/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
