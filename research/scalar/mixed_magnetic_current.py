"""Constrained Wilson time-band currents and paired ordinary controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile
from time import monotonic

import numpy as np
from scipy.stats import t as student

from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_magnetic_current_data"
DESIGN="42e7f77c4c32049935f637b8160ae7374d435549d24f163ef4c38c24276a8e4d"
BATCH={"a":(43315617200,2048),"b":(44792643000,4096)}
COUNT,STRIDE,BLOCK,CHAINS=32768,16,8,4
ID=np.eye(22)


def setup(batch,c,i):
    base,w=BATCH[batch]
    return dict(seam=c,warm=w,count=COUNT,stride=STRIDE,block=BLOCK,seed=base+20000018*c+104729*i)


def path(batch,c,i):
    return DATA/batch/f"seam{c}-chain{i}.txt.gz"


def read(batch,c,i):
    with gzip.open(path(batch,c,i),"rt") as f:
        parts=f.readline().split()[1:];meta=dict(zip(parts[::2],parts[1::2]));arr=np.loadtxt(f,ndmin=2)
    required={**setup(batch,c,i),"L":6,"N":6,"beta":2.510363,"hot":i%2,"weight":.16}
    if any(float(meta[k])!=v for k,v in required.items()) or arr.shape!=(COUNT//(STRIDE*BLOCK),23):
        raise ValueError("wrong Wilson ensemble or length")
    np.testing.assert_array_equal(arr[:,0],np.arange(1,len(arr)+1)*STRIDE*BLOCK)
    obs=arr[:,1:]
    assert np.isfinite(obs).all() and np.all(obs[:,20]>=0) and np.all((obs[:,21]>0)&(obs[:,21]<=1))
    assert np.all(obs[:,21]>=1/(1+obs[:,20])-1e-14)
    if c!=1:assert np.all(obs[:,:2]==0)
    for ix in (2,11):
        assert np.all(obs[:,ix]**2<=4*obs[:,ix+1]+2e-12)
        assert np.all(obs[:,ix+8]**2<=obs[:,ix+6]*obs[:,ix+7]+2e-12)
        if c!=1:assert np.all(obs[:,ix]==0)
    return dict(meta=meta,m=obs[:,None,:],batch=batch)


def run(binary,workers):
    def job(params):
        batch,c,i=params;dest=path(*params)
        if dest.exists():read(*params);return
        dest.parent.mkdir(exist_ok=True,parents=True);start=monotonic()
        out=subprocess.run([binary,*map(str,setup(*params).values())],check=True,capture_output=True)
        with NamedTemporaryFile(dir=dest.parent,delete=False) as f:
            tmp=Path(f.name);f.write(gzip.compress(out.stdout,mtime=0))
        tmp.replace(dest);read(*params);print(batch,c,i,round(monotonic()-start,2),"s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job,[(b,c,i) for b in BATCH for i in range(CHAINS) for c in range(3)]))


def projections(est,eta):
    def row(v):return est.linear(0,v)
    out={}
    for k,ix in ((1,2),(2,11)):
        base=eta*ID[ix]-eta*eta*ID[ix+1]/2
        measurements=dict(B=row(base),mean_R=row(ID[20]),mean_inv=row(ID[21]))
        for tag,idx in (("ordinary",0),("tangent",1)):
            coef=ID[idx];dvar=ID[ix+6+idx];res=coef-eta*ID[ix+2+idx]
            ans={name:row(v) for name,v in dict(A=coef,D=dvar,F=ID[ix+4+idx],A_res=res).items()}
            a,d,ar=(ans[key]["value"] for key in ("A","D","A_res"))
            ans["standalone"]=a*a/d;ans["residual"]=ar*ar/d
            ans["pre_with_residual"]=measurements["B"]["value"]+ans["residual"]
            def dist(key,tail):return max(0.,abs(ans[key]["value"])-student.ppf(1-tail/2,est.df)*ans[key]["se"])
            tail=.05/3;q=student.ppf(1-tail,est.df)
            ans["standalone_relative_lower95"]=dist("A",tail)**2/((d+q*ans["D"]["se"])*(est.u+q*est.se_u))
            tail=.05/4;q=student.ppf(1-tail,est.df)
            ans["residual_lower_joint95"]=dist("A_res",tail)**2/(d+q*ans["D"]["se"])
            lob=measurements["B"]["value"]-q*measurements["B"]["se"]
            lo=max(0.,lob+ans["residual_lower_joint95"]);ans["combined_relative_lower95"]=lo/(lo+est.u+q*est.se_u)
            measurements[tag]=ans
        measurements["paired"]={name:row(v) for name,v in
            dict(A=ID[1]-ID[0],D=ID[ix+7]-ID[ix+6],A_res=ID[1]-ID[0]-eta*(ID[ix+3]-ID[ix+2]),
                 difference_squared=ID[ix+6]+ID[ix+7]-2*ID[ix+8]).items()}
        dp=measurements["tangent"]["D"]["value"];do=measurements["ordinary"]["D"]["value"]
        a0=measurements["ordinary"]["A"]["value"];lam=np.sqrt(dp/do)
        signrow=row(ID[1]-lam*ID[0]-.5*lam*a0*(ID[ix+7]/dp-ID[ix+6]/do))
        gain=row((dp/do*ID[ix+6]-ID[ix+7])/do)
        gain["value"]=1-dp/do
        # These gradient-derived stratum values are not separate ratio estimators.
        for r in (signrow,gain):
            r.pop("by_class");r.pop("by_class_mc_se")
        measurements["paired"].update(D_fractional_decrease=gain,
                                     signed_score_gain_after_matching_D=signrow)
        out[str(k)]=measurements
    return out


def analyze():
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    eta=json.loads((ROOT/"mixed_slice_smearing_data/frozen6.json").read_text())["coefficients"]["ape"]["eta"]
    classes=[[read(b,c,i) for b in BATCH for i in range(CHAINS)] for c in range(3)]
    est=Estimator(6,classes,ratio);seeds=[int(z["meta"]["seed"]) for cs in classes for z in cs]
    calibrators={int(z["seed"]) for route in ratio["paths"] for z in route["per_chain"]}
    if len(set(seeds))!=24 or set(seeds)&calibrators:raise ValueError("overlapping random streams")
    out=dict(design=DESIGN,beta=2.510363,L=6,N=6,shift=2,seeds=seeds,weight=.16,chains=len(seeds),
             measured_sweeps=len(seeds)*COUNT,measured_configurations=len(seeds)*COUNT//STRIDE,
             stored_blocks=len(seeds)*COUNT//(STRIDE*BLOCK),
             eta=eta,u=est.u,u_se=est.se_u,df=est.df,weights=est.w.tolist(),full=projections(est,eta),
             direct_chains=[dict(seed=z["meta"]["seed"],seam=c,means=z["m"].mean(axis=0)[0].tolist())
                            for c,cs in enumerate(classes) for z in cs])
    out["diagnostics"]={}
    def diagnosis(a,b,paired=None):
        ea,eb=Estimator(6,a,ratio),Estimator(6,b,ratio)
        result={}
        for k,ix in ((1,2),(2,11)):
            for name,vec in dict(A=ID[1],D=ID[ix+7],A_res=ID[1]-eta*ID[ix+3],D_diff=ID[ix+7]-ID[ix+6]).items():
                difference=eb.linear(0,vec,other=ea) if paired is None else paired.linear(0,vec)
                result[f"{k}_{name}"]=dict(first=ea.linear(0,vec),second=eb.linear(0,vec),difference=difference)
        return result
    def subset(test):return [[z for z in cs if test(z)] for cs in classes]
    out["diagnostics"]["runs"]=diagnosis(subset(lambda z:z["batch"]=="a"),subset(lambda z:z["batch"]=="b"))
    out["diagnostics"]["starts"]=diagnosis(subset(lambda z:int(z["meta"]["hot"])==0),subset(lambda z:int(z["meta"]["hot"])==1))
    halves=[[[dict(z,m=arr) for z in cs for arr in [np.array_split(z["m"],2)[i]]] for cs in classes] for i in (0,1)]
    paired=[[dict(z,m=np.diff(np.stack(np.array_split(z["m"],2)),axis=0)[0]) for z in cs] for cs in classes]
    out["diagnostics"]["halves"]=diagnosis(*halves,Estimator(6,paired,ratio))
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("command",choices=["run","analyze"])
    parser.add_argument("--binary",default="/tmp/ym-magnetic-current");parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if args.command=="run":run(args.binary,args.workers)
    else:
        summary=analyze();(DATA/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        for k,m in summary["full"].items():
            print(k,{tag:{n:(m[tag][n]["value"],m[tag][n]["se"]) for n in ("A","D","A_res")}
                     for tag in ("ordinary","tangent","paired")})
