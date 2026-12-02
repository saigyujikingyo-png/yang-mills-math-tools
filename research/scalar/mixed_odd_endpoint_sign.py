"""Eight-label, bounded two-endpoint envelope witness on two real Wilson lattices."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.stats import t
from scalar import mixed_odd_wilson as old
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_odd_endpoint_sign_data"
DESIGN="94712d23479e605592d703cfef0d39350f4a97414884c5ea083eee3e4cd0fd5f"
BATCH={"a":(2111360242000,4096),"b":(2391450678000,8192)}
SIZES=(3,6)
J=np.asarray([1.,-.75,.6])
COLS="plaquette old_m old_M J sign_Y sign_C sign_mean disagreement clip_Y clip_C clip_mean ties".split()
EYE=np.eye(len(COLS))


def params(batch,l,c,i):
    if batch not in BATCH:
        a=list(old.chain_arguments(l,c,i,batch=="repeat"));return (*a[:5],8,a[5])
    start,warm=BATCH[batch]
    return (l,c,warm,65536 if l==3 else 32768,8,16,start+1000000007*l+20001072*c+104729*i+l%2)


def filename(batch,l,c,i):
    return DATA/batch/f"L{l}-seam{c}-chain{i}.csv.gz"


def read(batch,l,c,i):
    p=filename(batch,l,c,i)
    with gzip.open(p,"rt") as f:
        hdr=f.readline().split()[1:];meta=dict(zip(hdr[::2],hdr[1::2]))
        if f.readline().split()[2:]!=COLS:raise ValueError("unknown columns")
        raw=np.loadtxt(f,ndmin=2)
    names=["L","seam","warm","count","stride","block","seed"];args=params(batch,l,c,i)
    if any(int(meta[k])!=v for k,v in zip(names,args)) or int(meta["hot"])!=args[-1]%2:raise ValueError("wrong chain")
    if float(meta["beta"])!=(2.299188 if l==3 else 2.510363):raise ValueError("wrong Wilson coupling")
    if raw.shape!=(args[3]//(args[4]*args[5]),1+len(COLS)) or not np.isfinite(raw).all():raise ValueError("bad blocks")
    np.testing.assert_array_equal(raw[:,0],args[4]*args[5]*np.arange(1,len(raw)+1))
    data=raw[:,1:]
    np.testing.assert_allclose(data[:,3],J[c],rtol=0,atol=1e-14)
    for y,k in ((4,5),(8,9)):
        np.testing.assert_allclose(data[:,y]-data[:,k],J[c],rtol=0,atol=3e-13)
    if np.min(data[:,2])<0 or np.max(abs(data[:,[4,6,8,10]]))>1.00000001:raise ValueError("invalid bounded observable")
    if c==0 and np.max(data[:,5])>1e-12:raise ValueError("equal-label sign excess is nonpositive")
    if np.min(data[:,[7,11]])<0 or np.max(data[:,[7,11]])>1:raise ValueError("invalid probability")
    maxerr=0.
    if batch not in BATCH:
        archived=old.read(l,c,i,batch=="repeat")
        maxerr=float(np.max(abs(archived-data[:,:3])))
        if maxerr>3e-12:raise ValueError(f"original plaquette or eight-label readout mismatch {maxerr}")
    return dict(m=data[:,None,:],meta=meta,batch=batch,archived_error=maxerr)


def jobs(batch):
    for i in range(24 if batch=="repeat" else 6):
        for l in SIZES:
            for c in range(3):yield (batch,l,c,i)


def run(binary,batches,workers):
    if not 1<=workers<=4:raise ValueError("one to four workers")
    def one(job):
        p=filename(*job);p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():read(*job);return
        result=subprocess.run([binary,*map(str,params(*job))],capture_output=True,check=True)
        with NamedTemporaryFile(dir=p.parent,delete=False) as f:
            tmp=Path(f.name);f.write(gzip.compress(result.stdout,mtime=0))
        tmp.replace(p);read(*job);print(*job,flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for batch in batches:list(pool.map(one,jobs(batch)))


def collect(batches,l):
    return [[read(b,l,c,i) for b in batches for i in range(24 if b=="repeat" else 6)] for c in range(3)]


def weights(logs):
    x,z=np.exp(logs)
    w=np.array([3.,8*x,5*x*z])
    return w/w.sum()


class SignedEstimator(Estimator):
    def __init__(self,l,groups,ratio):
        super().__init__(l,groups,ratio)
        p=ratio["paths"];self.logs=np.array([x["log_ratio"] for x in p])
        self.log_se=np.array([max(x["se_working"],*x["se_by_block_sweeps"].values()) for x in p])
        self.pdf=[len(x["per_chain"])-1 for x in p]
        self.w=weights(self.logs);ind=np.array([[0.,0.],[1,0],[1,1]])
        self.dw=self.w[:,None]*(ind-self.w@ind);self.u=float(self.w@J)
        self.se_u=float(np.linalg.norm((J@self.dw)*self.log_se))
        self.center=np.tensordot(self.w,self.mean,axes=1)


def calibration(l):
    name="calibrated-t3.json" if l==3 else "refine-t6.json"
    return json.loads((ROOT/"mixed_wilson_measure_data"/name).read_text())


def simultaneous(est,cindex,boxes=1):
    # Each stratum one-sided, each log path two-sided. Lower and upper
    # statements have their own coverage and are never selected by the data.
    alpha=.05/(5*boxes)
    c=est.linear(0,EYE[cindex])
    mean=np.array(c["by_class"]);se=np.array(c["by_class_mc_se"])
    radii=est.log_se*t.ppf(1-alpha/2,est.pdf)
    eps=t.ppf(1-alpha,est.mc_df)*se
    ws=[weights(est.logs+radii*np.array(d)) for d in product((-1,1),repeat=2)]
    low=min(float(w@(mean-eps)) for w in ws);high=max(float(w@(mean+eps)) for w in ws)
    high_u=max(float(w@J) for w in ws)
    def permits(d):
        return min((1-d)*float(w@(mean-eps))-d*float(w@J) for w in ws)>=0
    a,b=0.,1.
    if low>0:
        for _ in range(60):
            d=(a+b)/2
            if permits(d):a=d
            else:b=d
    return dict(family_boxes=boxes,alpha_per_component=alpha,log_interval_radii=radii.tolist(),
        class_radius=eps.tolist(),C_lower=low,C_upper_separately=high,u_upper=high_u,
        relative_loss_lower=a,envelope_ratio_lower=1/(1-a) if a<1 else None)


def estimates(est):
    out=dict(class_weights=est.w.tolist(),u=est.u,u_se=est.se_u,mc_df=est.mc_df,df=est.df,
             zero_score=est.linear(0,EYE[11]),mismatch=est.linear(0,EYE[7]))
    for key,y,c,m in (("sign",4,5,6),("clip",8,9,10)):
        Y,C,M=[est.linear(0,EYE[i]) for i in (y,c,m)]
        tol=3e-13
        if abs(C["value"]-Y["value"]+est.u)>tol:raise ValueError("closed-circle subtraction")
        C["working_ci95"]=[C["value"]+i*t.ppf(.975,est.df)*C["se"] for i in (-1,1)]
        jens=M["value"]**2;var=est.linear(0,EYE[y]-2*M["value"]*EYE[m])
        ex=est.linear(0,2*M["value"]*EYE[m],class_offset=-J)
        out[key]=dict(Y=Y,C=C,mean=M,jensen_value=jens,jensen_excess=jens-est.u,jensen_excess_se=ex["se"],
            conditional_spread=Y["value"]-jens,conditional_spread_se=var["se"],
            C_working=simultaneous(est,c),C_joint_two_boxes=simultaneous(est,c,2))
    return out


def analyze():
    out=dict(design=DESIGN,boxes={});new=set();replayed=set();part=set()
    for l in SIZES:
        p=calibration(l);g=collect(list(BATCH),l);estim=lambda x:SignedEstimator(l,x,p)
        e=estim(g);res=estimates(e);sub=lambda fn:[[z for z in group if fn(z)] for group in g]
        a,b=[estim(sub(lambda z:z["batch"]==batch)) for batch in BATCH]
        cold,hot=[estim(sub(lambda z:int(z["meta"]["hot"])==hotflag)) for hotflag in (0,1)]
        halves=[[dict(z,m=np.array_split(z["m"],2)[1]-np.array_split(z["m"],2)[0]) for z in group] for group in g]
        paired=estim(halves)
        res["new_batches"]={key:estimates(value) for key,value in zip(BATCH,(a,b))}
        res["diagnostics"]={}
        for key,i in (("sign_C",5),("sign_Y",4),("sign_mean",6),("clip_C",9),("clip_Y",8)):
            v=EYE[i];res["diagnostics"][key]=dict(batch_b_minus_a=b.linear(0,v,other=a),
                hot_minus_cold=hot.linear(0,v,other=cold),late_minus_early=paired.linear(0,v))
        r=collect(["first","repeat"],l);res["replay"]=estimates(estim(r))
        res["maximum_archived_difference"]=max(z["archived_error"] for group in r for z in group)
        res["chain_means"]=[dict(batch=z["batch"],seam=c,seed=int(z["meta"]["seed"]),
                            means=z["m"][:,0].mean(axis=0).tolist()) for c,group in enumerate(g) for z in group]
        for group in g:new.update(int(z["meta"]["seed"]) for z in group)
        for group in r:replayed.update(int(z["meta"]["seed"]) for z in group)
        for path in p["paths"]:part.update(int(zz["seed"]) for zz in path["per_chain"])
        out["boxes"][str(l)]=res
    if len(new)!=72 or len(replayed)!=180 or new&(replayed|part) or replayed&part:raise ValueError("seed overlap")
    out.update(new_seeds=sorted(new),replayed_seeds=sorted(replayed),old_archive_columns=["plaquette","old_m","old_M"],
               columns=COLS)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=["all","run","analyze"]);parser.add_argument("batch",nargs="?",choices=[*BATCH,"first","repeat"])
    parser.add_argument("--workers",type=int,default=4);parser.add_argument("--binary",default="/tmp/ym-odd-endpoint-sign")
    parser.add_argument("--replay-binary",default="/tmp/ym-odd-endpoint-sign-replay")
    parser.add_argument("--data",type=Path,default=DATA);args=parser.parse_args();DATA=args.data.resolve()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if args.task=="run":run(args.binary if args.batch in BATCH else args.replay_binary,[args.batch],args.workers)
    elif args.task=="all":
        run(args.binary,list(BATCH),args.workers);run(args.replay_binary,["first","repeat"],args.workers)
    else:
        data=analyze();(DATA/"summary.json").write_text(json.dumps(data,indent=2)+"\n")
