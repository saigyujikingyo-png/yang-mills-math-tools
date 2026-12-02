"""Four-corner signed slice witnesses measured on three ordinary positive Wilson ensembles."""
import argparse
import concurrent.futures
import gzip
import json
import math
import pathlib
import subprocess
import time

import numpy as np
from scipy.stats import t as student

ROOT=pathlib.Path(__file__).resolve().parent
DATA=ROOT/"mixed_slice_data"
FEATURES=["plaquette","plaquette_low","square2","square2_low"]
F=4
TRI=np.triu_indices(F)
P=10


def run(args):
    target=DATA/args.batch
    target.mkdir(parents=True,exist_ok=True)
    jobs=[(c,i) for i in range(args.chains) for c in range(3)]
    def worker(job):
        c,i=job
        seed=args.seed+20000018*c+104729*i
        name=target/f"seam{c}-chain{i:02d}.txt.gz"
        if name.exists():raise FileExistsError(name)
        beta={3:2.299188,6:2.510363}[args.L]
        cmd=[args.binary,args.L,args.L,beta,args.L//3,c,args.warm,args.measured,args.stride,args.block,seed]
        start=time.monotonic()
        out=subprocess.run(list(map(str,cmd)),capture_output=True,check=True).stdout
        name.write_bytes(gzip.compress(out,compresslevel=6,mtime=0))
        print(name.name,f"{time.monotonic()-start:.1f}s",flush=True)
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(worker,jobs))


def load(file):
    with gzip.open(file,"rt") as stream:
        tokens=stream.readline().split()[1:]
        meta=dict(zip(tokens[::2],tokens[1::2]))
        raw=np.loadtxt(stream,ndmin=2)
    n=int(meta["N"])
    nrows=int(meta["count"])//(int(meta["stride"])*int(meta["block"]))
    if len(raw)!=nrows:raise ValueError("incomplete file")
    return dict(meta=meta,p=raw[:,1],m=raw[:,2:].reshape(nrows,n//2+1,2*(F+P)))


def class_sample(l,batches):
    classes=[]
    seeds=[]
    for c in range(3):
        chains=[]
        for name in batches:
            files=sorted((DATA/name).glob(f"seam{c}-chain*.txt.gz"))
            if not files:raise ValueError(f"missing {name} class {c}")
            for file in files:
                chain=load(file)
                chain["batch"]=name
                meta=chain["meta"]
                if (int(meta["L"]),int(meta["N"]),int(meta["shift"]),int(meta["class"]))!=(l,l,l//3,c):
                    raise ValueError("incompatible Wilson ensembles")
                seeds.append(int(meta["seed"]))
                chains.append(chain)
        classes.append(chains)
    if len(set(seeds))!=len(seeds):raise ValueError("duplicate chain seed")
    return classes


class Estimator:
    def __init__(self,l,classes,ratio):
        self.classes=classes
        a,b=ratio["paths"]
        x=math.exp(a["log_ratio"]); y=math.exp(a["log_ratio"]+b["log_ratio"])
        self.w=np.array([1,2*x,y])/(1+2*x+y)
        indicators=np.array([[0,0],[1,0],[1,1]])
        self.dw=self.w[:,None]*(indicators-self.w@indicators)
        self.log_se=np.array([a["se_working"],b["se_working"]])
        self.u=float(self.w@np.array([1,-1,1]))
        self.du=np.array([1,-1,1])@self.dw
        self.se_u=float(np.linalg.norm(self.du*self.log_se))
        self.df=min([len(p["per_chain"]) for p in (a,b)]+[len(cs) for cs in classes])-1
        self.mc_df=min(len(cs) for cs in classes)-1
        self.mean=[]
        self.cov=[]
        for cs in classes:
            arr=np.stack([z["m"] for z in cs])
            r,n,_,_=arr.shape
            if r<2:raise ValueError("replication required")
            meta=cs[0]["meta"];width=int(meta["stride"])*int(meta["block"])
            self.mean.append(arr.mean(axis=(0,1)))
            covs=[]
            for data in [arr.mean(axis=1)]+[
                    arr[:,:n//k*k].reshape(-1,k,*arr.shape[2:]).mean(axis=1)
                    for k in sorted({max(1,q//width) for q in (256,1024,4096)}) if n//k>=3]:
                fluc=data-data.mean(axis=0)
                covs.append(np.einsum("tbi,tbj->bij",fluc,fluc,optimize=True)/(len(fluc)*(len(fluc)-1)))
            self.cov.append(np.stack(covs))
        self.mean=np.stack(self.mean)
        self.center=np.tensordot(self.w,self.mean,axes=1)

    def linear(self,lag,coeff,other=None,class_offset=None):
        byclass=self.mean[:,lag]@coeff
        if other is not None:byclass=byclass-other.mean[:,lag]@coeff
        if class_offset is not None:byclass=byclass+np.asarray(class_offset)
        value=float(self.w@byclass)
        class_variances=np.zeros(3)
        for est in ([self] if other is None else [self,other]):
            for c in range(3):
                variances=np.einsum("i,kij,j->k",coeff,est.cov[c][:,lag],coeff)
                class_variances[c]+=max(0.,float(variances.max()))
        der=byclass@self.dw
        mc=math.sqrt(self.w**2@class_variances)
        external=float(np.linalg.norm(der*self.log_se))
        return dict(value=value,se=math.hypot(mc,external),mc_se=mc,ratio_se=external,
                    by_class=byclass.tolist(),by_class_mc_se=np.sqrt(class_variances).tolist())


def unit(*pairs):
    out=np.zeros(2*(F+P))
    for ix,value in pairs:out[ix]=value
    return out


def measurement(estimate,pilot,lag,idx):
    diag=int(np.nonzero((TRI[0]==idx)&(TRI[1]==idx))[0][0])
    mi,gi,vi,hi=idx,F+diag,F+P+idx,2*F+P+diag
    coeff=pilot.center[lag]
    alpha=coeff[mi]/coeff[gi] if coeff[gi]>0 else 0.
    eta=coeff[vi]/coeff[hi] if coeff[hi]>0 else 0.
    stats={k:estimate.linear(lag,unit((i,1))) for k,i in (("m",mi),("G",gi),("v",vi),("M",hi))}
    vecL=unit((mi,2*alpha),(gi,-alpha**2))
    vecB=unit((vi,eta),(hi,-.5*eta**2))
    lr=estimate.linear(lag,vecL);br=estimate.linear(lag,vecB)
    total=estimate.linear(lag,vecB,class_offset=[1,-1,1])
    for row in (lr,br,total):
        row["lcb95"]=max(0.,row["value"]-student.ppf(.95,estimate.df)*row["se"])
        row["lcb975"]=max(0.,row["value"]-student.ppf(.975,estimate.df)*row["se"])
    upper_u=estimate.u+student.ppf(.975,estimate.df)*estimate.se_u
    rel=br["lcb975"]/(upper_u+br["lcb975"]) if upper_u>0 else None
    def lower_projection(first,second,factor,tail):
        t=student.ppf(1-tail,estimate.df)
        numerator=max(0.,stats[first]["value"]-t*stats[first]["se"])
        denominator=stats[second]["value"]+t*stats[second]["se"]
        return numerator**2/(factor*denominator) if denominator>0 else 0.
    # A distinct, fixed-probe working bound. Use a lower signed first moment
    # and upper positive second moment; joint coverage follows by a union bound.
    lower_b=lower_projection("v","M",2,.05/3)
    upper_u3=min(1.,max(0.,estimate.u+student.ppf(1-.05/3,estimate.df)*estimate.se_u))
    stats.update(alpha_pilot=alpha,eta_pilot=eta,L_heldout=lr,B_heldout=br,V_from_B_and_u=total,
                 L_plugin=stats["m"]["value"]**2/stats["G"]["value"] if stats["G"]["value"]>0 else None,
                 B_plugin=stats["v"]["value"]**2/(2*stats["M"]["value"]) if stats["M"]["value"]>0 else None,
                 relative_loss_lcb95=rel,u_upper975=upper_u,
                 projected_lcb95=lower_projection("m","G",1,.025),
                 projected_B_lcb95=lower_projection("v","M",2,.025),
                 projected_relative_lcb95=lower_b/(upper_u3+lower_b) if upper_u3+lower_b>0 else None)
    return stats,vecL,vecB


def analyse(args):
    l=args.L
    ratio_name="calibrated-t3.json" if l==3 else "refine-t6.json"
    ratio=json.loads((ROOT/"mixed_wilson_measure_data"/ratio_name).read_text())
    raw=class_sample(l,args.batches)
    pilotraw=class_sample(l,[args.pilot])
    stamp=lambda cs:{int(x["meta"]["seed"]) for z in cs for x in z}
    if stamp(raw)&stamp(pilotraw):raise ValueError("pilot and evaluation must be independent")
    if (stamp(raw)|stamp(pilotraw))&{int(z["seed"]) for p in ratio["paths"] for z in p["per_chain"]}:
        raise ValueError("independent partition ratios required")
    est=Estimator(l,raw,ratio)
    pe=Estimator(l,pilotraw,ratio)
    # Pilot coefficients are independent of the archived partition-ratio errors.
    pe.center=np.tensordot([.25,.5,.25],pe.mean,axes=1)
    out=dict(L=l,N=l,shift=l//3,batches=args.batches,pilot=args.pilot,ratio=ratio_name,
             weights=est.w.tolist(),u=est.u,se_u=est.se_u,df=est.df,features=FEATURES,
             diagnostics={},lags={})
    for c,cs in enumerate(raw):
        avgs=np.array([ch["p"].mean() for ch in cs])
        out["diagnostics"][c]=dict(plaquette=avgs.mean(),se=avgs.std(ddof=1)/math.sqrt(len(avgs)),
             seeds=[int(ch["meta"]["seed"]) for ch in cs],chain_plaquettes=avgs.tolist())
    for lag in range(l//2+1):
        out["lags"][lag]={}
        for j,name in enumerate(FEATURES):
            stats,_,_=measurement(est,pe,lag,j)
            out["lags"][lag][name]=stats
    main_idx=0 if l==3 else 2
    main_lag=l//3
    stats,vecL,vecB=measurement(est,pe,main_lag,main_idx)
    def groups(get):
        groups_raw=[[[ch for ch in cs if get(ch)==k] for cs in raw] for k in (0,1)]
        first,second=[Estimator(l,group,ratio) for group in groups_raw]
        return {k:[first.linear(main_lag,v),second.linear(main_lag,v),second.linear(main_lag,v,first)]
                for k,v in (("L",vecL),("B",vecB))}
    out["starts"]=groups(lambda ch:int(ch["meta"]["hot"]))
    if len(args.batches)==2:
        out["batch_check"]=groups(lambda ch:int(ch["batch"]==args.batches[1]))
    # Difference of each chain's own halves before taking a sampling covariance.
    halfdiff=[]
    for cs in raw:
        halfdiff.append([])
        for ch in cs:
            h=len(ch["m"])//2
            sub=dict(ch);sub["m"]=ch["m"][-h:]-ch["m"][:h]
            halfdiff[-1].append(sub)
    half=Estimator(l,halfdiff,ratio)
    out["late_minus_early"]={k:half.linear(main_lag,v) for k,v in (("L",vecL),("B",vecB))}
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")
    for b in range(l//2+1):
        q=out["lags"][b][FEATURES[main_idx]]
        print(b,{k:(q[k]["value"],q[k]["se"]) for k in ("m","G","v","M","L_heldout","B_heldout")},
              "loss,relative lower",q["B_heldout"]["lcb95"],q["relative_loss_lcb95"])


def check_corner_identity():
    # A separate order-three model permits explicit sums in the raw (d,e) law.
    # Translation invariance fixes the hidden reference at the origin.
    axis=.7*np.eye(3)+.1*np.ones((3,3))
    transfer=np.kron(axis,axis)
    corners=[0,1,3,4]
    sign=np.array([1.,-1.,-1.,1.])
    h=np.zeros(9);h[corners]=sign
    H=h[:,None]-h[None,:]
    for n in (3,6):
        endpoints=np.linalg.matrix_power(transfer,n)[np.ix_(corners,corners)]
        u=sign@endpoints@sign/endpoints.sum()
        for b in range(n//2+1):
            short=np.linalg.matrix_power(transfer,b)[:,corners]
            bridge=np.linalg.matrix_power(transfer,n-2*b)
            raw=np.einsum("xd,xy,ye->xyde",short,bridge,short)
            raw/=raw.sum()
            mass=raw.sum(axis=(2,3))
            g=np.divide(short@sign,short.sum(axis=1),out=np.zeros(9),where=short.sum(axis=1)>0)
            variance=np.sum(mass*g[:,None]**2)
            loss=.5*np.sum(mass*(g[:,None]-g[None,:])**2)
            v=np.einsum("xyde,xy,de->",raw,H,sign[:,None]-sign[None,:])
            m2=np.sum(mass*H**2)
            if abs(variance-loss-u)>1e-13 or v**2>2*m2*loss+1e-13:
                raise AssertionError("four-corner raw path identity")
    print("six explicit corner/central-arc laws, including the odd centre, verified")


def audit(args):
    check_corner_identity()
    seeds=set()
    for batch in args.batches:
        archives=sorted((DATA/batch).glob("*.txt.gz"))
        if not archives:raise ValueError("missing batch "+batch)
        rows=0
        for file in archives:
            z=load(file);meta,m=z["meta"],z["m"]
            seed=int(meta["seed"]);kind=int(meta["class"])
            if seed in seeds:raise ValueError("duplicate seed")
            seeds.add(seed);rows+=len(m)
            if not np.isfinite(m).all():raise ValueError("nonfinite moments")
            if kind!=1 and np.any(m[:,:,F+P:2*F+P]):raise ValueError("nonaxial signed difference")
            if int(meta["N"])%2==0 and np.any(m[:,-1,F+P:]):raise ValueError("nonzero even midpoint difference")
            for start in (F,2*F+P):
                gram=np.zeros((*m.shape[:2],F,F))
                gram[:,:,TRI[0],TRI[1]]=m[:,:,start:start+P]
                gram[:,:,TRI[1],TRI[0]]=m[:,:,start:start+P]
                if np.linalg.eigvalsh(gram).min() < -1e-12:raise ValueError("negative second moment")
        print(f"{batch}: {len(archives)} independent streams, {rows} saved blocks")


def main():
    pp=argparse.ArgumentParser();sub=pp.add_subparsers(dest="mode",required=True)
    r=sub.add_parser("run");r.add_argument("batch")
    r.add_argument("--binary",default="/tmp/ym-mixed-slices")
    for k,v in [("L",6),("warm",512),("measured",2048),("stride",4),("block",4),
                ("seed",442808018),("workers",6),("chains",4)]:
        r.add_argument("--"+k,type=int,default=v)
    a=sub.add_parser("analyse");a.add_argument("batches",nargs="+")
    a.add_argument("--L",type=int,required=True);a.add_argument("--pilot",required=True);a.add_argument("--save")
    check=sub.add_parser("audit");check.add_argument("batches",nargs="+")
    args=pp.parse_args()
    if args.mode=="run":run(args)
    elif args.mode=="audit":audit(args)
    else:analyse(args)


if __name__=="__main__":
    main()
