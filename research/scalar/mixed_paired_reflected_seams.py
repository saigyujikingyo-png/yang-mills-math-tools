"""Signed and positive-arm estimates of the two-seam diagonal response."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_reflected_seams_run import DIR,path
    from .mixed_paired_internal_response import mul
except ImportError:
    from mixed_paired_reflected_seams_run import DIR,path
    from mixed_paired_internal_response import mul


LABELS=("raw","rb1","rb6","rb24","arm4","arm8","arm16","arm16raw","arm16rb6")


def load(s,tcoord=None):
    n,records=(12,128) if s==.5 else (8,64)
    rows=[]
    for c in range(n):
        with gzip.open(path(s,c,tcoord),"rt") as f:
            labels=["draw"]+[key+side for key in LABELS for side in ("A","B")]
            assert next(f).strip().split(",")==labels
            a=np.loadtxt(f,delimiter=",")
        assert a.shape==(records,19) and np.array_equal(a[:,0],np.arange(records)) and np.isfinite(a).all()
        rows.append(a[:,1:].reshape(records,len(LABELS),2))
    return np.stack(rows)


def covar(a,b,zero):
    # chain, draw, method; means in different physical coordinates/methods are never shared.
    if zero:return (a*b).mean(axis=(0,1))
    ac=a-a.mean(axis=(0,1));bc=b-b.mean(axis=(0,1));k=len(a)
    mc,md=ac.mean(axis=1),bc.mean(axis=1)
    cpair=(mc.sum(axis=0)*md.sum(axis=0)-(mc*md).sum(axis=0))/(k*(k-1))
    return (ac*bc).mean(axis=(0,1))-cpair


def func(d,known_zero):
    l,r=d[...,0],d[...,1]
    cov=covar(l,r,known_zero)
    upper=(covar(l,l,known_zero)+covar(r,r,known_zero))/2
    return np.stack([cov,upper,upper-cov,l.mean(axis=(0,1)),r.mean(axis=(0,1))])


def jk(d,fun):
    n=len(d);v=fun(d)
    reps=np.stack([fun(np.delete(d,i,axis=0)) for i in range(n)])
    se=reps.std(axis=0,ddof=0)*np.sqrt(n-1)
    width=se*t.ppf(.975,n-1);up=v+se*t.ppf(.95,n-1)
    def cell(ix):
        return dict(mean=float(v[ix]),se=float(se[ix]),interval95=[float(v[ix]-width[ix]),float(v[ix]+width[ix])],
                    upper95=float(up[ix]))
    return v,se,cell


def all_methods(d,known_zero,diagonal=True):
    v,se,c=jk(d,lambda a:func(a,known_zero))
    res={name:{key:c((j,i)) for j,key in enumerate(("gamma","upper","upper_minus_gamma","mean_A","mean_B"))
               if diagonal or j not in (1,2)} for i,name in enumerate(LABELS)}
    if diagonal:
        def other(z):
            a,b=z[...,0],z[...,1];mean=(a+b)/2
            return np.stack((covar(mean,mean,known_zero),np.maximum(a*b,0).mean(axis=(0,1))))
        _,_,extra=jk(d,other)
        for i,name in enumerate(LABELS):
            res[name]["pooled_arm_variance_upper"]=extra((0,i))
            if known_zero:res[name]["positive_product_upper"]=extra((1,i))
    else:
        def antisym(z):
            a,b=z[...,0],z[...,1];n=len(z)
            c=((a-b)/2).mean(axis=(0,1));a=a-c;b=b+c
            h=((a-b)/2).mean(axis=1)
            signed=(a*b).mean(axis=(0,1))+(h.sum(axis=0)**2-(h*h).sum(axis=0))/(n*(n-1))
            return np.stack([signed,(a+b).mean(axis=(0,1))])
        _,_,sym=jk(d,antisym)
        for i,name in enumerate(LABELS):
            res[name]["symmetry_centered_gamma"]=sym((0,i));res[name]["symmetry_mean_sum"]=sym((1,i))
    return res


def physical_archive():
    src=Path(__file__).with_name("mixed_paired_cover_probe_data")
    data=[];raw_files=[]
    for k in range(8):
        pairs=[]
        for j in (16,48):
            f=src/f"chain{k}_draw{j}.f32";raw_files.append(f)
            u=np.fromfile(f,dtype="<f4").reshape(6,12,12,12,4,4).astype(float)
            # The source stored all components after rounding to single precision.
            u/=np.sqrt(np.sum(u*u,axis=-1,keepdims=True))
            e=u[...,0,:];w=np.zeros(6)
            for i in range(3):
                mag=u[...,i+1,:]
                lhs=mul(e,np.roll(mag,-1,axis=0));rhs=mul(mag,np.roll(e,-1,axis=3-i))
                w+=(lhs*rhs).sum(axis=-1).sum(axis=(1,2,3))
            pairs.extend(np.column_stack([w,np.roll(w,3)]))
        data.append(pairs)
    data=np.array(data)
    v,se,c=jk(data,lambda a:2*2.299188**2*covar(a[:,:,0],a[:,:,1],False))
    return {"gamma_from_two_ordinary_replicas":c(()),"magnetic_convention":"temporal plaquettes only",
            "snapshots":16,"independent_trajectories":8,
            "per_chain_snapshot_time_energies":data[:,:,0].reshape(8,2,6).tolist()},raw_files


def run(s,tcoord=None):
    s=float(s)
    tcoord=s if tcoord is None else float(tcoord)
    diagonal=s==tcoord
    d=load(s,tcoord);n=len(d);known=s==.5 and diagonal
    main=all_methods(d,known,diagonal)
    diag={name:all_methods(d[i,j],known,diagonal)["arm16"] for name,(i,j) in {
        "cold":(np.arange(0,n,2),slice(None)),"hot":(np.arange(1,n,2),slice(None)),
        "short_burn":(np.array([k for k in range(n) if k%4<2]),slice(None)),
        "long_burn":(np.array([k for k in range(n) if k%4>=2]),slice(None)),
        "first_half":(slice(None),slice(0,d.shape[1]//2)),"last_half":(slice(None),slice(d.shape[1]//2,None)),
        "first_roots":(np.arange(n//2),slice(None)),"last_roots":(np.arange(n//2,n),slice(None))
    }.items()}
    _,_,half=jk(d,lambda x:func(x[:,x.shape[1]//2:],known)-func(x[:,:x.shape[1]//2],known))
    res={"L":12,"m":6,"beta":2.299188,"s":s,"t":tcoord,"chains":n,"anchors_per_chain":d.shape[1],
         "known_means_zero":known,"methods":main,"diagnostics":diag,
         "paired_late_minus_early_gamma":half((0,6)),
         "gamma_times_rescaling_per_site":main["arm16"]["gamma"]["mean"]/(12**3),
         "area":3*12**3,
         "optional_subtract_separate_estimated_means":all_methods(d,False,diagonal)["arm16"],
         "arm16_per_chain_raw_moments":[[float(z[...,0].mean()),float(z[...,1].mean()),
             float((z[...,0]*z[...,1]).mean())] for z in d[:,:,6,:]]}
    if not known:
        # Full, per-method, per-side shift invariance at arbitrary unequal means.
        shifted=d+np.array([4539.826,-12913.72])
        assert np.max(abs(func(d,False)[:3]-func(shifted,False)[:3]))<1e-6
    tag=f"{int(100*s):02d}"+("" if diagonal else f"_{int(100*tcoord):02d}")
    datafile=DIR/f"results{tag}.json"
    src=Path(__file__).parent
    files=[path(s,c,tcoord) for c in range(n)]
    if s==0:
        res["ordinary_snapshot_check"],snaps=physical_archive()
        files+=snaps
    datafile.write_text(json.dumps(res,indent=2)+"\n")
    files += [datafile,DIR/"design.md",DIR/"aux_design.md",Path(__file__),src/"mixed_paired_reflected_seams.cpp",
              src/"mixed_paired_reflected_seams_run.py",src/"mixed_paired_internal_response.cpp",
              src.parent/"slabs"/"heatbath.cpp"]
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    if not diagonal:
        hashes["anti_design.md"]=hashlib.sha256((DIR/"anti_design.md").read_bytes()).hexdigest()
    (DIR/f"sha256_{tag}.json").write_text(json.dumps(hashes,indent=2)+"\n")
    for k in LABELS[:7]:
        keys=("gamma","upper") if diagonal else ("gamma","symmetry_centered_gamma")
        print(k,{key:[round(main[k][key][var],5) for var in ("mean","se")] for key in keys})
    print(main["arm16"],"late-early",res["paired_late_minus_early_gamma"])
    return res


def first_derivative_difference():
    # The two ensembles are independent; averages over the two arms within one chain are paired.
    d=load(.25);a=load(.25,.75)
    def compare(x,y):
        mx,my=x.mean(),y.mean()
        vx,vy=x.var(ddof=1)/len(x),y.var(ddof=1)/len(y)
        se=np.sqrt(vx+vy);df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1))
        width=t.ppf(.975,df)*se
        return {"anti":float(mx),"diagonal":float(my),"anti_se":float(np.sqrt(vx)),"diagonal_se":float(np.sqrt(vy)),
                "delta":float(mx-my),"se":float(se),"welch_df":float(df),
                "interval95":[float(mx-my-width),float(mx-my+width)]}
    contrast={}
    for i,name in enumerate(LABELS):
        da,db=d[:,:,i,0].mean(axis=1),d[:,:,i,1].mean(axis=1)
        aa,ab=a[:,:,i,0].mean(axis=1),a[:,:,i,1].mean(axis=1)
        contrast[name]={"symmetrized":compare((aa-ab)/2,(da+db)/2),"single_A":compare(aa,da),
                        "diagonal_arm_half_sum_by_chain":((da+db)/2).tolist(),
                        "anti_arm_half_difference_by_chain":((aa-ab)/2).tolist()}
    (DIR/"delta25.json").write_text(json.dumps(contrast,indent=2)+"\n")
    print("delta(.25)",contrast["arm16"])
    return contrast


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tags=("00","25","25_75","50")
    readings=[json.loads((DIR/f"results{k}.json").read_text()) for k in tags]
    fig,(left,right)=plt.subplots(1,2,figsize=(9,3.8),constrained_layout=True)
    for i,r in enumerate(readings):
        gamma=r["methods"]["arm16"]["gamma"];v=gamma["mean"];lo,hi=gamma["interval95"]
        left.errorbar(i,v,yerr=[[v-lo],[hi-v]],fmt="o",color="#b05034" if i==2 else "#225974",capsize=4)
    left.axhline(0,color="0.45",linewidth=1)
    left.set(xticks=range(4),xticklabels=["(0, 0)","(¼, ¼)","(¼, ¾)","(½, ½)"],
             ylabel="Mixed response (95% working interval)",xlabel="Two seam coordinates")
    errors=[readings[-1]["methods"][key]["gamma"]["se"] for key in LABELS[:7]]
    right.plot(range(7),errors,color="#225974",marker="o",markersize=4)
    right.set(yscale="log",xticks=range(7),xticklabels=["Raw","1","6","24","4×24","8×24","16×24"],
              ylabel="Midpoint standard error",xlabel="Seam and arm averaging depth")
    right.tick_params(axis="x",labelrotation=25)
    for plot in (left,right):plot.spines[["top","right"]].set_visible(False)
    fig.savefig(DIR/"response.png",dpi=150);plt.close(fig)


def final_manifest():
    src=Path(__file__).parent
    files=sorted(DIR.glob("*.csv.gz"))+sorted(DIR.glob("results*.json"))+sorted(DIR.glob("*design.md"))
    files += [DIR/"delta25.json",DIR/"response.png",Path(__file__),src/"mixed_paired_reflected_seams.cpp",
              src/"mixed_paired_reflected_seams_run.py",src/"mixed_paired_reflected_seams.md",
              src/"mixed_paired_internal_response.cpp",src/"mixed_paired_internal_response.py",
              src/"mixed_paired_internal_response_run.py",src/"mixed_paired_cover_probe.cpp",src.parent/"slabs"/"heatbath.cpp"]
    files+=sorted((src/"mixed_paired_cover_probe_data").glob("*.f32"))
    if len(list(DIR.glob("*.csv.gz")))!=36:raise ValueError("incomplete four-point archive")
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"sha256.json").write_text(json.dumps(hashes,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("s",nargs="?",type=float,choices=[.5,.25,0])
    p.add_argument("--t",type=float,choices=[0,.25,.5,.75])
    p.add_argument("--contrast",action="store_true");p.add_argument("--figure",action="store_true")
    args=p.parse_args()
    if args.contrast:first_derivative_difference()
    if args.figure:figure()
    if args.figure and args.contrast:final_manifest()
    if args.s is not None:run(args.s,args.t)
    if not args.figure and not args.contrast and args.s is None:p.error("s, --contrast or --figure required")
