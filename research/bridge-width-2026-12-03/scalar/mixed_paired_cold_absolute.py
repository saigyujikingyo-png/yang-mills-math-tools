"""Bennett analysis of direct, ordinary 12^3 Wilson time-circle sewing."""

import gzip
import hashlib
import io
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t

try:
    from .mixed_paired_cold_absolute_run import DIR, config, path
except ImportError:
    from mixed_paired_cold_absolute_run import DIR, config, path


def read(segment,replica):
    with gzip.open(path(segment,replica),"rt") as f:
        lines=f.read().splitlines()
    header=lines[0].split()[1:]
    meta=dict(zip(header[::2],header[1::2]))
    k,lo,hi,burn,n,stride,seed,hot,_=config(segment,replica)
    actual=[int(meta["K"]),float(meta["left"]),float(meta["right"]),int(meta["warm"]),
            int(meta["measured"]),int(meta["stride"]),int(meta["seed"]),int(meta["hot"])]
    assert actual==[k,lo,hi,burn,n,stride,seed,hot]
    assert meta["L"]=="12" and meta["T"]=="6" and meta["beta"]=="2.299188" and meta["sewn"]=="1"
    values=np.loadtxt(io.StringIO("\n".join(lines[2:-2])))
    assert values.shape==(n//stride,1+2*k) and np.isfinite(values).all()
    assert np.array_equal(values[:,0],np.arange(stride,n+1,stride))
    scores=values[:,1:1+k]
    ids=values[:,1+k:].astype(int)
    assert np.all(np.sort(ids,axis=1)==np.arange(k))
    swaps=np.array([[int(v) for v in item.split("/")] for item in lines[-2].split()[2:]])
    assert swaps.shape==(k-1,2) and np.all(swaps[:,1]==n//2)
    seconds=float(lines[-1].split()[2])
    return scores,ids,swaps,seconds


def fit(samples,skip=1):
    """Exact adjacent BAR roots, with equal sample count in both windows."""
    increments=[]
    overlaps=[]
    for j in range(0,samples.shape[-1]-1,skip):
        d=skip/96
        x=d*samples[...,j].ravel()
        y=d*samples[...,j+skip].ravel()
        work=np.r_[x,y]
        z=brentq(lambda u:np.tanh((work-u)/2).sum(),work.min(),work.max(),xtol=2e-12)
        left=expit(x-z).mean()
        right=expit(z-y).mean()
        assert abs(left-right)<1e-10 and np.isfinite(z)
        increments.append(z)
        overlaps.append(.5*(left+right))
    return np.asarray(increments),np.asarray(overlaps)


def segment_values(scores,skip=1):
    return np.asarray([fit(a,skip)[0].sum() for a in scores])


def integrate_scores(scores,skip=1):
    # A sensitivity check on the same measurements, independent of the BAR formula.
    node=scores[:,:,:,::skip].mean(axis=(1,2))
    intervals=node.shape[1]-1
    assert intervals%2==0
    return (skip/288)*(node[:,0]+node[:,-1]+4*node[:,1:-1:2].sum(axis=1)
                       +2*node[:,2:-1:2].sum(axis=1)).sum()


def mbar_one(samples):
    """Balance all 13 window labels with one common pooled potential measure."""
    near=fit(samples)[0]
    windows=samples.shape[-1]
    lam=np.arange(windows)/96
    work=samples.ravel()
    center=work.mean()
    tilts=(work-center)[:,None]*lam
    z=np.r_[0,np.cumsum(near)]-center*lam
    for _ in range(15):
        logits=tilts-z
        labels=np.exp(logits-logits.max(axis=1)[:,None])
        labels/=labels.sum(axis=1)[:,None]
        mean=labels.mean(axis=0)
        if np.max(abs(mean-1/windows))<3e-12:
            return z[-1]+center*lam[-1]
        information=np.diag(mean)-labels.T@labels/len(labels)
        z[1:]+=np.linalg.solve(information[1:,1:],(mean-1/windows)[1:])
    raise RuntimeError("unconverged multistate balance")


def mbar_audit(scores):
    mb=np.array([mbar_one(p) for p in scores])
    adjacent=segment_values(scores)
    estimates=[]
    pairs=[]
    for r in range(scores.shape[1]):
        subset=np.delete(scores,r,axis=1)
        trial=np.array([mbar_one(p) for p in subset])
        estimates.append(trial)
        pairs.append((trial-segment_values(subset)).sum())
    estimates=np.asarray(estimates)
    return {"log_p":mb.sum(),"se_joint":leave_error(estimates.sum(axis=1)),
            "se_independent":np.linalg.norm(leave_error(estimates)),
            "minus_adjacent":(mb-adjacent).sum(),"paired_se_difference":leave_error(pairs),
            "segments":mb.tolist()}


def leave_error(values):
    return np.sqrt((len(values)-1)*np.var(values,axis=0))


def observed_roundtrips(ids):
    """Count endpoint->opposite->original after first observed hit, for every walker."""
    k=ids.shape[1]
    first=np.full(k,-1,int)
    previous=np.full(k,-1,int)
    seen_other=np.zeros(k,bool)
    counter=0
    for row in ids:
        for side,label in enumerate((row[0],row[-1])):
            if first[label]<0: first[label]=side
            if previous[label]==side:continue
            if side!=first[label]:seen_other[label]=True
            elif seen_other[label]:
                counter+=1
                seen_other[label]=False
            previous[label]=side
    return counter


def stats(scores):
    n=scores.shape[1]
    increments,overlaps=zip(*(fit(a) for a in scores))
    segments=np.array(increments).sum(axis=1)
    point=segments.sum()
    leave=np.stack([segment_values(np.delete(scores,i,axis=1)) for i in range(n)])
    joint=leave_error(leave.sum(axis=1))
    separated=np.linalg.norm(leave_error(leave))
    # Every temporal block contains 256 production sweeps. Subpanels are independent.
    batched=[]
    for panel in scores:
        entries=[fit(replica[start:start+64])[0].sum() for replica in panel
                 for start in range(0,panel.shape[1]-63,64)]
        batched.append(np.std(entries,ddof=1)/np.sqrt(len(entries)))
    block=np.linalg.norm(batched)
    se=max(joint,separated,block)
    critical=t.ppf(.975,n-1)
    ci=[point-critical*se,point+critical*se]
    phys=[np.exp(ci[0]),min(1.,np.exp(ci[1]))] if ci[0]<=0 else None
    return {"log_p":point,"segments":segments.tolist(),"halves":[segments[:4].sum(),segments[4:].sum()],
            "adjacent_increments":np.concatenate(increments).tolist(),
            "adjacent_overlap":np.concatenate(overlaps).tolist(),
            "se_joint_jackknife":joint,"se_independent_panels":separated,"se_blocks_256":block,
            "se":se,"df":n-1,"log_t95":ci,"p":np.exp(point),"p_raw_t95":np.exp(ci).tolist(),
            "physical_p_t95":phys}


def paired(scores,calculate):
    point=calculate(scores)
    leave=[calculate(np.delete(scores,i,axis=1)) for i in range(scores.shape[1])]
    return float(point),float(leave_error(leave))


def score_plot(scores,overlap):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nodes=np.zeros((scores.shape[1],97))
    count=np.zeros(97)
    for j,panel in enumerate(scores):
        sl=slice(12*j,12*j+13)
        nodes[:,sl]+=panel.mean(axis=1)
        count[sl]+=1
    nodes/=count
    x=np.arange(97)/96
    fold=nodes[:,:49]+nodes[:,::-1][:,:49]
    err=fold.std(axis=0,ddof=1)/np.sqrt(len(fold))
    fig,axes=plt.subplots(3,1,figsize=(7,6.4),layout="constrained")
    axes[0].plot(x,nodes.mean(axis=0),color="#204e74")
    axes[0].axhline(0,lw=.65,color=".4")
    axes[0].set_ylabel("Mean sewing score")
    axes[1].errorbar(x[:49],fold.mean(axis=0),yerr=err,fmt="o",ms=2.4,
                     color="#36724c",elinewidth=.7)
    axes[1].axhline(0,lw=.8,color=".3")
    axes[1].set_ylabel("Score at λ + score at 1−λ")
    axes[1].set_xlim(-.012,.512)
    axes[2].plot((x[1:]+x[:-1])/2,overlap,color="#a36435")
    axes[2].set(xlabel="Sewing parameter λ",ylabel="Adjacent BAR overlap",ylim=(0,.5))
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(DIR/"score.png",dpi=160)
    plt.close(fig)


def archive_hashes():
    here=Path(__file__).parent
    files=[here/"mixed_paired_cold_absolute.cpp",here/"mixed_paired_cold_absolute_run.py",
           Path(__file__),here/"mixed_paired_sewn.cpp",here.parent/"slabs/heatbath.cpp"]
    files.extend(path(p,r) for p in range(8) for r in range(8))
    files.extend(f for f in (DIR/"design.md",DIR/"pilot.md",DIR/"crosschecks.md") if f.exists())
    manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"sha256.json").write_text(json.dumps(manifest,indent=2)+"\n")


def analyze():
    panel_data=[[read(p,r) for r in range(8)] for p in range(8)]
    scores=np.array([[v[0] for v in a] for a in panel_data])
    times=np.array([[v[3] for v in a] for a in panel_data])
    swaps=np.array([[v[2] for v in a] for a in panel_data]).sum(axis=1)
    roundtrips=[[observed_roundtrips(v[1]) for v in a] for a in panel_data]
    result={"all":stats(scores),"A":stats(scores[:,:4]),"B":stats(scores[:,4:]),
            "hot":stats(scores[:,1::2]),"cold":stats(scores[:,::2])}
    groups=result
    for left,right in [("B","A"),("hot","cold")]:
        result[left+"_minus_"+right]=[
            groups[left]["log_p"]-groups[right]["log_p"],
            np.hypot(groups[left]["se"],groups[right]["se"])]
    half=scores.shape[2]//2
    result["late_minus_early"]=paired(scores,lambda a:segment_values(a[:,:,half:]).sum()
                                      -segment_values(a[:,:,:half]).sum())
    result["late_early_values"]=[segment_values(scores[:,:,:half]).sum(),
                                 segment_values(scores[:,:,half:]).sum()]
    result["skip_minus_full"]=paired(scores,lambda a:segment_values(a,2).sum()-segment_values(a).sum())
    result["simpson_96_minus_bar"]=paired(scores,lambda a:integrate_scores(a)-segment_values(a).sum())
    result["simpson_48_minus_96"]=paired(scores,lambda a:integrate_scores(a,2)-integrate_scores(a))
    result["mbar"]=mbar_audit(scores)
    result["segment_swap_rates"]=(swaps[:,:,0]/swaps[:,:,1]).tolist()
    result["segment_roundtrips"]=roundtrips
    result["execution_seconds"]=times.tolist()
    result["per_window_sweeps"]=sum(13*(config(p,r)[3]+1024) for p in range(8) for r in range(8))
    # At each duplicated junction the two independent samples must have the same law.
    duplicate=[]
    for j in range(7):
        x=scores[j,:,:,-1].mean(axis=1)
        y=scores[j+1,:,:,0].mean(axis=1)
        se=np.sqrt((x.var(ddof=1)+y.var(ddof=1))/len(x))
        duplicate.append({"lambda":(j+1)/8,"left_mean":x.mean(),"right_mean":y.mean(),
                          "difference":x.mean()-y.mean(),"se":se,"z":(x.mean()-y.mean())/se})
    result["duplicate_junctions"]=duplicate
    out=DIR/"results.json"
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    main=result["all"]
    score_plot(scores,main["adjacent_overlap"])
    archive_hashes()
    print("log p, se, df, t95",main["log_p"],main["se"],main["df"],main["log_t95"])
    print("p, raw 95%, physical",main["p"],main["p_raw_t95"],main["physical_p_t95"])
    print("errors (joint, panel, block)",main["se_joint_jackknife"],main["se_independent_panels"],main["se_blocks_256"])
    print("sewing halves",main["halves"])
    print("min overlap, swap",min(main["adjacent_overlap"]),np.min(result["segment_swap_rates"]))
    print("observed panel roundtrips",np.sum(roundtrips),np.min(roundtrips),np.max(roundtrips))
    print("duplicate max |z|",max(abs(v["z"]) for v in duplicate))
    for name in ("A","B","hot","cold"):
        print(name,result[name]["log_p"],result[name]["se"])
    for name in ("B_minus_A","hot_minus_cold","late_minus_early","skip_minus_full",
                 "simpson_96_minus_bar","simpson_48_minus_96"):
        print(name,result[name])
    print("MBAR",result["mbar"])


if __name__=="__main__":
    analyze()
