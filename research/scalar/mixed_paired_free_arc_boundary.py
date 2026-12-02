"""Train and validate magnetic-slice tests of switching, with complete chain error units."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_endpoint_measure_run import read as read_circle, filename as circle_file
    from .mixed_paired_free_arc_boundary_run import DIR, path as arc_file
except ImportError:
    from mixed_paired_endpoint_measure_run import read as read_circle, filename as circle_file
    from mixed_paired_free_arc_boundary_run import DIR, path as arc_file


TRAIN=np.array([0,3,5,6,8,11])
TEST=np.array([1,2,4,7,9,10])
QUANT=np.array([.01,.05,.25,.5,.75,.95,.99])


def read_arcs(m,n):
    samples=[];last_warm=[]
    for c in range(12):
        with gzip.open(arc_file(m,n,c),"rt") as f:
            a=np.loadtxt(f,delimiter=",",skiprows=1)
        assert a.shape[1]==3+n and np.all(a[:,0]==c) and np.all(abs(a[:,3:])<=1)
        p=a[a[:,1]==1];w=a[a[:,1]==0]
        assert len(p)==(192 if m==6 else 96) and np.array_equal(p[:,2],4*np.arange(1,len(p)+1))
        assert np.array_equal(w[:,2],64*np.arange(1,len(w)+1))
        samples.append(p[:,3:]);last_warm.append(w[-1,3:])
    return np.stack(samples),np.stack(last_warm)


def stat(values):
    x=np.asarray(values)
    se=x.std(ddof=1)/np.sqrt(len(x))
    return {"mean":float(x.mean()),"se":float(se),"nchains":len(x)}


def summation(d,n):
    a,b=stat(d),stat(n)
    value=a["mean"]+b["mean"];se=np.hypot(a["se"],b["se"])
    return {"mean":value,"se":se,"upper95":value+t.ppf(.95,min(len(d),len(n))-1)*se,
            "upper975":value+t.ppf(.975,min(len(d),len(n))-1)*se,"D":a,"N":b}


def cuts_by_train(d,n):
    x=d.ravel();y=n.ravel();both=np.r_[x,y]
    weights=np.r_[np.full(len(x),.5/len(x)),np.full(len(y),.5/len(y))]
    order=both.argsort(kind="stable");cumulative=weights[order].cumsum()
    return np.unique(both[order[np.searchsorted(cumulative,np.arange(1,8)/8)]])


def open_sides(a,d):
    return a[:,:,[d,a.shape[2]-1-d]]


def classes(x,cuts):
    indices=np.searchsorted(cuts,x,side="right")
    return np.stack([(indices==i).mean(axis=(1,2)) for i in range(len(cuts)+1)],axis=1)


def harmonic(p,q):
    return np.divide(p*q,p+q,out=np.zeros_like(p),where=p+q>0).sum()


def affine(d,n):
    delta=n.mean()-d.mean();center=(d.mean()+n.mean())/2
    var=2*(d.var()+n.var())+delta*delta
    slope=delta/var if var else 0.
    return float(center),float(slope)


def predict(x,center,slope):
    return np.clip(.5+slope*(x-center),0,1)


def indicator_certificate(d,n,alpha=.05):
    # Whole-chain error fractions are independent in stationarity, even if all
    # the coordinates within a validation trajectory are dependent.
    assert len(d)==len(n)
    m=len(d)
    log_product=0. if not len(d) else sum(np.log1p(-x) if x<1 else -np.inf for x in np.r_[d,n])
    delta=2*(-np.expm1((np.log(alpha)+log_product)/(2*m)))
    bounded=min(1.,delta)
    return {"assumed_stationary_error_sum_upper":float(delta),
            "assumed_stationary_positive_flux_upper":float(bounded-bounded*bounded/2),
            "alpha":alpha,"trajectory_pairs":m}


def single(circle,long,d):
    n=open_sides(long,d)
    trd,trn=circle[TRAIN],n[TRAIN]
    center,slope=affine(trd,trn);cuts=cuts_by_train(trd,trn)
    dbin=classes(trd,cuts).mean(axis=0)*trd.size
    nbin=classes(trn,cuts).mean(axis=0)*trn.size
    pd=(dbin+.5)/(trd.size+.5*len(dbin));pn=(nbin+.5)/(trn.size+.5*len(nbin))
    prob=pn/(pd+pn)
    vd,vn=circle[TEST],n[TEST]
    if trd.mean()>=trn.mean():
        ed=vd<center; en=vn>=center
    else:
        ed=vd>center; en=vn<=center
    edc=ed.mean(axis=(1,2));enc=en.mean(axis=(1,2))
    eout=summation(edc,enc)
    eout.update({"D_raw_count_and_total":[int(ed.sum()),int(ed.size)],
                 "N_raw_count_and_total":[int(en.sum()),int(en.size)],
                 "D_chain_fractions":edc.tolist(),"N_chain_fractions":enc.tolist(),
                 "finite_chain_markov":indicator_certificate(edc,enc)})
    dloss=(predict(vd,center,slope)**2).mean(axis=(1,2))
    nloss=((1-predict(vn,center,slope))**2).mean(axis=(1,2))
    dp,np_=classes(vd,cuts),classes(vn,cuts)
    lossbin=summation(dp@(prob*prob),np_@((1-prob)**2))
    plug=harmonic(dp.mean(axis=0),np_.mean(axis=0))
    ls=[harmonic(np.delete(dp,i,axis=0).mean(axis=0),np_.mean(axis=0)) for i in range(len(dp))]
    ln=[harmonic(dp.mean(axis=0),np.delete(np_,i,axis=0).mean(axis=0)) for i in range(len(np_))]
    hse=np.hypot(np.std(ls),np.std(ln))*np.sqrt(len(dp)-1)
    return {"depth":d,"threshold":center,"affine_slope":slope,
            "D_high":bool(trd.mean()>=trn.mean()),"cuts":cuts.tolist(),"fitted_bin_N_probability":prob.tolist(),
            "hard_error":eout,"affine_loss":summation(dloss,nloss),"binned_prediction_loss":lossbin,
            "histogram_plugin":{"mean":float(plug),"delete_chain_se":float(hse),
                                 "D":dp.mean(axis=0).tolist(),"N":np_.mean(axis=0).tolist()},
            "validation_D":{"mean":stat(vd.mean(axis=(1,2))),"quantiles":np.quantile(vd,QUANT).tolist(),
                            "sd":float(vd.std())},
            "validation_N":{"mean":stat(vn.mean(axis=(1,2))),"quantiles":np.quantile(vn,QUANT).tolist(),
                            "sd":float(vn.std())}}


def pair_inputs(long,d):
    a=open_sides(long,d)
    return np.concatenate([a,a[:,:,::-1]],axis=1)


def paired(circle,short,long,d):
    s=open_sides(short,d)
    true_pair=pair_inputs(long,d)
    x,z=circle[TRAIN].ravel(),s[TRAIN].ravel()
    y=true_pair[TRAIN].reshape(-1,2)
    md=np.array([x.mean(),z.mean()]);mn=y.mean(axis=0);delta=mn-md
    scatter=(np.diag([x.var(),z.var()])+np.cov(y,rowvar=False,ddof=0))/2+np.outer(delta,delta)/4
    slope=np.linalg.pinv(scatter,rcond=1e-12)@(delta/4);center=(md+mn)/2
    dloss,nloss=[],[]
    for i in TEST:
        val=.5+slope[0]*(circle[i].ravel()[:,None]-center[0])+slope[1]*(s[i].ravel()[None,:]-center[1])
        dloss.append(np.mean(np.clip(val,0,1)**2))
        nv=.5+(true_pair[i]-center)@slope
        nloss.append(np.mean((1-np.clip(nv,0,1))**2))
    ny=true_pair[TEST].reshape(-1,2)
    return {"center":center.tolist(),"slope":slope.tolist(),"affine_loss":summation(dloss,nloss),
            "N_correlation":float(np.corrcoef(ny.T)[0,1])}


def profile_open(a,warm):
    groups={"all":np.arange(12),"training":TRAIN,"validation":TEST,
            "hot":np.arange(1,12,2),"cold":np.arange(0,12,2),
            "short_burn":np.array([0,1,4,5,8,9]),"long_burn":np.array([2,3,6,7,10,11])}
    records=a.shape[1]
    levels=[]
    for d in range((a.shape[2]+1)//2):
        b=open_sides(a,d);x=b.mean(axis=(1,2))
        levels.append({"depth":d,"stats":{g:stat(x[i]) for g,i in groups.items()},
                       "left_minus_right":stat((b[:,:,0]-b[:,:,1]).mean(axis=1)),
                       "last_minus_first":stat(b[:,records//2:].mean(axis=(1,2))-b[:,:records//2].mean(axis=(1,2))),
                       "last_burn_minus_production":stat(warm[:,[d,a.shape[2]-1-d]].mean(axis=1)-x),
                       "quantiles":np.quantile(b,QUANT).tolist(),"sd":float(b.std())})
    return {"all_absolute_slices":[stat(a[:,:,k].mean(axis=1)) for k in range(a.shape[2])],"from_end":levels}


def circle_profile(raw,m):
    selected=raw[:,:,:,5];rho=selected.shape[1]
    times=(raw[:,:,:,2].astype(int)+(m//2)*np.arange(2))%m
    by_t=[stat([selected[i][times[i]==d].mean() for i in range(12)]) for d in range(m)]
    values=selected.mean(axis=(1,2))
    return {"all":stat(values),"validation":stat(values[TEST]),"all_absolute_slices":by_t,
            "hot":stat(values[1::2]),"cold":stat(values[::2]),
            "last_minus_first":stat(selected[:,rho//2:].mean(axis=(1,2))-selected[:,:rho//2].mean(axis=(1,2))),
            "quantiles":np.quantile(selected,QUANT).tolist(),"sd":float(selected.std())}


def analyze(m):
    src=np.stack([read_circle(f"cold{m}",1,c) for c in range(12)])
    circle=src[:,:,:,5]
    short,sw=read_arcs(m,m);long,lw=read_arcs(m,2*m)
    result={"quantiles":QUANT.tolist(),"periodic":circle_profile(src,m),
            "short_open":profile_open(short,sw),"long_open":profile_open(long,lw),
            "single":[],"both_ends":[]}
    for d in range(m//2+1):
        s=single(circle,long,d);p=paired(circle,short,long,d)
        result["single"].append(s);result["both_ends"].append(p)
        print("m",m,"d",d,"hard",s["hard_error"]["mean"],"counts",
              s["hard_error"]["D_raw_count_and_total"],s["hard_error"]["N_raw_count_and_total"],
              "linear",s["affine_loss"]["mean"],s["affine_loss"]["upper95"],
              "bins",s["binned_prediction_loss"]["mean"],s["binned_prediction_loss"]["upper95"],
              "both",p["affine_loss"]["mean"],p["affine_loss"]["upper95"])
    return result


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(3,2,figsize=(10,9),constrained_layout=True)
    colors=("#214b68","#bc5e34","#398375")
    for col,m in enumerate((6,12)):
        r=data[str(m)]
        circle=np.stack([read_circle(f"cold{m}",1,c)[:,:,5] for c in TEST])
        long,_=read_arcs(m,2*m)
        distributions=(circle.ravel(),open_sides(long[TEST],0).ravel(),
                       open_sides(long[TEST],m//6).ravel())
        bins=np.linspace(min(a.min() for a in distributions),max(a.max() for a in distributions),38)
        for a,c,name in zip(distributions,colors,("periodic","free end","free, d/m=1/6")):
            axes[0,col].hist(a,bins=bins,density=True,histtype="step",linewidth=1.5,color=c,label=name)
        axes[0,col].axvline(r["single"][0]["threshold"],color="0.4",linestyle=":",lw=1)
        axes[0,col].set(xlabel="Slice mean magnetic plaquette",title=f"L={2*m}, m={m}")
        axes[0,col].legend(fontsize=8,loc="upper left",frameon=False)
        base=r["periodic"]["all"]["mean"]
        for name,c,label in (("short_open",colors[0],"short open arc"),("long_open",colors[1],"long open arc")):
            points=r[name]["from_end"]
            x=np.array([q["depth"]/m for q in points])
            y=np.array([q["stats"]["all"]["mean"]-base for q in points])
            err=np.array([np.hypot(q["stats"]["all"]["se"],r["periodic"]["all"]["se"]) for q in points])
            axes[1,col].errorbar(x,y,yerr=err,color=c,marker="o",markersize=3,linewidth=1,label=label)
        axes[1,col].axhline(0,color="0.45",linestyle=":",lw=1)
        axes[1,col].set(xlabel="Distance from the free end / m")
        axes[1,col].legend(fontsize=8,frameon=False,loc="lower right")
        x=np.array([p["depth"]/m for p in r["single"]])
        y1=np.array([p["affine_loss"]["mean"] for p in r["single"]])
        u1=np.array([p["affine_loss"]["upper95"] for p in r["single"]])
        y2=np.array([p["binned_prediction_loss"]["mean"] for p in r["single"]])
        u2=np.array([p["binned_prediction_loss"]["upper95"] for p in r["single"]])
        for shift,y,hi,c,label in [(-.003,y1,u1,colors[0],"clipped linear"),(.003,y2,u2,colors[1],"8-bin predictor")]:
            axes[2,col].errorbar(x+shift,y,yerr=np.stack((np.zeros_like(y),hi-y)),color=c,
                                 marker="o",markersize=3,linewidth=1,capsize=2,label=label)
        axes[2,col].axhline(.492572332,color="0.35",linestyle="--",lw=1,label="0.49257")
        axes[2,col].set(xlabel="Depth of the retained slice / m",ylim=(-.015,.555))
        axes[2,col].legend(fontsize=8,frameon=False,loc="lower right")
    axes[0,0].set_ylabel("Density on validation trajectories")
    axes[1,0].set_ylabel("Free minus periodic mean")
    axes[2,0].set_ylabel("Validation squared loss sum")
    for row in axes:
        for a in row:
            a.spines[["top","right"]].set_visible(False)
    fig.savefig(DIR/"boundary.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    data={str(m):analyze(m) for m in (6,12)}
    (DIR/"results.json").write_text(json.dumps(data,indent=2)+"\n")
    plot(data)
    source=Path(__file__).parent
    paths=[arc_file(m,n,c) for m in (6,12) for n in (m,2*m) for c in range(12)]
    paths += [circle_file(f"cold{m}",1,c) for m in (6,12) for c in range(12)]
    paths += [source/"mixed_paired_free_arc_boundary.cpp",Path(__file__),source/"mixed_paired_free_arc_boundary_run.py",
              source/"mixed_paired_endpoint_measure_run.py",source/"mixed_paired_endpoint_measure.cpp",
              source.parent/"slabs/heatbath.cpp",DIR/"results.json"]
    if (DIR/"design.md").exists():paths.append(DIR/"design.md")
    (DIR/"sha256.json").write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                              for p in paths},indent=2)+"\n")
