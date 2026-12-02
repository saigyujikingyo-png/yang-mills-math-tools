"""Audit four boundary fields and infer the root-averaged signed mixed response."""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_internal_response_run import DIR
except ImportError:
    from mixed_paired_internal_response_run import DIR


NAMES=("raw","rb1","rb3","rb6")


def summary(x):
    x=np.asarray(x,dtype=float);mu=float(x.mean());se=float(x.std(ddof=1)/np.sqrt(len(x)))
    d=float(t.ppf(.975,len(x)-1)*se)
    return dict(mean=mu,se=se,interval95=[mu-d,mu+d],roots=len(x))


def mul(a,b):
    dots=np.sum(a[...,1:]*b[...,1:],axis=-1)
    vector=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate([(a[...,0]*b[...,0]-dots)[...,None],vector],axis=-1)


def check_root(r,h=3):
    stem=f"root{r:02d}"+("_h5" if h==5 else "")
    s=np.fromfile(DIR/f"{stem}.f64",dtype="<f8").reshape(4,12,12,12,3,4)
    assert np.max(np.abs(np.sum(s*s,axis=-1)-1))<1e-11
    ans=np.zeros(4)
    for i in range(3):
        for j in range(i+1,3):
            ai,aj=s[...,i,:],s[...,j,:]
            u=mul(ai,np.roll(aj,-1,axis=3-i))
            v=mul(aj,np.roll(ai,-1,axis=3-j))
            ans+=(u*v).sum(axis=-1).mean(axis=(1,2,3))/3
    orig=np.loadtxt(DIR/f"{stem}.csv",delimiter=",")
    assert int(orig[0])==r and np.max(abs(orig[2:]-ans))<5e-14
    return ans


def load(r,h=3,deep=False):
    data=[]
    for c in range(4):
        name=DIR/(f"deep_h{h}_r{r:02d}_c{c}.csv.gz" if deep else f"root{r:02d}_chain{c}.csv.gz")
        with gzip.open(name,"rt") as f:
            header=("id,rb6L,rb6R,rb12L,rb12R,rb24L,rb24R,rb48L,rb48R" if deep else
                    "id,rawL,rawR,rb1L,rb1R,rb3L,rb3R,rb6L,rb6R")
            assert next(f).strip()==header
            a=np.loadtxt(f,delimiter=",")
        ndraw=256 if deep else 768
        assert a.shape==(ndraw,9) and np.array_equal(a[:,0],np.arange(ndraw)) and np.isfinite(a).all()
        data.append(a[:,1:].reshape(ndraw,4,2))
    return np.array(data)


def connected(d,x=0,y=1):
    # d has axes (independent clones, draws, four methods, two scores).
    k=len(d);left=d[...,x];right=d[...,y]
    left=left-left.mean(axis=(0,1))
    right=right-right.mean(axis=(0,1))
    ml,mr=left.mean(axis=1),right.mean(axis=1)
    cross=(ml.sum(axis=0)*mr.sum(axis=0)-(ml*mr).sum(axis=0))/(k*(k-1))
    return (left*right).mean(axis=(0,1))-cross


def report(samples):
    return {key:summary(samples[:,i]) for i,key in enumerate(NAMES)}


def deeper():
    result={};samples=[]
    for h in (3,5):
        endpoints=np.stack([check_root(r,h) for r in range(12)])
        d=np.stack([load(r,h,True) for r in range(12)])
        def subset(ch=slice(None),draws=slice(None)):
            return np.stack([connected(z[ch,draws]) for z in d])
        root=subset()
        group=lambda x:{key:summary(x[:,i]) for i,key in enumerate(("rb6","rb12","rb24","rb48"))}
        out={"mean_covariance":group(root),"rb48_per_root":root[:,-1].tolist(),
             "endpoint_magnetic_averages":endpoints.tolist(),
             "score_variance_left":group(np.stack([connected(z,0,0) for z in d])),
             "score_variance_right":group(np.stack([connected(z,1,1) for z in d])),
             "late_minus_early":group(subset(draws=slice(128,None))-subset(draws=slice(0,128))),
             "hot_minus_cold":group(subset([1,3])-subset([0,2])),
             "long_minus_short_burn":group(subset([2,3])-subset([0,1])),
             "first_six_roots":group(root[:6]),"last_six_roots":group(root[6:])}
        samples.append(root);result[h]=out
        print("deep",h,out["mean_covariance"],"RB48 diagnostics",out["late_minus_early"]["rb48"])
    primary=np.stack([connected(load(r)) for r in range(12)])
    result["matched_root_h5_minus_h3"]=summary(samples[1][:,-1]-samples[0][:,-1])
    result["matched_root_h3_deep_minus_primary"]=summary(samples[0][:,-1]-primary[:,-1])
    (DIR/"deep_results.json").write_text(json.dumps(result,indent=2)+"\n")
    files=sorted(DIR.glob("deep_*.csv.gz"))+sorted(DIR.glob("root*_h5.*"))+[DIR/"deep_design.md",DIR/"deep_results.json"]
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"deep_sha256.json").write_text(json.dumps(hashes,indent=2)+"\n")
    return result


def run():
    source=Path(__file__).parent
    ends=np.stack([check_root(r) for r in range(12)])
    d=np.stack([load(r) for r in range(12)])
    root=np.stack([connected(z) for z in d])
    # The unbiased subtraction is invariant to both per-root shifts, for every finite sample.
    shifted=d+np.array([110.42,-295.36])
    assert np.max(np.abs(root-np.stack([connected(z) for z in shifted])))<1e-9
    varl=np.stack([connected(z,0,0) for z in d])
    varr=np.stack([connected(z,1,1) for z in d])
    parts={}
    for name,(chains,draws) in {
        "hot":([1,3],slice(None)),"cold":([0,2],slice(None)),
        "short_burn":([0,1],slice(None)),"long_burn":([2,3],slice(None)),
        "early":(slice(None),slice(0,384)),"late":(slice(None),slice(384,None)),
    }.items():
        parts[name]=np.stack([connected(z[chains,draws]) for z in d])
    product_sd=[]
    for z in d:
        centered=z-z.mean(axis=(0,1))
        product_sd.append((centered[...,0]*centered[...,1]).std(axis=(0,1),ddof=1))
    res={
        "L":12,"m":6,"h":3,"beta":2.299188,"point":[.5,.5],
        "endpoint_order":["Y=C3","U=B1","X=C0","V=B4"],
        "endpoint_magnetic_averages":ends.tolist(),
        "endpoint_magnetic_summary":{key:summary(ends[:,i]) for i,key in enumerate(["Y","U","X","V"])},
        "covariance":report(root),
        "per_root":{key:root[:,i].tolist() for i,key in enumerate(NAMES)},
        "mean_conditional_left_variance":report(varl),
        "mean_conditional_right_variance":report(varr),
        "per_record_centered_product_sd":report(np.array(product_sd)),
        "paired_raw_minus_rb6":summary(root[:,0]-root[:,-1]),
        "paired_rb1_minus_rb6":summary(root[:,1]-root[:,-1]),
        "paired_rb3_minus_rb6":summary(root[:,2]-root[:,-1]),
        "root_first_six":report(root[:6]),"root_last_six":report(root[6:]),
        "clone_and_time_diagnostics":{name:report(x) for name,x in parts.items()},
        "paired_changes":{a+"_minus_"+b:report(parts[a]-parts[b]) for a,b in
                          [("late","early"),("hot","cold"),("long_burn","short_burn")]},
        "score_means":{
            side:{key:summary(d[:,:,:,i,j].mean(axis=(1,2))) for i,key in enumerate(NAMES)}
            for j,side in enumerate(("left","right"))},
        "overall_covariance_including_mean_shifts":
            {key:float(np.cov(d[:,:,:,i].reshape(-1,2).T,ddof=0)[0,1]) for i,key in enumerate(NAMES)},
        "per_site":summary(root[:,-1]/12**3),
        "per_score_plaquette_average":summary(root[:,-1]/(3*12**3)**2),
    }
    (DIR/"results.json").write_text(json.dumps(res,indent=2)+"\n")
    paths=sorted(DIR.glob("root*"))+[DIR/"design.md",DIR/"results.json",Path(__file__),
        source/"mixed_paired_internal_response.cpp",source/"mixed_paired_internal_response_roots.cpp",
        source/"mixed_paired_internal_response_run.py",source/"mixed_paired_free_arc_boundary.cpp",
        source.parent/"slabs"/"heatbath.cpp"]
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (DIR/"sha256.json").write_text(json.dumps(hashes,indent=2)+"\n")
    for name,v in res["covariance"].items():
        print(name,v,"score variances",res["mean_conditional_left_variance"][name]["mean"],
              res["mean_conditional_right_variance"][name]["mean"])
    print("RB6 per root",res["per_root"]["rb6"])
    print("RB6 diagnostics",{k:v["rb6"] for k,v in res["paired_changes"].items()})
    print("SHA256 results.json",hashes["results.json"])
    return res


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument("--deep",action="store_true")
    if ap.parse_args().deep:deeper()
    else:run()
