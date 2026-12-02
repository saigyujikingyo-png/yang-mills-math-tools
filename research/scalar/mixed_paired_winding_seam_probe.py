"""Signed responses of short and double Wilson circles with the winding seam."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_winding_seam_probe_run import DIR, chain_path
except ImportError:
    from mixed_paired_winding_seam_probe_run import DIR, chain_path

V=12**3


def read(n,l,c):
    with gzip.open(chain_path(n,l,c),"rt") as stream:
        raw=np.loadtxt(stream,delimiter=",",skiprows=1)
    assert raw.shape==(192,14)
    assert np.all(raw[:,0]==n) and np.all(raw[:,1]==l) and np.all(raw[:,2]==c)
    assert np.array_equal(raw[:,3],np.arange(192))
    x=raw[:,4:]
    assert np.allclose(x[:,2:4],(x[:,4:6]+x[:,6:8])/2,atol=3e-12,rtol=3e-15)
    if n==6:
        assert np.all(x[:,[1,3,5,7]]==0)
    if l<2:
        assert np.all(x[:,8:]==0)
    return x


def mean_se(a):
    chains,records=a.shape
    blocks=a.reshape(chains,records//48,48).mean(axis=2)
    whole=np.std(a.mean(axis=1),ddof=1)/np.sqrt(chains)
    within=np.sqrt(np.var(blocks,axis=1,ddof=1).sum()/blocks.shape[1])/chains
    return a.mean(),whole,within


def statistic(short,long,ws=2,wl=-1,scale=1):
    sm,sc,sb=mean_se(short)
    lm,lc,lb=mean_se(long)
    v=scale*(ws*sm+wl*lm)
    cse=abs(scale)*np.hypot(ws*sc,wl*lc)
    bse=abs(scale)*np.hypot(ws*sb,wl*lb)
    se=abs(scale)*np.hypot(ws*max(sc,sb),wl*max(lc,lb))
    w=t.ppf(.975,len(short)-1)*se
    return dict(estimate=v,se=se,low=v-w,high=v+w,chain_se=cse,block_se=bse)


def target(x,n,level,raw=False):
    if level==2:
        return (n//6)*x[:,:,8+(not raw)]
    j=0 if raw else 2
    return x[:,:,j]+x[:,:,j+1]


def describe(short,long,l):
    s=target(short,6,l); a=target(long,12,l)
    sr=target(short,6,l,True); ar=target(long,12,l,True)
    ss=short[:,:,2];ll=long[:,:,2]+long[:,:,3]
    ssr=short[:,:,0];llr=long[:,:,0]+long[:,:,1]
    metrics={"slope":statistic(s,a),"per_face_difference":statistic(s,a,scale=1/(4*V)),
             "short_one_seam":statistic(s,a,ws=1,wl=0),
             "long_two_seams":statistic(s,a,ws=0,wl=1),
             "long_seam0_rb":statistic(ss,long[:,:,2],ws=0,wl=1),
             "long_seam6_rb":statistic(ss,long[:,:,3],ws=0,wl=1),
             "long_difference_rb":statistic(ss,long[:,:,2]-long[:,:,3],ws=0,wl=1),
             "raw_slope":statistic(sr,ar),"rb_minus_raw_slope":statistic(s-sr,a-ar),
             "fixed_rb_slope":statistic(ss,ll),"fixed_raw_slope":statistic(ssr,llr),
             "fixed_rb_minus_raw":statistic(ss-ssr,ll-llr),
             "all_orbit_minus_fixed_rb":statistic(s-ss,a-ll)}
    metrics["within_chain_variance_ratio"]={
        "short":np.var(s,axis=1,ddof=1).mean()/np.var(sr,axis=1,ddof=1).mean(),
        "long":np.var(a,axis=1,ddof=1).mean()/np.var(ar,axis=1,ddof=1).mean()}
    return metrics


def main():
    result={}
    for l in range(3):
        short,long=[np.stack([read(n,l,c) for c in range(12)]) for n in (6,12)]
        groups={"all":(short,long),"A":(short[:6],long[:6]),"B":(short[6:],long[6:]),
                "cold":(short[::2],long[::2]),"hot":(short[1::2],long[1::2]),
                "first":(short[:,:96],long[:,:96]),"last":(short[:,96:],long[:,96:])}
        r={k:describe(s,a,l) for k,(s,a) in groups.items()}
        r["last_minus_first"]=statistic(target(short[:,96:]-short[:,:96],6,l),
                                         target(long[:,96:]-long[:,:96],12,l))
        result[str(l)]=r
        for k in ("all","A","B","cold","hot","first","last"):
            x=r[k]["slope"]
            print(l,k,f"{x['estimate']:+.7g} +/- {x['se']:.7g}")
        for k in ("short_one_seam","long_two_seams","per_face_difference","raw_slope",
                  "rb_minus_raw_slope","all_orbit_minus_fixed_rb"):
            print(l,k,r["all"][k])
    (DIR/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    source=Path(__file__).parent
    files=[chain_path(n,l,c) for n in (6,12) for l in range(3) for c in range(12)]
    files.extend([Path(__file__),source/"mixed_paired_winding_seam_probe_run.py",
                  source/"mixed_paired_winding_seam_probe.cpp",source/"mixed_paired_sewn.cpp",
                  source.parent/"slabs/heatbath.cpp",DIR/"results.json"])
    if (DIR/"design.md").exists():files.append(DIR/"design.md")
    (DIR/"sha256.json").write_text(json.dumps(
        {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},indent=2)+"\n")


if __name__=="__main__":
    main()
