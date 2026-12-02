"""Train one visible odd-score pair event and test it on unused Wilson fields."""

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
from scalar import mixed_odd_endpoint_sign as prior

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_odd_pair_witness_data"
DESIGN="2404bf8f5b671d2687bf796b20fcaf256dddd8f049267f392951312187476978"
SCALE={3:.007131217863201432,6:.004505418971472698}
BINS=[0.,.5,.8,1.1,1.5]
COLS="plaquette old_m old_M old_C tie J p0 p1 p2 p3 p4 z0 z1 z2 z3 z4".split()


def params(batch,l,c,i):
    if batch=="a":return prior.params("a",l,c,i)
    return l,c,8192,65536 if l==3 else 32768,8,16,2739412018000+1000000007*l+20001072*c+104729*i+l%2


def filename(batch,l,c,i):return DATA/batch/f"L{l}-seam{c}-chain{i}.csv.gz"


def read(batch,l,c,i):
    with gzip.open(filename(batch,l,c,i),"rt") as f:
        h=f.readline().split()[1:];meta=dict(zip(h[::2],h[1::2]));columns=f.readline().split()[2:]
        data=np.loadtxt(f,ndmin=2)
    p=params(batch,l,c,i)
    if (columns!=COLS or any(int(meta[k])!=v for k,v in zip(("L","seam","warm","count","stride","block","seed"),p))
        or int(meta["hot"])!=p[-1]%2 or abs(float(meta["scale"])-SCALE[l])>1e-15
        or float(meta["beta"])!=(2.299188 if l==3 else 2.510363)):raise ValueError("wrong geometry or labels")
    if data.shape!=(p[3]//(p[4]*p[5]),len(COLS)+1) or not np.isfinite(data).all():raise ValueError("incomplete blocks")
    np.testing.assert_array_equal(data[:,0],128*np.arange(1,len(data)+1));v=data[:,1:]
    probs,z=v[:,6:11],v[:,11:16]
    if min(probs.min(),v[:,4].min())<0 or probs.sum(1).max()>1+1e-13 or np.any(abs(z)>2*probs+1e-13):
        raise ValueError("invalid signed event")
    np.testing.assert_allclose(v[:,5],prior.J[c],atol=1e-13,rtol=0)
    if np.max(abs(z.sum(1)-v[:,3])-v[:,4])>2e-12:raise ValueError("opposite sign closure")
    error=0.
    if batch=="a":
        old=prior.read("a",l,c,i)["m"][:,0]
        error=float(np.max(abs(v[:,[0,1,2,3,5]]-old[:,[0,1,2,5,3]])))
        if error>2e-12:raise ValueError("training replay differs from the independent sign archive")
    return dict(meta=meta,batch=batch,m=v[:,None,:],replay_error=error)


def groups(batch,l):return [[read(batch,l,c,i) for i in range(6 if batch=="a" else 12)] for c in range(3)]


def run(binary,batch,workers):
    if not 1<=workers<=4:raise ValueError("at most four chains concurrently")
    def one(job):
        l,c,i=job;p=filename(batch,l,c,i);p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():read(batch,l,c,i);return
        result=subprocess.run([binary,*map(str,params(batch,l,c,i))],capture_output=True,check=True)
        with NamedTemporaryFile(dir=p.parent,delete=False) as f:
            tmp=Path(f.name);f.write(gzip.compress(result.stdout,mtime=0))
        tmp.replace(p);read(batch,l,c,i);print(batch,l,c,i,flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one,[(l,c,i) for i in range(6 if batch=="a" else 12) for l in (3,6) for c in range(3)]))


def freeze():
    results={}
    for l in SCALE:
        g=groups("a",l);means=np.array([[x["m"][:,0,11:].mean(axis=0) for x in group] for group in g]).mean(axis=1)
        scores=np.array([3,8,5])@means/16
        mask=[int(i) for i in range(1,5) if scores[i]>0] or [4]
        results[str(l)]=dict(mask=mask,training=scores.tolist(),class_training=means.tolist(),scale=SCALE[l],
                             maximum_replay_error=max(x["replay_error"] for group in g for x in group))
    p=DATA/"frozen.json";out=dict(design=DESIGN,by_box=results);s=json.dumps(out,indent=2)+"\n"
    if p.exists() and p.read_text()!=s:raise ValueError("frozen masks changed")
    if not p.exists():p.write_text(s)
    return out


def vectors(mask):
    z=np.zeros(len(COLS));p=np.zeros(len(COLS))
    for i in mask:z[11+i]=1;p[6+i]=1
    return z,p


def bound(est,z,boxes):
    a=.05/(5*boxes);mean=np.array(z["by_class"]);se=np.array(z["by_class_mc_se"])
    paths=est.log_se*t.ppf(1-a/2,est.pdf);radii=t.ppf(1-a,est.mc_df)*se
    ww=[prior.weights(est.logs+paths*np.array(s)) for s in product((-1,1),repeat=2)]
    low=min(float(w@(mean-radii)) for w in ww);upper=max(float(w@(mean+radii)) for w in ww)
    u_upper=max(float(w@prior.J) for w in ww)
    def allowed(delta):
        return min((1-delta)*float(w@(mean-radii))-delta*float(w@prior.J) for w in ww)>=0
    l,r=0.,1.
    if low>0:
        for _ in range(60):
            test=(l+r)/2
            if allowed(test):l=test
            else:r=test
    return dict(boxes=boxes,alpha_each=a,log_radii=paths.tolist(),class_radii=radii.tolist(),
                Z_lower=low,Z_upper_separately=upper,u_upper=u_upper,relative_loss_lower=l,
                H_early_over_center_lower=1/(1-l) if l<1 else None)


def delta_bound(est,vec,boxes):
    crit=t.ppf(1-.05/boxes,est.df)
    def lower(d):
        v=est.linear(0,(1-d)*vec,class_offset=-d*prior.J)
        return v["value"]-crit*v["se"]
    positive=lower(0.);l,r=0.,1.
    if positive>0:
        for _ in range(60):
            m=(l+r)/2
            if lower(m)>=0:l=m
            else:r=m
    return dict(boxes=boxes,student_quantile=crit,absolute_lower=positive,relative_lower=l)


def test(est,mask):
    z,p=vectors(mask);effect=est.linear(0,z);freq=est.linear(0,p)
    s,f=effect["value"],freq["value"]
    effect["ci95"]=[s+i*t.ppf(.975,est.df)*effect["se"] for i in (-1,1)]
    if f<=0:raise ValueError("empty held-out event")
    rate=.5+s/(4*f);se=est.linear(0,(z-s/f*p)/(4*f))["se"]
    return dict(mask=mask,Z=effect,frequency=freq,label_opposite_given_event=rate,conditional_se=se,
                working=bound(est,effect,1),joint=bound(est,effect,2),
                supplementary_delta=delta_bound(est,z,1),supplementary_delta_two_boxes=delta_bound(est,z,2),
                supplementary_delta_two_tests_two_boxes=delta_bound(est,z,4))


def analyze():
    frozen=freeze();out=dict(design=DESIGN,bins=BINS,boxes={});new=set();old=set();cal=set()
    for l in SCALE:
        key=str(l);mask=frozen["by_box"][key]["mask"];g=groups("b",l);r=prior.calibration(l)
        make=lambda groups:prior.SignedEstimator(l,groups,r);e=make(g)
        selected=test(e,mask);control=test(e,[3,4]);allbins=test(e,list(range(5)))
        z,_=vectors(mask);fixed,_=vectors([3,4])
        grp=lambda p:[[v for v in g0 if p(v)] for g0 in g]
        hot,cold=[make(grp(lambda v:int(v["meta"]["hot"])==n)) for n in (1,0)]
        half=make([[dict(v,m=np.array_split(v["m"],2)[1]-np.array_split(v["m"],2)[0]) for v in g0] for g0 in g])
        first,last=[make([g0[i:i+6] for g0 in g]) for i in (0,6)]
        diagnostics={}
        for name,vec in (("trained",z),("fixed",fixed)):
            diagnostics[name]=dict(hot_minus_cold=hot.linear(0,vec,other=cold),later_minus_earlier=half.linear(0,vec),
                chains_6_to_11_minus_first_six=last.linear(0,vec,other=first))
        train=groups("a",l)
        out["boxes"][key]=dict(weights=e.w.tolist(),u=e.u,se_u=e.se_u,df=e.df,trained=selected,
            fixed=control,all_opposite=allbins,bins=[test(e,[i]) for i in range(5)],
            paired_trained_minus_fixed=e.linear(0,z-fixed),diagnostics=diagnostics,
            training_descriptive=test(make(train),mask),training_fixed_descriptive=test(make(train),[3,4]),
            ties=e.linear(0,np.eye(len(COLS))[4]),
            frozen=frozen["by_box"][key],validation_chain_means=[dict(seed=int(v["meta"]["seed"]),seam=c,
              values=v["m"][:,0].mean(axis=0).tolist()) for c,g0 in enumerate(g) for v in g0])
        for g0 in g:new.update(int(v["meta"]["seed"]) for v in g0)
        for g0 in train:old.update(int(v["meta"]["seed"]) for v in g0)
        for path in r["paths"]:cal.update(int(v["seed"]) for v in path["per_chain"])
    earlier=json.loads((prior.DATA/"summary.json").read_text())
    oldall=set(earlier["new_seeds"])|set(earlier["replayed_seeds"])
    if len(old)!=36 or len(new)!=72 or not old<=oldall or new&(oldall|cal):raise ValueError("stream reuse")
    out.update(training_seeds=sorted(old),validation_seeds=sorted(new),columns=COLS)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=["all","run","freeze","analyze"]);parser.add_argument("batch",nargs="?",choices=["a","b"])
    parser.add_argument("--workers",type=int,default=4);parser.add_argument("--binary",default="/tmp/ym-odd-pair-witness")
    parser.add_argument("--data",type=Path,default=DATA);a=parser.parse_args();DATA=a.data.resolve()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if a.task=="run":
        if a.batch=="b" and not (DATA/"frozen.json").exists():raise ValueError("freeze first")
        run(a.binary,a.batch,a.workers)
    elif a.task=="all":run(a.binary,"a",a.workers);freeze();run(a.binary,"b",a.workers)
    elif a.task=="freeze":freeze()
    else:(DATA/"summary.json").write_text(json.dumps(analyze(),indent=2)+"\n")
