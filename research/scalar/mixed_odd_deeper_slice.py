"""Equal center thickness at increasing reference distance on a 6^3 SU(2) torus."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student

from .mixed_odd_last_disagreement import read as old_read


ROOT = Path(__file__).resolve().parent
DATA = ROOT/"mixed_odd_deeper_slice_data"
NNEW, CHAINS, COUNT = (8, 10), 8, 16384
BASE = {"a":5127443390990, "b":5439963370990}
WARM = {"a":4096, "b":8192}
SEAMS = ("00", "10", "11")
MASS_PLUS = np.array([1., .125, .8])
SIGN = 2*MASS_PLUS-1
TSTAMP = 128
TAIL = .05/32
FIELDS = ("w0","w1","w2","p0","p1","p2","theta","plaquette")
PATTERNS = ("w00","w10","w01","w11","p00","p10","p01","p11")


def serial(value):
    if isinstance(value, (np.ndarray,np.generic)):
        return value.tolist()
    raise TypeError(type(value).__name__)


def save(name, obj):
    dest = DATA/name
    temp = dest.with_suffix(".partial")
    temp.write_text(json.dumps(obj, default=serial, indent=2, allow_nan=False)+"\n")
    temp.replace(dest)


def seed(n, c, batch, i):
    return BASE[batch]+30000460*(n-8)+40001072*c+104729*i


def chainpath(n,c,batch,i):
    return DATA/f"n{n}-{batch}"/f"seam{SEAMS[c]}-chain{i:02}.txt.gz"


def read(n,c,batch,i):
    with gzip.open(chainpath(n,c,batch,i),"rt") as f:
        hdr=f.readline().split()[1:]
        metadata=dict(zip(hdr[::2],map(float,hdr[1::2])))
        assert metadata==dict(L=6,N=n,beta=2.510363,seam=c,warm=WARM[batch],
                              count=COUNT,stride=8,block=16,chain=i,seed=seed(n,c,batch,i),hot=i%2)
        assert f.readline().split()==["#","sweep","plaquette",*PATTERNS]
        d=np.loadtxt(f)
    assert d.shape==(COUNT//TSTAMP,10) and np.all(np.isfinite(d))
    np.testing.assert_array_equal(d[:,0], np.arange(TSTAMP,COUNT+1,TSTAMP))
    w=d[:,2:6];p=d[:,6:]
    np.testing.assert_allclose(w.sum(axis=1),SIGN[c],rtol=0.,atol=2e-14)
    np.testing.assert_allclose(p.sum(axis=1),1.,rtol=0.,atol=2e-14)
    assert np.min(p-np.abs(w))>=-2e-15 and np.max(np.abs(d[:,1]))<=1
    return d[:,1:]


def run(binary, workers):
    if workers not in range(1,5):
        raise ValueError("one to four workers")
    for n, batch in product(NNEW, BASE):
        (DATA/f"n{n}-{batch}").mkdir(exist_ok=True)
    start=monotonic()
    def sample(key):
        n,c,batch,i=key
        dest=chainpath(*key)
        if dest.exists():
            read(*key)
            return
        args=[n,c,WARM[batch],COUNT,i,seed(*key)]
        output=subprocess.check_output([binary,*map(str,args)])
        tmp=dest.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(output,mtime=0))
        tmp.replace(dest)
        read(*key)
        print(f"{n} {c} {batch} {i} elapsed {monotonic()-start:.1f}s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(sample,[(n,c,batch,i) for i in range(CHAINS) for c in range(3)
                              for n in NNEW for batch in BASE]))


def estimate(data, tstamp):
    cm=data.mean(axis=1)
    n,rows,ncol=data.shape
    cc=np.cov(cm,rowvar=False,ddof=1).reshape(ncol,ncol)/n
    panels={}
    widths=(64,128,256,1024,4096) if tstamp==64 else (256,1024,4096)
    for width in widths:
        length=width//tstamp
        if rows%length or rows//length<2:
            continue
        panel=data.reshape(n,-1,length,ncol).mean(axis=2)
        paneln=panel.shape[1]
        matrices=[np.cov(row,rowvar=False,ddof=1).reshape(ncol,ncol) for row in panel]
        panels[str(width)]=np.sum(matrices,axis=0)/(paneln*n*n)
    var=np.maximum.reduce([mat.diagonal() for mat in [cc,*panels.values()]])
    return dict(mean=cm.mean(axis=0),se=np.sqrt(np.maximum(0.,var)),df=n-1,
                covariance_chain=cc,covariance_by_block_sweeps=panels,chain_means=cm)


def diagnostics(a,b):
    diff=a["mean"]-b["mean"];s=np.hypot(a["se"],b["se"])
    return dict(difference=diff,se=s,z=np.divide(diff,s,out=np.zeros_like(s),where=s>1e-17))


def moments(raw,c,old=False):
    if old:
        w0,w1,w2,p0,p1,p2=raw.transpose(2,0,1)
        pbar=np.zeros_like(w0)    # old reads contain no plaquette
    else:
        pbar,w0,w1,wlast,wboth,p0,p1,plast,pboth=raw.transpose(2,0,1)
        w2=wlast+wboth;p2=plast+pboth
    a=MASS_PLUS[c]
    theta=(SIGN[c]*p1-w1)/(2*a*(1-a)) if c else np.zeros_like(p1)
    return np.stack([w0,w1,w2,p0,p1,p2,theta,pbar],axis=-1)


def pack(x,tstamp,hot):
    obj=estimate(x,tstamp);h=x.shape[1]//2
    pairs=x[:,h:].mean(axis=1)-x[:,:h].mean(axis=1)
    delta=pairs.mean(axis=0);se=pairs.std(ddof=1,axis=0)/np.sqrt(len(pairs))
    obj["late_minus_early"]=dict(difference=delta,se=se,z=np.divide(delta,se,out=np.zeros_like(se),where=se>1e-17))
    obj["hot_minus_cold"]=diagnostics(estimate(x[hot],tstamp),estimate(x[~hot],tstamp))
    return obj


def summarize():
    result=dict(fields=FIELDS,patterns=PATTERNS,seams=SEAMS,tail=TAIL,by_period={})
    for n in (6,*NNEW):
        groups={"combined":{"by_seam":{}},"batches":{k:{"by_seam":{}} for k in BASE}}
        for c,name in enumerate(SEAMS):
            arrays=[];raws=[];starts=[];bs=[]
            for batch in BASE:
                if n==6:
                    raw=np.array([old_read(c,i,batch=="b") for i in range(16)])
                    hot=np.array([(17300473117+1000076*c+104729*i)%2==1 for i in range(16)])
                    stamp=64
                else:
                    raw=np.array([read(n,c,batch,i) for i in range(CHAINS)])
                    hot=np.array([i%2 for i in range(CHAINS)],dtype=bool)
                    raws.append(raw[:,:,1:])
                    stamp=TSTAMP
                vals=moments(raw,c,n==6)
                obj=pack(vals,stamp,hot)
                if n!=6:
                    obj["pattern_statistics"]=estimate(raw[:,:,1:],stamp)
                obj["plaquette_available"]=n!=6;obj["theta_available"]=c!=0
                groups["batches"][batch]["by_seam"][name]=obj
                arrays.append(vals);starts.append(hot);bs.append(obj)
            if n==6:
                combined=dict(bs[1])  # preregistered old independent confirmation only
            else:
                combined=pack(np.concatenate(arrays),TSTAMP,np.concatenate(starts))
                combined["pattern_statistics"]=estimate(np.concatenate(raws),TSTAMP)
            combined["plaquette_available"]=n!=6;combined["theta_available"]=c!=0
            combined["b_minus_a"]=diagnostics(bs[1],bs[0])
            groups["combined"]["by_seam"][name]=combined
        result["by_period"][str(n)]=groups
    save("summary.json",result)
    return result


def ratio_input(path,tail=TAIL):
    raw=json.loads(path.read_text())
    if "log_ratios" in raw and "log_covariance" in raw and "df_by_path" in raw:
        means=np.asarray(raw["log_ratios"])
        se=np.sqrt(np.diag(raw["log_covariance"]))
        dfs=np.asarray(raw["df_by_path"])
    else:
        paths=raw["paths"]
        means=np.array([p["log_ratio"] for p in paths])
        se=np.array([max(p["se_working"],*p.get("se_by_block_sweeps",{"main":0.}).values()) for p in paths])
        dfs=np.array([len(p["per_chain"])-1 for p in paths])
    assert means.shape==se.shape==dfs.shape==(2,) and np.all(dfs>=1)
    q=student.ppf(1-tail,dfs)*se
    box=np.exp(np.stack([means-q,means+q],axis=1))
    result=dict(path=str(path),means=means,se=se,df=dfs,box=box)
    if "separate_batches" in raw:
        result["batch_welch_p"]=np.array([p["batch_welch_p"] for p in raw["paths"]])
        sensitivity=box.copy()
        for j,prob in enumerate(result["batch_welch_p"]):
            if prob>=.05:
                continue
            bands=[]
            for lot in raw["separate_batches"][j]:
                s=max(lot["se_working"],*lot.get("se_by_block_sweeps",{"main":0.}).values())
                delta=student.ppf(1-tail,len(lot["per_chain"])-1)*s
                bands.append(np.exp(lot["log_ratio"]+np.array([-delta,delta])))
            sensitivity[j]=[min(row[0] for row in bands),max(row[1] for row in bands)]
        result["batch_sensitivity_box"]=sensitivity
    return result


K=np.arange(4)
ONE=np.ones(4)
AXIS=1-K/2.
DIAG=1-K+3*K*(K-1)/8.
BODY=(-.5)**K


def momentum_vertices(ratio=None, extra=(), allow_empty=False):
    # k=0,...,3 nontrivial translation characters. Cubic signed-permutation
    # invariance makes the four occupation probabilities sufficient here.
    rows=[*np.eye(4),AXIS,DIAG,BODY,*extra]
    if ratio is not None:
        (xl,xh),(dl,dh)=ratio["box"]
        rows.extend([AXIS-xl*ONE,xh*ONE-AXIS,DIAG-dl*AXIS,dh*AXIS-DIAG])
    rows=np.array(rows);m=[]
    for active in combinations(rows,3):
        eq=np.vstack([ONE,*active])
        if np.linalg.matrix_rank(eq)<4:
            continue
        p=np.linalg.solve(eq,[1.,0.,0.,0.])
        if (rows@p).min()>=-1e-10 and not any(np.max(abs(y-p))<1e-9 for y in m):
            m.append(p)
    if not m and not allow_empty:
        raise ValueError("empty physical region for supplied partition means and errors")
    return np.array(m).reshape(-1,4)


def physical_inputs(period,tail=TAIL):
    laws=period["combined"]["by_seam"]
    means=np.array([laws[c]["mean"] for c in SEAMS])
    ses=np.array([laws[c]["se"] for c in SEAMS])
    dfs=np.array([laws[c]["df"] for c in SEAMS])
    radius=student.ppf(1-tail,dfs)[:,None]*ses
    wlo,whi=means[:,1]-radius[:,1],means[:,1]+radius[:,1]
    theta=np.c_[means[:,6]-radius[:,6],means[:,6]+radius[:,6]]
    # Within either mixed class, E(Sigma 1_{event}) and theta determine both
    # conditional sign rates linearly. Give the full shared 16-component event.
    rate_intervals=[]
    for j,(a,s) in enumerate(zip(MASS_PLUS,SIGN)):
        if j==0:
            rate_intervals.append([[wlo[j],whi[j]],[0.,0.]])
            continue
        corners=list(product([wlo[j],whi[j]],theta[j]))
        intervals=[]
        for coefficient in (1-a,a):
            values=[(w+coefficient*v)/s for w,v in corners]
            intervals.append([max(0.,min(values)),min(1.,max(values))])
        rate_intervals.append(intervals)
    return wlo,whi,theta,np.asarray(rate_intervals)


def optimized(period, ratio, tail=TAIL):
    wlo,whi,theta,rates=physical_inputs(period,tail)
    vertices=momentum_vertices(ratio)
    x=np.maximum(0.,vertices@AXIS);y=np.maximum(0.,vertices@DIAG)
    raw=np.column_stack([np.full_like(x,3.),8*x,5*y])
    weight=raw/raw.sum(axis=1,keepdims=True)
    u=np.maximum(0.,weight@SIGN)
    lo,hi=weight@wlo,weight@whi
    def relative(v):
        a=np.maximum(0.,-2*v)
        return np.divide(a,u+a,out=np.zeros_like(a),where=u+a>1e-12)
    pl=raw*MASS_PLUS;mi=raw*(1-MASS_PLUS)
    poslo=(pl@rates[:,0,0])/pl.sum(axis=1)
    poshi=(pl@rates[:,0,1])/pl.sum(axis=1)
    ok=mi.sum(axis=1)>1e-9
    neglo=(mi[ok]@rates[:,1,0])/mi[ok].sum(axis=1)
    neghi=(mi[ok]@rates[:,1,1])/mi[ok].sum(axis=1)
    # If a physical vertex has zero negative-tag mass the ratio is undefined
    # there. Limits along segments are bounded by the nonzero vertices.
    dw=np.array([min(neglo)-max(poshi),max(neghi)-min(poslo)])
    # Negative first-bin population is guaranteed if a separate bound puts u
    # below the least u at which the observed upper bound on that box reaches 0.
    sign_row=3*whi[0]*ONE+8*whi[1]*AXIS+5*whi[2]*DIAG
    nonnegative=momentum_vertices(ratio,extra=[sign_row],allow_empty=True)
    critical=None
    if len(nonnegative):
        sx,sy=nonnegative@AXIS,nonnegative@DIAG
        critical=max(0.,np.min(3*(1-2*sx+sy)/(3+8*sx+5*sy)))
    return dict(momentum_vertices=vertices, signed_first_bin=[min(lo),max(hi)],
                signed_witness=[-2*max(hi),-2*min(lo)],u=[min(u),max(u)],
                w_minus_u_over_four=[min(lo-u/4),max(hi-u/4)],
                envelope_abs_witness_lower=max(0.,-2*max(hi)),
                envelope_rel_witness_lower=min(relative(hi)),
                minimum_u_allowing_nonnegative_first_bin=critical,
                class_rate_boxes=rates, theta_axis_diag=theta[1:],positive_label_rate=[min(poslo),max(poshi)],
                negative_label_rate=[min(neglo),max(neghi)],global_label_rate_difference_conservative=dw)


def bounds(obs,cal):
    result=dict(tail=TAIL,seams=SEAMS,by_period={})
    for n in (6,8,10):
        period=obs["by_period"][str(n)]
        _,_,theta,_=physical_inputs(period)
        new=dict(theta_axis_diag=theta[1:],
                 combined_means=[period["combined"]["by_seam"][s]["mean"][6] for s in SEAMS[1:]])
        if n in NNEW:
            new["uncalibrated"]=optimized(period,None)
            if n in cal:
                ratio=ratio_input(cal[n]);new["partition"]=ratio
                new["calibrated"]=optimized(period,ratio)
                if "batch_sensitivity_box" in ratio and np.any(ratio["batch_welch_p"]<.05):
                    new["calibrated_batch_sensitivity"]=optimized(period,{"box":ratio["batch_sensitivity_box"]})
        result["by_period"][str(n)]=new
    for (a,b) in [(6,8),(8,10),(6,10)]:
        aa=result["by_period"][str(a)]["theta_axis_diag"]
        bb=result["by_period"][str(b)]["theta_axis_diag"]
        result[f"theta_{a}_minus_{b}"]=np.stack([aa[:,0]-bb[:,1],aa[:,1]-bb[:,0]],axis=1)
    # Secondary homogeneous comparison adds the three recorded 6-step signed
    # stratum means to the original sixteen primitive quantities.
    secondary_tail=.05/38
    secondary={"tail":secondary_tail,"uncalibrated":{}}
    for n in (6,8,10):
        secondary["uncalibrated"][str(n)]=optimized(obs["by_period"][str(n)],None,secondary_tail)
    if cal:
        secondary["partition_boxes"]={str(n):ratio_input(path,secondary_tail)["box"] for n,path in cal.items()}
    result["secondary_19"]=secondary
    if len(cal)==2:
        save("joint-bounds.json",result)
    elif cal:
        save("bounds-n"+str(next(iter(cal)))+".json",result)
    else:
        save("bounds-no-calibration.json",result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",metavar="BINARY")
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--cal8",type=Path)
    parser.add_argument("--cal10",type=Path)
    args=parser.parse_args()
    if args.run:
        run(args.run,args.workers)
    obs=summarize()
    result=bounds(obs,{n:path for n,path in ((8,args.cal8),(10,args.cal10)) if path})
    for n,group in obs["by_period"].items():
        for code,row in group["combined"]["by_seam"].items():
            print(n,code,"w1, theta",row["mean"][[1,6]],"se",row["se"][[1,6]])
        interval=result["by_period"][n]
        print("simultaneous theta intervals",interval["theta_axis_diag"])
        if "calibrated" in interval:
            print("calibrated first signed bin",interval["calibrated"]["signed_first_bin"])
