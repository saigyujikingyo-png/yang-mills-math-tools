"""A fixed one-dimensional projection of the true four-layer central Wilson posterior."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student
if __package__:
    from .mixed_slice_measure import Estimator
else:
    from mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_center_score_data"
DESIGN="0b0f8785e4ddf922951839898154ef143f8d7b982713ab2e79166e035947d69b"
BASE={"a":24612651926,"b":25947388152}
SCALE=1e6


def seed(batch,c,i):
    return BASE[batch]+20000018*c+104729*i


def read(batch,c,i):
    path=DATA/batch/f"seam{c}-chain{i:02d}.txt.gz"
    with gzip.open(path,"rt") as stream:
        parts=stream.readline().split()[1:];meta=dict(zip(parts[::2],parts[1::2]))
        data=np.loadtxt(stream,ndmin=2)
    expected=dict(L=6,N=4,b=2,side=2,shift=2,alpha=.4,steps=4,beta=2.510363,
                  warm=4096 if batch=="a" else 8192,count=32768,stride=4,block=16,
                  seed=seed(batch,c,i),hot=i%2)
    expected["class"]=c
    if any(float(meta[k])!=x for k,x in expected.items()):raise ValueError("incompatible archive "+str(path))
    if (data.shape!=(512,4) or not np.array_equal(data[:,0],64*np.arange(1,513))
            or not np.isfinite(data).all() or np.any(np.abs(data[:,1])>1.)
            or np.any(data[:,2:]<0) or np.any(data[:,3]<data[:,2]**2-1e-22)):
        raise ValueError("invalid centered moment archive "+str(path))
    return dict(m=data[:,None,2:]*[SCALE,SCALE**2],p=data[:,1],batch=batch,meta=meta)


def collect(batches=("a","b")):
    return [[read(batch,c,i) for batch in batches for i in range(6)] for c in range(3)]


def run(batch,binary,workers):
    folder=DATA/batch;folder.mkdir(parents=True,exist_ok=True)
    def worker(job):
        c,i=job
        path=folder/f"seam{c}-chain{i:02d}.txt.gz"
        if path.exists():read(batch,c,i);return
        start=time.monotonic()
        cmd=[binary,c,4096 if batch=="a" else 8192,32768,4,16,seed(batch,c,i)]
        result=subprocess.run(list(map(str,cmd)),capture_output=True,check=True)
        with tempfile.NamedTemporaryFile(dir=folder,delete=False,suffix=".tmp") as stream:
            tmp=Path(stream.name);stream.write(gzip.compress(result.stdout,mtime=0))
        tmp.replace(path)
        print(batch,path.name,f"{time.monotonic()-start:.1f}s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(worker,[(c,i) for i in range(6) for c in range(3)]))


KEYS=("u","short_y","short_y2","signed_y","long_y","difference_of_sign_classes",
      "cov_sign_y","a","d","G","score_projection","tilt_projection","known_covariance")


def moments(point):
    means=point[:6].reshape(3,2)
    x,z=np.exp(point[6:8])
    w=np.array([1,2*x,x*z])/(1+2*x+x*z)
    u=1-2*w[1];mean,second=w@means
    signed=(w*np.array([1,-1,1]))@means[:,0]
    positive=(means[0,0]+x*z*means[2,0])/(1+x*z)
    separation=positive-means[1,0]
    cov=2*w[1]*(1-w[1])*separation
    a=cov/u;d=point[8]-mean;variance=second-mean**2
    return np.array([u,mean,second,signed,point[8],separation,cov,a,d,variance,
                     a*a/variance,d*d/variance,a*d/variance])


def point_and_grad(est,aux):
    point=np.r_[est.mean[:,0].ravel(),aux]
    values=moments(point)
    grad=np.column_stack([moments(point+1j*1e-24*v).imag/1e-24 for v in np.eye(9)])
    return values,grad


def direct_var(est,c,gradient):
    return max(0.,float(np.einsum("i,kij,j->k",gradient,est.cov[c][:,0],gradient).max()))


def estimates(first,aux,ext_se,second=None,joint=None):
    values,g=point_and_grad(first,aux)
    if second is not None:
        values2,g2=point_and_grad(second,aux)
    result={}
    for i,key in enumerate(KEYS):
        d1=g[i];value=float(values[i])
        if second is None:
            mc=sum(direct_var(first,c,d1[2*c:2*c+2]) for c in range(3))
            ext=d1[6:]
        else:
            d2=g2[i];value=float(values2[i]-values[i]);ext=d2[6:]-d1[6:]
            mc=0.
            for c in range(3):
                v1=d1[2*c:2*c+2];v2=d2[2*c:2*c+2]
                if joint is None:mc+=direct_var(first,c,v1)+direct_var(second,c,v2)
                else:mc+=direct_var(joint,c,np.r_[-v1,v2])
        short_ratio=float(np.linalg.norm(ext[:2]*ext_se[:2]))
        long=float(abs(ext[-1])*ext_se[-1])
        result[key]=dict(value=value,se=math.hypot(math.sqrt(mc),short_ratio,long),
                         short_mc_se=math.sqrt(mc),short_ratio_se=short_ratio,long_se=long)
    return result


def signed_product(x,y):
    terms=[a*b for a,b in itertools.product(x,y)]
    return [min(terms),max(terms)]


def projections(a,d,g):
    def absrange(interval):
        lo,hi=interval
        return [0. if lo<=0<=hi else min(abs(lo),abs(hi)),max(abs(lo),abs(hi))]
    if g[0]<=0:return None
    def bound(v):
        low,high=absrange(v)
        return [low**2/g[1],high**2/g[0]]
    return dict(a=a,d=d,G=g,score_projection=bound(a),tilt_projection=bound(d),
                known_covariance=signed_product(signed_product(a,d),[1/g[1],1/g[0]]))


def primitive_box(est,aux,ext_se,long_df):
    # Nine primitive two-sided intervals. Preserve the exact cancellation of
    # common signed/unsigned weights, and the positive denominator u.
    t=student.ppf(1-.05/18,est.mc_df)
    delta=np.array([[t*math.sqrt(direct_var(est,c,v)) for v in np.eye(2)] for c in range(3)])
    lo=est.mean[:,0]-delta;hi=est.mean[:,0]+delta
    q=student.ppf(1-.05/18,est.df)
    x=np.exp(aux[0]+ext_se[0]*np.array([-q,q]))
    z=np.exp(aux[1]+ext_se[1]*np.array([-q,q]))
    t_long=student.ppf(1-.05/18,long_df)
    long=aux[2]+ext_se[2]*np.array([-t_long,t_long])
    def mixture(p):return (p[0]+2*p[3]*p[1]+p[3]*p[4]*p[2])/(1+2*p[3]+p[3]*p[4])
    def ranges(j):
        # The positive mixture increases with each class mean and is separately
        # linear-fractional in x,z so its extrema are among these corners.
        return [min(mixture([*lo[:,j],xx,zz]) for xx,zz in itertools.product(x,z)),
                max(mixture([*hi[:,j],xx,zz]) for xx,zz in itertools.product(x,z))]
    mean,second=ranges(0),ranges(1)
    u=[1-4*x[1]/(1+2*x[1]+x[1]*z[0]),1-4*x[0]/(1+2*x[0]+x[0]*z[1])]
    if min(u)<=0:return dict(u=u,projections=None)
    positive=[]
    for y in (x[0]*z[0],x[1]*z[1]):
        for vals in (lo,hi):positive.append((vals[0,0]+y*vals[2,0])/(1+y))
    sep=[min(positive)-hi[1,0],max(positive)-lo[1,0]]
    a=signed_product(sep,[(1-u[1]**2)/(2*u[1]),(1-u[0]**2)/(2*u[0])])
    d=[long[0]-mean[1],long[1]-mean[0]]
    g=[second[0]-max(v*v for v in mean),second[1]-(0 if mean[0]<=0<=mean[1] else min(v*v for v in mean))]
    return dict(u=u,short_y=mean,long_y=long.tolist(),difference_of_sign_classes=sep,projections=projections(a,d,g))


def weight_free(est,long_row,long_direct_df):
    # 0 < R_x,R_xy <=1 by positive paths and the positive transfer trace.
    # Use this box separately at both lengths, without numerical BAR inputs.
    short=est.mean[:,0]
    short_se=np.array([[math.sqrt(direct_var(est,c,v)) for v in np.eye(2)] for c in range(3)])
    long=SCALE*np.array(long_row["by_class"])
    long_se=SCALE*np.array(long_row["by_class_mc_se"])
    def corners(f):
        return [(f[0]+2*x*f[1]+y*f[2])/(1+2*x+y) for x,y in itertools.product((0.,1.),repeat=2)]
    def bound(tails):
        q=student.ppf(1-.05/(2*tails),est.mc_df) if tails else 0.
        q_long=student.ppf(1-.05/(2*tails),long_direct_df) if tails else 0.
        lo,hi=short-q*short_se,short+q*short_se
        sep=min(lo[0,0],(lo[0,0]+lo[2,0])/2)-hi[1,0]
        min_mean=min(corners(lo[:,0]));d_upper=max(corners(long+q_long*long_se))-min_mean
        out=dict(sign_class_separation_lower=sep,d_upper=d_upper)
        if tails!=6:
            g_upper=max(corners(hi[:,1]))-max(0.,min_mean)**2
            out.update(G_upper=g_upper,tilt_projection_lower=max(0.,-d_upper)**2/g_upper)
        return out
    return dict(short_direct_se=short_se.tolist(),long_by_class=long.tolist(),long_direct_se=long_se.tolist(),
                point=bound(0),six_moment_box=bound(6),nine_moment_box=bound(9))


def analyse():
    ratio=json.loads((ROOT/"mixed_wilson_measure_data"/"refine-t4.json").read_text())
    long_ratio=json.loads((ROOT/"mixed_wilson_measure_data"/"refine-t6.json").read_text())
    long=json.loads((ROOT/"mixed_slice_smearing_data"/"summary6.json").read_text())
    long_row=long["features"]["ape"]["G"]
    aux=np.array([*[p["log_ratio"] for p in ratio["paths"]],SCALE*long_row["value"]])
    ext_se=np.array([*[p["se_working"] for p in ratio["paths"]],SCALE*long_row["se"]])
    all_paths=[{int(row["seed"]) for row in p["per_chain"]} for r in (ratio,long_ratio) for p in r["paths"]]
    all_paths.extend([{int(z["seed"]) for stream in long["streams"].values() for z in stream},
                      {seed(batch,c,i) for c in range(3) for i in range(6) for batch in BASE}])
    if any(a&b for a,b in itertools.combinations(all_paths,2)):raise ValueError("dependent data sources")
    raw=collect();est=Estimator(6,raw,ratio)
    rows=estimates(est,aux,ext_se)
    if abs(rows["a"]["value"]-(rows["signed_y"]["value"]/est.u-rows["short_y"]["value"]))>1e-12:
        raise AssertionError("signed score normalization")
    a,d,g=[rows[k]["value"] for k in ("a","d","G")]
    if abs(rows["known_covariance"]["value"]**2-rows["score_projection"]["value"]*rows["tilt_projection"]["value"])>1e-14:
        raise AssertionError("one-dimensional projected covariance")
    critical=student.ppf(1-.05/6,est.df)
    box=[]
    for k in ("a","d","G"):
        r=rows[k];box.append([r["value"]-critical*r["se"],r["value"]+critical*r["se"]])
    out=dict(L=6,N_short=4,N_long=6,b=2,beta=2.510363,feature="Y=10^6 h_APE^2",scale=SCALE,df=est.df,
             short_weights=est.w.tolist(),rows=rows,raw_short_by_class=est.mean[:,0].tolist(),
             simultaneous_projection_box=projections(*box),primitive_box=primitive_box(est,aux,ext_se,long["df"]),
             design_sha256=DESIGN,archive_long_y={"value":aux[2],"se":ext_se[2],
             "ratio_se":SCALE*long_row["ratio_se"],"mc_se":SCALE*long_row["mc_se"]})
    out["partition_free"]=weight_free(est,long_row,min(len(z) for z in long["streams"].values())-1)
    p=rows["known_covariance"]
    out["cauchy_improvement"]=dict(value=max(0.,-2*p["value"]),se=2*p["se"],
             joint_box_lcb=max(0.,-2*out["simultaneous_projection_box"]["known_covariance"][1]),
             primitive_box_lcb=max(0.,-2*out["primitive_box"]["projections"]["known_covariance"][1]))
    def comparison(raw1,raw2,joint=None):
        first,second=[Estimator(6,z,ratio) for z in (raw1,raw2)]
        return dict(first=estimates(first,aux,ext_se),second=estimates(second,aux,ext_se),
                    difference=estimates(first,aux,ext_se,second,joint))
    for key,predicate in (("batches",lambda z:z["batch"]=="b"),("starts",lambda z:int(z["meta"]["hot"]))):
        subsets=[[[z for z in strata if predicate(z)==bit] for strata in raw] for bit in (0,1)]
        out[key]=comparison(*subsets)
    halves=[[],[]];paired=[]
    for strata in raw:
        for group in [*halves,paired]:group.append([])
        for z in strata:
            h=len(z["m"])//2;left=z["m"][:h];right=z["m"][-h:]
            for group,m in zip([*halves,paired],[left,right,np.concatenate((left,right),axis=-1)]):
                group[-1].append(dict(z,m=m))
    out["halves"]=comparison(*halves,Estimator(6,paired,ratio))
    out["streams"]=[[dict(seed=int(z["meta"]["seed"]),batch=z["batch"],hot=int(z["meta"]["hot"]),
                          plaquette=float(z["p"].mean()),scaled_moments=z["m"][:,0].mean(axis=0).tolist())
                     for z in strata] for strata in raw]
    (DATA/"summary.json").write_text(json.dumps(out,indent=2)+"\n")
    for k,r in rows.items():print(k,r["value"],r["se"])
    print("joint",out["simultaneous_projection_box"])
    print("primitive",out["primitive_box"])


def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="mode",required=True)
    r=sub.add_parser("run");r.add_argument("batch",choices=BASE);r.add_argument("--workers",type=int,default=6)
    r.add_argument("--binary",default="/tmp/ym-center-score")
    sub.add_parser("analyse")
    args=p.parse_args()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if args.mode=="run":run(args.batch,args.binary,args.workers)
    else:analyse()


if __name__=="__main__":main()
