"""One preregistered four-corner APE witness on the 5^4 SU(2) Wilson torus."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student
ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_volume_witness_data"
DESIGN="7744a38caf0d2d868aa545e7de9956489149e032bb101f01348f9f26af27c5e5"
BASE={"pilot":30211104728,"a":31432751062,"b":32706148228}
UNIT=np.eye(4)


def params(batch):
    return (2048,24576,8) if batch=="pilot" else (4096 if batch=="a" else 8192,98304,16)


def seed(batch,c,i):
    return BASE[batch]+20000018*c+104729*i


def read(batch,c,i):
    path=DATA/batch/f"seam{c}-chain{i:02d}.txt.gz"
    with gzip.open(path,"rt") as f:
        parts=f.readline().split()[1:];meta=dict(zip(parts[::2],parts[1::2]));data=np.loadtxt(f,ndmin=2)
    warm,count,block=params(batch)
    expected=dict(L=5,N=5,beta=2.299188,shift=1,side=1,b=2,alpha=.4,steps=1,
                  warm=warm,count=count,stride=4,block=block,seed=seed(batch,c,i),hot=i%2)
    expected["class"]=c
    if any(float(meta[k])!=v for k,v in expected.items()):raise ValueError("wrong ensemble "+str(path))
    if (data.shape!=(count//(4*block),6) or not np.isfinite(data).all()
            or not np.array_equal(data[:,0],4*block*np.arange(1,len(data)+1))
            or np.any(np.abs(data[:,1])>1)):raise ValueError("invalid archive "+str(path))
    m,g,v,m2=data[:,2:].T
    if ((c!=1 and np.any(v)) or np.any(m*m>g+1e-12) or np.any(v*v>4*m2+1e-12)
            or np.any(m2>4*g+1e-12) or np.any(m2<0) or np.any(g<0)
            or (c==1 and np.max(np.abs(v-4*m))>1e-13)):
        raise ValueError("invalid four-corner moments")
    return dict(meta=meta,p=data[:,1],m=data[:,None,2:],batch=batch)


def collect(batches):
    return [[read(batch,c,i) for batch in batches for i in range(6)] for c in range(3)]


def freeze():
    raw=collect(["pilot"])
    by=np.array([[z["m"][:,0].mean(axis=0) for z in strata] for strata in raw]).mean(axis=1)
    m,g,v,m2=np.array([.25,.5,.25])@by
    out=dict(alpha=m/g,eta=v/m2,by_class=by.tolist(),class_weights=[.25,.5,.25],design=DESIGN)
    path=DATA/"frozen.json";serialized=json.dumps(out,indent=2)+"\n"
    if path.exists() and path.read_text()!=serialized:raise ValueError("pilot coefficients changed")
    if not path.exists():path.write_text(serialized)
    print("frozen",out,flush=True)


def run(batch,binary):
    if batch!="pilot" and not (DATA/"frozen.json").exists():raise ValueError("independent freeze required")
    folder=DATA/batch;folder.mkdir(parents=True,exist_ok=True)
    warm,count,block=params(batch)
    def worker(job):
        c,i=job;path=folder/f"seam{c}-chain{i:02d}.txt.gz"
        if path.exists():read(batch,c,i);return
        start=time.monotonic()
        result=subprocess.run(list(map(str,[binary,c,warm,count,4,block,seed(batch,c,i)])),capture_output=True,check=True)
        with tempfile.NamedTemporaryFile(dir=folder,delete=False,suffix=".tmp") as stream:
            tmp=Path(stream.name);stream.write(gzip.compress(result.stdout,mtime=0))
        tmp.replace(path);print(batch,path.name,f"{time.monotonic()-start:.1f}s",flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(worker,[(c,i) for i in range(6) for c in range(3)]))


class Sample:
    def __init__(self,chains):
        self.mean=[];self.cov=[];self.df=min(len(g) for g in chains)-1
        for strata in chains:
            arr=np.stack([z["m"][:,0] for z in strata])
            m,n,k=arr.shape
            self.mean.append(arr.mean(axis=(0,1)))
            size=int(strata[0]["meta"]["stride"])*int(strata[0]["meta"]["block"])
            groups=[arr.mean(axis=1)]
            for h in (256,1024,4096):
                width=max(1,h//size)
                if n//width>=3:groups.append(arr[:,:n//width*width].reshape(-1,width,k).mean(axis=1))
            cov=[]
            for values in groups:
                err=values-values.mean(axis=0)
                cov.append(err.T@err/((len(err)-1)*len(err)))
            self.cov.append(np.stack(cov))
        self.mean=np.stack(self.mean)
    def variance(self,c,coeff):
        return max(0.,float(np.einsum("i,kij,j->k",coeff,self.cov[c],coeff).max()))
    def ses(self):
        return np.array([[math.sqrt(self.variance(c,v)) for v in UNIT] for c in range(3)])


def partition_source(path):
    obj=json.loads(path.read_text())
    if (obj["L"],obj["N"],obj["beta"],obj["shift"])!=(5,5,2.299188,1):
        raise ValueError("unmatched calibration")
    logs=obj["log_ratios"]
    if isinstance(logs,dict):logs=list(logs.values())
    cov=np.asarray(obj["log_covariance"],dtype=float)
    df=obj["df_by_path"]
    if isinstance(df,dict):df=list(df.values())
    if np.shape(logs)!=(2,) or cov.shape!=(2,2) or len(df)!=2:raise ValueError("two seam paths required")
    return np.asarray(logs,dtype=float),cov,np.asarray(df,dtype=int)


NAMES=("u","m","G","v","M","L","B","B_plugin","V_from_B_and_u")


def stats(point,fit):
    by=point[:12].reshape(3,4)
    x,z=np.exp(point[12:]);w=np.array([1,2*x,x*z])/(1+2*x+x*z)
    u=1-2*w[1];m,g,v,m2=w@by
    a,eta=fit["alpha"],fit["eta"]
    loss=eta*v-.5*eta**2*m2
    return np.array([u,m,g,v,m2,2*a*m-a*a*g,loss,v*v/(2*m2),u+loss])


def value_gradient(sample,logs,fit):
    p=np.r_[sample.mean.ravel(),logs]
    return stats(p,fit),np.column_stack([stats(p+1j*1e-24*e,fit).imag/1e-24 for e in np.eye(14)])


def summary(sample,cal,fit,other=None,joint=None):
    logs,cov,dfs=cal
    values,g=value_gradient(sample,logs,fit)
    if other is not None:v2,g2=value_gradient(other,logs,fit)
    out={}
    for i,key in enumerate(NAMES):
        f=g[i];mc=0.
        for c in range(3):
            f1=f[4*c:4*c+4]
            if other is None:mc+=sample.variance(c,f1)
            else:
                f2=g2[i,4*c:4*c+4]
                mc+=(sample.variance(c,f1)+other.variance(c,f2) if joint is None
                     else joint.variance(c,np.r_[-f1,f2]))
        der=f[-2:] if other is None else g2[i,-2:]-f[-2:]
        ratio=math.sqrt(max(0.,float(der@cov@der)))
        value=float(values[i] if other is None else v2[i]-values[i])
        out[key]=dict(value=value,se=math.hypot(math.sqrt(mc),ratio),mc_se=math.sqrt(mc),ratio_se=ratio)
    return out


def raw_bounds(sample,tail_total=.05,cal=None):
    # Bstar/(1-u)^2 = v_axis^2 / (8 sum w_c M_c). Handles unknown class weights.
    q=sample.mean;se=sample.ses()
    tails=4 if cal is None else 6
    vcrit=student.ppf(1-tail_total/(2*tails),sample.df)
    mcrit=student.ppf(1-tail_total/tails,sample.df)
    vx=q[1,2];m2=q[:,3]
    left=max(0.,abs(vx)-vcrit*se[1,2])**2/(8*max(m2+mcrit*se[:,3]))
    right=(abs(vx)+vcrit*se[1,2])**2/(8*min(m2-mcrit*se[:,3])) if min(m2-mcrit*se[:,3])>0 else None
    out=dict(v_axial=vx,v_axial_se=se[1,2],M_by_class=m2.tolist(),M_se=se[:,3].tolist(),
             point=[vx**2/(8*max(m2)),vx**2/(8*min(m2))],lower95=left,upper95=right)
    if cal is not None:
        logs,cov,dfs=cal
        crit=student.ppf(1-tail_total/tails,dfs)
        x,z=np.exp(logs+np.sqrt(np.diag(cov))*crit*[-1,1])
        upper_u=min(1.,1-4*x/(1+2*x+x*z))
        if upper_u>=0:
            b_lower=left*(1-upper_u)**2
            out.update(u_upper=upper_u,B_lcb=b_lower,relative_lcb=b_lower/(upper_u+b_lower) if upper_u+b_lower>0 else None)
    return out


def axis_only(sample,fit,cal,alpha=.05):
    # Three failure events: one axis partition ratio, a signed axis moment,
    # and the upper estimate of the largest of three second moments.
    logs,cov,dfs=cal;eta=fit["eta"]
    if eta<=0:raise ValueError("formula uses positive frozen pilot coefficient")
    crit=student.ppf(1-alpha/3,sample.df)
    lower_x=np.exp(logs[0]-student.ppf(1-alpha/3,dfs[0])*np.sqrt(cov[0,0]))
    vlow=sample.mean[1,2]-crit*sample.ses()[1,2]
    mupper=np.max(sample.mean[:,3]+crit*sample.ses()[:,3])
    d=np.cos(4*np.pi/5)
    out=dict(axis_ratio_lcb=lower_x,cos_min=d,v_axis_lcb=vlow,max_M_ucb=mupper)
    if lower_x<=1 and vlow>=0:
        upper=(1-d)*(1-lower_x)/((1-d)+(3+d)*lower_x)
        loss=max(0.,eta*((1-upper)*vlow-eta*mupper)/2)
        out.update(u_upper=upper,loss_lcb=loss,relative_lcb=loss/(upper+loss) if upper+loss>0 else None)
    return out


def volume_comparison(sample):
    previous=json.loads((ROOT/"mixed_slice_smearing_data"/"summary3.json").read_text())
    old=previous["features"]["ape"]
    v=sample.mean[1,2];sv=sample.ses()[1,2];m=sample.mean[:,3];sm=sample.ses()[:,3]
    vo=old["v"]["by_class"][1];svo=old["v"]["by_class_mc_se"][1]
    old_m=np.asarray(old["M"]["by_class"]);old_se=np.asarray(old["M"]["by_class_mc_se"])
    # Upper and lower are separate one-sided boxes. Two signed means and six second moments.
    qv=student.ppf(1-.05/16,sample.df);qm=student.ppf(1-.05/8,sample.df)
    qvo=student.ppf(1-.05/16,11);qmo=student.ppf(1-.05/8,11)
    vlow=max(0.,abs(v)-qv*sv);vold_low=max(0.,abs(vo)-qvo*svo)
    lower=(vlow/(abs(vo)+qvo*svo))**2*min(old_m-qmo*old_se)/max(m+qm*sm)
    upper=((abs(v)+qv*sv)/vold_low)**2*max(old_m+qmo*old_se)/min(m-qm*sm) if vold_low>0 and min(m-qm*sm)>0 else None
    return dict(point=[(v/vo)**2*min(old_m)/max(m),(v/vo)**2*max(old_m)/min(m)],
                lower95=max(0.,lower),upper95=upper)


def analyse(batches,partition):
    raw=collect(batches);pilot=collect(["pilot"]);sample=Sample(raw)
    seedset=lambda rows:{int(z["meta"]["seed"]) for group in rows for z in group}
    if seedset(raw)&seedset(pilot):raise ValueError("pilot and formal runs must be independent")
    fit=json.loads((DATA/"frozen.json").read_text())
    out=dict(L=5,N=5,b=2,shift=1,side=1,beta=2.299188,design=DESIGN,batches=batches,fit=fit,
             fields=("m","G","v","M"),raw_means=sample.mean.tolist(),raw_se=sample.ses().tolist(),
             raw_bounds=raw_bounds(sample),normalized_comparison_to_L3=volume_comparison(sample))
    out["streams"]=[[dict(seed=int(z["meta"]["seed"]),batch=z["batch"],hot=int(z["meta"]["hot"]),
                         means=z["m"][:,0].mean(axis=0).tolist(),plaquette=float(z["p"].mean())) for z in group] for group in raw]
    def groups(pred):
        return [[[z for z in group if pred(z)==i] for group in raw] for i in (0,1)]
    comparisons={"starts":groups(lambda z:int(z["meta"]["hot"]))}
    if len(batches)==2:comparisons["runs"]=groups(lambda z:int(z["batch"]==batches[1]))
    halves=[[],[]];paired=[]
    for group in raw:
        for v in [*halves,paired]:v.append([])
        for z in group:
            n=len(z["m"])//2;l=z["m"][:n];r=z["m"][-n:]
            for dest,data in zip([*halves,paired],[l,r,np.concatenate((l,r),axis=-1)]):
                dest[-1].append(dict(z,m=data))
    comparisons["halves"]=halves;joint=Sample(paired)
    out["raw_checks"]={}
    for label,pair in comparisons.items():
        first,second=map(Sample,pair)
        vx=UNIT[2];v1=first.mean[1,2];v2=second.mean[1,2]
        var=joint.variance(1,np.r_[-vx,vx]) if label=="halves" else first.variance(1,vx)+second.variance(1,vx)
        out["raw_checks"][label]=dict(v_axis_first=v1,v_axis_second=v2,difference=v2-v1,se=math.sqrt(var))
    suffix="raw"
    if partition is not None:
        cal=partition_source(partition);logs,cov,dfs=cal
        out.update(partition=str(partition.name),log_ratios=logs.tolist(),log_covariance=cov.tolist(),df_by_path=dfs.tolist())
        out["weighted"]=summary(sample,cal,fit);out["weighted_checks"]={}
        for label,pair in comparisons.items():
            first,second=map(Sample,pair)
            out["weighted_checks"][label]=dict(first=summary(first,cal,fit),second=summary(second,cal,fit),
                       difference=summary(first,cal,fit,second,joint if label=="halves" else None))
        df=int(min(sample.df,*dfs));q=student.ppf(.975,df);rows=out["weighted"]
        b_lower=max(0.,rows["B"]["value"]-q*rows["B"]["se"])
        u_upper=min(1.,rows["u"]["value"]+q*rows["u"]["se"])
        out["primary"]=dict(B_lcb975=b_lower,u_upper975=u_upper,relative_lcb95=b_lower/(b_lower+u_upper) if u_upper>0 else None,df=df)
        upper_box=json.loads(partition.read_text())["u_bounds"]["97.5"]["upper"]
        if upper_box is not None:
            out["primary"].update(u_upper_box975=upper_box,
                    relative_lcb95_from_u_box=b_lower/(b_lower+upper_box) if b_lower+upper_box>0 else None)
        out["score_box"]=raw_bounds(sample,cal=cal)
        out["axis_only_box"]=axis_only(sample,fit,cal)
        suffix=partition.stem
    (DATA/("-".join(batches)+"-"+suffix+".json")).write_text(json.dumps(out,indent=2)+"\n")
    print("raw",out["raw_bounds"],"volume ratio",out["normalized_comparison_to_L3"])
    if partition is not None:print("B",out["weighted"]["B"],"u",out["weighted"]["u"],out["primary"],out["score_box"])


def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="mode",required=True)
    r=sub.add_parser("run");r.add_argument("batch",choices=BASE);r.add_argument("--binary",default="/tmp/ym-volume-witness")
    sub.add_parser("freeze")
    z=sub.add_parser("analyse");z.add_argument("--partition",type=Path);z.add_argument("--batches",nargs="+",default=["a","b"])
    args=p.parse_args()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN:raise ValueError("design changed")
    if args.mode=="run":run(args.batch,args.binary)
    elif args.mode=="freeze":freeze()
    else:analyse(args.batches,args.partition)


if __name__=="__main__":main()
