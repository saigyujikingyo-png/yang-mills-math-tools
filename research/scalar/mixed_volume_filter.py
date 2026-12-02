"""Same-configuration spatial heat-kernel and raw Wilson four-corner measurements."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t as student

if __package__:
    from .mixed_volume_witness import Sample, partition_source
else:
    from mixed_volume_witness import Sample, partition_source

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_volume_filter_data"
CAL=ROOT/"mixed_volume_partition_data"
DESIGN_HASH="d93d7ae0b2168b141affce3159ac517345c4593724007eb6dd677fbbc5e3b1f0"
BASE={"a":41317842060,"b":42791453624}
NCHAINS=6
SWEEPS=98304
STRIDE=4
BLOCK=16
MOMENTS=("raw_m","raw_G","raw_v","raw_M","filter_m","filter_G","filter_v","filter_M","cross_M")


def warm(batch):
    return 4096 if batch=="a" else 8192


def seed(batch,seam,chain):
    return BASE[batch]+20000018*seam+104729*chain


def read(batch,seam,index):
    name=DATA/batch/f"seam{seam}-chain{index:02d}.txt.gz"
    with gzip.open(name,"rt") as stream:
        row=stream.readline().split()[1:]
        meta=dict(zip(row[::2],row[1::2]))
        data=np.loadtxt(stream,ndmin=2)
    required=dict(L=5,N=5,beta=2.299188,shift=1,side=1,b=2,alpha=.4,steps=1,m0a=1,
                  seed=seed(batch,seam,index),hot=index%2,warm=warm(batch),count=SWEEPS,stride=STRIDE,block=BLOCK)
    required["class"]=seam
    if any(float(meta[k])!=v for k,v in required.items()):
        raise ValueError(f"parameters do not match design in {name}")
    if data.shape!=(SWEEPS//(STRIDE*BLOCK),11) or not np.isfinite(data).all():
        raise ValueError(f"incomplete archive {name}")
    if not np.array_equal(data[:,0],STRIDE*BLOCK*np.arange(1,len(data)+1)) or (abs(data[:,1])>1).any():
        raise ValueError(f"invalid chronology or mean plaquette {name}")
    values=data[:,2:]
    for offset in (0,4):
        m,g,v,q=values[:,offset:offset+4].T
        if (m*m>g+1e-13).any() or (v*v>4*q+1e-13).any() or (q>4*g+1e-13).any():
            raise ValueError(f"inconsistent positive moments in {name}")
        if (seam!=1 and np.any(v)) or (seam==1 and np.max(abs(v-4*m))>1e-12):
            raise ValueError(f"wrong label signs in {name}")
    if (values[:,8]**2>values[:,3]*values[:,7]+1e-16).any():
        raise ValueError(f"unpaired cross moment in {name}")
    return dict(meta=meta,p=data[:,1],m=values[:,None,:],batch=batch)


def run(args):
    directory=DATA/args.batch
    directory.mkdir(parents=True,exist_ok=True)
    def worker(job):
        seam,index=job
        result_path=directory/f"seam{seam}-chain{index:02d}.txt.gz"
        if result_path.exists():
            read(args.batch,seam,index)
            return
        command=[args.binary,seam,warm(args.batch),SWEEPS,STRIDE,BLOCK,seed(args.batch,seam,index)]
        begin=time.monotonic()
        result=subprocess.run(list(map(str,command)),check=True,capture_output=True)
        with tempfile.NamedTemporaryFile(dir=directory,delete=False,suffix=".tmp") as dest:
            temp=Path(dest.name)
            dest.write(gzip.compress(result.stdout,compresslevel=6,mtime=0))
        temp.replace(result_path)
        print(args.batch,result_path.name,f"{time.monotonic()-begin:.1f} s",flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(worker,[(s,i) for i in range(NCHAINS) for s in range(3)]))


def collect(batches):
    return [[read(batch,c,i) for batch in batches for i in range(NCHAINS)] for c in range(3)]


def matrix(by,weights):
    mean=weights@by
    v=mean[[2,6]]
    gram=np.array([[mean[3],mean[8]],[mean[8],mean[7]]])
    return v,gram


def freeze(_):
    sample=Sample(collect(["a"]))
    v,gram=matrix(sample.mean,np.array([.25,.50,.25]))
    eta=np.linalg.solve(gram,v)
    data=dict(training="a",weights=[.25,.50,.25],v=v.tolist(),gram=gram.tolist(),eta=eta.tolist(),
              single_raw_eta=v[0]/gram[0,0],single_filter_eta=v[1]/gram[1,1],design=DESIGN_HASH)
    path=DATA/"frozen-a.json"
    serialized=json.dumps(data,indent=2,allow_nan=False)+"\n"
    if path.exists() and path.read_text()!=serialized:
        raise ValueError("independent training archive changed")
    path.write_text(serialized)
    print("frozen using A anchors",eta)


NAMES=("v_raw","v_filter","M_raw","M_filter","cross","raw","filter","ratio","log_ratio",
       "two","two_minus_raw","two_minus_filter","rho","frozen_two","frozen_two_minus_raw_opt",
       "frozen_two_minus_filter_opt","frozen_raw","frozen_filter","two_over_raw","frozen_two_over_raw")


def moment_function(point,fit):
    by=point[:27].reshape(3,9)
    a,b=np.exp(point[27:])
    weights=np.array([1.,2*a,a*b])/(1+2*a+a*b)
    v,gram=matrix(by,weights)
    raw,filtered=v*v/(2*gram.diagonal())
    ratio=filtered/raw
    # Schur complements avoid subtracting two nearly equal optimized values.
    residual_f=v[1]-gram[1,0]*v[0]/gram[0,0]
    residual_r=v[0]-gram[0,1]*v[1]/gram[1,1]
    extra_r=residual_f**2/(2*(gram[1,1]-gram[0,1]**2/gram[0,0]))
    extra_f=residual_r**2/(2*(gram[0,0]-gram[0,1]**2/gram[1,1]))
    eta=np.asarray(fit["eta"])
    chosen=eta@v-eta@gram@eta/2
    eta_r,eta_f=fit["single_raw_eta"],fit["single_filter_eta"]
    return np.array([*v,*gram.diagonal(),gram[0,1],raw,filtered,ratio,np.log(ratio),
                     raw+extra_r,extra_r,extra_f,gram[0,1]/np.sqrt(gram[0,0]*gram[1,1]),
                     chosen,chosen-raw,chosen-filtered,eta_r*v[0]-.5*eta_r**2*gram[0,0],
                     eta_f*v[1]-.5*eta_f**2*gram[1,1],1+extra_r/raw,chosen/raw])


def linearization(sample,calibration,fit):
    x=np.r_[sample.mean.ravel(),calibration[0]]
    weights=np.array([1.,2*np.exp(x[-2]),np.exp(x[-2]+x[-1])])
    v,gram=matrix(sample.mean,weights/weights.sum())
    if min(np.linalg.eigvalsh(gram))<=0 or np.min(abs(v))==0:
        raise ValueError("observed Gram is singular or a signed first moment vanishes")
    values=moment_function(x,fit)
    directions=np.eye(len(x))*1j*1e-26
    gradients=np.column_stack([moment_function(x+step,fit).imag/1e-26 for step in directions])
    return values,gradients


def total_variance(sample,calibration,grad):
    local=sum(sample.variance(c,grad[c*9:c*9+9]) for c in range(3))
    norm=float(grad[-2:]@calibration[1]@grad[-2:])
    return local,max(0.,norm)


def quadratic_intervals(a,b,c):
    """All real r with a*r*r + b*r + c <= 0, including unbounded Fieller sets."""
    scale=max(abs(a),abs(b),abs(c))
    if scale==0:return [(-math.inf,math.inf)]
    a,b,c=a/scale,b/scale,c/scale
    if abs(a)<5e-15:
        if abs(b)<5e-15:return [(-math.inf,math.inf)] if c<=0 else []
        threshold=-c/b
        return [(-math.inf,threshold)] if b>0 else [(threshold,math.inf)]
    disc=b*b-4*a*c
    if disc<0:
        return [] if a>0 else [(-math.inf,math.inf)]
    # Use a root and its product to preserve a near-zero endpoint.
    leading=-.5*(b+math.copysign(math.sqrt(disc),b))
    roots=sorted([leading/a,c/leading]) if leading!=0 else [0.,0.]
    return [tuple(roots)] if a>0 else [(-math.inf,roots[0]),(roots[1],math.inf)]


def fieller_set(sample,c,num,den,critical):
    n,d=sample.mean[c,[num,den]]
    intervals=[]
    for covariance in sample.cov[c]:
        k2=critical**2
        intervals.extend(quadratic_intervals(d*d-k2*covariance[den,den],
                                             -2*(n*d-k2*covariance[num,den]),
                                             n*n-k2*covariance[num,num]))
    intervals.sort()
    merged=[]
    for left,right in intervals:
        if merged and left<=merged[-1][1]:
            merged[-1][1]=max(merged[-1][1],right)
        else:merged.append([left,right])
    if not merged:raise ValueError("empty Fieller set")
    return merged


def stratified_lower(sample,alpha=.05):
    # Four two-sided Fieller sets simultaneously cover one response ratio
    # and the three positive class variance ratios. No seam weights are fitted.
    k=student.ppf(1-alpha/8,sample.df)
    response=fieller_set(sample,1,6,2,k)
    class_sets=[fieller_set(sample,c,3,7,k) for c in range(3)]
    response_abs=min(0. if lo<=0<=hi else min(abs(lo),abs(hi)) for lo,hi in response)
    response_max=max(max(abs(lo),abs(hi)) for lo,hi in response)
    class_min=[min(max(0.,lo) for lo,hi in group if hi>=0) for group in class_sets]
    class_max=[max(hi for lo,hi in group if hi>=0) for group in class_sets]
    upper=response_max**2*max(class_max)
    clean=lambda group:[[x if math.isfinite(x) else None for x in interval] for interval in group]
    return dict(lower95=response_abs**2*min(class_min),upper95=upper if math.isfinite(upper) else None,
                absolute_response_lower=response_abs,
                M_ratio_lowers=class_min,response_intervals=clean(response),
                class_intervals=[clean(group) for group in class_sets],critical=k)


def two_probe_stratified(sample,alpha=.05):
    k=student.ppf(1-alpha/14,sample.df)
    response=fieller_set(sample,1,6,2,k)
    cross_sets=[fieller_set(sample,c,8,3,k) for c in range(3)]
    variance_sets=[fieller_set(sample,c,7,3,k) for c in range(3)]
    r0,r1=response[0][0],response[-1][1]
    j0=min(group[0][0] for group in cross_sets);j1=max(group[-1][1] for group in cross_sets)
    smax=max(group[-1][1] for group in variance_sets)
    distance=max(0.,r0-j1,j0-r1)
    jminabs=max(0.,j0,-j1)
    denom=smax-jminabs**2
    gain=distance**2/denom if math.isfinite(denom) and denom>0 else 0.
    finite=lambda x:x if math.isfinite(x) else None
    return dict(extra_over_raw_lower95=gain,two_over_raw_lower95=1+gain,
                response_hull=[finite(r0),finite(r1)],cross_over_raw_hull=[finite(j0),finite(j1)],
                filter_over_raw_variance_upper=finite(smax),distance=distance,critical=k)


def intersection_union(sample,j_cap,s_cap,alpha=.05):
    """Pointwise test for a fixed test orientation and fixed upper margins on C/Mr and Mf/Mr."""
    if j_cap<0 or s_cap<=0 or not 0<alpha<.5:raise ValueError("invalid fixed IUT margins")
    k=student.ppf(1-alpha,sample.df)
    unit=np.eye(9)
    def lower(c,direction):
        return float(sample.mean[c]@direction-k*math.sqrt(sample.variance(c,direction)))
    conditions=[lower(1,unit[2])]
    conditions.extend(lower(c,j_cap*unit[3]-unit[8]) for c in range(3))
    conditions.extend(lower(c,s_cap*unit[3]-unit[7]) for c in range(3))
    def score(r):
        return lower(1,unit[6]-r*unit[2])
    threshold=None;gain=0.
    if min(conditions)>0 and score(j_cap)>0:
        # Positivity of the first lower bound makes score strictly decreasing:
        # the maximum across the selected block SE norms is itself a seminorm.
        right=j_cap+1.
        while score(right)>0:right=j_cap+2*(right-j_cap)
        threshold=brentq(score,j_cap,right,xtol=2e-14)
        gain=(threshold-j_cap)**2/s_cap
    return dict(j_cap=j_cap,s_cap=s_cap,response_ratio_lower=threshold,extra_over_raw_lower=gain,
                static_one_sided_margins=conditions,critical=k,alpha=alpha)


def describe(sample,calibration,fit):
    values,gradients=linearization(sample,calibration,fit)
    df=int(min(sample.df,*calibration[2]))
    out={}
    for name,value,g in zip(NAMES,values,gradients):
        mc,var_cal=total_variance(sample,calibration,g)
        se=math.sqrt(mc+var_cal)
        out[name]=dict(value=value,se=se,direct_se=math.sqrt(mc),calibration_se=math.sqrt(var_cal),
                       lcb95=value-student.ppf(.95,df)*se)
    log=out["log_ratio"];crit=student.ppf(.975,df)*log["se"]
    out["paired_ratio"]=dict(point=out["ratio"]["value"],se=out["ratio"]["se"],log_se=log["se"],
                             lower95=math.exp(log["lcb95"]),lower_two_sided95=math.exp(log["value"]-crit),
                             upper_two_sided95=math.exp(log["value"]+crit),df=df)
    # A single PSD joint matrix choosing per-class the blocking attaining the
    # conservative log-ratio variance. Individual output SEs separately maximize their own contrast.
    ids=[NAMES.index(name) for name in ("raw","filter","log_ratio","frozen_two_minus_raw_opt")]
    gs=gradients[ids];glog=gradients[NAMES.index("log_ratio")]
    cov=gs[:,-2:]@calibration[1]@gs[:,-2:].T
    selected=[]
    for c in range(3):
        direction=glog[c*9:c*9+9]
        idx=int(np.argmax(np.einsum("i,kij,j->k",direction,sample.cov[c],direction)))
        local=gs[:,9*c:9*c+9]
        cov+=local@sample.cov[c][idx]@local.T
        selected.append(("chains","256","1024","4096")[idx])
    if abs(cov[2,2]-log["se"]**2)>1e-11*max(1.,cov[2,2]):
        raise ValueError("paired covariance disagrees with primary SE")
    out["primary_joint"]=dict(order=[NAMES[i] for i in ids],covariance=cov.tolist(),
                              raw_filter_correlation=cov[0,1]/math.sqrt(cov[0,0]*cov[1,1]),
                              selected_blocks=selected)
    return out


def log_contrast(sample0,sample1,calibration,fit,paired=None):
    i=NAMES.index("log_ratio")
    vals0,grad0=linearization(sample0,calibration,fit);vals1,grad1=linearization(sample1,calibration,fit)
    diff=vals1[i]-vals0[i];g0,g1=grad0[i],grad1[i]
    parts=[]
    if paired is None:
        parts.append((sum(sample0.variance(c,g0[9*c:9*c+9]) for c in range(3)),sample0.df))
        parts.append((sum(sample1.variance(c,g1[9*c:9*c+9]) for c in range(3)),sample1.df))
    else:
        parts.append((sum(paired.variance(c,np.r_[-g0[9*c:9*c+9],g1[9*c:9*c+9]]) for c in range(3)),paired.df))
    g=g1[-2:]-g0[-2:]
    for i in range(2):
        parts.append((g[i]**2*calibration[1][i,i],calibration[2][i]))
    if calibration[1][0,1]!=0:raise ValueError("two independent calibration paths required")
    var=sum(v for v,_ in parts);se=math.sqrt(var)
    df=var*var/sum(v*v/d for v,d in parts)
    return dict(difference=diff,se=se,welch_df=df,p_two_sided=2*student.sf(abs(diff/se),df))


def previous_raw_control(new_means,calibration,new_mc_se):
    name=ROOT/"mixed_volume_witness_data"/"a-b-combined.json"
    old=json.loads(name.read_text())
    old_means=np.asarray(old["raw_means"])
    logs,cov,_=calibration
    if not np.array_equal(np.asarray(old["log_ratios"]),logs):
        raise ValueError("old and new raw controls must share the same calibration")
    def physical(by,l):
        x,t=np.exp(l);w=np.asarray([1.,2*x,x*t])/(1+2*x+x*t)
        return (w@by[:,2])**2/(2*(w@by[:,3]))
    def derivative(by):
        return np.array([physical(by,logs+1j*1e-26*d).imag/1e-26 for d in np.eye(2)])
    dg=derivative(new_means)-derivative(old_means)
    delta=physical(new_means,logs)-physical(old_means,logs)
    se=math.sqrt(new_mc_se**2+old["weighted"]["B_plugin"]["mc_se"]**2+dg@cov@dg)
    return dict(archive=str(name.relative_to(ROOT)),new_minus_old=delta,se=se,standard_errors=delta/se)


def analyze(args):
    fit=json.loads((DATA/"frozen-a.json").read_text())
    data=collect(args.batches);sample=Sample(data)
    seeds={int(z["meta"]["seed"]) for group in data for z in group}
    if len(seeds)!=len(args.batches)*NCHAINS*3:raise ValueError("reused simulation seed")
    calibration=partition_source(CAL/args.partition)
    archived=json.loads((CAL/args.partition).read_text())
    if seeds & {j["seed"] for p in archived["paths"] for j in p["ladders"]}:
        raise ValueError("normalization must be independent of probe simulation")
    values=describe(sample,calibration,fit)
    checks={}
    def split(key):
        return [Sample([[z for z in group if key(z)==i] for group in data]) for i in (0,1)]
    checks["starts"]=log_contrast(*split(lambda z:int(z["meta"]["hot"])),calibration,fit)
    if len(args.batches)==2:
        checks["runs"]=log_contrast(*split(lambda z:int(z["batch"]==args.batches[1])),calibration,fit)
    halves=[[],[]];paired=[]
    for group in data:
        for target in (halves[0],halves[1],paired):target.append([])
        for z in group:
            a,b=np.split(z["m"],2,axis=0)
            halves[0][-1].append(dict(z,m=a));halves[1][-1].append(dict(z,m=b))
            paired[-1].append(dict(z,m=np.concatenate((a,b),axis=-1)))
    checks["halves"]=log_contrast(Sample(halves[0]),Sample(halves[1]),calibration,fit,Sample(paired))
    strata=[]
    for c,group in enumerate(data):
        se=[math.sqrt(sample.variance(c,d)) for d in np.eye(9)]
        strata.append(dict(seam=c,mean=sample.mean[c].tolist(),se=se,
                           chains=[dict(seed=int(z["meta"]["seed"]),hot=int(z["meta"]["hot"]),batch=z["batch"],
                                        plaquette=float(z["p"].mean()),mean=z["m"][:,0].mean(axis=0).tolist()) for z in group]))
    out=dict(batches=args.batches,partition=args.partition,design=DESIGN_HASH,calibration_log_ratios=calibration[0].tolist(),
             calibration_covariance=calibration[1].tolist(),calibration_df=calibration[2].tolist(),
             strata=strata,strata_moments=list(MOMENTS),statistics=values,paired_log_ratio_diagnostics=checks,
             stratified_ratio=stratified_lower(sample),two_probe_stratified=two_probe_stratified(sample),
             validation_only=(args.batches==["b"]),
             prefer_separate=bool(checks.get("runs",{}).get("p_two_sided",1)<.05))
    if len(args.batches)==2 and args.partition=="combined.json":
        out["independent_historic_raw"]=previous_raw_control(sample.mean,calibration,values["raw"]["direct_se"])
    (DATA/args.output).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(args.output,values["paired_ratio"],"stratified lower",out["stratified_ratio"]["lower95"])


def check(_):
    for a,b,c in ((1,0,-1),(-1,0,1),(1,0,1),(-1,0,-1),(0,1,1),(0,-1,1),(0,0,-1),(1,-2,1)):
        intervals=quadratic_intervals(a,b,c)
        for x in np.linspace(-8,8,401):
            if abs(a*x*x+b*x+c)<1e-12:continue
            if (a*x*x+b*x+c<0)!=any(lo<=x<=hi for lo,hi in intervals):raise AssertionError("Fieller inversion")
    arr=np.zeros((3,9));arr[:,3]=1.;arr[:,7]=.04;arr[:,8]=.07;arr[1,2]=1.;arr[1,6]=.14
    control=Sample([[dict(m=np.tile(arr[c],(20,1,1)),meta=dict(stride=4,block=16)) for _ in range(4)] for c in range(3)])
    cap=.075;s=.043
    answer=intersection_union(control,cap,s)
    assert abs(answer["extra_over_raw_lower"]-(.14-cap)**2/s)<1e-11
    assert intersection_union(control,.06,s)["extra_over_raw_lower"]==0.
    assert intersection_union(control,cap,.03)["extra_over_raw_lower"]==0.
    assert (.14-.07)**2/(.04-.07**2)>answer["extra_over_raw_lower"]
    print("Fieller bounded/unbounded sets and fixed-margin IUT positive/failed gates checked")


def check_streams(args):
    largest=0.
    for seam in range(3):
        command=list(map(str,[seam,16,128,4,4,317123+seam]))
        old=subprocess.check_output([args.old,*command])
        new=subprocess.check_output([args.new,*command])
        previous=np.loadtxt(io.BytesIO(old));paired=np.loadtxt(io.BytesIO(new))
        largest=max(largest,float(np.max(abs(previous-paired[:,:6]))))
    if largest>2e-12:raise ValueError("standalone sampled raw streams disagree")
    print("Three common-seed standalone raw streams, maximum absolute difference",largest)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(required=True)
    r=sub.add_parser("run");r.add_argument("batch",choices=BASE);r.add_argument("--binary",required=True)
    r.set_defaults(handler=run)
    sub.add_parser("freeze").set_defaults(handler=freeze)
    sub.add_parser("check").set_defaults(handler=check)
    streams=sub.add_parser("check-streams")
    streams.add_argument("--old",required=True);streams.add_argument("--new",required=True)
    streams.set_defaults(handler=check_streams)
    iut=sub.add_parser("iut",help="Fixed margins are retrospective on the archived a/b runs.")
    iut.add_argument("--batches",nargs="+",choices=BASE,required=True)
    iut.add_argument("--j-cap",type=float,required=True);iut.add_argument("--s-cap",type=float,required=True)
    iut.set_defaults(handler=lambda args:print(json.dumps(dict(retrospective_on_archived_ab=True,
            **intersection_union(Sample(collect(args.batches)),args.j_cap,args.s_cap)),indent=2)))
    a=sub.add_parser("analyze")
    a.add_argument("--batches",nargs="+",choices=BASE,required=True)
    a.add_argument("--partition",default="combined.json")
    a.add_argument("--output",required=True)
    a.set_defaults(handler=analyze)
    args=parser.parse_args()
    if hashlib.sha256((DATA/"design.md").read_bytes()).hexdigest()!=DESIGN_HASH:
        raise ValueError("preregistered design changed")
    args.handler(args)


if __name__=="__main__":
    main()
