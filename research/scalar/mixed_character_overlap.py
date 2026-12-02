"""Positive G=(Z/2)^2 Wilson circle, seam acceptance and full-length overlap."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student


DATA=Path(__file__).resolve().parent/"mixed_character_overlap_data"
BASE={"a":6657334230012,"b":7039911150012}
WARM={"a":8192,"b":16384}
COUNT=65536
PERIODS=(4,8)
COLS="A Q L S rare rareQ plaq raw_sign draw_A z00 z10 z01 z11 rb00 rb10 rb01 rb11 tilt tilt_A tilt2".split()
SUP=["mean_exp_minus_half_sum","tilted_mean_A","weight_ESS_fraction"]
NC=8


def native(value):
    if isinstance(value,(np.ndarray,np.generic)):
        return value.tolist()
    raise TypeError(type(value).__name__)


def seed(n,b,i):
    return BASE[b]+40000672*(n-4)+104729*i


def path(n,b,i):
    return DATA/f"n{n}-{b}"/f"chain{i:02d}.txt.gz"


def read(n,b,i):
    with gzip.open(path(n,b,i),"rt") as stream:
        first=stream.readline().split()[1:]
        hdr=dict(zip(first[::2],map(float,first[1::2])))
        assert hdr==dict(L=2,N=n,beta=2.299188,warm=WARM[b],count=COUNT,stride=8,block=16,chain=i,seed=seed(n,b,i),hot=i%2)
        assert stream.readline().split()==["#","sweep",*COLS]
        lines=stream.readlines()
    last=lines[-1].split();assert last[:2]==["#","transitions"]
    trans=np.array(list(map(int,last[2:])),dtype=int).reshape(4,4)
    assert trans.sum()==COUNT
    data=np.loadtxt(lines[:-1])
    assert data.shape==(COUNT//128,1+len(COLS)) and np.all(np.isfinite(data))
    np.testing.assert_array_equal(data[:,0],np.arange(128,COUNT+1,128))
    out=data[:,1:]
    assert np.all(out[:,0:3]>=-1e-13) and np.all(out[:,:3]<=1+1e-13)
    assert np.all(out[:,2]<=out[:,1]+1e-13) and np.all(abs(out[:,3])<=out[:,2]+1e-13)
    assert np.all(out[:,5]<=np.minimum(out[:,1],out[:,4])+1e-13)
    assert np.all(out[:,1]<=out[:,17]+1e-13)
    for indices in (slice(9,13),slice(13,17)):
        np.testing.assert_allclose(out[:,indices].sum(axis=1),1.,atol=1e-13,rtol=0)
    np.testing.assert_allclose(out[:,7],out[:,9]-out[:,10]-out[:,11]+out[:,12],atol=1e-13,rtol=0)
    np.testing.assert_allclose(out[:,3],out[:,13]-out[:,14]-out[:,15]+out[:,16],atol=1e-13,rtol=0)
    return out,trans


def run(binary,workers):
    if workers not in range(1,5):
        raise ValueError("use one to four workers")
    for n,b in product(PERIODS,BASE):
        (DATA/f"n{n}-{b}").mkdir(exist_ok=True)
    start=monotonic()
    def sample(key):
        n,b,i=key;dst=path(*key)
        if dst.exists():
            read(*key);return
        result=subprocess.check_output([binary,*map(str,(n,WARM[b],COUNT,i,seed(*key)))])
        temp=dst.with_suffix(".partial");temp.write_bytes(gzip.compress(result,mtime=0));temp.replace(dst)
        read(*key);print(f"{n} {b} {i} {monotonic()-start:.1f}s",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(sample,[(n,b,i) for i in range(NC) for n in PERIODS for b in BASE]))


def estimate(x):
    nchain,nblock,dim=x.shape;cm=x.mean(axis=1)
    cov={"chain":np.cov(cm,rowvar=False,ddof=1).reshape(dim,dim)/nchain}
    for width in (256,1024,4096):
        step=width//128
        panel=x.reshape(nchain,nblock//step,step,dim).mean(axis=2)
        cov[str(width)]=sum(np.cov(p,rowvar=False,ddof=1).reshape(dim,dim) for p in panel)/(panel.shape[1]*nchain**2)
    se=np.sqrt(np.maximum.reduce([mat.diagonal() for mat in cov.values()]))
    return dict(mean=cm.mean(axis=0),se=se,df=nchain-1,chain_means=cm,covariances=cov)


def compare(a,b):
    diff=a["mean"]-b["mean"];e=np.hypot(a["se"],b["se"])
    return dict(difference=diff,se=e,z=np.divide(diff,e,out=np.zeros_like(diff),where=e>1e-16))


def pack(x,transitions,n,starts):
    obj=estimate(x);mu=obj["mean"];cov=obj["covariances"];df=obj["df"]
    t=student.ppf(1-.05/24,df);raw=np.stack([mu[:6]-t*obj["se"][:6],mu[:6]+t*obj["se"][:6]],axis=1)
    obj["primary_working_intervals"]=raw
    if not x[:,:,4].any():
        obj["rare_unobserved"]=True
        # Dependent successive configurations can miss an event entirely.
        # Its population probability and contribution then remain unrestricted.
        raw[4:6]=[0.,1.]
    # The ratio and weight ESS gradients retain the within-configuration covariance.
    v,va,v2=mu[-3:];som=np.array([v,va/v,v*v/v2])
    grad=np.array([[1,0,0],[-va/(v*v),1/v,0],[2*v/v2,0,-(v/v2)**2]])
    vars_=[(grad@m[-3:,-3:]@grad.T).diagonal() for m in cov.values()]
    ese=np.sqrt(np.maximum.reduce(vars_));t2=student.ppf(1-.05/12,df)
    sbox=np.stack([som-t2*ese,som+t2*ese],axis=1)
    # Invert the paired linear contrast E[v(A-theta)]=0. Positive v guarantees
    # a single feasible interval for each covariance choice in these chains.
    components=[]
    for matrix in cov.values():
        aa,ab,bb=matrix[17,17],matrix[17,18],matrix[18,18]
        polynomial=[v*v-t2*t2*aa,-2*v*va+2*t2*t2*ab,va*va-t2*t2*bb]
        if polynomial[0]<=0:
            components.append([0.,1.]);continue
        roots=np.roots(polynomial);assert np.max(abs(roots.imag))<1e-10
        components.append(np.sort(roots.real))
    sbox[1]=[min(row[0] for row in components),max(row[1] for row in components)]
    obj["tilt"] = dict(mean=som,se=ese,working_intervals=sbox,s=.5,
                       lower_log_sector_ratio_per_step_from_tilt=.5*max(0.,sbox[1,0]))
    obj["positive_envelope_rate_lower"]=-np.log(min(1.,raw[2,1]))/n
    obj["metropolis_rate_lower"]=-np.log(min(1.,raw[1,1]))/n
    obj["rare_weight_fraction_point"]=mu[5]/mu[1]
    if x[:,:,4].any() and raw[1,0]>0:
        obj["rare_weight_fraction_interval"]=[max(0.,raw[5,0])/raw[1,1],min(1.,raw[5,1]/raw[1,0])]
    obj["rare_threshold_tail_rate_lower"]=-np.log(min(1.,(.9**n)+(1-.9**n)*max(0.,raw[4,1])))/n
    obj["transitions_per_chain"]=transitions;total=transitions.sum(axis=0)
    obj["total_seam_occupancy_all_sweeps"]=total.sum(axis=0)/total.sum()
    obj["fraction_total_changed"]=(total.sum()-np.trace(total))/total.sum()
    half=x.shape[1]//2;dx=x[:,half:].mean(axis=1)-x[:,:half].mean(axis=1)
    e=dx.std(axis=0,ddof=1)/np.sqrt(len(x))
    obj["late_minus_early"]=dict(difference=dx.mean(axis=0),se=e,z=np.divide(dx.mean(axis=0),e,out=np.zeros_like(e),where=e>1e-16))
    obj["hot_minus_cold"]=compare(estimate(x[starts]),estimate(x[~starts]))
    # Two within-run, paired checks of the extended-coordinate label heat-bath.
    cross=np.stack([x[:,:,3]-x[:,:,7],x[:,:,0]-x[:,:,8]],axis=-1)
    obj["rb_minus_draw"]=estimate(cross)
    return obj


def summarize():
    out=dict(columns=COLS,supplementary_columns=SUP,beta=2.299188,L=2,primary_tail=.05/24,tilt_tail=.05/12,periods={})
    for n in PERIODS:
        binfo={};xs=[];ts=[]
        for b in BASE:
            raw=[read(n,b,i) for i in range(NC)]
            x=np.array([a for a,t in raw]);trans=np.array([t for a,t in raw]);xs.append(x);ts.append(trans)
            binfo[b]=pack(x,trans,n,np.arange(NC)%2==1)
        mix=pack(np.concatenate(xs),np.concatenate(ts),n,np.tile(np.arange(NC)%2==1,2))
        mix["b_minus_a"]=compare(binfo["b"],binfo["a"])
        out["periods"][str(n)]=dict(combined=mix,batches=binfo)
    tmp=DATA/"summary.partial";tmp.write_text(json.dumps(out,indent=2,default=native,allow_nan=False)+"\n");tmp.replace(DATA/"summary.json")
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--run",metavar="BINARY")
    parser.add_argument("--workers",type=int,default=4);args=parser.parse_args()
    if args.run:run(args.run,args.workers)
    obj=summarize()
    for n,x in obj["periods"].items():
        m=x["combined"]
        print(n,dict(zip(COLS[:6],zip(m["mean"][:6],m["se"][:6]))),"tilt",m["tilt"]["mean"],
              "all-seam visits",m["total_seam_occupancy_all_sweeps"],flush=True)
