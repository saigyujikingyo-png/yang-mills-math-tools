"""Independent confirmation of the two scalar levels and the coarse-box stationarity contrast."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import gzip
import hashlib
import json
import math
import subprocess

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_rank import energy_upper,heat_source,heat_tail,sampling
from scalar.mixed_paired_character_cost import vacuum_floor
from scalar.mixed_paired_rank_run import DIR


ROOT=DIR/"confirmation"
N={"coarse_small":48,"coarse_large":72}
TAIL=.05/11


def settings(box,i):
    large=box=="coarse_large"
    return (6 if large else 3,N[box],2.299188,1,4096 if i<8 else 8192,8192,8,
            8382267010713+int(large)*4707737+i*247409,i%2)


def path(box,i):
    return ROOT/box/f"group{i:02d}.txt.gz"


def read(box,i):
    with gzip.open(path(box,i),"rt") as stream:
        header=stream.readline().split()
        assert header[1::2]=="L N beta jump warm measured stride seed hot".split()
        assert tuple(map(float,header[2::2]))==settings(box,i)
        x=np.loadtxt(stream)
    if (x.shape!=(1024,19) or not np.array_equal(x[:,0],np.arange(8,8193,8))
            or not np.isfinite(x).all() or abs(x[:,1:]).max()>1+2e-14):
        raise ValueError("incomplete confirmation")
    return x[:,1:]


def run(bin,workers):
    def one(job):
        box,i=job
        dst=path(box,i)
        if not dst.exists():
            raw=subprocess.check_output([bin,*map(str,settings(box,i))])
            dst.parent.mkdir(exist_ok=True,parents=True)
            part=dst.with_suffix(".partial")
            part.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            part.replace(dst)
        read(box,i)
    jobs=[(box,i) for i in range(16) for box in ("coarse_large","coarse_small")]
    all_seeds=[settings(box,i)[-2]+k*974359 for box,i in jobs for k in range(3)]
    assert len(set(all_seeds))==96
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(one,job) for job in jobs]
        for j,f in enumerate(as_completed(futures),1):
            f.result()
            if j%4==0:print(f"{j}/32 confirmation triplets",flush=True)


def bounds(tail,with_neutral):
    output={}
    crit=student.isf(tail,15)
    for box,n in N.items():
        x=np.stack([read(box,i) for i in range(16)])
        src=heat_source(box,tail)
        sn=heat_tail(src,n)
        probe=1 if box=="coarse_large" else 2
        d=x[:,:,::2]-2*x[:,:,1::2]
        h=(d[:,:,0]+d[:,:,3])/2 if box=="coarse_large" else d[:,:,6]
        y=np.stack([x[:,:,6*probe+1],x[:,:,6*probe+3],h,x[:,:,9]],axis=-1)
        val,se,diag,methods=sampling(y)
        st1,st2=(heat_tail(src,n-k) for k in (1,2))
        lower=val[1]-crit*se[1]-st2-sn**2
        upper=val[0]+crit*se[0]
        ratio=max(0.,lower)/upper if upper>0 else 0.
        e1=energy_upper(ratio,.25)
        radius=crit*se[2]+st1*(1+st1+st1*st1/3)
        e12=energy_upper(3*max(0.,val[2]-radius),.25)
        gap_lower=src["neutral_energy_lower"]
        if with_neutral and box=="coarse_large":
            raw=(DIR.parent/"mixed_paired_half_box_data/analysis.json").read_bytes()
            moment=json.loads(raw)["neutral_moments"]["6"]
            v=vacuum_floor(math.exp(moment["theta"][0]-crit*moment["se"][0]))
            gap_lower=max(gap_lower,-4/6*math.log(min(1.,(1-v)/v)))
            src["additional_neutral_archive_sha256"]=hashlib.sha256(raw).hexdigest()
        output[box]=dict(period=n,tail=tail,df=15,crit=crit,means=val.tolist(),se=se.tolist(),
                         order=["rank_at_1","rank_at_2","alternating_at_1_divided_by_3","square_rank_at_2"],
                         diagnostics=diag,se_methods=methods,heat=src,excited_trace_at_N_upper=sn,
                         E1_lower=gap_lower,E1_upper=e1,
                         E1_plus_E2_upper=e12,E2_upper=None if e12 is None else e12-gap_lower,
                         heat_correction_rank=st2+sn**2,heat_correction_alternating_divided_by_3=st1*(1+st1+st1*st1/3),
                         sha256=[hashlib.sha256(path(box,i).read_bytes()).hexdigest() for i in range(16)])
    return output


def analyze():
    output={"primary_eleven":bounds(TAIL,False),"joint_twelve":bounds(.05/12,True)}
    (ROOT/"analysis.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    for key,rows in output.items():
        for box,r in rows.items():
            print(key,box,r["E1_lower"],r["E1_upper"],r["E1_plus_E2_upper"],r["E2_upper"],r["diagnostics"][3]["second_minus_first"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",action="store_true")
    p.add_argument("--binary",default="/tmp/ym-scalar-rank")
    p.add_argument("--workers",type=int,default=8)
    a=p.parse_args()
    if a.run:run(a.binary,a.workers)
    else:analyze()
