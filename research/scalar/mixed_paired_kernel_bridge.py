"""Four-slice responses on previously saved, fully dynamical SU(2) Wilson circles."""
import argparse
import io
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"mixed_paired_cover_probe_data"
OUT=HERE/"mixed_paired_kernel_bridge_data"
V=12**3


def filename(chain,draw):
    return f"chain{chain}_draw{draw}"


def generate(binary,workers):
    def run(key):
        chain,draw=key
        stem=filename(chain,draw)
        dst=OUT/f"{stem}.txt"
        if not dst.exists():
            raw=subprocess.check_output([binary,str(SOURCE/f"{stem}.f32"),
                    str(63046511077+238457*chain+6719*draw),"128","384","4"])
            array=np.loadtxt(io.BytesIO(raw))
            if array.shape!=(144,7):raise ValueError("incomplete conditional ladder")
            tmp=dst.with_suffix(".partial");tmp.write_bytes(raw);tmp.replace(dst)
        print(stem,flush=True)
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(run,[(i,d) for i in range(8) for d in (16,48)]))


def ingest(chain,draw):
    rows=np.loadtxt(OUT/(filename(chain,draw)+".txt"))
    curves=np.full((3,4,2,6,2),np.nan)
    for start,width,parity,block,left,a,b in rows:
        s,k,p,j,l=map(int,(start,width,parity,block,left))
        assert l%k==p and np.isnan(curves[s,j,k-1,l,0])
        curves[s,j,k-1,l]=a,b
    assert np.isfinite(curves).all()
    short,long=curves[:,:,0],curves[:,:,1]
    scores=long+np.roll(long,-1,axis=2)-short-np.roll(short,-2,axis=2)
    scores[:,:,:,0]-=12*V*.60
    return scores


def summaries(array):
    # axes: independent chain, two snapshots, three starts, four successive blocks, six orientations, two scores.
    chain_count=len(array)
    def cross(first,second):
        within=(first*second).mean()
        a=first.mean(axis=(1,2));b=second.mean(axis=(1,2))
        return within-(a.sum()*b.sum()-a@b)/(chain_count*(chain_count-1))
    out={}
    for name,values in (("raw",array[...,0]),("transported",array.sum(axis=-1)),("flow_only",array[...,1])):
        avg=values.mean(axis=3)
        for s,label in enumerate(("inherited","hot","cold")):
            out[f"{name}_mean_{label}"]=avg[:,:,s].mean()
        hot,cold=avg[:,:,1],avg[:,:,2]
        out[f"{name}_hot_minus_cold"]=(hot-cold).mean()
        out[f"{name}_inner_rms"]=np.sqrt(np.mean((hot-cold)**2)/2)
        out[f"{name}_cov"]=cross(hot,cold)
        for title,blocks in (("first",slice(0,2)),("second",slice(2,4))):
            short=values[:,:,:,blocks].mean(axis=3)
            out[f"{name}_cov_{title}"]=cross(short[:,:,1],short[:,:,2])
        # Averaging over all rotations before squaring gives another observable.
        out[f"{name}_rotation_mean_cov"]=cross(hot.mean(axis=-1,keepdims=True),cold.mean(axis=-1,keepdims=True))
    return out


def analyze():
    data=np.array([[ingest(c,d) for d in (16,48)] for c in range(8)])
    full=summaries(data);omit=[summaries(np.delete(data,i,axis=0)) for i in range(8)]
    result={}
    for key,mean in full.items():
        se=float(np.std([x[key] for x in omit])*np.sqrt(7))
        result[key]={"value":float(mean),"se":se,"working_95":[float(mean-t.ppf(.975,7)*se),float(mean+t.ppf(.975,7)*se)]}
    (OUT/"analysis.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for key in ("raw_mean_inherited","flow_only_mean_inherited","raw_cov","transported_cov",
                "raw_inner_rms","transported_inner_rms","raw_hot_minus_cold","transported_hot_minus_cold"):
        print(key,result[key],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate",action="store_true");p.add_argument("--workers",type=int,default=7)
    p.add_argument("--binary",default="/tmp/ym-four-slice-bridge")
    args=p.parse_args()
    if args.generate:generate(args.binary,args.workers)
    analyze()
