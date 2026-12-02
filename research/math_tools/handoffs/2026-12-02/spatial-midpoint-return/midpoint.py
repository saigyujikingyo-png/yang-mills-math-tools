"""Second, full spatial midpoint read on the matched independent outer chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from spatial import HERE, ROOT, geometry, stat
from scalar.shear_signed_midpoint import pairs
from scalar.shear_joint_block_budget import ETA


def collect(exe,spec,inner,chain,groups):
    n=spec["frames"]
    args=[chain,n,*(spec[k] for k in ("warmup","stride","outer_seed")),inner]
    total=np.zeros(8)
    batch=8
    with subprocess.Popen([exe,*map(str,args)],stdout=subprocess.PIPE) as proc:
        for start in range(0,n,batch):
            count=min(batch,n-start)
            size=count*2*768*3*8
            buf=proc.stdout.read(size)
            if len(buf)!=size: raise IOError(f"short field data on chain {chain}")
            a=np.frombuffer(buf,dtype=np.float64).reshape(count,2,12,4,4,4,3)
            field=a[:,0].mean(axis=(2,3,4))
            for j,lag in enumerate((1,6)):
                total[j]+=64*(field*np.roll(field,-lag,axis=1)).mean(axis=(1,2)).sum()
            cut=(chain+np.arange(start,start+count))%6
            for d in range(3):
                origins=(cut[:,None]+np.array([d,5-d]))%12
                i=np.arange(count)[:,None]
                left,right=a[i,1,origins],a[i,1,(origins+6)%12]
                spatial=64*(left.mean((2,3,4))*right.mean((2,3,4))).mean(axis=(1,2))
                total[2+d]+=spatial.sum()
                if d==2:
                    resolved=pairs(left,right)
                    assert np.max(abs(resolved.sum((1,2,3))-spatial))<1e-14
                    for r in range(3):
                        total[5+r]+=resolved[:,groups==r+1].sum()
        assert proc.stdout.read(1)==b""
        if proc.wait(): raise RuntimeError(f"chain {chain} failed")
    return total/n


def generate(dest,workers,outer):
    spec=json.loads((HERE/"design.json").read_text())
    inner=json.loads((HERE/"midpoint-design.json").read_text())["inner_temporal"]
    radii,_,_=geometry()
    groups=np.array([radii[z] for z in np.ndindex(4,4,4)]).reshape(4,4,4)
    with TemporaryDirectory(prefix="ym-spatial-midpoint-") as tmp:
        exe=Path(tmp)/"slabs"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",ROOT/"scalar/shear_cancel_observer.cpp","-o",exe],check=True)
        def run(i):
            row=collect(exe,spec,inner,i,groups)
            print(f"verified midpoint chain {i}",flush=True)
            return row
        with ThreadPoolExecutor(workers) as pool:
            results=np.stack(list(pool.map(run,range(spec["chains"]))))
    with np.load(outer,allow_pickle=False) as old:
        discrepancy=float(np.max(abs(old["calibration"]-results[:,:2])))
        assert discrepancy<1e-12
    dest.write_text(json.dumps({"whole_chain_means":results.tolist(),"max_raw_error":discrepancy,
                   "midpoint_design_hash":sha256((HERE/"midpoint-design.json").read_bytes()).hexdigest()},indent=2)+"\n")


def analyze(path):
    info=json.loads(path.read_text())
    assert info["midpoint_design_hash"]==sha256((HERE/"midpoint-design.json").read_bytes()).hexdigest()
    a=np.asarray(info["whole_chain_means"])
    assert a.shape==(32,8) and np.max(abs(a[:,5:].sum(axis=1)-a[:,4]))<1e-12
    w1,w6=a[:,0],a[:,4]
    h=stat(w6-float(ETA)*w1,.05)
    upper=lambda q:stat(w6-q*w1,.05)["upper"]
    assert stat(w1,.05)["lower"]>0 and upper(1)<0
    lo,hi=0,10**12
    if upper(0)>0:
        while hi-lo>1:
            mid=(lo+hi)//2
            if upper(mid/10**12)>=0: lo=mid
            else: hi=mid
    else:
        hi=0
    ratio=F(hi,10**12)
    return {"separate_one_sided_alpha":.05,"H6":h,"W6_over_W1_upper":str(ratio),
            "slow_window_upper":float(ratio/(64*ETA)),"chain_count":len(a),
            "descriptive_depth_means":a[:,2:5].mean(0).tolist(),
            "descriptive_signed_radius_means":a[:,5:].mean(0).tolist(),
            "raw_W6_chain_se":stat(a[:,1],.05)["chain_or_pair_se"],
            "layered_W6_chain_se":stat(w6,.05)["chain_or_pair_se"],
            "max_raw_calibration_error":info["max_raw_error"]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("generate","report"))
    parser.add_argument("--data",type=Path,default=HERE/"midpoint-chains.json")
    parser.add_argument("--outer",type=Path,default=HERE/"independent.npz")
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    if args.mode=="generate": generate(args.data,args.workers,args.outer)
    else: print(json.dumps(analyze(args.data),indent=2))
