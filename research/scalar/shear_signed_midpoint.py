"""Keep the signs of all 64 spatial terms in the original six-step midpoint."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .shear_displaced_cert import source_separations
from .shear_displaced_replay import interior_origins
from .shear_joint_block_budget import ETA,BOX,ROOT,target_data


def pairs(left,right):
    lf=np.fft.rfftn(left,axes=(2,3,4))
    rf=np.fft.rfftn(right,axes=(2,3,4))
    spec=(lf.conj()*rf).sum(axis=(1,5))/(left.shape[1]*64*3)
    return np.fft.irfftn(spec,s=(4,4,4),axes=(1,2,3)).transpose(0,3,2,1)


def simulate(dest,workers):
    spec=json.loads((ROOT/"scalar/shear_opposite_confirm_design.json").read_text())
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"field"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",
                        Path(__file__).with_name("shear_cancel_observer.cpp"),"-o",exe],check=True)
        def chain(i):
            args=[i,*(spec[k] for k in ("frames","warmup","outer_stride","seed","inner_temporal"))]
            buf=subprocess.check_output([exe,*map(str,args)])
            n=spec["frames"]
            raw,mean=np.frombuffer(buf,dtype=np.float64).reshape(n,2,12,4,4,4,3).swapaxes(0,1)
            origins=(interior_origins(6)+(i+np.arange(n)[:,None])%6)%12
            left=mean[np.arange(n)[:,None],origins]
            right=mean[np.arange(n)[:,None],(origins+6)%12]
            zero=raw.mean(axis=(2,3,4))
            w1=64*(zero*np.roll(zero,-1,axis=1)).sum(2).mean(1)/3
            return w1,pairs(raw,np.roll(raw,-6,axis=1)),pairs(left,right)
        with ThreadPoolExecutor(workers) as pool:
            rows=list(pool.map(chain,range(spec["chains"])))
    a,b,c=map(np.stack,zip(*rows))
    np.savez_compressed(dest,w1=a,raw=b,layered=c)


def analyze(path):
    cols,_,_=target_data()
    with np.load(path,allow_pickle=False) as f:
        w1,raw,c=(f[k].mean(axis=1) for k in ("w1","raw","layered"))
    errors=[float(abs(x).max()) for x in (w1-cols[:,0],raw.sum(axis=(1,2,3))-cols[:,5],
                                           c[:,0,0,0]-cols[:,20])]
    assert max(errors)<1e-12
    sep=source_separations([6])
    radius=np.array([(sep[(6,z)]-2)//2 for z in np.ndindex(4,4,4)]).reshape(4,4,4)
    assert [(radius==r).sum() for r in (1,2,3)]==[13,44,7]
    def stat(v,risk):
        m=float(v.mean())
        s=float(v.std(ddof=1)/np.sqrt(len(v)))
        w=float(student.isf(risk,len(v)-1))*s
        return {"mean":m,"chain_se":s,"lower":m-w,"upper":m+w}
    pieces=[c[:,radius==r].sum(axis=1) for r in (1,2,3)]
    gross=sum(pieces)
    # Invert the same one-sided Student pivot for R = W6/W1. Strict
    # decrease follows from the triangle inequality for the standard error.
    assert stat(w1,.05)["lower"]>0
    grid=10**12
    lo,hi=0,grid
    assert stat(gross,.05)["upper"]>0 and stat(gross-w1,.05)["upper"]<0
    while hi-lo>1:
        mid=(lo+hi)//2
        if stat(gross-float(F(mid,grid))*w1,.05)["upper"]>=0: lo=mid
        else: hi=mid
    ratio=F(hi,grid)
    window=ratio/(64*ETA)
    return {"calibration_max_errors_W1_W6_C6zero":errors,
            "signed_groups_13_44_7":[stat(v,.05/6) for v in pieces],
            "signed_H6":stat(gross-float(ETA)*w1,.05),
            "ratio_upper":str(ratio),"slow_window_upper":str(window),"slow_window_upper_approx":float(window),
            "W6_descriptive_mean":float(gross.mean()),
            "sum_of_group_means":sum(float(v.mean()) for v in pieces)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay-to",type=Path)
    p.add_argument("--data",type=Path,default=BOX/"signed-midpoint.npz")
    p.add_argument("--workers",type=int,default=6)
    a=p.parse_args()
    if a.replay_to: simulate(a.replay_to,a.workers)
    else: print(json.dumps(analyze(a.data),indent=2))
