"""Bracket three original conditional norms by finite replica runs without a mixing-time assumption."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from itertools import product
import json
from math import ceil,floor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .shear_joint_block_budget import BOX,ROOT,ETA,block_geometry,target_data


def simulate(dest,workers):
    params=json.loads((ROOT/"scalar/shear_opposite_confirm_design.json").read_text())
    spec=json.loads((BOX/"replica-design.json").read_text())
    distance,_=block_geometry()
    blocks=[]
    for r in (1,2,3):
        ids=sorted(4*(64*t+x+4*y+16*z)+d for ((t,x,y,z),d),n in distance.items() if n<=r)
        blocks.append(ids)
    assert list(map(len,blocks))==[153,479,955]
    with TemporaryDirectory() as tmp:
        geom=Path(tmp)/"edges"
        geom.write_text("\n".join(" ".join(map(str,[len(b),*b])) for b in blocks))
        exe=Path(tmp)/"replicas"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",Path(__file__).with_suffix(".cpp"),"-o",exe],check=True)
        def run(i):
            args=[i,*(params[k] for k in ("frames","warmup","outer_stride","seed")),
                  *(spec[k] for k in ("skip","copies","burn","kept","inner_seed"))]
            raw=subprocess.check_output([exe,geom,*map(str,args)])
            a=np.frombuffer(raw,dtype=np.float64).reshape(params["frames"],7)
            assert np.isfinite(a).all()
            return a
        with ThreadPoolExecutor(workers) as pool:
            table=np.stack(list(pool.map(run,range(params["chains"]))))
    cols,_,_=target_data()
    assert abs(table[:,:,0].mean(axis=1)-cols[:,0]).max()<1e-12
    np.savez_compressed(dest,table=table)


def analyze(path):
    spec=json.loads((BOX/"replica-design.json").read_text())
    with np.load(path,allow_pickle=False) as archive:
        a=archive["table"]
    cols,g,G=target_data()
    assert a.shape==(32,192,7)
    check=float(abs(a[:,:,0].mean(axis=1)-cols[:,0]).max())
    assert check<1e-12
    mean=a[:,::spec["skip"],1:].mean(axis=1)
    th=np.array([.0001,.0001])
    gain=g@th-.5*np.einsum("i,cij,j->c",th,G,th)
    anchor=float(ETA)*cols[:,0]+gain
    def stat(x,tails):
        middle=float(x.mean())
        se=float(x.std(ddof=1)/np.sqrt(len(x)))
        delta=float(student.isf(.05/tails,len(x)-1))*se
        return {"mean":middle,"se":se,"lower":middle-delta,"upper":middle+delta}
    lo=mean[:,::2]
    hi=mean[:,1::2]
    # Exploratory simultaneous family with 12 directed comparisons. Either
    # lower block trial may be used; these choices use nonnegative b2,b3.
    def corners(x):
        ends=stat(x,12)
        return (F(floor(ends["lower"]*10**12),10**12),F(ceil(ends["upper"]*10**12),10**12))
    x,y,a,b,d=(corners(t) for t in (g[:,0],g[:,1],G[:,0,0],G[:,0,1],G[:,1,1]))
    assert a[0]>0 and d[0]>0 and a[0]*d[0]>max(map(abs,b))**2
    gain_upper=max((d[0]*i*i-2*c*i*j+a[0]*j*j)/(2*(a[0]*d[0]-c*c)) for i,j,c in product(x,y,b))
    raw=float(ETA)*cols[:,0]
    first=stat(13*lo[:,0]-raw,12)["lower"]
    all_three=stat(lo@[13,44,7]-raw,12)["lower"]
    lower=max(F(floor(t*10**12),10**12) for t in (first,all_three))-gain_upper
    return {"outer_calibration_max_error":check,"per_radius_lower_tests":[stat(v,6) for v in lo.T],
            "per_radius_upper_tests":[stat(v,6) for v in hi.T],
            "weighted_budget_minus_anchor_and_frozen_515":{
                "lower_test":stat(lo@[13,44,7]-anchor,2),"upper_test":stat(hi@[13,44,7]-anchor,2)},
            "all_two_direction_rulers":{"working_tails":12,"matrix_gain_cap":str(gain_upper),
                "matrix_gain_cap_approx":float(gain_upper),"first_block_minus_anchor_lower":first,
                "three_blocks_minus_anchor_lower":all_three,"residual_lower":str(lower),
                "residual_lower_approx":float(lower)}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay-to",type=Path)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--data",type=Path,default=BOX/"replicas.npz")
    a=p.parse_args()
    if a.replay_to: simulate(a.replay_to,a.workers)
    else: print(json.dumps(analyze(a.data),indent=2))
