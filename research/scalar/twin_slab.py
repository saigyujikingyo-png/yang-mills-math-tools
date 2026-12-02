"""Matched fourth and fifth lag statistics in the original 12^4 Wilson ensemble."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .ir_two_link_window import moment_twins
from .rest_diagonal_archive import ARCHIVE, BASELINE, diagonal
from .shear_wilson_archive import SOURCE
from .twin_time_layer import HERE, TARGET


SLAB=TARGET.with_name("twin_slab.json")


def origins(offset,k):
    def arm(t): return ((t-offset)%12)//6
    def dist(t): return min((t-offset)%6,5-(t-offset)%6)
    pairs={t:min(dist(t),dist(t+k)) for t in range(12) if arm(t)!=arm(t+k)}
    return [t for t in pairs if pairs[t]==max(pairs.values())]


def verify_geometry():
    for offset in range(6):
        def arm(t,d):
            local=(t-offset)%12
            if d and local%6==0:
                return None
            return local//6
        for t in range(12):
            for i in range(4):
                for j in range(i+1,4):
                    labels={arm(t,i),arm(t+int(i==0),j),arm(t,j),arm(t+int(j==0),i)}
                    assert len(labels-{None})<=1
            for k in (4,5):
                assert all(arm(s,0)!=arm(s+k,0) for s in origins(offset,k))


def replay(binaries,chain,holdout):
    stem=f"L12_chain{chain:02d}"
    reader,analyzer=binaries
    child_env=os.environ.copy()
    child_env.pop("YM_TWIN_SLAB_CONFIRM",None)
    if holdout:
        child_env["YM_TWIN_SLAB_CONFIRM"]="1"
    frames=[i for i in range(192) if bool(i%8)==holdout]
    with subprocess.Popen([reader,str(chain),"192",SOURCE/(stem+"_warm.csv")],
                          stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=child_env) as original:
        data=subprocess.run([analyzer,str(chain)],stdin=original.stdout,capture_output=True,env=child_env)
        original.stdout.close()
        errors=original.stderr.read()
        if original.wait() or data.returncode:
            raise RuntimeError(stem+" "+(errors+data.stderr).decode())
    array=np.frombuffer(data.stdout,dtype=np.float64).reshape(len(frames),4,3,3,12)
    with np.load(BASELINE/(stem+".npz")) as ref,np.load(ARCHIVE/(stem+".npz")) as arc:
        field=diagonal(arc["parts"][frames],ref["faces"][frames],1)
        field-=field.mean(axis=2,keepdims=True)
        np.testing.assert_allclose(array[:,:,0],field,atol=5e-13,rtol=0)
    rows={}
    for k in (4,5):
        blocks=[]
        for f,frame in enumerate(frames):
            for axis in range(4):
                chosen=origins((frame//8+axis)%6,k)
                lagged=array[f,axis]*np.roll(array[f,axis],-k,axis=-1)
                blocks.append(lagged[:,:,chosen].mean(axis=(1,2))*12**3)
        rows[str(k)]=np.mean(blocks,axis=0).tolist()
    return {"chain":chain,"raw_4sweeps_16sweeps":rows}


def assess(results,temporal):
    models=moment_twins()["thermal_measures"]
    w1=np.array([(r["even"][0]+r["odd"][0])/2 for r in temporal["chains"]])
    stats={}
    for k in (4,5):
        ratios=[float(F(model["W_over_W1"][k-1])) for model in models]
        readings=np.array([c["raw_4sweeps_16sweeps"][str(k)] for c in results])
        center=sum(ratios)/2
        half_gap=(ratios[1]-ratios[0])*w1.mean()/2
        stages={}
        for i,stage in enumerate(("raw_same_origins","four_updates","sixteen_updates")):
            x=readings[:,i]-center*w1
            se=x.std(ddof=1)/np.sqrt(len(x))
            intervals=[]
            for ratio in ratios:
                check=readings[:,i]-ratio*w1
                # At 16 sweeps there are two lags by two models.
                width=student.ppf(1-.05/8,11)*check.std(ddof=1)/np.sqrt(12)
                intervals.append([check.mean()-width,check.mean()+width])
            stages[stage]={"mean":x.mean(),"se":se,"halfwidth_over_half_split":student.ppf(.975,11)*se/half_gap,
                           "model_working_intervals":intervals}
        stats[str(k)]=stages
    return stats


def calibration_region(results, temporal):
    """Simultaneous working bounds using whole-chain W(1), W(4), W(5)."""
    if [row["chain"] for row in results] != list(range(12)):
        raise ValueError("expected twelve ordered original chains")
    w1 = [(row["even"][0] + row["odd"][0]) / 2 for row in temporal["chains"]]
    critical = student.ppf(1 - .05 / 6, 11)
    def interval(values):
        width = critical * np.std(values, ddof=1) / np.sqrt(12)
        mean = np.mean(values)
        return [mean - width, mean + width]
    w1_interval = interval(w1)
    if w1_interval[0] <= 0:
        raise ValueError("the working interval for W(1) touches zero")
    report = {"W1_interval": w1_interval}
    for k in (4, 5):
        readings = [row["raw_4sweeps_16sweeps"][str(k)][2] for row in results]
        limits = interval(readings)
        # Positive thermal readouts give a simultaneous upper bound for both ratios.
        upper = max(0, limits[1]) / w1_interval[0]
        report[str(k)] = {"W_interval": limits, "ratio_upper": upper}
    return report


def main():
    verify_geometry()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true")
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--holdout",action="store_true")
    parser.add_argument("--calibration",action="store_true",
                        help="also compare simultaneous moment bounds with the shared calibration")
    args=parser.parse_args()
    temporal=json.loads(TARGET.read_text())
    output=SLAB.with_name("twin_slab_holdout.json") if args.holdout else SLAB
    if args.replay:
        with TemporaryDirectory() as tmp:
            binaries=[Path(tmp)/"original",Path(tmp)/"slabs"]
            flags=["g++","-O3","-march=native","-std=c++17"]
            # Change the observer at link time. Recompiling a modified sampling
            # translation unit can change its floating-point trajectory.
            original=Path(tmp)/"original.o"
            subprocess.run([*flags,"-c",str(HERE/"twin_time_layer_replay.cpp"),"-o",original],check=True)
            symbols=subprocess.check_output(["nm","--defined-only","--format=posix",original],text=True)
            [measure]=[x.split()[0] for x in symbols.splitlines()
                       if x.startswith("_Z7measure") and x.split()[1]=="T"]
            observer=Path(tmp)/"observer.o"
            subprocess.run(["objcopy","--weaken-symbol="+measure,original,observer],check=True)
            subprocess.run([*flags,observer,HERE/"twin_native_observer.cpp","-o",binaries[0]],check=True)
            subprocess.run([*flags,HERE/"twin_slab_replay.cpp","-o",binaries[1]],check=True)
            with ThreadPoolExecutor(max_workers=args.workers) as workers:
                results=list(workers.map(lambda j:replay(binaries,j,args.holdout),range(12)))
        data={"beta":"2.299188","box":[12]*4,"outer_frames_per_chain":168 if args.holdout else 24,"chains":results,
              "summary":assess(results,temporal)}
        output.write_text(json.dumps(data,indent=2)+"\n")
    else:
        data=json.loads(output.read_text())
        assert len(data["chains"])==12 and data["summary"]==assess(data["chains"],temporal)
    for k,stages in data["summary"].items():
        print(k,{stage:(s["se"],s["halfwidth_over_half_split"]) for stage,s in stages.items()})
    if args.calibration:
        print(json.dumps(calibration_region(data["chains"], temporal), indent=2))


if __name__=="__main__":
    main()
