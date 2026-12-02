"""Thermal purities and long-time bounds at two lattice spacings in one physical box."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from math import exp
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_character_cost import old_box
from scalar.mixed_paired_scales import bound
from scalar.mixed_paired_sewn import inspect
from scalar.mixed_wilson_measure import load_chain


HERE = Path(__file__).parent
DIR = HERE/"mixed_paired_matched_data"
COUPLINGS = {3:2.299188,6:2.510363}


def settings(space, chain):
    windows, count = (17,8192) if space==3 else (41,6144)
    warm = 2048 if chain<8 else 4096
    seed = 6405920431552+102093837*space+104729*chain
    return (windows,warm,count,4,seed,chain%2,space,space,COUPLINGS[space])


def path(space, chain):
    return DIR/f"l{space}"/f"ladder{chain:02d}.txt.gz"


def read(space, chain):
    cfg = settings(space,chain)
    data = load_chain(path(space,chain))
    fields = ("K","warm","measured","stride","seed","hot","L","T","beta")
    if any(float(data["meta"][k])!=v for k,v in zip(fields,cfg)) or data["meta"]["sewn"]!="1":
        raise ValueError("incorrect two-copy geometry or seed")
    if data["score"].shape != (cfg[2]//cfg[3],cfg[0]) or not np.all(np.isfinite(data["score"])):
        raise ValueError("incomplete temperature-ladder history")
    data["batch"]="a" if chain<8 else "b"
    return data


def run(binary, workers):
    def one(job):
        space, chain = job
        dst = path(space,chain)
        if not dst.exists():
            dst.parent.mkdir(parents=True,exist_ok=True)
            raw = subprocess.check_output([binary,*map(str,settings(space,chain))])
            partial = dst.with_suffix(".partial")
            partial.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            partial.replace(dst)
        read(*job)
    with ThreadPoolExecutor(workers) as pool:
        tasks=[pool.submit(one,(s,c)) for c in range(16) for s in (3,6)]
        for number, task in enumerate(as_completed(tasks),1):
            task.result()
            if number%4==0:
                print(f"{number}/32 independent ladders complete",flush=True)


def analyze(space):
    chains=[read(space,i) for i in range(16)]
    result=inspect(chains,ten_step_character=False)
    logp=result["log_ratio"]
    se=result["se_working"]
    p_lower=exp(logp-student.isf(.02,15)*se)
    if p_lower>1:
        raise ValueError("working interval misses the physical purity range")
    old="calibrated-t3.json" if space==3 else "refine-t6.json"
    axial=float(old_box(old)[0][0])
    alpha=(1-axial)/12
    lattice=bound(space,4 if space==3 else 8,space,space//3,2*space//3,alpha/p_lower,27/8)
    batches=[[x["log_ratio"] for x in result["per_chain"][i:i+8]] for i in (0,8)]
    batch_diff=np.mean(batches[1])-np.mean(batches[0])
    batch_se=np.sqrt(sum(np.var(x,ddof=1)/len(x) for x in batches))
    result.update(lower_purity_98=p_lower,axis_seam_lower_995=axial,character_weight_upper=alpha,
                  all_length_result=lattice,independent_batch_difference=batch_diff,
                  independent_batch_difference_se=batch_se,joint_nominal_failure=.05,
                  complete_observed_trips=sum(x["recorded_round_trips"] for x in result["per_chain"]))
    (DIR/f"l{space}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(space, "p",result["purity"],"lower",p_lower,"axial lower",axial,
          "min overlap",min(result["adjacent_overlap"]),"batch diff/se",batch_diff/batch_se,lattice)
    return result


def compare(results):
    rows = [r["all_length_result"] for r in results]
    for r in rows:
        # This geometry makes the original arm at its first read equal to a full short circle.
        assert r["side"]/r["inverse_aTc"]==.75
        assert r["short_circle_steps"]/r["inverse_aTc"]==.75
        assert r["block_steps"]/r["inverse_aTc"]==.5
        assert r["first_arm_steps"]/r["inverse_aTc"]==.25
    archive=hashlib.sha256()
    for space in (3,6):
        for chain in range(16):
            dst=path(space,chain)
            archive.update(dst.relative_to(DIR).as_posix().encode()+b"\0")
            archive.update(hashlib.sha256(dst.read_bytes()).digest())
    result=dict(space_length_Tc=.75, displacement_Tc=.25, short_circle_Tc=.75,
                arm_start_Tc=.25, block_width_Tc=.5, rows=rows,
                all_mismatch_joint_lower=min(r["all_mismatch_lower"] for r in rows),
                thermal_sector_energy_over_Tc_joint_lower=min(r["energy_over_Tc_lower"] for r in rows),
                nominal_union_failure=.05,temperature_ladders=32,
                saved_raw_ladders_sha256=archive.hexdigest())
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("matching physical box",result["all_mismatch_joint_lower"],
          result["thermal_sector_energy_over_Tc_joint_lower"],result["saved_raw_ladders_sha256"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","analyze"))
    parser.add_argument("--binary",default="/tmp/ym-matched-sewn-20261129")
    parser.add_argument("--workers",type=int,default=10)
    args=parser.parse_args()
    if args.mode=="run":
        run(args.binary,args.workers)
    else:
        compare([analyze(side) for side in (3,6)])
