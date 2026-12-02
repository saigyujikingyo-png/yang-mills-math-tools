"""Replica-sewing Bennett analysis for the ordinary 6^3 x 10 thermal purity."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scipy.stats import ttest_ind

from scalar.mixed_wilson_measure import bar, load_chain, path_summary


DIR = Path(__file__).resolve().parent / "mixed_paired_sewn_data"
BASE = dict(pilot=2544723350018, a=2765804570018, b=3901116680042, validation=6291274580048)
WARM = dict(pilot=256, a=1024, b=2048, validation=4096)
STEPS = dict(pilot=512, a=4096, b=4096, validation=4096)
U0 = .05721535565647473


def windows(batch):
    if batch == "pilot":
        return 33
    design = json.loads((DIR / "pilot.json").read_text())
    return int(design["next_windows"])


def target(batch, i):
    return DIR / batch / f"ladder{i:02d}.txt.gz"


def read(batch, i):
    c = load_chain(target(batch, i))
    expected = dict(L=6, T=10, beta=2.510363, K=windows(batch), warm=WARM[batch],
                    measured=STEPS[batch], stride=4, seed=BASE[batch]+104729*i, hot=i%2, sewn=1)
    assert all(float(c["meta"][k]) == v for k, v in expected.items())
    assert c["score"].shape == (STEPS[batch]//4, windows(batch))
    assert np.all(np.isfinite(c["score"]))
    assert np.max(abs(c["plaquette"])) <= 1.00001
    assert np.all(c["swaps"][:,0] <= c["swaps"][:,1])
    c["batch"] = batch
    return c


def run(batch, binary):
    (DIR / batch).mkdir(exist_ok=True)
    start = monotonic()
    def one(i):
        dst = target(batch,i)
        if dst.exists():
            read(batch,i)
            return
        args = [windows(batch), WARM[batch], STEPS[batch], 4, BASE[batch]+104729*i, i%2]
        proc = subprocess.check_output([binary, *map(str,args)])
        tmp = dst.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(proc, compresslevel=6, mtime=0))
        tmp.replace(dst)
        read(batch,i)
        print(batch, i, f"{monotonic()-start:.1f}s", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(one,range(4)))


def inspect(chains, *, ten_step_character=True):
    # The raw endpoint work densities can have zero numerical overlap. The
    # adjacent-window estimate has its own overlap checks below.
    with np.errstate(invalid="ignore", divide="ignore"):
        obj = path_summary(chains)
    obj.pop("shift", None)
    obj.pop("shift_order", None)
    period = int(chains[0]["meta"]["T"])
    obj.update(replicas=2, single_copy_period=period, sewn_period=2*period, projected=False,
               temporal_sewing=[f"two independent {period}-step tori", f"one {2*period}-step torus"],
               spatial_boundary="ordinary periodic, zero displacement")
    if obj["direct_endpoint_overlap"] < 1e-10:
        obj["direct_endpoint_log_ratio"] = None
    if not np.all(np.isfinite([obj["log_ratio"],obj["se_working"],*obj["adjacent_overlap"]])):
        raise ValueError("unusable adjacent-window fit")
    score = np.stack([x["score"] for x in chains])
    influence = bar(score)[2]
    stride = int(chains[0]["meta"]["stride"])
    for width in (512, 1024, 2048):
        size = width//stride
        count = influence.shape[1]//size
        if count >= 2:
            panels = influence[:,:count*size].reshape(len(chains),count,size).mean(axis=2)
            error = float(panels.std(ddof=1)/np.sqrt(panels.size))
            obj["se_by_block_sweeps"][width] = error
            obj["se_working"] = max(obj["se_working"], error)
    # Independently invert the equal-sample BAR equation as a zero of a pooled
    # hyperbolic tangent. Save both large cancelling half-ladder contributions.
    increments=[]
    for i in range(score.shape[2]-1):
        work=score[:,:,i:i+2].reshape(-1)/(score.shape[2]-1)
        lo,hi=float(work.min()),float(work.max())
        for _ in range(55):
            mid=.5*(lo+hi)
            if np.tanh(.5*(work-mid)).sum()>0:
                lo=mid
            else:
                hi=mid
        increments.append(.5*(lo+hi))
    assert abs(sum(increments)-obj["log_ratio"])<2e-9
    half=len(increments)//2
    obj["independent_edge_log_ratios"]=increments
    obj["midpoint_log_partition_differences"]=[sum(increments[:half]),sum(increments[half:])]
    n = score.shape[1]//2
    def split_diff(group):
        return bar(group[n:])[0]-bar(group[:n])[0]
    pair = np.array([split_diff(row) for row in score])
    obj["paired_half_difference"] = float(pair.mean())
    obj["paired_half_se"] = float(pair.std(ddof=1)/np.sqrt(len(pair)))
    center = score[:,:,(score.shape[2]-1)//2]
    half_score = center[:,n:].mean(axis=1)-center[:,:n].mean(axis=1)
    obj["central_score_paired_half_difference"]=float(half_score.mean())
    obj["central_score_paired_half_se"]=float(half_score.std(ddof=1)/np.sqrt(len(pair)))
    logs = np.array([x["log_ratio"] for x in obj["per_chain"]])
    hot = np.array([bool(int(x["meta"]["hot"])) for x in chains])
    obj["hot_minus_cold"] = float(logs[hot].mean()-logs[~hot].mean())
    obj["hot_minus_cold_se"] = float(np.sqrt(logs[hot].var(ddof=1)/hot.sum()+logs[~hot].var(ddof=1)/(~hot).sum()))
    df = len(chains)-1
    logz = float(obj["log_ratio"])
    radius = float(student.ppf(.975,df)*obj["se_working"])
    obj["df"] = df
    obj["log_purity_t95"] = [logz-radius,logz+radius]
    obj["purity_t95_raw"] = np.exp(obj["log_purity_t95"]).tolist()
    obj["purity"] = float(np.exp(logz))
    # Empty intersection is a diagnostic; do not force a finite positive certificate.
    if logz-radius <= 0.:
        lo = obj["purity_t95_raw"][0]
        obj["physical_purity_interval"] = [lo,min(1.,obj["purity_t95_raw"][1])]
        if ten_step_character:
            assert period==10 and int(chains[0]["meta"]["L"])==6
            obj["xi_upper"] = (64/27)*U0/lo
            obj["single_chi_xi_upper"] = (16/27)*U0/lo
    return obj


def save(name, obj):
    def cast(x):
        if isinstance(x,(np.ndarray,np.generic)):
            return x.tolist()
        raise TypeError(type(x).__name__)
    dest = DIR / (name+".json")
    dest.write_text(json.dumps(obj,indent=2,allow_nan=False,default=cast)+"\n")


def analyze(batch):
    if batch=="combined":
        groups=[[read(b,i) for i in range(4)] for b in ("a","b")]
        obj=inspect(groups[0]+groups[1])
        group_logs = [[bar(c["score"])[0] for c in g] for g in groups]
        obj["batch_welch_p"]=float(ttest_ind(*group_logs,equal_var=False).pvalue)
        saved=[json.loads((DIR/(b+".json")).read_text()) for b in ("a","b")]
        middle="central_score_paired_half_difference"
        obj["validation_flags"]=dict(
            batch_difference=obj["batch_welch_p"]<.05,
            combined_half=abs(obj["paired_half_difference"])>=2*obj["paired_half_se"],
            middle=(abs(obj[middle])>=3*obj["central_score_paired_half_se"]
                    and saved[0][middle]*saved[1][middle]>0),
            one_batch=any(abs(v["paired_half_difference"])>3*v["paired_half_se"] for v in saved))
    else:
        obj=inspect([read(batch,i) for i in range(4)])
    if batch=="pilot":
        minimum=min(obj["adjacent_overlap"])
        obj["next_windows"] = 33 if minimum>=.15 else (49 if minimum>=.07 else 65)
    save(batch,obj)
    print(batch, "minimum overlap",min(obj["adjacent_overlap"]),"log purity",obj["log_ratio"],
          "SE",obj["se_working"],"raw t interval",obj["log_purity_t95"],
          "minimum swap",min(obj["mean_swap_acceptance"]),"minimum trips",obj["min_trips_per_label"],
          "next windows",obj.get("next_windows"),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", choices=("pilot","a","b","combined","production","validation"))
    parser.add_argument("--run",metavar="BINARY")
    args=parser.parse_args()
    if args.batch=="production":
        for b in ("a","b"):
            if args.run:run(b,args.run)
            analyze(b)
        analyze("combined")
    else:
        if args.run and args.batch!="combined":run(args.batch,args.run)
        analyze(args.batch)
