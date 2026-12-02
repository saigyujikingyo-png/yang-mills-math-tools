"""Double the physical spatial size at fixed bare coupling, shift and block duration."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from fractions import Fraction
import hashlib
from itertools import product
import json
from math import exp, log, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_sewn import inspect
from scalar.mixed_wilson_measure import bar, load_chain, path_summary


DIR = Path(__file__).with_name("mixed_paired_expansion_data")
BETA = 2.299188
L = N = 6
JOBS = ("axis","sewn")
BINARY = {"axis":"/tmp/ym-expansion-axis-20261129","sewn":"/tmp/ym-matched-sewn-20261129"}


def cfg(kind, chain):
    windows = 25 if kind=="axis" else 41
    seed = (8119733458001 if kind=="axis" else 9036312512008)+104729*chain
    return (windows,2048 if chain<8 else 4096,6144,4,seed,chain%2)


def target(kind, chain):
    return DIR/kind/f"ladder{chain:02d}.txt.gz"


def read(kind, chain):
    data = load_chain(target(kind,chain))
    keys = ("K","warm","measured","stride","seed","hot")
    if tuple(int(data["meta"][k]) for k in keys)!=cfg(kind,chain):
        raise ValueError("unmatched sampling schedule")
    if tuple(float(data["meta"][k]) for k in ("L","T","beta"))!=(L,N,BETA):
        raise ValueError("unmatched Wilson geometry")
    if kind=="axis" and (int(data["meta"]["branch"])!=0 or int(data["meta"]["shift"])!=1):
        raise ValueError("wrong spatial seam")
    if kind=="sewn" and data["meta"].get("sewn")!="1":
        raise ValueError("wrong temporal sewing")
    if data["score"].shape != (1536,cfg(kind,chain)[0]) or not np.isfinite(data["score"]).all():
        raise ValueError("missing action rows")
    data["batch"]="a" if chain<8 else "b"
    return data


def run(workers):
    def one(job):
        kind,chain=job
        dst=target(*job)
        if not dst.exists():
            settings=cfg(kind,chain)
            if kind=="axis":
                args=(L,N,BETA,0,*settings,1)
            else:
                args=(*settings,L,N,BETA)
            dst.parent.mkdir(parents=True,exist_ok=True)
            proc=subprocess.run([BINARY[kind],*map(str,args)],capture_output=True,check=True)
            partial=dst.with_suffix(".partial")
            partial.write_bytes(gzip.compress(proc.stdout,compresslevel=6,mtime=0))
            partial.replace(dst)
        read(*job)
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(one,(kind,c)) for c in range(16) for kind in JOBS]
        for i,f in enumerate(as_completed(futures),1):
            f.result()
            if i%4==0:
                print(f"{i}/32 ladders complete",flush=True)


def orbit_weights(order):
    cosines={3:(2,-1,-1),6:(2,1,-1,-2,-1,1)}[order]
    defect=[1-Fraction(h,2) for h in cosines]
    groups={}
    for k in product(range(order),repeat=3):
        orbit=tuple(sorted(min(i,order-i) for i in k))
        groups.setdefault(orbit,[]).append(k)
    rows=[]
    for name,labels in groups.items():
        mixed=[k for k in labels if k[0] and k[1]]
        if not mixed:
            continue
        cost=sum(defect[k[0]] for k in labels)
        weight=sum(defect[k[0]]**2*defect[k[1]]/8 for k in mixed)
        rows.append(dict(orbit=name,labels=len(labels),mixed=len(mixed),
                         axis_cost=float(cost),filter_sum=float(weight)))
    assert sum(r["mixed"] for r in rows)==(order-1)**2*order
    return rows


def bounds(x,p):
    if max(x,p)>1:
        return dict(axis_lower=x,purity_lower=p,physical_interval_empty=True)
    rows=orbit_weights(L)
    for row in rows:
        row["xi"]=(1-x)/(p*row["axis_cost"])
    largest=max(r["xi"] for r in rows)
    def block(k):
        b0=1
        # Use the short trace only after the read reaches depth n/2.
        if 2*(b0+k)<N:
            return None
        first=max(sqrt(r["filter_sum"])*r["xi"]**((b0+k)/N) for r in rows)
        factor=2*largest**(k/N)
        floor_bound=max(0., (1-first)/2) if factor<=1 else 0.
        return dict(width=k,first_posterior_square_upper=first,multiplier=factor,
                    all_layers_mismatch_lower=floor_bound)
    all_k=[block(k) for k in range(2,65)]
    first_good=next((r for r in all_k if r["all_layers_mismatch_lower"]>0),None)
    return dict(L=L,beta=BETA,N=N,axis_lower=x,purity_lower=p,
                maximal_xi=largest,energy_lattice_lower=max(0.,-log(largest)/N),
                energy_over_Tc_lower=max(0.,-4*log(largest)/N),
                primary=all_k[0],first_positive_width=first_good,weights=rows)


def analyze():
    from scalar.mixed_paired_character_cost import old_box
    from scalar.mixed_paired_scales import bound as matched_bound
    areas={}
    for kind in JOBS:
        chains=[read(kind,i) for i in range(16)]
        if kind=="sewn":
            area=inspect(chains,ten_step_character=False)
        else:
            with np.errstate(divide="ignore",invalid="ignore"):
                area=path_summary(chains)
            if area["direct_endpoint_overlap"]<1e-10:
                area["direct_endpoint_log_ratio"]=None
            panel_differences=[]
            for chain in chains:
                panel=chain["score"]
                half=len(panel)//2
                panel_differences.append(bar(panel[half:])[0]-bar(panel[:half])[0])
            area["paired_half_difference"]=float(np.mean(panel_differences))
            area["paired_half_se"]=float(np.std(panel_differences,ddof=1)/sqrt(len(chains)))
        entries=area["per_chain"]
        for field,first,second,name in (("batch","a","b","independent_batch"),
                                        ("start","cold","hot","start")):
            halves=[[item["log_ratio"] for item in entries if item[field]==label]
                    for label in (first,second)]
            area[name+"_difference"]=float(np.mean(halves[1])-np.mean(halves[0]))
            area[name+"_difference_se"]=float(sqrt(sum(np.var(x,ddof=1)/len(x) for x in halves)))
        area["working_lower"]=exp(area["log_ratio"]-student.isf(.025,15)*area["se_working"])
        area["union_lower"]=exp(area["log_ratio"]-student.isf(.01,15)*area["se_working"])
        area["observed_trips"]=sum(x["recorded_round_trips"] for x in area["per_chain"])
        areas[kind]=area
        (DIR/f"{kind}.json").write_text(json.dumps(area,indent=2,allow_nan=False)+"\n")
    result=bounds(*[areas[k]["working_lower"] for k in JOBS])
    result["nominal_working_union_failure"]=.05
    simultaneous={}
    for side in (3,6):
        matched_file=DIR.parent/"mixed_paired_matched_data"/f"l{side}.json"
        item=json.loads(matched_file.read_text())
        purity=exp(item["log_ratio"]-student.isf(.01,item["df"])*item["se_working"])
        xi=item["character_weight_upper"]/purity
        simultaneous[f"matched_{side}"]=matched_bound(side,4 if side==3 else 8,side,
                                                       side//3,2*side//3,xi,27/8)
    simultaneous["expanded"]=bounds(*[areas[k]["union_lower"] for k in JOBS])
    result["three_boxes_union_family"]=simultaneous
    base=json.loads((DIR.parent/"mixed_paired_matched_data/l3.json").read_text())
    old_axis=json.loads((DIR.parent/"mixed_wilson_measure_data/calibrated-t3.json").read_text())
    axial_hi=float(old_box("calibrated-t3.json")[0][1])
    radius=student.isf(.015,15)
    base_p_hi=min(1.,exp(base["log_ratio"]+radius*base["se_working"]))
    base_v_lower=max(0.,(1-axial_hi)/base_p_hi)
    axis_lo, p_lo=[exp(areas[k]["log_ratio"]-radius*areas[k]["se_working"]) for k in JOBS]
    base_v=(1-exp(old_axis["paths"][0]["log_ratio"]))/exp(base["log_ratio"])
    expanded_v=(1-exp(areas["axis"]["log_ratio"]))/exp(areas["sewn"]["log_ratio"])
    result["one_volume_doubling"]=dict(base_V=base_v,expanded_V=expanded_v,
        base_V_lower=base_v_lower,expanded_V_upper=(1-axis_lo)/p_lo,
        point_cost=expanded_v/base_v**2,
        cost_upper=(1-axis_lo)/(p_lo*base_v_lower**2) if max(axis_lo,p_lo)<=1 and base_v_lower>0 else None,
        nominal_failure=.05)
    raw_hashes={f"{kind}/ladder{chain:02d}.txt.gz":hashlib.sha256(target(kind,chain).read_bytes()).hexdigest()
                for kind in JOBS for chain in range(16)}
    result["raw_files_sha256"]=raw_hashes
    result["raw_set_sha256"]=hashlib.sha256(json.dumps(raw_hashes,sort_keys=True).encode()).hexdigest()
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print({k:v for k,v in result.items() if k not in ("weights","three_boxes_union_family","raw_files_sha256")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","analyze"))
    parser.add_argument("--workers",type=int,default=12)
    args=parser.parse_args()
    if args.mode=="run":
        run(args.workers)
    else:
        analyze()
