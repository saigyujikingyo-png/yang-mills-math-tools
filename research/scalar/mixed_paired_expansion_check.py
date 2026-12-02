"""Independent longer-run repeat of the axial shifted boundary at the doubled volume."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from math import exp, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_expansion import BETA, BINARY, DIR, bounds
from scalar.mixed_wilson_measure import bar, load_chain, path_summary


def schedule(i):
    warm = 8192 if i<6 else 12288
    return (6,6,BETA,0,25,warm,16384,4,7105534847003+161281*i,i%2,1)


def path(i):
    return DIR/"axis_repeat"/f"ladder{i:02d}.txt.gz"


def read(i):
    data = load_chain(path(i))
    keys = ("L","T","beta","branch","K","warm","measured","stride","seed","hot","shift")
    meta = data["meta"]
    values = tuple(float(meta[k]) if k=="beta" else int(meta[k]) for k in keys)
    if values!=schedule(i) or data["score"].shape!=(4096,25) or not np.isfinite(data["score"]).all():
        raise ValueError("repeat has unexpected sampling parameters or rows")
    data["batch"] = "a" if i<6 else "b"
    return data


def run(i):
    dst = path(i)
    if not dst.exists():
        dst.parent.mkdir(parents=True,exist_ok=True)
        raw = subprocess.check_output([BINARY["axis"],*map(str,schedule(i))])
        partial = dst.with_suffix(".partial")
        partial.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
        partial.replace(dst)
    read(i)


def analyze():
    first = json.loads((DIR/"axis.json").read_text())
    purity = json.loads((DIR/"sewn.json").read_text())
    baseline = json.loads(DIR.with_name("mixed_paired_expansion.json").read_text())
    data = [read(i) for i in range(12)]
    with np.errstate(invalid="ignore",divide="ignore"):
        result = path_summary(data)
    if result["direct_endpoint_overlap"]<1e-10:
        result["direct_endpoint_log_ratio"]=None
    results = result["per_chain"]
    for attr,label,name in (("batch","b","batch"),("start","hot","start")):
        groups=[[row["log_ratio"] for row in results if (row[attr]==label)==flag] for flag in (False,True)]
        result[name+"_difference"]=float(np.mean(groups[1])-np.mean(groups[0]))
        result[name+"_difference_se"]=float(sqrt(sum(np.var(g,ddof=1)/len(g) for g in groups)))
    changes=[bar(x["score"][2048:])[0]-bar(x["score"][:2048])[0] for x in data]
    result["half_difference"]=float(np.mean(changes))
    result["half_difference_se"]=float(np.std(changes,ddof=1)/sqrt(len(changes)))
    result["observed_trips"]=sum(x["recorded_round_trips"] for x in results)
    result["point"]=exp(result["log_ratio"])
    result["difference_from_first"]=result["log_ratio"]-first["log_ratio"]
    result["difference_from_first_se"]=float(np.hypot(result["se_working"],first["se_working"]))
    def lower(tail):
        return exp(result["log_ratio"]-student.isf(tail,11)*result["se_working"])
    result["working_lower"]=lower(.025)
    result["union_lower"]=lower(.01)
    result["replicate_spectrum"]=bounds(result["working_lower"],purity["working_lower"])
    result["conservative_three_boxes"]=baseline["three_boxes_union_family"]
    result["conservative_three_boxes"]["expanded"]=bounds(min(result["union_lower"],first["union_lower"]),
                                                          purity["union_lower"])
    tail=.015
    axial=min(lower(tail),exp(first["log_ratio"]-student.isf(tail,15)*first["se_working"]))
    p=exp(purity["log_ratio"]-student.isf(tail,15)*purity["se_working"])
    base_lower=baseline["one_volume_doubling"]["base_V_lower"]
    result["conservative_doubling_cost_upper"]=(1-axial)/(p*base_lower**2) if max(axial,p)<=1 else None
    result["raw_sha256"]={path(i).name:hashlib.sha256(path(i).read_bytes()).hexdigest() for i in range(12)}
    (DIR/"axis_repeat.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["point"],result["working_lower"],result["union_lower"],
          result["conservative_three_boxes"]["expanded"]["primary"],result["conservative_doubling_cost_upper"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","analyze"))
    args=parser.parse_args()
    if args.mode=="run":
        with ThreadPoolExecutor(12) as pool:
            list(pool.map(run,range(12)))
    else:
        analyze()
