"""Reconstruct both matched neutral heat purities, including the old diagnostics."""
from hashlib import sha256
from pathlib import Path
import json
import math
import sys

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT))
from scalar.mixed_wilson_measure import load_chain
from scalar.mixed_paired_sewn import inspect

DATA=ROOT/"scalar/mixed_paired_center_sewn_data"


def refit(side):
    prev=json.loads((DATA/f"l{side}.json").read_text())
    chains=[]
    for n in range(16):
        p=DATA/f"l{side}"/f"ladder{n:02d}.txt.gz"
        assert sha256(p.read_bytes()).hexdigest()==prev["raw_sha256"][p.name]
        row=load_chain(p)
        k=17 if side==3 else 49
        config=(k,4096 if n<8 else 8192,12288,4,5829143910031+1000003*side+282559*n,n%2,
                side,side,2.299188 if side==3 else 2.510363)
        keys="K warm measured stride seed hot L T beta".split()
        assert tuple(float(row["meta"][s]) for s in keys)==config
        assert row["meta"]["center_sewn"]=="1" and row["score"].shape==(3072,k)
        assert np.isfinite(row["score"]).all()
        row["batch"]="a" if n<8 else "b"
        chains.append(row)
    r=inspect(chains,ten_step_character=False)
    # The generic estimator only reads scores. The metadata above checks the center projection.
    for key in ("log_ratio","se_working","hot_minus_cold","hot_minus_cold_se",
                "paired_half_difference","paired_half_se","min_trips_per_label"):
        assert abs(r[key]-prev[key])<1e-10,key
    lo=math.exp(r["log_ratio"]-t.isf(.025,15)*r["se_working"])
    assert abs(lo-prev["neutral_only"]["purity_lower"])<1e-11
    lower=math.floor(lo*10**9)
    return {"ladders":len(chains),"saved_rows":3072*len(chains),"windows":k,
            "hot_minus_cold":r["hot_minus_cold"],"hot_minus_cold_se":r["hot_minus_cold_se"],
            "min_trips":int(r["min_trips_per_label"]),
            "all_trips":sum(int(x["recorded_round_trips"]) for x in r["per_chain"]),
            "minimum_overlap":float(min(r["adjacent_overlap"])),
            "half_difference":r["paired_half_difference"],"half_difference_se":r["paired_half_se"],
            "log_purity":r["log_ratio"],"log_se":r["se_working"],"purity":math.exp(r["log_ratio"]),
            "neutral_lower_billionths":lower}


def report():
    return {str(L):refit(L) for L in (3,6)}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
