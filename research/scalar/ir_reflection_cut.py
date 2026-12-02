"""Exact reflection cuts on the eight archived local Wilson loop relaxations.

Run python3 -B -m scalar.ir_reflection_cut [--json]. Bounds concern one spatial site.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from .energy_range_loop_bound import bessel_upper, heatbath_edges
from .ward_overlap_attack.local_sd import objective_for

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"math_tools"))
from tool import positive_row_correction


def terms(entries):
    return {tuple(term["path"]):F(term["coefficient"]) for term in entries}


def combine(weighted):
    out = defaultdict(F)
    for factor, vector in weighted:
        for word, value in vector.items():
            out[word] += factor*value
    return {w:v for w,v in out.items() if v}


def audit(case):
    reader, beta = case["reader"], F(case["beta"])
    target = terms(case["objective"]["objective_by_loop"])
    sd_residual = terms(case["dual"]["residual"])
    scale = F(case["primal"]["thermal_radius_feasible_fraction"])
    period = case["length"]//case["native_square_side"]
    rad = bessel_upper(6*beta)

    @cache
    def radius(word):
        return rad**len(heatbath_edges(word,reader["periods"]))

    at = {t:terms(objective_for(reader,{t:F(1)})["objective_by_loop"]) for t in range(2,period-1)}
    raw = case["raw_W_coefficients"]
    assert combine((F(value),at[int(t)]) for t,value in raw.items()) == target
    all_words = set(target)|set(sd_residual)
    for vector in at.values():
        all_words.update(vector)
    radii = {w:radius(w) for w in all_words}

    # Target coordinates at the archived point are fixed. Permit the entire verified
    # heatbath interval on every other coordinate to give the witness more freedom.
    witness = {w:scale*radii[w]*(1 if v>0 else -1) for w,v in target.items()}
    failures = {}
    for t,coeff in at.items():
        upper = sum((v*witness[w] if w in witness else abs(v)*radii[w]) for w,v in coeff.items())
        if upper < 0:
            failures[t] = upper

    def box(vector):
        return sum(abs(v)*radii[w] for w,v in vector.items())
    starts = (("box",target),("rooted_SD",sd_residual))
    before = min(box(vector) for _,vector in starts)
    assert before == F(case["primal"]["best_upper_exact"])
    cuts = [(f"W({t})",v) for t,v in at.items()]
    cuts += [(f"W({t})-2W({t+1})+W({t+2})",combine(((1,at[t]),(-2,at[t+1]),(1,at[t+2]))))
             for t in range(2,period-3)]
    def corrected(start):
        birth, current = start
        applied = []
        for label, vector in cuts:
            y, old, new = positive_row_correction(current,vector,radii)
            if new < old:
                current = combine(((1,current),(y,vector)))
                applied.append((label,str(y)))
        return box(current),birth,applied
    after,birth,applied = min(map(corrected,starts),key=lambda candidate:candidate[0])
    # Only the proposal uses floating point. Any nonnegative multipliers give a
    # valid certificate once the individual loop residuals are recomputed exactly.
    words = sorted(all_words)
    def normalized(vector):
        return np.array([float(vector.get(w,0)*radii[w]) for w in words])
    direction = combine(((1,sd_residual),(-1,target)))
    result = linprog(-normalized(target),A_ub=-np.array([normalized(row) for _,row in cuts]),
                     b_ub=np.zeros(len(cuts)),A_eq=[normalized(direction)],b_eq=[0],
                     bounds=(-1,1),method="highs")
    sd_weight = F(birth=="rooted_SD")
    if result.success:
        proposal = [max(F(),F(-float(x)).limit_denominator(65536)) for x in result.ineqlin.marginals]
        t = F(float(result.eqlin.marginals[0])).limit_denominator(65536)
        candidate = combine([(1,target),(t,direction),*((y,row) for y,(_,row) in zip(proposal,cuts) if y)])
        if box(candidate) < after:
            after,birth,sd_weight = box(candidate),"combined",t
            applied = [(label,str(y)) for y,(label,_) in zip(proposal,cuts) if y]
    certificate = combine([(1,target),(sd_weight,direction),
                           *((F(y),dict(cuts)[label]) for label,y in applied)])
    assert box(certificate) == after and all(F(y)>=0 for _,y in applied)
    assert failures and 0 <= after <= before
    return {"L":case["length"],"side":case["native_square_side"],"kind":case["kind"],
            "beta":str(beta),"starting_dual":birth,"rooted_SD_multiplier_scale":str(sd_weight),
            "old_upper":str(before),"new_upper":str(after),
            "remaining_fraction":str(after/before),"negative_W_upper":{t:str(v) for t,v in failures.items()},
            "positive_rows_added":applied}


def main():
    path = Path(__file__).with_name("ward_overlap_attack")/"local_loop_certificates.json.gz"
    with gzip.open(path,"rt") as f:
        rows = [audit(case) for case in json.load(f)]
    if "--json" in sys.argv:
        print(json.dumps(rows,ensure_ascii=False,indent=2))
    else:
        for row in rows:
            print(row["L"],row["kind"],row["beta"],"negative W",*row["negative_W_upper"],
                  "upper",f"{float(F(row['old_upper'])):.7f}",f"{float(F(row['new_upper'])):.7f}",
                  "retained",f"{float(F(row['remaining_fraction'])):.5f}")


if __name__ == "__main__":
    main()
