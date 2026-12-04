"""Recalculate statistics and exact finite-circle controls from the archived frames."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from produce import COLUMNS, DAY, DESIGN, HERE, check_inputs


COSTS = ("H1", "H2", "H4", "Htube")
PRIMITIVES = ("W", "C", "D", *COSTS)


def finite_circle():
    # Enumerate a reversible two-state, eight-step circle with one nontrivial eigenvalue 1/2.
    distribution, z = [], F(0)
    for spin in product((-1, 1), repeat=8):
        weight = F(1)
        for j in range(8):
            weight *= (2 + spin[j]*spin[(j+1)%8]) * F(1, 4)
        z += weight
        distribution.append((spin, weight))
    distribution = [(s, w/z) for s, w in distribution]
    def norm(walls):
        groups = {}
        for s, w in distribution:
            key = tuple(s[i] for i in walls)
            a, b, c, d = groups.get(key, (F(0),)*4)
            groups[key] = a+w, b+w*s[1], c+w*s[-1], d+w*s[1]*s[-1]
        if len(walls) == 2:
            assert all(b==c and b*c==a*d for a,b,c,d in groups.values())
        return sum(b*b/a for a,b,_,_ in groups.values())
    raw = sum(w*s[1]*s[-1] for s,w in distribution)
    two, one = norm((0, 4)), norm((0,))
    assert raw == two == F(68, 257) and one == F(16900, 66049)
    return {"two_wall_norm_and_reflected_pair": str(two), "one_wall_norm": str(one),
            "difference": str(two-one)}


def layout_check():
    for l in DESIGN["sides"]:
        for z in range(l):
            j = {(z+k)%l for k in (-1, 0, 1)}
            assert {(z+k)%l for k in (0, 1)} <= j
            assert (z-1)%l not in {z, (z+1)%l}
        for phase in range(6):
            cuts = [(phase+6*k, k%l) for k in range(48)]
            spec = dict(cuts)
            for t, z in cuts:
                assert spec[(t+144)%288] == z
                for u,_ in cuts:
                    if t != u:
                        distance = min((t-u)%288,(u-t)%288)
                        # The nearest staple for a three-slice tube is at distance two.
                        assert distance >= 6


def stat(x):
    x = np.asarray(x)
    return {"mean": float(x.mean()), "se": float(x.std(ddof=1)/np.sqrt(len(x)))}


def signed(c,d,h):
    n = len(c)
    return float((c.sum()**2-c@c-d.sum()*h.sum()+d@h)/(n*(n-1)))


def signed_stats(c,d,h):
    n = len(c)
    result = signed(c,d,h)
    direct = np.mean([c[i]*c[j]-d[i]*h[j] for i in range(n) for j in range(n) if i!=j])
    if not np.isclose(direct, result, rtol=2e-13, atol=1e-19):
        raise ArithmeticError("off-diagonal chain statistic disagrees")
    deletes = np.array([signed(*[np.delete(x,k) for x in (c,d,h)]) for k in range(n)])
    se = np.sqrt((n-1)/n*((deletes-deletes.mean())**2).sum())
    return {"unbiased": result, "delete_chain_se": float(se),
            "lower_four_se": float(result-4*se), "upper_four_se": float(result+4*se),
            "plug_in": float(c.mean()**2-d.mean()*h.mean())}


def angle(a2,b2):
    if not (0<=a2<=1 and 0<=b2<=1):
        return None
    cross = max(0., np.sqrt(a2*(1-b2)) - np.sqrt(b2*(1-a2)))
    return float(cross**2)


def gain_interval(prims,cost):
    def ends(key):
        s = prims[key]
        return s["mean"]-4*s["se"], s["mean"]+4*s["se"]
    w,c,d,h = (prims[k]["mean"] for k in ("W","C","D",cost))
    wl, wh = ends("W")
    cl, ch = ends("C")
    dl, dh = ends("D")
    hl, hh = ends(cost)
    gain = None if d<=0 or w<=0 or h<0 else angle(c*c/(d*w), min(h/w,1.))
    # A conservative arithmetic conversion conditional on all four marginal intervals.
    # If the D interval reaches zero, do not claim a positive fraction of this norm.
    lower = None
    if wl>0 and dl>0 and dh>0 and hh>=0:
        absmin = max(0.,cl,-ch)
        lower = angle(min(1.,absmin**2/(wh*dh)), min(1.,hh/wl))
    return {"angle_at_means": gain, "angle_lower_from_four_marginal_four_se_ranges": lower}


def side_summary(frames):
    k = COLUMNS.index
    m = frames.mean(axis=1)
    lookup = {c:m[:,k(c)] for c in COLUMNS}
    moments = {c:stat(x) for c,x in lookup.items()}
    checks = {"C_raw_minus_conditioned": ("C_raw","C"),
              "D_raw_minus_conditioned": ("D_raw","D"), "gKe_minus_H1": ("g_Ke_g","H1"),
              "sample_W_minus_full_W": ("W_thin_sample","W"),
              "sample_H1_minus_full_H1": ("H1_thin_sample","H1"),
              "H1_minus_H2": ("H1","H2"), "H2_minus_H4": ("H2","H4"),
              "H2_minus_Htube": ("H2","Htube"), "H4_minus_Htube": ("H4","Htube")}
    for cost in COSTS[1:]:
        checks[f"{cost}_diagonal_minus_H1"] = (f"{cost}_branch_diagonal","H1")
    out = {"frames_shape": list(frames.shape), "moments": moments,
           "checks": {name:stat(lookup[a]-lookup[b]) for name,(a,b) in checks.items()},
           "covariance_order": list(PRIMITIVES),
           "covariance_of_grand_means": (np.cov([lookup[p] for p in PRIMITIVES])/len(m)).tolist()}
    out["signed_screen"] = {}
    for key in COSTS:
        values = signed_stats(lookup["C"],lookup["D"],lookup[key])
        values.update(gain_interval(moments,key))
        positive_d = moments["D"]["mean"] - 4*moments["D"]["se"] > 0
        values["passes_exploratory_positive_rule"] = bool(positive_d and values["lower_four_se"]>0)
        out["signed_screen"][key] = values
    splits = {}
    for key in PRIMITIVES:
        cold, hot = lookup[key][::2], lookup[key][1::2]
        splits[key] = {
            "hot_minus_cold": float(hot.mean()-cold.mean()),
            "hot_minus_cold_se": float(np.hypot(stat(cold)["se"],stat(hot)["se"])),
            "late_minus_early": stat(frames[:,frames.shape[1]//2:,k(key)].mean(1)
                                     -frames[:,:frames.shape[1]//2,k(key)].mean(1))}
    out["start_and_time_diagnostics"] = splits
    return out


def compute(path):
    check_inputs()
    layout_check()
    with np.load(path,allow_pickle=False) as archive:
        rows, old = archive["fresh"], archive["anchors"]
        assert tuple(archive["columns"]) == tuple(COLUMNS) and np.isfinite(rows).all()
    assert rows.shape == (2,DESIGN["chains"],DESIGN["frames"],len(COLUMNS))
    historical = np.load(DAY/"slow-source/magnetic.npz", allow_pickle=False)["obs"][:, :2, :2]
    assert old.shape == historical.shape
    anchor_error = float(np.max(np.abs(old-historical)))
    assert anchor_error<1e-13
    return {"design_sha256": sha256((HERE/"design.json").read_bytes()).hexdigest(),
            "frame_file_sha256": sha256(path.read_bytes()).hexdigest(),
            "historical_anchor_max_abs": anchor_error, "two_state_circle": finite_circle(),
            "sides": {str(side):side_summary(a) for side,a in zip(DESIGN["sides"],rows)}}


def close_tree(actual, ref):
    if isinstance(ref, dict):
        return actual.keys()==ref.keys() and all(close_tree(actual[k],v) for k,v in ref.items())
    if isinstance(ref, list):
        return len(actual)==len(ref) and all(close_tree(x,y) for x,y in zip(actual,ref))
    if isinstance(ref, float):
        return bool(np.isclose(actual,ref,atol=1e-18,rtol=1e-12))
    return actual == ref


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frames",type=Path,default=HERE/"frames.npz")
    p.add_argument("--write",type=Path,help="save the computed JSON to a new file")
    args=p.parse_args()
    result=compute(args.frames)
    if args.write:
        with args.write.open("x") as out:
            json.dump(result,out,indent=2,ensure_ascii=False,allow_nan=False)
            out.write("\n")
    else:
        expected=json.loads((HERE/"results.json").read_text())
        if not close_tree(result,expected):
            raise ValueError("archived results disagree with recomputation")
    print("original magnetic anchor maximum absolute difference",result["historical_anchor_max_abs"])
    for side,s in result["sides"].items():
        print("side",side,"D",s["moments"]["D"])
        for key,row in s["signed_screen"].items():
            print(key, "signed", row["unbiased"], "+/-", row["delete_chain_se"],
                  "fraction", row["angle_at_means"], "working lower",
                  row["angle_lower_from_four_marginal_four_se_ranges"])
