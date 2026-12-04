"""Reconstruct all frozen chain endpoints from their signed same-source factors."""
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design.json").read_text())
RISK = DESIGN["intervals"]
C = np.array([1, -44, 256], dtype=float) / 256
PAD = 2e-9
MF = 2 * sqrt(216)
HF = 12
H0 = np.eye(6)[0]
SIX = np.eye(6)
OLD = HERE.parents[3] / "scalar" / "mixed_paired_expansion_data"


def heat(j):
    # The trace bound uses at least one complete six-step short circle.
    assert j >= 6
    return .256 ** (j // 6) * .797 ** (j % 6)


def purity():
    data = json.loads((OLD / "sewn.json").read_text())
    assert (data["L"], data["T"], data["beta"]) == (6, 6, 2.299188)
    assert len(data["per_chain"]) == 16
    p = exp(data["log_ratio"] - student.isf(RISK["thermal_purity"], 15) * data["se_working"])
    assert p > (1+.256**2) / (1+.256)**2 and .797**6 > .256
    return float(p)


def whole(x):
    return x.reshape(len(x), -1).mean(axis=1)


def row(x, risk, pad=0, two=False):
    x = np.array(x, dtype=float)
    mean = x.mean()
    se = x.std(ddof=1) / sqrt(len(x))
    fee = student.isf(risk / (2 if two else 1), len(x)-1) * se + pad
    out = {"mean": float(mean), "se": float(se), "high": float(mean+fee),
           "risk": risk, "pad": float(pad), "cold": float(x[::2].mean()),
           "hot": float(x[1::2].mean())}
    groups = (x[::2], x[1::2])
    shift_se = sqrt(sum(g.var(ddof=1)/len(g) for g in groups))
    out["hot_minus_cold_se"] = float(shift_se)
    out["hot_minus_cold_t"] = float((groups[1].mean()-groups[0].mean())/shift_se) if shift_se else 0.
    if two:
        out["low"] = float(mean-fee)
    return out


def distance(lo, hi):
    assert lo <= hi
    return max(0., lo, -hi)


def temporal(raw):
    m = raw[..., :15].reshape(*raw.shape[:-1], 5, 3)
    s = raw[..., 15:27].reshape(*raw.shape[:-1], 2, 2, 3)
    wall = raw[..., 27:]
    left = np.roll(m, 1, axis=2)[..., [4, 3, 2], :]
    right = m[..., :3, :]
    lcoef = np.einsum("...jn,j->...n", left, C)
    rcoef = np.einsum("...jn,j->...n", right, C)
    square = whole(lcoef*rcoef)
    ordered = np.einsum("cfwin,cfwjn->cij", left, right) / (3*raw.shape[1]*raw.shape[2])
    np.testing.assert_allclose(np.einsum("i,cij,j->c", C, ordered, C), square,
                               rtol=1e-11, atol=8e-19)
    s_pos = s[..., 0, :, :]
    s_neg = np.roll(s, 1, axis=2)[..., 1, :, :]
    ml = np.concatenate((wall[..., None, :], left[..., :2, :]), axis=-2)
    mr = np.concatenate((wall[..., None, :], right[..., :2, :]), axis=-2)
    signed = (np.einsum("cfwjn,cfwkn->cjk", ml, s_pos) +
              np.einsum("cfwjn,cfwkn->cjk", mr, s_neg))/(6*raw.shape[1]*raw.shape[2])
    masses = np.einsum("j,cjk->ck", C, signed)
    a = row(square, RISK["A_upper"], PAD * abs(C).sum()**2)
    a["vacuum_high"] = a["high"] * (1 + heat(288))
    raw_pad = float(sum(abs(w)*(PAD+MF*HF*(heat(288-j)+heat(288)))
                        for j, w in enumerate(C, 1)))
    pairs = {}
    for name, coef, alpha, tail in [("H", (1, 0), 0, "H_two_sided"),
                                    ("far", (-1/16, 1), 1/16, "Q1_minus_h16_two_sided"),
                                    ("near", (-1/4, 1), 1/4, "Q0_minus_h4_two_sided"),
                                    ("Q_minus_h2", (-1/2, 1), 1/2, "Q_minus_h2_two_sided")]:
        pairs[name] = row(masses @ coef, RISK[tail], raw_pad*(1+alpha), two=True)
    return {"A": a, "contacts": pairs, "uncontracted_M_M": ordered.mean(axis=0).tolist(),
            "uncontracted_M_hQ": signed.mean(axis=0).tolist()}


def spatial(raw):
    mean = raw.mean(axis=1)
    gram, reflected = mean[:, 0], mean[:, 1]
    diff = abs(gram[:, [0, 3], :] - reflected[:, [0, 3], :]).max()
    assert diff <= 3e-12 and np.max(abs(raw - raw.swapaxes(-1, -2))) < 2e-12
    sources = [("far", SIX[5]-H0/16, "D1_reflection_upper"),
               ("near", SIX[4]-H0/4, "D0_reflection_upper"),
               ("shift_h", SIX[1]-H0/16, "h1_minus_h16_reflection_upper")]
    out = {}
    for name, c, tail in sources:
        r = np.einsum("i,cij,j->c", c, reflected, c)
        out[name] = row(r, RISK[tail], (PAD+2*HF**2*heat(288))*abs(c).sum()**2)
    for name, i, tail in [("h_squared", 0, "h_squared_upper"), ("Q_squared", 5, "Q_squared_upper")]:
        out[name] = row(gram[:, i, i], RISK[tail], PAD+2*HF**2*heat(288))
    np.testing.assert_allclose(gram[:, 4, 4], gram[:, 5, 5], atol=3e-12, rtol=0)
    return {"costs": out, "same_side": gram.mean(axis=0).tolist(),
            "reflection": reflected.mean(axis=0).tolist(), "fixed_row_discrepancy": float(diff)}


def interval(name, alpha, bounds, cost, q2, a, endpoint, h):
    b = cost["high"]
    if min(a, b, q2) <= 0:
        return {"valid": False, "reason": "nonpositive working upper on a required positive moment"}
    root = sqrt(a*b)
    lo, hi = bounds
    diff = distance(lo, hi)
    signed = [(alpha-.5)*h["high"] - root, (alpha-.5)*h["low"] + root]
    after = [lo-root-endpoint, hi+root+endpoint]
    return {"valid": True, "net_interval": after,
            "net_share_lower": distance(*after)**2/(a*q2), "old_cauchy_error": root,
            "signed_old_for_reader_minus_h2": signed,
            "A_sufficient_from_frozen_contact": (diff/(sqrt(b)+4*HF*sqrt(heat(192))))**2,
            "B_sufficient_at_current_A": max(0., diff-endpoint)**2/a,
            "contact_distance_to_zero": diff, "reader": name}


def study():
    time_file = HERE/"time.npz"
    space_file = HERE/"space.npz"
    with np.load(time_file, allow_pickle=False) as x, np.load(space_file, allow_pickle=False) as y:
        ix, iy = x["ids"], y["ids"]
        assert ix.shape == (32, 16, 2) and iy.shape == (24, 24, 2)
        all_ids = np.vstack((ix.reshape(-1, 2), iy.reshape(-1, 2)))
        assert len(np.unique(all_ids, axis=0)) == len(all_ids)
        assert x["blocks"].shape == (32, 16, 48, 30) and y["gram"].shape == (24, 24, 2, 6, 6)
        t = temporal(x["blocks"])
        s = spatial(y["gram"])
    a = t["A"]["vacuum_high"]
    h = t["contacts"]["H"]
    costs = s["costs"]
    results = {"purity_lower": purity(), "time": t, "space": s,
               "sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in (time_file, space_file)}}
    if min(a, costs["h_squared"]["high"], costs["Q_squared"]["high"]) <= 0:
        results["primary"] = {"valid": False, "reason": "nonpositive required working upper"}
        return results
    fee = min(4*HF*sqrt(a*heat(192)), 16*HF*MF*sum(abs(C))*heat(192))
    old = max(0., distance(h["low"], h["high"])-fee)**2/(a*costs["h_squared"]["high"])
    results["primary"] = {"valid": True, "endpoint_fee": fee, "old_share_lower": old,
                          "old_risk": .035, "all_frozen_risk": sum(RISK.values())}
    for name, alpha, risk in [("far", 1/16, .0465), ("near", 1/4, .0435),
                              ("shift_h", 1/16, .0375)]:
        hs = name == "shift_h"
        pair = h if hs else t["contacts"][name]
        scale = 1-alpha if hs else 1.
        bounds = (scale*pair["low"], scale*pair["high"])
        q2 = costs["h_squared" if hs else "Q_squared"]["high"]
        result = interval(name, alpha, bounds, costs[name], q2, a, fee, h)
        if result["valid"]:
            result.update(orthogonal_sum_lower=old+result["net_share_lower"], joint_risk=risk)
        results["primary"][name] = result
    return results


if __name__ == "__main__":
    print(json.dumps(study(), indent=2, allow_nan=False))
