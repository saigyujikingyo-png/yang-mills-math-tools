"""Signed old-plane cost after removing h from both factors of a scalar product."""
from itertools import product
from math import sqrt

import numpy as np

from analysis import H0, HF, PAD, SIX, heat, distance, row


def square_min(bounds):
    return distance(*bounds)**2


def enclosed(h, k, g, target, a, b, fee):
    """All inputs must hold together; h,k are signed and g is strictly positive."""
    gl, gu = g
    if gl <= 0 or g[1] < gl or a <= 0 or b <= 0:
        return {"valid": False}
    av = a-square_min(h)/gu
    bv = b-square_min(k)/gu
    if av < 0 or bv < 0:
        return {"valid": False, "reason": "incompatible simultaneous Gram bounds"}
    common = [i*j/r for i, j, r in product(h, k, g)]
    remain = sqrt(av*bv)
    prediction = [min(common)-remain, max(common)+remain]
    net = [target[0]-prediction[1]-fee, target[1]-prediction[0]+fee]
    return {"valid": True, "old_residual_product_interval": prediction,
            "orthogonal_cost_radius": remain, "source_orthogonal_upper": av,
            "reader_orthogonal_upper": bv, "net_interval": net}


def measure(report, frames):
    a = report["time"]["A"]["vacuum_high"]
    h = report["time"]["contacts"]["H"]
    h_bounds = (h["low"], h["high"])
    cost = report["space"]["costs"]
    grams = frames.mean(axis=1)[:, 0]
    if not report["primary"]["valid"]:
        return {"valid": False}
    gneg = row(-grams[:, 0, 0], .005, PAD+2*HF**2*heat(288))
    g = (-gneg["high"], cost["h_squared"]["high"])
    out = {"G": list(g), "added_lower_tail": .005, "status": "supplementary, not a fresh confirmation"}
    for name, alpha, i, combined in [("far", 1/16, 5, .0565), ("near", 1/4, 4, .0535)]:
        c = SIX[i]-alpha*H0
        k = row(grams[:, 0, :]@c, .005, (1+alpha)*(PAD+2*HF**2*heat(288)), two=True)
        t = report["time"]["contacts"][name]
        bounds = enclosed(h_bounds, (k["low"], k["high"]), g, (t["low"], t["high"]),
                          a, cost[name]["high"], report["primary"]["endpoint_fee"])
        bounds.update(K=k, risk_with_primary_layout=combined)
        if bounds["valid"]:
            bounds["net_share_lower"] = distance(*bounds["net_interval"])**2/(a*cost["Q_squared"]["high"])
        out[name] = bounds
    return out
