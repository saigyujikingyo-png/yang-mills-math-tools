"""Read the three frozen upstream archives; performs no Wilson updates."""
import hashlib
import json
from fractions import Fraction as Q
from math import ceil, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT))
from scalar import shear_microstep_same_source as old


def extract():
    a = old.report(old.DATA)
    b = old.confirmation(old.CONFIRM)
    with np.load(old.original.RAW, allow_pickle=False) as data:
        frame = data["frames"]
    output = {
        "commit": "f2a6223398f5ac0e0e7c8f19bba80a4705204a29",
        "input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (old.original.RAW, old.DATA, old.CONFIRM)},
        "boxes": {},
    }
    for side, box in zip((4, 6), frame.mean(axis=2)):
        sidekey = str(side)
        x = a["boxes"][sidekey]
        oldz = x["projected"]["2"]
        confirm = b["boxes"][sidekey]
        data = {j: box[:, 16+i] for i, j in enumerate(old.original.LAGS)}
        w0, w4, w8, w12 = [data[j] for j in (0, 4, 8, 12)]
        crit = t.isf(.05/(4*x["working_rows_per_box"]), 11)
        def interval(row, weight):
            pad = (crit*row.std(ddof=1)/sqrt(12)
                   + weight*36*side**3*(.43**33+.43**36) + 1e-11)
            return [float(row.mean()-pad), float(row.mean()+pad)]
        D, b2 = interval(w0-2*w4+w8, 4), interval(w8-w12, 2)
        assert D[0] > 0
        u = old.times(b2, [1/D[1], 1/D[0]])
        assert u[1] >= 0
        N = oldz["norm_interval_after_positivity"]
        floor = confirm["seven_frozen_bounds"][3]*confirm["normalized_projected_norm_squared_lower"]["2"]
        assert 0 < floor < N[1]
        margins = confirm["seven_frozen_bounds"]
        mean_cap = Q(ceil(1e6*(.1-margins[2]/margins[6])), 10**6)
        # b2-u D <= (u/m) E(x-m) from the pointwise check in the tool card.
        caps = []
        for i in range(2048):
            lo, hi = Q(i,2048), Q(i+1,2048)
            den = 1-mean_cap*(2*hi**3-lo**7)
            assert den>0
            caps.append(mean_cap*hi**7*(1-lo**4)/den)
        new_u = Q(ceil(10**9*max(caps)),10**9)
        output["boxes"][sidekey] = {
            "u": [max(0., float(u[0])), min(float(u[1]), float(new_u))],
            "u_old_rectangle": u.tolist(),
            "mean_P_upper_rational": str(mean_cap), "u_moment_upper_rational": str(new_u),
            "wprime_norm": D, "b2": b2, "z2_norm_sq": [floor, N[1]],
            "old_scaled_endpoint": oldz["scaled_endpoint_average_interval"],
            "old_scaled_fraction_cap": oldz["scaled_color_fraction_if_nonzero"][1],
            "log10_fixed_x_floor": confirm["all_n_scaled_fixed_x_parity_lower_power_of_ten"],
            "reference_two_spin_controls": x["two_spin_controls_all_19"],
            "old_box_risks": {"moments": .025, "denominator": .01, "purity": .015}
        }
    return output


if __name__ == "__main__":
    print(json.dumps(extract(), indent=2, allow_nan=False))
