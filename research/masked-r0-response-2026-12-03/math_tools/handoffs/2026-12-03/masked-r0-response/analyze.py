"""One prespecified score, two mask costs, separate whole-chain events by volume."""
import json
from math import sqrt

import numpy as np
from scipy.stats import t

from replay import HERE, digest, provenance


def report():
    pin = json.loads((HERE / "pin-certificate.json").read_text())["2.299188"]
    prior = HERE.parent / "z2-color-paths" / "wall-results.json"
    assert digest(prior) == "17b9f478878b921195dd56cdb1cc5129e6761c4c670dde6280fda1b8f2edc365"
    old = json.loads(prior.read_text())["boxes"]
    raw = HERE / "chains.npz"
    with np.load(raw, allow_pickle=False) as z:
        for key, val in provenance().items():
            assert str(z[key]) == val
        frames = z["frames"]
    assert frames.shape == (2, 48, 64, 8) and np.isfinite(frames).all()
    qlo, qhi = pin["baseline_q"]
    lam = pin["uniform_extra_lower"]
    assert lam > .015 and lam*(2*qlo-lam) > .015
    crit = float(t.isf(.02/3, 47))
    beta = 2.299188
    thermal = .43**33 + .43**36
    boxes = {}
    for i, side in enumerate((4, 6)):
        chain = frames[i].mean(axis=1)
        estimate = chain.mean(axis=0)
        se = chain.std(axis=0, ddof=1)/sqrt(len(chain))
        scalar_bound = (6+12*beta)**2/2
        envelopes = np.array([side**3*(6+4/64)*(3+6*beta), scalar_bound/.015, scalar_bound/.015])
        endpoints = []
        for col, bound in zip((0, 2, 3), envelopes):
            pad = thermal*bound + 1e-9
            endpoints.append(dict(mean=estimate[col], whole_chain_se=se[col], thermal_fp_padding=pad,
                                  upper=estimate[col]+crit*se[col]+pad))
        J, C1, C2 = (s["upper"] for s in endpoints)
        assert C1>0 and C2>0
        magnitude = max(0., -J)
        r0 = old[str(side)]["waves"]["r0"]
        bx, bw = r0["single_slice_score_lower"], r0["column_lower"]
        rows = {}
        for m, cost, unif in [(1, C1, lam), (2, C2, lam*(2*qlo-lam))]:
            baseline = (1-qhi**m)*bw
            fresh = magnitude**2/cost
            from_previous = unif*bx
            rows[str(2*m)] = dict(old_wall_base=baseline, uniform_multiplier=unif,
                old_data_only_extra=from_previous, fresh_score_extra=fresh,
                joint_lower=baseline+max(from_previous, fresh),
                percent_over_old_certified_baseline=100*max(from_previous, fresh)/baseline)
        boxes[str(side)] = dict(chain_count=48, score=endpoints[0], inverse_cost_one=endpoints[1],
            inverse_cost_both=endpoints[2], descriptive=dict(mean_score_cost=estimate[1],
            avg_lower_weight_one=estimate[4], avg_lower_weight_two=estimate[5],
            raw_pin_squared=estimate[6], conditional_lower_pin_squared=estimate[7],
            cold_hot_J=[float(chain[parity::2,0].mean()) for parity in (0,1)]),
            old_Bx_lower=bx, old_Bwall_lower=bw, dirichlet_by_steps=rows)
    return dict(design=digest(HERE / "design.json"), raw=digest(raw), t_one_sided=crit,
                risks_per_box=dict(new_three_rows=.02, archived_purity=.015, old_wall_rows=.035),
                boxes=boxes)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
