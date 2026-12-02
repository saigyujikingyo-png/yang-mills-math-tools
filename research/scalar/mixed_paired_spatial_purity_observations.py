"""Translate already frozen opposite-slice scores into impurity and spatial-cost lower bounds."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent


def transfer_check():
    rng = np.random.default_rng(4205803)
    errors = []
    for n in (3, 5, 8):
        a = rng.uniform(.1, 1., (n, n))
        transfer = a@a.T + np.eye(n)*n
        k = transfer@transfer
        joint = k**2/np.trace(k@k)
        rho = joint.sum(axis=1)
        independent = rho[:, None]*rho
        conditional = joint/rho[:, None]
        actual = np.trace(np.linalg.matrix_power(k, 4))/np.trace(k@k)**2
        aff = np.sqrt(conditional) @ np.sqrt(conditional).T
        errors.append(abs(rho@(aff**2)@rho-actual))
        for f in [rng.normal(size=(n, n)), (joint-independent)/(joint+independent)]:
            gap = ((joint-independent)*f).sum()
            second = ((joint+independent)*f**2).sum()
            assert gap**2/(2*second) < 1-actual
        event_gap = ((joint-independent)*(joint>independent)).sum()
        assert event_gap**2 < 1-actual
    return max(errors)


def translated(period):
    source = HERE/"mixed_paired_spatial_information_probe_data"/f"results_m{period}.json"
    j = json.loads(source.read_text())
    main = j["methods"]["main"]["frozen_score_moments"]
    gap, second = main["score_gap"], main["second_sum"]
    t975 = t.ppf(.975, len(j["validation"])-1)
    small = max(0., gap["value"]-t975*gap["se"])
    large = second["value"]+t975*second["se"]
    impurity = small**2/(2*large)
    assert abs(4*impurity-main["cauchy_lower95_union"]) < 2e-12
    event = main["event_gap"]
    binary = max(0., event["value"]-t.ppf(.95, len(j["validation"])-1)*event["se"])**2
    n = 2*j["L"]**3+1
    # 1-sqrt(1-z) = z / (1+sqrt(1-z)).
    cost = impurity/(1+math.sqrt(1-impurity))
    return {"period": period, "side": j["L"], "chords": n, "event_impurity_lower_working": binary,
            "score_impurity_lower_working": impurity, "score_purity_upper_working": 1-impurity,
            "total_ordinary_affinity_cost_lower_working": cost,
            "per_chord_lower_working": cost/n}


if __name__ == "__main__":
    results = {"finite_transfer_max_error": transfer_check(), "grids": [translated(m) for m in (6, 12)]}
    Path(__file__).with_suffix(".json").write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results, indent=2))
