"""Replay a shifted Dirichlet square on the frozen spatial-tail archives."""

import json
from fractions import Fraction as F
from math import comb

import numpy as np

from .shear_tail_benchmark import HOLD, PAIRS, TRAIN, chain_table, gram, rationalized_solve
from .shear_tail_experiment import STAGE


def coefficients(k, weights):
    row = [F(0)] * 50
    for i, weight in enumerate(weights):
        row[30 + 4 * (k + 1) + i] += 2 * weight
        row[30 + 4 * (k + 2) + i] -= 2 * weight
    for j, (u, v) in enumerate(PAIRS):
        if v < len(weights):
            product = weights[u] * weights[v] * (1 if u == v else 2)
            row[10 * k + j] -= product
            row[10 * (k + 1) + j] += product
    return row


def continuous_control():
    # Two orthogonal copies of the density 6(1-t)^5, X = B t.
    result = []
    for edge in (F(4, 5), F(1)):
        def moment(j):
            return edge**j / comb(j + 6, 6)

        for k in (0, 1, 8, 64, 256):
            # H=(X v,X w)/2, v and w in the two copies.
            cross = (moment(k + 2) - moment(k + 3)) / 2
            cost = (moment(k + 2) - moment(k + 3)) / 2
            score = (2 * cross - cost) / moment(k + 2)
            assert 2 * score == 1 - edge * F(k + 3, k + 9)
            result.append([str(edge), k, str(score)])
    return result


def two_node_check():
    bench = json.loads((STAGE / "benchmark.json").read_text())
    profile = json.loads((STAGE / "profile.json").read_text())
    a, b, radius = F(bench["tangent"]), F(4, 5), F(1, 512)
    ell = F(bench["normalized_old_moments"][0][0])
    p_lo, p_hi = F(bench["sharp_primal_lower"]), F(bench["root_upper"])
    y_lo, y_hi = [(ell - b*p)/(1-p) for p in (p_hi, p_lo)]
    assert a < y_lo <= y_hi < b
    old_lo = (1-p_hi)*(y_lo-a)**2*(b-y_hi)**2
    old_hi = (1-p_lo)*(y_hi-a)**2*(b-y_lo)**2
    lower = F(profile["relative_annihilator_norm_squared_lower"])
    band_max = radius*(b-a+radius)
    global_max = max(a*b, (b-a)**2/4, (1-a)*(1-b))
    outside = (lower-band_max**2)/(global_max**2-band_max**2)
    assert F(117,10**21) < old_lo <= old_hi < F(119,10**21)
    assert outside > F(2338051,10**10)
    return {"old_extremizer_residual_bracket": [float(old_lo), float(old_hi)],
            "radius": str(radius), "outside_mass_lower_exact": str(outside)}


def report():
    train = chain_table(TRAIN, "training").mean(axis=0)
    holdout = chain_table(HOLD, "holdout")
    grams = gram(train)[:, :2, :2]
    pairs = train[30:46].reshape(4, 4)[:, :2]
    rows = []
    for k in (0, 1):
        weights = rationalized_solve(grams[k] - grams[k + 1],
                                     pairs[k + 1] - pairs[k + 2], 1.0)
        row = coefficients(k, weights)
        values = holdout @ np.array(row, dtype=float)
        rows.append({
            "k": k, "weights_M_R": list(map(str, weights)),
            "score_mean": float(values.mean()),
            "score_chain_se": float(values.std(ddof=1) / np.sqrt(len(values))),
            "W_k_plus_2_mean": float(holdout[:, 48 + k].mean()),
            "even_odd_chain_means": [float(values[i::2].mean()) for i in (0, 1)],
        })
    return {"method": "retrospective, unnormalized whole-chain means",
            "rows": rows, "continuous_controls_exact": continuous_control(),
            "rounded_node_check": two_node_check()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
