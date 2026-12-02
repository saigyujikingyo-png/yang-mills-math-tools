"""Exact upper windows for the six time pairs of a 12-step thermal transfer."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import comb

from .ir_two_link_window import gauge_time_weights, linear_substitution, moment_twins


CUTOFF = F(5, 9)
CAP = F(1, 64)
ROW = {2: 2, 3: -19, 4: 49, 6: -31}
TIGHT_ROW = {3: F(352, 9), 4: F(-3160, 9), 5: F(10240, 9), 6: F(-7423, 9)}
COUNTER_ATOMS = (F(1, 1024), F(1, 12), F(9, 16), F(63, 64))


def kernel(x, k):
    return (x**(k - 1) + x**(11 - k)) / (1 + x**10)


def value(poly, x):
    return sum(c * x**j for j, c in poly.items())


def bernstein(poly, start, end):
    shifted = linear_substitution(poly, F(start), F(end))
    degree = max(shifted)
    return [sum(F(comb(j, i), comb(degree, i)) * shifted[i] for i in range(j + 1))
            for j in range(degree + 1)]


def verify_envelopes():
    # In u=x+1/x, the denominator x^5+x^-5 is strictly positive.
    den = {5: 1, 3: -5, 1: 5}
    poly = {4: 2, 3: -19, 2: 41, 1: 57, 0: -156}
    quotient = {4: -1, 2: -14, 1: 13, 0: 78}
    edge = CUTOFF + 1 / CUTOFF
    assert gauge_time_weights(linear_substitution(poly, F(2), F(3))) == ROW
    # The two polynomials have degree at most five, so six distinct exact tests suffice.
    for u in range(2, 8):
        assert value(poly, u) - value(den, u) == (u - 2) * value(quotient, u)
    for lo, hi in ((2, 4), (4, 5)):
        assert min(bernstein(poly, lo, hi)) > 0
    assert min(linear_substitution(poly, F(5), F(6)).values()) > 0
    assert min(bernstein(quotient, 2, edge)) == F(630704, 4100625)
    assert kernel(F(0), 1) == 1 and sum(c * kernel(F(0), k) for k, c in ROW.items()) == 0

    # D(v)/(1-2v/3)^2 has nonnegative power series on [0,16/45].
    v = edge - 2
    folded_den = linear_substitution(den, F(2), F(3))
    assert list(folded_den.values()) == [2, 25, 50, 35, 10, 1]
    secant = (value(folded_den, v) / (1 - 2*v/3)**2 - 2) / v
    assert 0 < v < F(3, 2) and 0 < secant < 86 < 88
    tight = {0: F(2), 1: F(88) - F(8, 3), 2: F(8, 9) - F(352, 3), 3: F(352, 9)}
    assert gauge_time_weights(tight) == TIGHT_ROW


def matching_weights(times, moments):
    rows = [[kernel(x, k) for x in COUNTER_ATOMS] + [moments[k - 1]] for k in times]
    for col in range(4):
        pivot = next(i for i in range(col, 4) if rows[i][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        divisor = rows[col][col]
        rows[col] = [v / divisor for v in rows[col]]
        for i, row in enumerate(rows):
            if i != col:
                factor = row[col]
                rows[i] = [v - factor * b for v, b in zip(row, rows[col], strict=True)]
    weights = tuple(row[-1] for row in rows)
    assert min(weights) > 0 and sum(weights) == 1
    for k in times:
        assert sum(w * kernel(x, k) for w, x in zip(weights, COUNTER_ATOMS)) == moments[k - 1]
    return weights


def exact_checks():
    verify_envelopes()
    cases = moment_twins()["thermal_measures"]
    comparison = []
    for case in cases:
        moments = tuple(map(F, case["W_over_W1"]))
        tail = sum(F(w) for x, w in zip(case["atoms"], case["weights"]) if F(x) >= CUTOFF)
        plain = sum(c * moments[k - 1] for k, c in ROW.items())
        tight = sum(c * moments[k - 1] for k, c in TIGHT_ROW.items())
        assert min(plain, tight) >= tail
        comparison.append({"L_over_W1": str(case["L_over_W1"]), "tail": str(tail),
                           "integer_row": str(plain), "tighter_row": str(tight)})
    assert max(map(F, (comparison[0]["integer_row"], comparison[0]["tighter_row"]))) < CAP
    assert F(comparison[1]["tail"]) > CAP
    assert F(comparison[0]["L_over_W1"]) < 0 < F(comparison[1]["L_over_W1"])

    # W1 and every choice of three nontrivial times admit a positive opposing law.
    m_minus = tuple(map(F, cases[0]["W_over_W1"]))
    counterexamples = {}
    for other in combinations(range(2, 7), 3):
        w = matching_weights((1,) + other, m_minus)
        tail = sum(wj for wj, x in zip(w, COUNTER_ATOMS) if x >= CUTOFF)
        assert tail > F(9, 500) > CAP
        counterexamples["".join(map(str, other))] = {
            "weights": list(map(str, w)), "tail": str(tail)}
    return {"cutoff": str(CUTOFF), "cap": str(CAP), "integer_row": ROW,
            "calibration": comparison, "counterexample_atoms": list(map(str, COUNTER_ATOMS)),
            "counterexamples": counterexamples}


def archived_contrast():
    import numpy as np
    from .ir_fifth_chains import interval
    from .ir_fifth_window import ARCHIVE, DESIGN

    design = json.loads(DESIGN.read_text())
    assert design["geometry"] == [4, 4, 4, 12] and F(design["beta"]) == F("2.299188")
    assert F(design["ratio_cutoff"]) == CUTOFF and F(design["tail_cap"]) == CAP
    digest = sha256(ARCHIVE.read_bytes()).hexdigest()
    assert digest == "fa0ba67038e5e81b7aacb824a67ab77dfde3b5afd6bac79251830524b8383abd"
    with np.load(ARCHIVE, allow_pickle=False) as source:
        frames = source["window"]
        assert frames.shape == (16, 384, 12) and np.isfinite(frames).all()
        chains = frames.mean(axis=1)
    w1 = chains[:, 0]
    upper = sum(c * chains[:, 5 + k] for k, c in ROW.items())
    contrast = upper - float(CAP) * w1
    frozen = chains[:, 10] - float(CAP * kernel(CUTOFF, 5)) * w1
    return {"source_sha256": digest, "exploratory": interval(contrast),
            "cold_hot_means": [float(contrast[::2].mean()), float(contrast[1::2].mean())],
            "ratio_of_means": float(upper.mean()/w1.mean()), "preregistered": interval(frozen)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--holdout", action="store_true", help="Also evaluate the archived 16-chain contrast.")
    cli.add_argument("--json", action="store_true", help="Include every rational weight and numerator.")
    args = cli.parse_args()
    result = exact_checks()
    if args.holdout:
        result["holdout"] = archived_contrast()
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        for row in result["calibration"]:
            print({k: float(F(v)) for k, v in row.items()})
        print("three-time counterexample tails", [float(F(s["tail"])) for s in result["counterexamples"].values()])
        if args.holdout:
            print(json.dumps(result["holdout"], indent=2))
