"""One-sided physical confidence bounds for the five-site signed first bin."""

import argparse
import gzip
import hashlib
import json
from itertools import product
from math import exp, log
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import t as student

try:
    from .mixed_odd_volume_last_bounds import (
        AXIS2, CHARACTERS, COUNTS, FACE21, ONE, ORBITS, ROOT, ROWS, SIGNS,
        X, Y, conditional_data, log_data,
    )
except ImportError:
    from mixed_odd_volume_last_bounds import (
        AXIS2, CHARACTERS, COUNTS, FACE21, ONE, ORBITS, ROOT, ROWS, SIGNS,
        X, Y, conditional_data, log_data,
    )


OLD_TAIL = 1 / 720
D_TAIL = 11 / 1440
DEN = COUNTS @ CHARACTERS
SIGNED = (COUNTS * SIGNS) @ CHARACTERS
BASE = [-entry for entry in ROWS.values()]
DESIGN_SHA = "ab677312905e461cdf89138a4c3bdaef88e8b6d8a36a73a16cf2a161cada2ef8"


def quantile_bound(data, tail, sign):
    estimate, se, df = data
    return float(estimate + sign * student.isf(tail, df) * se)


def maximum_fraction(vector, divisor, rows, divisor_floor):
    """Return a primal optimum, its law, and an independently checked dual upper."""
    assert divisor_floor > 0
    h = np.array(rows)
    sol = linprog(-vector, A_ub=h, b_ub=np.zeros(len(h)), A_eq=[divisor],
                  b_eq=[1.], method="highs",
                  options={"primal_feasibility_tolerance": 1e-9,
                           "dual_feasibility_tolerance": 1e-9})
    if sol.status == 2:
        return None
    if not sol.success:
        raise RuntimeError(sol.message)
    p = sol.x / sol.x.sum()
    assert np.min(p) >= -3e-10 and np.max(h @ p) <= 3e-9
    assert divisor @ p >= divisor_floor - 3e-9
    value = float((vector @ p) / (divisor @ p))
    dual = -float(sol.eqlin.marginals[0])
    multipliers = np.maximum(-sol.ineqlin.marginals, 0.)
    slack = dual * divisor + h.T @ multipliers - vector
    # Every candidate law has sum one. A dual slack >= -e costs at most e / floor.
    outward = float(dual + max(0., -min(slack)) / divisor_floor)
    assert abs(outward - value) < 3e-8
    return {"value": value, "dual_upper": outward, "law": p.tolist()}


def signed_report(row, constraints):
    upper = maximum_fraction(row, DEN, constraints, min(DEN))
    if upper is None:
        return {"feasible": False}
    u = maximum_fraction(SIGNED, DEN, constraints, min(DEN))
    a = max(0., -2 * upper["dual_upper"])
    upper_u = u["dual_upper"]
    return {"feasible": True, "w1_upper": upper["dual_upper"], "loss_abs_lower": a,
            "u_upper": upper_u,
            "loss_rel_lower": a / (a + upper_u) if a + upper_u > 0 else 0.,
            "w1_primal": upper, "u_primal": u}


def controls():
    folder = ROOT / "mixed_volume_partition_data"
    original = json.loads((folder / "combined.json").read_text())
    repeat = json.loads((folder / "drift-c.json").read_text())
    assert not repeat["included_in_primary"]
    # Read the independent calibration and conditional-bin headers directly.
    def seeds(path):
        result = set()
        for file in sorted(path.glob("*.txt.gz")):
            with gzip.open(file, "rt") as reader:
                fields = reader.readline().strip().split()
            seed = int(fields[fields.index("seed") + 1])
            assert seed not in result
            result.add(seed)
        return result
    histories = [seeds(folder / name) for name in ("production_a", "production_b", "drift_axis_c")]
    for experiment in ("mixed_odd_axis_two_data", "mixed_odd_volume_last_data"):
        histories.extend(seeds(ROOT / experiment / name) for name in ("a", "b"))
    assert list(map(len, histories)) == [8, 8, 6, 6, 6, 30, 30]
    all_seeds = set.union(*histories)
    assert len(all_seeds) == 94
    path = repeat["path"]
    extra = np.array([path["log_ratio"], path["se_working"], path["df"]])
    assert extra[2] == 5 and original["df_by_path"] == [7, 7]
    return extra, [len(group) for group in histories], all_seeds


def axis_certificate(row):
    # Each affine bound is saturated by the same segment from 000 to 222.
    certificate = {}
    for name, axis in (("axis_one", X), ("axis_two", AXIS2)):
        slopes = (row[1:] - row[0]) / (1. - axis[1:])
        winner = 1 + int(np.argmax(slopes))
        assert ORBITS[winner] == (2, 2, 2) and np.all(slopes[:-1] < slopes[-1])
        slope = float(slopes[-1])
        limit = 1. + row[0] / slope
        primal = maximum_fraction(axis, ONE, [*BASE, -row], 1.)
        np.testing.assert_allclose(limit, primal["value"], atol=1e-12, rtol=0)
        certificate[name] = {"slopes": slopes.tolist(), "slope_max": slope,
                             "zero_ratio_max": limit, "zero_log_ratio_max": log(limit)}
    return certificate


def axis_vertices(row, cutoff, report):
    # With one axis bound, every nonzero orbit gives one edge vertex.
    phases = np.eye(len(ORBITS))
    weights = (1 - exp(cutoff)) / (1 - X[1:])
    assert 0 < min(weights) <= max(weights) < 1
    phases[1:, :] *= weights[:, None]
    phases[1:, 0] += 1 - weights
    w = (phases @ row) / (phases @ DEN)
    u = (phases @ SIGNED) / (phases @ DEN)
    assert ORBITS[int(np.argmax(w))] == ORBITS[int(np.argmax(u))] == (2, 2, 2)
    np.testing.assert_allclose(max(w), report["w1_upper"], atol=1e-11)
    np.testing.assert_allclose(max(u), report["u_upper"], atol=1e-11)
    return {"w1_upper_at_all_vertices": w.tolist(), "u_at_all_vertices": u.tolist(),
            "nonzero_mass_in_maximizer": weights[-1]}


def verify_characters():
    """Compute real complex-exponential characters on all 125 momentum points."""
    points = np.array(list(product(range(5), repeat=3)))
    sorted_abs = np.sort(np.minimum(points, 5-points), axis=1)
    shifts = np.array([(0, 0, 0), (1, 0, 0), (2, 0, 0), (1, 1, 0), (2, 1, 0)])
    phases = np.exp((2j*np.pi/5) * (points @ shifts.T))
    for index, orbit in enumerate(ORBITS):
        direct = phases[(sorted_abs == orbit).all(axis=1)].mean(axis=0)
        np.testing.assert_allclose(direct, CHARACTERS[:, index], atol=1.5e-15, rtol=0)


def d_interval(group):
    values = (group["log_ratio"], group["se"], group["df"])
    return [quantile_bound(values, D_TAIL, sign) for sign in (-1, 1)]


def restrict_d(rows, interval):
    lo, hi = map(exp, interval)
    return [*rows, lo * X - FACE21, FACE21 - hi * X]


def d_under_null(row, without_a, c_low):
    # (1-X)/(1-C) attains this ratio on 222. It bounds the denominator even
    # on the null region where we intentionally drop the archived A estimate.
    k = max((1 - X[1:]) / (1 - AXIS2[1:]))
    axis_floor = 1 - k * (1 - c_low)
    constraints = [*without_a, -row]
    lower = maximum_fraction(-FACE21, X, constraints, axis_floor)
    upper = maximum_fraction(FACE21, X, constraints, axis_floor)
    if lower is None:
        return {"feasible": False}
    assert upper is not None
    lo, hi = -lower["dual_upper"], upper["dual_upper"]
    assert lo > 0
    mid = signed_report(row, restrict_d(without_a, (0., 0.)))
    return {"feasible": True, "interval": [log(lo), log(hi)],
            "law_at_lower": lower["law"], "law_at_upper": upper["law"],
            "worst_w1_at_D_zero": mid["w1_primal"] if mid["feasible"] else None}


def envelope(reports):
    active = [r for r in reports if r["feasible"]]
    if not active:
        return {"feasible": False}
    return {"feasible": True, "w1_upper": max(r["w1_upper"] for r in active),
            "u_upper": max(r["u_upper"] for r in active),
            "loss_abs_lower": min(r["loss_abs_lower"] for r in active),
            "loss_rel_lower": min(r["loss_rel_lower"] for r in active)}


def compute(new_file=None):
    assert abs(5*OLD_TAIL + .025 + 2*OLD_TAIL + 2*D_TAIL - .05) < 1e-15
    design = Path(__file__).with_suffix(".md").read_bytes().split(
        "\n## 符号阈值".encode(), maxsplit=1)[0]
    assert hashlib.sha256(design).hexdigest() == DESIGN_SHA
    verify_characters()
    summary = json.loads((ROOT / "mixed_odd_volume_last_data/summary.json").read_text())
    m, s, dfs = conditional_data(summary, "combined")
    endpoint = np.clip(m[:, 1] + SIGNS * student.isf(OLD_TAIL, dfs) * s[:, 1], 0, 1)
    target = (COUNTS * SIGNS * endpoint) @ CHARACTERS
    cal = log_data()
    a, b, c = cal
    extra, seed_counts, old_seeds = controls()
    a_low = quantile_bound(a, .025, -1)
    b_high = quantile_bound(b, OLD_TAIL, 1)
    c_low = quantile_bound(c, OLD_TAIL, -1)
    extra_low = quantile_bound(extra, .04, -1)
    without = [*BASE, Y - exp(b_high)*X, exp(c_low)*ONE - AXIS2]
    original = [*without, exp(a_low)*ONE - X]
    certificate = axis_certificate(target)
    axis_cut = certificate["axis_one"]["zero_log_ratio_max"]
    old = signed_report(target, original)
    old_axis_only = signed_report(target, [*BASE, exp(a_low)*ONE - X])
    np.testing.assert_allclose(old["w1_upper"], old_axis_only["w1_upper"], atol=1e-11)
    law = np.array(old["w1_primal"]["law"])
    assert np.sum(law[1:-1]) < 1e-9 and law[-1] > 0
    d_old = log((FACE21 @ law) / (X @ law))
    d_check = d_under_null(target, without, exp(c_low))
    at_zero = np.array(d_check["worst_w1_at_D_zero"]["law"])
    row_at_means = (COUNTS * SIGNS * m[:, 1]) @ CHARACTERS
    d_check["w1_at_same_law_and_observed_conditional_means"] = (row_at_means @ at_zero) / (DEN @ at_zero)
    assert d_check["w1_at_same_law_and_observed_conditional_means"] > 0
    result = {
        "design_sha256": DESIGN_SHA, "orbit_order": ORBITS,
        "conditional_bin_endpoints": endpoint.tolist(), "upper_signed_row": target.tolist(),
        "calibration_log_limits": {"A_lower": a_low, "B_upper": b_high, "C_lower": c_low,
                                   "independent_A_repeat_lower": extra_low},
        "relative_shift": "D=log(R21/R10)",
        "alpha": {"five_original_bin_tails_each": OLD_TAIL, "A_lower": .025,
                  "B_upper_C_lower_each": OLD_TAIL, "D_each": D_TAIL,
                  "separate_repeat_A": .04},
        "support_certificate": certificate, "old_three_paths": old,
        "without_A_without_D": signed_report(target, without),
        "separate_repeat_axis": signed_report(target, [*BASE, exp(extra_low)*ONE-X]),
        "independent_calibration_header_counts": seed_counts,
        "D_needed_without_A": d_check, "D_at_old_w1_maximizer": d_old,
        "prospective_se_limits": {
            "A_at_estimate_zero_df15_tail_0.025": -axis_cut / student.isf(.025, 15),
            "A_at_independent_repeat_estimate_df15_tail_0.025":
                (extra[0] - axis_cut) / student.isf(.025, 15),
            "D_at_estimate_zero_to_remove_old_maximizer_df15": d_old / student.isf(D_TAIL, 15),
        },
    }
    # The full prior 18-quantity table has a different calibrated error family.
    archive = json.loads((ROOT / "mixed_odd_volume_last_bounds.json").read_text())
    assert archive["main"]["w1"][1] > 0 and archive["main"]["H1 single rel"][0] == 0
    result["previous_joint_all_bins"] = {"w1": archive["main"]["w1"],
                                         "H1_relative_lower": archive["main"]["H1 single rel"][0]}
    result["axis_only_vertex_checks"] = {
        "old": axis_vertices(target, a_low, old),
        "repeat": axis_vertices(target, extra_low, result["separate_repeat_axis"]),
    }
    same_axis = signed_report(target, [*BASE, exp(min(a_low, extra_low))*ONE-X])
    result["same_physical_axis_conservative"] = {
        "upper_bound_on_failure_for_five_bin_directions": 5*OLD_TAIL + .025*.04,
        "upper_bound_on_failure_for_fifteen_bin_directions": 15*OLD_TAIL + .025*.04,
        "any_repeat_tail_up_to_five_percent_and_five_bin_directions": 5*OLD_TAIL + .025*.05,
        "any_repeat_tail_up_to_five_percent_and_all_thirty_bin_tails": 30*OLD_TAIL + .025*.05,
        "old_axis_and_all_fifteen_directions_without_repeat_failure": 15*OLD_TAIL + .025,
        "report": same_axis,
    }
    if new_file is None:
        return result
    fresh = json.loads(new_file.read_text())
    assert (fresh["L"], fresh["N"], fresh["beta"]) == (5, 5, 2.299188)
    assert fresh["base"] == [1, 0, 0] and fresh["destination"] == [1, 2, 0]
    seeds = {entry["seed"] for entry in fresh["pooled"]["per_chain"]}
    assert len(seeds) == 16 and seeds.isdisjoint(old_seeds)
    assert fresh["primary_reporting"] in ("pooled", "separate_batches")
    groups = {"pooled": fresh["pooled"], **fresh["batches"]}
    updated = {}
    for name, group in groups.items():
        dl = d_interval(group)
        updated[name] = {"D": group["log_ratio"], "se": group["se"], "df": group["df"],
                         "D_interval": dl, "contains_old_maximizer": dl[0] <= d_old <= dl[1],
                         "se_to_exclude_old_maximizer_at_same_estimate":
                             abs(d_old - group["log_ratio"]) / student.isf(D_TAIL, group["df"]),
                         "old_plus_D": signed_report(target, restrict_d(original, dl)),
                         "without_A_plus_D": signed_report(target, restrict_d(without, dl))}
    primary = updated["pooled"] if fresh["primary_reporting"] == "pooled" else {
        key: envelope([updated["a"][key], updated["b"][key]])
        for key in ("old_plus_D", "without_A_plus_D")}
    result["new_calibration"] = {"source_sha256": hashlib.sha256(new_file.read_bytes()).hexdigest(),
                                 "disjoint_production_seeds": len(seeds),
                                 "primary_reporting": fresh["primary_reporting"],
                                 "primary": primary, "always_first_batch": updated["a"],
                                 "groups": updated}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cross", type=Path, help="independent D results JSON")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = compute(args.cross)
    report = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(report + "\n")
    else:
        print(report)


if __name__ == "__main__":
    main()
