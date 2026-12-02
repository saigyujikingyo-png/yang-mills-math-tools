"""Propagate the five signed-circle classes and three archive calibrations jointly."""

import argparse
from itertools import permutations, product
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import t as student

try:
    from .mixed_odd_local_shift import AXIS2, FACE21, ONE, ORBITS, ROWS, X, Y
except ImportError:
    from mixed_odd_local_shift import AXIS2, FACE21, ONE, ORBITS, ROWS, X, Y


ROOT = Path(__file__).parent
SEAMS = ("00", "10", "20", "11", "21")
COUNTS = np.array([3., 7., 1., 4., 1.])
SIGNS = np.array([1., -1., 1., 1., -1.])
CHARACTERS = np.stack([ONE, X, AXIS2, Y, FACE21])
NORBITS = len(ORBITS)
NVARIABLES = NORBITS + 3 * len(SEAMS)


def extended(row):
    return np.r_[row, np.zeros(NVARIABLES - NORBITS)]


def cell_vector(c, i):
    result = np.zeros(NVARIABLES)
    result[NORBITS + 3*c + i] = 1.
    return result


W = np.array([sum(SIGNS[c]*cell_vector(c, i) for c in range(len(SEAMS))) for i in range(3)])
U = W.sum(axis=0)


class Feasible:
    def __init__(self, logs, probs):
        """Model all 10 orbit masses and all 15 normalized joint class/bin masses."""
        self.eq = [extended(COUNTS @ CHARACTERS)]
        self.ub = [-extended(row) for row in ROWS.values()]
        for (lo, hi), row, ref in zip(np.exp(logs), (X, Y, AXIS2), (ONE, X, ONE)):
            self.ub += [extended(lo * ref - row), extended(row - hi * ref)]
        for c in range(len(SEAMS)):
            mass = extended(COUNTS[c] * CHARACTERS[c])
            cells = [cell_vector(c, i) for i in range(3)]
            self.eq.append(sum(cells) - mass)
            for cell, (lo, hi) in zip(cells, probs[c]):
                self.ub += [lo*mass - cell, cell - hi*mass]
        self.eq = np.array(self.eq)
        self.ub = np.array(self.ub)

    def optimize(self, numerator, denominator=None, more=(), maximize=False):
        # All constraints other than the first equality are homogeneous, so the
        # Charnes-Cooper rescaling simply replaces that first normalization.
        equal = self.eq if denominator is None else np.vstack([denominator, self.eq[1:]])
        upper = self.ub if not len(more) else np.vstack([self.ub, more])
        sign = -1. if maximize else 1.
        res = linprog(sign*numerator, A_ub=upper, b_ub=np.zeros(len(upper)), A_eq=equal,
                      b_eq=np.r_[1., np.zeros(len(equal)-1)], method="highs",
                      options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
        if res.status == 2:
            return None
        if not res.success:
            raise ValueError(res.message)
        return sign * res.fun

    def interval(self, numerator, denominator=None, more=()):
        return [self.optimize(numerator, denominator, more, m) for m in (False, True)]


def all_bounds(model):
    result = {key: model.interval(row) for key, row in
              zip(("w0", "w1", "w2", "u", "-2w1", "-2w2"), (*W, U, -2*W[1], -2*W[2]))}
    if result["u"][0] is None:
        raise ValueError("The input intervals and the physical constraints have empty intersection")
    result["u"][0] = max(0., result["u"][0])
    classifications = {}
    for orientation in (1., -1.):
        classes = np.flatnonzero(SIGNS == orientation)
        mass = sum(cell_vector(c, j) for c in classes for j in range(3))
        last_first = sum(cell_vector(c, 1) for c in classes)
        vals = model.interval(last_first, denominator=mass)
        classifications[orientation] = vals
        result["M1 given " + ("+" if orientation > 0 else "-")] = vals
    pos, neg = classifications[1.], classifications[-1.]
    result["M1 class excess"] = [neg[0]-pos[1], neg[1]-pos[0]]
    products = [(1-u*u)*difference/2 for u in result["u"] for difference in result["M1 class excess"]]
    result["M1 negative covariance"] = [min(products), max(products)]
    zero = np.zeros(NVARIABLES)
    for s0, s1, s2, s01 in product((-1., 1.), repeat=4):
        s = np.array([s0, s1, s2])
        limit = [-s[i] * W[i] for i in range(3)] + [-s01*(W[0]+W[1])]
        if model.optimize(zero, more=limit) is None:
            continue
        before = s @ W
        after = s01*(W[0]+W[1]) + s2*W[2]
        first_signed = -2*W[1] if s1 < 0 else zero
        second_signed = -2*W[2] if s2 < 0 else zero
        measures = {
            "H1 single abs": (first_signed, None),
            "H1 single rel": (first_signed, U + first_signed),
            "H2 single abs": (second_signed, None),
            "H2 single rel": (second_signed, U + second_signed),
            "F before": (before, None),
            "F after": (after, None),
            "F first abs": (before-after, None),
            "F first rel": (before-after, before),
            "F last abs": (after-U, None),
            "F last rel": (after-U, after),
            "H1 boxes abs": (before-U, None),
            "H1 boxes rel": (before-U, before),
        }
        for name, (num, den) in measures.items():
            lo, hi = model.interval(num, denominator=den, more=limit)
            # Declare the relative guaranteed loss zero on an all-zero observation.
            if den is not None and model.optimize(den, more=limit) <= 1e-10:
                lo = 0.
                if hi is None:
                    hi = 0.
            if lo is None or hi is None:
                raise ValueError(f"Invalid branch {name}")
            vals = result.setdefault(name, [float("inf"), -float("inf")])
            vals[0], vals[1] = min(vals[0], max(0., lo)), max(vals[1], max(0., hi))
    return result


def log_data():
    old = json.loads((ROOT/"mixed_volume_partition_data/combined.json").read_text())
    newer = json.loads((ROOT/"mixed_odd_axis_two_data/results.json").read_text())
    assert (old["L"], old["N"], old["beta"]) == (5, 5, 2.299188)
    assert newer["new_seeds_disjoint"] and newer["primary_reporting"] == "pooled"
    result = [(p["log_ratio"], p["se_working"], p["df"]) for p in old["paths"]]
    c = newer["pooled"]
    result.append((c["log_ratio"], c["se"], c["df"]))
    return np.array(result)


def conditional_data(summary, group):
    source = summary["combined"] if group == "combined" else summary["batches"][group]
    means, errors, dfs = [], [], []
    for c, name in enumerate(SEAMS):
        table = source["by_seam"][name]
        raw = np.array(table["mean"])
        np.testing.assert_allclose(raw[:3], SIGNS[c]*raw[3:6], atol=1e-11)
        np.testing.assert_allclose(raw[3:6].sum(), 1, atol=1e-11)
        se = np.array(table["se"])[3:6]
        covariances = [table["covariance_chain"], *table["covariance_by_block_sweeps"].values()]
        independent = np.max([np.sqrt(np.maximum(np.diag(a)[3:6], 0)) for a in covariances], axis=0)
        np.testing.assert_allclose(se, independent, rtol=2e-9, atol=3e-12)
        means.append(raw[3:6])
        errors.append(se)
        dfs.append(table["df"])
    return np.array(means), np.array(errors), np.array(dfs)


def raw_validation(folder, summary):
    """Read the 60 gzip paths directly and recompute component standard errors."""
    distinct = set()
    mean_error = se_error = 0.
    for c, code in enumerate(SEAMS):
        chains = []
        for batch in ("a", "b"):
            for index in range(6):
                f = folder/batch/f"seam{code}-chain{index:02}.txt.gz"
                with gzip.open(f, "rt") as stream:
                    words = stream.readline().split()[1:]
                    header = dict(zip(words[::2], words[1::2]))
                    seed = int(header["seed"])
                    assert seed not in distinct and int(header["seam"]) == c
                    distinct.add(seed)
                    raw = np.loadtxt(stream)
                assert raw.shape == (256, 8)
                signed = raw[:, 2:5]
                prob = raw[:, 5:8]
                np.testing.assert_allclose(signed, SIGNS[c]*prob, atol=3e-13, rtol=0)
                np.testing.assert_allclose(prob.sum(axis=1), 1., atol=3e-13, rtol=0)
                chains.append(prob)
        raw = np.array(chains)
        chain_means = raw.mean(axis=1)
        ses = [chain_means.std(axis=0, ddof=1)/np.sqrt(len(raw))]
        for block_rows in (2, 8, 32):
            block = raw.reshape(12, -1, block_rows, 3).mean(axis=2)
            variance = block.var(axis=1, ddof=1) / block.shape[1]
            ses.append(np.sqrt(variance.sum(axis=0)) / 12)
        previous = summary["combined"]["by_seam"][code]
        mean_error = max(mean_error, float(max(abs(chain_means.mean(axis=0)-previous["mean"][3:]))))
        se_error = max(se_error, float(max(abs(np.max(ses, axis=0)-previous["se"][3:]))))
    assert len(distinct) == 60 and max(mean_error, se_error) < 2e-12
    return dict(distinct_chains=len(distinct), rows=256*len(distinct),
                maximum_mean_difference=mean_error, maximum_se_difference=se_error)


def check_one_bin_model(logs, intervals, result):
    """Eliminate other bin variables analytically, then solve only over true momenta."""
    base = [-r for r in ROWS.values()]
    for (lo, hi), row, ref in zip(np.exp(logs), (X, Y, AXIS2), (ONE, X, ONE)):
        base.extend([lo*ref-row, row-hi*ref])
    denominator = COUNTS @ CHARACTERS
    lo, hi = intervals[:, :, 0], intervals[:, :, 1]
    tight_lo = np.maximum(lo, 1-hi.sum(axis=1)[:, None]+hi)
    tight_hi = np.minimum(hi, 1-lo.sum(axis=1)[:, None]+lo)
    for i in range(3):
        independent = []
        for sign in (1, -1):
            probs = np.where(sign*SIGNS > 0, tight_lo[:, i], tight_hi[:, i])
            row = (COUNTS*SIGNS*probs) @ CHARACTERS
            fit = linprog(sign*row, A_ub=base, b_ub=np.zeros(len(base)), A_eq=denominator[None, :],
                          b_eq=[1.], method="highs")
            assert fit.success, fit.message
            independent.append(sign*fit.fun)
        np.testing.assert_allclose(independent, result[f"w{i}"], atol=8e-10)


def reported_bounds(summary):
    calibration = log_data()
    quantile = 1 - .05 / 36
    errors = student.ppf(quantile, calibration[:, 2]) * calibration[:, 1]
    logs = calibration[:, 0, None] + errors[:, None]*np.array([-1., 1.])
    means, ses, dfs = conditional_data(summary, "combined")
    assert np.all(dfs == 11)
    radii = student.ppf(quantile, dfs)[:, None] * ses
    intervals = np.clip(means[:, :, None] + radii[:, :, None]*np.array([-1., 1.]), 0, 1)
    main = all_bounds(Feasible(logs, intervals))
    check_one_bin_model(logs, intervals, main)
    diagnostic = {}
    for group in ("combined", "a", "b"):
        m, _, _ = conditional_data(summary, group)
        diagnostic[group] = all_bounds(Feasible(logs, np.repeat(m[:, :, None], 2, axis=2)))
    references = {}
    uniform = np.array([len(set(permutations(o)))*2**sum(t != 0 for t in o)/125 for o in ORBITS])
    np.testing.assert_allclose(uniform.sum(), 1., atol=2e-16)
    for key, p_uniform, p_222 in (("near_zero_momentum", .01, 0.),
                                  ("mixed_high_orbit", .0001, .048)):
        p = p_uniform * uniform
        p[-1] += p_222
        p[0] += 1-p_uniform-p_222
        rates = CHARACTERS @ p
        ref_logs = np.log([rates[1], rates[3]/rates[1], rates[2]])
        assert np.all((logs[:, 0] <= ref_logs) & (ref_logs <= logs[:, 1]))
        assert np.min(p) > 0
        model = Feasible(logs, intervals)
        # p_i' <= p_i*sum p' for all i forces equality at every i.
        model.ub = np.vstack([model.ub, *[extended(unit-v*ONE) for unit, v in zip(np.eye(NORBITS), p)]])
        point = ((COUNTS*rates*SIGNS) @ means) / np.sum(COUNTS*rates)
        references[key] = dict(orbit_masses=p.tolist(), normalized_seams=rates.tolist(),
                               signed_bins_at_empirical_means=point.tolist(), bounds=all_bounds(model))
    return dict(tail=.05/36, seam_order=SEAMS, log_intervals=logs.tolist(),
                combined_probabilities=means.tolist(), combined_se=ses.tolist(),
                combined_probability_intervals=intervals.tolist(), main=main,
                class_means_fixed_diagnostic=diagnostic, momentum_fixed_diagnostic=references)


def self_check():
    probs = np.array([[.70, .05, .25] if s > 0 else [.30, .60, .10] for s in SIGNS])
    for nonzero in (0., .03):
        p = np.zeros(NORBITS)
        p[0], p[-1] = 1-nonzero, nonzero
        r = CHARACTERS @ p
        refobs = np.log([r[1], r[3]/r[1], r[2]])
        logs = np.repeat(refobs[:, None], 2, axis=1)
        fixed = all_bounds(Feasible(logs, np.repeat(probs[:, :, None], 2, axis=2)))
        signed = ((COUNTS*r*SIGNS) @ probs)/np.sum(COUNTS*r)
        before = sum(abs(signed))
        after = abs(signed[0]+signed[1])+abs(signed[2])
        some = {"w1": signed[1], "u": sum(signed), "F first abs": before-after,
                "F first rel": 1-after/before, "H1 single rel": -2*signed[1]/(sum(signed)-2*signed[1])}
        for name, value in some.items():
            np.testing.assert_allclose(fixed[name], [value]*2, atol=2e-10)
        full = np.tile([0., 1.], (len(SEAMS), 3, 1))
        uncertain = all_bounds(Feasible(logs, full))
        check_one_bin_model(logs, full, uncertain)
        for name in ("H1 single rel", "F first rel", "F last rel"):
            assert uncertain[name][0] == 0.
    print("Synthetic exact, null, and sign-ambiguous tests passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, help="completed independent five-seam summary.json")
    parser.add_argument("--output", type=Path, help="write computed bounds as JSON")
    args = parser.parse_args()
    self_check()
    if args.summary:
        archive = json.loads(args.summary.read_text())
        assert archive["seams"] == list(SEAMS) and archive["signs"] == SIGNS.tolist()
        result = reported_bounds(archive)
        result["raw_validation"] = raw_validation(args.summary.parent, archive)
        for name, (lo, hi) in result["main"].items():
            print(f"{name:18s} {lo: .9f} {hi: .9f}")
        if args.output:
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
