"""Signed even moments of the binary label on the original 24 Wilson roots."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
from itertools import combinations, product
import json
from math import prod
import os
from pathlib import Path

if __name__ == "__main__":
    for thread_var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[thread_var] = "1"

import numpy as np
from scipy.stats import t as student

import mixed_paired_spatial_affinity as affinity
import mixed_paired_spatial_coupled_probe as archive
from mixed_paired_last_plaquette import BETA, single_z


BASE = Path(__file__).resolve().parent
OUTPUT = BASE / "mixed_paired_spatial_resumed_discrimination.json"
POWERS = (2, 4, 6)
SCHEMES = ("coupled_weight_2", "equal")
SECONDARY = ("linear", "quadratic", "quartic_residual", "sextic_residual",
             "triangle_to_H_upper", "H_lower", "H_upper", "direct_H_upper",
             "H_upper_minus_direct", "M2_lower", "M2_upper", "M4_lower", "M4_upper",
             "M6_lower", "M6_upper")


def bank_means(field, points):
    """Keep both time halves for diagnostics. Axes are half, near, far, bank, angle."""
    data = field.reshape(-1, 4)
    z = np.log(single_z(np.linalg.norm(data, axis=1)))
    out = np.empty((2, 2, 2, 8, len(points)))
    for start in range(0, len(points), 128):
        stop = min(start + 128, len(points))
        raw = data @ points[start:stop].T - z[:, None]
        np.exp(raw, out=raw)
        half_means = raw.reshape(2, 2, 8, 2, 512, stop - start).mean(axis=4)
        out[..., start:stop] = half_means.transpose(3, 0, 1, 2, 4)
    return out


def signed_moments(p, q, measure, lower=True, parts=False):
    """Integrate bounds for each near prefix before averaging prefixes or roots."""
    n_prefix, n_bank, n_angles = p.shape
    if q.shape != p.shape or n_bank != 8:
        raise ValueError("eight normalized pairs of banks are required")
    s, d = (p + q) / 2, (p - q) / 2
    schemes = np.array([[1] * 4 + [2] * 4, [1] * 8])
    result = {key: {} for key in SCHEMES}
    for power in POWERS:
        totals = np.zeros((2, 3, n_prefix, n_angles))
        weights = np.zeros(2)
        for ids in combinations(range(8), power):
            held = [i for i in range(8) if i not in ids]
            selected_d = d[:, ids].prod(axis=1)
            held_s = s[:, held]
            sums = held_s.sum(axis=1)
            middle = sums / len(held)
            up = middle ** (1 - power) * selected_d
            score = np.zeros((3, n_prefix, n_angles))
            score[0] = up
            if lower:
                tangent = np.zeros_like(middle)
                for i in range(len(held)):
                    candidate = (sums - held_s[:, i]) / (len(held) - 1)
                    tangent += (power - (power - 1) * held_s[:, i] / candidate) * candidate**(1 - power)
                score[1] = selected_d * tangent / len(held)
            if power == 2:
                mean_p, mean_q = p[:, held].mean(axis=1), q[:, held].mean(axis=1)
                score[2] = 2 * selected_d / (np.sqrt(mean_p) + np.sqrt(mean_q))**2
            w = schemes[:, ids].prod(axis=1)
            totals += w[:, None, None, None] * score[None]
            weights += w
        totals /= weights[:, None, None, None]
        for k, name in enumerate(SCHEMES):
            bucket = result[name]
            estimated = totals[k] @ measure
            bucket[f"M{power}_upper"] = estimated[0]
            bucket[f"M{power}_lower"] = estimated[1]
            if power == 2:
                bucket["direct_H_upper"] = estimated[2]
            if parts:
                bucket[f"M{power}_positive"] = np.maximum(totals[k, 0], 0) @ measure
                bucket[f"M{power}_negative"] = np.maximum(-totals[k, 0], 0) @ measure
        if not np.isfinite(totals).all():
            raise ArithmeticError("non-finite inverse mixture or signed angular integrand")
    for row in result.values():
        row["linear"] = row["M2_upper"] / 2
        row["quadratic"] = row["M4_upper"] / 8
        row["quartic_residual"] = row["M4_upper"] / 2
        row["sextic_residual"] = 3 * row["M6_upper"] / 8
        row["triangle_to_H_upper"] = row["quadratic"] + row["sextic_residual"]
        row["H_upper"] = row["linear"] + row["triangle_to_H_upper"]
        row["H_lower"] = row["M2_lower"] / 2 + row["M4_lower"] / 8
        row["H_upper_minus_direct"] = row["H_upper"] - row["direct_H_upper"]
    return result


def run_grid(field, polar, azimuth, include_halves):
    points, weights = affinity.rule(polar, azimuth)
    means = bank_means(field, points)
    normal_error = np.max(abs(means @ weights - 1))
    if normal_error > 5e-9:
        raise ArithmeticError(f"normalized banks integrate to one with error {normal_error}")

    def compute(m, lower, parts):
        p = m[[0, 1], [0, 1]]
        q = m[[0, 1], [1, 0]]
        estim = signed_moments(p, q, weights, lower, parts)
        return {key: {name: value.tolist() for name, value in row.items()
                      if lower or name in ("H_upper", "triangle_to_H_upper", "direct_H_upper")}
                for key, row in estim.items()}

    result = {"full": compute(means.mean(axis=0), True, True),
              "bank_normalization_max_error": float(normal_error)}
    if include_halves:
        result["first_half"] = compute(means[0], False, False)
        result["last_half"] = compute(means[1], False, False)
    return result


def analyze_root(root):
    rank, new, old, _ = archive.read(root)
    field = np.concatenate([old, new], axis=2)
    return {"root": root, "rank": rank, "coarse": run_grid(field, 16, 24, True),
            "fine": run_grid(field, 24, 32, False)}


def exact_binary_check():
    states = np.array(list(product((-1, 1), repeat=8)))
    tests = []
    for p0, q0 in ((0.61, 0.36), (0.48, 0.48), (0.94, 0.06)):
        # The first and last four banks have different joint noise laws.
        wiggle_p = min((1 - p0) / 2, p0 / 2, 0.15) * np.array([1] * 4 + [0.6] * 4)
        wiggle_q = min((1 - q0) / 2, q0 / 2, 0.09) * np.array([-1] * 4 + [0.5] * 4)
        p_step, q_step = p0 + states * wiggle_p, q0 + states * wiggle_q
        p = np.stack([p_step, 1 - p_step], axis=-1)
        q = np.stack([q_step, 1 - q_step], axis=-1)
        true_h = 1 - (np.sqrt(p0 * q0) + np.sqrt((1 - p0) * (1 - q0)))
        true_s = np.array([(p0 + q0) / 2, (2 - p0 - q0) / 2])
        true_d = np.array([(p0 - q0) / 2, (q0 - p0) / 2])
        true_m = {j: sum(true_d**j / true_s**(j - 1)) for j in POWERS}
        values = signed_moments(p, q, np.ones(2))
        for name, row in values.items():
            for j in POWERS:
                assert row[f"M{j}_lower"].mean() <= true_m[j] + 1e-13
                assert row[f"M{j}_upper"].mean() >= true_m[j] - 1e-13
            assert row["H_lower"].mean() <= true_h + 1e-13
            assert row["H_upper"].mean() >= true_h - 1e-13
            tests.append({"p0": p0, "q0": q0, "scheme": name, "true_H": float(true_h),
                          "expected_bounds": [float(row[k].mean()) for k in ("H_lower", "H_upper")]})
    return tests


def stats(values):
    data = np.array(values)
    me, se = data.mean(), data.std(ddof=1) / np.sqrt(len(data))
    return {"mean": float(me), "se": float(se),
            "lower95": float(me - student.ppf(.95, len(data) - 1) * se),
            "upper95": float(me + student.ppf(.95, len(data) - 1) * se),
            "lower975": float(me - student.ppf(.975, len(data) - 1) * se),
            "upper975": float(me + student.ppf(.975, len(data) - 1) * se)}


def summarize(rows):
    def scores(grid, label, scheme, name):
        return np.array([np.mean(r[grid][label][scheme][name]) for r in rows])

    results = {}
    for scheme in SCHEMES:
        values = {}
        keys = rows[0]["fine"]["full"][scheme]
        for key in keys:
            f = scores("fine", "full", scheme, key)
            c = scores("coarse", "full", scheme, key)
            values[key] = dict(**stats(f), max_abs_root_grid_change=float(max(abs(f - c))))
        for key in ("H_upper", "triangle_to_H_upper", "direct_H_upper"):
            d = scores("coarse", "last_half", scheme, key) - scores("coarse", "first_half", scheme, key)
            values["last_minus_first_" + key] = stats(d)
        results[scheme] = values
    return results


def aggregate_hash(folder):
    digest = hashlib.sha256()
    for path in sorted(folder.glob("root[0-9][0-9].csv.gz")):
        digest.update(path.read_bytes())
    return digest.hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    tests = exact_binary_check()
    if args.check:
        print(json.dumps(tests, indent=2))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(analyze_root, range(24)))
        result = {"side": 12, "time": 6, "beta": BETA, "tree_first_chords": 3457,
                  "budget": (1 - np.sqrt(.94636)) / 3457,
                  "raw_hash_by_old_extra_coupled_folder": {folder.name: aggregate_hash(folder)
                      for folder in (affinity.DATA, affinity.EXTRA, archive.DATA)},
                  "binary_exact_tests": tests, "roots": rows, "summary": summarize(rows)}
        former = json.loads((archive.DATA / "eight.json").read_text())
        delta = max(abs(np.mean(row["fine"]["full"]["equal"]["direct_H_upper"]) - old["fine"][0][0])
                    for row, old in zip(rows, former["rows"], strict=True))
        if delta > 2e-12:
            raise ArithmeticError("eight-bank equal-weight baseline disagrees with the archive")
        result["max_abs_old_baseline_error"] = float(delta)
        OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(OUTPUT, flush=True)
        for scheme in SCHEMES:
            for key in ("H_upper", "triangle_to_H_upper", "H_lower"):
                print(scheme, key, result["summary"][scheme][key])
