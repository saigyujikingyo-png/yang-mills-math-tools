"""Four independent differences for the exact Hellinger minus triangular residual."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import os

if __name__ == "__main__":
    for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[var] = "1"

import numpy as np

import mixed_paired_spatial_resumed_discrimination as moment


def weight(p, q):
    s = (p + q) / 2
    return 0.5 / (s * (s + np.sqrt(p * q))**2)


def bounds(p, q, haar, with_lower):
    s, delta = (p + q) / 2, (p - q) / 2
    totals = np.zeros((2, 2, p.shape[0], p.shape[-1]))
    norm = np.zeros(2)
    for subset in combinations(range(8), 4):
        rest = [a for a in range(8) if a not in subset]
        numerator = delta[:, subset].prod(axis=1)
        ps, qs = p[:, rest].sum(axis=1), q[:, rest].sum(axis=1)
        plus = weight(ps / 4, qs / 4)
        minus = np.zeros_like(plus)
        if with_lower:
            for i in rest:
                px, qx = (ps - p[:, i]) / 3, (qs - q[:, i]) / 3
                sx, gx = (px + qx) / 2, np.sqrt(px * qx)
                grad_p = -0.5 / sx - (1 + np.sqrt(qx / px)) / (sx + gx)
                grad_q = -0.5 / sx - (1 + np.sqrt(px / qx)) / (sx + gx)
                minus += weight(px, qx) * (1 + grad_p * (p[:, i] - px) + grad_q * (q[:, i] - qx)) / 4
        sample = np.stack([numerator * plus, numerator * minus])
        group_weights = np.array([2**sum(i >= 4 for i in subset), 1])
        totals += group_weights[:, None, None, None] * sample
        norm += group_weights
    totals /= norm[:, None, None, None]
    if not np.isfinite(totals).all():
        raise ArithmeticError("non-finite conditional estimate")
    result = {}
    for i, scheme in enumerate(moment.SCHEMES):
        pos = np.maximum(totals[i, 0], 0) @ haar
        neg = np.maximum(-totals[i, 0], 0) @ haar
        result[scheme] = {"residual_upper": (pos - neg).tolist(), "integrated_positive": pos.tolist(),
                          "integrated_negative": neg.tolist()}
        if with_lower:
            result[scheme]["residual_lower"] = (totals[i, 1] @ haar).tolist()
    return result


def grid(field, polar, az, halves):
    points, haar = moment.affinity.rule(polar, az)
    pool = moment.bank_means(field, points)
    runs = {"full": pool.mean(axis=0)}
    if halves:
        runs.update(first_half=pool[0], last_half=pool[1])
    result = {}
    for label, means in runs.items():
        p, q = means[[0, 1], [0, 1]], means[[0, 1], [1, 0]]
        result[label] = bounds(p, q, haar, label == "full")
    return result


def refined_sixth(field):
    points, haar = moment.affinity.rule(32, 48)
    means = moment.bank_means(field, points).mean(axis=0)
    p, q = means[[0, 1], [0, 1]], means[[0, 1], [1, 0]]
    s, d = (p + q) / 2, (p - q) / 2
    sums, norm = np.zeros_like(p[:, 0]), 0
    for a, b in combinations(range(8), 2):
        sub = [i for i in range(8) if i not in (a, b)]
        ww = 2**sum(i >= 4 for i in sub)
        sums += ww * d[:, sub].prod(axis=1) / ((s[:, a] + s[:, b]) / 2)**5
        norm += ww
    return (sums @ haar / norm).tolist()


def root(i):
    rank, new, old, _ = moment.archive.read(i)
    field = np.concatenate([old, new], axis=2)
    out = {"root": i, "rank": rank, "coarse": grid(field, 16, 24, True),
           "fine": grid(field, 24, 32, False)}
    if i in (5, 6):
        out["extra_fine_sixth_upper"] = refined_sixth(field)
    return out


def exact_test():
    import itertools
    states = np.array(list(itertools.product((-1, 1), repeat=8)))
    results = []
    for p0, q0 in ((.61, .36), (.48, .48), (.94, .06)):
        a = p0 + states * min(.05, (1 - p0) / 2) * np.array([1] * 4 + [.6] * 4)
        b = q0 + states * min(.08, q0 / 2) * np.array([-1] * 4 + [.5] * 4)
        p, q = np.stack([a, 1 - a], axis=-1), np.stack([b, 1 - b], axis=-1)
        truth_p, truth_q = np.array([p0, 1 - p0]), np.array([q0, 1 - q0])
        s, d = (truth_p + truth_q) / 2, (truth_p - truth_q) / 2
        residual = float(np.sum(d**4 * weight(truth_p, truth_q)))
        assert abs(residual - (1 - np.sum(np.sqrt(truth_p * truth_q)) - .5 * sum(d**2 / s))) < 1e-14
        scores = bounds(p, q, np.ones(2), True)
        val = scores["coupled_weight_2"]
        lower, upper = [float(np.mean(val[k])) for k in ("residual_lower", "residual_upper")]
        assert lower <= residual + 1e-14 and upper >= residual - 1e-14
        results.append([p0, q0, lower, residual, upper])
    return results


def analyze(rows, first):
    result = {}
    for scheme in moment.SCHEMES:
        def vals(mesh, window, key):
            return np.array([np.mean(r[mesh][window][scheme][key]) for r in rows])

        upper = vals("fine", "full", "residual_upper")
        lower = vals("fine", "full", "residual_lower")
        linear = np.array([np.mean(r["fine"]["full"][scheme]["linear"]) for r in first["roots"]])
        linear_lower = np.array([np.mean(r["fine"]["full"][scheme]["M2_lower"]) / 2 for r in first["roots"]])
        direct = np.array([np.mean(r["fine"]["full"][scheme]["direct_H_upper"]) for r in first["roots"]])
        total = linear + upper
        v = {k: moment.stats(x) for k, x in {"residual_upper": upper, "residual_lower": lower,
             "H_upper": total, "H_lower": linear_lower + lower, "H_upper_minus_direct": total - direct,
             "integrated_positive": vals("fine", "full", "integrated_positive"),
             "integrated_negative": vals("fine", "full", "integrated_negative"),
             "residual_last_minus_first": vals("coarse", "last_half", "residual_upper") -
                                          vals("coarse", "first_half", "residual_upper")}.items()}
        for key, x in (("residual_upper", upper), ("H_upper", total)):
            leave = [moment.stats(np.delete(x, i))["upper95"] for i in range(len(x))]
            v[key]["leave_one_out_upper95_range"] = [min(leave), max(leave)]
            v[key]["leave_one_out_extreme_roots"] = [int(np.argmin(leave)), int(np.argmax(leave))]
        v["residual_upper"]["max_abs_root_grid_change"] = max(abs(upper - vals("coarse", "full", "residual_upper")))
        result[scheme] = v
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    checks = exact_test()
    if args.check:
        print(json.dumps(checks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(root, range(24)))
        first = json.loads(moment.OUTPUT.read_text())
        out = {"original_input_sha256": first["raw_hash_by_old_extra_coupled_folder"],
               "budget": first["budget"], "binary_exact_checks": checks, "roots": rows,
               "summary": analyze(rows, first)}
        path = moment.BASE / "mixed_paired_spatial_resumed_remainder.json"
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
        print(json.dumps(out["summary"]["coupled_weight_2"], indent=2))
