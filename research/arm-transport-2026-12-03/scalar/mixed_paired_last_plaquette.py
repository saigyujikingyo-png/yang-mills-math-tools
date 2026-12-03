"""Reproduce the four-link conditional Wilson measurement and its independent integral check."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev, legendre
from scipy import fft, special, stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "mixed_paired_last_plaquette_data"
ANCHORS = HERE / "mixed_paired_fixed_anchor_probe_data"
BETA = 2.299188
ORDER = 18


def sample(binary, workers, data=DATA, records=256, mode="run"):
    def one(root):
        name = f"root{root:02d}"
        output = data / (name + ".csv.gz")
        tmp = output.with_suffix(".tmp")
        result = subprocess.run([str(binary), mode, str(root), str(ANCHORS / (name + ".f64"))],
                                capture_output=True, check=True)
        if len(result.stdout.splitlines()) != 1 + 8 * records:
            raise ValueError(f"incomplete sampler result for {name}")
        tmp.write_bytes(gzip.compress(result.stdout, mtime=0))
        tmp.replace(output)
        return root

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, range(24)))


def single_z(k):
    k = np.asarray(k, dtype=float)
    return np.divide(2 * special.iv(1, k), k, out=np.ones_like(k), where=k > 0)


def char_factor(radii, axes, order=ORDER):
    """Expectation of exp(beta P)/z(beta) under four independent link fields."""
    radii = np.asarray(radii)
    axes = np.clip(axes, -1, 1)
    ones = special.iv(1, radii)
    previous = np.ones_like(axes)
    current = 2 * axes
    total = np.ones_like(axes)
    for n in range(1, order + 1):
        ratio = np.divide(special.iv(n + 1, radii), ones,
                          out=np.zeros_like(ones), where=ones > 0)
        coeff = special.iv(n + 1, BETA) / special.iv(1, BETA)
        total = total + (n + 1) * coeff * current * ratio.prod(axis=-1)
        previous, current = current, 2 * axes * current - previous
    if np.any(total < np.exp(-BETA) / single_z(BETA) - 1e-12):
        raise ArithmeticError("character sum violated positivity bound")
    return total


def quadrature_factor(radii, axes):
    """Direct central-group integration over polar and relative angular coordinates."""
    count = 40
    t = np.cos(np.pi * (np.arange(count) + .5) / count)
    c, cw = special.roots_chebyu(40)
    d, dw = legendre.leggauss(32)
    shifted = (t[:, None, None] * c[None, :, None]
               - np.sqrt(1 - t * t)[:, None, None] * np.sqrt(1 - c * c)[None, :, None] * d)

    def coefficients(values):
        terms = fft.dct(values, type=2) / count
        terms[0] /= 2
        return terms

    terms = coefficients(np.exp(BETA * t) / single_z(BETA))
    for k in radii:
        transformed = chebyshev.chebval(shifted, terms)
        polar = (2 / np.pi) * cw * np.exp(k * c) / single_z(k)
        terms = coefficients(np.einsum("tcd,c,d->t", transformed, polar, dw / 2))
    return chebyshev.chebval(axes, terms)


def check_integral():
    axes = np.array([-1., -.7, 0., .2, .87, 1.])
    errors = []
    for radii in [[0., 1.1, 5., 8.], [.13, 1.91, 6.74, 10.12], [5 * BETA] * 4]:
        errors.append(float(np.max(np.abs(char_factor(radii, axes) - quadrature_factor(radii, axes)))))
    n = ORDER + 1
    first = (n + 1)**2 * (BETA / 2)**n / math.factorial(n + 1)
    ratio = (BETA / 2) * (n + 2) / (n + 1)**2
    absolute_tail = first / (1 - ratio)
    if max(errors) > 1e-12:
        raise ArithmeticError(errors)
    return {"independent_quadrature_max_abs": errors, "character_sum_abs_tail_bound": absolute_tail,
            "relative_bound_using_exact_z": float(absolute_tail * single_z(BETA) * np.exp(BETA))}


def log_mean(a, axis):
    return special.logsumexp(a, axis=axis) - np.log(math.prod(a.shape[i] for i in axis))


def root_score(weights):
    # root, y-source, x-source, inner thermal stream, measurement index
    log_p = log_mean(weights, (3, 4))
    return (log_p[:, 0, 0] + log_p[:, 1, 1] - log_p[:, 0, 1] - log_p[:, 1, 0]) / 2


def summary(x):
    x = np.asarray(x)
    se = x.std(ddof=1) / np.sqrt(len(x))
    q = stats.t.ppf(.975, len(x) - 1)
    return {"roots": len(x), "mean": float(x.mean()), "se": float(se),
            "two_sided_95": [float(x.mean() - q * se), float(x.mean() + q * se)],
            "one_sided_95_upper": float(x.mean() + stats.t.ppf(.95, len(x) - 1) * se)}


def analyze():
    arrays, digests = [], {}
    for root in range(24):
        src = DATA / f"root{root:02d}.csv.gz"
        digests[src.name] = hashlib.sha256(src.read_bytes()).hexdigest()
        input_path = ANCHORS / f"root{root:02d}.f64"
        digests["anchor/" + input_path.name] = hashlib.sha256(input_path.read_bytes()).hexdigest()
        with gzip.open(src, "rt") as f:
            row = np.loadtxt(f, delimiter=",", skiprows=1)
        labels = np.indices((2, 2, 2, 256)).reshape((4, -1)).T
        if (row.shape != (2048, 11) or np.any(row[:, 0] != root)
                or not np.array_equal(row[:, 1:5], labels)):
            raise ValueError(f"unexpected measurement layout at {root}")
        if (np.max(row[:, 5:9]) > 5 * BETA + 1e-12 or np.min(row[:, 5:9]) < 0 or
                np.max(np.abs(row[:, 9])) > 1 + 5e-14 or np.max(np.abs(row[:, 10])) > 8 * BETA):
            raise ValueError("five-staple source or temporal action outside geometric bounds")
        arrays.append(row[:, 5:])
    values = np.stack(arrays)
    k = values[:, :, :4]
    factor = char_factor(k, values[:, :, 4])
    log_weight = values[:, :, 5] - np.log(single_z(k)).sum(axis=-1) - np.log(factor)
    weights = log_weight.reshape(24, 2, 2, 2, 256)
    scores = root_score(weights)
    separate = [root_score(weights[:, :, :, s:s+1]) for s in range(2)]
    halves = [root_score(weights[:, :, :, :, s:s+128]) for s in (0, 128)]
    pooled = weights.reshape(24, 2, 2, 512)
    fractions = np.exp(pooled - special.logsumexp(pooled, axis=-1, keepdims=True))
    ess = 1 / (fractions**2).sum(axis=-1)
    top = fractions.max(axis=-1)
    result = {"side": 12, "period": 6, "beta": BETA, "inner_records": int(weights.size),
              "formal_estimand": "last four-link spatial plaquette chain-rule increment",
              "root_scores": scores.tolist(), "primary": summary(scores),
              "cold_hot_inner": [summary(x) for x in separate],
              "stream_split_gap_pooled_minus_separate": summary(scores - np.mean(separate, axis=0)),
              "two_stream_bias_extrapolation": summary(2 * scores - np.mean(separate, axis=0)),
              "inner_halves": [summary(x) for x in halves],
              "cold_hot_outer": [summary(scores[i::2]) for i in (0, 1)],
              "short_long_outer_warm": [summary(scores[(np.arange(24) % 4 < 2) == b]) for b in (True, False)],
              "root_halves": [summary(scores[:12]), summary(scores[12:])],
              "iid_weight_concentration_ESS_min_median_max": [float(v) for v in np.quantile(ess, [0, .5, 1])],
              "largest_individual_weight_fraction": float(top.max()), "integral_check": check_integral()}
    (DATA / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    (DATA / "sha256.json").write_text(json.dumps(digests, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in ("primary", "two_stream_bias_extrapolation",
                     "iid_weight_concentration_ESS_min_median_max", "largest_individual_weight_fraction",
                     "integral_check")}, indent=2))


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("action", choices=["sample", "check", "analyze"])
    arg.add_argument("--binary", type=Path)
    arg.add_argument("--workers", type=int, default=8)
    args = arg.parse_args()
    if args.action == "sample":
        if args.binary is None or args.workers < 1:
            arg.error("sample requires --binary and positive --workers")
        sample(args.binary.resolve(), args.workers)
    elif args.action == "check":
        print(check_integral())
    else:
        analyze()
