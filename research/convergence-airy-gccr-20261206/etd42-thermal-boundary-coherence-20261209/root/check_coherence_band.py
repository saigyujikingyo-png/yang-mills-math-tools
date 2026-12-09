#!/usr/bin/env python3
"""ETD41 BW checks: exact coefficient algebra and actual continuous one-face diagnostics.

No floating result is an interval certificate or a four-dimensional Gibbs sample.
Run from any directory; output defaults to that directory for frozen replay.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import random

import mpmath as mp
import numpy as np
from scipy import linalg, special


def jackson_coefficients(w: int) -> dict[int, F]:
    tri = {k: w - abs(k) for k in range(1 - w, w)}
    conv = {}
    for a, va in tri.items():
        for b, vb in tri.items():
            conv[a + b] = conv.get(a + b, 0) + va * vb
    z = F(2 * w**3 + w, 3)
    assert conv[0] == z
    return {k: F(v, z) for k, v in conv.items()}


def exact_checks() -> dict:
    counts = {"jackson_mass_support_symmetry": 0,
              "jackson_exact_gram_entries": 0,
              "fejer_shifted_partition_entries": 0,
              "double_commutator_entries": 0}
    for w in range(1, 13):
        co = jackson_coefficients(w)
        assert co[0] == 1 and set(co) == set(range(2 - 2 * w, 2 * w - 1))
        assert all(v >= 0 and co[-k] == v for k, v in co.items())
        counts["jackson_mass_support_symmetry"] += 1
        # jhat is the autocorrelation of the coefficients of D_w^2.
        amp = [min(k + 1, 2 * w - 1 - k, w) for k in range(2 * w - 1)]
        z = sum(a * a for a in amp)
        for i in range(2 * w + 3):
            for j in range(2 * w + 3):
                gram = F(sum(amp[k] * amp[k + i - j]
                             for k in range(len(amp))
                             if 0 <= k + i - j < len(amp)), z)
                assert gram == co.get(i - j, 0)
                counts["jackson_exact_gram_entries"] += 1
                coinc = sum((i - shift) // w == (j - shift) // w
                            for shift in range(w))
                assert F(coinc, w) == max(F(0), 1 - F(abs(i - j), w))
                counts["fejer_shifted_partition_entries"] += 1
    rng = random.Random(410209)
    for n in range(2, 11):
        for _ in range(8):
            x = [[F(rng.randint(-5, 5), 7) for _ in range(n)] for _ in range(n)]
            t = [[sum(x[i][k] * x[j][k] for k in range(n))
                  for j in range(n)] for i in range(n)]
            labels = [rng.randrange(18) for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    direct = labels[i]**2 * t[i][j] - 2 * labels[i] * labels[j] * t[i][j] + t[i][j] * labels[j]**2
                    assert direct == (labels[i] - labels[j])**2 * t[i][j]
                    counts["double_commutator_entries"] += 1
    return counts


def second_moment(w: int) -> float:
    co = jackson_coefficients(w)
    mp.mp.dps = 55
    value = mp.pi**2 / 3
    for k in range(1, 2 * w - 1):
        v = co[k]
        value += 4 * (-1)**k * mp.mpf(v.numerator) / (v.denominator * k * k)
    assert 0 < value <= 2 * mp.pi**2 / (w * w)
    return float(value)


def opnorm(t: np.ndarray) -> float:
    if t.shape[0] == 1:
        return abs(float(t[0, 0]))
    lo = linalg.eigh(t, eigvals_only=True, subset_by_index=[0, 0], check_finite=False)[0]
    hi = linalg.eigh(t, eigvals_only=True, subset_by_index=[len(t)-1, len(t)-1], check_finite=False)[0]
    return float(max(abs(lo), abs(hi)))


def actual_one_face(beta: float) -> dict:
    # Exactly the full continuous SU(2) class-character magnetic matrix,
    # compressed only at a displayed electric cutoff. No finite-group surrogate.
    r = int(math.ceil(12 * math.sqrt(beta) + 12))
    ns = np.arange(r + 2)
    cs = special.ive(ns + 1, beta) / special.ive(1, beta)
    ell = np.arange(2 * r + 1)
    b = 2 * (ell + 1) * special.ive(ell + 1, beta) / beta
    prefix = []
    for parity in (0, 1):
        prefix.append(np.r_[0.0, np.cumsum(b[parity::2])])
    mat = np.empty((r + 1, r + 1))
    for i in range(r + 1):
        for j in range(r + 1):
            lo, hi = abs(i - j), i + j
            p = lo % 2
            mag = prefix[p][(hi - p)//2 + 1] - prefix[p][(lo - p)//2]
            mat[i, j] = cs[i]**2 * cs[j]**2 * mag
    vals, vecs = linalg.eigh(mat, subset_by_index=[r-1, r], check_finite=False)
    lam = float(vals[-1])
    g = mat / lam
    charge = np.arange(r + 1)
    diff = charge[:, None] - charge[None, :]
    double = diff**2 * g
    double_norm = opnorm(double)
    n2g = charge[:, None]**2 * g
    # Finite compression of N G N and N^2 G; purely diagnostic constants.
    ngn = charge[:, None] * g * charge[None, :]
    double_triangle = 2 * (float(linalg.svdvals(n2g, check_finite=False)[0]) + opnorm(ngn))
    assert double_norm <= double_triangle * (1 + 1e-10)
    widths = sorted(set([1, int(beta**0.25), int(math.ceil(math.sqrt(beta)/2)),
                         int(math.ceil(math.sqrt(beta))),
                         int(math.ceil(2*math.sqrt(beta))),
                         int(math.ceil(4*math.sqrt(beta)))]))
    rows = []
    for w in widths:
        co = jackson_coefficients(w)
        filt = np.zeros_like(g)
        for k, v in co.items():
            filt[diff == k] = float(v)
        avg = filt * g
        normavg = float(linalg.eigh(avg, eigvals_only=True, subset_by_index=[r, r], check_finite=False)[0])
        err = opnorm(g - avg)
        mt = second_moment(w)
        local_bound = 0.5 * mt * double_norm
        assert err <= local_bound + 2e-10
        fejer = np.maximum(0.0, 1 - np.abs(diff)/w) * g
        fnorm = float(linalg.eigh(fejer, eigvals_only=True, subset_by_index=[r,r], check_finite=False)[0])
        assert normavg <= 1 + 3e-12 and fnorm <= 1 + 3e-12
        rows.append({"w": w, "jackson_bandwidth": 2*w-2,
                     "jackson_perron_ratio": normavg,
                     "jackson_relative_operator_error": err,
                     "actual_double_commutator_bound": local_bound,
                     "jackson_phase_second_moment": mt,
                     "fejer_perron_ratio": fnorm})
    tail = float(cs[-1]**4)
    return {"beta": beta, "cutoff": r, "dimension": r+1,
            "perron_shifted": lam,
            "complete_second_ratio_diagnostic": float(vals[-2]/lam),
            "diagonal_charge_pinching_ratio": float(np.max(np.diag(g))),
            "electric_tail_bound_evaluated_float": tail,
            "G_compression_norm_tail_bound_evaluated_float": 2*math.sqrt(tail)+tail,
            "double_commutator_norm_over_beta": double_norm/beta,
            "bands": rows}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="coherence_band_results.json")
    args = ap.parse_args()
    exact = exact_checks()
    rows = []
    for beta in (4.0, 16.0, 64.0, 256.0, 1024.0):
        row = actual_one_face(beta)
        rows.append(row)
        print("continuous beta", beta, "dim", row["dimension"],
              "diagonal_ratio", format(row["diagonal_charge_pinching_ratio"], ".10g"), flush=True)
    result = {"status": "PASS", "public_round": "ETD41-THERMAL-BOUNDARY-COHERENCE",
              "exact_algebra_counts": exact,
              "continuous_models": rows,
              "diagnostic_band_cases": sum(len(x["bands"]) for x in rows),
              "scope": "Exact finite coefficient identities; floating continuous SU(2) filled-square charge-band diagnostics with analytically defined but floating-evaluated tails. No interval spectrum, full4D Gibbs, Lean or mass-gap claim."}
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print("PASS", json.dumps(exact, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
