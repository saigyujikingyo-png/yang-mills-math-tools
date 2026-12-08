#!/usr/bin/env python3
"""Deterministic diagnostics for ETD28-A1; not a continuum certificate.

Run: python gram_bound_checks.py

All six-staple response quantities depend only on X=v1+v2 and
Y=v3+...+v6.  Every 0<=|X|<=2 and 0<=|Y|<=4 can be realized by the
corresponding numbers of unit vectors in R^4.  A relative-angle grid
therefore includes adversarial near-cancellation geometries that iid
Haar staple samples almost never visit.  The analytic proof is in
ALGEBRA-AUDIT.md; these floating checks are supplementary diagnostics.
"""

import itertools
import json

import numpy as np
from scipy.special import ive


def bessel_ratio(values):
    """A(x)=I2(x)/I1(x), using scaled Bessel values and A(0)=0."""
    values = np.asarray(values, dtype=float)
    return np.divide(
        ive(2, values),
        ive(1, values),
        out=np.zeros_like(values),
        where=values > 0,
    )


def main():
    xs = [0, 0.001, 0.01, 0.1, 0.5, 1, 1.9, 2]
    ys = [0, 0.001, 0.1, 1, 2, 3.9, 4]
    cosines = [-1, -0.999, -0.9, -0.5, -0.1, 0, 0.1, 0.5, 0.9, 0.999, 1]
    couplings = [0, 1e-6, 0.1, 1, 10, 100, 1e4, 1e6]
    rows = np.asarray(
        list(itertools.product(xs, ys, cosines, couplings, couplings)),
        dtype=float,
    )
    x, y, cosine, beta, lam = rows.T

    # Choose X=(x,0) and Y=(y*cosine,y*sin(angle)); R^2 embeds in R^4.
    y0 = y * cosine
    y1 = y * np.sqrt(1 - cosine * cosine)
    h0 = beta * x + lam * y0
    h1 = lam * y1
    h = np.hypot(h0, h1)
    ell = 2 * beta + 4 * lam
    response = 4 * bessel_ratio(ell) - np.divide(
        bessel_ratio(h) * (h0 * y0 + h1 * y1),
        h,
        out=np.zeros_like(h),
        where=h > 0,
    )
    gram = 18 - 0.5 * (x * x + y * y + 2 * x * y * cosine)
    tolerance = 1e-12

    assert np.all(np.isfinite(response)), "Non-finite Bessel response"
    assert np.all(response >= -tolerance), float(np.min(response))
    assert np.all(response <= 8 + tolerance), float(np.max(response))
    assert np.all(response <= 0.8 * gram + tolerance), float(
        np.max(response - 0.8 * gram)
    )

    sharpness = []
    for x_small in [0.1, 0.01, 0.001, 0.0001]:
        beta_value = x_small**-2
        # X=-x_small*e0, Y=4*e0, lambda=0.
        response_value = float(
            4 * bessel_ratio(2 * beta_value)
            + 4 * bessel_ratio(beta_value * x_small)
        )
        gram_value = 10 + 4 * x_small - x_small * x_small / 2
        ratio = response_value / gram_value
        assert np.isfinite(ratio) and ratio <= 0.8 + tolerance
        sharpness.append(
            {
                "x": x_small,
                "beta": beta_value,
                "lambda": 0,
                "R_over_D": ratio,
            }
        )

    print(
        json.dumps(
            {
                "status": "PASS",
                "evidence": "NUMERICAL-DIAGNOSTIC",
                "deterministic_grid_cases": len(rows),
                "tolerance": tolerance,
                "minimum_response": float(np.min(response)),
                "maximum_response": float(np.max(response)),
                "maximum_R_minus_four_fifths_D": float(
                    np.max(response - 0.8 * gram)
                ),
                "sharpness_sequence": sharpness,
                "scope": "Frozen local six-staple geometry; no Wilson sampling.",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
