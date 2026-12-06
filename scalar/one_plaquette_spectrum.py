"""Deterministic finite-square spectrum and independent character-integral checks.

Numerical tables are exploratory double precision. The separate
one_plaquette_certificate.py provides exact rational spectral upper bounds.
Neither script studies a four-dimensional growing spatial lattice.
"""
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import ive


def spectrum(beta, magnetic, cutoff=None):
    if beta <= 0 or magnetic < 0:
        raise ValueError("beta > 0 and magnetic >= 0 required")
    cutoff = max(24, math.ceil(beta) + 8) if cutoff is None else cutoff
    n = np.arange(cutoff + 1)
    ratios = ive(n + 1, beta) / ive(1, beta)
    difference = ive(abs(n[:, None] - n), magnetic) - ive(n[:, None] + n + 2, magnetic)
    matrix = ratios[:, None] ** 2 * difference * ratios[None, :] ** 2
    top = eigvalsh(matrix, subset_by_index=[cutoff - 1, cutoff])[::-1]
    tail = float((ive(cutoff + 2, beta) / ive(1, beta)) ** 4)
    return {
        "beta": beta, "magnetic": magnetic, "cutoff_n": cutoff,
        "scaled_top_eigenvalues": top.tolist(),
        "ratio_numeric": float(top[1] / top[0]),
        "gap_numeric": float(np.log(top[0] / top[1])),
        "analytic_operator_tail_formula_evaluated_float": tail,
        "floating_not_interval_certified": True,
    }


def independent_integral_check():
    """Compare the Bessel formula with its original Haar class integral."""
    residuals = []
    for magnetic in [0.0, 0.5, 4.0, 16.0]:
        for m, n in [(0, 0), (0, 3), (1, 1), (2, 5), (5, 5)]:
            direct, error = quad(
                lambda theta: (2 / np.pi) * np.sin((m + 1) * theta)
                * np.sin((n + 1) * theta) * np.exp(magnetic * (np.cos(theta) - 1)),
                0.0, np.pi, epsabs=2e-13, epsrel=2e-13,
            )
            formula = ive(abs(m - n), magnetic) - ive(m + n + 2, magnetic)
            residuals.append(abs(direct - formula))
            if abs(direct - formula) > 2e-11:
                raise ArithmeticError("Haar integral and character matrix disagree")
    for beta in [1.0, 4.0, 16.0, 64.0]:
        result = spectrum(beta, 0.0)
        exact_electric = -4 * np.log(ive(2, beta) / ive(1, beta))
        if abs(result["gap_numeric"] - exact_electric) > 1e-12:
            raise ArithmeticError("no-magnetic circle control failed")
    return {"Haar_integral_comparisons": len(residuals),
            "max_absolute_error": float(max(residuals)), "electric_controls": 4}


def main():
    table = []
    for beta in [0.25, 1.0, 2.0, 2.299188, 2.510363, 4.0, 8.0, 16.0, 32.0, 64.0]:
        row = spectrum(beta, beta)
        row["no_magnetic_gap_numeric"] = -4 * float(np.log(ive(2, beta) / ive(1, beta)))
        table.append(row)
    print(json.dumps({"scope": "one spatial square, not a four-dimensional lattice",
                      "independent_checks": independent_integral_check(), "table": table}, indent=2))


if __name__ == "__main__":
    main()
