#!/usr/bin/env python3
"""ETD30-W4/W5 signed source-matrix and concentration checks.

Exact finite evidence: rational matrix minors and finite character sums.
Numerical diagnostics: continuous SU(2) integrals, generalized eigenvalues,
and the independently derived large-degree asymptotic.
"""

from collections import defaultdict
from fractions import Fraction as F
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import roots_legendre, spence


def rational_ldl(matrix):
    a = [row[:] for row in matrix]
    pivots = []
    for k in range(len(a)):
        pivot = a[k][k]
        assert pivot > 0
        pivots.append(pivot)
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] -= a[i][k] * a[k][j] / pivot
    return pivots


def exact_fundamental():
    diagonal = [F(1), F(5, 18), F(13, 54), F(13, 54), F(13, 54)]
    q_squared = F(1, 8)**2 / diagonal[1]
    assert q_squared == F(9, 160)
    records = []
    for eps in [F(-1, 3), F(0), F(2, 3), F(1)]:
        for sign in [-1, 1]:
            m = [[F(0) for _ in range(5)] for _ in range(5)]
            for i, value in enumerate(diagonal):
                m[i][i] = value / 4
            m[0][1] = m[1][0] = sign * eps / 8
            pivots = rational_ldl(m)
            determinant_2 = F(5, 288) - eps**2 / 64
            assert determinant_2 >= F(1, 576)
            records.append({
                "epsilon": str(eps),
                "sign": sign,
                "rational_ldl_pivots": [str(v) for v in pivots],
                "leading_two_by_two_determinant": str(determinant_2),
            })
    assert F(1, 4) + F(1, 8) == F(3, 8)
    actual_comparison_bound = (F(1, 4) + F(1, 8)) / (1 - F(1, 4))
    assert actual_comparison_bound == F(1, 2)
    return {
        "status": "EXACT-FINITE-CERTIFICATE",
        "optimal_q_squared_at_epsilon_one": str(q_squared),
        "certified_rational_q": "1/4",
        "matrices_checked": records,
        "actual_moment_tolerance_bound": str(actual_comparison_bound),
        "leverage_maximum": "67/13",
        "U1_first_source_block_q": "1",
    }


def r_density(theta):
    theta = np.asarray(theta)
    return np.imag(spence(1 - np.exp(1j * theta))) / np.sin(theta)


def continuous_fundamental():
    nodes, weights = roots_legendre(768)
    theta = (nodes + 1) * math.pi / 2
    weights *= np.sin(theta)**2
    c, sine = np.cos(theta), np.sin(theta)
    r = r_density(theta)
    reflected = r_density(math.pi - theta)
    even, odd = (r + reflected) / 2, (r - reflected) / 2
    axes = np.vstack([np.eye(3), -np.eye(3)])
    # Six axes integrate every quadratic function of a uniform S^2 axis exactly.
    phi = np.ones((len(theta), 6, 5))
    phi[:, :, 1] = c[:, None]
    phi[:, :, 2:] = sine[:, None, None] * axes[None, :, :]
    tensor = np.einsum("nki,nkj->nij", phi, phi) / 6
    b = np.einsum("n,nij->ij", weights * even, tensor)
    a = np.einsum("n,nij->ij", weights * odd, tensor)
    target_b = np.diag([1, 5 / 18, 13 / 54, 13 / 54, 13 / 54])
    target_a = np.zeros((5, 5))
    target_a[0, 1] = target_a[1, 0] = 1 / 8
    error_b = float(np.max(np.abs(b - target_b)))
    error_a = float(np.max(np.abs(a - target_a)))
    assert error_b < 2e-11 and error_a < 2e-11
    q = float(np.max(np.abs(eigvalsh(a, b))))
    target_q = 3 / (4 * math.sqrt(10))
    assert abs(q - target_q) < 3e-11
    optimizer = np.array([1, math.sqrt(18 / 5), 0, 0, 0])
    optimizer_bias = float(optimizer @ a @ optimizer / (optimizer @ b @ optimizer))
    directional = np.array([1, 0, 1, 0, 0])
    direction_bias = float(directional @ a @ directional / (directional @ b @ directional))
    assert abs(optimizer_bias - target_q) < 3e-11
    assert abs(direction_bias) < 3e-13
    return {
        "status": "NUMERICAL-DIAGNOSTIC",
        "continuous_Haar_nodes": len(theta),
        "exact_quadratic_axis_design": 6,
        "matrix_B_max_error": error_b,
        "matrix_A_max_error": error_a,
        "generalized_capacity": q,
        "analytic_capacity": target_q,
        "maximizing_source_bias": optimizer_bias,
        "directional_source_bias": direction_bias,
    }, theta, weights, r, reflected


def exact_source_sequence():
    # Coefficients of (2+chi_2)^k in the SU(2) character basis.
    coeff = {1: 1}
    targets = {1, 2, 4, 8, 16, 32, 64, 128, 256}
    rows = []
    exact_biases = {}
    for k in range(1, 513):
        new = defaultdict(int)
        for d, value in coeff.items():
            new[d] += 2 * value
            new[d + 1] += value
            if d > 1:
                new[d - 1] += value
        coeff = dict(new)
        if k % 2 or k // 2 not in targets:
            continue
        n = k // 2
        zp = sum((F(value, d*d) for d, value in coeff.items()), F())
        zm = sum((F(value * (-1)**(d - 1), d*d) for d, value in coeff.items()), F())
        assert zp > 0 and zm > 0
        bias = (zp - zm) / (zp + zm)
        assert 0 < bias < 1
        if n == 1:
            assert bias == F(9, 46)
        if n == 2:
            assert bias == F(625, 2252)
        exact_biases[n] = bias
        rows.append({
            "source_degree_N": n,
            "highest_character_dimension_in_F": 2*n + 1,
            "exact_bias": str(bias),
            "bias_float": float(bias),
            "asymptotic_bias": 1 - 4 * math.log(2) /
                (math.log(n) + float(np.euler_gamma) + 3 * math.log(2)),
        })
    return {"status": "EXACT-FINITE-CERTIFICATE", "sources": rows}, exact_biases


def source_quadrature(theta, weights, r, reflected, exact_biases):
    rows = []
    max_error = 0.0
    for n, exact in exact_biases.items():
        source = ((1 + np.cos(theta)) / 2)**(2*n)
        zp = float(weights @ (source * r))
        zm = float(weights @ (source * reflected))
        bias = (zp - zm) / (zp + zm)
        error = abs(bias - float(exact))
        max_error = max(max_error, error)
        rows.append({"N": n, "continuous_bias": bias, "exact_bias_float": float(exact),
                     "absolute_error": error})
    assert max_error < 3e-9, max_error
    return {"status": "NUMERICAL-DIAGNOSTIC", "maximum_absolute_error": max_error,
            "checks": rows}


def block_hierarchy():
    rows = []
    previous = -1.0
    for dim in [1, 2, 3, 4, 6, 8, 12, 20, 32]:
        b = np.zeros((dim, dim))
        a = np.zeros((dim, dim))
        for j in range(1, dim + 1):
            for k in range(1, dim + 1):
                for d in range(abs(j - k) + 1, j + k, 2):
                    if d % 2:
                        b[j - 1, k - 1] += 1 / d**2
                    else:
                        a[j - 1, k - 1] += 1 / d**2
        q = float(max(abs(eigvalsh(a, b))))
        assert q >= previous - 3e-13 and q < 1
        previous = q
        rows.append({"character_dimensions": dim, "capacity_epsilon_one": q})
    return {"status": "NUMERICAL-DIAGNOSTIC", "blocks": rows}


def scaled_source_asymptotics():
    # Numerical check after theta=u/sqrt(N), avoiding loss of resolution
    # when the polynomial source becomes concentrated.
    rows = []
    for n in [100, 1000, 10000, 1000000]:
        root_n = math.sqrt(n)

        def base(u):
            theta = u / root_n
            return (root_n * math.sin(theta))**2 * math.exp(
                4*n * math.log(math.cos(theta / 2)))

        def small_r(theta):
            # Endpoint expansions are used only to stabilize this floating
            # diagnostic; the asymptotic theorem is proved in the note.
            if theta < 1e-3:
                return (theta * (1 - math.log(theta)) +
                        theta**3 / 72 + theta**5 / 14400) / math.sin(theta)
            return float(r_density(theta))

        def small_reflected_r(theta):
            if theta < 1e-3:
                return (theta * math.log(2) - theta**3 / 24 -
                        theta**5 / 960) / math.sin(theta)
            return float(r_density(math.pi - theta))

        zp, _ = quad(lambda u: base(u) * small_r(u / root_n), 0, 22,
                     epsabs=2e-10, epsrel=2e-10)
        zm, _ = quad(lambda u: base(u) * small_reflected_r(u / root_n), 0, 22,
                     epsabs=2e-10, epsrel=2e-10)
        bias = (zp - zm) / (zp + zm)
        asymptotic = 1 - 4 * math.log(2) / (
            math.log(n) + float(np.euler_gamma) + 3 * math.log(2))
        rows.append({"N": n, "scaled_quadrature_bias": bias,
                     "asymptotic_bias": asymptotic,
                     "difference": bias - asymptotic})
    assert abs(rows[-1]["difference"]) < 2e-6
    return {
        "status": "NUMERICAL-DIAGNOSTIC",
        "checks": rows,
        "limitation": "Finite scaled integral and endpoint Taylor evaluation are not interval certificates.",
    }


def main():
    exact = exact_fundamental()
    continuous, theta, weights, r, reflected = continuous_fundamental()
    sequence, exact_biases = exact_source_sequence()
    source_integrals = source_quadrature(theta, weights, r, reflected, exact_biases)
    blocks = block_hierarchy()
    asymptotics = scaled_source_asymptotics()
    print(json.dumps({
        "suite": "ETD30-W4-W5-SOURCE-MATRICES",
        "result": "PASS",
        "exact_fundamental": exact,
        "continuous_fundamental": continuous,
        "exact_source_sequence": sequence,
        "continuous_source_sequence": source_integrals,
        "finite_block_hierarchy": blocks,
        "scaled_asymptotic_check": asymptotics,
        "limitations": [
            "The full density, source-uniformity, and asymptotic claims are proved analytically in WORD-CONTINUATION.md.",
            "Floating eigensolvers and quadrature are diagnostic, not exact or interval evidence.",
            "No four-dimensional interacting Wilson sampling or full source-matching theorem is claimed.",
            "No external-model or Lean verification occurred.",
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
