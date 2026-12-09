#!/usr/bin/env python3
"""Exact finite-law certificates plus continuous Wilson-rotor diagnostics.

These are controls for SP1--SP3, not samples of four-dimensional Wilson
gauge theory. Finite form certificates use rational arithmetic throughout.
Continuous quadrature is explicitly ordinary floating-point diagnostics.
"""
from __future__ import annotations

import itertools
import json
import math
import platform
import random
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from scipy.special import ive, roots_jacobi, roots_legendre
import sympy as sp


ROOT = Path(__file__).resolve().parent
COUNTS = {
    "finite_models": 0,
    "support_phase_assignments": 0,
    "capacity_boundary_phase_assignments": 0,
    "principal_minor_certificates": 0,
    "restricted_real_source_inequalities": 0,
    "restricted_complex_source_inequalities": 0,
    "continuous_group_parameter_pairs": 0,
    "continuous_quadrature_runs": 0,
}


def frac(x):
    return F(int(sp.numer(x)), int(sp.denom(x)))


def rational_psd(matrix, strict=False):
    """All principal minors: exact PSD certificate, not approximate eigenvalues."""
    n = matrix.rows
    assert matrix == matrix.T
    for k in range(1, n + 1):
        for indices in itertools.combinations(range(n), k):
            determinant = matrix.extract(indices, indices).det()
            assert determinant > 0 if strict else determinant >= 0
            COUNTS["principal_minor_certificates"] += 1


def all_subsets(n):
    return [tuple(i for i in range(n) if mask & (1 << i))
            for mask in range(1, 1 << n)]


def profile_data(Q, T, pi):
    n = len(pi)
    plus = sp.diag(*pi) * (Q + T) / 2
    minus = sp.diag(*pi) * (Q - T) / 2
    assert plus == plus.T and minus == minus.T
    assert all(x >= 0 for x in plus) and all(x >= 0 for x in minus)
    assert (plus + minus) * sp.ones(n, 1) == sp.Matrix(pi)
    records = []
    for S in all_subsets(n):
        Sc = [i for i in range(n) if i not in S]
        mass = sum(pi[i] for i in S)
        for signs in itertools.product((-1, 1), repeat=len(S)):
            tau = dict(zip(S, signs))
            boundary = sum((plus + minus)[i, j] for i in S for j in Sc)
            mismatch = sum(W[i, j] for sigma, W in ((1, plus), (-1, minus))
                           for i in S for j in S if tau[i] != sigma * tau[j])
            records.append((S, signs, frac((boundary + mismatch) / mass)))
            COUNTS["support_phase_assignments"] += 1
    return records


def capacities(A):
    """Phase-retaining exact capacity, by minimization of the harmonic extension."""
    n = A.rows
    inverse = A.inv()
    ans = {}
    for S in all_subsets(n):
        schur = inverse.extract(S, S).inv()
        values = []
        for signs in itertools.product((-1, 1), repeat=len(S)):
            v = sp.Matrix(signs)
            values.append(frac((v.T * schur * v)[0]))
            COUNTS["capacity_boundary_phase_assignments"] += 1
        ans[S] = min(values)
    return ans


def source_energy(A, vector):
    v = [F(x) for x in vector]
    return sum(frac(A[i, j]) * v[i] * v[j]
               for i in range(A.rows) for j in range(A.cols))


def finite_case(Q, T, pi, theta, potentials):
    n = len(pi)
    COUNTS["finite_models"] += 1
    G = sp.diag(*pi)
    A = G * (sp.eye(n) - T)
    rational_psd(G * T)
    rational_psd(A, strict=True)
    records = profile_data(Q, T, pi)
    h = min(row[2] for row in records)
    rational_psd(A - sp.Rational(h.numerator, h.denominator) ** 2 * G / 2)
    S, signs, _ = min(records, key=lambda row: row[2])
    source = [0] * n
    for i, sign in zip(S, signs):
        source[i] = sign
    assert source_energy(A, source) / sum(frac(pi[i]) for i in S) <= 2 * h
    cap = capacities(A)
    capacity_records = []
    for V in potentials:
        nu = [frac(pi[i]) * F(V[i]) for i in range(n)]
        K = max(sum(nu[i] for i in S) / cap[S] for S in cap)
        multiplier = sp.diag(*[sp.Rational(v.numerator, v.denominator) for v in nu])
        rational_psd(12 * sp.Rational(K.numerator, K.denominator) * A - multiplier)
        capacity_records.append({"V": list(map(str, V)), "K": str(K)})

    vectors = list(itertools.product((-1, 0, 1), repeat=n))
    vectors = [v for v in vectors if any(v)]
    p_values = (F(1, 10), F(1, 5), F(2, 5), F(3, 5))
    subsets = [()] + all_subsets(n)
    theta = list(map(F, theta))
    piF = list(map(frac, pi))
    for p in p_values:
        hp = min(row[2] for row in records if sum(theta[i] for i in row[0]) >= p)
        admissible = [S for S in subsets if sum(theta[i] for i in S) <= p]
        for v in vectors:
            norm = sum(piF[i] * v[i] ** 2 for i in range(n))
            omega = max(sum(piF[i] * v[i] ** 2 for i in S) / norm for S in admissible)
            assert source_energy(A, v) / norm >= hp ** 2 * (1 - omega) ** 2 / 2
            COUNTS["restricted_real_source_inequalities"] += 1
    p = F(1, 5)
    hp = min(row[2] for row in records if sum(theta[i] for i in row[0]) >= p)
    admissible = [S for S in subsets if sum(theta[i] for i in S) <= 2 * p]
    for j in range(min(40, len(vectors))):
        a, b = vectors[j], vectors[-j - 1]
        norm = sum(piF[i] * (a[i] ** 2 + b[i] ** 2) for i in range(n))
        omega = max(sum(piF[i] * (a[i] ** 2 + b[i] ** 2) for i in S) / norm
                    for S in admissible)
        energy = (source_energy(A, a) + source_energy(A, b)) / norm
        assert energy >= hp ** 2 * (1 - omega) ** 2 / 2
        COUNTS["restricted_complex_source_inequalities"] += 1
    return {"h": str(h), "capacitary_potentials": capacity_records,
            "inputs": {"Q": [[str(Q[i, j]) for j in range(n)] for i in range(n)],
                       "T": [[str(T[i, j]) for j in range(n)] for i in range(n)],
                       "pi": list(map(str, pi)), "theta": list(map(str, theta))},
            "exact_capacities": {",".join(map(str, S)): str(value) for S, value in cap.items()}}


def exact_controls():
    alpha = sp.Rational(1, 8)
    Q = sp.ones(3) * alpha + sp.eye(3) * (1 - 3 * alpha)
    T = Q.copy()
    T[0, 2] = T[2, 0] = -alpha
    triangle = finite_case(Q, T, [sp.Rational(1, 3)] * 3,
                           [F(1, 6), F(1, 3), F(1, 2)],
                           [[F(1, 7), F(2, 9), F(3, 11)], [F(0), F(1, 10), F(0)]])
    assert triangle["h"] == "1/12"
    assert T.eigenvals() == {sp.Rational(7, 8): 2, sp.Rational(1, 2): 1}
    assert [sum(abs(T[i, j]) for j in range(3)) for i in range(3)] == [1, 1, 1]
    triangle["signed_eigenvalues"] = {str(k): v for k, v in T.eigenvals().items()}
    triangle["absolute_row_loss"] = "0 at every state"

    rng = random.Random(360027)
    random_cases = []
    for _ in range(6):
        n = 4
        Q0 = sp.zeros(n)
        T0 = sp.zeros(n)
        for i in range(n):
            for j in range(i + 1, n):
                q = sp.Rational(rng.randrange(1, 4), 64)
                Q0[i, j] = Q0[j, i] = q
                T0[i, j] = T0[j, i] = q * rng.choice((-1, 1))
        for i in range(n):
            Q0[i, i] = T0[i, i] = 1 - sum(Q0[i, j] for j in range(n))
        epsilon = sp.Rational(1, 10)
        Q = (1 - epsilon) * Q0 + epsilon * sp.ones(n) / n
        T = (1 - epsilon) * T0
        assert all(x > 0 for x in Q + T) and all(x > 0 for x in Q - T)
        potentials = [[F(rng.randrange(1, 9), 20) for _ in range(n)] for _ in range(2)]
        random_cases.append(finite_case(Q, T, [sp.Rational(1, n)] * n,
                                       [F(1, 10), F(1, 5), F(3, 10), F(2, 5)], potentials))

    # A strictly positive PSD center lift for which global cap pricing fails,
    # but the actual local capacity price certifies a physical threshold.
    p, q, ub = sp.Rational(1, 100), sp.Rational(99, 100), sp.Rational(24, 25)
    base = [1 - p, p]
    Q = sp.Matrix([base, base])
    T = sp.diag(q * (1 - p), 0)
    u = sp.Matrix([1, ub])
    Qu = Q * u
    r = [sp.factor(Qu[i] / u[i]) for i in range(2)]
    Z = (u.T * sp.diag(*base) * Qu)[0]
    pi = [sp.factor(base[i] * u[i] * Qu[i] / Z) for i in range(2)]
    C = sp.diag(*[1 / v for v in Qu]) * T * sp.diag(*u)
    C0 = sp.diag(*[1 / v for v in Qu]) * Q * sp.diag(*u)
    x = sp.Rational(4999, 5000)
    V = [max(sp.Rational(0), 1 - x / ri) for ri in r]
    local = finite_case(C0, C, pi, list(map(frac, pi)), [list(map(frac, V))])
    K = F(local["capacitary_potentials"][0]["K"])
    assert K == F(829, 20825) and 12 * K < 1
    capnorm = C[0, 0]
    kappa = min(r) / max(r)
    assert capnorm / kappa > 1 and x < 1
    rational_psd(sp.diag(*base) * (x * sp.eye(2) - T), strict=True)
    local.update({"pi": list(map(str, pi)), "r": list(map(str, r)),
                  "physical_odd_norm": str(T[0, 0]), "physical_vacuum": "1",
                  "threshold_x": str(x), "cap_norm": str(capnorm),
                  "worst_row_bound": str(capnorm / kappa),
                  "local_capacity_K": str(K), "twelve_K": str(12 * K)})
    return {"frustrated_triangle": triangle, "positive_rational_lifts": random_cases,
            "local_cap_beats_worst_row": local}


def rotor_quadrature(group, beta, n):
    """Exact one-coordinate disintegration of two continuous Haar variables.

    For SU(2)=S3, z=U dot V and t=U0 have weight sqrt(1-z²);
    conditional V0=z*t+sqrt(1-z²)*sqrt(1-t²)*w with w uniform[-1,1].
    For U(1)=S1, both weights are arcsine and w is equiprobable +/-1.
    z alone is tilted by exp(beta*z), the actual Wilson rotor interaction.
    """
    alpha = 0.5 if group == "SU2" else -0.5
    nodes, weights = roots_jacobi(n, alpha, alpha)
    weights = weights / weights.sum()
    if group == "SU2":
        w, ww = roots_legendre(n)
        ww = ww / 2
        normalizer = 1.0 if beta == 0 else 2 * ive(1, beta) / beta
        eigenvalue = 0.0 if beta == 0 else ive(2, beta) / ive(1, beta)
        source_norm = 0.25
    else:
        w, ww = np.array([-1.0, 1.0]), np.array([0.5, 0.5])
        normalizer = float(ive(0, beta))
        eigenvalue = float(ive(1, beta) / ive(0, beta))
        source_norm = 0.5
    zweights = weights * np.exp(beta * (nodes - 1)) / normalizer
    t = nodes[:, None]
    tw = weights[:, None] * ww[None, :]
    energy = coarea = sliced_energy = vnorm = 0.0
    for z, wz in zip(nodes, zweights):
        v = z * t + math.sqrt(max(0.0, 1 - z * z)) * np.sqrt(1 - t * t) * w[None, :]
        energy += wz * np.sum(tw * (t - v) ** 2) / 2
        coarea += wz * np.sum(tw * (np.abs(t * t - v * v) / 2
                                    + (t * v < 0) * np.minimum(t * t, v * v)))
        vnorm += wz * np.sum(tw * v * v)
        for j in range(-10, 0):
            a = 2.0 ** j
            ft = np.sign(t) * np.minimum(np.maximum(np.abs(t) - a, 0), a)
            fv = np.sign(v) * np.minimum(np.maximum(np.abs(v) - a, 0), a)
            sliced_energy += wz * np.sum(tw * (ft - fv) ** 2) / 2
    exact_energy = source_norm * (1 - eigenvalue)
    cs_bound = math.sqrt(2 * energy * source_norm)
    assert abs(zweights.sum() - 1) < 2e-11
    assert abs(energy - exact_energy) < 2e-11
    assert abs(vnorm - source_norm) < 2e-11
    assert coarea <= cs_bound + 2e-12
    assert sliced_energy <= energy + 2e-12
    COUNTS["continuous_quadrature_runs"] += 1
    return {"order": n, "normalization_error": abs(float(zweights.sum()) - 1),
            "fundamental_eigenvalue": eigenvalue, "source_norm_squared": source_norm,
            "energy": float(energy), "exact_energy": exact_energy,
            "energy_absolute_error": abs(float(energy) - exact_energy),
            "coarea_integral": float(coarea), "coarea_cs_bound": cs_bound,
            "dyadic_energy_sum": float(sliced_energy),
            "dyadic_energy_ratio": float(sliced_energy / energy)}


def continuous_controls():
    rows = []
    for group in ("SU2", "U1"):
        for beta in (0.0, 0.5, 2.0, 8.0, 32.0):
            low = rotor_quadrature(group, beta, 48)
            high = rotor_quadrature(group, beta, 96)
            rows.append({"group": group, "beta": beta, "quadratures": [low, high],
                         "coarea_order_change": abs(low["coarea_integral"] - high["coarea_integral"]),
                         "scope": "continuous coupled Wilson rotor; not 4D Wilson Gibbs"})
            COUNTS["continuous_group_parameter_pairs"] += 1
    return rows


def main():
    finite = exact_controls()
    continuous = continuous_controls()
    report = {
        "status": "PASS",
        "baseline": "59566bd0a01a4edcf7ea95d2c4be81c0e2a95921",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "sympy": sp.__version__},
        "counts": COUNTS,
        "exact_rational_controls": finite,
        "continuous_haar_diagnostics": continuous,
        "limits": ["Finite rational positive center lifts are controls, not Wilson measurements.",
                   "Continuous quadrature has ordinary floating-point precision, not interval certification.",
                   "No actual four-dimensional Wilson Gibbs sampling, Lean, or external-model review.",
                   "No Wilson refinement-uniform h_theta or signed-capacity estimate is claimed."],
    }
    (ROOT / "CHECKS.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"status": report["status"], "counts": COUNTS,
                      "local_cap_control": finite["local_cap_beats_worst_row"],
                      "max_continuous_energy_error": max(q["energy_absolute_error"]
                          for row in continuous for q in row["quadratures"]),
                      "max_coarea_order_change": max(row["coarea_order_change"] for row in continuous),
                      "limits": report["limits"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
