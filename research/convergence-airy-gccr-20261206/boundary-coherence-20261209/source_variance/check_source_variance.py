#!/usr/bin/env python3
"""Reproducible checks for SV1/SV2; not an interval spectral certificate.

All numerical Wilson integrations use probability continuous SU(2) Haar
quadrature or exact Peter--Weyl coefficients. No finite subgroup replaces
the group. Algebraic controls are labeled separately. Executable outputs
are written only next to this script.
"""

from __future__ import annotations

import contextlib
import io
import itertools
import json
import math
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import eval_gegenbauer, gammaln, ive, roots_jacobi
import sympy as sp


HERE = Path(__file__).resolve().parent
RHO = 3.0 - 2.0 * math.sqrt(2.0)


def exact_checks():
    """Integer/rational checks of the new source diagonal and selection rule."""
    rng = np.random.default_rng(731902)
    # Determinants are taken exactly, not by floating point cancellation.
    cauchy_binet_count = 0
    reflection_count = 0
    for m in (3, 4, 5, 7, 10):
        for _ in range(8):
            x = sp.Matrix(rng.integers(-5, 6, size=(3, m)).tolist())
            minors = [
                x[:, list(ix)].det()
                for ix in itertools.combinations(range(m), 3)
            ]
            assert sum(v * v for v in minors) == (x * x.T).det()
            cauchy_binet_count += 1
            reflection = sp.diag(-1, 1, 1)
            y = reflection * x
            assert y.T * y == x.T * x
            for ix, determinant in zip(
                itertools.combinations(range(m), 3), minors
            ):
                assert y[:, list(ix)].det() == -determinant
            reflection_count += 1

    # Sum epsilon^2=6 is exactly the normalization in the actual product
    # stationary law after its local triplet is L2-orthonormalized.
    epsilon_square = sum(
        sp.LeviCivita(a, b, c) ** 2
        for a, b, c in itertools.product(range(3), repeat=3)
    )
    assert epsilon_square == 6

    # Complete finite label enumeration is a control on the structural
    # proof: it is not used as a cutoff on the theorem's infinite labels.
    def singlets(spins):
        multiplicities = {0: 1}
        for ell in spins:
            new = {}
            for old, mult in multiplicities.items():
                for coupled in range(abs(old - ell), old + ell + 1):
                    new[coupled] = new.get(coupled, 0) + mult
            multiplicities = new
        return multiplicities.get(0, 0)

    odd_singlet_cases = 0
    all_spin_cases = 0
    for m in (1, 2, 3, 4, 5):
        for spins in itertools.product(range(4), repeat=m):
            all_spin_cases += 1
            if sum(spins) % 2 and singlets(spins):
                assert sum(ell > 0 for ell in spins) >= 3
                odd_singlet_cases += 1
    assert singlets((1, 1, 1)) == 1
    assert singlets((1, 1)) == 1
    assert singlets((1,)) == 0

    # Exact adjoint tensor contraction:
    # Haar-central integration multiplies the spin-one leg by c2.
    # Three active legs fuse via epsilon; cutting any one from the other
    # two leaves the adjoint channel. In matrix form its pair realization
    # is the cross product and the following is its intertwiner identity.
    rotations = [
        sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
        sp.Matrix([[1, 0, 0], [0, sp.Rational(3, 5), -sp.Rational(4, 5)],
                   [0, sp.Rational(4, 5), sp.Rational(3, 5)]]),
    ]
    intertwiner_count = 0
    for rot in rotations:
        assert rot.T * rot == sp.eye(3)
        assert rot.det() == 1
        for _ in range(20):
            x = sp.Matrix(rng.integers(-7, 8, size=3).tolist())
            y = sp.Matrix(rng.integers(-7, 8, size=3).tolist())
            assert (rot * x).cross(rot * y) == rot * x.cross(y)
            intertwiner_count += 1

    return {
        "cauchy_binet_exact": cauchy_binet_count,
        "same_gram_opposite_determinants_exact": reflection_count,
        "epsilon_squared_sum": int(epsilon_square),
        "tensor_selection_enumerations": all_spin_cases,
        "odd_singlet_cases_checked": odd_singlet_cases,
        "adjoint_pair_intertwiner_exact": intertwiner_count,
    }


def adjoint_haar_checks():
    """Actual continuous Haar integral of the original bridge density."""
    results = []
    for beta in (0.25, 1.0, 4.0, 16.0, 64.0, 256.0):
        # Under a uniform sphere axis, Ad(cos(theta),sin(theta)n)
        # averages to [(4 cos(theta)^2-1)/3] times the identity.
        def density(theta):
            return (2.0 / math.pi) * math.sin(theta) ** 2 * math.exp(
                beta * (math.cos(theta) - 1.0)
            )

        z, zerr = quad(density, 0.0, math.pi, epsabs=1e-14, epsrel=2e-13)
        angular, aerr = quad(
            lambda theta: density(theta)
            * (4.0 * math.cos(theta) ** 2 - 1.0)
            / 3.0,
            0.0, math.pi, epsabs=1e-14, epsrel=2e-13,
        )
        direct = angular / z
        bessel = float(ive(3, beta) / ive(1, beta))
        error = abs(direct - bessel)
        assert error < 2e-11
        results.append({
            "beta": beta,
            "continuous_haar_adjoint_scalar": direct,
            "original_bessel_c2": bessel,
            "absolute_difference": error,
            "quadrature_reported_abs_error_before_normalization":
                max(zerr, aerr),
        })
    return results


def radial_basis(nodes, ell, max_n):
    labels = np.arange(ell, max_n + 1)
    k = labels - ell
    lam = ell + 1.0
    log_norm2 = (
        (2.0 - 2.0 * lam) * math.log(2.0)
        + gammaln(k + 2.0 * lam)
        - gammaln(k + 1.0)
        - np.log(k + lam)
        - 2.0 * gammaln(lam)
    )
    basis = eval_gegenbauer(k[None, :], lam, nodes[:, None])
    basis *= (1.0 - nodes[:, None] ** 2) ** (ell / 2.0)
    basis *= np.exp(-0.5 * log_norm2)[None, :]
    return labels, basis


def rooted_spectrum(beta, max_n, quadrature_order):
    """All radial modes up to max_n, separately in ell=0 and ell=1.

    This is a Galerkin diagnostic of the exact continuous operator.  The
    theorem relies on the analytic compact-operator limit, not this cap.
    """
    nodes, weights = roots_jacobi(quadrature_order, 0.5, 0.5)
    weights = weights * (2.0 / math.pi)
    magnetic2 = np.exp(-beta * (1.0 - nodes))
    magnetic = np.sqrt(magnetic2)
    rooted = {}
    for ell in (0, 1):
        labels, basis = radial_basis(nodes, ell, max_n)
        c2 = (ive(labels + 1, beta) / ive(1, beta)) ** 2
        magnetic_gram = basis.T @ ((weights * magnetic2)[:, None] * basis)
        gram = c2[:, None] * magnetic_gram * c2[None, :]
        vals, vecs = eigh(gram, check_finite=False)
        order = np.argsort(vals)[::-1]
        vals, vecs = vals[order], vecs[:, order]
        orthogonality = basis.T @ (weights[:, None] * basis)
        root = {
            "top_eigenvalue": float(vals[0]),
            "second_eigenvalue": float(vals[1]),
            "basis_quadrature_orthogonality_error":
                float(np.max(np.abs(orthogonality - np.eye(len(labels))))),
        }
        if ell == 0:
            lam = float(vals[0])
            omega = magnetic * (basis @ (c2 * vecs[:, 0])) / math.sqrt(lam)
            if weights @ omega < 0:
                omega = -omega
            omega_norm = float(weights @ (omega * omega))
            g = np.exp(-math.sqrt(2.0) * beta * (1.0 - nodes))
            mean_g = float(weights @ (omega * omega * g))
            # Exact A=m K^4 m evaluated in the continuous quadrature.
            # The cap affects kinetic coefficients, not the group measure.
            fourier = basis.T @ (weights * magnetic * omega * g)
            joint_g = float(np.sum(c2 * c2 * fourier * fourier) / lam)
            root.update({
                "perron_reconstruction_norm": omega_norm,
                "bounded_class_g_mean": mean_g,
                "bounded_class_g_one_step_covariance": joint_g - mean_g**2,
                "perron_min_on_quadrature_nodes": float(omega.min()),
            })
        rooted[ell] = root

    lambda0 = rooted[0]["top_eigenvalue"]
    r = rooted[1]["top_eigenvalue"] / lambda0
    c2_bridge = float(ive(3, beta) / ive(1, beta))
    # Since m<=1, deleting kinetic n>max_n changes mK^4m by at most
    # c_(max_n+1)^4 in operator norm. This numerical evaluation is not
    # outward rounded and says nothing by itself about quadrature error.
    tail_norm_diagnostic = float((ive(max_n + 2, beta) / ive(1, beta)) ** 4)
    return {
        "beta": beta,
        "max_raw_label": max_n,
        "continuous_haar_quadrature_nodes": quadrature_order,
        "lambda0": lambda0,
        "class_q0": rooted[0]["second_eigenvalue"] / lambda0,
        "spin_one_r": r,
        "c2_bridge": c2_bridge,
        "three_neighbour_chiral_ratio": r**3 * c2_bridge**2,
        "no_bridge_chiral_ratio": r**3,
        "kinetic_cap_absolute_norm_diagnostic": tail_norm_diagnostic,
        "radial_blocks": rooted,
    }


def spectral_checks():
    results = []
    for beta in (1.0, 4.0, 16.0, 64.0, 256.0):
        max_n = int(math.ceil(10.0 * math.sqrt(beta) + 16.0))
        q = max(260, 2 * max_n + 64)
        row = rooted_spectrum(beta, max_n, q)
        # One targeted refinement resolves the concrete truncation/
        # quadrature risk for the reported continuous spectral diagnostics.
        refined = rooted_spectrum(beta, max_n + 12, q + 48)
        comparisons = {}
        for key in ("lambda0", "class_q0", "spin_one_r",
                    "three_neighbour_chiral_ratio"):
            comparisons[key] = abs(row[key] - refined[key])
        comparisons["bounded_class_covariance"] = abs(
            row["radial_blocks"][0]["bounded_class_g_one_step_covariance"]
            - refined["radial_blocks"][0]["bounded_class_g_one_step_covariance"]
        )
        assert max(comparisons.values()) < 3e-10
        row["one_refinement_absolute_differences"] = comparisons
        row["refined_max_raw_label"] = max_n + 12
        row["refined_haar_quadrature_nodes"] = q + 48
        results.append(row)
    return results


def matching_inequality_checks():
    """Abstract exact-law controls, not claimed to be Wilson data."""
    rng = np.random.default_rng(610772)
    maximum_harmonic_minus_affinity = -1.0
    minimum_affinity_observation_increase = 1.0
    for _ in range(80):
        a = rng.random(12)
        b = rng.random(12)
        a /= a.sum()
        b /= b.sum()
        harmonic = float(np.sum(2 * a * b / (a + b)))
        affinity = float(np.sum(np.sqrt(a * b)))
        tv = 0.5 * float(np.abs(a - b).sum())
        assert harmonic <= affinity + 1e-14
        assert tv**2 + affinity**2 <= 1 + 1e-14
        aa = a.reshape(4, 3).sum(axis=1)
        bb = b.reshape(4, 3).sum(axis=1)
        observed = float(np.sum(np.sqrt(aa * bb)))
        assert observed >= affinity - 1e-14
        maximum_harmonic_minus_affinity = max(
            maximum_harmonic_minus_affinity, harmonic - affinity
        )
        minimum_affinity_observation_increase = min(
            minimum_affinity_observation_increase, observed - affinity
        )
    return {
        "positive_law_controls": 80,
        "maximum_harmonic_minus_affinity": maximum_harmonic_minus_affinity,
        "minimum_affinity_increase_under_observation":
            minimum_affinity_observation_increase,
        "scope": "Finite positive-law controls only; not Wilson sampling.",
    }


def analytic_constants():
    # Use high precision: gamma_N and 1-t_star are already small at N=1.
    import mpmath as mp
    mp.mp.dps = 90
    rho = 3 - 2 * mp.sqrt(2)
    table = []
    for n in (1, 2, 4, 8):
        gamma = (4 - rho ** (2 * n)) ** (-mp.mpf(3) / 2) - mp.mpf(1) / 8
        minus_log_t = -mp.log1p(-gamma * gamma / 4) / 2
        table.append({
            "N": n,
            "gamma_N": mp.nstr(gamma, 24),
            "minus_log_t_star": mp.nstr(minus_log_t, 24),
            "leading_M_per_beta_12_over_minus_log_t": mp.nstr(
                12 / minus_log_t, 24
            ),
        })
    return {
        "rho": float(rho),
        "rho_squared": float(rho**2),
        "rho_cubed": float(rho**3),
        "rho_sixth": float(rho**6),
        "stationary_chart_coordinate_variance": 1 / math.sqrt(2),
        "bounded_g_limit_mean": 2 ** (-1.5),
        "bounded_g_limit_one_step_covariance": float(
            (4 - rho**2) ** (-mp.mpf(3) / 2) - mp.mpf(1) / 8
        ),
        "cold_affinity_constants": table,
        "clock_warning": (
            "Fixed N only. Required M coefficient grows like rho^(-4N); "
            "this is not a fixed-positive-physical-time target estimate."
        ),
    }


def main():
    started = time.time()
    result = {
        "status": "PASS if all assertions return; PROVED-DRAFT math, numerical diagnostics only",
        "actual_group": "Continuous SU(2), normalized Haar; no finite subgroup replacement",
        "graph": "M filled square loops connected by original bridge-tree edges",
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sympy": sp.__version__,
        },
        "exact_algebra": exact_checks(),
        "continuous_bridge_haar": adjoint_haar_checks(),
        "continuous_rooted_wilson_spectra": spectral_checks(),
        "abstract_matching_controls": matching_inequality_checks(),
        "analytic_controls": analytic_constants(),
        "not_performed": [
            "No full four-dimensional Wilson Gibbs sampling",
            "No interval or directed-rounding spectral certificate",
            "No outside-model independent audit or Lean proof",
            "No full-target neutral/electric source completion",
        ],
    }
    result["elapsed_seconds"] = time.time() - started
    (HERE / "RESULTS.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    )
    print("PASS: exact source algebra, continuous bridge Haar, rooted Wilson diagnostics.")
    print("Two proof returns; finite floating spectra are diagnostics, not certificates.")
    print(json.dumps(result["exact_algebra"], indent=2))
    for row in result["continuous_rooted_wilson_spectra"]:
        cov = row["radial_blocks"][0]["bounded_class_g_one_step_covariance"]
        print(
            f"beta={row['beta']:6.1f}  r={row['spin_one_r']:.10f}  "
            f"chiral_chain={row['three_neighbour_chiral_ratio']:.10f}  "
            f"g_cov={cov:.10f}"
        )
    print("OUTPUT: RESULTS.json")


if __name__ == "__main__":
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        main()
    text = log.getvalue()
    (HERE / "EXECUTION.log").write_text(text)
    print(text, end="")
