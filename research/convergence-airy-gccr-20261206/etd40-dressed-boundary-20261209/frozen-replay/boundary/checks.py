#!/usr/bin/env python3
"""Focused finite checks for BA1/BA2/BA3; no 4D sampling or interval certificate.

Exact rational inverse-deficit character matrix is distinct from floating
continuous SU(2) single-face spectral diagnostics. All artifact paths are
relative to this file; reproducible without network access.
"""
from __future__ import annotations

from fractions import Fraction
from math import comb, floor, pi, sqrt
from pathlib import Path
import json
import platform

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import eval_gegenbauer, gammaln, ive, roots_jacobi

ROOT = Path(__file__).resolve().parent
CH = 4 * sqrt(2) / (3 * pi)
HARDY = 3 * CH ** (2 / 3)


def add(a, b):
    c = [0] * max(len(a), len(b))
    for k, v in enumerate(a):
        c[k] += v
    for k, v in enumerate(b):
        c[k] += v
    return c


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def exact_inverse_character_matrix(max_n=24):
    # U_n(x) via its integer recurrence. Haar/(1-x) becomes
    # 2(1+x) dx/(pi sqrt(1-x^2)); all moments are rational.
    polys = [[1], [0, 2]]
    for n in range(1, max_n):
        polys.append(add([0] + [2 * a for a in polys[n]],
                         [-a for a in polys[n - 1]]))
    count = 0
    for n in range(max_n + 1):
        for m in range(max_n + 1):
            p = mul(mul(polys[n], polys[m]), [1, 1])
            integral = sum((Fraction(2 * a * comb(k, k // 2), 4 ** (k // 2))
                            for k, a in enumerate(p) if k % 2 == 0), Fraction(0))
            assert integral == 2 * (min(n, m) + 1), (n, m, integral)
            count += 1
    floating = []
    for j in [0, 1, 2, 4, 8, 16, 32, 64]:
        ns = np.arange(1, j + 2)
        mat = 2 * np.minimum.outer(ns, ns)
        top = float(eigh(mat.astype(float), eigvals_only=True)[-1])
        exact_formula = 1 / (1 - np.cos(pi / (2 * j + 3)))
        dimension = (j + 1) * (j + 2) * (2 * j + 3) // 6
        envelope = HARDY * dimension ** (2 / 3)
        assert abs(top - exact_formula) <= 3e-11 * top
        assert top <= envelope * (1 + 1e-12)
        floating.append(dict(J=j, exact_character_top_formula=float(exact_formula),
                             numerical_top=top, BA1_envelope=envelope,
                             envelope_ratio=envelope / top))
    return dict(status="EXACT-FINITE-CERTIFICATE for the rational integral identity only",
                exact_entries=count, matrix_formula="2*(min(n,m)+1)",
                spectral_status="NUMERICAL-DIAGNOSTIC", spectral=floating)


def geometric_constants():
    rows = []
    universal = 2 * (2 / pi) ** (1 / 3) * np.exp(5 / 3)
    for b in [1, 2, 3, 4, 8, 16, 32, 64, 128, 1024]:
        alpha = 1.5 * b
        log_cb = .5 * b * np.log(2 / pi) - gammaln(alpha + 1)
        coefficient = b * alpha / (alpha - 1) * np.exp(log_cb / alpha)
        assert coefficient < universal < 10
        rows.append(dict(b=b, joint_coefficient=float(coefficient),
                         universal_envelope=float(universal)))
    caps = []
    for delta in [.001, .01, .1, .5, 1, 1.5, 2]:
        actual, error = quad(lambda t: 2 / pi * sqrt(max(0., t * (2 - t))),
                             0, delta, epsabs=1e-13, epsrel=1e-13)
        envelope = CH * delta ** 1.5
        assert actual <= envelope + 1e-12
        caps.append(dict(delta=delta, haar_cap=actual, envelope=envelope,
                         reported_quadrature_error=error))
    return dict(status="NUMERICAL-DIAGNOSTIC", coefficients=rows, caps=caps)


def sharp_harmonic_blocks():
    # Rational squared coefficients on ALL angular sectors, not just characters.
    exact_count = 0
    for n in range(65):
        for ell in range(n + 1):
            a2 = Fraction((n-ell+1)*(n+ell+2), 4*(n+1)*(n+2))
            assert a2 == Fraction(1, 4) * (1 - Fraction(ell*(ell+1), (n+1)*(n+2)))
            assert 0 < a2 <= Fraction(1, 4)
            assert (a2 == Fraction(1, 4)) == (ell == 0)
            exact_count += 1
    largest_error = 0.
    quadratures = 0
    for n in range(11):
        for ell in range(n + 1):
            lam = ell + 1
            k = n - ell
            nodes, weights = roots_jacobi(80, lam-.5, lam-.5)

            def norm(degree):
                return np.exp((1-2*lam)*np.log(2) + np.log(pi)
                              + gammaln(degree+2*lam) - np.log(degree+lam)
                              - 2*gammaln(lam) - gammaln(degree+1))

            pk = eval_gegenbauer(k, lam, nodes) / sqrt(norm(k))
            pp = eval_gegenbauer(k+1, lam, nodes) / sqrt(norm(k+1))
            actual = float(np.dot(weights, nodes*pk*pp))
            predicted = .5 * sqrt(1 - ell*(ell+1)/((n+1)*(n+2)))
            largest_error = max(largest_error, abs(actual-predicted))
            assert abs(actual-predicted) < 2e-12
            quadratures += 1

    # Full angular-vector identity: B_n retains every ell,a channel.
    rng = np.random.default_rng(20261209)
    vector_errors = []
    for cutoff in [1, 2, 3, 5, 8]:
        blocks = []
        coordinates = []
        for n in range(cutoff + 2):
            coords = [(ell, a) for ell in range(n+1) for a in range(-ell, ell+1)]
            coordinates.append(coords)
            z = rng.normal(size=len(coords)) + 1j*rng.normal(size=len(coords))
            blocks.append(z if n <= cutoff else np.zeros_like(z))
        norm = sqrt(sum(np.vdot(z, z).real for z in blocks))
        blocks = [z/norm for z in blocks]
        u = np.array([np.linalg.norm(z) for z in blocks])
        cross = 0.
        direct_factor = .5*u[0]**2
        align = 0.
        for n in range(cutoff+1):
            bpsi = np.zeros_like(blocks[n+1])
            target_index = {q: i for i, q in enumerate(coordinates[n+1])}
            for i, (ell, a) in enumerate(coordinates[n]):
                coeff = sqrt(1-ell*(ell+1)/((n+1)*(n+2)))
                bpsi[target_index[(ell, a)]] = coeff*blocks[n][i]
            pairing = float(np.vdot(blocks[n+1], bpsi).real)
            cross += pairing
            gap = u[n]*u[n+1] - pairing
            assert gap >= -1e-13
            align += gap
            direct_factor += .5*(np.linalg.norm(blocks[n+1]-bpsi)**2
                                   + u[n]**2-np.linalg.norm(bpsi)**2)
        deficit = 1-cross
        profile = .5*(u[0]**2 + np.sum(np.diff(u)**2))
        error = max(abs(deficit-profile-align), abs(deficit-direct_factor))
        assert error < 2e-12
        vector_errors.append(dict(cutoff=cutoff, error=error))
    return dict(exact_status="EXACT-FINITE-CERTIFICATE for rational squared coefficients only",
                exact_angular_coefficients=exact_count,
                quadrature_status="NUMERICAL-DIAGNOSTIC",
                normalized_radial_quadratures=quadratures,
                maximum_quadrature_error=largest_error,
                complete_angular_vector_identity=vector_errors)


def one_face(beta, theta=.02):
    # Complete continuous SU(2) character fusion, with a floating cutoff.
    # G = K^(1/2) exp[beta(W-1)] K^(1/2), K chi_n=c_n^4 chi_n.
    cutoff = max(24, int(np.ceil(12 * sqrt(beta) + 10)))
    labels = np.arange(cutoff + 1)
    c = ive(labels + 1, beta) / ive(1, beta)
    ell = np.arange(2 * cutoff + 1)
    magnetic_coeff = 2 * (ell + 1) * ive(ell + 1, beta) / beta
    gram = np.empty((cutoff + 1, cutoff + 1))
    for i in labels:
        for j in labels:
            gram[i, j] = np.sum(magnetic_coeff[abs(i-j):i+j+1:2])
    gram *= np.outer(c*c, c*c)
    vals, vecs = eigh(gram)
    top = float(vals[-1])
    q = float(vals[-2] / top)
    window = vecs[:, vals >= theta * top]
    dmat = np.eye(cutoff + 1) - .5 * np.diag(np.ones(cutoff), 1) \
           - .5 * np.diag(np.ones(cutoff), -1)
    curvature = float(eigh(window.T @ dmat @ window, eigvals_only=True)[-1])
    overlap_rows = []
    for j in sorted(set([0, 1, 2, int(beta ** .25), int(sqrt(beta))])):
        qf_sq = float(eigh(window[:j+1].T @ window[:j+1], eigvals_only=True)[-1])
        dim_j = (j + 1) * (j + 2) * (2 * j + 3) / 6
        bound = min(1., HARDY * dim_j ** (2/3) * curvature)
        assert qf_sq <= bound + 3e-12, (beta, j, qf_sq, bound)
        overlap_rows.append(dict(J=j, actual_cutoff_window_overlap=qf_sq,
                                 BA1_bound_from_actual_curvature=bound))

    # For a length-two/length-two split, chi_n(A B^-1) has (n+1)^2
    # Schmidt values 1/(n+1). A superposition has eigenvalues p_n/(n+1)^2.
    states = [vecs[:, -1].astype(complex)]
    if window.shape[1] >= 2:
        states.append((window[:, -1] + 1j * window[:, -2]) / sqrt(2))
    entanglement = []
    for state_id, state in enumerate(states):
        p = np.abs(state) ** 2
        deficit = float(np.vdot(state, dmat @ state).real)
        positive = p > 0
        shannon = float(-np.dot(p[positive], np.log(p[positive])))
        representation = float(2 * np.dot(p, np.log(labels + 1)))
        entropy = shannon + representation
        a = HARDY * deficit
        entropy_lower = max(0., -np.log(a) - 1)  # b=2, one-face expectation input
        assert entropy >= entropy_lower - 1e-10
        u = np.sqrt(p)
        charge_profile = .5 * np.sum(np.diff(np.r_[0., u, 0.])**2)
        charge_alignment = float(np.sum(u[:-1]*u[1:]
                                        - np.real(np.conj(state[1:])*state[:-1])))
        assert abs(deficit-charge_profile-charge_alignment) < 3e-12
        assert charge_alignment >= -3e-12
        assert float(np.max(p)) <= sqrt(2*deficit) + 3e-12
        assert shannon >= max(0., -.5*np.log(2*deficit)) - 3e-12
        width = sqrt(beta)
        phase = np.arctan(labels/width)
        rotated = state*np.exp(1j*phase)
        rotated_deficit = float(np.vdot(rotated, dmat@rotated).real)
        phase_bound = (sqrt(deficit) + 1/(sqrt(2)*width))**2
        assert rotated_deficit <= phase_bound + 3e-12
        eig = p / (labels + 1) ** 2
        order = np.argsort(eig)[::-1]
        rank_rows = []
        for rank in [1, 2, 4, 16, 64, 256, 1024]:
            remaining = rank
            fidelity = 0.
            for n in order:
                take = min(remaining, int((n+1)**2))
                fidelity += take * eig[n]
                remaining -= take
                if not remaining:
                    break
            delta = .25
            b = 2
            k = b - floor(delta*b)
            ell_opt = (k * rank * delta / (2*a)) ** (1/(k+2))
            ell_cut = max(1.00000001, ell_opt)
            bound = min(1., a * ell_cut**2 / delta + rank / ell_cut**k)
            assert fidelity <= bound + 3e-12
            rank_rows.append(dict(rank=rank, exact_finite_core_best_fidelity=float(fidelity),
                                  BA2_bound_from_actual_deficit=float(bound)))
        entanglement.append(dict(state_id=state_id,
                                 source="vacuum" if state_id == 0 else "complex two-mode interference",
                                 actual_deficit=deficit,
                                 entropy=entropy,
                                 representation_entropy=representation,
                                 shannon_entropy=shannon,
                                 BA2_lower_from_actual_deficit=float(entropy_lower),
                                 BA3_charge_profile=charge_profile,
                                 BA3_charge_alignment=charge_alignment,
                                 BA3_maximum_charge_probability=float(np.max(p)),
                                 BA3_atom_bound_from_actual_deficit=min(1., sqrt(2*deficit)),
                                 BA3_smooth_phase_deficit=rotated_deficit,
                                 BA3_smooth_phase_upper_bound=phase_bound,
                                 fidelity=rank_rows))
    omitted_A_norm = float((ive(cutoff + 2, beta) / ive(1, beta)) ** 4)
    return dict(beta=beta, cutoff=cutoff, lambda0_floating=top,
                second_ratio=q, theta=theta, window_dimension=window.shape[1],
                window_deficit_norm=curvature,
                positive_omitted_A_spectrum_bound_floating=omitted_A_norm,
                omitted_bound_relative_to_core_top=omitted_A_norm/top,
                window_overlap=overlap_rows, entanglement=entanglement)


def main():
    result = dict(
        scope="BA1/BA2/BA3 finite Haar and actual continuous one-face controls; no 4D Gibbs, interval core, Lean or continuum claim",
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
        exact_inverse_deficit=exact_inverse_character_matrix(),
        geometric_constants=geometric_constants(),
        sharp_harmonic_blocks=sharp_harmonic_blocks(),
        one_face=dict(status="NUMERICAL-DIAGNOSTIC", cases=[one_face(b) for b in [4., 16., 64., 256.]]),
        passed=True,
    )
    (ROOT / "checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(dict(passed=True,
                         exact_inverse_entries=result["exact_inverse_deficit"]["exact_entries"],
                         exact_angular_coefficients=result["sharp_harmonic_blocks"]["exact_angular_coefficients"],
                         harmonic_quadratures=result["sharp_harmonic_blocks"]["normalized_radial_quadratures"],
                         actual_continuous_cases=len(result["one_face"]["cases"]),
                         cases=[dict(beta=r["beta"], q=r["second_ratio"],
                                     vacuum_entropy=r["entanglement"][0]["entropy"],
                                     representation_entropy=r["entanglement"][0]["representation_entropy"])
                                for r in result["one_face"]["cases"]]), indent=2))


if __name__ == "__main__":
    main()
