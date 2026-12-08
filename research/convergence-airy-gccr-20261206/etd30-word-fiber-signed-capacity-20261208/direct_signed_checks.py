#!/usr/bin/env python3
"""ETD30 direct signed-transfer diagnostics.

Fraction checks are exact arithmetic on the stated finite spectral/block
models. Floating point checks are diagnostics, not interval certificates.
Continuous integrals are deterministic Haar quadratures for the explicitly
specified finite SU(2)/U(1) reference models, never samples of 4D Wilson Gibbs.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction as F
import itertools
import json
import math
from pathlib import Path
import platform
import random
import sys

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import i0e, i1e, ive, roots_legendre


SEED = 20261208
TOL = 2.0e-11


def require(condition, message):
    if not bool(condition):
        raise AssertionError(message)


def spectral_norm(a):
    return float(np.linalg.svd(a, compute_uv=False)[0])


def exact_moments(atoms, degree):
    return [
        sum((weight * x**j for x, weight in atoms), F(0))
        for j in range(degree + 1)
    ]


def envelope_parameters(m0, m1, m2):
    if m0 == 0:
        return None
    if m0 == m1:
        return None
    a = (m1 - m2) / (m0 - m1)
    w = (m0 * m2 - m1 * m1) / (m0 - 2 * m1 + m2)
    require(F(0) <= a < F(1), "moment node out of support")
    require(F(0) <= w <= m0, "extremal atom mass invalid")
    return a, w


def hermite_coefficients(a, n):
    require(0 <= a < 1 and n >= 2, "invalid Hermite input")
    c = (1 - a**n - n * a**(n - 1) * (1 - a)) / (1 - a)**2
    return ((1 - n) * a**n + a*a*c, n*a**(n - 1) - 2*a*c, c)


def check_exact_moments():
    rng = random.Random(SEED)
    exponents = (2, 3, 4, 5, 8, 16, 32, 64)
    ensembles = [
        [],
        [(F(1), F(1))],
        [(F(0), F(1))],
        [(F(7, 8), F(3, 5))],
        [(F(7, 8), F(100, 101)), (F(1), F(1, 101))],
    ]
    for _ in range(256):
        count = rng.randrange(1, 8)
        atoms = [F(rng.randrange(33), 32) for _ in range(count)]
        weights = [rng.randrange(1, 17) for _ in range(count)]
        mass = F(rng.randrange(1, 10), 10)
        total = sum(weights)
        ensembles.append([(x, mass * F(w, total)) for x, w in zip(atoms, weights)])
    moment_inequalities = 0
    matched_moment_equalities = 0
    robust_inequalities = 0
    edge_cases = 0
    for atoms in ensembles:
        mm = exact_moments(atoms, max(exponents))
        pars = envelope_parameters(*mm[:3])
        if pars is None:
            expected = mm[0]
            for n in exponents:
                require(mm[n] == expected, "zero/all-unit spectral edge case")
                edge_cases += 1
        else:
            a, w = pars
            extremizer = [(a, mm[0] - w), (F(1), w)]
            ext = exact_moments(extremizer, 2)
            require(ext == mm[:3], "two-atom moment matching failed")
            matched_moment_equalities += 3
            for n in exponents:
                bound = w + (mm[0] - w) * a**n
                require(mm[n] <= bound, "sharp moment envelope failed")
                require(
                    exact_moments(extremizer, n)[n] == bound,
                    "extremizer did not attain envelope",
                )
                moment_inequalities += 1
        for a in (F(0), F(1, 3), F(2, 3)):
            for n in (3, 8, 32):
                coeffs = hermite_coefficients(a, n)
                errors = (F(1, 1000), F(1, 1500), F(1, 2000))
                signs = tuple(rng.choice((-1, 1)) for _ in range(3))
                estimates = [mm[j] + signs[j] * errors[j] for j in range(3)]
                robust = sum(
                    (coeffs[j] * estimates[j] + abs(coeffs[j]) * errors[j]
                     for j in range(3)), F(0)
                )
                require(mm[n] <= robust, "uncertain-moment polynomial bound")
                robust_inequalities += 1
    pointwise = 0
    for a in (F(0), F(1, 16), F(1, 4), F(1, 2),
              F(3, 4), F(15, 16), F(31, 32)):
        for n in (2, 3, 4, 5, 8, 16, 32):
            coeffs = hermite_coefficients(a, n)
            for j in range(33):
                x = F(j, 32)
                p = coeffs[0] + coeffs[1] * x + coeffs[2] * x*x
                require(x**n <= p, "Hermite polynomial not a majorant")
                pointwise += 1
    p = F(1, 101)
    rare = exact_moments([(F(7, 8), 1-p), (F(1), p)], 2)
    a, w = envelope_parameters(*rare)
    require(a == F(7, 8) and w == p, "rare plateau was not retained")
    q = F(1, 2)
    gram_power_squared_norm = q**4
    true_two_step_squared_norm = q**2
    require(true_two_step_squared_norm > gram_power_squared_norm,
            "nonnormal negative control lost")
    return {
        "arithmetic": "fractions.Fraction (exact)",
        "spectral_ensembles": len(ensembles),
        "moment_envelope_inequalities": moment_inequalities,
        "matched_moment_equalities": matched_moment_equalities,
        "edge_case_equalities": edge_cases,
        "Hermite_pointwise_inequalities": pointwise,
        "uncertain_moment_inequalities": robust_inequalities,
        "rare_plateau_recovered_exactly": str(w),
        "nonnormal_control": {
            "Gram_B_squared_source_norm": str(gram_power_squared_norm),
            "actual_T_squared_source_norm": str(true_two_step_squared_norm),
        },
    }


def matvec_exact(a, v):
    return [sum((x*y for x, y in zip(row, v)), F(0)) for row in a]


def check_exact_rare_continuous_blocks():
    records = []
    vertex_checks = 0
    power_checks = 0
    for p in (F(1, 10), F(1, 101), F(1, 10000)):
        pi = (p/2, p/2, 1-p)
        for epsilon in (F(1, 10), F(1, 1000)):
            transition = [
                [(1-epsilon) * F(i == j) + epsilon * pi[j]
                 for j in range(3)] for i in range(3)
            ]
            joint = [[pi[i] * transition[i][j] for j in range(3)]
                     for i in range(3)]
            require(all(x > 0 for row in joint for x in row),
                    "rare continuous-block law not strictly positive")
            require(all(sum(joint[i], F(0)) == pi[i] for i in range(3)),
                    "incorrect first marginal")
            require(all(sum((joint[i][j] for i in range(3)), F(0)) == pi[j]
                        for j in range(3)), "incorrect second marginal")
            require(all(joint[i][j] == joint[j][i]
                        for i in range(3) for j in range(3)),
                    "rare law not reversible")
            marker = [F(1), F(-1), F(0)]
            capacities = []
            for f in itertools.product((-1, 1), repeat=3):
                numerator = sum((pi[i] * marker[i] * f[i]
                                 for i in range(3)), F(0))
                capacities.append(numerator**2 / p)
                vertex_checks += 1
            capacity = max(capacities)
            require(capacity == p, "bounded slow capacity should equal p")
            v = marker
            for n in range(1, 21):
                v = matvec_exact(transition, v)
                if n in (1, 2, 7, 20):
                    pairing = sum((pi[i] * marker[i] * v[i]
                                   for i in range(3)), F(0))
                    squared = sum((pi[i] * v[i]**2 for i in range(3)), F(0))
                    require(pairing == p * (1-epsilon)**n,
                            "rare source pairing mismatch")
                    require(squared == p * (1-epsilon)**(2*n),
                            "rare source norm mismatch")
                    power_checks += 2
            records.append({
                "p": str(p), "epsilon": str(epsilon),
                "odd_norm": str(1-epsilon), "capacity": str(capacity),
            })
    return {
        "arithmetic": "fractions.Fraction (exact)",
        "interpretation": "exact lumping of the stated continuous Haar partition model",
        "strictly_positive_true_joint_laws": len(records),
        "bounded_vertex_projection_checks": vertex_checks,
        "source_power_equalities": power_checks,
        "records": records,
    }


def even_odd_bases(n):
    require(n % 2 == 0, "antipodal states need even size")
    half = n // 2
    even = np.zeros((n, half))
    odd = np.zeros((n, half))
    for j in range(half):
        even[j, j] = even[j+half, j] = 1/math.sqrt(2)
        odd[j, j] = 1/math.sqrt(2)
        odd[j+half, j] = -1/math.sqrt(2)
    return even, odd


def global_odd_basis(dimensions):
    n = math.prod(dimensions)
    used = set()
    columns = []
    for flat in range(n):
        if flat in used:
            continue
        coords = np.unravel_index(flat, dimensions)
        flipped = tuple((v+d//2) % d for v, d in zip(coords, dimensions))
        other = int(np.ravel_multi_index(flipped, dimensions))
        column = np.zeros(n)
        column[flat], column[other] = 1/math.sqrt(2), -1/math.sqrt(2)
        columns.append(column)
        used.update((flat, other))
    return np.stack(columns, axis=1)


def check_capped_tensorization(rng):
    max_error = 0.0
    max_marginal_error = 0.0
    records = 0
    for case in range(30):
        count = 1 + case % 3
        matrices = []
        dimensions = []
        odd_norms = []
        for j in range(count):
            n = 4 if (case+j) % 4 else 2
            half = n//2
            perm = np.r_[np.arange(half, n), np.arange(half)]
            kernel = rng.uniform(0.05, 1.0, size=(n, n))
            kernel = (kernel + kernel[np.ix_(perm, perm)])/2
            a0 = np.exp(rng.uniform(-3, 3, size=half))
            b0 = np.exp(rng.uniform(-3, 3, size=half))
            a, b = np.r_[a0, a0], np.r_[b0, b0]
            joint = a[:, None] * kernel * b[None, :]
            joint /= joint.sum()
            px, py = joint.sum(axis=1), joint.sum(axis=0)
            normalized = joint/np.sqrt(px[:, None]*py[None, :])
            max_marginal_error = max(
                max_marginal_error, float(np.max(np.abs(px-px[perm]))),
                float(np.max(np.abs(py-py[perm]))),
            )
            even, odd = even_odd_bases(n)
            require(spectral_norm(even.T@normalized@even) <= 1+TOL,
                    "even normalized contraction failed")
            odd_norms.append(spectral_norm(odd.T@normalized@odd))
            matrices.append(normalized)
            dimensions.append(n)
        product = matrices[0]
        for matrix in matrices[1:]:
            product = np.kron(product, matrix)
        odd = global_odd_basis(tuple(dimensions))
        actual = spectral_norm(odd.T@product@odd)
        expected = max(odd_norms)
        error = abs(actual-expected)
        max_error = max(max_error, error)
        require(error < TOL, "actual capped parity tensorization failed")
        records += 1
    e = F(4001, 29791)
    kappa = e/(1-e)
    require(kappa == F(4001, 25790) and kappa < F(1, 6),
            "cap-uniform rational constant incorrect")
    return {
        "arithmetic": "float64 actual-marginal SVD; stated constant Fraction",
        "independent_positive_capped_laws": records,
        "max_tensor_norm_error": max_error,
        "max_center_marginal_error": max_marginal_error,
        "uniform_reference_constant": str(kappa),
    }


def check_actual_source_frames(rng):
    max_identity_error = 0.0
    max_raw_weighted_error = 0.0
    max_telescope_error = 0.0
    min_residual_eigenvalue = 0.0
    max_bound_violation = 0.0
    max_wrong_haar_error = 0.0
    kernel_count = 0
    chains = 96
    for case in range(chains):
        length = (2, 3, 4, 7)[case % 4]
        dimensions = [int(rng.integers(3, 8)) for _ in range(length+1)]
        pi = rng.uniform(0.1, 1.0, dimensions[0])
        pi /= pi.sum()
        marginals = [pi]
        raw_operators = []
        operators = []
        for i in range(length):
            transition = rng.uniform(0.03, 1.0,
                                     (dimensions[i], dimensions[i+1]))
            transition /= transition.sum(axis=1, keepdims=True)
            next_pi = pi@transition
            xi = rng.uniform(-0.97, 0.97, transition.shape)
            raw = transition*xi
            signed = np.sqrt(pi)[:, None]*raw/np.sqrt(next_pi)[None, :]
            require(spectral_norm(signed) <= 1+TOL,
                    "true normalized signed operator not a contraction")
            # Both sign choices have positive probability under the lifted law.
            joint = pi[:, None]*transition
            require(np.min(joint*(1+xi)/2) > 0 and
                    np.min(joint*(1-xi)/2) > 0,
                    "positive lifted pair law lost")
            raw_operators.append(raw)
            operators.append(signed)
            marginals.append(next_pi)
            pi = next_pi
            kernel_count += 1
        bases = []
        projections = []
        for n in dimensions:
            rank = int(rng.integers(1, n+1))
            u = np.linalg.qr(rng.normal(size=(n, rank)))[0]
            bases.append(u)
            projections.append(u@u.T)
        qs, residuals = [], []
        for i, signed in enumerate(operators):
            u, v = bases[i], bases[i+1]
            a = u.T@signed@v
            c = v.T@signed.T@signed@v
            residual = signed@v-u@a
            defect = c-a.T@a
            max_identity_error = max(
                max_identity_error, float(np.max(np.abs(defect-residual.T@residual))))
            eig = np.linalg.eigvalsh(defect)
            min_residual_eigenvalue = min(min_residual_eigenvalue, float(eig[0]))
            require(eig[0] >= -TOL, "Gram residual matrix is not PSD")
            epsilon = spectral_norm(residual)
            require(abs(epsilon**2-max(0.0, eig[-1])) < TOL,
                    "residual eigenvalue mismatch")
            # Independent computation in physical function coordinates with true pi.
            input_functions = v/np.sqrt(marginals[i+1])[:, None]
            output_functions = u/np.sqrt(marginals[i])[:, None]
            images = raw_operators[i]@input_functions
            actual_c = images.T@(marginals[i][:, None]*images)
            actual_a = output_functions.T@(marginals[i][:, None]*images)
            max_raw_weighted_error = max(
                max_raw_weighted_error, float(np.max(np.abs(actual_c-c))),
                float(np.max(np.abs(actual_a-a))))
            wrong_haar_gram = input_functions.T@input_functions/dimensions[i+1]
            max_wrong_haar_error = max(
                max_wrong_haar_error,
                float(np.max(np.abs(wrong_haar_gram-np.eye(v.shape[1])))))
            qs.append(spectral_norm(a))
            residuals.append(epsilon)
        prefixes = [np.eye(dimensions[0])]
        for signed in operators:
            prefixes.append(prefixes[-1]@signed)
        suffixes = [None]*(length+1)
        suffixes[length] = np.eye(dimensions[-1])
        for i in range(length-1, -1, -1):
            suffixes[i] = operators[i]@projections[i+1]@suffixes[i+1]
        full = prefixes[-1]@projections[-1]
        compressed = projections[0]@suffixes[0]
        telescoping = np.zeros_like(full)
        for i in range(length):
            telescoping += (
                prefixes[i]@(np.eye(dimensions[i])-projections[i])@
                operators[i]@projections[i+1]@suffixes[i+1]
            )
        error = float(np.max(np.abs(full-compressed-telescoping)))
        max_telescope_error = max(max_telescope_error, error)
        bound = math.prod(qs)
        for i in range(length):
            bound += residuals[i]*math.prod(qs[i+1:])
        actual = spectral_norm(prefixes[-1]@bases[-1])
        max_bound_violation = max(max_bound_violation, actual-bound)
        require(actual <= bound+TOL, "source-frame composition bound failed")
    require(max_identity_error < TOL and max_raw_weighted_error < TOL and
            max_telescope_error < TOL, "source frame identity accuracy")
    require(max_wrong_haar_error > 0.05,
            "marginal normalization negative control not discriminating")
    zeta = 0.01
    swap = np.array([[0., 1.], [1., 0.]])
    t = (1-zeta)*swap
    q = t+zeta*np.ones((2, 2))/2
    u = np.array([[1.], [0.]])
    compressed = float((u.T@t@u)[0, 0])
    leakage = spectral_norm(t@u-u@(u.T@t@u))
    actual_two = spectral_norm(t@t@u)
    require(compressed == 0 and actual_two > 0 and np.min(q) > 0,
            "source-frame leakage negative control")
    return {
        "arithmetic": "float64; exact formulas independently derived in manuscript",
        "consistent_actual_chains": chains,
        "strictly_positive_lifted_kernels": kernel_count,
        "max_residual_identity_error": max_identity_error,
        "max_true_marginal_matrix_error": max_raw_weighted_error,
        "max_telescoping_identity_error": max_telescope_error,
        "min_residual_eigenvalue": min_residual_eigenvalue,
        "max_composition_bound_violation": max_bound_violation,
        "wrong_Haar_Gram_negative_control_max_error": max_wrong_haar_error,
        "leakage_counterexample": {
            "compressed_norm": compressed,
            "residual_norm": leakage,
            "actual_two_step_norm": actual_two,
        },
    }


def check_direct_capacity(rng):
    law_count = 40
    sources = 0
    vertices = 0
    max_violation = 0.0
    for case in range(law_count):
        nx, ny = int(rng.integers(3, 8)), int(rng.integers(3, 8))
        joint = rng.uniform(0.01, 1., size=(nx, ny))
        joint /= joint.sum()
        px, py = joint.sum(axis=1), joint.sum(axis=0)
        xi = rng.uniform(-1, 1, size=joint.shape)
        t = joint*xi/np.sqrt(px[:, None]*py[None, :])
        b = t.T@t
        vals, vecs = np.linalg.eigh(b)
        theta = (0.03, 0.08, 0.15, 0.3)[case % 4]
        slow = vecs[:, vals > theta]
        capacity = 0.0
        for signs in itertools.product((-1., 1.), repeat=ny):
            v = np.sqrt(py)*np.asarray(signs)
            value = float(np.sum((slow.T@v)**2))
            capacity = max(capacity, value)
            vertices += 1
        for _ in range(32):
            f = rng.uniform(-1., 1., size=ny)
            v = np.sqrt(py)*f
            actual = float(np.sum((t@v)**2))
            bound = theta*float(v@v)+(1-theta)*capacity
            max_violation = max(max_violation, actual-bound)
            require(actual <= bound+TOL, "direct bounded spectral capacity failed")
            sources += 1
    return {
        "arithmetic": "float64 eigenspaces; bounded capacity maximized over cube vertices",
        "actual_positive_pair_laws": law_count,
        "bounded_source_checks": sources,
        "exact_vertex_enumeration_count": vertices,
        "max_bound_violation": max_violation,
    }


def group_log_f_and_a(t, group):
    t = np.asarray(t, dtype=float)
    if group == "SU2":
        positive = t > 1.e-8
        log_f = np.zeros_like(t)
        a = np.zeros_like(t)
        log_f[positive] = (
            np.log(2*ive(1, t[positive])/t[positive])+t[positive])
        a[positive] = ive(2, t[positive])/ive(1, t[positive])
        log_f[~positive] = t[~positive]**2/8
        a[~positive] = t[~positive]/4
        return log_f, a
    if group == "U1":
        return np.log(i0e(t))+t, i1e(t)/i0e(t)
    raise ValueError(group)


def group_a(t, group):
    return float(group_log_f_and_a(np.array([t]), group)[1][0])


def cap_correlation_gauss(beta, cap, group, order):
    nodes, weights = roots_legendre(order)
    theta = (nodes+1)*math.pi/2
    weights = weights*math.pi/2
    halfcos = np.cos(theta/2)
    log_k, _ = group_log_f_and_a(2*cap*halfcos, group)
    log_b, a_b = group_log_f_and_a(2*beta*halfcos, group)
    log_weight = log_k+log_b
    if group == "SU2":
        log_weight += 2*np.log(np.sin(theta))
    scaled = weights*np.exp(log_weight-np.max(log_weight))
    return float(np.sum(scaled*a_b*halfcos)/np.sum(scaled))


def cap_correlation_adaptive(beta, cap, group):
    peak = float(group_log_f_and_a(np.array([2*cap]), group)[0][0] +
                 group_log_f_and_a(np.array([2*beta]), group)[0][0])

    def integrand(theta, numerator):
        halfcos = math.cos(theta/2)
        log_k, _ = group_log_f_and_a(np.array([2*cap*halfcos]), group)
        log_b, a_b = group_log_f_and_a(np.array([2*beta*halfcos]), group)
        weight = math.exp(float(log_k[0]+log_b[0])-peak)
        if group == "SU2":
            weight *= math.sin(theta)**2
        return weight*float(a_b[0])*halfcos if numerator else weight

    den, den_err = quad(lambda t: integrand(t, False), 0, math.pi,
                        epsabs=1.e-13, epsrel=2.e-12, limit=200)
    num, num_err = quad(lambda t: integrand(t, True), 0, math.pi,
                        epsabs=1.e-13, epsrel=2.e-12, limit=200)
    require(den > 0, "quadrature denominator nonpositive")
    return num/den, (num_err+abs(num/den)*den_err)/den


def single_link_quadrature(beta, group, order=256):
    nodes, weights = roots_legendre(order)
    theta = (nodes+1)*math.pi/2
    weights = weights*math.pi/2*np.exp(beta*(np.cos(theta)-1))
    if group == "SU2":
        weights *= np.sin(theta)**2
    return float(np.sum(weights*np.cos(theta))/np.sum(weights))


def check_continuous_capped_models():
    betas = (0.25, 1., 4., 16.)
    caps = (0., 1., 8., 64., 512., 4096.)
    max_resolution_error = 0.0
    max_adaptive_error = 0.0
    max_adaptive_reported_error = 0.0
    max_zero_cap_error = 0.0
    max_single_link_error = 0.0
    finite_cap_records = []
    total = 0
    adaptive_count = 0
    single_count = 0
    for group in ("SU2", "U1"):
        for beta in (0.125, 1., 4., 16., 128., 256.):
            error = abs(single_link_quadrature(beta, group)-group_a(beta, group))
            max_single_link_error = max(max_single_link_error, error)
            require(error < TOL, "continuous Haar single-link identity")
            single_count += 1
        for beta in betas:
            values = {}
            for cap in caps:
                low = cap_correlation_gauss(beta, cap, group, 128)
                high = cap_correlation_gauss(beta, cap, group, 256)
                max_resolution_error = max(max_resolution_error, abs(low-high))
                require(abs(low-high) < TOL, "two-column quadrature resolution")
                require(-TOL <= high <= 1+TOL, "Rayleigh correlation outside range")
                values[cap] = high
                if cap in (0., 64., 4096.):
                    adaptive, reported = cap_correlation_adaptive(beta, cap, group)
                    max_adaptive_error = max(max_adaptive_error, abs(high-adaptive))
                    max_adaptive_reported_error = max(
                        max_adaptive_reported_error, reported)
                    require(abs(high-adaptive) < TOL,
                            "independent quadrature rule disagreement")
                    adaptive_count += 1
                if cap == 0:
                    error = abs(high-group_a(beta, group))
                    max_zero_cap_error = max(max_zero_cap_error, error)
                    require(error < TOL, "exact zero-cap correlation control")
                total += 1
            uncapped, locked = group_a(beta, group), group_a(2*beta, group)
            require(values[4096.] > uncapped,
                    "correlated cap did not expose slower collective mode")
            require(abs(values[4096.]-locked) < 0.001,
                    "large cap not close to proved locking limit")
            finite_cap_records.append({
                "group": group, "beta": beta,
                "uncapped_exact_Bessel": uncapped,
                "cap_64": values[64.], "cap_512": values[512.],
                "cap_4096": values[4096.],
                "proved_K_to_infinity_limit": locked,
                "finite_cap_limit_error": abs(values[4096.]-locked),
            })
    redundancy = []
    for group in ("SU2", "U1"):
        beta = 256.
        width, columns = 256, 1_000_000
        q = group_a(beta, group)
        signed_norm = q**width
        log_overlap_upper = -columns*q**(4*width)/2
        require(0 < signed_norm < 0.7 and log_overlap_upper < -100,
                "parallel redundancy control not discriminating")
        redundancy.append({
            "group": group, "beta": beta, "width": width,
            "columns": columns, "direct_global_odd_norm": signed_norm,
            "log_of_absolute_Gram_loss_upper_bound": log_overlap_upper,
            "scope": "independent uncapped column reference; upper bound, not computed loss",
        })
    for beta in (1., 4., 16., 256., 4096.):
        width = math.ceil(2*(1+beta)*math.log(32))
        require(group_a(beta, "SU2")**width <= 1/32,
                "cap-uniform reference width sanity check")
    return {
        "arithmetic": "float64 deterministic continuous Haar quadratures",
        "single_link_integrals": single_count,
        "two_column_parameter_pairs": total,
        "Gauss_Legendre_orders": [128, 256],
        "adaptive_QUADPACK_comparisons": adaptive_count,
        "max_two_resolution_difference": max_resolution_error,
        "max_adaptive_rule_difference": max_adaptive_error,
        "max_adaptive_reported_error_estimate": max_adaptive_reported_error,
        "max_zero_cap_exact_control_error": max_zero_cap_error,
        "max_single_link_Bessel_error": max_single_link_error,
        "coupled_cap_records": finite_cap_records,
        "parallel_redundancy_controls": redundancy,
        "not_claimed": [
            "a full odd operator norm for the correlated two-column model",
            "interval-certified quadrature",
            "interacting 4D Wilson Gibbs sampling",
        ],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    rng = np.random.default_rng(SEED)
    results = {
        "utc_started": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "scope": "finite proofs/negative controls and deterministic reference integrals, not Wilson sampling",
        "floating_tolerance": TOL,
    }
    checks = (
        ("exact_moments", check_exact_moments),
        ("exact_rare_continuous_blocks", check_exact_rare_continuous_blocks),
        ("capped_tensorization", lambda: check_capped_tensorization(rng)),
        ("actual_source_frames", lambda: check_actual_source_frames(rng)),
        ("direct_spectral_capacity", lambda: check_direct_capacity(rng)),
        ("continuous_capped_models", check_continuous_capped_models),
    )
    print("ETD30 DIRECT SIGNED CHECKS", flush=True)
    print(json.dumps(results, indent=2), flush=True)
    for name, function in checks:
        result = function()
        results[name] = result
        print(f"PASS {name}", flush=True)
        print(json.dumps(result, indent=2), flush=True)
    results["status"] = "ALL CHECKS PASS"
    results["utc_finished"] = datetime.now(timezone.utc).isoformat()
    if args.json is not None:
        args.json.write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    print("ALL CHECKS PASS", flush=True)


if __name__ == "__main__":
    main()
