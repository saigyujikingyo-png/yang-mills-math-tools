#!/usr/bin/env python3
"""ETD30 weighted SU(2) word checks.

Exact: finite integer Clebsch--Gordan coefficients, a free-word identity,
S^3 moment arithmetic, and a posterior-weight regression example.
Numerical: continuous normalized Haar integrals, quaternion importance
sampling, centralizer averaging, and a special-function density check.
No interacting Wilson Gibbs sampling and no continuum certification.
"""

from collections import Counter
from fractions import Fraction
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre, spence


def cg_product(a, b):
    out = Counter()
    for da, ca in a.items():
        for db, cb in b.items():
            for dc in range(abs(da - db) + 1, da + db, 2):
                out[dc] += ca * cb
    return {d: c for d, c in out.items() if c}


def reduce_word(word):
    stack = []
    for letter in word:
        if stack and stack[-1] == -letter:
            stack.pop()
        else:
            stack.append(letter)
    return stack


def inv_word(word):
    return [-x for x in reversed(word)]


def comm_word(a, b):
    return a + b + inv_word(a) + inv_word(b)


def exact_checks():
    coefficients = []
    for n in range(1, 49):
        square = {2 * j + 1: 1 for j in range(n)}
        doubled = {2 * j + 1: (-1) ** (n - 1 - j) for j in range(n)}
        expanded = cg_product(square, doubled)
        got = (expanded.get(1, 0), expanded.get(3, 0))
        expected = (int(n % 2 == 1), int(n % 2 == 0))
        assert got == expected, (n, got, expected)
        assert doubled.get(1, 0) == (-1) ** (n - 1)
        coefficients.append([n, *got])

    # S = Q^-1 P^-1 R, hence R = P Q S. Both sides are free words.
    p, q, s = [1], [2], [3]
    r = p + q + s
    lhs = comm_word(p, q) + comm_word(inv_word(p), r)
    rhs = p + q + comm_word(inv_word(p), s) + inv_word(p + q)
    assert reduce_word(lhs) == reduce_word(rhs)

    # Uniform S^3: E q_i^4=1/8, E q_i^2 q_j^2=1/24 (i != j).
    f_second = 2 * Fraction(1, 8) - 2 * Fraction(1, 24)
    assert f_second == Fraction(1, 6)
    kappa = Fraction(2, 3)
    correlated_moment = kappa * f_second**2
    assert correlated_moment == Fraction(1, 54)

    # Prior-small exceptional set can have order-one ACTUAL pooled mass.
    # Equal reference sectors; each has good mass999/1000 and bad1/1000.
    # Weight r+=1000 on bad, r-=1 everywhere; all good weights are1.
    ref_bad = Fraction(1, 1000)
    zplus = 1 - ref_bad + 1000 * ref_bad
    zminus = Fraction(1)
    actual_bad = (1000 + 1) * ref_bad / (zplus + zminus)
    bias = (zplus - zminus) / (zplus + zminus)
    assert bias > 100 * ref_bad
    assert bias <= actual_bad
    # Use only the good-event subkernel: q0=0, alpha=1-actual_bad.
    alpha = 2 * (1 - ref_bad) / (zplus + zminus)
    assert alpha + actual_bad == 1
    assert abs(bias) <= 1 - alpha

    return {
        "status": "EXACT-FINITE-CERTIFICATE",
        "character_dimensions": [1, 48],
        "coefficient_pairs_checked": len(coefficients),
        "free_word_identity": "[P,Q][P^-1,PQS]=(PQ)[P^-1,S](PQ)^-1",
        "reduced_word": reduce_word(lhs),
        "fiber_second_moment": str(f_second),
        "correlated_moment_kappa_2_over_3": str(correlated_moment),
        "posterior_regression": {
            "reference_bad_mass": str(ref_bad),
            "actual_bad_mass": str(actual_bad),
            "actual_bias": str(bias),
            "good_subkernel_mass": str(alpha),
        },
    }


def character(n, c):
    # Chebyshev U_(n-1), avoiding sin(theta) division at the endpoints.
    c = np.asarray(c)
    if n == 1:
        return np.ones_like(c)
    prev, cur = np.ones_like(c), 2 * c
    for _ in range(2, n):
        prev, cur = cur, 2 * c * cur - prev
    return cur


def haar_quadrature():
    nodes, weights = roots_legendre(768)
    theta = (nodes + 1) * math.pi / 2
    weights = weights * np.sin(theta) ** 2
    # (2/pi)sin^2(theta)dtheta and the affine Jacobian cancel.
    c = np.cos(theta)
    max_error = 0.0
    cases = 0
    for eps in [-1 / 3, 0.0, 0.25, 0.75, 1.0]:
        a = 1 + eps * character(3, c)
        assert a.min() >= -1e-14
        max_error = max(max_error, abs(float(weights @ a) - 1))
        for n in range(1, 25):
            integrand = a * character(n, c) ** 2 * character(n, 2 * c**2 - 1)
            value = float(weights @ integrand) / n**2
            target = (1.0 if n % 2 else eps) / n**2
            max_error = max(max_error, abs(value - target))
            cases += 1
    assert max_error < 3e-11, max_error
    return {
        "status": "NUMERICAL-DIAGNOSTIC",
        "haar_nodes": len(theta),
        "weighted_moment_cases": cases,
        "maximum_absolute_error": max_error,
    }, theta, weights


def density_checks(theta, weights):
    def r_density(t):
        t = np.asarray(t)
        return np.imag(spence(1 - np.exp(1j * t))) / np.sin(t)

    r = r_density(theta)
    reflected = r_density(math.pi - theta)
    assert r.min() > 0
    norm = float(weights @ r)
    assert abs(norm - 1) < 3e-10, norm
    integral_error = 0.0
    for angle in np.linspace(0.031, math.pi - 0.031, 17):
        # Integrate the logarithmic singularity analytically first.
        regular_part, _ = quad(
            lambda t: -math.log(float(np.sinc(t / (2 * math.pi)))),
            0,
            float(angle),
            epsabs=2e-12,
            epsrel=2e-12,
        )
        cl2_quad = angle * (1 - math.log(angle)) + regular_part
        got = float(r_density(angle))
        integral_error = max(integral_error, abs(got - cl2_quad / math.sin(angle)))
    assert integral_error < 3e-10, integral_error
    r_even = (r + reflected) / 2
    r_odd = (r - reflected) / 2
    max_capacity_violation = 0.0
    terminal_rows = []
    for eps in [-1 / 3, 0.0, 0.25, 0.75, 1.0]:
        p = r_even + eps * r_odd
        p_flip = r_even - eps * r_odd
        ratio = np.abs(p - p_flip) / (p + p_flip)
        max_capacity_violation = max(max_capacity_violation, float(ratio.max() - abs(eps)))
        for t in [0.0, 1.0, 5.0, 30.0, 1000.0]:
            terminal = np.exp(t * (np.cos(theta) - 1))
            zp = float(weights @ (terminal * p))
            zm = float(weights @ (terminal * p_flip))
            bias = (zp - zm) / (zp + zm)
            assert abs(bias) <= abs(eps) + 2e-13
            terminal_rows.append({"epsilon": eps, "terminal_t": t, "bias": bias})
    assert max_capacity_violation < 2e-13
    endpoint_rows = []
    for angle in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
        rp, rm = float(r_density(angle)), float(r_density(math.pi - angle))
        endpoint_rows.append({
            "theta": angle,
            "r": rp,
            "reflected_r": rm,
            "center_ratio": (rp - rm) / (rp + rm),
            "r_minus_1_minus_log_theta": rp - (1 - math.log(angle)),
        })
    return {
        "status": "NUMERICAL-DIAGNOSTIC",
        "density_normalization": norm,
        "clausen_independent_integral_max_error": integral_error,
        "maximum_capacity_bound_violation": max_capacity_violation,
        "terminal_checks": terminal_rows,
        "endpoint_checks": endpoint_rows,
    }


def qmul(a, b):
    scalar = a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True)
    vector = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([scalar, vector], axis=-1)


def qinv(q):
    return q * np.array([1.0, -1.0, -1.0, -1.0])


def comm(a, b):
    return qmul(qmul(qmul(a, b), qinv(a)), qinv(b))


def shared_word(p, q, r):
    return qmul(comm(p, q), comm(p, r))


def random_haar(rng, count):
    vals = rng.normal(size=(count, 4))
    return vals / np.linalg.norm(vals, axis=1)[:, None]


def f_value(q, axis):
    return q[..., 0] ** 2 - np.sum(q[..., 1:] * axis, axis=-1) ** 2


def quaternion_checks():
    rng = np.random.default_rng(2026120830)
    count = 262144
    p, q, r = [random_haar(rng, count) for _ in range(3)]
    axis = p[:, 1:] / np.linalg.norm(p[:, 1:], axis=1)[:, None]
    fq, fr = f_value(q, axis), f_value(r, axis)
    eps, kappa = 0.4, 0.7
    weight = (1 + eps * character(3, p[:, 0])) * (1 + kappa * fq * fr)
    w = shared_word(p, q, r)
    wr = qmul(comm(p, q), comm(qinv(p), r))
    rows = []
    max_z = 0.0
    for name, output, importance, epsilon in [
        ("shared_Haar", w, np.ones(count), 0.0),
        ("shared_correlated_weighted", w, weight, eps),
        ("reverse_generator_Haar", wr, np.ones(count), None),
    ]:
        for n in range(1, 9):
            values = importance * character(n, output[:, 0])
            mean = float(values.mean())
            se = float(values.std(ddof=1) / math.sqrt(count))
            target = 1 / n if epsilon is None else (1.0 if n % 2 else epsilon) / n**2
            if se > 0:
                z = abs(mean - target) / se
                max_z = max(max_z, z)
                assert abs(mean - target) < 7 * se + 2e-4, (name, n, mean, target, se)
            else:
                z = 0.0
                assert abs(mean - target) < 1e-14
            rows.append({"law": name, "dimension": n, "estimate": mean,
                         "target": target, "standard_error": se, "z_score": z})

    corr_values = weight * fq * fr
    corr = float(corr_values.mean())
    corr_se = float(corr_values.std(ddof=1) / math.sqrt(count))
    assert abs(corr - kappa / 36) < 7 * corr_se + 2e-4

    # Independent pointwise check of exact centralizer invariance and
    # its continuous trigonometric average (16 equispaced phases).
    maximum_word_change = 0.0
    maximum_fiber_mean = 0.0
    fiber_count = 96
    phases = 2 * math.pi * np.arange(16) / 16
    for i in range(fiber_count):
        hs = np.column_stack([np.cos(phases), np.sin(phases)[:, None] * axis[i]])
        qh = qmul(np.broadcast_to(q[i], hs.shape), hs)
        rk = qmul(np.broadcast_to(r[i], hs.shape), hs[::-1])
        ph = np.broadcast_to(p[i], hs.shape)
        changed = shared_word(ph, qh, rk)
        maximum_word_change = max(maximum_word_change, float(np.max(np.abs(changed - w[i]))))
        maximum_fiber_mean = max(maximum_fiber_mean, abs(float(f_value(qh, axis[i]).mean())))
    assert maximum_word_change < 5e-14
    assert maximum_fiber_mean < 5e-14

    return {
        "status": "NUMERICAL-DIAGNOSTIC",
        "method": "independent Haar quaternion importance sampling; no Wilson Gibbs chain",
        "seed": 2026120830,
        "samples": count,
        "moment_checks": rows,
        "maximum_z_score": max_z,
        "correlated_input_density_minimum_sampled": float(weight.min()),
        "correlated_f_product": corr,
        "correlated_f_product_target": kappa / 36,
        "correlated_f_product_standard_error": corr_se,
        "centralizer_pointwise_checks": fiber_count * len(phases),
        "maximum_quaternion_word_change": maximum_word_change,
        "maximum_fiber_mean": maximum_fiber_mean,
    }


def main():
    exact = exact_checks()
    quadrature, theta, weights = haar_quadrature()
    density = density_checks(theta, weights)
    quaternions = quaternion_checks()
    print(json.dumps({
        "suite": "ETD30-WEIGHTED-WORD",
        "result": "PASS",
        "exact": exact,
        "continuous_haar": quadrature,
        "density": density,
        "quaternions": quaternions,
        "limitations": [
            "All-dimension claims are proved analytically in WEIGHTED-WORD-CHANNEL.md.",
            "Floating quadrature and Monte Carlo are numerical diagnostics, not interval certificates.",
            "No actual interacting Wilson conditional law or posterior residual is estimated.",
            "No external-model review or Lean kernel run occurred.",
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
