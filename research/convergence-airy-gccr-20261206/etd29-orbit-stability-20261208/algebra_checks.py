#!/usr/bin/env python3
"""Finite exact and floating checks for ETD29 algebra; no Wilson sampler.

Run: python checks.py
Analytic proofs, not these checks, establish the uniform statements.
"""
from fractions import Fraction as F
from itertools import product
import json
import math
import random

import numpy as np
from scipy.special import ive


def prod(xs):
    result = F(1)
    for x in xs:
        result *= x
    return result


def one_exact_case(ds, rs):
    xs = [(d + r) / (1 + d * r) for d, r in zip(ds, rs)]
    p, q = prod(ds), prod(xs)
    eta = max(map(abs, rs))
    effective = abs((q - p) / (1 - p * q))
    # Equivalent rational form of hyperbolic product nonexpansiveness.
    assert effective <= eta, (ds, rs, effective, eta)
    chis = [1 - x * x for x in xs]
    budget = sum(chis)
    a2 = q * q
    assert a2 >= 1 - budget
    assert a2 <= (1 - budget / len(ds)) ** len(ds)
    for d, r, x, chi in zip(ds, rs, xs, chis):
        assert chi == (1 - d * d) * (1 - r * r) / (1 + d * r) ** 2
        e = abs(r)
        assert chi >= (1 - e) / (1 + e) * (1 - d * d)
        assert chi <= (1 + e) / (1 - e) * (1 - d * d)
        assert abs(x) <= (abs(d) + e) / (1 + e * abs(d))
    return float(effective / eta) if eta else 0.0


def exact_reference_checks():
    count = 0
    max_fraction = 0.0
    ds_grid = [F(-3, 4), F(-1, 4), F(0), F(1, 4), F(3, 4)]
    rs_grid = [F(-1, 3), F(0), F(1, 3)]
    for n in (1, 2, 3):
        for ds in product(ds_grid, repeat=n):
            for rs in product(rs_grid, repeat=n):
                max_fraction = max(max_fraction, one_exact_case(ds, rs))
                count += 1
    rng = random.Random(2026120828)
    for n in range(1, 13):
        for _ in range(100):
            ds = [F(rng.randrange(-999, 1000), 1000) for _ in range(n)]
            rs = [F(rng.randrange(-99, 100), 100) for _ in range(n)]
            max_fraction = max(max_fraction, one_exact_case(ds, rs))
            count += 1
    # A boundary family with arbitrary band count and sharp effective eta.
    for n in (1, 2, 8, 32):
        for denom in (10, 100, 10000):
            ds = [F(-1, 7)] + [1 - F(1, denom)] * (n - 1)
            rs = [F(2, 7)] + [F(0)] * (n - 1)
            one_exact_case(ds, rs)
            count += 1
    return {"cases": count, "max_effective_rho_over_max_rho": max_fraction}


def exact_orbit_checks():
    """Several correlated outer orbits, summed directly, not sampled."""
    rng = random.Random(2026120829)
    total_states = 0
    families = 0
    for n in range(1, 7):
        for _ in range(6):
            outer = []
            for orbit in range(3):
                weight = F(rng.randrange(1, 10), 13)
                sigma = 1 if orbit % 2 else -1
                alphas = [F(rng.randrange(-9, 10), 10) for _ in range(n)]
                outer.append((weight, sigma, alphas))
            partition = sum(w for w, _, _ in outer) * (2 ** n)
            original_bias = F(0)
            invariant_formula = F(0)
            bayes_error_direct = F(0)
            bayes_error_formula = F(0)
            original_g2 = F(0)
            symmetrized_g2 = F(0)
            ev_s_moments = []
            for w, sigma, alphas in outer:
                positive_mass = F(0)
                negative_mass = F(0)
                ev_signed_mass = F(0)
                g = sigma * prod(alphas)
                for signs in product((-1, 1), repeat=n):
                    s = sigma * prod(signs)
                    mass = w * prod(1 + a * t for a, t in zip(alphas, signs))
                    original_bias += mass * s / partition
                    original_g2 += mass * g * g / partition
                    if s == 1:
                        positive_mass += mass
                    else:
                        negative_mass += mass
                    ev_signed_mass += w * s
                    total_states += 1
                orbit_mass = w * 2 ** n
                assert (positive_mass - negative_mass) / orbit_mass == g
                ev_s_moments.append(ev_signed_mass)
                invariant_formula += orbit_mass * g / partition
                symmetrized_g2 += orbit_mass * g * g / partition
                bayes_error_direct += min(positive_mass, negative_mass) / partition
                bayes_error_formula += orbit_mass * (1 - abs(g)) / (2 * partition)
            assert all(x == 0 for x in ev_s_moments)
            assert original_bias == invariant_formula
            assert original_g2 == symmetrized_g2
            assert bayes_error_direct == bayes_error_formula
            families += 1
    return {"families": families, "states_enumerated": total_states}


def A(x):
    if x < 1e-4:
        return x / 4 - x ** 3 / 96 + x ** 5 / 1536
    return float(ive(2, x) / ive(1, x))


def logF(x):
    if x < 1e-3:
        return x * x / 8 - x ** 4 / 384 + x ** 6 / 9216
    return x + math.log(2 * float(ive(1, x)) / x)


def gram_response(staples, beta, lam):
    U = staples[:2].sum(axis=0)
    B = staples[2:].sum(axis=0)
    H = beta * U + lam * B
    h = float(np.linalg.norm(H))
    L = 2 * beta + 4 * lam
    R = 4 * A(L) - (A(h) / h * float(H @ B) if h else 0.0)
    # Difference-of-vectors formula is stable close to complete alignment.
    D = sum(float((staples[i] - staples[j]) @ (staples[i] - staples[j])) / 2
            for i in range(6) for j in range(i + 1, 6))
    return R, D, float(H @ B)


def gram_checks():
    rng = np.random.default_rng(2026120830)
    fixtures = []
    e0, e1, e2, e3 = np.eye(4)
    aligned = np.tile(e0, (6, 1))
    cancellation = np.array([e0, -e0, e1, -e1, e2, -e2])
    antipodal_groups = np.array([-e0, -e0, e0, e0, e0, e0])
    for beta in (0.0, 1e-12, 1e-3, 1.0, 100.0, 1e6):
        for lam in (0.0, 1e-12, 1e-3, 1.0, 100.0, 1e6):
            fixtures += [(aligned, beta, lam), (cancellation, beta, lam),
                         (antipodal_groups, beta, lam)]
    for beta in (0.01, 1.0, 1e4):
        for factor in (1 - 1e-12, 1.0, 1 + 1e-12):
            fixtures.append((antipodal_groups, beta, beta * factor / 2))
    sharp = []
    for eps in (1.0, 0.5, 0.1, 0.01, 0.001, 0.0001):
        v1 = -eps * e0 / 2 + math.sqrt(1 - eps * eps / 4) * e1
        v2 = -eps * e0 / 2 - math.sqrt(1 - eps * eps / 4) * e1
        vs = np.array([v1, v2, e0, e0, e0, e0])
        beta = eps ** -2
        lam = 0.125
        fixtures.append((vs, beta, lam))
        R, D, _ = gram_response(vs, beta, lam)
        sharp.append({"epsilon": eps, "beta": beta, "lambda": lam,
                      "R": R, "D": D, "R_over_D": R / D})
    maximum_ratio = 0.0
    maximum_violation = 0.0
    count = 0
    for k in range(10000):
        if k < 5000:
            vs = rng.normal(size=(6, 4))
        else:
            center = rng.normal(size=4)
            center /= np.linalg.norm(center)
            vs = center + 10 ** rng.uniform(-7, 1) * rng.normal(size=(6, 4))
        vs /= np.linalg.norm(vs, axis=1)[:, None]
        beta, lam = 10 ** rng.uniform(-10, 6, size=2)
        fixtures.append((vs, float(beta), float(lam)))
    for vs, beta, lam in fixtures:
        R, D, hb = gram_response(vs, beta, lam)
        violation = max(-R, R - 8, R - 0.8 * D)
        maximum_violation = max(maximum_violation, violation)
        assert violation <= 2e-11, (beta, lam, R, D)
        if hb >= 0:
            assert R <= D / 2 + 2e-11
        if D > 1e-12:
            maximum_ratio = max(maximum_ratio, R / D)
        count += 1
    assert sharp[-1]["R_over_D"] > 0.79
    # Explicit falsification of the otherwise tempting global 1/2 constant.
    assert sharp[-1]["R"] > sharp[-1]["D"] / 2
    fd_errors = []
    for _ in range(24):
        vs = rng.normal(size=(6, 4))
        vs /= np.linalg.norm(vs, axis=1)[:, None]
        beta, lam = 10 ** rng.uniform(-1, 1, size=2)
        U, B = vs[:2].sum(axis=0), vs[2:].sum(axis=0)
        step = 1e-5 * max(1, lam)
        def psi(t):
            return logF(2 * beta + 4 * t) - logF(float(np.linalg.norm(beta * U + t * B)))
        numerical = (psi(lam + step) - psi(lam - step)) / (2 * step)
        analytic, _, _ = gram_response(vs, beta, lam)
        fd_errors.append(abs(numerical - analytic))
    assert max(fd_errors) < 1e-7
    return {"cases": count, "maximum_numerical_bound_violation": maximum_violation,
            "maximum_R_over_D": maximum_ratio,
            "finite_difference_cases": len(fd_errors),
            "maximum_finite_difference_error": max(fd_errors), "sharp_family": sharp}


def sharp_reference_checks():
    results = []
    for eta in (0.001, 0.1, 0.5, 0.9, 0.999):
        c = math.atanh(eta)
        d = -math.tanh(c / 2)
        x = (d + eta) / (1 + d * eta)
        bound = 2 * eta / (1 + math.sqrt(1 - eta * eta))
        assert abs((x - d) - bound) < 3e-14
        results.append({"eta": eta, "difference": x - d, "sharp_bound": bound})
    return results


if __name__ == "__main__":
    results = {
        "status": "PASS",
        "scope": "Finite algebra and floating single-star evidence only; no Wilson Gibbs sampling.",
        "reference_and_overlap_exact": exact_reference_checks(),
        "orbit_bayes_exact": exact_orbit_checks(),
        "gram": gram_checks(),
        "reference_sharpness": sharp_reference_checks(),
    }
    print(json.dumps(results, ensure_ascii=False, indent=2))
