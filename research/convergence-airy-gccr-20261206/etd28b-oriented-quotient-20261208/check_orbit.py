#!/usr/bin/env python3
"""Exact finite checks for the ETD27 orbit audit; no Wilson sampling.

All arithmetic in acceptance assertions is rational. The hyperbolic bound is
tested after squaring its equivalent positive rational inequality.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
import json

rng = Random(270028)
counts = {"factorized_cases": 0, "factorized_states": 0,
          "nonfactorized_cases": 0, "nonfactorized_states": 0,
          "sharp_single_band_cases": 0, "private_source_cases": 0,
          "rare_prior_cases": 0, "assertions": 0}

def check(value):
    counts["assertions"] += 1
    assert value

def sign(x):
    return 1 if x >= 0 else -1

def rational(lo=-8, hi=8, den=10):
    return Q(rng.randint(lo, hi), den)

for r in range(1, 9):
    ts = list(product((-1, 1), repeat=r))
    for case in range(16):
        orbit_data = []
        original = []
        for q in range(3):
            sigma = (-1) ** q
            base = Q(rng.randint(1, 9), 7)
            even = [Q(rng.randint(1, 9), 5) for _ in range(r)]
            ds = [rational() for _ in range(r)]
            rhos = [rational(-3, 3, 20) for _ in range(r)]
            cs = [(d + rho) / (1 + d * rho)
                  for d, rho in zip(ds, rhos)]
            e = base * prod(even)
            f = sigma * prod(cs)
            p = abs(f)
            masses = {1: Q(0), -1: Q(0)}
            for t in ts:
                s = sigma * prod(t)
                mass = e * prod(1 + ti * ci for ti, ci in zip(t, cs))
                masses[s] += mass
                original.append((q, s, mass))
                counts["factorized_states"] += 1
            total = masses[1] + masses[-1]
            check(total == (2 ** r) * e)
            check((masses[1] - masses[-1]) / total == f)
            check(min(masses.values()) / total == (1 - p) / 2)
            check(4 * masses[1] * masses[-1] / total ** 2 == 1 - f ** 2)

            # Sharp Hilbert-to-L1 tensor bound, with no square-root rounding.
            delta = abs(prod(cs) - prod(ds))
            odds_product = prod((1 + abs(rho)) / (1 - abs(rho))
                                for rho in rhos)
            check(delta < 2)
            check(((2 + delta) / (2 - delta)) ** 2 <= odds_product)

            # Original-law posterior under an unequal bare-prior tilt.
            for prior_t in (Q(-99, 100), Q(0), Q(999, 1000)):
                plus = (1 + prior_t) * masses[1]
                minus = (1 - prior_t) * masses[-1]
                check((plus - minus) / (plus + minus)
                      == (f + prior_t) / (1 + prior_t * f))
                counts["rare_prior_cases"] += 1
            orbit_data.append((e, f, p, cs, ds, rhos))

        z = sum(mass for _, _, mass in original)
        b = sum(s * mass for _, s, mass in original) / z
        ze = sum(e for e, *_ in orbit_data)
        check(z == (2 ** r) * ze)
        check(b == sum(e * f for e, f, *_ in orbit_data) / ze)
        eps = sum(e * (1 - p) / 2 for e, _, p, *_ in orbit_data) / ze
        signed_decoder_mean = sum(e * sign(f) for e, f, *_ in orbit_data) / ze
        check(abs(b - signed_decoder_mean) <= 2 * eps)
        best_error = sum(mass for q, s, mass in original
                         if s != sign(orbit_data[q][1])) / z
        check(best_error == eps)

        # Detector-versus-occupation bound for a threshold q0 on |xi_i|.
        for q0 in (Q(1, 4), Q(1, 2), Q(3, 4)):
            for k in range(1, r + 1):
                occupation = sum(e for e, _, _, cs, *_ in orbit_data
                                 if sum(abs(ci) <= q0 for ci in cs) >= k) / ze
                check(occupation * (1 - q0 ** k) <= 2 * eps)
        counts["factorized_cases"] += 1

# Check the full-kernel character projection without any private factorization.
for r in range(1, 7):
    ts = list(product((-1, 1), repeat=r))
    for case in range(12):
        all_mass = Q(0)
        all_signed = Q(0)
        projected_numerator = Q(0)
        projected_denominator = Q(0)
        for q in range(3):
            sigma = (-1) ** q
            weights = {t: Q(rng.randint(1, 100), 13) for t in ts}
            total = sum(weights.values())
            signed = sum(sigma * prod(t) * weights[t] for t in ts)
            for t0 in ts:
                k0 = sum(weights[tuple(a * b for a, b in zip(t0, g))]
                         for g in ts) / (2 ** r)
                kt = sum(prod(g) * weights[tuple(a * b for a, b in zip(t0, g))]
                         for g in ts) / (2 ** r)
                f = sigma * prod(t0) * kt / k0
                check(f == signed / total)
                counts["nonfactorized_states"] += 1
            all_mass += total
            all_signed += signed
            projected_denominator += k0
            projected_numerator += k0 * f
        check(all_signed / all_mass
              == projected_numerator / projected_denominator)
        counts["nonfactorized_cases"] += 1

# Exact saturators of the single-band constant, rho=2t/(1+t^2), d=-t.
for n in range(1, 20):
    t = Q(n, 20)
    rho = 2 * t / (1 + t * t)
    d = -t
    xi = (d + rho) / (1 + d * rho)
    check(xi == t)
    delta = xi - d
    check(((2 + delta) / (2 - delta)) ** 2 == (1 + rho) / (1 - rho))
    counts["sharp_single_band_cases"] += 1

# An invariant source coupling private bands destroys bare product kernels.
for a1, a2, c in product((Q(1, 3), Q(2, 3)),
                         (Q(2, 5), Q(3, 5)),
                         (Q(-1, 2), Q(1, 2))):
    total, signed = Q(0), Q(0)
    for t1, t2 in product((-1, 1), repeat=2):
        integrated = sum((1 + a1 * t1 * u1) * (1 + a2 * t2 * u2)
                         * (1 + c * u1 * u2)
                         for u1, u2 in product((-1, 1), repeat=2)) / 4
        check(integrated == 1 + c * a1 * a2 * t1 * t2)
        total += integrated
        signed += t1 * t2 * integrated
    check(signed / total == c * a1 * a2)
    check(signed != 0)
    counts["private_source_cases"] += 1

# Detectability and signed cancellation coexist: q is an unbiased invariant bit.
r, c = 8, Q(999, 1000)
p = c ** r
eps = (1 - p) / 2
b = (p + (-p)) / 2
check(b == 0)
check(p > Q(99, 100))
check(eps < Q(1, 200))

output = {
    "status": "ALL EXACT RATIONAL CHECKS PASS",
    "scope": "Finite orbit algebra, posterior identities, source guard, sharp reference bound; no Wilson Gibbs sampling or continuum inference.",
    "counts": counts,
    "signed_counterexample": {
        "r": r, "xi_abs": str(c), "bias": str(b),
        "unsigned_product": str(p), "Bayes_error": str(eps),
        "decimal_unsigned_product": float(p), "decimal_Bayes_error": float(eps)
    }
}
print(json.dumps(output, indent=2))
