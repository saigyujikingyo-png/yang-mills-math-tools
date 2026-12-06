#!/usr/bin/env python3
"""Reproducible oscillator/one-loop arithmetic, not a Yang--Mills simulation.

The Ewald truncation bound is proved analytically in the companion note.
mpmath's finite arithmetic is high precision, not outward-rounded intervals.
Run from anywhere; JSON is emitted to stdout without modifying recorded data.
"""
from itertools import product
from fractions import Fraction
import json
import mpmath as mp

mp.mp.dps = 60


def text(x):
    return mp.nstr(x, 50)


def h(r2):
    r = mp.sqrt(r2)
    return mp.exp(-mp.pi * r2) - mp.pi * r * mp.erfc(mp.sqrt(mp.pi) * r)


def ewald(N):
    a_terms, b_terms, c_terms = [], [], []
    half = mp.mpf("0.5")
    for n in product(range(-N, N + 1), repeat=3):
        r2 = sum(k * k for k in n)
        if r2:
            parity = [k % 2 for k in n]
            weight = 0 if parity[0] == parity[1] == parity[2] else 4
            if weight:
                a_terms.append(
                    weight / mp.pi**2 * mp.exp(-mp.pi * r2)
                    * (mp.pi / r2 + 1 / mp.mpf(r2)**2)
                )
            b_terms.append(6 * h(r2))
        shifted_r2 = n[0]**2 + (n[1] + half)**2 + (n[2] + half)**2
        c_terms.append(6 * h(shifted_r2))
    a, b, c = map(mp.fsum, [a_terms, b_terms, c_terms])

    # Cube tail bounds from the companion note; theta sums are bounded by 2.
    t0 = 2 * mp.exp(-mp.pi * (N + 1)**2) / (1 - mp.exp(-mp.pi * (2*N + 3)))
    th = 2 * mp.exp(-mp.pi * (N + half)**2) / (1 - mp.exp(-mp.pi * (2*N + 2)))
    T0 = 12 * t0
    coeff = 4 / mp.pi**2 * (mp.pi / (N + 1)**2 + 1 / mp.mpf(N + 1)**4)
    tail = (coeff + 6) * T0 + 6 * (4 * t0 + 8 * th)
    return {
        "cube_radius_N": N,
        "D_N": text(6 + a + b - c),
        "rho_3_vacuum_term": text(3 * (6 + a + b - c)),
        "a_long_time": text(a),
        "b_unshifted_dual": text(b),
        "c_shifted_dual": text(c),
        "analytic_tail_bound_numerical_evaluation": text(tail),
    }


def main():
    rational_tail = Fraction(432, 20**25) + Fraction(96, 20**20)
    if not rational_tail < Fraction(1, 10**24):
        raise ArithmeticError('N=4 analytic tail rational comparison failed')
    A_user = 24 * mp.pi**2 / 11
    A_canonical = 12 * mp.pi**2 / 11
    result = {
        "date": "2026-12-06",
        "status": "Independent exact formula derivation plus high-precision diagnostic arithmetic; no Monte Carlo performed",
        "finite_arithmetic": "mpmath 60 decimal digits; not an interval certificate",
        "tail_status": "Analytic formula is a rigorous bound; N=4 bound < 1e-24 established in companion note without reliance on floating-point evaluation",
        "twist": [1, 1, 1],
        "color_shifts": [[0, "1/2", "1/2"], ["1/2", 0, "1/2"], ["1/2", "1/2", 0]],
        "polarizations_per_color": 2,
        "quantity": "L times twisted-minus-periodic free transverse oscillator Casimir energy, common infinite-volume subtraction",
        "ewald": [ewald(N) for N in (2, 3, 4)],
        "one_loop": {
            "canonical_b0_SU2": text(11 / (24 * mp.pi**2)),
            "canonical_A": text(A_canonical),
            "provided_formula_A": text(A_user),
            "ratio_to_formal_Lambda_scale": [
                {"g_squared": g2,
                 "provided_exp_24pi2": text(mp.exp(A_user / mp.mpf(g2))),
                 "canonical_exp_12pi2": text(mp.exp(A_canonical / mp.mpf(g2)))}
                for g2 in ("0.5", "1")
            ],
            "formal_g_squared_needed": [
                {"scale_ratio": ratio,
                 "provided_formula": text(A_user / mp.log(ratio)),
                 "canonical_formula": text(A_canonical / mp.log(ratio))}
                for ratio in (4, 8)
            ],
            "warning": "One-loop extrapolation to the formal Lambda scale, not a controlled RG theorem or prediction at these strong endpoint couplings",
        },
        "balanced_binomial_log_ratio_estimator": {
            "variance_asymptotic": "4/N_eff when p=1/2 and F=-log(p/(1-p))",
            "target_F_standard_error": "0.0001",
            "N_eff_one_sigma": 400_000_000,
            "N_eff_approx_95_percent_half_width": 1_536_640_000,
            "scope": "Illustrative benchmark for this estimator, not a universal Monte Carlo lower bound; variance reduction may alter constants or estimator variance",
        },
        "primary_sources": [
            {"author": "Pierre van Baal", "title": "QCD in a Finite Volume", "url": "https://arxiv.org/pdf/hep-ph/0008206", "locators": ["p.9: g^2(L)=12 pi^2/[-11 log(Lambda_MS L)]", "pp.9-10: effective zero-mode Hamiltonian and g^(2/3)/L scale"]},
            {"author": "Alberto Ramos", "title": "The gradient flow running coupling with twisted boundary conditions", "url": "https://arxiv.org/pdf/1409.1445", "locators": ["p.3: non-Gaussian periodic zero modes", "Secs.4-5: finite-volume running coupling and SU(2) step scaling"]},
            {"author": "Hiroshi Suzuki", "title": "Background field method in the gradient flow", "url": "https://arxiv.org/pdf/1507.02360", "locators": ["Eq.(3.25): b0=11 C2(G)/(3(4 pi)^2)"]},
        ],
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
