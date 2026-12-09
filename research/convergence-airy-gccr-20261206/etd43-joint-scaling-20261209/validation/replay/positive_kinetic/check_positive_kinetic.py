#!/usr/bin/env python3
"""CC3 continuous SU(2) fractional-kernel and actual one-face bridge diagnostics.

Analytic Hartman infinite divisibility, not this floating script, proves
positivity. All character sums retain a displayed analytic majorant for
their omitted tail, evaluated here with mpmath rather than interval arithmetic.
No Hartman-Watson sampling, four-dimensional Gibbs run, or spectral certificate.
"""
import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def coeffs(beta, alpha, tolerance=mp.mpf("1e-90")):
    b, a = mp.mpf(beta), mp.mpf(alpha)
    denom = mp.besseli(1, b)
    cs = []
    for n in range(5000):
        cn = mp.besseli(n + 1, b) / denom
        cs.append(cn ** a)
        first = (n + 2) ** 2 * (mp.besseli(n + 2, b) / denom) ** a
        ratio = (mp.mpf(n + 3) / (n + 2)) ** 2 * (b / (2 * (n + 3))) ** a
        if ratio < 1 and first / (1 - ratio) < tolerance:
            return cs, first / (1 - ratio)
    raise RuntimeError("character tail cap reached")


def character_sum(cs, angle):
    if angle == 0:
        return mp.fsum((n + 1) ** 2 * c for n, c in enumerate(cs))
    if angle == mp.pi:
        return mp.fsum((-1) ** n * (n + 1) ** 2 * c for n, c in enumerate(cs))
    return mp.fsum((n + 1) * c * mp.sin((n + 1) * angle) / mp.sin(angle)
                   for n, c in enumerate(cs))


def radial_kernel(cs, x):
    x = np.asarray(x, dtype=float)
    prev = np.ones_like(x)
    total = float(cs[0]) * prev
    if len(cs) < 2:
        return total
    curr = 2 * x
    total = total + 2 * float(cs[1]) * curr
    for n in range(2, len(cs)):
        nxt = 2 * x * curr - prev
        total = total + (n + 1) * float(cs[n]) * nxt
        prev, curr = curr, nxt
    return total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("KINETIC-RESULTS.json"))
    args = parser.parse_args()
    mp.mp.dps = 110
    grid = []
    half_coeffs = {}
    for beta in [1, 4, 16]:
        for alpha in [mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 2]:
            cs, tail = coeffs(beta, alpha)
            values = [character_sum(cs, mp.pi * j / 32) for j in range(33)]
            assert min(values) > tail
            grid.append({"beta": beta, "alpha": mp.nstr(alpha, 12),
                         "terms": len(cs), "tail_majorant_diagnostic": mp.nstr(tail, 15),
                         "min_33_angle_values": mp.nstr(min(values), 18)})
            if alpha == mp.mpf(1) / 2:
                half_coeffs[beta] = cs

    # Continuous group convolution: Haar scalar x has (2/pi)sqrt(1-x^2)dx,
    # while the relative axis cosine is uniform on [-1,1].
    nr, nt = 160, 96
    r = np.arange(1, nr + 1) * np.pi / (nr + 1)
    x, wr = np.cos(r), 2 * np.sin(r) ** 2 / (nr + 1)
    t, wt = leggauss(nt)
    convolution = []
    for beta, cs in half_coeffs.items():
        qu = radial_kernel(cs, x)
        f0 = float(2 * mp.besseli(1, beta) / beta)
        for angle in [0.0, 0.6, 1.4, float(np.pi)]:
            scalar = np.cos(angle) * x[:, None] + np.sin(angle) * np.sin(r[:, None]) * t[None, :]
            convolved = float(np.sum(wr * qu * (radial_kernel(cs, scalar) @ (wt / 2))))
            exact = np.exp(beta * np.cos(angle)) / f0
            err = abs(convolved - exact)
            assert err < 2e-10
            convolution.append({"beta": beta, "angle": angle,
                                "value": convolved, "wilson_value": float(exact),
                                "absolute_error": float(err)})

    # Original four-link, one-magnetic-plaquette cycle in the complete class
    # basis. For a linkwise K^(1/2), the cycle multiplier is c_n^2.
    # Truncated character kernels and continuous radial Haar quadrature are
    # numerical diagnostics. No finite-group replacement is used.
    order, modes = 128, 70
    angle = np.arange(1, order + 1) * np.pi / (order + 1)
    x = np.cos(angle)
    w = 2 * np.sin(angle) ** 2 / (order + 1)
    sw = np.sqrt(w)
    chi = np.sin(angle[:, None] * np.arange(1, modes + 1)) / np.sin(angle[:, None])
    orth_error = float(np.max(np.abs(chi.T @ (w[:, None] * chi) - np.eye(modes))))
    assert orth_error < 2e-13
    bridges = []
    for beta in [1, 4]:
        cs = np.array([float(mp.besseli(n + 1, beta) / mp.besseli(1, beta)) for n in range(modes)])
        q = (chi * cs[None, :] ** 2) @ chi.T
        assert np.min(q) > 0
        opq = sw[:, None] * q * sw[None, :]
        mag = np.exp(beta * (x - 1) / 2)
        opg = opq @ (mag[:, None] ** 2 * opq)
        opa = mag[:, None] * (opq @ opq) * mag[None, :]
        vals, vec = np.linalg.eigh(opg)
        lam = vals[-1]
        omega_g = np.abs(vec[:, -1]) / sw
        h = q @ (w * omega_g)
        omega_a = mag * h / np.sqrt(lam)
        nu = w[:, None] * q * omega_g[:, None] / h[None, :]
        pg, pa = w * omega_g ** 2, w * omega_a ** 2
        normalization_error = float(max(abs(np.sum(pg) - 1), abs(np.sum(pa) - 1),
                                         np.max(np.abs(np.sum(nu, axis=0) - 1))))
        source_errors = []
        sources = [x, 4 * x ** 2 - 1, x + 1j * x ** 2, np.exp(0.4j * x)]
        for f0 in sources:
            f = f0 - np.sum(pg * f0)
            f = f / np.sqrt(np.sum(pg * abs(f) ** 2))
            endpoint = sw * omega_g * f
            loss = 1 - np.vdot(endpoint, opg @ endpoint).real / lam
            mean = f @ nu
            variance = abs(f) ** 2 @ nu - abs(mean) ** 2
            conditional_loss = float(pa @ variance)
            source_errors.append(abs(loss - conditional_loss))
        top_error = abs(np.linalg.eigvalsh(opa)[-1] - lam)
        assert normalization_error < 2e-13
        assert max(source_errors) < 2e-13
        assert top_error < 2e-13
        bridges.append({"beta": beta, "class_modes": modes, "haar_nodes": order,
                        "q_min_grid": float(np.min(q)), "lambda": float(lam),
                        "normalization_error": normalization_error,
                        "A_G_top_difference": float(top_error),
                        "source_variance_errors": [float(v) for v in source_errors]})

    beta = mp.mpf(4)
    half_c1 = mp.sqrt(mp.besseli(2, beta) / mp.besseli(1, beta))
    rescale = {"beta": 4, "half_root_c1": mp.nstr(half_c1, 20),
               "wilson_at_beta_over_2_c1": mp.nstr(mp.besseli(2, beta / 2) / mp.besseli(1, beta / 2), 20),
               "wilson_at_2beta_c1": mp.nstr(mp.besseli(2, beta * 2) / mp.besseli(1, beta * 2), 20)}
    out = {"status": "ALL CHECKS PASS; NUMERICAL-DIAGNOSTIC",
           "scope": "continuous SU2 fractional link convolution; four-link one-face physical class bridge",
           "analytic_ID_proof": "Hartman1976 Theorem1.0(a), equations1.2/1.3, pp267-268 and proof276-277",
           "fractional_kernel_grids": grid, "continuous_haar_convolutions": convolution,
           "class_orthogonality_error": orth_error, "actual_one_face_bridges": bridges,
           "not_Wilson_beta_rescaling": rescale,
           "not_claimed": ["interval certificate", "Hartman-Watson sampling", "full4D Gibbs",
                           "G-window third moment", "physical mass gap"]}
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    args.out.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
