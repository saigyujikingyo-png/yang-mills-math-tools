#!/usr/bin/env python3
"""Independent continuous-Haar and rank diagnostics for BC3.

Quadrature and asymptotics are floating diagnostics, not interval acceptance.
BC1's separate Fraction program is the only exact spectral acceptance here.
"""
from pathlib import Path
import hashlib
import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import eval_chebyu, erf


def haar_nodes(nt=20, nz=18, np_=40):
    th = np.arange(1, nt + 1) * math.pi / (nt + 1)
    wt = 2 * np.sin(th) ** 2 / (nt + 1)
    z, wz = leggauss(nz)
    az = np.arange(np_) * 2 * math.pi / np_
    directions = np.stack(np.broadcast_arrays(
        np.sqrt(1 - z[:, None] ** 2) * np.cos(az),
        np.sqrt(1 - z[:, None] ** 2) * np.sin(az),
        z[:, None] * np.ones(np_)), axis=-1).reshape(-1, 3)
    sphere_w = np.broadcast_to(wz[:, None] / (2 * np_), (nz, np_)).reshape(-1)
    quats = np.concatenate([
        np.cos(th)[:, None, None] * np.ones((nt, len(directions), 1)),
        np.sin(th)[:, None, None] * directions[None, :, :]], axis=2).reshape(-1, 4)
    weights = (wt[:, None] * sphere_w).reshape(-1)
    assert abs(weights.sum() - 1) < 1e-14
    return quats, weights


def reduced_kernel_quadrature():
    rng = np.random.default_rng(39271209)
    nodes, weights = haar_nodes()
    max_error = 0.0
    cases = 0
    for cutoff in (1, 3, 6):
        a = rng.normal(size=cutoff + 1) + 1j * rng.normal(size=cutoff + 1)
        a /= np.linalg.norm(a)
        for _ in range(8):
            u, up = rng.normal(size=(2, 4))
            u /= np.linalg.norm(u)
            up /= np.linalg.norm(up)
            f = sum(a[n] * eval_chebyu(n, np.clip(nodes @ u, -1, 1))
                    for n in range(cutoff + 1))
            fp = sum(a[n] * eval_chebyu(n, np.clip(nodes @ up, -1, 1))
                     for n in range(cutoff + 1))
            integral = np.dot(weights, f * np.conjugate(fp))
            schur = sum(abs(a[n]) ** 2 / (n + 1)
                        * eval_chebyu(n, np.clip(u @ up, -1, 1))
                        for n in range(cutoff + 1))
            error = abs(integral - schur)
            assert error < 2e-13, (cutoff, error)
            max_error = max(max_error, float(error))
            cases += 1
    return {'continuous_haar_cases': cases, 'haar_nodes_per_case': len(nodes),
            'max_absolute_error': max_error,
            'status': 'FLOATING-DIAGNOSTIC'}


def heat_rank_diagnostics():
    s = math.sqrt(2)
    eps = 0.05
    cdf = lambda z: erf(math.sqrt(2 * s) * z) - (
        2 / math.sqrt(math.pi) * math.sqrt(2 * s) * z * math.exp(-2 * s * z * z))
    z = brentq(lambda z_: cdf(z_) - 1 + eps, 0, 8)
    rank_limit = z ** 3 / 3
    z_limit = math.sqrt(math.pi) / (4 * (2 * s) ** 1.5)
    entropy_constant = math.log(z_limit) + 1.5
    rows = []
    for beta in (16, 64, 256, 1024, 4096):
        n = np.arange(math.ceil(12 * math.sqrt(beta)) + 1)
        d = n + 1
        casimir = n * (n + 2)
        per_value = np.exp(-2 * s * casimir / beta)
        zsum = float(np.sum(d * d * per_value))
        weights = d * d * per_value / zsum
        cumulative = np.cumsum(weights)
        j = int(np.searchsorted(cumulative, 1 - eps))
        before = float(cumulative[j - 1]) if j else 0.0
        before_rank = j * (j + 1) * (2 * j + 1) // 6
        need = math.ceil((1 - eps - before) / (per_value[j] / zsum))
        rank = before_rank + need
        assert 1 <= need <= (j + 1) ** 2
        assert before + need * per_value[j] / zsum >= 1 - eps - 1e-14
        assert before + (need - 1) * per_value[j] / zsum < 1 - eps + 1e-14
        entropy = math.log(zsum) + 2 * s / beta * float(np.dot(weights, casimir))
        # U1 exact analogous Fourier trial, one multiplicity per integer charge.
        nu = np.arange(-len(n) + 1, len(n))
        pw = np.exp(-2 * s * nu * nu / beta)
        pw /= pw.sum()
        ordered = np.sort(pw)[::-1]
        rank_u1 = int(np.searchsorted(np.cumsum(ordered), 1 - eps)) + 1
        entropy_u1 = float(-np.dot(pw[pw > 0], np.log(pw[pw > 0])))
        rows.append({'beta': beta, 'fidelity': 1 - eps, 'optimal_integer_rank': rank,
                     'rank_over_beta_1_5': rank / beta ** 1.5,
                     'normalization_over_beta_1_5': zsum / beta ** 1.5,
                     'entropy_minus_1_5_log_beta': entropy - 1.5 * math.log(beta),
                     'u1_rank': rank_u1, 'u1_rank_over_sqrt_beta': rank_u1 / math.sqrt(beta),
                     'u1_entropy_minus_half_log_beta': entropy_u1 - 0.5 * math.log(beta),
                     'coefficient_cutoff': int(n[-1])})
    assert abs(rows[-1]['rank_over_beta_1_5'] / rank_limit - 1) < 0.005
    assert abs(rows[-1]['entropy_minus_1_5_log_beta'] - entropy_constant) < 1e-8
    return {'status': 'FLOATING-DIAGNOSTIC', 'rows': rows,
            'analytic_rank_constant': rank_limit,
            'analytic_normalization_constant': z_limit,
            'analytic_entropy_constant': entropy_constant,
            'scope': 'explicit heat trial; entropy not transferred to actual vacuum'}


def main():
    result = {'status': 'PASS', 'continuous_haar': reduced_kernel_quadrature(),
              'heat_rank': heat_rank_diagnostics(), 'new_events_from_checks': 0,
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    Path('schmidt_checks.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
