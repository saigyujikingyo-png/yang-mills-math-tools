#!/usr/bin/env python3
"""Continuous SU(2) square: dressed trial and exact-rational full-tail certificate.

Floating discovery/comparisons are distinct from Fraction acceptance.
No sampled finite group, no numerical eigenvalue used in interval acceptance.
"""
from fractions import Fraction as F
from math import factorial, exp, sqrt, ceil
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.linalg import eigh
from scipy.special import ive


def actual_matrix(beta, cutoff):
    n = np.arange(cutoff + 1)
    scaled = ive(np.arange(2 * cutoff + 3), beta)
    c = scaled[n + 1] / scaled[1]
    b = scaled[np.abs(n[:, None] - n)] - scaled[n[:, None] + n + 2]
    return (c[:, None] ** 2) * b * (c[None, :] ** 2)


def floating_controls():
    rows = []
    for beta in (4, 16, 64, 256):
        cutoff = max(32, ceil(12 * sqrt(beta) + 10))
        g = actual_matrix(beta, cutoff)
        lam, vec = eigh(g)
        top = lam[-1]
        n = np.arange(cutoff + 1)
        v = (n + 1) * np.exp(-sqrt(2) * n * (n + 2) / beta)
        v /= np.linalg.norm(v)
        mu = float(v @ g @ v)
        proj = np.eye(len(v)) - np.outer(v, v)
        deflated = eigh(proj @ g @ proj, eigvals_only=True)[-1]
        diag_mu = float(np.dot(v * v, np.diag(g)))
        kappa = float(ive(0, beta))
        bandwidth = []
        for width in (1, 4, max(1, ceil(sqrt(beta)))):
            block_mu = 0.0
            for i in range(0, len(v), width):
                w = v[i:i + width]
                block_mu += float(w @ g[i:i + width, i:i + width] @ w)
            assert block_mu <= width * kappa + 1e-13
            bandwidth.append({'block_width': width, 'rayleigh_fraction': block_mu / top})
        assert diag_mu <= kappa + 1e-14
        assert np.max(np.abs(g - g.T)) < 1e-15
        assert abs(mu / top) <= 1 + 2e-13
        # Exact telescoping Bessel fusion vs difference kernel, floating diagnostic.
        fusion_error = 0.0
        for i in range(12):
            for j in range(12):
                c_i = ive(i + 1, beta) / ive(1, beta)
                c_j = ive(j + 1, beta) / ive(1, beta)
                fusion = sum(2 * (ell + 1) * ive(ell + 1, beta) / beta
                             for ell in range(abs(i - j), i + j + 1, 2))
                fusion_error = max(fusion_error, abs(g[i, j] - c_i ** 2 * c_j ** 2 * fusion))
        assert fusion_error < 1e-13
        rows.append({'beta': beta, 'cutoff': cutoff, 'lambda0_diagnostic': float(top),
                     'complete_second_ratio_diagnostic': float(lam[-2] / top),
                     'neutral_rayleigh_fraction': float(g[0, 0] / top),
                     'heat_trial_rayleigh_fraction': mu / top,
                     'trial_vacuum_overlap_squared_diagnostic': float(np.dot(v, vec[:, -1]) ** 2),
                     'full_deflated_ratio_diagnostic': float(deflated / mu),
                     'dephased_same_charge_rayleigh_fraction': diag_mu / top,
                     'coherence_l1_over_sqrt_beta': float((v.sum() ** 2 - 1) / sqrt(beta)),
                     'fusion_error': fusion_error, 'coherence_blocks': bandwidth})
    return rows


EPS = F(1, 2 ** 230)
BITS = 192
SCALE = 2 ** BITS


def exp_interval(beta):
    term = total = F(1)
    k = 0
    while True:
        nxt = term * F(beta, k + 1)
        ratio = F(beta, k + 2)
        if ratio < 1:
            tail = nxt / (1 - ratio)
            if tail < EPS:
                return total, total + tail, k + 1
        term = nxt
        total += term
        k += 1


def bessel_interval(beta, order):
    term = F(beta, 2) ** order / factorial(order)
    total = term
    k = 0
    while True:
        nxt = term * F(beta * beta, 4 * (k + 1) * (order + k + 1))
        ratio = F(beta * beta, 4 * (k + 2) * (order + k + 2))
        if ratio < 1:
            tail = nxt / (1 - ratio)
            if tail < EPS:
                return total, total + tail, k + 1
        term = nxt
        total += term
        k += 1


def floor_grid(x):
    return (x.numerator * SCALE) // x.denominator


def ceil_grid(x):
    return -((-x.numerator * SCALE) // x.denominator)


def ceil_div(a, b):
    return -((-a) // b)


def fraction_record(x):
    return {'numerator': str(x.numerator), 'denominator': str(x.denominator)}


def rational_certificate(beta, cutoff, target=F(1, 20)):
    e_lo, e_hi, e_terms = exp_interval(beta)
    intervals = [bessel_interval(beta, n) for n in range(2 * cutoff + 3)]
    i_lo, i_hi, _ = intervals[1]
    sb = [(floor_grid(lo / e_hi), ceil_grid(hi / e_lo)) for lo, hi, _ in intervals]
    c = [(floor_grid(intervals[n + 1][0] / i_hi),
          min(SCALE, ceil_grid(intervals[n + 1][1] / i_lo))) for n in range(cutoff + 1)]
    gl, gu = [], []
    denom = SCALE ** 4
    for i in range(cutoff + 1):
        low, high = [], []
        for j in range(cutoff + 1):
            blo = max(0, sb[abs(i - j)][0] - sb[i + j + 2][1])
            bhi = sb[abs(i - j)][1] - sb[i + j + 2][0]
            low.append(c[i][0] ** 2 * c[j][0] ** 2 * blo // denom)
            high.append(ceil_div(c[i][1] ** 2 * c[j][1] ** 2 * bhi, denom))
        gl.append(low); gu.append(high)
    # Discovery uses elementary floating values only to choose an integer vector.
    # The exact integer coefficients are output; every acceptance below is rational.
    q = [round(2 ** 44 * (n + 1) * exp(-sqrt(2) * n * (n + 2) / beta))
         for n in range(cutoff + 1)]
    norm2 = sum(x * x for x in q)
    mu_lo = F(sum(q[i] * q[j] * gl[i][j]
                  for i in range(len(q)) for j in range(len(q))), SCALE * norm2)
    mu_hi = F(sum(q[i] * q[j] * gu[i][j]
                  for i in range(len(q)) for j in range(len(q))), SCALE * norm2)
    hs_core_hi = F(sum(x * x for row in gu for x in row), SCALE ** 2)
    first_tail_hi = intervals[cutoff + 2][1] / i_lo
    ratio = F(beta, 2 * (cutoff + 3))
    assert ratio < 1
    # c_(n+1)/c_n <= beta/[2(n+2)] by the positive Bessel recurrence.
    # Tr G² - Tr(PGP)² <= 2 sum_(n>cutoff) c_n^4, since 0<=G<=D²<=I.
    tail_hi = 2 * first_tail_hi ** 4 / (1 - ratio ** 4)
    hs_hi = hs_core_hi + tail_hi
    gap_margin = (1 + target ** 2) * mu_lo ** 2 - hs_hi
    assert mu_lo > 0
    assert gap_margin > 0, (beta, float(hs_hi / mu_lo ** 2 - 1))
    # min-max for G - mu |v><v| gives lambda1 <= sqrt(Tr G²-mu²).
    # Thus full infinite-character lambda1/lambda0 < target exactly.
    return {'beta': beta, 'cutoff': cutoff, 'arithmetic': 'Fraction plus outward integer grid',
            'grid_bits': BITS, 'bessel_enclosures': len(intervals),
            'bessel_total_series_terms': sum(x[2] for x in intervals),
            'exp_series_terms': e_terms, 'core_entries': len(q) ** 2,
            'trial_integer_coefficients': q,
            'mu_lower': fraction_record(mu_lo), 'mu_upper': fraction_record(mu_hi),
            'hs_squared_upper': fraction_record(hs_hi),
            'strict_margin': fraction_record(gap_margin),
            'certified_complete_second_ratio_less_than': fraction_record(target),
            'display_only': {'mu_lower': float(mu_lo),
                             'omitted_hs_squared_upper': float(tail_hi),
                             'hs_ratio_upper': sqrt(max(0.0, float(hs_hi / mu_lo ** 2 - 1)))},
            'PASS': True}


def main():
    floating = floating_controls()
    certs = [rational_certificate(16, 40), rational_certificate(64, 80)]
    result = {'status': 'PASS', 'floating_controls': floating, 'exact_rational_certificates': certs,
              'certificate_scope': 'Full continuous SU2 four-link one-magnetic-face physical class space; all character tails. No target4D winding sectors.',
              'mass_gap_4d': 'OPEN', 'new_events_from_checks': 0,
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    Path('checks.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'status': 'PASS', 'floating': floating,
                      'rational': [{k: c[k] for k in ('beta','cutoff','bessel_enclosures','core_entries','display_only','PASS')} for c in certs]}, indent=2))


if __name__ == '__main__':
    main()
