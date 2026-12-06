#!/usr/bin/env python3
"""Exact finite checks for WS1--WS3; Python standard library only.

No Monte Carlo, no continuum certification, and no floating-point acceptance.
The display decimals are convenience output after rational inequalities pass.
"""

from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, factorial, isqrt
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Exact certificate requires assertions; run Python without -O.")


def haar_moment(n):
    if n % 2:
        return Q(0)
    k = n // 2
    return Q(comb(2 * k, k), (k + 1) * 4**k)


def check_ws1():
    rows = []
    assert haar_moment(2) == Q(1, 4)
    for m in [1, 2, 3, 8, 16, 32, 64]:
        z = sum((Q(comb(m, k)) * haar_moment(k)
                 for k in range(m + 1)), Q(0))
        zx = sum((Q(comb(m, k)) * haar_moment(k + 1)
                  for k in range(m + 1)), Q(0))
        mean = zx / z
        assert mean == Q(m, m + 3)
        sewn = mean**2 / (1 + Q(1, m))
        rows.append({'m': m, 'mean': str(mean),
                     'sewn_ratio': str(sewn)})
    assert Q(rows[3]['sewn_ratio']) == Q(512, 1089) > Q(1, 4)
    return rows


def bessel_interval(n, h, terms=96):
    """Certified I_n(h) interval, n integer >=0, h positive rational.

    t_(k+1)/t_k=h^2/[4(k+1)(n+k+1)] decreases with k.
    Sum terms k=0..terms-1 and bound the residual by a geometric series.
    """
    h = Q(h)
    assert h > 0 and n >= 0
    term = (h / 2)**n / factorial(n)
    total = Q(0)
    for k in range(terms):
        total += term
        term *= h**2 / (4 * (k + 1) * (n + k + 1))
    ratio = h**2 / (4 * (terms + 1) * (n + terms + 1))
    assert ratio < 1
    return total, total + term / (1 - ratio)


def divide_positive(a, b):
    assert 0 < b[0] <= b[1] and 0 <= a[0] <= a[1]
    return a[0] / b[1], a[1] / b[0]


def sqrt_interval(x, digits=45):
    x = Q(x)
    scale = 10**digits
    k = isqrt((x.numerator * scale**2) // x.denominator)
    lo, hi = Q(k, scale), Q(k + 1, scale)
    assert lo**2 <= x < hi**2
    return lo, hi


def check_heatbath_and_coherent_source():
    rows = []
    # Exact coefficients of E_h x and E_h x^3 under unnormalized Haar.
    # The equality for F is (3x-x^3)/2=(5/4)t_1/2-(1/4)t_3/2.
    for k in range(40):
        mx, mx3 = haar_moment(2*k+2), haar_moment(2*k+4)
        coeff_f = (3*mx-mx3) / (2 * factorial(2*k+1))
        coeff_rhs = (Q(5, 4)*mx-Q(1, 4)*(2*mx3-mx)) / factorial(2*k+1)
        assert coeff_f == coeff_rhs
        assert mx-mx3 > 0
    for h in [Q(1, 4), Q(1), Q(3), Q(6), Q(12), Q(24)]:
        i1, i2, i4 = (bessel_interval(n, h) for n in [1, 2, 4])
        r = divide_positive(i2, i1)
        r_high = divide_positive(i4, i1)
        # Explicit R4(h) lower enclosure (larger square-root denominator).
        sqrt = sqrt_interval(9 + 4*h*h)
        r4_lower = 2*h / (3 + sqrt[1])
        assert r[1] < r4_lower < 1
        # F = (5 I2 - I4)/(4 I1).
        f = divide_positive(((5*i2[0]-i4[1])/4,
                             (5*i2[1]-i4[0])/4), i1)
        assert r[1] < f[0] < f[1] < 1
        assert r[1]-r[0] < Q(1, 10**60)
        assert f[1]-f[0] < Q(1, 10**60)
        if h == 3:
            r4_upper = 2*h / (3 + sqrt[0])
            assert r4_upper < Q(5, 8) < Q(2, 3) < f[0]
        rows.append({'h': str(h),
                     'I2_over_I1_display': float((r[0]+r[1])/2),
                     'bounded_odd_F_mean_display': float((f[0]+f[1])/2),
                     'R4_bound_display': float(r4_lower),
                     'certified_interval_width_less_than': '1e-60',
                     'h3_extra_control': 'R4(3)<5/8<2/3<E3[F]' if h == 3 else None,
                     'accepted_by': 'Fraction interval comparisons'})
    return rows


def lattice_conflicts(dims):
    """Positive links kept distinct even when a period is two."""
    vertices = list(product(*(range(n) for n in dims)))
    links = [(x, mu) for x in vertices for mu in range(4)]
    adjacent = {e: set() for e in links}
    incident = {e: 0 for e in links}

    def shift(x, mu):
        y = list(x)
        y[mu] = (y[mu] + 1) % dims[mu]
        return tuple(y)

    plaquettes = []
    for x in vertices:
        for mu, nu in combinations(range(4), 2):
            p = ((x, mu), (shift(x, mu), nu),
                 (shift(x, nu), mu), (x, nu))
            assert len(set(p)) == 4
            plaquettes.append(p)
            for e in p:
                incident[e] += 1
                adjacent[e].update(set(p)-{e})
    assert max(incident.values()) == 6
    assert max(map(len, adjacent.values())) <= 18
    colors = {}
    for e in links:
        forbidden = {colors[f] for f in adjacent[e] if f in colors}
        colors[e] = next(c for c in range(19) if c not in forbidden)
    for p in plaquettes:
        assert len({colors[e] for e in p}) == 4
    largest = max(sum(c == j for c in colors.values()) for j in range(19))
    assert 19*largest >= len(links)
    return {'dimensions': list(dims), 'links': len(links),
            'plaquettes': len(plaquettes),
            'max_incident_plaquettes': max(incident.values()),
            'max_conflict_degree': max(map(len, adjacent.values())),
            'greedy_colors_used': max(colors.values())+1}


def check_normalization():
    eps = Q(1, 10**6)
    n = 10**12
    # Empty even wire plus one nonempty even and one odd packet.
    even = 1 + n*eps
    odd = n*eps
    ratio = odd/even
    odd_probability = odd/(even+odd)
    assert ratio > Q(99999, 100000)
    assert odd_probability > eps
    assert ratio == odd_probability/(1-odd_probability)
    return {'epsilon': str(eps), 'nonempty_coefficients': n,
            'odd_even_ratio': str(ratio),
            'odd_probability': str(odd_probability),
            'scope': 'positive-sum no-go; not a claimed Wilson realization'}


def main():
    result = {
        'status': 'ALL_EXACT_CHECKS_PASS',
        'acceptance_arithmetic': 'integer and fractions.Fraction only',
        'WS1': check_ws1(),
        'WS2_WS3_heatbath': check_heatbath_and_coherent_source(),
        'WS2_link_conflicts': [lattice_conflicts(d)
                             for d in [(2,2,2,2), (2,3,2,3), (3,3,3,3)]],
        'WS3_normalization': check_normalization(),
        'limitations': ['No Monte Carlo physical claim',
                        'No independent approximation of the sewn measure',
                        'No infinite-volume or continuum claim']}
    out = Path(__file__).with_name('wire_screening_checks.json')
    out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
