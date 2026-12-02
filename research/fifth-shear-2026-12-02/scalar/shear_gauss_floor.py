"""Uniform Gauss kernel brackets and a late-vacuum-window cutoff in the isotropic Wilson box."""

from fractions import Fraction as F
from functools import cache
import json
from itertools import product
from math import ceil, comb, factorial

from columns.certificate import GRID, exp_upper, lower, upper
from .isotropic_gauss_count import BETA, complete_bipartite, magnetic_trial, positive_log, radial_moments
from .midpoint_purity_haar import weight_ratio


DEGREE = 256
VOLUME = 64


@cache
def log_bounds(x):
    """Reduce to [1,2] before applying the rational atanh series."""
    assert x >= 1
    p = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 2**p:
        p -= 1
    y = x / 2**p
    assert 1 <= y < 2
    log2_lo, log2_hi = positive_log(F(2))
    lo, hi = positive_log(y)
    return lower(p*log2_lo + lo), upper(p*log2_hi + hi)


def c_series_low(z):
    """Lower bound for c(beta sqrt(z)) from its positive series."""
    x = BETA**2 * z / 4
    term = total = F(1)
    for k in range(1, 41):
        term *= x / (k * (k+1))
        total += term
    return lower(total)


@cache
def log_nodes(degree):
    return tuple(log_bounds(c_series_low(F(36*j, degree)))[0] for j in range(degree+1))


@cache
def bernstein_mean(degree):
    moments = radial_moments(6, degree)
    denom = 36**degree
    weights = []
    for j in range(degree+1):
        raw = sum((-1)**q * comb(degree-j, q) * moments[j+q] * 36**(degree-j-q)
                  for q in range(degree-j+1))
        weights.append(F(comb(degree, j)*raw, denom))
    assert min(weights) >= 0 and sum(weights) == 1
    assert sum(w*j for j, w in enumerate(weights)) == F(degree, 6)
    return sum(w*v for w, v in zip(weights, log_nodes(degree), strict=True))


def polynomial_log_floor(degree=96, mesh=512):
    """A rational lower polynomial verified against the chords of the concave log."""
    def setup(n):
        values = log_nodes(n)
        second = n*(n-1)*max(abs(c-2*b+a) for a, b, c in zip(values, values[1:], values[2:]))
        coeff = [comb(n, j)*int(y*GRID) for j, y in enumerate(values)]
        denominator = GRID * mesh**n
        def at(i):
            return F(sum(v * i**j * (mesh-i)**(n-j) for j, v in enumerate(coeff)), denominator)
        return second, at
    half = degree//2
    m1, fine = setup(degree)
    m2, coarse = setup(half)
    on_mesh = max(2*fine(i)-coarse(i)-v for i, v in enumerate(log_nodes(mesh)))
    curvature = (2*m1+m2)/(8*mesh**2)
    debit = upper(max(F(0), on_mesh) + curvature)
    return lower(2*bernstein_mean(degree)-bernstein_mean(half)-debit), debit


def pair_geometry():
    vertices = set(product(range(4), repeat=3))
    white = {x for x in vertices if sum(x) % 2 == 0}
    def neighbours(x):
        return {tuple((v + (i == j)*step) % 4 for i, v in enumerate(x))
                for j in range(3) for step in (-1, 1)}
    groups = []
    for x in white:
        partner = ((x[0] + 2) % 4, x[1], x[2])
        if x < partner:
            p, q = neighbours(x), neighbours(partner)
            assert len(p & q) == 2 and len(p | q) == 10
            groups.append(p | q)
    assert len(groups) == 16
    assert all(sum(b in g for g in groups) == 5 for b in vertices - white)


def sphere_coeffs(x, degree):
    row = [F(1)]
    for k in range(1, degree+1):
        row.append(row[-1]*x/(k*(k+1)))
    first = row[-1]*x/((degree+1)*(degree+2))
    ratio = x/((degree+2)*(degree+3))
    assert ratio < 1
    return row, first/(1-ratio)


def pair_partition(degree=80):
    """Positive contraction of a pair of stars with two common black neighbours."""
    pair_geometry()
    def scaled_moments(d):
        return [F(m, d**(2*k)) for k, m in enumerate(radial_moments(d, 2*degree))]
    m2, m4, m5 = map(scaled_moments, (2, 4, 5))
    # Independently count the beta^2 and beta^4 coefficients on the 60-edge graph.
    rows = []
    for order in range(3):
        terms = []
        for k in range(order+1):
            j = order-k
            denominator = factorial(k)*factorial(k+1)*factorial(j)*factorial(j+1)
            terms.append(F(25**k*100**j, denominator)*m5[order]*m4[j])
        rows.append(terms)
    def power_coefficient(order):
        return sum(x*y*m2[k+j] for p in range(order+1) for k, x in enumerate(rows[p])
                   for j, y in enumerate(rows[order-p]))
    four_cycles = 2*comb(5, 2)*comb(6, 2) + 25
    assert power_coefficient(1) == F(60, 8)
    assert power_coefficient(2) == F(60, 192) + F(comb(60, 2)+four_cycles, 64)
    a, da = sphere_coeffs(25*BETA**2, degree)
    b, db = sphere_coeffs(100*BETA**2, degree)
    bx = [v*m for v, m in zip(b, m4)]
    # Each rounded coefficient is an upper bound for this finite positive polynomial.
    h = [upper(v*sum(w*m5[k+j] for j, w in enumerate(bx))) for k, v in enumerate(a)]
    eps = upper(da*(sum(b)+db) + sum(a)*db)
    occupied = sum(v*w*m2[k+j] for k, v in enumerate(h) for j, w in enumerate(h))
    return upper(occupied + 2*eps*sum(h) + eps**2), eps


def integer_cutoff(spread):
    upper_ratio = ceil(exp_upper(spread/256)**256)
    k0 = ceil(7 * log_bounds(F(2))[1] * upper_ratio / 2)
    assert 2*k0 >= 7 * log_bounds(F(2))[1] * upper_ratio
    return upper_ratio, k0, (k0-1).bit_length()


def thermal_trace(log_upper):
    c_low = c_series_low(F(1))
    trial = magnetic_trial()[1]
    log_d = upper(log_upper - 192*log_bounds(c_low)[0] - log_bounds(trial)[0])
    d = ceil(exp_upper(log_d/256)**256)
    middle = F("0.17661")
    def tail_margin(cut):
        tail = d * cut**23
        margin = 1 / ((1+middle+tail)**2 * weight_ratio(48)*weight_ratio(24)**2) - F(13, 18)
        return upper(tail), lower(margin)
    cut = F("0.0117")
    tail, margin = tail_margin(cut)
    assert margin > 0
    scale, lo, hi = 10**8, 1170000, 1200000
    assert tail_margin(F(hi, scale))[1] < 0
    while hi > lo+1:
        mid = (lo+hi)//2
        if tail_margin(F(mid, scale))[1] > 0:
            lo = mid
        else:
            hi = mid
    near = F(lo, scale)
    return {"trace_sum_upper_integer": d, "tail_cut": str(cut),
            "twenty_four_step_tail_upper": str(tail), "normalized_Haar_margin_lower": str(margin),
            "largest_positive_grid_1e8_cut": str(near), "grid_cut_decimal": float(near),
            "grid_cut_margin_lower": str(tail_margin(near)[1])}


def floor_certificate():
    z_lo, z_hi = map(F, complete_bipartite()["complete_bipartite_interval"])
    assert 0 < z_lo <= z_hi
    single_upper = upper(F(VOLUME, 12) * log_bounds(z_hi)[1])
    simple_lower = lower(bernstein_mean(DEGREE))
    avg_lower, polynomial_debit = polynomial_log_floor()
    assert avg_lower > simple_lower
    log_lower = F(VOLUME, 2) * avg_lower
    pair, eps = pair_partition()
    log_upper = upper(F(VOLUME, 20) * log_bounds(pair)[1])
    assert log_upper < single_upper
    spread = upper(log_upper - log_lower)
    ratio_upper, k0, power_of_two = integer_cutoff(spread)
    return {"volume": VOLUME, "bernstein_degree": DEGREE,
            "bernstein_mean_lower": str(simple_lower), "lower_polynomial_debit": str(polynomial_debit),
            "single_white_expected_log_lower": str(avg_lower),
            "log_kernel_lower": str(log_lower), "single_star_log_upper": str(single_upper),
            "single_star_sufficient_power_of_two": integer_cutoff(single_upper-log_lower)[2],
            "paired_partition_upper": str(pair), "paired_polynomial_error_upper": str(eps),
            "paired_log_upper": str(log_upper),
            "log_upper_over_lower": str(spread),
            "U_over_L_upper_integer": ratio_upper, "gap_strictly_above_2_over": ratio_upper+1,
            "vacuum_window_zero_from_integer_k": k0,
            "simpler_sufficient_power_of_two": power_of_two, "ordinary_trace": thermal_trace(log_upper)}


if __name__ == "__main__":
    print(json.dumps(floor_certificate(), indent=2))
