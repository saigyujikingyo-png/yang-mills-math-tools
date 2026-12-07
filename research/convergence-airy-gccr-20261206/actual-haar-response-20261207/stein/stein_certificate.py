#!/usr/bin/env python3
"""R10: rational private-Stein certificate in an original six-face Wilson star.

All acceptance comparisons use Fraction; floats only choose fixed rational
coefficients and print decimal summaries. No sampling or spin truncation.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(a, b):
    vals = [x*y for x in a for y in b]
    return min(vals), max(vals)


def scale(c, a):
    return mul((F(c), F(c)), a)


def sub(a, b):
    return add(a, (-b[1], -b[0]))


def div(a, b):
    assert b[0] > 0
    return mul(a, (1/b[1], 1/b[0]))


def square(a):
    lo = 0 if a[0] <= 0 <= a[1] else min(a[0]**2, a[1]**2)
    return lo, max(a[0]**2, a[1]**2)


def haar_moment(n):
    return F(0) if n % 2 else F(comb(n, n//2), (n//2+1)*2**n)


def exp_upper(x, degree=24):
    assert x >= 0 and x < degree+2
    terms = [x**n/F(factorial(n)) for n in range(degree+1)]
    tail = x**(degree+1)/F(factorial(degree+1))/(1-x/F(degree+2))
    return sum(terms, F(0)) + tail


def exp_integrals(k, degree=72, max_moment=4):
    """Positive series for int u0^p exp(k u0) dHaar, k>=0."""
    assert k >= 0 and k < degree+2
    fac = F(1)
    sums = [F(0)]*(max_moment+1)
    for n in range(degree+1):
        if n:
            fac *= k/F(n)
        for p in range(max_moment+1):
            sums[p] += fac*haar_moment(n+p)
    tail = fac*k/F(degree+1)/(1-k/F(degree+2))
    return [(v, v+tail) for v in sums]


def moments(k):
    ints = exp_integrals(k)
    return [div(x, ints[0]) for x in ints]


def sqrt_upper(q, denominator=10**12):
    assert q >= 0
    a = isqrt(q.numerator*denominator**2//q.denominator)
    while F(a*a, denominator**2) < q:
        a += 1
    ans = F(a, denominator)
    assert ans**2 >= q
    return ans


def choose_rational(interval, digits=10):
    # Candidate only: every resulting quadratic is rigorously re-evaluated.
    return F(round(float((interval[0]+interval[1])/2)*10**digits), 10**digits)


def point_certificate(beta, s):
    k = beta*(4+s)
    m = moments(k)
    ab = moments(beta)[1]
    one = (F(1), F(1))
    q2 = sub(one, m[2])
    # h = L_U u0. E[u0 h] = -E(1-u0²), and E h = 0.
    c = scale(-1, q2)
    g0 = add(scale(9, m[2]), scale(-6*k, sub(m[1], m[3])))
    g0 = add(g0, scale(k*k, add(sub(one, scale(2, m[2])), m[4])))
    g = add(g0, scale(beta, mul(ab, q2)))
    assert g[0] > 0
    a = choose_rational(scale(beta, div(c, g)))
    center = choose_rational(scale(beta, m[1]))
    # E[(beta*u0-center-a*h)^2], with original h, no surrogate derivative.
    residual = add(scale(beta*beta, m[2]), (center*center, center*center))
    residual = add(residual, scale(-2*beta*center, m[1]))
    residual = add(residual, scale(-2*a*beta, c))
    residual = add(residual, scale(a*a, g))
    assert residual[0] >= 0
    raw_var = scale(beta*beta, sub(m[2], square(m[1])))
    assert residual[1] < raw_var[0]
    return {"q": residual, "a": a, "center": center, "raw_var": raw_var}


def path_certificate(beta, cells=64):
    # Equal cells in s in [-1,1], half-width h=1/cells.
    h = F(1, cells)
    factor = exp_upper(beta*h)
    length = F(0)
    for i in range(cells):
        s = -1 + F(2*i+1, cells)
        p = point_certificate(beta, s)
        # dmu_s/dmu_s0 <= exp(2 beta |s-s0|);
        # h_s-h_s0 = beta(s-s0)(1-u0²), absolute factor <=1.
        length += h*factor*(sqrt_upper(p["q"][1])+abs(p["a"])*beta*h)
    # Exact endpoint masses F(beta)*F((4+s)beta), common F(beta) cancels.
    fminus = exp_integrals(3*beta)[0]
    fplus = exp_integrals(5*beta)[0]
    b = div(sub(fplus, fminus), add(fplus, fminus))
    # cos(length) >= 1-length²/2, then actual unequal-prior affinity.
    normalized_h_lower = 1-length*length/2
    # sqrt(1-b²) >= 1-b² is a conservative purely rational prior payment.
    prior_lower = 1-b[1]*b[1]
    actual_a_lower = prior_lower*normalized_h_lower
    assert 0 < normalized_h_lower < 1
    assert length < F(1, 4)  # Stronger than pi/2, without evaluating pi.
    assert b[0] > F(1, 100)
    assert actual_a_lower > 0
    points = {}
    for s in (F(-1), F(0), F(1)):
        p = point_certificate(beta, s)
        points[str(s)] = {
            "raw_variance_interval": [float(x) for x in p["raw_var"]],
            "stein_residual_interval": [float(x) for x in p["q"]],
            "rational_control": str(p["a"]),
            "rational_center": str(p["center"]),
        }
    return {"beta": str(beta), "cells": cells,
            "half_fisher_length_upper": float(length),
            "half_fisher_length_upper_rational": str(length),
            "normalized_affinity_lower": float(normalized_h_lower),
            "scalar_imbalance_interval": [float(x) for x in b],
            "mixture_affinity_conservative_lower": float(actual_a_lower),
            "point_certificates": points,
            "exact_assertions": {"length_lt_one_quarter": True,
                                 "imbalance_gt_one_hundredth": True}}


def hostile_controls():
    # Regression on independent y1 misses observed score y2 completely.
    pts = [(F(x), F(y)) for x in (-1, 1) for y in (-1, 1)]
    cov = sum(x*y for x,y in pts)/4
    score_variance = sum(y*y for x,y in pts)/4
    assert cov == 0 and score_variance == 1
    # Unconditional centering is insufficient: S=Y, h=Y would give zero residual.
    assert sum(F(y) for y in (-1,1))/2 == 0
    # Internal source changes Stein identity if its gradient is omitted.
    # For source exp(lambda*u0), old L_k u0 has mean -lambda E(1-u0²).
    k, lam = F(1), F(1,2)
    m = moments(k+lam)
    old_mean = add(scale(-3, m[1]), scale(k, sub((F(1),F(1)),m[2])))
    expected = scale(-lam, sub((F(1),F(1)),m[2]))
    assert old_mean[1] < 0 and expected[1] < 0
    assert max(old_mean[0],expected[0]) <= min(old_mean[1],expected[1])
    return {"finite_regression_is_lower_bound": True,
            "unconditional_centering_is_not_enough": True,
            "unpaid_internal_source_breaks_identity": True}


def main():
    ans = {"status": "EXACT-FINITE-CERTIFICATE",
           "scope": "open six-plaquette Wilson star; U private, V retained; source h(V)=1; no global twist/physical gap",
           "method": "Fraction positive Haar series + geometric tail + private Stein residual + full-path density ratio",
           "polynomial_degree": 72,
           "results": [path_certificate(b) for b in (F(1,2),F(1),F(3,2),F(2))],
           "hostile_controls": hostile_controls()}
    print(json.dumps(ans, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
