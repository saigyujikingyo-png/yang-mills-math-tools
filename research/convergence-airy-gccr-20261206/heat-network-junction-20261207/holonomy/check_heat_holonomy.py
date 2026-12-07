#!/usr/bin/env python3
"""HH1--HH3: exact rational arithmetic and certified infinite-series tails.

No lattice Monte Carlo, no fitted coupling, no spin-tail omission.  Floating
decimals in the JSON are display values of certified rational upper bounds.
Run: OPENBLAS_NUM_THREADS=1 python check_heat_holonomy.py
"""
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from math import factorial
from pathlib import Path
import json
import random


def rational_record(q):
    # Huge all-tail certificates are reproducible from this script; do not
    # replace their exact inequalities by decimal comparisons.
    n, d = q.numerator, q.denominator
    return {
        "decimal_display_only": float(q),
        "numerator_bits": n.bit_length(),
        "denominator_bits": d.bit_length(),
        "rational_sha256": sha256((str(n) + "/" + str(d)).encode()).hexdigest(),
    }


def zeta_upper(s, n):
    assert s > 1 and n >= 1
    partial = sum((F(1, k**s) for k in range(1, n + 1)), F(0))
    tail = F(1, (s - 1) * n**(s - 1))
    # Sum_{k>n} k^-s <= integral_n^infty x^-s dx.
    return partial + tail, partial, tail


def exp_minus_upper(x, order):
    assert x >= 0 and order >= 0
    # e^x >= positive Taylor partial; inversion gives a rigorous upper bound.
    partial = sum((x**k / factorial(k) for k in range(order + 1)), F(0))
    return 1 / partial


def heat_trace_upper(time, n=24, taylor_order=5):
    q = exp_minus_upper(time / 2, taylor_order)
    partial = sum((d*d*q**(d*d-1) for d in range(1, n+1)), F(0))
    first_omitted = (n+1)**2 * q**((n+1)**2-1)
    ratio = F((n+2)**2, (n+1)**2) * q**(2*n+3)
    assert 0 < ratio < 1
    # a_(d+1)/a_d decreases for d>=1; the tail starts at d=n+1.
    tail = first_omitted / (1-ratio)
    return partial + tail, tail, q, ratio


def p_add(p, q):
    r = list(p) + [0] * max(0, len(q)-len(p))
    for i, x in enumerate(q):
        r[i] += x
    while len(r)>1 and r[-1]==0:
        r.pop()
    return r


def p_mul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x*y
    return r


def chebyshev_u(n):
    if n==0:
        return [1]
    a, b = [1], [0, 2]
    for _ in range(1, n):
        a, b = b, p_add([0]+[2*x for x in b], [-x for x in a])
    return b


def quaternion_mul(a, b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1,
            a0*b3+a1*b2-a2*b1+a3*b0)


def quaternion_inv(a):
    return (a[0],-a[1],-a[2],-a[3])


def rational_unit_quaternion(rng):
    v = [F(rng.randrange(-4,5), rng.randrange(1,5)) for _ in range(3)]
    norm = sum((x*x for x in v), F(0))
    return tuple([(1-norm)/(1+norm)] + [2*x/(1+norm) for x in v])


def main():
    target = F(1,40000)
    result = {
        "scope": "Exact finite positive surface/loop references and conditional channel criteria. Actual 4D Wilson factorization, physical spectral gap and continuum remain OPEN.",
        "seed": 20261207,
        "arithmetic": "fractions.Fraction; only displayed decimals use float",
        "spin_tail": "Every reported partition bound includes the infinite tail",
    }

    # HH1: the s=2g-2 zeta ratio cancels exactly at zero heat time.
    zero = {str(g): F(1,2**(2*g-2)-1) for g in range(2,13)}
    assert zero["2"] == F(1,3)
    assert zero["8"] > target and zero["9"] < target
    result["HH1"] = {
        "status": "PASS_EXACT",
        "g2_T0": str(zero["2"]),
        "g8_T0": str(zero["8"]),
        "g9_T0": str(zero["9"]),
        "minimum_genus_uniform_T_bound": 9,
        "target": str(target),
        "g1_control": "T=0 sums diverge; the proof records b_1(T)->1, no zeta ratio applied at g=1",
        "g9_handle_variables": 18,
        "g9_unreduced_real_dimension": 54,
        "U1_control": "Every commutator is exactly 1; no genus dependence",
    }

    # HH2: character-square identity, integer polynomial coefficients.
    for d in range(1,17):
        left = p_mul(chebyshev_u(d-1), chebyshev_u(d-1))
        right = reduce(p_add, (chebyshev_u(2*l) for l in range(d)), [0])
        assert left == right
        assert sum(2*l+1 for l in range(d)) == d*d
    q = F(23,1250)
    e4_lower = sum((F(4)**k/factorial(k) for k in range(12)), F(0))
    assert e4_lower > 1/q
    tail_ratio = F(5,3)*q*q
    K = 1 + 3*q/(1-tail_ratio)
    z16, z16partial, z16tail = zeta_upper(16,16)
    hh2 = K**9 * z16 / 2**16
    assert hh2 < target
    result["HH2"] = {
        "status": "PASS_EXACT_ALL_TAIL",
        "cg_polynomial_dimensions_checked": list(range(1,17)),
        "q_e_minus4_upper": str(q),
        "e4_taylor_degree": 11,
        "e4_lower_exceeds_inverse_q": True,
        "K1_upper": rational_record(K),
        "integer_spin_tail_geometric_ratio_upper": str(tail_ratio),
        "zeta16_partial_through": 16,
        "zeta16_tail_upper": str(z16tail),
        "g9_bias_upper": rational_record(hh2),
        "passes_1_over_40000": True,
        "prior": "A_i Haar, B_i H_1 or its center-even symmetrization; independent only in explicitly specified prior",
    }

    # HH3: exact matrix-space dimension count and independent quaternion check.
    rng = random.Random(20261207)
    for _ in range(200):
        a,b = rational_unit_quaternion(rng), rational_unit_quaternion(rng)
        comm = reduce(quaternion_mul, (a,b,quaternion_inv(a),quaternion_inv(b)))
        cross = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])
        assert comm[0] == 1-2*sum((x*x for x in cross),F(0))
    for es,et in [(F(0),F(0)),(F(1),F(0)),(F(1,3),F(2,5)),(F(3,4),F(4,5))]:
        q2 = (1+3*et)/4
        channel = es+(1-es)*q2
        quaternion = 1-F(3,4)*(1-es)*(1-et)
        assert channel == quaternion

    rho = q+(1-q)*K/4
    assert 0 < rho < 1
    ht, ht_tail, qt, ht_ratio = heat_trace_upper(F(1,16))
    assert ht < 100
    hh3 = ht*rho**12
    hh3_coarse = 100*rho**12
    assert hh3 < target and hh3_coarse < target
    result["HH3"] = {
        "status": "PASS_EXACT_ALL_TAIL",
        "quaternion_fixtures_exact": 200,
        "fundamental_channel_identity": "u2=1-3(1-exp(-4s))(1-exp(-4t))/4",
        "weak_two_arm_leading_coefficient": 12,
        "s": "1", "t": "1", "core_T": "1/16", "handles": 12,
        "handle_variables": 24, "unreduced_real_dimension": 72,
        "rho_upper": rational_record(rho),
        "heat_trace_partial_through_dimension": 24,
        "q_e_minus_1_over32_upper": str(qt),
        "heat_trace_tail_ratio_upper": rational_record(ht_ratio),
        "heat_trace_tail_upper": rational_record(ht_tail),
        "heat_trace_upper": rational_record(ht),
        "bias_upper": rational_record(hh3),
        "coarse_bias_upper_using_heat_trace_100": rational_record(hh3_coarse),
        "passes_1_over_40000": True,
    }
    here = Path(__file__).resolve().parent
    result["checker_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    out = here/"HH-CHECKS.json"
    out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
    print(json.dumps(result,indent=2,ensure_ascii=False))


if __name__=="__main__":
    # Rational certificates may intentionally exceed Python's default decimal
    # serialization limit; this only controls hashing their exact values.
    import sys
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    main()
