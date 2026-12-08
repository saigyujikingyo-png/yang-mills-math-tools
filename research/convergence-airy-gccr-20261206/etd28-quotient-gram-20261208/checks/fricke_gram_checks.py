#!/usr/bin/env python3
"""Exact rational regression for ETD28 Fricke/Gram diagnostic; no Monte Carlo."""
from fractions import Fraction as F
from itertools import combinations
import json
import random


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), F(0))


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def mul(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p-x*q-y*r-z*s,
            w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q,
            w*s+x*r-y*q+z*p)


def comm(a, b):
    return mul(mul(mul(a, b), conj(a)), conj(b))


def unit(rng):
    t = [F(rng.randint(-4, 4), rng.randint(1, 5)) for _ in range(3)]
    r2 = dot(t, t)
    den = 1+r2
    return tuple([(1-r2)/den] + [2*x/den for x in t])


def det_gram(v):
    a, b, c = v
    x, y, z = dot(a, b), dot(a, c), dot(b, c)
    assert all(dot(q, q) == 1 for q in v)
    return 1+2*x*y*z-x*x-y*y-z*z


def diagnostic(v):
    return sum((det_gram(q) for q in combinations(v, 3)), F(0))


def sumv(v):
    return tuple(sum((q[k] for q in v), F(0)) for k in range(4))


def mismatch(v):
    return sum((1-dot(a, b) for a, b in combinations(v, 2)), F(0))


def run():
    rng = random.Random(20261208)
    n = 160
    min_det, max_det = F(1), F(0)
    for _ in range(n):
        v = [unit(rng) for _ in range(3)]
        a = mul(conj(v[0]), v[1])
        b = mul(conj(v[0]), v[2])
        d = det_gram(v)
        assert 0 <= d <= 1
        assert 1-comm(a, b)[0] == 2*d
        gL, gR = unit(rng), unit(rng)
        transformed = [mul(mul(gL, q), conj(gR)) for q in v]
        assert det_gram(transformed) == d
        for signs in [(1, -1, 1), (-1, -1, 1), (-1, 1, -1)]:
            signed = [tuple(sign*x for x in q) for sign, q in zip(signs, v)]
            assert det_gram(signed) == d
        min_det, max_det = min(min_det, d), max(max_det, d)

    one = (F(1), F(0), F(0), F(0))
    c, s = F(3, 5), F(4, 5)
    a, b = (c, s, F(0), F(0)), (c, F(0), s, F(0))
    abelian = [one, one, a, conj(a), a, conj(a)]
    nonabelian = [one, one, a, conj(a), b, conj(b)]
    assert sumv(abelian[:2]) == sumv(nonabelian[:2])
    assert sumv(abelian[2:]) == sumv(nonabelian[2:])
    assert mismatch(abelian) == mismatch(nonabelian) == F(208, 25)
    assert det_gram([one, a, b]) == F(256, 625)
    assert comm(a, b)[0] == F(113, 625)
    assert diagnostic(abelian) == 0 < diagnostic(nonabelian)
    for v in [abelian, nonabelian]:
        assert mismatch(v) == 18-dot(sumv(v), sumv(v))/2
    for _ in range(40):
        left, right = unit(rng), unit(rng)
        v = [mul(mul(left, q), conj(right)) for q in abelian]
        assert diagnostic(v) == 0
    result = {
        "status": "PASS",
        "scope": "exact finite rational algebra; not an interacting Wilson sample",
        "rational_triples": n,
        "two_sided_gauge_checks": n,
        "independent_center_sign_checks": 3*n,
        "commuting_orbit_checks": 40,
        "paired_star_mismatch": str(mismatch(abelian)),
        "paired_abelian_diagnostic": str(diagnostic(abelian)),
        "paired_nonabelian_diagnostic": str(diagnostic(nonabelian)),
        "nonabelian_triple_determinant": str(det_gram([one, a, b])),
        "nonabelian_commutator_half_trace": str(comm(a, b)[0]),
        "sample_min_determinant": str(min_det),
        "sample_max_determinant": str(max_det)
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    run()
