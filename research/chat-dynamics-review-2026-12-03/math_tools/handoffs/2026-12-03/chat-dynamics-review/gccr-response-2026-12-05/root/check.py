#!/usr/bin/env python3
"""Finite exact controls for the centered high-field elimination interface."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import factorial
from pathlib import Path
import json

C = Counter()


def ck(name, yes):
    assert yes, name
    C[name] += 1


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return [list(x) for x in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def add(a, b, factor=F(1)):
    return [[x+factor*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def sc(a, q):
    return [[q*x for x in r] for r in a]


def out(v, w=None):
    w = v if w is None else w
    return [[x*y for y in w] for x in v]


def inv(a):
    m = [r[:] + e for r, e in zip(a, eye(len(a)))]
    for k in range(len(a)):
        j = next(j for j in range(k, len(a)) if m[j][k])
        m[k], m[j] = m[j], m[k]
        d = m[k][k]
        m[k] = [x/d for x in m[k]]
        for j in range(len(a)):
            if j != k:
                d = m[j][k]
                m[j] = [x-d*y for x, y in zip(m[j], m[k])]
    return [r[len(a):] for r in m]


def psd(a):
    if a != tr(a):
        return False
    a = [r[:] for r in a]
    for k in range(len(a)):
        d = a[k][k]
        if d < 0:
            return False
        if d == 0:
            if any(a[k][j] for j in range(k+1, len(a))):
                return False
            continue
        for i, j in product(range(k+1, len(a)), repeat=2):
            a[i][j] -= a[i][k]*a[k][j]/d
    return True


def controls():
    I = eye(4)
    X = [[F(i == j and i < 2) for j in range(4)] for i in range(4)]
    zeta, kappa = F(7, 8), F(3, 4)
    for n, lam in product([3, 4, 7, 11], [F(1, 4), F(1, 3), F(1, 2)]):
        t = F(1, n)
        u = [2*t/(1+t*t), (1-t*t)/(1+t*t)]
        up = [-u[1], u[0]]
        v, vp = [F(3, 5), F(4, 5)], [F(-4, 5), F(3, 5)]
        tensor = lambda a, b: [x*y for x in a for y in b]
        psi, e1, e2, e3 = tensor(u, v), tensor(up, v), tensor(u, vp), tensor(up, vp)
        ground = out(psi)
        # A noncommuting centered block; its small cross term is exact.
        P = add(add(add(ground, sc(out(e1), lam)), sc(out(e2), F(1, 10))),
                sc(out(e3), F(1, 5)))
        P = add(P, sc(add(out(e1, e2), out(e2, e1)), F(1, 10000)))
        ck("positive_transfer_and_Markov_ground", psd(P) and psd(add(I, P, -1))
           and all(x > 0 for r in P for x in r) and mul(P, [[x] for x in psi]) == [[x] for x in psi])
        pb = sum(x*x for x in psi[:2])
        xp = psi[:2] + [F(0), F(0)]
        OB = add(X, sc(out(xp), 1/pb), -1)
        E = add(add(I, ground, -1), OB, -1)
        ck("centered_bad_projection", mul(OB, OB) == OB and mul(OB, [[x] for x in psi]) == [[F(0)]]*4)
        ck("retain_bad_mean_and_centering", mul(OB, [[x] for x in xp]) == [[F(0)]]*4
           and mul(E, E) == E and mul(E, OB) == [[F(0)]*4 for _ in range(4)])
        ck("full_multiplication_transfer_bound", psd(add(sc(I, kappa*kappa), mul(mul(X, mul(P, P)), X), -1)))
        ck("vacuum_bad_mass_bound", pb <= kappa*kappa)
        A = mul(mul(OB, P), OB)
        FB = mul(mul(OB, P), E)
        D = add(sc(I, zeta), A, -1)
        ck("paid_omitted_pivot", psd(add(D, sc(I, zeta-kappa), -1)))
        correction = mul(mul(tr(FB), inv(D)), FB)
        ck("Schur_cross_cost", psd(correction) and psd(add(sc(E, kappa*kappa/(zeta-kappa)), correction, -1)))
        Jr = add(E, mul(inv(D), FB))
        target = add(sc(add(I, ground, -1), zeta), add(P, ground, -1), -1)
        S = add(mul(mul(E, target), E), correction, -1)
        ck("harmonic_Schur_identity", mul(mul(tr(Jr), target), Jr) == S)
        ck("noncommuting_retained_omitted", mul(P, OB) != mul(OB, P))
        # Orthogonal omitted sources need not have orthogonal propagated images.
        good = [F(0), F(0), vp[0], vp[1]]
        OG = out(good)
        theta = F(3, 4)
        ck("good_omitted_norm", psd(add(sc(I, theta*theta), mul(mul(OG, mul(P, P)), OG), -1)))
        O = add(OB, OG)
        ck("hybrid_cross_bound", psd(add(sc(I, kappa*kappa+theta*theta), mul(mul(O, mul(P, P)), O), -1)))
    ck("A0_less_than_14", sum(F(4)**j/F(factorial(j)) for j in range(9)) > 48)
    for N in [192, 375, 648]:
        beta, density = F(64), F(1, 2)
        ck("rational_exponent_margin", beta*density/2-14 >= 1)
        q = F(1, 2)**N
        ck("half_target_positive_pivot", F(1, 2)-q > 0)
        ck("retained_correction_budget", q*q/(F(1, 2)-q) <= 4*q*q)
    return {
        "passed": sum(C.values()), "counts": dict(C),
        "scope": "Exact finite positive-matrix controls with a known Perron vector and cap arithmetic. No Wilson label spectrum or sampling."
    }


if __name__ == "__main__":
    result = controls()
    data = json.dumps(result, indent=2) + "\n"
    Path(__file__).with_name("CHECKS.json").write_text(data)
    print(data, end="")
