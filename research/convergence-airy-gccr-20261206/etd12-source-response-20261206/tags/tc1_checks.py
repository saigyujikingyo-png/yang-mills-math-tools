#!/usr/bin/env python3
"""TC1 exact finite algebra plus explicitly labelled floating diagnostics."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial
import json
import random
import mpmath as mp


def partitions(xs):
    if not xs:
        yield []
        return
    x, *rest = xs
    for p in partitions(rest):
        yield [[x]] + p
        for i in range(len(p)):
            yield p[:i] + [[x] + p[i]] + p[i + 1:]


def odd_double_factorial(n):
    z = 1
    for k in range(1, n + 1, 2):
        z *= k
    return z


def sphere_moment(powers, dim=4):
    if any(x % 2 for x in powers):
        return F(0)
    k = sum(powers) // 2
    num = 1
    for x in powers:
        num *= odd_double_factorial(x - 1)
    den = 1
    for i in range(k):
        den *= dim + 2 * i
    return F(num, den)


def coordinate_cumulant(coords, signs=None, dim=4):
    if signs is None:
        signs = [1] * len(coords)
    out = F(0)
    for p in partitions(list(range(len(coords)))):
        term = F((-1) ** (len(p) - 1) * factorial(len(p) - 1))
        for block in p:
            powers = [0] * dim
            for i in block:
                powers[coords[i]] += 1
                term *= signs[i]
            term *= sphere_moment(powers, dim)
        out += term
    return out


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def shift(x, d, n=1):
    y = list(x)
    y[d] = (y[d] + n) % 4
    return tuple(y)


def actual_star():
    one = tuple(map(F, (1, 0, 0, 0)))
    ii = tuple(map(F, (0, 1, 0, 0)))
    jj = tuple(map(F, (0, 0, 1, 0)))
    neg = lambda q: tuple(-x for x in q)
    staples = [one, neg(one), ii, neg(ii), jj, neg(jj)]
    zero = (0, 0, 0, 0)
    links = {}
    for nu in range(1, 4):
        links[(shift(zero, nu), 0)] = staples[2*(nu-1)]
        links[(shift(zero, nu, -1), 0)] = staples[2*(nu-1)+1]

    def link(x, mu):
        return links.get((x, mu), one)

    def face(x, mu, nu):
        return mul(mul(mul(link(x, mu), link(shift(x, mu), nu)),
                       inv(link(shift(x, nu), mu))), inv(link(x, nu)))

    probes = [one, ii, jj, tuple(map(F, (0, 0, 0, 1))),
              (F(3, 5), F(4, 5), F(0), F(0)),
              (F(1, 2), F(1, 2), F(1, 2), F(1, 2))]
    checks = 0
    for u in probes:
        assert dot(u, u) == 1
        links[(zero, 0)] = u
        traces = []
        for nu in range(1, 4):
            traces += [face(zero, 0, nu)[0], face(shift(zero, nu, -1), 0, nu)[0]]
        assert traces == [dot(u, v) for v in staples]
        assert sum(traces) == 0
        checks += len(traces)
    assert mul(mul(mul(ii, jj), inv(ii)), inv(jj)) == neg(one)
    return checks


def log_z(h):
    r = mp.sqrt(sum(x*x for x in h))
    return mp.log(2*mp.besseli(1, r)/r) if r else mp.mpf(0)


def delta4(h, ds):
    out = mp.mpf(0)
    for mask in range(16):
        v = [h[k] + sum(ds[i][k] for i in range(4) if mask >> i & 1)
             for k in range(4)]
        out += (-1)**(4-mask.bit_count())*log_z(v)
    return out


def main():
    pp = list(partitions([0, 1, 2, 3]))
    assert len(pp) == 15
    coefficient = sum(factorial(len(p)-1) for p in pp)
    assert coefficient == 26
    k4 = coordinate_cumulant([0]*4)
    k6 = coordinate_cumulant([0]*6)
    kmix = coordinate_cumulant([0, 0, 1, 1], [1, -1, 1, -1])
    ku1 = coordinate_cumulant([0]*4, dim=2)
    assert (k4, k6, kmix, ku1) == (F(-1,16), F(5,64), F(-1,48), F(-3,8))
    exact_faces = actual_star()
    mp.mp.dps = 80
    convergence = []
    for exponent in [1, 2, 3, 4]:
        e = mp.mpf(10)**(-exponent)
        ds = [[e,0,0,0],[-e,0,0,0],[0,e,0,0],[0,-e,0,0]]
        r = delta4([0]*4, ds)/e**4
        assert abs(r+mp.mpf(1)/48) < 2*e**2
        convergence.append({"epsilon":str(e),"delta4_over_epsilon4":mp.nstr(r,22)})
    rng = random.Random(20261206)
    ratios = []
    for beta in [0, 1, 4, 16, 64]:
        for _ in range(8):
            h = [mp.mpf(beta)*rng.randint(-8, 8)/8 for _ in range(4)]
            ds = [[mp.mpf(rng.randint(-9, 9))/37 for _ in range(4)] for _ in range(4)]
            bound = 26*mp.fprod(mp.sqrt(sum(x*x for x in d)) for d in ds)
            value = abs(delta4(h, ds))
            assert value <= bound + mp.mpf("1e-65")
            if bound:
                ratios.append(value/bound)
    print(json.dumps({
        "exact_finite_algebra":{
            "partition_count":len(pp),"coefficient_sum":coefficient,
            "kappa4_SU2":str(k4),"kappa6_SU2":str(k6),
            "noncommuting_star_mixed_kappa4":str(kmix),"kappa4_U1":str(ku1),
            "actual_Wilson_face_contractions":exact_faces,
            "noncommuting_staple_commutator":"-1"},
        "numerical_diagnostics":{
            "mpmath_dps":mp.mp.dps,"seed":20261206,
            "small_mark_limit":convergence,"bound_cases":len(ratios),
            "largest_bound_fraction":mp.nstr(max(ratios),20)},
        "scope":"finite algebra and high-precision diagnostics; no interval certification, MC, physical RG, class balance, or Lean replay"},ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
