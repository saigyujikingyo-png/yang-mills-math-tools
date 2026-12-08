#!/usr/bin/env python3
"""Exact finite algebra controls for the ETD28 signed-source adapter.

This is a finite positive orbit model, not a Wilson Gibbs simulation.
All assertions below use fractions.Fraction; no floating tolerance is used.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json


def model(r, alpha, prior_plus):
    rows = []
    for y, z in product((-1, 1), repeat=2):
        prior = prior_plus if y == 1 else 1 - prior_plus
        for xs in product((-1, 1), repeat=r):
            nu = prior / (2 ** (r + 1))
            weight = prod(1 + a * x for a, x in zip(alpha, xs))
            s = y * prod(xs)
            xi = tuple(a * x for a, x in zip(alpha, xs))
            F = s * prod(xi)
            rows.append(dict(y=y, z=z, xs=xs, nu=nu, mu=nu*weight, s=s, F=F))
    return rows


def avg(rows, key, f):
    return sum(row[key] * f(row) for row in rows)


def main():
    suites = 0
    source_cases = 0
    matrix_cases = 0
    for r in range(1, 7):
        for base in (Q(1, 4), Q(2, 3), Q(99, 100)):
            alpha = [base] * r
            for prior in (Q(1, 2), Q(1, 3), Q(4, 5)):
                rows = model(r, alpha, prior)
                assert avg(rows, 'nu', lambda q: 1) == 1
                assert avg(rows, 'mu', lambda q: 1) == 1
                b = avg(rows, 'mu', lambda q: q['s'])
                assert b == avg(rows, 'nu', lambda q: q['F'])
                assert b == (2 * prior - 1) * prod(alpha)
                for y in (-1, 1):
                    cond_mass = avg(rows, 'mu', lambda q: q['y'] == y)
                    cond_mean = avg(rows, 'mu', lambda q: q['s'] * (q['y'] == y)) / cond_mass
                    assert cond_mean == y * prod(alpha)
                F2 = avg(rows, 'nu', lambda q: q['F']**2)
                F3 = avg(rows, 'nu', lambda q: q['F']**3)
                for gamma in (Q(0), Q(1, 3), Q(1)):
                    f = lambda q: q['z'] * (1 + gamma*q['F'])
                    # f is centered both in the original and the even law.
                    assert avg(rows, 'mu', f) == 0
                    assert avg(rows, 'nu', f) == 0
                    denom = avg(rows, 'mu', lambda q: f(q)**2)
                    num = avg(rows, 'mu', lambda q: q['s']*f(q)**2)
                    quotient_num = avg(rows, 'nu', lambda q: q['F']*f(q)**2)
                    assert denom == avg(rows, 'nu', lambda q: f(q)**2)
                    assert num == quotient_num
                    assert num / denom == (b + 2*gamma*F2 + gamma**2*F3)/(1 + 2*gamma*b + gamma**2*F2)
                    source_cases += 1
                # Source basis f0=z, f1=z*y: G=I if y balanced; H is off diagonal.
                if prior == Q(1, 2):
                    f0 = lambda q: q['z']
                    f1 = lambda q: q['z']*q['y']
                    fs = (f0, f1)
                    G = [[avg(rows, 'nu', lambda q, i=i, j=j: fs[i](q)*fs[j](q)) for j in range(2)] for i in range(2)]
                    H = [[avg(rows, 'nu', lambda q, i=i, j=j: q['F']*fs[i](q)*fs[j](q)) for j in range(2)] for i in range(2)]
                    c = prod(alpha)
                    assert G == [[1, 0], [0, 1]]
                    assert H == [[0, c], [c, 0]]
                    for v in ((1, 1), (1, -1)):
                        qval = sum(v[i]*H[i][j]*v[j] for i in range(2) for j in range(2))/sum(t*t for t in v)
                        assert abs(qval) == c
                    matrix_cases += 1
                suites += 1
    # A fixed diagnostic with near-perfect class detector and zero marginal bias.
    rows = model(8, [Q(999, 1000)]*8, Q(1, 2))
    c = Q(999, 1000)**8
    biased = 2*c*c/(1+c*c)
    assert avg(rows, 'mu', lambda q: q['s']) == 0
    assert avg(rows, 'nu', lambda q: abs(q['F'])) == c
    assert biased > Q(99, 100)
    result = {
        'status':'PASS',
        'arithmetic':'exact fractions',
        'positive_orbit_models':suites,
        'centered_source_cases':source_cases,
        'source_matrix_cases':matrix_cases,
        'near_perfect_control': {
            'bands':8,
            'alpha':'999/1000',
            'unweighted_bias':'0',
            'mean_abs_F':str(c),
            'source_weighted_bias':str(biased),
            'source_weighted_bias_gt_099':True,
        },
        'scope':'finite abstract positive orbit model only; not SU(2) integration or Gibbs sampling',
    }
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
