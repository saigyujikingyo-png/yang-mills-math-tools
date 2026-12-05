#!/usr/bin/env python3
"""Exact finite-model checks for the STAR -> net-time -> net-step interface.

Standard library only; every numerical operation is rational.  These are
finite-model/algebraic controls, not Wilson sampling or a field-theory proof.
Default: rebuild and compare results.json byte for byte.  Only --record writes.

Torus convention: the tangent generator V has zero Haar divergence.  The
nonzero score used below is S = -div(a), where a = (Vg) V; it is NOT -div(V).
"""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import factorial
from pathlib import Path


CHECKS = 0


def require(condition, message):
    """A check that remains active under python -O."""
    global CHECKS
    CHECKS += 1
    if not condition:
        raise ArithmeticError(message)


def transpose(a):
    return [list(col) for col in zip(*a)]


def mm(a, b):
    return [[sum((x * y for x, y in zip(row, col)), F(0))
             for col in zip(*b)] for row in a]


def diag(xs):
    return [[x if i == j else F(0) for j in range(len(xs))]
            for i, x in enumerate(xs)]


def plus(a, b):
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def times(c, a):
    return [[c * x for x in row] for row in a]


def minus(a, b):
    return plus(a, times(F(-1), b))


def congruence(m, xs):
    return mm(mm(transpose(m), diag(xs)), m)


def psd2(a, label):
    require(len(a) == 2 and all(len(row) == 2 for row in a), label + ': shape')
    require(a[0][1] == a[1][0], label + ': symmetry')
    det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
    require(a[0][0] >= 0 and a[1][1] >= 0 and det >= 0, label + ': PSD')
    return {'diagonal': [a[0][0], a[1][1]], 'determinant': det}


def ar_score_cov(lam, lag):
    """Compute from Cov(Z_i,Z_j)=lambda**abs(i-j), not the target formula."""
    d = 1 - lam * lam
    coefficients = {-1: -lam / d, 0: (1 + lam * lam) / d, 1: -lam / d}
    return sum((ci * cj * lam ** abs(i - (lag + j))
                for i, ci in coefficients.items()
                for j, cj in coefficients.items()), F(0))


def ar_score_source_cov(lam, lag):
    d = 1 - lam * lam
    coefficients = {-1: -lam / d, 0: (1 + lam * lam) / d, 1: -lam / d}
    return sum((ci * lam ** abs(i - lag)
                for i, ci in coefficients.items()), F(0))


def ar_checks():
    lambdas = [F(0), F(1, 3), F(3, 4)]
    blocks = [1, 2, 4, 8]
    scalar_rows = []
    for lam in lambdas:
        g0 = ar_score_cov(lam, 0)
        g1 = ar_score_cov(lam, 1)
        k = F(1)
        require(g0 == (1 + lam * lam) / (1 - lam * lam), 'AR G0')
        require(g1 == -lam / (1 - lam * lam), 'AR G1')
        for lag in range(2, 9):
            require(ar_score_cov(lam, lag) == 0, 'AR separated score covariance')
        for lag in range(-8, 9):
            require(ar_score_source_cov(lam, lag) == F(lag == 0),
                    'AR central residual identity')
        bpi = g0 - 2 * g1
        inverse_cost = 1 / (1 - lam)
        j = (bpi - k) / 2
        require(bpi == 2 / (1 - lam) - 1, 'alternating temporal price')
        require(j == lam / (1 - lam), 'AR inverse excess cost')
        require(inverse_cost == k + j, 'one-step equality')
        scalar_rows.append({'lambda': lam, 'G0': g0, 'G1': g1, 'K': k,
                            'B_pi': bpi, 'C_1': inverse_cost, 'J': j})

    m = [[F(1), F(1, 2)], [F(-1, 3), F(2)]]
    determinant = m[0][0] * m[1][1] - m[0][1] * m[1][0]
    require(determinant != 0, 'column mixing must be invertible')
    mixed_rows = []
    for pair in combinations(lambdas, 2):
        k = congruence(m, [F(1), F(1)])
        g0 = congruence(m, [(1 + x * x) / (1 - x * x) for x in pair])
        g1 = congruence(m, [-x / (1 - x * x) for x in pair])
        bpi = minus(minus(g0, g1), transpose(g1))
        c1 = congruence(m, [1 / (1 - x) for x in pair])
        j = times(F(1, 2), minus(bpi, k))
        require(k[0][1] != 0, 'nonorthogonal columns retain K cross term')
        require(g1[0][1] != 0, 'temporal cross term retained')
        require(bpi == minus(times(F(2), c1), k), 'matrix alternating identity')
        require(j == minus(c1, k), 'matrix inverse excess identity')
        psd2(j, 'mixed J')
        for b in blocks:
            cb = congruence(m, [1 / (1 - x ** b) for x in pair])
            upper = plus(k, times(F(1, b), j))
            difference = minus(upper, cb)
            certificate = psd2(difference, 'C_b <= K + J/b')
            mixed_rows.append({'lambda_pair': list(pair), 'b': b, 'K': k,
                               'G0': g0, 'G1': g1, 'J': j, 'C_b': cb,
                               'upper': upper, 'upper_minus_C_b': difference,
                               'PSD_certificate': certificate})
    return {'source': 'Var(Z)=1 stationary Gaussian AR covariance; Y=Z_0',
            'scalar_rows': scalar_rows, 'mixing_matrix': m,
            'mixing_determinant': determinant, 'mixed_rows': mixed_rows}


def perfect_response_checks():
    lower_rows = []
    for lam in [F(0), F(1, 3), F(3, 4)]:
        for b in [1, 2, 4, 8]:
            for slack in [F(0), F(1, 4), F(1)]:
                alpha = lam / (b * (1 - lam)) + slack
                gamma = 1 / (1 + alpha)
                actual_loss = 1 - lam ** b
                trial = gamma
                require(2 * trial - (1 + alpha) * trial * trial == gamma,
                        'perfect-response variational optimum')
                require(gamma <= actual_loss, 'perfect response gamma lower bound')
                lower_rows.append({'lambda': lam, 'b': b, 'cost_slack': slack,
                                   'alpha': alpha, 'gamma': gamma,
                                   'actual_coarse_loss': actual_loss})

    counter_rows = []
    for b in [2, 4, 8, 16, 32]:
        lam = 1 - F(1, b * b)
        k = F(1, b * b)
        e = F(1, b)
        x = F(b)
        j = k * lam / (1 - lam)
        spatial_response = 2 * e * x - k * x * x
        alpha = x * x * j / b
        gamma = 1 / (1 + alpha)
        actual_loss = 1 - lam ** b
        cb = k / actual_loss
        scaled_g0 = k * (1 + lam * lam) / (1 - lam * lam)
        require(spatial_response == 1, 'counterexample perfect spatial response')
        require(j == lam, 'counterexample bounded local inverse cost')
        require(scaled_g0 <= 1, 'counterexample bounded local score variance')
        require(cb <= k + j / b, 'counterexample valid coarse inverse estimate')
        require(alpha == lam * b, 'same-source coefficient cost grows')
        require(gamma <= actual_loss <= F(1, b), 'coarse loss tends to zero')
        counter_rows.append({'b': b, 'lambda': lam, 'K': k, 'E': e, 'X': x,
                             'spatial_response_eta': spatial_response,
                             'local_G0': scaled_g0, 'local_J': j,
                             'same_source_XJX': x * x * j, 'alpha': alpha,
                             'gamma': gamma, 'actual_coarse_loss': actual_loss,
                             'loss_upper': F(1, b)})
    return {'perfect_response_rows': lower_rows, 'counterexample_rows': counter_rows,
            'counterexample_scope': 'A family of AR models indexed by b, not a claim '
                                    'about a fixed Wilson model. Local score cost and '
                                    'perfect spatial response do not control the '
                                    'same-source normalized coefficient cost.'}


def four_state_checks():
    states = [(x, y) for x in [-1, 1] for y in [-1, 1]]
    old = [[F(1), F(x), F(y)] for x, y in states]
    target = [F(x * y) for x, y in states]
    gram = [[sum((row[i] * row[j] for row in old), F(0)) / 4
             for j in range(3)] for i in range(3)]
    response = [sum((row[i] * v for row, v in zip(old, target)), F(0)) / 4
                for i in range(3)]
    require(gram == diag([F(1)] * 3), 'additive old Gram')
    require(response == [F(0)] * 3, 'XY orthogonal to additive old domain')
    mean = sum(target, F(0)) / 4
    variance = sum(((v - mean) ** 2 for v in target), F(0)) / 4
    prediction = [F(x * y) for x, y in states]
    conditional_residual = sum(((v - p) ** 2
                                for v, p in zip(target, prediction)), F(0)) / 4
    require(variance == 1, 'XY variance')
    require(conditional_residual == 0, 'joint old information predicts XY exactly')
    return {'states': [list(s) for s in states], 'old_domain': ['1', 'X', 'Y'],
            'target': 'X*Y', 'old_Gram': gram, 'old_response': response,
            'target_variance': variance, 'joint_prediction': prediction,
            'conditional_variance_given_X_Y': conditional_residual,
            'lesson': 'Orthogonality to an additive span does not imply '
                      'orthogonality to the full joint sigma algebra.'}


ZERO_EXP = (0, 0, 0, 0, 0, 0)


def clean(poly):
    return {key: value for key, value in poly.items() if value}


def poly_product(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            exponent = tuple(x + y for x, y in zip(ea, eb))
            out[exponent] = out.get(exponent, F(0)) + ca * cb
    return clean(out)


def poly_scale(c, a):
    return clean({key: c * value for key, value in a.items()})


def derivative(poly, axis):
    out = {}
    si, ci = 2 * axis, 2 * axis + 1
    for exponent, coefficient in poly.items():
        if exponent[si]:
            new = list(exponent)
            new[si] -= 1
            new[ci] += 1
            key = tuple(new)
            out[key] = out.get(key, F(0)) + coefficient * exponent[si]
        if exponent[ci]:
            new = list(exponent)
            new[si] += 1
            new[ci] -= 1
            key = tuple(new)
            out[key] = out.get(key, F(0)) - coefficient * exponent[ci]
    return clean(out)


def trig_moment(sin_power, cos_power):
    if sin_power % 2 or cos_power % 2:
        return F(0)
    p, q = sin_power // 2, cos_power // 2
    return F(factorial(2 * p) * factorial(2 * q),
             4 ** (p + q) * factorial(p) * factorial(q) * factorial(p + q))


def average_axes(poly, axes):
    out = {}
    for exponent, coefficient in poly.items():
        new = list(exponent)
        value = coefficient
        for axis in axes:
            si, ci = 2 * axis, 2 * axis + 1
            value *= trig_moment(exponent[si], exponent[ci])
            new[si] = new[ci] = 0
        key = tuple(new)
        out[key] = out.get(key, F(0)) + value
    return clean(out)


def expectation(poly):
    return average_axes(poly, [0, 1, 2]).get(ZERO_EXP, F(0))


def torus_checks():
    f1 = {(0, 1, 0, 0, 0, 0): F(1)}
    f2 = {(0, 0, 0, 1, 0, 0): F(1)}
    v3 = {(1, 0, 1, 0, 0, 0): F(1)}
    g = {(0, 0, 0, 0, 0, 1): F(1)}
    require(poly_product(v3, derivative(f1, 2)) == {}, 'V tangent to F1')
    require(poly_product(v3, derivative(f2, 2)) == {}, 'V tangent to F2')
    require(derivative(v3, 2) == {}, 'bare V has zero Haar divergence')
    vg = poly_product(v3, derivative(g, 2))
    a3 = poly_product(vg, v3)
    score = poly_scale(F(-1), derivative(a3, 2))
    expected_score = {(2, 0, 2, 0, 0, 1): F(1)}
    require(score == expected_score, 'S = -div((Vg)V)')
    require(average_axes(score, [2]) == {}, 'score orthogonal to full old joint sigma')
    require(average_axes(g, [2]) == {}, 'g conditional mean zero')
    require(average_axes(poly_product(g, g), [2]) == {ZERO_EXP: F(1, 2)},
            'g conditional variance equals 1/2 pointwise')
    esg = expectation(poly_product(score, g))
    es2 = expectation(poly_product(score, score))
    derivative_response = expectation(poly_product(a3, derivative(g, 2)))
    require(esg == derivative_response, 'Haar integration by parts')
    require(esg == F(1, 8), 'torus E[Sg]')
    require(es2 == F(9, 128), 'torus E[S^2]')
    projection_lower = esg * esg / es2
    conditional_variance = expectation(poly_product(g, g))
    require(projection_lower == F(2, 9), 'torus projection lower bound')
    require(conditional_variance == F(1, 2), 'torus conditional variance')
    require(projection_lower <= conditional_variance, 'projection is a lower bound')
    return {'measure': 'Independent normalized Haar measure on three circles',
            'old_information': ['cos(theta_1)', 'cos(theta_2)'],
            'V': 'sin(theta_1) sin(theta_2) d/dtheta_3', 'div_V': F(0),
            'g': 'cos(theta_3)',
            'a': '(Vg)V = -sin(theta_1)^2 sin(theta_2)^2 sin(theta_3) d/dtheta_3',
            'S': '-div(a) = sin(theta_1)^2 sin(theta_2)^2 cos(theta_3)',
            'E_Sg': esg, 'E_S_squared': es2,
            'projection_lower': projection_lower,
            'conditional_variance': conditional_variance,
            'fraction_of_conditional_variance_certified': projection_lower / conditional_variance,
            'qualification': 'The tangent generator V itself has zero score; the '
                             'nonzero score comes from a=(Vg)V.'}


def jsonable(value):
    if isinstance(value, F):
        return str(value)
    if isinstance(value, dict):
        return {key: jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(item) for item in value]
    return value


def build_results():
    groups = {'gaussian_AR_price_and_coarse_step': ar_checks(),
              'perfect_response_and_dynamic_cost': perfect_response_checks(),
              'additive_versus_joint_information': four_state_checks(),
              'torus_tangent_score': torus_checks()}
    return jsonable({'schema': 'star-net-time-net-step-finite-controls-v1',
                     'scope': 'Finite-model and algebraic controls only. No Wilson '
                              'sampling, continuum-limit estimate, or field-theory proof.',
                     'arithmetic': 'fractions.Fraction, standard library only',
                     'checks_passed': CHECKS, 'groups': groups})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', action='store_true',
                        help='write the deterministic reference; default only compares')
    args = parser.parse_args()
    result = build_results()
    encoded = (json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2) + '\n').encode('utf-8')
    reference = Path(__file__).with_name('results.json')
    if args.record:
        reference.write_bytes(encoded)
        mode = 'recorded'
    else:
        if not reference.exists():
            raise FileNotFoundError('Missing results.json; use --record only to create/update the reference.')
        if reference.read_bytes() != encoded:
            raise ArithmeticError('Rebuilt results differ from results.json; reference was not changed.')
        mode = 'compared byte-for-byte'
    print('PASS: %s; %d explicit exact checks; finite models/algebra only.'
          % (mode, result['checks_passed']))


if __name__ == '__main__':
    main()
