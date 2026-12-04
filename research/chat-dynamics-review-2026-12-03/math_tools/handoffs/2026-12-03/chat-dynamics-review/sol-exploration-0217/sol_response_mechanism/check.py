"""Exact finite controls for the Wilson endpoint identity. No Wilson simulation."""

import argparse
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path


checks = 0


def require(condition, description):
    global checks
    checks += 1
    if not condition:
        raise AssertionError(description)


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def power(matrix, exponent):
    size = len(matrix)
    result = [[F(i == j) for j in range(size)] for i in range(size)]
    for _ in range(exponent):
        result = multiply(result, matrix)
    return result


def endpoint_test(transition, old, target, score, b, old_flow):
    size = len(transition)
    idx = range(size)
    pair = list(product(idx, repeat=2))
    triple = list(product(idx, repeat=3))
    projected = [[sum(transition[x][z] * score(z, x, y) for z in idx)
                  for y in idx] for x in idx]
    intermediate = [[sum(transition[x][z] * score(y, x, z) for z in idx)
                     for y in idx] for x in idx]
    central = [sum(transition[x][y] * projected[x][y] for y in idx)
               for x in idx]
    c = sum(transition[x][a] * transition[x][z] * score(a, x, z)**2
            for a, x, z in triple) / size
    g = sum(y * y for y in central) / size
    h = sum(y * w for y, w in zip(central, target)) / size
    for y in idx:
        for old_label in sorted(set(old)):
            require(sum(transition[x][y] * projected[x][y]
                        for x in idx if old[x] == old_label) == 0,
                    'start score centered on old start and full next slice')
            require(sum(transition[x][y] * intermediate[x][y]
                        for x in idx if old[x] == old_label) == 0,
                    'end score centered on old end and full prior slice')
    half_cost = sum(transition[x][y] *
                    (projected[x][y]**2 + intermediate[x][y]**2)
                    for x, y in pair) / (2 * size)
    require(half_cost <= (c + g) / 2, 'two orthogonal single-arm projections')

    pb = power(transition, b)
    p_before = power(transition, b - 1)
    left = multiply([[transition[x][y] * projected[x][y] for y in idx]
                     for x in idx], p_before)
    reverse = multiply([[transition[x][y] * intermediate[x][y] for y in idx]
                        for x in idx], p_before)
    projected_difference = [[(left[x][y] - reverse[y][x]) / pb[x][y]
                             for y in idx] for x in idx]
    cost = sum(pb[x][y] * projected_difference[x][y]**2
               for x, y in pair) / (2 * size)
    dirichlet = sum(pb[x][y] * (target[x] - target[y])**2
                    for x, y in pair) / (2 * size)
    pairing = sum(pb[x][y] * projected_difference[x][y] * (target[x] - target[y])
                  for x, y in pair) / (2 * size)
    flow = [[old_flow(old[x], old[y]) for y in idx] for x in idx]
    flow_cost = sum(pb[x][y] * flow[x][y]**2 for x, y in pair) / size
    flow_pairing = sum(pb[x][y] * flow[x][y] * (target[x] - target[y])
                       for x, y in pair) / size
    old_gain = flow_pairing**2 / (2 * flow_cost) if flow_cost else F(0)
    require(pairing == h, 'normalization of the anti-endpoint pairing')
    require(sum(pb[x][y] * projected_difference[x][y] * flow[x][y]
                for x, y in pair) == 0, 'edge score orthogonal to old-pair flow')
    edge_gain = h**2 / cost if cost else F(0)
    require(old_gain + edge_gain <= dirichlet, 'joint witness bound')
    if b >= 2:
        # The propagation between the inner slices has length b-2.
        inner = power(transition, b - 2)
        arms_cross = sum(transition[x][v] * projected[x][v] * inner[v][u] *
                         transition[u][y] * intermediate[y][u]
                         for x, v, u, y in product(idx, repeat=4)) / size
        require(arms_cross == 0, 'inward arms orthogonal for b>=2')
        require(cost <= half_cost, 'coarse-endpoint conditional projection')
    return {
        'C': c, 'G': g, 'H': h, 'physical_loss': dirichlet,
        'inward_arm_cost': half_cost, 'edge_cost': cost, 'edge_gain': edge_gain,
        'old_flow_cost': flow_cost, 'old_flow_gain': old_gain,
        'old_flow_pairing_times_sqrt_two': flow_pairing,
        'two_frequency_gain': h**2 / (g + (c - g) / b) if b >= 2 else None,
    }


def two_state_case():
    lam = F(1, 2)
    values = [F(-1), F(1)]
    transition = [[(1 + lam * x * y) / 2 for y in values] for x in values]

    def score(a, x, z):
        return ((1 + lam**2) * values[x] - lam * (values[a] + values[z])) / (1 - lam**2)

    for a, z in product(range(2), repeat=2):
        require(sum(transition[a][x] * transition[x][z] * score(a, x, z)
                    for x in range(2)) == 0, 'interior score centered given joint complete endpoints')

    result = {}
    for b in (1, 2, 3, 4, 8):
        record = endpoint_test(transition, [0, 0], values, score, b, lambda x, y: F(0))
        require(record['physical_loss'] == 1 - lam**b, 'binary physical loss')
        require(record['edge_cost'] == 1 / (1 - lam**b), 'endpoint and Toeplitz equality')
        require(record['edge_gain'] == record['physical_loss'], 'binary full edge gain')
        if b > 2:
            require(record['edge_gain'] > record['two_frequency_gain'], 'strict binary gain over M_b')
        result[b] = record

    adjacent_cross = sum(transition[a][x] * transition[x][y] * transition[y][z]
                         * score(a, x, y) * score(x, y, z)
                         for a, x, y, z in product(range(2), repeat=4)) / 2
    require(adjacent_cross == -lam / (1 - lam**2), 'adjacent-score covariance retained')
    b = 4
    finite_control_costs = []
    for padding in (0, 1, 2, 5):
        weights = [(lam**abs(t) - lam**abs(t - b)) / (1 - lam**b)
                   for t in range(-padding, b + padding + 1)]
        require(weights[padding] == 1 and weights[b + padding] == -1,
                'finite control preserves endpoint coefficients')
        cost = (result[b]['C'] * sum(w**2 for w in weights) +
                2 * adjacent_cross * sum(u * v for u, v in zip(weights, weights[1:]))) / 2
        require(cost >= result[b]['edge_cost'], 'finite score controls upper-bound the endpoint cost')
        if finite_control_costs:
            require(cost < finite_control_costs[-1], 'longer padding converges to the exact binary edge price')
        finite_control_costs.append(cost)
    return {'rho': lam, 'adjacent_complete_score_covariance': adjacent_cross,
            'lags': result, 'b4_control_costs_at_padding_0_1_2_5': finite_control_costs}


def six_state_case():
    states = list(product(range(3), (-1, 1)))

    def circulation(i, j):
        if i == j:
            return 0
        return 1 if (j - i) % 3 == 1 else -1

    transition = [[F(1, 12) + F((i, s) == (j, t), 2) + F((s - t) * circulation(i, j), 48)
                   for j, t in states] for i, s in states]
    old = [i for i, s in states]
    target = [F(s) for i, s in states]
    require(min(min(row) for row in transition) > 0, 'strictly positive transitions')
    require(all(sum(row) == 1 for row in transition), 'stochasticity')
    require(transition == [list(col) for col in zip(*transition)], 'uniform reversibility')
    require(all(sum(abs(transition[x][y] - F(x == y, 2) - F(1, 12))
                    for y in range(6)) <= F(1, 12) for x in range(6)),
            'strict positivity as an operator from the symmetric perturbation bound')
    require([sum(p * w for p, w in zip(row, target)) for row in transition]
            == [w / 2 for w in target], 'transverse target is a P eigenfunction')

    def score(a, x, z):
        fiber = [k for k, label in enumerate(old) if label == old[x]]
        weights = [transition[a][k] * transition[k][z] for k in fiber]
        return target[x] - sum(weight * target[k] for k, weight in zip(fiber, weights)) / sum(weights)

    b = 2
    record = endpoint_test(transition, old, target, score, b, circulation)
    label_gradients = [[int(i == label) for i in old] for label in range(3)]
    pb = power(transition, b)
    for label_gradient in label_gradients:
        require(sum(pb[x][y] * (target[x] - target[y]) * (label_gradient[x] - label_gradient[y])
                    for x, y in product(range(6), repeat=2)) == 0,
                'every old gradient is physically orthogonal to the target')
    require(record['old_flow_gain'] > 0, 'strictly positive circulation gain')
    require(record['edge_gain'] >= record['two_frequency_gain'], 'M_2 comparison')
    require(record['old_flow_gain'] + record['two_frequency_gain'] > record['two_frequency_gain'],
            'strict gain over full old-gradient plus M_2 certificate')
    return record


def matched_moments_case():
    # Lagrange weights reproduce every moment through m at an unobserved pole.
    m = 6
    fast = [F(i + 1, 2 * (m + 1)) for i in range(m + 1)]
    slow = F(99, 100)
    weights = []
    for x in fast:
        coeff = F(1)
        for y in fast:
            if y != x:
                coeff *= (slow - y) / (x - y)
        weights.append(coeff)
    eps = 1 / (2 * (1 + max(map(abs, weights))))
    modified = [1 - eps * c for c in weights]
    require(min(modified) > 0, 'matched fast weights are positive')
    moments = []
    for k in range(m + 1):
        base = sum(x**k for x in fast)
        updated = sum(w * x**k for w, x in zip(modified, fast)) + eps * slow**k
        require(base == updated, 'exact finite prefix moment match')
        moments.append(base)
    k = 2 * m + 40
    slow_share = eps * slow**k / (sum(w * x**k for w, x in zip(modified, fast)) + eps * slow**k)
    require(slow_share > F(99, 100), 'hidden pole dominates a late propagated source')
    return {'matched_through': m, 'moments': moments,
            'slow_weight': eps, 'slow_pole': slow,
            'late_power': k, 'late_slow_share_gt': '99/100'}


def su2_variation_identity():
    # Quaternion scalar parts implement the normalized real SU(2) trace.
    def plus(*items):
        return tuple(sum(entries) for entries in zip(*items))

    def scale(value, item):
        return tuple(value * entry for entry in item)

    def mul(left, right):
        s, x, y, z = left
        t, a, b, c = right
        return (s*t - x*a - y*b - z*c,
                s*a + t*x + y*c - z*b,
                s*b + t*y + z*a - x*c,
                s*c + t*z + x*b - y*a)

    basis = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    relative_links = [(1, 0, 0, 0), (F(3, 5), F(4, 5), 0, 0),
                      (F(1, 2), F(1, 2), F(1, 2), F(1, 2))]
    for a, b, c_start, c_end, relative in product(basis, basis, basis, basis, relative_links):
        raw = plus(mul(plus(c_start, mul(a, a)), relative),
                   scale(-2, mul(mul(a, relative), b)),
                   mul(relative, plus(mul(b, b), scale(-1, c_end))))
        difference = plus(a, scale(-1, b))
        commutator = plus(mul(a, b), scale(-1, mul(b, a)))
        transported = mul(plus(mul(difference, difference), commutator,
                               c_start, scale(-1, c_end)), relative)
        require(raw[0] == transported[0], 'time-plaquette plus-variation trace identity')

    return {'scope': 'finite rational quaternion trace sign control',
            'configurations': len(basis)**4 * len(relative_links)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', action='store_true')
    args = parser.parse_args()
    result = {'scope': 'finite rational controls only, no Wilson data',
              'binary': two_state_case(), 'six_state': six_state_case(),
              'matched_finite_moments': matched_moments_case(),
              'su2_variation': su2_variation_identity()}
    result['checks'] = checks
    encoded = json.dumps(result, ensure_ascii=False, indent=2, default=str) + '\n'
    baseline = Path(__file__).with_name('results.json')
    if args.record:
        baseline.write_text(encoded, encoding='utf-8')
    else:
        if baseline.read_text(encoding='utf-8') != encoded:
            raise SystemExit('Exact results differ from the checked baseline.')
        print(f'{checks} exact finite checks passed.')


if __name__ == '__main__':
    main()
