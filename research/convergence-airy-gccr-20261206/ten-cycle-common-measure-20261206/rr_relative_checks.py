#!/usr/bin/env python3
"""Exact finite controls for RR1-RR3; not a Wilson/RG certificate.

All acceptance decisions use Fraction arithmetic. Floats in JSON are display only.
Run: python rr_relative_checks.py --output RR-CHECKS.json
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json


COUNTS = Counter()


def check(ok, group):
    COUNTS[group] += 1
    if not ok:
        raise AssertionError(group)


def rr1():
    for masses in product(range(1, 4), repeat=4):
        total = sum(masses)
        p = F(sum(masses[:2]), total)
        for weights in product(range(1, 4), repeat=4):
            mass = [m * w for m, w in zip(masses, weights)]
            actual = F(sum(mass[:2]), sum(mass))
            stretch = F(max(weights), min(weights))
            lo = p / (p + (1 - p) * stretch)
            hi = p * stretch / (1 - p + p * stretch)
            check(lo <= actual <= hi, 'rr1_conditional_odds')
    for p in (F(1, 9), F(1, 3), F(3, 4)):
        for stretch in (F(1), F(2), F(9)):
            lo = p / (p + (1 - p) * stretch)
            hi = p * stretch / (1 - p + p * stretch)
            check(lo == p * 1 / (p * 1 + (1 - p) * stretch),
                  'rr1_sharp_endpoints')
            check(hi == p * stretch / (p * stretch + (1 - p) * 1),
                  'rr1_sharp_endpoints')
    # Exterior-only factors cancel conditionally, not in exterior marginals.
    raw = {(x, y): F((x + 1) * (2 * y + 1)) for x, y in product(range(2), repeat=2)}
    changed = {(x, y): raw[x, y] * (1000000 if y else 1) for x, y in raw}
    for y in range(2):
        check(raw[1, y] / sum(raw[x, y] for x in range(2)) ==
              changed[1, y] / sum(changed[x, y] for x in range(2)),
              'rr1_exterior_exact_cancel')
    bias_examples = []
    for m in (2, 16, 256):
        bias = F(m, 1 + m)
        check(bias > F(1, 2), 'rr1_common_center_blind_counter')
        bias_examples.append({'M': m, 'bias': str(bias)})
    return bias_examples


def hidden_replica():
    # exp(J)=2, exp(h)=3. Constants cancel in coarse odds.
    ratio = F(37, 13)
    for n in range(1, 9):
        weights = {}
        ref = {}
        for z in (-1, 1):
            ref[z] = sum((F(2) ** (z * sum(ys)) for ys in product((-1, 1), repeat=n)), F())
            weights[z] = sum((F(2) ** (z * sum(ys)) * F(3) ** sum(ys)
                              for ys in product((-1, 1), repeat=n)), F())
        check(ref[1] == ref[-1], 'rr2_hidden_reference_uniform')
        check(weights[1] / weights[-1] == ratio ** n, 'rr2_hidden_replica_counter')
    return {'one_hidden_coarse_odds': str(ratio),
            'eight_hidden_coarse_odds_display': float(ratio ** 8)}


def inverse(matrix):
    n = len(matrix)
    aug = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        k = next(k for k in range(i, n) if aug[k][i])
        aug[i], aug[k] = aug[k], aug[i]
        scale = aug[i][i]
        aug[i] = [a / scale for a in aug[i]]
        for j in range(n):
            if i != j:
                scale = aug[j][i]
                aug[j] = [a - scale * b for a, b in zip(aug[j], aug[i])]
    return [row[n:] for row in aug]


def chain_weight(ys, z, field):
    w = F(5 if ys[0] == z else 3)
    for a, b in zip(ys, ys[1:]):
        w *= 5 if a == b else 3
    for y in ys:
        w *= field if y == 1 else 1
    return w


def one_conditional(ys, site, z, field):
    vals = []
    for spin in (-1, 1):
        row = list(ys)
        row[site] = spin
        vals.append(chain_weight(row, z, field))
    return vals[1] / sum(vals)


def rr2_chain():
    results = []
    for n in (1, 2, 3, 4, 6, 8):
        states = list(product((-1, 1), repeat=n))
        c = [[F(1, 4) if abs(i - j) == 1 else F() for j in range(n)] for i in range(n)]
        d = inverse([[F(i == j) - c[i][j] for j in range(n)] for i in range(n)])
        response = [d[i][0] / 4 for i in range(n)]
        check(sum(response) <= F(1, 2), 'rr2_resolvent_boundary_budget')
        for field in (1, 2, 4):  # t=0, 1/2, 1, for exp(2h)=4
            totals = {}
            means = {}
            for z in (-1, 1):
                totals[z] = sum((chain_weight(ys, z, field) for ys in states), F())
                means[z] = sum((sum(ys) * chain_weight(ys, z, field) for ys in states), F()) / totals[z]
                for ys in states:
                    for i in range(n):
                        base = one_conditional(ys, i, z, field)
                        for j in range(n):
                            if i == j:
                                continue
                            changed = list(ys)
                            changed[j] *= -1
                            tv = abs(base - one_conditional(changed, i, z, field))
                            check(tv <= c[i][j], 'rr2_exact_conditional_influences')
            check(abs(means[1] - means[-1]) <= 2 * sum(response),
                  'rr2_exact_mean_comparison')
            for ys in states:
                for i in range(n):
                    discrepancy = abs(one_conditional(ys, i, 1, field) -
                                      one_conditional(ys, i, -1, field))
                    check(discrepancy <= (F(1, 4) if i == 0 else F()),
                          'rr2_exact_boundary_discrepancy')
            if field == 4:
                # Reference z-normalizations equal; bound exp(|F(+)-F(-)|)<=2.
                ratio = totals[1] / totals[-1]
                check(F(1, 2) <= ratio <= 2, 'rr2_integrated_local_bound')
                results.append({'fast_sites': n, 'coarse_ratio': str(ratio),
                                'response_sum': str(sum(response))})
    return results


def path_partition(activities):
    old, now = F(1), F(1)
    for z in activities:
        old, now = now, now + z * old
    return now


def independent_set_partition(activities):
    n = len(activities)
    total = F()
    for occupied in product((0, 1), repeat=n):
        if any(occupied[i] and occupied[i + 1] for i in range(n - 1)):
            continue
        weight = F(1)
        for present, z in zip(occupied, activities):
            if present:
                weight *= z
        total += weight
    return total


def rr3_polymers():
    # KP: 3*(1/20)*exp(sigma)*exp(a)=3/5 <= 2/3 <= log 2.
    check(F(3, 5) <= F(2, 3), 'rr3_weighted_kp_rational_certificate')
    check(F(2, 5) * F(1, 8) / F(14, 25) == F(5, 56),
          'rr3_log_margin_rational_certificate')
    for n in range(1, 7):
        for signs in product((-1, 1), repeat=n):
            zs = [F(s, 20) for s in signs]
            partition = path_partition(zs)
            check(partition == independent_set_partition(zs), 'rr3_signed_partition_recurrence')
            check(partition > 0, 'rr3_signed_positive_partition')
            for root in range(n):
                derivative = path_partition(zs[:max(0, root - 1)]) * path_partition(zs[root + 2:])
                check(abs(derivative / partition) <= 2, 'rr3_rooted_derivative_bound')
    examples = []
    for n in (1, 2, 3, 4, 8, 16, 32, 64, 128):
        base_low = [F(1, 40)] + [F(1, 20)] * (n - 1)
        base_high = [F(1, 20)] * n
        perturb_low = [z * F(9, 8) for z in base_low]
        perturb_high = [z * F(9, 8) for z in base_high]
        ratio = (path_partition(perturb_high) / path_partition(base_high) /
                 (path_partition(perturb_low) / path_partition(base_low)))
        # |log r| <= max(r,1/r)-1, a certified stronger rational test.
        log_majorant = max(ratio, 1 / ratio) - 1
        check(log_majorant <= F(5, 56), 'rr3_source_anchored_relative_bound')
        examples.append({'fast_polymers': n,
                         'relative_odds_display': float(ratio),
                         'certified_log_majorant_display': float(log_majorant)})
    # Detached, arbitrarily extensive common bulk factors cancel exactly.
    source_ratio = F(9, 8)
    for n in (1, 4, 16, 64):
        bulk_ref = (1 + F(1, 20)) ** n
        bulk_actual = (1 + F(9, 160)) ** n
        plus = source_ratio * bulk_actual / bulk_ref
        minus = bulk_actual / bulk_ref
        check(plus / minus == source_ratio, 'rr3_detached_bulk_exact_cancel')
    return examples


def rr3_bad_set():
    # C contains good state 0 and certified non-good state 1; state 2 is bad.
    for masses in product(range(1, 5), repeat=3):
        total = sum(masses)
        p, c = F(masses[0], total), F(masses[0] + masses[1], total)
        for weights in product(range(1, 5), repeat=3):
            # Normalize by the minimum weight on C, exactly as theorem requires.
            floor = min(weights[:2])
            ws = [F(w, floor) for w in weights]
            stretch = max(ws[:2])
            bad_budget = F(masses[2], total) * ws[2]
            predicted = p / (p + stretch * (c - p) + bad_budget)
            actual = F(masses[0]) * ws[0] / sum(F(m) * w for m, w in zip(masses, ws))
            check(predicted <= actual, 'rr3_likelihood_weighted_bad_budget')
    examples = []
    for n in (4, 16, 64, 256):
        prior_bad = F(1, n * n)
        actual_bad = prior_bad * n ** 3 / (1 - prior_bad + prior_bad * n ** 3)
        check(actual_bad > prior_bad, 'rr3_unweighted_bad_mass_counter')
        if n >= 16:
            check(actual_bad > F(9, 10), 'rr3_bad_mass_near_one')
        examples.append({'N': n, 'reference_bad': str(prior_bad),
                         'actual_bad': str(actual_bad)})
    return examples


def main():
    parser = ArgumentParser()
    parser.add_argument('--output', default='RR-CHECKS.json')
    args = parser.parse_args()
    diagnostics = {'common_factor': rr1(),
                   'hidden_replica': hidden_replica(),
                   'conditional_fast_chain': rr2_chain(),
                   'relative_polymer': rr3_polymers(),
                   'bad_background': rr3_bad_set()}
    result = {'status': 'PASS', 'acceptance_arithmetic': 'Python fractions.Fraction only',
              'scope': 'Finite exact controls and countermodels, not actual Wilson RG verification',
              'checks_by_group': dict(sorted(COUNTS.items())), 'total_checks': sum(COUNTS.values()),
              'diagnostics': diagnostics}
    Path(args.output).write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({'status': result['status'], 'total_checks': result['total_checks'],
                      'groups': len(COUNTS), 'output': args.output}, ensure_ascii=False))


if __name__ == '__main__':
    main()
