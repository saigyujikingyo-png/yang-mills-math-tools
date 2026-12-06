#!/usr/bin/env python3
"""Check exact finite algebra and the nonuniform-wall example."""
from fractions import Fraction as F
from itertools import product
import json
import sys


def gram(columns):
    return [[sum(x * y for x, y in zip(left, right)) for right in columns]
            for left in columns]


def subtract(a, b, scale=1):
    return [[scale * x - y for x, y in zip(left, right)]
            for left, right in zip(a, b)]


def quadratic(matrix, vector):
    return sum(x * entry * y
               for x, row in zip(vector, matrix)
               for entry, y in zip(row, vector))


def psd2(matrix):
    a, b = matrix[0]
    c, d = matrix[1]
    return a >= 0 and d >= 0 and b == c and a * d >= b * c


def same_source_checks():
    ratios = [F(3, 4), F(1, 2), F(1, 4)]
    columns = [[x**power for x in ratios] for power in (2, 3)]
    early = gram([[x**power for x in ratios] for power in (1, 2)])
    mother = gram(columns)
    assert psd2(subtract(mother, early, 16))
    high_tail = gram([[x[-1]] for x in columns])
    assert psd2(subtract(mother, high_tail, 1))
    assert psd2(subtract(early, high_tail, F(1, 16)))
    defect = gram([[(1 - x) * value for x, value in zip(ratios, column)]
                   for column in columns])
    near = [[sum(x * w * y for x, w, y in zip(left, ratios, right))
             for right in columns] for left in columns]
    far = [[sum(x * w**2 * y for x, w, y in zip(left, ratios, right))
            for right in columns] for left in columns]
    assert defect == [[mother[i][j] - 2 * near[i][j] + far[i][j]
                       for j in range(2)] for i in range(2)]
    assert psd2(subtract(mother, defect, F(9, 16)))

    # Two late columns can cancel the slow component exactly.
    ordinary, fast = F(3, 4), F(1, 64)
    late_cancel = gram([[x**power for x in (ordinary, fast)] for power in (2, 3)])
    early_cancel = gram([[x**power for x in (ordinary, fast)] for power in (1, 2)])
    per_column = [early_cancel[i][i] / late_cancel[i][i] for i in range(2)]
    c = (-ordinary, 1)
    worst = quadratic(early_cancel, c) / quadratic(late_cancel, c)
    assert max(per_column) < 2 and worst == 4096
    assert not psd2(subtract(late_cancel, early_cancel, 2))
    return {"checked_matrix_upper_factor": 16,
            "tail_upper_factor_vs_earlier": "1/16",
            "delayed_defect_upper_factor": "9/16",
            "diagonal_early_ratios": [float(x) for x in per_column],
            "same_coefficients_early_ratio": str(worst)}


def geometry_check():
    r = F(3, 4)
    states = list(product((-1, 1), repeat=8))
    target = [r**2 * (state[1] - state[3]) for state in states]
    mother = sum((r**2 * state[0])**2 for state in states) / len(states)
    full = sum(value**2 for value in target) / len(states)
    j_fibres = {}
    for state, value in zip(states, target):
        key = (state[0], *state[4:])
        j_fibres[key] = j_fibres.get(key, 0) + value
    assert all(value == 0 for value in j_fibres.values())
    assert full == 2 * mother
    return {"states_enumerated": len(states), "j_fibres_zero": len(j_fibres),
            "same_mother": str(mother), "full_wall_relative": str(full / mother),
            "j_wall_relative": "0", "earlier_relative": str(1 / r**2)}


def beta_moment(m, power):
    result = F(1)
    for index in range(power):
        result *= (F(3, 2) + index) / (m + 3 + index)
    return result


def weighted_smoothing():
    m = 64
    tilt = F(1, 4)
    # Haar on S^3: E(q0)=E(q0^3)=0 and E(q0^2)=1/4.
    # p(q)=1+tilt*q0; g(q)=q0-E_p(q0).
    spin_multiplier = 1 - 2 * beta_moment(m, 1)
    assert spin_multiplier == F(m, m + 3)
    shift = (spin_multiplier - 1) * tilt / 4
    squared_error = (spin_multiplier - 1)**2 / 4
    derivative_squared = F(3, 4)
    log_density_gradient = tilt / (1 - tilt)
    beta = log_density_gradient / 6
    assert m + 3 >= 45 * beta**2
    certified_squared_error = 10000 * derivative_squared / (m + 3)
    assert squared_error < certified_squared_error and shift
    # The termwise mgf bounds in the proof use these two comparisons.
    for power in range(1, 13):
        majorant = F(1)
        for index in range(power):
            majorant *= (F(3, 2) + index) / (m + 3)
        assert beta_moment(m, power) <= majorant
        assert beta_moment(m, power + 1) <= majorant * (
            F(3, 2) + power) / (m + 3)
    return {"polynomial_degree": m, "fundamental_multiplier": str(spin_multiplier),
            "change_in_pi_mean": str(shift), "weighted_l2_squared_error": str(squared_error),
            "proof_upper_bound_squared": str(certified_squared_error),
            "termwise_mgf_checks": 24}


def buffered_toy():
    rows = []
    for n in (8, 16, 32, 64):
        slow = F(n - 1, n)
        fast = F(1, 2**(n // 4))
        raw = 1 + fast**2
        step = fast**2 * (slow**2 + 1)
        low = (fast * slow**n)**2
        high = fast**(2 * n)
        assert step < 2 * fast**2
        assert low / (low + high) > F(99, 100)
        rows.append({"n": n, "raw_norm_squared": float(raw),
                     "one_step_norm_squared": float(step),
                     "buffered_norm_squared": float(low + high),
                     "buffered_low_band_deficit": float(high / (low + high))})
    assert rows[-1]["buffered_norm_squared"] < rows[0]["buffered_norm_squared"]
    return rows


def double_ring_control():
    # Artificial independent Haar traces: second moment is 1/4.
    single = F(1, 4)
    pair = single**2
    assert pair == F(1, 16)
    assert F(1, 128) * F(1, 256) * F(1, 4) == F(1, 2**17)
    assert F(22, 7)**2 < 10
    assert F(22, 7) * F(11, 4)**3 * F(5, 4) < 100
    return {"haar_single_second_moment": str(single),
            "haar_disjoint_double_second_moment": str(pair),
            "common_trunk_variance_constant": "1/131072"}


def main():
    json.dump({"scope": "exact finite controls and analytic sanity checks",
               "new_wilson_chains": False,
               "same_source": same_source_checks(),
               "geometry_blind": geometry_check(),
               "nonuniform_wall_smoothing": weighted_smoothing(),
               "buffered_toy": buffered_toy(),
               "double_ring_algebra": double_ring_control()}, sys.stdout, indent=2)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
