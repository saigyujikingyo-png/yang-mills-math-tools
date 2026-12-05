#!/usr/bin/env python3
"""Finite graph and rational identity checks for the signed gauge calculation."""

import json
import math
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y))


def apply(matrix, x):
    return tuple(dot(row, x) for row in matrix)


def check_incidences(shape):
    vertices = tuple(product(*(range(side) for side in shape)))
    axes = tuple(range(3))
    times = tuple(range(-1, 3))

    def step(vertex, a):
        return tuple((x + (i == a)) % shape[i] for i, x in enumerate(vertex))

    counts = Counter()
    symmetric = Counter()
    spatial_degrees = Counter()
    electric_degrees = Counter()
    for time, vertex, (a, b) in product(times, vertices, tuple(combinations(axes, 2))):
        links = ((time, vertex, a), (time, step(vertex, a), b),
                 (time, step(vertex, b), a), (time, vertex, b))
        assert len(set(links)) == 4
        spatial_degrees.update(links)
        for i, j in combinations(links, 2):
            symmetric[i, j] += 1
            symmetric[j, i] += 1

    for time, vertex, a in product(times[:-1], vertices, axes):
        i, j = (time, vertex, a), (time + 1, vertex, a)
        symmetric[i, j] += 1
        symmetric[j, i] += 1
        electric_degrees.update((i, j))
    assert all(weight == symmetric[j, i] for (i, j), weight in symmetric.items())
    for (i, j), weight in symmetric.items():
        assert i != j
        counts[i] += weight
    assert set(spatial_degrees.values()) == {4}
    assert set(electric_degrees.values()) == {1, 2}
    assert set(counts.values()) == {13, 14}
    for i in counts:
        assert counts[i] == 3 * spatial_degrees[i] + electric_degrees[i]
    return {
        "spatial_shape": shape,
        "space_time_links": len(counts),
        "weighted_row_sum_counts": dict(sorted(Counter(counts.values()).items())),
    }


def check_quadratic_resampling():
    points = ((1, 0, 0, 0), (-1, 0, 0, 0), (0, 1, 0, 0), (0, -1, 0, 0))
    weights = (
        (Q(1, 5), Q(1, 3), Q(1, 6), Q(3, 10)),
        (Q(1, 4), Q(1, 8), Q(1, 4), Q(3, 8)),
        (Q(1, 4), Q(1, 3), Q(1, 6), Q(1, 4)),
        (Q(1, 7), Q(2, 7), Q(3, 7), Q(1, 7)),
    )
    sample = tuple(product(range(4), repeat=4))
    assert all(sum(distribution) == 1 for distribution in weights)
    matrix = tuple(tuple(Q((i + j + (i == j)) % 9 - 4, 6) for j in range(8)) for i in range(8))
    assert any(matrix[i][j] for i in range(4) for j in range(4, 8))

    def weight(index):
        return math.prod(w[r] for w, r in zip(weights, index))

    def signal(index):
        x0, x1, y0, y1 = (points[i] for i in index)
        return add(x0, y0) + add(x1, y1)

    mean = tuple(sum(weight(index) * signal(index)[j] for index in sample) for j in range(8))
    values = {}
    for index in sample:
        centered = subtract(signal(index), mean)
        action = apply(matrix, centered)
        values[index] = centered, action, dot(centered, action)
    squared_differences = [Q(0)] * 4
    tested_pairs = 0
    for index in sample:
        u, matrix_u, value = values[index]
        for i in range(4):
            sl = slice(4 * (i % 2), 4 * (i % 2 + 1))
            for new in range(4):
                modified = index[:i] + (new,) + index[i+1:]
                new_u, new_matrix_u, new_value = values[modified]
                difference = value - new_value
                algebra = dot(subtract(u[sl], new_u[sl]), add(matrix_u[sl], new_matrix_u[sl]))
                assert difference == algebra
                envelope = 8 * (dot(matrix_u[sl], matrix_u[sl]) + dot(new_matrix_u[sl], new_matrix_u[sl]))
                assert difference ** 2 <= envelope
                squared_differences[i] += weight(index) * weights[i][new] * difference ** 2 / 2
                tested_pairs += 1
    expected_action_energy = sum(weight(index) * dot(values[index][1], values[index][1]) for index in sample)
    assert sum(squared_differences) <= 16 * expected_action_energy
    return {
        "exact_resampling_pairs": tested_pairs,
        "half_squared_difference_sum": str(sum(squared_differences)),
        "upper_bound_from_matrix_action": str(16 * expected_action_energy),
    }


def multiply(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def trace_word(quaternions):
    result = (1, 0, 0, 0)
    for quaternion in quaternions:
        result = multiply(result, quaternion)
    return result[0]


def check_wilson_contraction():
    basis = tuple(tuple(int(j == i) for j in range(4)) for i in range(4))
    representatives = (
        (Q(1, 3), Q(2, 3), Q(2, 3), 0),
        (Q(2, 5), Q(1, 5), Q(2, 5), Q(4, 5)),
        (0, Q(2, 3), Q(1, 3), Q(-2, 3)),
        (Q(4, 5), Q(2, 5), Q(-2, 5), Q(1, 5)),
    )
    assert all(dot(q, q) == 1 for q in representatives)

    def word(values, flags):
        return trace_word(tuple(conjugate(q) if flip else q for q, flip in zip(values, flags)))

    samples = tuple(product(range(4), repeat=4))
    for flags in product((False, True), repeat=4):
        expectation = sum(word(tuple(basis[i] for i in indices), flags)
                          * math.prod(q[i] for q, i in zip(representatives, indices))
                          for indices in samples) / (4 ** 4)
        assert expectation == word(representatives, flags) / (4 ** 4)

    # Haar expectation of the square of a half trace uses the same second moments.
    norm_square = sum(word(tuple(basis[i] for i in indices), (False, False, True, True)) ** 2
                      for indices in samples)
    assert Q(norm_square, 4 ** 4) == Q(1, 4)
    return {
        "exact_coefficient": str(Q(1, 4 ** 4)),
        "reversal_patterns": 16,
        "coordinate_expansion_terms_per_pattern": len(samples),
        "one_plaquette_haar_variance": str(Q(norm_square, 4 ** 4)),
        "four_incident_plaquettes_haar_variance": "1",
    }


def check_scalar_accounting():
    moments = [Q(1)]
    for j in range(3):
        moments.append(moments[-1] * (Q(3, 2) + j))
    mean = moments[1]
    assert moments[2] - mean ** 2 == Q(3, 2)
    centered_colored_moment = moments[3] - 2 * mean * moments[2] + mean ** 3
    assert centered_colored_moment == Q(21, 4)
    assert centered_colored_moment * mean / 4 / Q(3, 4) ** 2 == Q(7, 2)
    assert Q(21, 4) + Q(7, 3) < 9
    for j in range(40):
        a = Q(1, 4 ** j * math.factorial(j) * math.factorial(j + 1))
        b = Q(1, 4 ** (j + 1) * math.factorial(j + 1) * math.factorial(j + 2))
        assert 2 * (j + 1) * b / a == Q(1, 2 * (j + 2))
    assert Q(3, 24) == Q(1, 8)
    assert Q(3, 3 * 4) == Q(1, 4)
    return {
        "gamma_centered_third_moment_test": str(centered_colored_moment),
        "sphere_moment_ratio_checks": 40,
        "illustrative_beta": str(Q(1, 28)),
        "tensor_ratio_bound_at_illustrative_beta": str(8 / (1 - 14 * Q(1, 28)) ** 2),
        "initial_even_and_cubic_full_fractions": ["1/8", "1/4"],
    }


def check_shifted_gaussian_wick():
    variances = (Q(1, 4), Q(4, 9), Q(9, 4))
    means = (Q(-1, 3), Q(5, 2), Q(1, 6))
    linear = (Q(4, 3), Q(-3, 4), Q(1, 7))
    quadratic = ((Q(2), Q(1, 3), Q(-2, 5)),
                 (Q(1, 3), Q(-1, 4), Q(2, 7)),
                 (Q(-2, 5), Q(2, 7), Q(9, 4)))
    terms = {}
    for i, coefficient in enumerate(linear):
        powers = tuple(int(j == i) for j in range(3))
        terms[powers] = coefficient
    for i, j in product(range(3), repeat=2):
        powers = tuple(int(k == i) + int(k == j) for k in range(3))
        terms[powers] = terms.get(powers, 0) + quadratic[i][j] / 2

    def raw_one_moment(order, mean, variance):
        return sum(math.comb(order, d) * mean ** (order - d)
                   * variance ** (d // 2) * math.prod(range(1, d, 2))
                   for d in range(0, order + 1, 2))

    def raw_moment(powers):
        return math.prod(raw_one_moment(d, m, v) for d, m, v in zip(powers, means, variances))

    mean_observable = sum(value * raw_moment(powers) for powers, value in terms.items())
    second = sum(a * b * raw_moment(add(left, right))
                 for (left, a), (right, b) in product(terms.items(), repeat=2))
    exact_variance = second - mean_observable ** 2
    shifted_linear = add(linear, apply(quadratic, means))
    linear_variance = sum(v * a ** 2 for v, a in zip(variances, shifted_linear))
    half_whitened_wick_norm = sum(variances[i] * variances[j] * quadratic[i][j] ** 2
                                 for i, j in product(range(3), repeat=2)) / 2
    assert exact_variance == linear_variance + half_whitened_wick_norm
    return {
        "direct_variance": str(exact_variance),
        "shifted_linear_variance": str(linear_variance),
        "half_whitened_wick_norm_squared": str(half_whitened_wick_norm),
    }


def main():
    report = {
        "scope": "Exact rational algebra and graph incidence only. No sampling, Wilson production, or Lean.",
        "incidences": [check_incidences(shape) for shape in ((4, 4, 4), (4, 6, 8), (6, 6, 6))],
        "dense_quadratic_identity": check_quadratic_resampling(),
        "four_edge_haar_contraction": check_wilson_contraction(),
        "scalar_accounting": check_scalar_accounting(),
        "full_orbit_laplace_wick_accounting": check_shifted_gaussian_wick(),
    }
    target = Path(__file__).with_name("CHECKS.json")
    target.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(target)


if __name__ == "__main__":
    main()
