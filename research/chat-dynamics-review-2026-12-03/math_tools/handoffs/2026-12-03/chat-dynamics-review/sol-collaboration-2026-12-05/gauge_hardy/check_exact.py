#!/usr/bin/env python3
"""Exact finite checks for the Gaussian witness and sparse tensor note."""

import json
import math
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def scale(s, a):
    return tuple(s * x for x in a)


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def multiply(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def ordered_product(quaternions):
    result = (1, 0, 0, 0)
    for quaternion in quaternions:
        result = multiply(result, quaternion)
    return result


def check_projection():
    axes = ((1, 0, 0), scale(Q(1, 3), (1, 2, 2)), scale(Q(1, 7), (2, 3, 6)))
    directions = (
        scale(Q(1, 3), (1, 2, 2, 0)),
        scale(Q(1, 5), (1, 2, 2, 4)),
        scale(Q(1, 5), (2, -2, 4, 1)),
        scale(Q(1, 3), (-2, 0, 1, 2)),
    )
    basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    assert all(dot(q, q) == 1 for q in directions + axes)

    projection_checks = 0
    frame_checks = 0
    minimum_checks = 0
    for rotation, flips, candidate in product(range(4), product((False, True), repeat=4), range(4)):
        units = directions[rotation:] + directions[:rotation]
        oriented = tuple(conjugate(q) if flip else q for q, flip in zip(units, flips))
        left = ordered_product(oriented[:candidate])
        right = ordered_product(oriented[candidate + 1:])

        def transform(q):
            return multiply(multiply(left, conjugate(q) if flips[candidate] else q), right)

        columns = tuple(transform(q) for q in basis)
        assert all(dot(columns[i], columns[j]) == int(i == j) for i, j in product(range(4), repeat=2))
        frame_checks += 1

        for radius, tie in product((Q(1, 3), Q(2, 5)), (False, True)):
            radii = [Q(3), Q(2), Q(4), Q(5)]
            radii[candidate] = radius
            if tie and candidate < 3:
                radii[3] = radius
            elif tie:
                radii[0] = radius
            edge = scale(radius, units[candidate])
            assert radii[candidate] == min(radii)
            weighted_holonomy = scale(min(radii), ordered_product(oriented))
            assert weighted_holonomy == transform(edge)
            minimum_checks += 1

            for axis in axes:
                a = (0,) + axis

                def transverse(q):
                    imaginary = (0,) + q[1:]
                    return subtract(imaginary, scale(dot(a, imaginary), a))

                def project(q):
                    return tuple(dot(column, transverse(transform(q))) for column in columns)

                projected_basis = tuple(project(q) for q in basis)
                assert sum(projected_basis[i][i] for i in range(4)) == 2
                assert all(projected_basis[i][j] == projected_basis[j][i]
                           for i, j in product(range(4), repeat=2))
                assert all(project(column) == column for column in projected_basis)
                actual = transverse(weighted_holonomy)
                assert dot(actual, actual) == dot(project(edge), project(edge))
                projection_checks += 1

    return {
        "orthogonal_frames": frame_checks,
        "minimum_edge_linearizations_including_ties": minimum_checks,
        "rank_two_projection_equalities": projection_checks,
    }


def check_lattice(shape):
    patterns = ((0, 1, 1, 1), (0, -1, 2, 1), (1, -1, 2, -1))
    vertices = tuple(product(*(range(n) for n in shape)))

    def step(v, axis, sign):
        return tuple((coord + sign * (i == axis)) % shape[i] for i, coord in enumerate(v))

    def edge(v, axis, sign):
        return (v if sign > 0 else step(v, axis, -1)), axis

    def loop(v, a, sign_a, b, sign_b):
        positions = (v, step(v, a, sign_a), step(step(v, a, sign_a), b, sign_b), step(v, b, sign_b))
        assert len(set(positions)) == 4
        steps = ((a, sign_a), (b, sign_b), (a, -sign_a), (b, -sign_b))
        return set(edge(start, axis, sign) for start, (axis, sign) in zip(positions, steps))

    loopsets = {}
    for v in vertices:
        three_loops = tuple(loop(v, *pattern) for pattern in patterns)
        assert all(len(edges) == 4 for edges in three_loops)
        loopsets[v] = set.union(*three_loops)
        assert len(loopsets[v]) == 12

    overlap = Counter(f for loopset in loopsets.values() for f in loopset)
    edges_by_color = {}
    for v, loopset in loopsets.items():
        color = tuple(coordinate % 2 for coordinate in v)
        color_edges = edges_by_color.setdefault(color, set())
        assert color_edges.isdisjoint(loopset)
        color_edges.update(loopset)
    assert len(edges_by_color) == 8
    pairs = Counter(
        (edge(v, axis, sign), f)
        for v in vertices
        for axis, sign in product(range(3), (-1, 1))
        for f in loopsets[v]
    )
    out_neighbors = Counter(e for e, _ in pairs)
    in_neighbors = Counter(f for _, f in pairs)
    assert set(overlap.values()) == {4}
    assert set(out_neighbors.values()) == set(in_neighbors.values()) == {21}
    assert set(pairs.values()) == {1, 2}
    return {
        "shape": shape,
        "edge_count": len(overlap),
        "loop_set_count_per_edge": 4,
        "pairwise_edge_disjoint_root_classes": len(edges_by_color),
        "mask_row_and_column_degree": 21,
        "mask_pair_multiplicity_counts": dict(sorted(Counter(pairs.values()).items())),
    }


ZERO_POWER = (0, 0, 0, 0)


def poly_sum(*polynomials):
    answer = {}
    for polynomial in polynomials:
        for power, coefficient in polynomial.items():
            answer[power] = answer.get(power, 0) + coefficient
    return {power: coefficient for power, coefficient in answer.items() if coefficient}


def poly_scale(coefficient, polynomial):
    return {power: coefficient * value for power, value in polynomial.items()}


def poly_multiply(left, right):
    answer = {}
    for power_a, coefficient_a in left.items():
        for power_b, coefficient_b in right.items():
            power = tuple(a + b for a, b in zip(power_a, power_b))
            answer[power] = answer.get(power, 0) + coefficient_a * coefficient_b
    return answer


def poly_derivative(polynomial, axis):
    return {
        tuple(power_i - (axis == i) for i, power_i in enumerate(power)): coefficient * power[axis]
        for power, coefficient in polynomial.items()
        if power[axis] > 0
    }


def gaussian_raw_moment(order, mean, variance):
    answer = Q(0)
    for k in range(0, order + 1, 2):
        central = variance ** (k // 2) * math.prod(range(1, k, 2))
        answer += math.comb(order, k) * mean ** (order - k) * central
    return answer


def gaussian_integral(polynomial, means, variance):
    return sum(
        coefficient * math.prod(gaussian_raw_moment(k, mean, variance) for k, mean in zip(power, means))
        for power, coefficient in polynomial.items()
    )


def check_gaussian_identity():
    polynomial = {ZERO_POWER: 1, (1, 0, 0, 0): 2, (0, 1, 1, 0): -1, (0, 0, 0, 2): 1}
    square = poly_multiply(polynomial, polynomial)
    cases = (
        ((0, 0, 0, 0), Q(1)),
        ((Q(2), Q(-3, 2), Q(5, 3), Q(-4)), Q(7, 5)),
        ((Q(-11), Q(7), Q(1, 2), Q(2, 9)), Q(2, 11)),
    )

    completed = []
    for mean, variance in cases:
        lhs = {}
        gradient_square = {}
        centered_radius_square = {}
        for axis in range(4):
            basis_power = tuple(int(i == axis) for i in range(4))
            centered = {basis_power: 1, ZERO_POWER: -mean[axis]}
            grad = poly_derivative(polynomial, axis)
            score_term = poly_scale(-1 / (2 * variance), poly_multiply(centered, polynomial))
            square_root_grad = poly_sum(grad, score_term)
            lhs = poly_sum(lhs, poly_multiply(square_root_grad, square_root_grad))
            gradient_square = poly_sum(gradient_square, poly_multiply(grad, grad))
            centered_radius_square = poly_sum(centered_radius_square, poly_multiply(centered, centered))
        rhs = poly_sum(
            gradient_square,
            poly_scale(2 / variance, square),
            poly_scale(-1 / (4 * variance ** 2), poly_multiply(centered_radius_square, square)),
        )
        lhs_value = gaussian_integral(lhs, mean, variance)
        rhs_value = gaussian_integral(rhs, mean, variance)
        assert lhs_value == rhs_value
        completed.append({
            "mean": [str(x) for x in mean],
            "variance": str(variance),
            "both_sides": str(lhs_value),
        })
    return completed


def check_sparse_cross_terms():
    probabilities = (
        ((Q(1, 4), Q(2, 3), Q(3, 4)), (Q(3, 4), Q(1, 3), Q(3, 5))),
        ((Q(2, 3), Q(1, 5), Q(1, 2)), (Q(1, 8), Q(2, 3), Q(2, 3))),
    )
    binary = tuple(product((Q(-1, 2), Q(1, 2)), repeat=3))
    pairs = tuple(product(range(3), repeat=2))
    mask = {(i, i) for i in range(3)} | {(i, (i + 1) % 3) for i in range(3)}

    def expectation(outcomes, function):
        return sum(weight * function(w, s) for weight, w, s in outcomes)

    conditional_outcomes = []
    fixed = []
    for p_x, p_y in probabilities:
        outcomes = []
        for x, y in product(binary, repeat=2):
            weight = math.prod(p if sign > 0 else 1 - p for sign, p in zip(x + y, p_x + p_y))
            source = 2 * x[0] - x[1] + 3 * x[0] * x[2]
            signal = tuple(a + b for a, b in zip(x, y))
            outcomes.append((weight, source, signal))
        assert sum(wt for wt, _, _ in outcomes) == 1
        u = expectation(outcomes, lambda w, s: w)
        m = tuple(expectation(outcomes, lambda w, s: s[i]) for i in range(3))
        covariance = {
            (i, j): expectation(outcomes, lambda w, s: (s[i] - m[i]) * (s[j] - m[j]))
            for i, j in pairs
        }
        cross = tuple(expectation(outcomes, lambda w, s: (w - u) * (s[i] - m[i])) for i in range(3))
        tensor = {
            (i, j): expectation(outcomes, lambda w, s: (w - u) * (s[i] - m[i]) * (s[j] - m[j]))
            for i, j in pairs
        }
        source_variance = expectation(outcomes, lambda w, s: (w - u) ** 2)
        assert dot(cross, cross) <= source_variance / 4
        assert sum(value ** 2 for value in tensor.values()) <= source_variance
        conditional_outcomes.append(outcomes)
        fixed.append((u, m, covariance, cross, tensor, source_variance))

    decompositions = 0
    cases = []
    for probabilities_h in ((Q(1, 3), Q(2, 3)), (Q(3, 4), Q(1, 4))):
        mixture = [(p_h * wt, w, s) for p_h, outcomes in zip(probabilities_h, conditional_outcomes)
                   for wt, w, s in outcomes]
        marginal_u = expectation(mixture, lambda w, s: w)
        marginal_m = tuple(expectation(mixture, lambda w, s: s[i]) for i in range(3))
        left, right = {}, {}
        for i, j in pairs:
            direct = expectation(mixture, lambda w, s: (w - marginal_u)
                                 * (s[i] - marginal_m[i]) * (s[j] - marginal_m[j]))
            reconstructed = 0
            cross_left, cross_right = 0, 0
            for p_h, (u, m, cov, c, tensor, _) in zip(probabilities_h, fixed):
                delta_m = subtract(m, marginal_m)
                cross_left += p_h * c[i] * delta_m[j]
                cross_right += p_h * delta_m[i] * c[j]
                reconstructed += p_h * (tensor[(i, j)] + (u - marginal_u)
                                         * (cov[(i, j)] + delta_m[i] * delta_m[j]))
            assert direct == reconstructed + cross_left + cross_right
            left[i, j], right[i, j] = cross_left, cross_right
            decompositions += 1

        ell = sum(p_h * result[-1] for p_h, result in zip(probabilities_h, fixed))
        left_energy = sum(left[pair] ** 2 for pair in mask)
        right_energy = sum(right[pair] ** 2 for pair in mask)
        assert 0 < left_energy <= 2 * ell
        assert 0 < right_energy <= 2 * ell
        cases.append({
            "conditional_latent_weights": [str(x) for x in probabilities_h],
            "left_masked_energy": str(left_energy),
            "right_masked_energy": str(right_energy),
            "twice_frozen_source_variance": str(2 * ell),
        })
    return {"decomposed_tensor_blocks": decompositions, "degree_two_masks": cases}


def report():
    one_loop_coefficient = 4 * Q(1, 2)
    three_loop_coefficient = 3 * (2 * one_loop_coefficient) ** 2
    assert one_loop_coefficient == 2
    assert three_loop_coefficient == 48
    assert 4 ** 2 * three_loop_coefficient == 768
    assert (4 * 8, 4 * 48 * 2) == (32, 384)
    assert (6 * 32 * 2, 6 * 384 * 2) == (384, 4608)
    return {
        "scope": "Exact finite algebra and graph counts with a finite mixture toy check. No Wilson samples.",
        "projection": check_projection(),
        "lattices": [check_lattice(shape) for shape in ((4, 4, 4), (4, 6, 8), (6, 6, 6))],
        "shifted_gaussian_square_root_identity": check_gaussian_identity(),
        "sparse_cross_terms_toy_model": check_sparse_cross_terms(),
        "constant_accounting": {
            "single_loop_linear_tail_coefficient": int(one_loop_coefficient),
            "alpha_quadratic_tail_coefficient": int(three_loop_coefficient),
            "minimum_eigenvalue_quadratic_tail_coefficient_per_vertex": 768,
            "original_weighted_hardy_derivative_and_mass_coefficients": [32, 384],
            "original_FV_tensor_and_gradient_coefficients": [384, 4608],
        },
    }


if __name__ == "__main__":
    result = report()
    target = Path(__file__).with_name("CHECKS.json")
    target.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(target)
