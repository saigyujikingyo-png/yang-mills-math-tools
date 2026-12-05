#!/usr/bin/env python3
"""Exact finite checks for the signed posterior and physical-loss estimates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from random import Random


counts = Counter()


def check(condition, label):
    assert condition, label
    counts[label] += 1


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in transpose(right)) for row in left)


def combine(left, right, scale=1):
    return tuple(tuple(a + scale * b for a, b in zip(row, other))
                 for row, other in zip(left, right))


def eye(size, value=1):
    return tuple(tuple(F(value * (row == column)) for column in range(size))
                 for row in range(size))


def augmented_pivots(matrix, right=None):
    rows = [list(row) + (list(right[i]) if right else [])
            for i, row in enumerate(matrix)]
    determinant = F(1)
    size = len(rows)
    for column in range(size):
        pivot_index = next((i for i in range(column, size) if rows[i][column]), None)
        if pivot_index is None:
            return F(0), None
        if pivot_index != column:
            rows[column], rows[pivot_index] = rows[pivot_index], rows[column]
            determinant = -determinant
        pivot = rows[column][column]
        determinant *= pivot
        rows[column] = [value / pivot for value in rows[column]]
        for i in range(size):
            if i != column:
                coefficient = rows[i][column]
                rows[i] = [a - coefficient * b for a, b in zip(rows[i], rows[column])]
    return determinant, tuple(tuple(row[size:]) for row in rows) if right else None


def inverse(matrix):
    value, matrix_inverse = augmented_pivots(matrix, eye(len(matrix)))
    assert value
    return matrix_inverse


def is_psd(matrix):
    size = len(matrix)
    return all(augmented_pivots(tuple(tuple(matrix[i][j] for j in subset)
                                     for i in subset))[0] >= 0
               for length in range(1, size + 1)
               for subset in combinations(range(size), length))


def schur_checks():
    random = Random(20261205)
    true_count = false_count = 0
    for index in range(128):
        response = tuple(tuple(F(random.randint(-4, 4), 3) for _ in range(4))
                         for _ in range(3))
        drift = tuple(tuple(F(random.randint(-4, 4), 2) for _ in range(4))
                      for _ in range(2))
        strength = (F(1, 2), F(1), F(2), F(4))[index % 4]
        response_t, drift_t = transpose(response), transpose(drift)
        sigma_ff = multiply(response, response_t)
        sigma_fd = multiply(response, drift_t)
        sigma_dd = multiply(drift, drift_t)
        complement = combine(
            sigma_ff,
            multiply(multiply(sigma_fd, inverse(combine(
                eye(len(drift), strength**2), sigma_dd))), transpose(sigma_fd)), -1,
        )
        source_margin = combine(
            combine(eye(len(drift_t), strength**2), multiply(drift_t, drift)),
            multiply(response_t, response), -1,
        )
        source_verdict = is_psd(source_margin)
        feature_verdict = is_psd(combine(eye(len(response), strength**2), complement, -1))
        check(source_verdict == feature_verdict, "source and feature Schur equivalence")
        true_count += int(feature_verdict)
        false_count += int(not feature_verdict)

        b1 = combine(eye(len(drift_t), strength**2),
                     multiply(transpose(drift[:1]), drift[:1]))
        b2 = combine(b1, multiply(transpose(drift[1:]), drift[1:]))
        b1_inv = inverse(b1)
        row = drift[1:]
        cross = multiply(multiply(response, b1_inv), transpose(row))
        tail_inverse = inverse(combine(eye(1), multiply(multiply(row, b1_inv), transpose(row))))
        gain = multiply(multiply(cross, tail_inverse), transpose(cross))
        r1 = multiply(multiply(response, b1_inv), response_t)
        r2 = multiply(multiply(response, inverse(b2)), response_t)
        check(combine(r1, r2, -1) == gain, "drift block Woodbury update")
        check(is_psd(gain), "drift block subtracts PSD")
        check(complement == tuple(tuple(strength**2 * entry for entry in row)
                                  for row in r2), "exact normalized feature matrix")

        margin = combine(eye(len(response)), r2, -1)
        if margin[-1][-1] > 0:
            retained = tuple(tuple(row[:-1]) for row in margin[:-1])
            proposed_cross = tuple((row[-1],) for row in margin[:-1])
            cost = multiply(multiply(proposed_cross, ((1 / margin[-1][-1],),)),
                            transpose(proposed_cross))
            check(is_psd(margin) == is_psd(combine(retained, cost, -1)),
                  "exact tensor block extension")
    check(true_count > 0 and false_count > 0, "accepting and rejecting matrices")


def conditional_means(atoms, key, observable):
    sums = defaultdict(lambda: [F(0), F(0)])
    for probability, atom in atoms:
        block = sums[key(atom)]
        block[0] += probability
        block[1] += probability * observable(atom)
    return {k: value / probability for k, (probability, value) in sums.items()}


def average(atoms, observable):
    return sum(probability * observable(atom) for probability, atom in atoms)


def normalize(atoms):
    total = sum(weight for weight, _ in atoms)
    return [(weight / total, atom) for weight, atom in atoms]


def symmetry_checks():
    for tilt in (F(1), F(2), F(3)):
        for terminal in (F(1, 2), F(1), F(2)):
            atoms = []
            for x, y, orientation, obs in product((-1, 0, 1), (-1, 0, 1), (0, 1), (0, 1)):
                first, second = (x, y) if orientation == 0 else (y, x)
                hit_probability = F(3 + 2 * first + second, 7)
                likelihood = hit_probability if obs else 1 - hit_probability
                mass = tilt ** (x * y) * terminal ** (x + y) * likelihood
                atoms.append((mass, (x, y, orientation, obs)))
            atoms = normalize(atoms)
            tag = lambda atom: (atom[2], atom[3])
            signal = lambda atom: atom[0] + atom[1]
            shape_h = lambda atom: (abs(signal(atom)), *tag(atom))
            means = conditional_means(atoms, tag, signal)
            squares = conditional_means(atoms, tag, lambda atom: signal(atom)**2)
            total_mean = average(atoms, signal)
            q_values = {tag: squares[tag] - 2 * means[tag] * total_mean + total_mean**2
                        for tag in means}
            for obs in (0, 1):
                check(q_values[0, obs] == q_values[1, obs], "oriented terminal feature even")
            for values in product((-1, 0, 1), repeat=3):
                w = dict(zip((-1, 0, 1), values))
                source = lambda atom: F(w[atom[0]])
                even = lambda atom: F(w[atom[0]] + w[atom[1]], 2)
                mean = average(atoms, even)
                check(mean == average(atoms, source), "symmetric source mean")
                response = average(atoms, lambda atom: (source(atom) - mean) * q_values[tag(atom)])
                even_response = average(atoms, lambda atom: (even(atom) - mean) * q_values[tag(atom)])
                check(response == even_response, "joint posterior tensor response")
                joint_test = conditional_means(atoms, shape_h, even)
                test_variance = average(atoms, lambda atom: (joint_test[shape_h(atom)] - mean)**2)
                even_variance = average(atoms, lambda atom: (even(atom) - mean)**2)
                check(test_variance <= even_variance, "joint posterior symmetric variance price")


def forcing_checks():
    for a, p, g, h_extra, q, cost in product(
        (F(1, 10), F(1), F(7)), (F(0), F(1), F(4608)),
        (F(1, 2), F(1), F(11), F(10000)), (F(0), F(1)),
        (F(1, 1000), F(1, 2), F(2)), (F(0), F(3)),
    ):
        h = a + p / 2 + h_extra
        if g <= h:
            continue
        e = g - h
        force = cost * q
        derivative_bound = -(g + h - p) * e + force
        check(derivative_bound <= -2 * a * e - e**2 + force,
              "active set damping with quadratic term")
        check(derivative_bound / (2 * a + e) <= -e + force / (2 * a),
              "initial price logarithmic absorption")
        q_prime = g * q
        check(force <= cost * q_prime / a, "physical price charged via q derivative")

    for p, k, t in product((1, 2, 7, 4608), (F(1, 10), F(1), F(33)), (F(1, 2), F(1), F(2))):
        q = k * t ** (p + 1)
        g = (p + 1) * q / (t * (1 + q))
        derivative = (p + 1) * q * (p - q) / (t * t * (1 + q)**2)
        check(derivative + g * g - p * g / t == 0, "singular-start homogeneous controls")


def eigenpair_checks():
    states = tuple(product((-1, 1), repeat=2))
    for r in (F(1), F(2), F(3), F(8), F(87), F(1000)):
        epsilon = 1 / (1 + r)
        one_step = lambda a, b: (1 - epsilon) if a == b else epsilon
        eigenvalue = (1 - 2 * epsilon)**2
        for origin in states:
            readout = sum(one_step(origin[0], x[0]) * one_step(origin[1], x[1]) *
                          x[0] * x[1] for x in states)
            check(readout == eigenvalue * origin[0] * origin[1], "repeated-bit exact soft eigenvector")
        check(1 - eigenvalue == 4 * epsilon * (1 - epsilon), "repeated-bit physical loss")
    for u, q in product((F(1, 3), F(1), F(3), F(1000)), (F(0), F(1, 7), F(1, 3), F(1))):
        c = (u + 1 / u) / 2
        s = (u - 1 / u) / 2
        check((1 - (s / (c + q))**2) * (c + q) == 2 * q + (1 - q*q) / (c + q),
              "repeated-bit posterior variance numerator")


def main():
    schur_checks()
    symmetry_checks()
    forcing_checks()
    eigenpair_checks()
    print(json.dumps({"passed": sum(counts.values()), "checks": dict(counts),
                      "scope": "Exact Fraction arithmetic. No Wilson chain or floating-point integration."},
                     indent=2))


if __name__ == "__main__":
    main()
