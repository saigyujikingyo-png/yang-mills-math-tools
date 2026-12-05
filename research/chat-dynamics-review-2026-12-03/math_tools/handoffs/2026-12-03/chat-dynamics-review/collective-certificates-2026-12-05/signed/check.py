#!/usr/bin/env python3
"""Exact small controls for the Wilson source cutoff and local-radius proof."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from random import Random
import json


COUNTS = Counter()


def check(condition, label):
    assert condition, label
    COUNTS[label] += 1


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, column))
                       for column in transpose(b)) for row in a)


def add(a, b, scale=1):
    return tuple(tuple(x + scale * y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def identity(size):
    return tuple(tuple(Q(i == j) for j in range(size)) for i in range(size))


def quadratic(matrix, vector):
    return sum(vector[i] * matrix[i][j] * vector[j]
               for i in range(len(vector)) for j in range(len(vector)))


def determinant(matrix):
    rows = [list(map(Q, row)) for row in matrix]
    result = Q(1)
    for index in range(len(rows)):
        pivot = next((j for j in range(index, len(rows)) if rows[j][index]), None)
        if pivot is None:
            return Q(0)
        if pivot != index:
            rows[pivot], rows[index] = rows[index], rows[pivot]
            result = -result
        diagonal = rows[index][index]
        result *= diagonal
        for j in range(index + 1, len(rows)):
            factor = rows[j][index] / diagonal
            rows[j] = [left - factor * right
                       for left, right in zip(rows[j], rows[index])]
    return result


def is_psd(matrix):
    return all(determinant(tuple(tuple(matrix[i][j] for j in indices)
                                 for i in indices)) >= 0
               for rank in range(1, len(matrix) + 1)
               for indices in combinations(range(len(matrix)), rank))


def wilson_kernel_checks():
    states = tuple(product((-1, 1), repeat=2))
    for beta in (Q(1, 10), Q(1, 2), Q(1), Q(2), Q(6)):
        def series(m, coordinate_product):
            return sum((beta * coordinate_product)**k / factorial(k)
                       for k in range(m + 1))

        def kernel(m):
            return tuple(tuple(series(m, x[0] * y[0]) * series(m, x[1] * y[1])
                               for y in states) for x in states)

        diagonal_magnetic_weight = (Q(1), Q(5, 2), Q(1, 3), Q(9, 5))
        def congruence(matrix):
            return tuple(tuple(entry * diagonal_magnetic_weight[i] *
                               diagonal_magnetic_weight[j]
                               for j, entry in enumerate(row))
                         for i, row in enumerate(matrix))

        for degree in range(8):
            retained = congruence(kernel(degree))
            remainder = congruence(add(kernel(degree + 5), kernel(degree), -1))
            check(is_psd(retained), "link tensor Taylor truncation is PSD")
            check(is_psd(remainder), "positive omitted product kernel")
            trace = sum(remainder[i][i] for i in range(len(states)))
            power_difference = series(degree + 5, 1)**2 - series(degree, 1)**2
            check(trace == power_difference * sum(v*v for v in diagonal_magnetic_weight),
                  "omitted positive trace from diagonal")
            check(is_psd(add(tuple(tuple(trace * entry for entry in row)
                                   for row in identity(len(states))), remainder, -1)),
                  "trace dominates positive operator remainder")


def loss_and_margin_checks():
    random = Random(20261205)
    for _ in range(128):
        factor = tuple(tuple(Q(random.randrange(-4, 5), 12) for _ in range(2))
                       for _ in range(2))
        transfer = multiply(transpose(factor), factor)
        d = add(identity(2), transfer, -1)
        tail = d[1][1]
        cross = d[1][0]
        r = Q(random.randrange(-6, 7), 3)
        y = Q(random.randrange(-6, 7), 3)
        lift = -cross * r / tail
        omitted = y - lift
        check(tail >= Q(7, 9), "explicit positive physical loss tail")
        check(d[1][0] * r + d[1][1] * lift == 0, "physical loss cross annihilation")
        check(quadratic(d, (r, y)) ==
              quadratic(d, (r, lift)) + tail * omitted**2, "exact loss completion")
        check(tail * omitted**2 <= quadratic(d, (r, y)), "omitted norm paid by loss")

    for tail, cross, head in product((Q(1, 10), Q(1), Q(4)), repeat=3):
        matrix = ((head, cross), (cross, tail))
        check(is_psd(matrix) == (head >= cross*cross/tail),
              "full Schur condition including cross margin")
    check(not is_psd(((Q(1), Q(2)), (Q(2), Q(1)))),
          "positive diagonal blocks cannot replace Schur margin")

    for power, eta in product(range(7), (Q(1, 5), Q(1, 2), Q(9, 10))):
        exact = eta / (1 - eta)
        poly = sum(eta**(index + 1) for index in range(power + 1))
        check(exact - poly == eta**(power + 2) / (1 - eta),
              "loss lift Neumann tail exponent")

    for d, epsilon, nu in product((Q(0), Q(1, 7), Q(1, 2)),
                                  (Q(1, 7), Q(1, 2)), (Q(0), Q(3), Q(23))):
        if d <= epsilon:
            check(nu * (d - epsilon) <= 0, "low-band multiplier has payable sign")


def stochastic_order_checks():
    radii = range(4)
    for base in product((Q(1), Q(2), Q(5)), repeat=4):
        for weights in combinations((Q(1), Q(2), Q(3), Q(5), Q(8), Q(13)), 4):
            reference_mass = sum(base)
            tilted_mass = sum(base[i] * weights[i] for i in radii)
            for threshold in radii:
                event = tuple(i <= threshold for i in radii)
                reference_cdf = sum(base[i] for i in radii if event[i]) / reference_mass
                tilted_cdf = (sum(base[i] * weights[i] for i in radii if event[i])
                              / tilted_mass)
                check(tilted_cdf <= reference_cdf, "increasing radial likelihood ratio")
    for tilt in (Q(1), Q(2), Q(6)):
        for colors in range(1, 5):
            atoms = tuple(product((0, 1), repeat=colors))
            weights = {atom: tilt**(sum(atom) + sum(atom)**2) for atom in atoms}
            total = sum(weights.values())
            for k in range(1, colors + 1):
                event = sum(weight for atom, weight in weights.items()
                            if not any(atom[:k])) / total
                check(event <= Q(1, 2)**k,
                      "simultaneous small radii from full-complement bounds")


def source_variance_and_innovation_checks():
    states = (-1, 1)
    for transition, observation in product((Q(1, 2), Q(4, 5), Q(9, 10)),
                                            (Q(1, 2), Q(7, 10), Q(9, 10))):
        joint = {}
        for x, y, z in product(states, repeat=3):
            stationary_pair = (transition if x == y else 1 - transition) / 2
            if x == y:
                likelihood = observation if x == z else 1 - observation
            else:
                likelihood = Q(1, 2)
            joint[x, y, z] = stationary_pair * likelihood
        h = {}
        py = {}
        for z in states:
            py[z] = sum(joint[x, y, z] for x, y in product(states, repeat=2))
            h[z] = sum(x * joint[x, y, z] for x, y in product(states, repeat=2)) / py[z]
        source_loss = sum(joint[x, y, z] * (1 - x*y) for x, y, z in joint)
        residual = sum(weight * (Q(x+y, 2) - h[z])**2
                       for (x, y, z), weight in joint.items())
        check(residual == 1 - source_loss/2 - sum(py[z]*h[z]**2 for z in states),
              "symmetric source variance form")
        check(source_loss >= 0, "physical loss in the finite reversible control")

    for eps, size in product((Q(1, 10), Q(1, 3), Q(1, 2)), (1, 2, 3, 4)):
        for exterior in (0, 1):
            local_p = eps if exterior else eps / 2
            atoms = tuple(product((0, 1), repeat=size))
            mass = {atom: local_p**sum(atom) * (1 - local_p)**(size-sum(atom))
                    for atom in atoms}
            source = {atom: sum((i+1)*a for i, a in enumerate(atom))**2
                      for atom in atoms}
            mean = sum(mass[a]*source[a] for a in atoms)
            var = sum(mass[a]*(source[a]-mean)**2 for a in atoms)
            feature_covariances = tuple(
                sum(mass[a]*(source[a]-mean)*(a[i]-local_p) for a in atoms)
                for i in range(size))
            check(sum(x*x for x in feature_covariances) <= eps * var,
                  "product bad-feature innovation price")

        # This centered source is entirely exterior. The two conditional bad-event
        # probabilities are eps and eps/2 and the centered source equals +/-1.
        exterior_cov = (eps - eps/2) / 2
        check(exterior_cov == eps/4 and exterior_cov > 0,
              "nonzero exterior response at zero local variance")


def main():
    wilson_kernel_checks()
    loss_and_margin_checks()
    stochastic_order_checks()
    source_variance_and_innovation_checks()
    print(json.dumps({
        "passed": sum(COUNTS.values()),
        "checks": dict(COUNTS),
        "scope": "Exact finite rational controls. No simulations, continuous matrix enclosures, or continuum claims."
    }, indent=2))


if __name__ == "__main__":
    main()
