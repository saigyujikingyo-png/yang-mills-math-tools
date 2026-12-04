#!/usr/bin/env python3
"""Exact finite controls for the conditional bridge comparison."""

import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path


def identity(size):
    return [[F(i == j) for j in range(size)] for i in range(size)]


def add(left, right):
    return [[x + y for x, y in zip(left_row, right_row)]
            for left_row, right_row in zip(left, right)]


def scaled(coefficient, matrix):
    return [[coefficient * entry for entry in row] for row in matrix]


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def inverse(matrix):
    size = len(matrix)
    rows = [row[:] + unit for row, unit in zip(matrix, identity(size))]
    for index in range(size):
        pivot = next(row for row in range(index, size) if rows[row][index])
        rows[index], rows[pivot] = rows[pivot], rows[index]
        rows[index] = [entry / rows[index][index] for entry in rows[index]]
        for row in range(size):
            if row != index:
                coeff = rows[row][index]
                rows[row] = [x - coeff * y for x, y in zip(rows[row], rows[index])]
    return [row[size:] for row in rows]


def determinant(matrix):
    size = len(matrix)
    total = F(0)
    for permutation in itertools.permutations(range(size)):
        inversions = sum(permutation[i] > permutation[j]
                         for i, j in itertools.combinations(range(size), 2))
        term = F((-1) ** inversions)
        for i, j in enumerate(permutation):
            term *= matrix[i][j]
        total += term
    return total


def is_psd(matrix):
    size = len(matrix)
    for length in range(1, size + 1):
        for indices in itertools.combinations(range(size), length):
            if determinant([[matrix[i][j] for j in indices] for i in indices]) < 0:
                return False
    return True


def k(b, value):
    return b * value / (1 + (b - 1) * value)


def matrix_k(b, matrix):
    denominator = add(identity(len(matrix)), scaled(b - 1, matrix))
    return scaled(b, multiply(matrix, inverse(denominator)))


def neighbor_laws(transfer):
    # Reversibility under the uniform measure makes the two conditional
    # one-sided laws the identical row of the physical transfer.
    return [[a * c for a in row for c in row] for row in transfer]


def background(laws):
    return [sum(col) / len(laws) for col in zip(*laws)]


def density_overlap(left, right, base):
    return sum(a * c / marginal for a, c, marginal in zip(left, right, base) if marginal)


def bridge_laplacian(weights):
    size = len(weights)
    return [[(sum(weights[i]) * (i == j) - weights[i][j]) / size
             for j in range(size)] for i in range(size)]


def bin_lower(left, right, base, bins):
    total = F(0)
    for indices in bins:
        # All tested laws are positive. An integer r upper-bounds the
        # square root of the largest divided by smallest likelihood ratio.
        ratios = [left[index] / right[index] for index in indices]
        spread = max(ratios) / min(ratios)
        r = 1
        while r * r < spread:
            r += 1
        attenuation = F(4 * r, (1 + r) ** 2)
        total += attenuation * sum(left[i] for i in indices) * sum(right[i] for i in indices) / sum(base[i] for i in indices)
    return total


def quadratic(matrix, vector):
    return sum(vector[i] * matrix[i][j] * vector[j]
               for i in range(len(vector)) for j in range(len(vector)))


def main():
    counts = {}
    rows = {}

    def check(group, condition):
        if not condition:
            raise AssertionError(f"{group} control {counts.get(group, 0) + 1} failed")
        counts[group] = counts.get(group, 0) + 1

    positive_rows = []
    slow_rows = []
    for b in range(2, 34):
        for slow in (False, True):
            lam = 1 - F(1, b ** (2 if slow else 1))
            transfer = [[(1 + lam) / 2, (1 - lam) / 2],
                        [(1 - lam) / 2, (1 + lam) / 2]]
            laws = neighbor_laws(transfer)
            base = background(laws)
            overlap = density_overlap(laws[0], laws[1], base)
            expected = (1 - lam * lam) / (1 + lam * lam)
            check("bridge identity and binary law", overlap == expected)
            check("bridge identity and binary law",
                  all(laws[0][i] == laws[1][i] == base[i] for i in (1, 2)))
            lower = bin_lower(laws[0], laws[1], base, [(1, 2)])
            check("rare ambiguity bin", lower == (1 - lam * lam) / 2 and lower <= overlap)
            physical = 1 - lam ** b
            check("bridge identity and binary law", physical >= k(b, overlap))
            if slow:
                check("vanishing slow scale", physical <= F(1, b))
                check("vanishing slow scale", b * overlap <= F(2, b))
                if b in (2, 16, 32):
                    slow_rows.append((b, str(b * overlap)))
            else:
                global_affinity_squared = (1 - lam * lam) ** 2
                check("rare ambiguity bin", b * lower >= F(3, 4))
                check("rare ambiguity bin", k(b, lower) >= F(3, 7))
                check("rare ambiguity bin", b * global_affinity_squared <= F(4, b))
                if b in (2, 16, 32):
                    positive_rows.append((b, str(b * lower), str(b * global_affinity_squared)))

    # An unpenalized single coarse bin always gives 1 and can be false.
    opposite_laws = [[F(7, 8), F(1, 8)], [F(1, 8), F(7, 8)]]
    opposite_base = background(opposite_laws)
    opposite_overlap = density_overlap(*opposite_laws, opposite_base)
    check("finite bin likelihood penalties", opposite_overlap == F(7, 16) < 1)
    check("finite bin likelihood penalties",
          bin_lower(*opposite_laws, opposite_base, [(0, 1)]) == opposite_overlap)

    transfer = [[F(3, 4), F(1, 8), F(1, 8)],
                [F(1, 8), F(5, 8), F(1, 4)],
                [F(1, 8), F(1, 4), F(5, 8)]]
    laws = neighbor_laws(transfer)
    base = background(laws)
    overlap = [[density_overlap(first, second, base) for second in laws] for first in laws]
    laplacian = bridge_laplacian(overlap)
    bins = [[(0, 1, 2), (3, 4, 5), (6, 7, 8)],
            [(0, 4, 8), (1, 2, 3, 5, 6, 7)],
            [(0, 4), (1, 2, 5)], [(index,) for index in range(9)]]
    for i, j in itertools.combinations(range(3), 2):
        for partition in bins:
            lower = bin_lower(laws[i], laws[j], base, partition)
            check("finite bin likelihood penalties", 0 <= lower <= overlap[i][j])
    for vector in itertools.product((-1, 0, 1), repeat=3):
        direct = F(0)
        for index, marginal in enumerate(base):
            probs = [laws[i][index] / (3 * marginal) for i in range(3)]
            mean = sum(p * value for p, value in zip(probs, vector))
            direct += marginal * (sum(p * value * value for p, value in zip(probs, vector)) - mean * mean)
        check("bridge identity and binary law", direct == quadratic(laplacian, vector) / 3)

    weight = [[F(0), F(1), F(1, 3)],
              [F(1), F(0), F(0)],
              [F(1, 3), F(0), F(0)]]
    pair_operator = bridge_laplacian(weight)
    check("noncommuting matrix comparison",
          multiply(laplacian, pair_operator) != multiply(pair_operator, laplacian))
    check("noncommuting matrix comparison", is_psd(laplacian) and is_psd(pair_operator))
    for b in range(2, 14):
        t = F(1, 3 * b)
        power = identity(3)
        for _ in range(b):
            power = multiply(power, transfer)
        physical_loss = add(identity(3), scaled(-1, power))
        mutual_bound = matrix_k(b, laplacian)
        bridge_weight = scaled(k(b, t), pair_operator)
        check("noncommuting matrix comparison", is_psd(add(laplacian, scaled(-t, pair_operator))))
        check("noncommuting matrix comparison", is_psd(add(mutual_bound, scaled(-1, bridge_weight))))
        check("noncommuting matrix comparison", is_psd(add(physical_loss, scaled(-1, mutual_bound))))

    # Squared root densities and affinities remain rational.
    for denom in range(2, 22):
        t = F(1, denom)
        r = (1 - t * t) / (1 + t * t)
        for root_m, root_n in [(F(1), F(1)), (F(3, 5), F(4, 5)), (F(1), F(5, 4))]:
            central_distance_sq = (root_m - root_n) ** 2 + 2 * root_m * root_n * (1 - r)
            for repeats in (2, 3, 5):
                joint_distance_sq = (root_m - root_n) ** 2 + 2 * root_m * root_n * (1 - r ** repeats)
                check("conditional replication Hellinger", central_distance_sq <= joint_distance_sq)
                check("conditional replication Hellinger", joint_distance_sq <= repeats * central_distance_sq)
                if root_m == root_n and repeats == 2:
                    check("conditional replication Hellinger", joint_distance_sq / central_distance_sq == 1 + r)

    # A three-state line permits a two-jump comparison, even though near
    # pairs omit the separated endpoints.
    near = [[F(1), F(1), F(0)], [F(1), F(1), F(1)], [F(0), F(1), F(1)]]
    a = F(1, 3)
    shared = [[F(F(sum(near[i][k] * near[j][k] for k in range(3)), 3) >= a)
               for j in range(3)] for i in range(3)]
    check("two jump common intermediate", shared[0][2] == 1 and near[0][2] == 0)
    check("two jump common intermediate",
          is_psd(add(scaled(4 / a, bridge_laplacian(near)), scaled(-1, bridge_laplacian(shared)))))

    rows["positive_scale"] = positive_rows
    rows["vanishing_scale"] = slow_rows
    rows["matrix_overlap_0_1"] = str(overlap[0][1])
    return {"scope": "finite rational controls; no Wilson samples", "counts": counts,
            "total": sum(counts.values()), "selected_values": rows}


if __name__ == "__main__":
    output = json.dumps(main(), indent=2, sort_keys=True) + "\n"
    result_file = Path(__file__).with_name("results.json")
    if sys.argv[1:] == ["--record"]:
        result_file.write_text(output)
    elif sys.argv[1:]:
        raise SystemExit("usage: check.py [--record]")
    elif output != result_file.read_text():
        raise SystemExit("exact replay differs from results.json")
    else:
        print(output, end="")
