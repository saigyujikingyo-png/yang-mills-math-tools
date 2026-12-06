#!/usr/bin/env python3
"""Exact finite controls. Print a JSON result to stdout using the standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


counts = Counter()


def require(group, condition):
    if not condition:
        raise AssertionError(f"{group}: check {counts[group] + 1} failed")
    counts[group] += 1


def diag(*values):
    return [[F(value) if i == j else F(0) for j in range(len(values))]
            for i, value in enumerate(values)]


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def multiply(left, right):
    columns = transpose(right)
    return [[sum(x * y for x, y in zip(row, column)) for column in columns]
            for row in left]


def add(left, right):
    return [[x + y for x, y in zip(left_row, right_row)]
            for left_row, right_row in zip(left, right)]


def scale(coefficient, matrix):
    return [[coefficient * value for value in row] for row in matrix]


def subtract(left, right):
    return add(left, scale(-1, right))


def compress(matrix, frame):
    return multiply(transpose(frame), multiply(matrix, frame))


def positive2(matrix):
    (a, b), (c, d) = matrix
    return b == c and a >= 0 and d >= 0 and a * d >= b * c


def inverse2(matrix):
    (a, b), (c, d) = matrix
    determinant = a * d - b * c
    return scale(1 / determinant, [[d, -b], [-c, a]])


def dec(value, places=9):
    """Truncate for compact display. Comparisons use the original exact value."""
    scale_factor = 10 ** places
    whole = (value.numerator * scale_factor) // value.denominator
    return f"{whole // scale_factor}.{whole % scale_factor:0{places}d}"


def tridiagonal_solve(diagonal, rhs):
    """Solve the Dirichlet tridiagonal system with both off-diagonals equal to -1."""
    pivots = [diagonal]
    values = [rhs[0]]
    for value in rhs[1:]:
        pivots.append(diagonal - 1 / pivots[-1])
        values.append(value + values[-1] / pivots[-2])
    solution = [values[-1] / pivots[-1]]
    for pivot, value in zip(reversed(pivots[:-1]), reversed(values[:-1])):
        solution.append((value + solution[-1]) / pivot)
    return list(reversed(solution))


def dirichlet_apply(diagonal, vector):
    left_neighbors = [0] + vector[:-1]
    right_neighbors = vector[1:] + [0]
    return [diagonal * value - left - right
            for value, left, right in zip(vector, left_neighbors, right_neighbors)]


def gaussian_controls():
    rows = []
    for dimension, radius in product((1, 3), (4, 8, 16, 24)):
        q = F(radius, radius + 1)
        mass2 = q + 1 / q - 2
        normalization = 1 / q - q
        center = radius - 1
        vector = [F(j == center) for j in range(2 * radius - 1)]
        full_loss = normalization * tridiagonal_solve(mass2 + 2, vector)[center]
        require("gaussian_bridge", full_loss == (1 - q ** (2 * radius)) / (1 + q ** (2 * radius)))
        loss = F(0)
        one_step = F(0)
        for step in range(1, radius + 1):
            column_inverse = tridiagonal_solve(mass2 + 2 + 2 * dimension, vector)
            loss += normalization * column_inverse[center] / 2
            if step == 1:
                one_step = loss
            require("gaussian_scan_bound", 0 <= loss <= full_loss)
            require("gaussian_scan_bound", dimension * loss ** 2 <= step * normalization ** 2)
            precision_times_vector = dirichlet_apply(mass2 + 2, column_inverse)
            vector = [value - transformed / 2
                      for value, transformed in zip(vector, precision_times_vector)]
        require("gaussian_one_step", normalization / (2 * (2 * dimension + mass2 + 4)) <= one_step)
        require("gaussian_one_step", one_step <= normalization / (2 * (2 * dimension + mass2)))
        priced = F(dimension, dimension + 1) * one_step
        require("gaussian_physical_buffer", priced <= 1 - q ** 2)
        require("gaussian_physical_buffer", 1 - q ** (2 * radius) >= 1 - (1 - priced) ** radius)
        rows.append({"d": dimension, "R": radius, "q": str(q), "T_R_truncated": dec(loss),
                     "V_truncated": dec(full_loss),
                     "T_1_over_1_minus_q_truncated": dec(one_step / (1 - q))})
    return rows


def matrix_buffer_controls():
    cases = [
        ((F(1), F(4, 5), F(1, 2)), [[F(0), F(0)], [F(2), F(1)], [F(1), F(-1)]],
         scale(F(1, 9), [[0, 0, 0], [0, 2, 1], [0, 1, 2]]), F(1, 10)),
        ((F(1), F(3, 4), F(3, 4)), [[F(0), F(0)], [F(1), F(1)], [F(2), F(-1)]],
         diag(0, F(7, 16), F(7, 16)), F(7, 16)),
        ((F(1), F(1, 2), F(0)), [[F(0), F(0)], [F(1), F(1)], [F(0), F(1)]],
         diag(0, F(3, 4), F(1)), F(3, 4)),
    ]
    for case, (eigenvalues, frame, priced, rho) in enumerate(cases):
        transfer = diag(*eigenvalues)
        adjacent_loss = diag(*(1 - eigenvalue ** 2 for eigenvalue in eigenvalues))
        if case == 0:
            require("noncommuting_price", multiply(priced, transfer) != multiply(transfer, priced))
        for n in range(6):
            frames = [multiply(diag(*(eigenvalue ** j for eigenvalue in eigenvalues)), frame)
                      for j in range(n + 2)]
            grams = [compress(diag(1, 1, 1), current) for current in frames]
            innovation = compress(priced, frames[n])
            require("matrix_guard", positive2(subtract(compress(adjacent_loss, frames[n]), innovation)))
            require("matrix_guard", positive2(subtract(innovation, scale(rho, grams[n]))))
            for start in range(n + 2):
                for length in range(n + 2 - start):
                    bound = scale((1 - rho) ** length, grams[start])
                    require("matrix_buffer", positive2(subtract(bound, grams[start + length])))
                    if case == 1:
                        require("matrix_sharpness", bound == grams[start + length])
            if n > 0:
                sandwich = scale(n + 1, innovation)
                require("physical_sandwich", positive2(subtract(subtract(grams[0], grams[n + 1]), sandwich)))
    return len(cases)


def two_moment_controls():
    vector = (F(1), F(2), F(3))
    householder = subtract(diag(1, 1, 1), [[x * y / 7 for y in vector] for x in vector])
    frame = [row[:2] for row in householder]
    priced_eigenvalues = (F(1, 3), F(2, 3), F(0))
    first = compress(diag(*priced_eigenvalues), frame)
    second = compress(diag(*(value ** 2 for value in priced_eigenvalues)), frame)
    require("two_moment_sharp", multiply(first, second) != multiply(second, first))
    require("two_moment_sharp", positive2(subtract(second, multiply(first, first))))
    for r in range(1, 9):
        rational = diag(*(r * x / (1 + (r - 1) * x) for x in priced_eigenvalues))
        denominator = add(first, scale(r - 1, second))
        lower = scale(r, multiply(first, multiply(inverse2(denominator), first)))
        require("two_moment_sharp", compress(rational, frame) == lower)
    return {"A": [[str(x) for x in row] for row in first], "B": [[str(x) for x in row] for row in second]}


def boundaries():
    summaries = {"unbuffered_jensen": [], "diagonal_cutoff": []}
    for r in (4, 8, 16, 32, 64):
        a = F(1, r)
        slow = 1 - a ** 2
        fast = F(1, 2)
        c = 1 - fast ** 2
        first = c * a
        full_rational = a * r * c / (1 + (r - 1) * c)
        compressed_rational = r * first / (1 + (r - 1) * first)
        loss = (1 - a) * (1 - slow ** (2 * r)) + a * (1 - fast ** (2 * r))
        require("jensen_direction", full_rational < compressed_rational)
        require("jensen_direction", loss <= 3 * a)
        require("jensen_direction", compressed_rational >= F(3, 7))
        require("jensen_direction", c <= 1 - (slow * fast) ** 2)
        summaries["unbuffered_jensen"].append({"a": str(a), "loss_truncated": dec(loss),
                                               "invalid_bound_truncated": dec(compressed_rational)})

        fast = 1 - a
        n = 3 * r
        epsilon = a ** 2 * (fast / slow) ** (2 * n)
        fast_share = (1 - epsilon) / (1 - epsilon + a ** 2)
        require("vanishing_slow_overlap", epsilon > 0 and slow > fast)
        require("vanishing_slow_overlap", fast_share >= 1 - a ** 2)
        require("vanishing_slow_overlap", a <= 1 - fast ** 2 and a <= 1 - (fast * slow) ** 2)
        require("vanishing_slow_overlap", 1 - slow ** 2 < a / 2)
        summaries["diagonal_cutoff"].append({"a": str(a), "N": n, "relative_innovation_over_a_truncated": dec(fast_share),
                                             "visible_endpoint_squared": str(slow ** 2)})

    gram = diag(2, 2)
    innovation = [[F(1, 8), F(1, 8)], [F(1, 8), F(1, 8)]]
    require("cancellation", all(innovation[j][j] / gram[j][j] == F(1, 16) for j in range(2)))
    require("cancellation", not positive2(subtract(innovation, scale(F(1, 16), gram))))
    require("cancellation", compress(innovation, [[1], [-1]]) == [[0]])

    p, q = F(99, 100), F(1, 2)
    rho = F(3, 8)
    require("no_future_extrapolation", ((1 - q ** 2) / 2) == rho)
    require("no_future_extrapolation", (p ** 4 + q ** 4) / 2 > (1 - rho) ** 2)
    return summaries


def weighted_action_controls():
    for hold, first, second in product((F(1, 2), F(3, 4), F(7, 8)), (-3, -1, 0, 2), (-2, 0, 1, 3)):
        weights = (first, second)
        pair = [[(hold if x == y else 1 - hold) / 2 for y in range(2)] for x in range(2)]
        adjacent_change = sum(pair[x][y] * (weights[x] - weights[y]) ** 2
                              for x, y in product(range(2), repeat=2))
        for left, middle, right in product((0, 1, 2), repeat=3):
            defect = [[left, middle], [middle, right]]
            source_weight = sum(pair[x][y] * defect[x][y] * weights[x] ** 2
                                for x, y in product(range(2), repeat=2))
            product_weight = sum(pair[x][y] * defect[x][y] * abs(weights[x] * weights[y])
                                 for x, y in product(range(2), repeat=2))
            correction = sum(pair[x][y] * defect[x][y] * (abs(weights[x]) - abs(weights[y])) ** 2
                             for x, y in product(range(2), repeat=2)) / 2
            require("symmetric_electric", source_weight == product_weight + correction)
            require("symmetric_electric", source_weight <= product_weight + adjacent_change)
            distant_weight = sum(pair[x][y] * (2 * pair[y][z]) * defect[y][z] * weights[x] ** 2
                                 for x, y, z in product(range(2), repeat=3))
            require("weighted_shift", distant_weight <= 2 * source_weight + 4 * adjacent_change)


def main():
    report = {
        "gaussian": gaussian_controls(),
        "physical_buffer_matrix_cases": matrix_buffer_controls(),
        "two_moment_simultaneous_equality": two_moment_controls(),
        "boundaries": boundaries(),
    }
    weighted_action_controls()
    report["checks"] = dict(sorted(counts.items()))
    report["total_checks"] = sum(counts.values())
    report["failures"] = 0
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
