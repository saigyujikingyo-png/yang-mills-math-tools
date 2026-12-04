#!/usr/bin/env python3
"""Deterministic exact certificates for REVIEW.md. Python standard library only."""
import itertools as it
import json
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

SIGNS = (-1, 1)
CHECKS = 0


def require(condition, label):
    global CHECKS
    CHECKS += 1
    if not condition:
        raise AssertionError(label)


def conditional_variance(rows):
    mass = sum(p for p, value in rows)
    first = sum(p * value for p, value in rows)
    return sum(p * value * value for p, value in rows) - first * first / mass


def covariance_matrix(rows):
    mass = sum(p for p, values in rows)
    first = [sum(p * values[i] for p, values in rows) for i in range(2)]
    return [
        [
            sum(p * values[i] * values[j] for p, values in rows)
            - first[i] * first[j] / mass
            for j in range(2)
        ]
        for i in range(2)
    ]


def scale(matrix, coefficient):
    return [[coefficient * entry for entry in row] for row in matrix]


def add(left, right):
    return [[left[i][j] + right[i][j] for j in range(2)] for i in range(2)]


def subtract(left, right):
    return add(left, scale(right, -1))


def psd(matrix):
    return (
        matrix[0][1] == matrix[1][0]
        and matrix[0][0] >= 0
        and matrix[1][1] >= 0
        and matrix[0][0] * matrix[1][1] >= matrix[0][1] ** 2
    )


def serial(value):
    if isinstance(value, Q):
        return {"exact": str(value), "decimal": float(value)}
    if isinstance(value, dict):
        return {key: serial(entry) for key, entry in value.items()}
    if isinstance(value, (tuple, list)):
        return [serial(entry) for entry in value]
    return value


def sparse_defect_model(q, check_gram=False):
    t0 = 1 - q**2
    epsilon = q**3
    states = list(it.product((-1, 0, 1), SIGNS))
    pi = {x: q / 2 if x[0] == 0 else (1 - q) / 4 for x in states}
    h = {x: Q(x[1], 2) if x[0] == 0 else t0 * x[0] for x in states}
    variance = (1 - q) * t0**2 + q / 4
    eigenvalue = (1 - epsilon) * variance + epsilon
    pair = {
        (x, y): pi[x] * ((1 - epsilon) * pi[y] * (1 + h[x] * h[y]) + epsilon * (x == y))
        for x, y in it.product(states, repeat=2)
    }
    by_labels = defaultdict(list)
    by_labels_future = defaultdict(list)
    for (x, y), mass in pair.items():
        require(mass > 0 and mass == pair[y, x], "strictly positive symmetric two-time law")
        by_labels[x[0], y[0]].append((mass, x[1], y[1], h[x]))
        by_labels_future[x[0], y].append((mass, h[x]))
    for x in states:
        require(sum(pair[x, y] for y in states) == pi[x], "stationary marginal")
        require(sum(pair[x, y] * h[y] for y in states) == pi[x] * eigenvalue * h[x], "eigenvalue")
        require(
            sum(pair[x, y] for y in states if x[0] == 0 or y[0] == 0) / pi[x]
            == ((1 - epsilon) * q if x[0] else 1),
            "true source-conditional bad probability",
        )
    require(sum(pi[x] * h[x] for x in states) == 0, "vacuum orthogonality")
    require(sum(pi[x] * h[x] ** 2 for x in states) == variance, "central Gram")
    require(sum(pi[x] * h[x] for x in states if x[0] == 0) == 0, "no off-diagonal occupancy")
    require(sum(pi[x] * h[x] ** 2 for x in states if x[0] == 0) / variance <= q, "compressed mask")
    maximal_corr_squared = Q(0)
    pair_innovation = Q(0)
    good_innovation = Q(0)
    for (label_x, label_y), rows in by_labels.items():
        signs = covariance_matrix([(mass, (sign_x, sign_y)) for mass, sign_x, sign_y, _ in rows])
        rho_squared = signs[0][1] ** 2 / (signs[0][0] * signs[1][1])
        require(rho_squared <= Q(1, 9), "pair price at least eight ninths")
        maximal_corr_squared = max(maximal_corr_squared, rho_squared)
        innovation = conditional_variance([(mass, value) for mass, _, _, value in rows])
        pair_innovation += innovation
        if label_x and label_y:
            good_innovation += innovation
    one_arm = sum(conditional_variance(rows) for rows in by_labels_future.values())
    full_innovation = variance * (1 - eigenvalue**2)
    a_mass = (1 - epsilon) * q * (1 - q)
    b_mass = (1 - epsilon) * q**2 + epsilon * q
    bb_rho = ((1 - epsilon) * q / 4 + epsilon) / ((1 - epsilon) * q + epsilon)
    require(pair_innovation == (a_mass * (1 - t0**2 / 4) + b_mass) / 4, "pair-release formula")
    require(one_arm == (a_mass * (1 - t0**2 / 4) + b_mass * (1 - bb_rho**2)) / 4, "one-arm formula")
    require(good_innovation == 0 and one_arm > 0, "complete bad localization")
    require(full_innovation >= one_arm >= Q(8, 9) * pair_innovation, "true one-arm comparisons")
    require(pair_innovation / variance >= q / 8, "pair release physically scaled")

    result = {
        "a": q,
        "target_eigenvalue": eigenvalue,
        "D2_over_a": full_innovation / variance / q,
        "pair_innovation_over_a": pair_innovation / variance / q,
        "actual_conditional_one_arm_over_a": one_arm / variance / q,
        "good_innovation_over_a": good_innovation,
        "smallest_pair_price": 1 - maximal_corr_squared,
        "bad_occupancy_upper_all_low_band": (1 - epsilon) * q + (1 - (1 - epsilon) * q) * q,
    }
    if not check_gram:
        return result

    gram_rows = []
    gram_by_exterior = defaultdict(list)
    for x1, x2 in it.product(states, repeat=2):
        values = (h[x1], h[x1] + h[x2])
        gram_rows.append((pi[x1] * pi[x2], values))
        for y1, y2 in it.product(states, repeat=2):
            labels = (x1[0], y1[0], x2[0], y2[0])
            gram_by_exterior[labels].append((pair[x1, y1] * pair[x2, y2], values))
    gram = covariance_matrix(gram_rows)
    release_gram = [[Q(0), Q(0)], [Q(0), Q(0)]]
    for rows in gram_by_exterior.values():
        release_gram = add(release_gram, covariance_matrix(rows))
    require(gram == scale([[1, 1], [1, 2]], variance), "nonorthogonal Gram enumerated")
    require(release_gram == scale(gram, pair_innovation / variance), "complete release Gram enumerated")
    result["gram"] = gram
    result["pair_release_gram"] = release_gram
    result["good_innovation_gram"] = [[0, 0], [0, 0]]
    return result


def high_order_model(q, k):
    t0 = 1 - q**2 / k
    t1 = 1 - Q(1, 2 * k)
    p01 = q / (2 * (1 - q))
    transition = [[1 - p01, p01], [Q(1, 2), Q(1, 2)]]
    mu = [1 - q, q]
    require(mu[0] * transition[0][1] == mu[1] * transition[1][0], "erasure detailed balance")
    require(transition[0][0] / 2 - p01 / 2 > 0, "erasure transition positive spectrum")
    diagonal = [t0**k, t1**k]
    block = [[diagonal[i] * transition[i][j] * diagonal[j] for j in range(2)] for i in range(2)]
    weighted_block = [[mu[i] * block[i][j] for j in range(2)] for i in range(2)]
    require(psd(weighted_block), "true parity block positive")
    require(psd(subtract([[mu[0], 0], [0, mu[1]]], weighted_block)), "parity block at most one")
    require(block[0][0] >= max(1 - 2 * q, Q(35, 48)), "physical low-band lower")
    lower_ratio = block[1][0] / (1 - block[1][1])
    upper_ratio = block[1][0] / (block[0][0] - block[1][1])
    require(lower_ratio >= Q(15, 64) and upper_ratio <= Q(24, 11), "normalized eigenvector ratio")
    norm_weight_lower = lower_ratio**2 / ((1 - q) + q * lower_ratio**2)
    require(norm_weight_lower >= Q(1, 64), "erasure amplitude after full Gram normalization")
    require(t1 ** (4 * k) <= Q(1, 4), "order-k cumulative price uniformly large")
    if k <= 4:
        vectors = list(it.product(SIGNS, repeat=k))
        second = [[Q(0), Q(0)], [Q(0), Q(0)]]
        pair_rho = t1**2
        for x, y in it.product(vectors, repeat=2):
            probability = Q(1)
            for xi, yi in zip(x, y):
                probability *= (1 + pair_rho * xi * yi) / 4
            second[0][0] += probability
            second[0][1] += probability * product(x)
            second[1][0] += probability * product(y)
            second[1][1] += probability * product(x) * product(y)
        require(second == [[1, 0], [0, pair_rho**k]], "full parity sector of genuine conditional pairs")
        for mask in it.product((0, 1), repeat=k):
            inner = sum(product(x) * product(x[i] for i in range(k) if mask[i]) for x in vectors)
            require(inner == (2**k if all(mask) else 0), "no lower ANOVA component on double erasure")
    return {
        "a": q,
        "columns": k,
        "double_erasure_probability": q / 2,
        "parity_eigenvalue_lower": block[0][0],
        "normalized_bad_amplitude_squared_lower": norm_weight_lower,
        "cumulative_exp_minus_price": t1 ** (4 * k),
        "high_price_mass_over_a_lower": norm_weight_lower / 2,
        "good_innovation": 0,
    }


def product(values):
    total = 1
    for value in values:
        total *= value
    return total


def mask_matrix_control():
    prices = (Q(1, 13), Q(2, 11), Q(5, 9))
    vectors = list(it.product(SIGNS, repeat=3))
    coefficients = {
        (0,): (2, 1), (1,): (-1, 1), (2,): (0, 2),
        (0, 2): (1, -1), (1, 2): (2, 1), (0, 1, 2): (1, 0),
    }

    def table(x):
        return [sum(vector[j] * product(x[i] for i in subset) for subset, vector in coefficients.items()) for j in range(2)]

    sectors = {subset: [[vector[i] * vector[j] for j in range(2)] for i in range(2)] for subset, vector in coefficients.items()}
    gram = covariance_matrix([(Q(1, 8), table(x)) for x in vectors])
    require(gram[0][1] != 0 and psd(gram), "control uses full nonorthogonal normalization")
    rows = []
    for s in (1, 2, 4):
        retain = [(1 - c) ** s for c in prices]
        masked = [[0, 0], [0, 0]]
        for x, y in it.product(vectors, repeat=2):
            probability = product((1 + retain[i] * x[i] * y[i]) / 4 for i in range(3))
            difference = [u - v for u, v in zip(table(x), table(y))]
            contribution = [[probability * difference[i] * difference[j] / 2 for j in range(2)] for i in range(2)]
            masked = add(masked, contribution)
        expected = [[0, 0], [0, 0]]
        for subset, sector in sectors.items():
            expected = add(expected, scale(sector, 1 - product(retain[i] for i in subset)))
        require(masked == expected, "direct masked covariance equals cumulative-price transform")
        if s == 1:
            base = expected
        require(psd(subtract(base, scale(expected, Q(1, s)))), "matrix price at scaled retention")
        rows.append({"mask_exponent": s, "covariance": masked})
    price_cutoff_exponential = Q(4, 9)
    cheap = [[0, 0], [0, 0]]
    for subset, sector in sectors.items():
        if product(1 - prices[i] for i in subset) > price_cutoff_exponential:
            cheap = add(cheap, sector)
    require(psd(subtract(base, scale(subtract(gram, cheap), 1 - price_cutoff_exponential))), "matrix threshold inequality")
    return {"gram": gram, "masks": rows, "cheap_matrix": cheap}


def cyclic_group_control():
    uniform = Q(1, 3)
    first = [Q(1, 2), Q(1, 4), Q(1, 4)]
    last = [Q(1, 4), Q(1, 2), Q(1, 4)]
    convolution = [sum(first[j] * last[(i - j) % 3] for j in range(3)) for i in range(3)]
    density = [3 * value for value in convolution]
    first_var = sum((3 * value - 1) ** 2 for value in first) / 3
    last_var = sum((3 * value - 1) ** 2 for value in last) / 3
    require(max((value - 1) ** 2 for value in density) <= first_var * last_var, "finite-group L2 to Linf convolution")
    density_a = [density[(i - 1) % 3] * density[j] for i, j in it.product(range(3), repeat=2)]
    density_b = [density[i] * density[(j + 1) % 3] for i, j in it.product(range(3), repeat=2)]
    epsilon = (1 + max(abs(value - 1) for value in density)) ** 2 - 1
    require(all(abs(value - 1) <= epsilon for value in density_a + density_b), "uniform joint density")
    marginal = [(u + v) / 2 for u, v in zip(density_a, density_b)]
    haar = uniform**2
    values = [Q(i * i - 3 * i) for i in range(9)]
    actual_mean = sum(haar * value * d for value, d in zip(values, marginal))
    centered = [value - actual_mean for value in values]
    gram = sum(haar * value**2 * d for value, d in zip(centered, marginal))
    conditional_means = []
    for given in (density_a, density_b):
        mean = sum(haar * value * d for value, d in zip(centered, given))
        conditional_means.append(mean)
        variance = sum(haar * (value - mean) ** 2 * d for value, d in zip(centered, given))
        require(mean**2 <= 4 * epsilon**2 * gram / (1 - epsilon), "actual centered joint conditional mean")
        require(variance >= gram * (1 - epsilon) / (1 + epsilon), "conditional variance vs full actual Gram")
    require(sum(conditional_means) == 0, "actual joint center removes the exterior-independent mean")
    require(sum(mean**2 for mean in conditional_means) / 2 <= epsilon**2 * gram / (1 - epsilon), "exterior L2 bound after centering")
    return {"joint_epsilon": epsilon, "actual_centered_gram": gram}


def main():
    result = {
        "status": "passed",
        "scope": "Exact discrete model and matrix controls. No Wilson simulation.",
        "sparse_defect": [sparse_defect_model(Q(1, denominator), denominator == 8) for denominator in (4, 8, 32, 128, 1024)],
        "collective_defect": [high_order_model(q, k) for q, k in ((Q(1, 4), 2), (Q(1, 8), 3), (Q(1, 16), 4), (Q(1, 128), 32), (Q(1, 1024), 128))],
        "mask_matrix": mask_matrix_control(),
        "finite_group": cyclic_group_control(),
        "checks": CHECKS,
    }
    destination = Path(__file__).with_name("results.json")
    destination.write_text(json.dumps(serial(result), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Passed {CHECKS} exact checks. Wrote {destination.name}.")


if __name__ == "__main__":
    main()
