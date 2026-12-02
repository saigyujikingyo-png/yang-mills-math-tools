"""Finite transfer checks for mixed_paired_block_map.md.  No simulation inputs."""

from fractions import Fraction
from itertools import product
from math import log, sqrt

import numpy as np


def refresh(size, coefficient):
    return coefficient * np.eye(size) + (1 - coefficient) * np.ones((size, size)) / size


def translation_table(size, multiplicity, shift):
    permutation = [(site ^ shift) * multiplicity + tag
                   for site, tag in product(range(size), range(multiplicity))]
    return np.eye(size * multiplicity)[permutation]


def mixed_projection(first, second):
    identity = np.eye(len(first))
    return ((identity - first) @ (identity - second)) / 4


def top_eigenvalue(matrix):
    return np.linalg.eigvalsh((matrix + matrix.T) / 2)[-1]


def hidden_pair():
    group, multiplicity = 8, 2
    hidden_size = group * multiplicity
    slow, fast, visible = Fraction(63, 64), Fraction(1, 16), Fraction(1, 4)
    coarse = refresh(group, float(visible))
    hidden_shifts = [translation_table(group, multiplicity, shift) for shift in (1, 2)]
    coarse_shifts = [translation_table(group, 1, shift) for shift in (1, 2)]
    translations = [np.kron(small, hidden) for small, hidden in zip(coarse_shifts, hidden_shifts)]
    mixed = mixed_projection(*translations)
    noisy_read = refresh(group, .875)
    pairs = list(product(range(group), range(multiplicity)))
    vectors = [[(-1) ** tag for _, tag in pairs],
               [(-1) ** site.bit_count() for site, _ in pairs]]
    length = 8
    hidden_trace = 1 + slow**length + (hidden_size - 2) * fast**length
    coarse_trace = 1 + (group - 1) * visible**length
    coarse_axis = (1 - visible**length) / coarse_trace
    records = []
    for index, pattern in enumerate(vectors):
        hidden = refresh(hidden_size, float(fast))
        hidden += float(slow - fast) * np.outer(pattern, pattern) / hidden_size
        fine = np.kron(coarse, hidden)
        assert fine.min() > 0 and noisy_read.min() > 0
        assert np.linalg.eigvalsh(fine)[0] > 0
        assert all(np.allclose(shift @ fine, fine @ shift) for shift in translations)
        power = np.linalg.matrix_power(fine, length)
        hidden_sign = 1 if index == 0 else -1
        hidden_shift_trace = 1 + hidden_sign * slow**length - (1 + hidden_sign) * fast**length
        axis = coarse_axis * hidden_shift_trace / hidden_trace
        edge = visible if index == 0 else slow
        assert np.isclose(np.trace(translations[0] @ power) / np.trace(power), float(axis))
        assert np.isclose(top_eigenvalue(mixed @ fine), float(edge))
        assert np.isclose(np.trace(power), float(hidden_trace * coarse_trace))
        purity = (1 + slow**(2 * length) + (hidden_size - 2) * fast**(2 * length))
        purity *= (1 + (group - 1) * visible**(2 * length)) / (hidden_trace * coarse_trace)**2
        assert np.isclose(np.trace(power @ power) / np.trace(power)**2, float(purity))
        # Independent closed, unnormalized probability of three noisy coarse observations.
        small_path = np.eye(group)
        full_path = np.eye(len(fine))
        for observation, elapsed in ((1, 1), (3, 3), (6, 4)):
            likelihood = noisy_read[:, observation]
            small_path = (small_path * likelihood) @ np.linalg.matrix_power(coarse, elapsed)
            full_path = (full_path * np.repeat(likelihood, hidden_size)) @ np.linalg.matrix_power(fine, elapsed)
        assert np.isclose(np.trace(full_path), np.trace(small_path) * float(hidden_trace))
        records.append((float(axis), float(purity), -log(float(edge))))
    assert records[0][1] == records[1][1]
    return records


def compression_check():
    group, multiplicity = 8, 3
    size = group * multiplicity
    translations = [translation_table(group, multiplicity, shift) for shift in range(group)]
    # Fixed deterministic positive matrix.  Translation averaging preserves positivity.
    rng = np.random.default_rng(18578)
    amplitude = rng.gamma(1.7, .8, (size, size))
    transfer = amplitude @ amplitude.T + np.eye(size)
    transfer = sum(shift @ transfer @ shift.T for shift in translations) / group
    transfer /= top_eigenvalue(transfer)
    assert transfer.min() > 0 and np.linalg.eigvalsh(transfer)[0] > 0
    mixed = mixed_projection(translations[1], translations[2])
    reference = np.eye(size)
    # Independent noisy coarse endpoint reads, with uniform fine prior.
    exact_read = np.repeat(np.eye(group), multiplicity, axis=0)
    channel = exact_read @ refresh(group, .71)
    posterior = channel.T / multiplicity
    lift = channel / sqrt(multiplicity)
    deterministic_projection = exact_read @ exact_read.T / multiplicity
    assert np.linalg.norm(transfer @ deterministic_projection - deterministic_projection @ transfer) > 1e-4
    k = 2
    kernel = np.linalg.matrix_power(transfer, k)

    def compress(sector):
        projected = kernel @ sector
        coarse = lift.T @ projected @ lift
        # Conditional variance as an actual probability expectation. Densities use
        # probability measures, so fine and coarse kernels multiply by their dimensions.
        conditional_mean = posterior @ (size * projected) @ posterior.T
        conditional_second = posterior @ ((size * projected)**2) @ posterior.T
        variance = (conditional_second - conditional_mean**2).mean()
        assert np.allclose(conditional_mean, group * coarse)
        assert np.isclose(variance, np.linalg.norm(projected)**2 - np.linalg.norm(coarse)**2)
        return projected, coarse, variance

    target, coarse_m, residual_m = compress(mixed)
    ordinary, coarse_q, residual_q = compress(reference)
    theta = (np.linalg.norm(coarse_m)**2 + residual_m) / top_eigenvalue(coarse_q)**2
    for elapsed in (2 * k, 2 * k + 1, 4 * k):
        elapsed_power = np.linalg.matrix_power(transfer, elapsed)
        fraction = np.trace(mixed @ elapsed_power) / np.trace(elapsed_power)
        assert fraction <= theta ** (elapsed / (2 * k)) * (1 + 1e-7) + 1e-15
    squared_bound = (top_eigenvalue(coarse_m)**2 + residual_m) / top_eigenvalue(coarse_q)**2
    squared_true = (top_eigenvalue(target) / top_eigenvalue(ordinary))**2
    assert 0 < squared_true < squared_bound < 1
    assert squared_bound < theta < 1
    xi = np.linalg.norm(target)**2 * np.linalg.norm(ordinary)**2 / np.linalg.norm(ordinary @ ordinary)**2
    xi_bound = ((np.linalg.norm(coarse_m)**2 + residual_m)
                * (np.linalg.norm(coarse_q)**2 + residual_q)
                / np.linalg.norm(coarse_q @ coarse_q)**2)
    assert 0 < xi < xi_bound < 1
    # Test (5a) with both branches present. Use a strictly separated spectral cut.
    mixed_values, mixed_vectors = np.linalg.eigh((mixed @ transfer + transfer @ mixed) / 2)
    positive = mixed_values > 1e-10
    cutoff = np.median(mixed_values[positive])
    low_energy = mixed_values > cutoff
    weights = np.sum((lift.T @ mixed_vectors[:, low_energy])**2, axis=0)
    c = weights.min()
    assert c > 0 and (positive & ~low_energy).any()
    for elapsed in (3, 5, 9):
        trace = np.sum(mixed_values[positive]**elapsed)
        visible = np.trace(lift.T @ np.linalg.matrix_power(transfer, elapsed) @ mixed @ lift)
        tail_bound = cutoff**(elapsed - 1) * np.sum(mixed_values[positive & ~low_energy])
        assert trace <= visible / c + tail_bound + 1e-15
    return squared_true, squared_bound, xi, xi_bound, theta


def su2_product(edges):
    result = np.array([1., 0., 0., 0.])
    for edge in edges:
        scalar = result[0] * edge[0] - result[1:] @ edge[1:]
        vector = result[0] * edge[1:] + edge[0] * result[1:] + np.cross(result[1:], edge[1:])
        result = np.r_[scalar, vector]
    return result


def inverse(element):
    return element * np.array([1, -1, -1, -1])


def fibre_check():
    rng = np.random.default_rng(5551)
    edges = rng.normal(size=(5, 4))
    edges /= np.linalg.norm(edges, axis=1)[:, None]
    total = su2_product(edges)
    step = 1e-5
    worst = 0.

    def observable(path):
        return path[0, 2] + (path[2] @ path[4])**2 + path[1, 0] * path[3, 1]

    def vary(index, axis, angle):
        prefix = su2_product(edges[:index])
        rotation = np.r_[np.cos(angle), np.sin(angle) * np.eye(3)[axis]]
        path = edges.copy()
        path[index] = su2_product((inverse(prefix), rotation, prefix, edges[index]))
        return path

    for axis in range(3):
        free = [(observable(vary(i, axis, step)) - observable(vary(i, axis, -step))) / (2 * step)
                for i in range(len(edges))]
        for i, anchor in product(range(len(edges)), repeat=2):
            if i == anchor:
                continue
            values = []
            for angle in (-step, step):
                path = vary(i, axis, angle)
                left, right = su2_product(path[:anchor]), su2_product(path[anchor + 1:])
                path[anchor] = su2_product((inverse(left), total, inverse(right)))
                assert np.linalg.norm(su2_product(path) - total) < 1e-12
                values.append(observable(path))
            constrained = (values[1] - values[0]) / (2 * step)
            worst = max(worst, abs(constrained - (free[i] - free[anchor])))
    assert worst < 2e-8
    return worst


if __name__ == "__main__":
    for label, values in zip(("neutral", "triple odd"), hidden_pair()):
        print(f"{label:>10}  R_axis={values[0]:.10f}  purity={values[1]:.10f}  aE_M={values[2]:.10f}")
    truth, bound, xi, xi_bound, theta = compression_check()
    print(f"noisy read, (lambda_M/lambda_0)^(2k)={truth:.10g} <= {bound:.10g}")
    print(f"noisy read, Xi={xi:.10g} <= {xi_bound:.10g}")
    print(f"single-reference mixed heat trace bound Theta={theta:.10g}")
    print(f"SU(2) fixed product, worst tangent identity error={fibre_check():.3g}")
