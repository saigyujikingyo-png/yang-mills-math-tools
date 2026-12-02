"""Check pinned-slab recursion, periodic arcs and a two-band bound by direct integration."""

from itertools import product
from math import acosh, cosh, exp

import numpy as np


def maximal_correlation(joint):
    standardized = joint / np.sqrt(joint.sum(1)[:, None] * joint.sum(0)[None, :])
    singular_values = np.linalg.svd(standardized, compute_uv=False)
    assert abs(singular_values[0] - 1.0) < 2e-12
    return singular_values[1]


def worst_bridge(kernel):
    count = len(kernel)
    return max(
        maximal_correlation(kernel[x, :, None] * kernel * kernel[:, y][None, :])
        for x, y in product(range(count), repeat=2)
    )


def finite_kernel_check():
    angles = np.array([0.18, 1.3, 3.05, 4.72])
    fields = np.array([0.12, -0.24, 0.16, -0.11])
    kernel = np.exp(0.48 * np.cos(angles[:, None] - angles) + fields[:, None] + fields)
    eigenvalues = np.linalg.eigvalsh(kernel)
    assert eigenvalues[0] > 0
    kernel /= eigenvalues[-1]
    powers = [np.linalg.matrix_power(kernel, k) for k in range(17)]
    seed = worst_bridge(kernel)
    assert 0.1 < seed < 0.5
    eta = acosh(1.0 / (2 * seed))
    print(f"four-state seed {seed:.8f}, eigenvalue ratio {eigenvalues[-2]/eigenvalues[-1]:.8f}, bound {exp(-eta):.8f}")
    assert eigenvalues[-2] / eigenvalues[-1] <= exp(-eta)
    for k in (1, 2, 3, 4, 8):
        exact = worst_bridge(powers[k])
        bound = 0.5 / cosh(k * eta)
        print(f"  pinned b={k:2d}   exact {exact:.10f}   upper {bound:.10f}")
        assert exact <= bound + 2e-14
    for length in range(4, 17):
        for h in range(1, length):
            joint = powers[h] * powers[length - h].T
            bound = (exp(-h * eta) + exp(-(length - h) * eta)) / (1 + exp(-length * eta))
            assert maximal_correlation(joint) <= bound + 2e-14
    for w1, gap1, w2, gap2 in product((1, 3), (1, 4), (1, 2), (2, 5)):
        four = np.einsum("ab,bc,cd,da->abcd", powers[w1], powers[gap1], powers[w2], powers[gap2])
        assert maximal_correlation(four.reshape(16, 16)) <= 1.0 / cosh(min(gap1, gap2) * eta)


def gaussian_equality_check():
    for seed in (0.03, 0.271, 0.49, 0.5):
        eta = acosh(1.0 / (2 * seed))
        for k in (1, 2, 3, 9, 20):
            n = 3 * k - 1
            side = np.ones(n - 1)
            precision = np.eye(n) - seed * (np.diag(side, 1) + np.diag(side, -1))
            indices = [k - 1, 2 * k - 1]
            covariance = np.linalg.solve(precision, np.eye(n)[:, indices])[indices, :]
            actual = covariance[0, 1] / np.sqrt(covariance[0, 0] * covariance[1, 1])
            assert abs(actual - 0.5 / cosh(k * eta)) < 8e-15
    print("16 two-band cases and Gaussian equalities, including critical pinned paths, passed")


if __name__ == "__main__":
    finite_kernel_check()
    gaussian_equality_check()
