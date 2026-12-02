"""Exact transfer checks for the four-endpoint matching formulae."""

from itertools import product
from math import tanh

import numpy as np
from numpy.linalg import matrix_power


def checked_close(actual, expected):
    assert np.isclose(actual, expected, rtol=2e-12, atol=2e-14), (actual, expected)


def square_transfer(beta_s, beta_t):
    # One open Z2 spatial square after Gauss projection. Matrix uses counting measure.
    states = np.array([-1, 1])
    half_magnetic = np.exp(beta_s * states / 2)
    electric = (1 + tanh(beta_t)**4 * np.outer(states, states)) / 2
    return np.outer(half_magnetic, half_magnetic) * electric


def four_squares():
    one = square_transfer(0.23, 1.3)
    transfer = np.kron(np.kron(one, one), np.kron(one, one))
    states = list(product((0, 1), repeat=4))
    labels = {x: i for i, x in enumerate(states)}
    matrices = []
    for dx, dy in product(range(2), repeat=2):
        permutation = []
        for state in states:
            values = tuple(state[2 * ((i + dx) % 2) + (j + dy) % 2]
                           for i, j in product(range(2), repeat=2))
            permutation.append(labels[values])
        matrices.append(np.eye(len(states))[permutation])
    return transfer, matrices


def main():
    transfer, shifts = four_squares()
    n, b, c = 10, 2, 4
    k = c - b
    block = matrix_power(transfer, k)
    zb = np.trace(matrix_power(transfer, 2 * k))
    single = block**2 / zb
    independent = single[:, None, :, None] * single[None, :, None, :]
    aff = np.sqrt(independent * independent.swapaxes(2, 3)).sum()
    exact = np.trace(matrix_power(transfer, 4 * k)) / zb**2
    checked_close(aff, exact)
    print(f"short circles: affinity {aff:.10f}, trace ratio {exact:.10f}")

    corner = sum(shifts) / len(shifts)
    early = matrix_power(transfer, 2 * b) @ corner @ corner.T
    late = matrix_power(transfer, n - 2 * c)
    matched = (early[:, :, None, None] * late[None, None, :, :]
               * block[:, None, :, None] * block[None, :, None, :])
    normalizer = np.trace(matrix_power(transfer, n) @ corner @ corner.T)
    checked_close(matched.sum(), normalizer)
    matched /= normalizer
    crossed = matched.swapaxes(2, 3)
    overlap = np.minimum(matched, crossed).sum()
    harmonic = (2 * matched * crossed / (matched + crossed)).sum()
    score = (matched - crossed) / (matched + crossed)
    checked_close((matched * (1 - score**2)).sum(), harmonic)
    assert overlap <= harmonic <= 2 * overlap
    print(f"long four-cut circle: overlap {overlap:.10f}, E[w] {harmonic:.10f}")

    # Endpoint event in an ordinary interval of temporal width k.
    sites = np.array(list(product((0, 1), repeat=4)))
    marked = block * ((sites[:, None, 0] == 1) & (sites[None, :, 1] == 0))
    rest = matrix_power(transfer, n - k)
    z0 = np.trace(matrix_power(transfer, n))
    ordinary = np.trace(marked @ rest) / z0
    masses = [np.trace(marked @ rest @ shift) / z0 for shift in shifts]
    assert all(0 <= value <= np.sqrt(ordinary) + 1e-14 for value in masses)
    print(f"screw event masses {np.round(masses, 7)}, common bound {ordinary**0.5:.7f}")

    rho = 0.4
    for prob in (0.1, 0.01, 0.001):
        pi = np.array([1.0 - prob, prob])
        pair = rho * np.diag(pi) + (1 - rho) * np.outer(pi, pi)
        f = np.array([-prob, 1 - prob]) / np.sqrt(prob * (1 - prob))
        true = pair[:, None, :, None] * pair[None, :, None, :]
        tv = np.abs(true - true.swapaxes(2, 3)).sum() / 2
        checked_close(f @ pair @ f, rho)
        checked_close(tv, 2 * rho * prob * (1 - prob))
        print(f"rare probability {prob:g}, covariance {rho:g}, TV {tv:.7f}")


if __name__ == "__main__":
    main()
