"""Construct the full fine-link cofacial precision on a 4D slab, then eliminate links."""

from itertools import combinations, product
from math import acosh, cosh

import numpy as np
from scipy.linalg import cholesky, solve_triangular, svdvals
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


def certificate(beta_s, beta_t):
    s, t = beta_s / 4, beta_t / 4
    alpha = 1 - 12 * s - 24 * t**2 / (1 - 6 * t)
    gamma = t + 12 * t**2 / (1 - 6 * t)
    assert 6 * t < 1 and alpha > 2 * gamma > 0
    return acosh(alpha / (2 * gamma))


def check_slab(size, b, beta_s, beta_t):
    steps = 3 * b
    points = list(product(*(range(length) for length in size)))
    links = [(k, v, i) for k in range(steps) for v in points for i in range(4) if k > 0 or i == 3]
    indices = {edge: n for n, edge in enumerate(links)}
    rows, cols, data = list(range(len(links))), list(range(len(links))), [1.0] * len(links)
    seen = set()

    def shift(v, i):
        result = list(v)
        result[i] = (result[i] + 1) % size[i]
        return tuple(result)

    for k, v, (i, j) in product(range(steps), points, combinations(range(4), 2)):
        if j == 3:
            face = [(k, v, i), (k, shift(v, i), 3), (k + 1, v, i), (k, v, 3)]
            coefficient = beta_t / 4
        else:
            face = [(k, v, i), (k, shift(v, i), j), (k, shift(v, j), i), (k, v, j)]
            coefficient = beta_s / 4
        for left, right in combinations([indices[edge] for edge in face if edge in indices], 2):
            pair = tuple(sorted((left, right)))
            assert pair not in seen
            seen.add(pair)
            rows.extend([left, right])
            cols.extend([right, left])
            data.extend([-coefficient, -coefficient])

    precision = coo_matrix((data, (rows, cols)), shape=(len(links), len(links))).tocsc()
    selected = [indices[k, v, i] for k in (b, 2 * b) for v in points for i in range(3)]
    basis = np.zeros((len(links), len(selected)))
    basis[selected, np.arange(len(selected))] = 1
    covariance = splu(precision).solve(basis)[selected, :]
    n = len(selected) // 2
    lower1 = cholesky(covariance[:n, :n], lower=True)
    lower2 = cholesky(covariance[n:, n:], lower=True)
    cross = solve_triangular(lower1, covariance[:n, n:], lower=True)
    correlations = svdvals(solve_triangular(lower2, cross.T, lower=True))
    canonical = correlations[0]
    formula = 0.5 / cosh(b * certificate(beta_s, beta_t))
    print(f"{size}  b={b}  beta=({beta_s},{beta_t})  maximal Gaussian correlation {canonical:.9f}  predicted {formula:.9f}")
    assert abs(canonical - formula) < 1e-12
    return correlations


def check_quaternion_pair():
    rng = np.random.default_rng(144453)
    basis = np.eye(4)

    def multiply(a, b):
        return np.r_[a[0] * b[0] - a[1:] @ b[1:],
                     a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]

    def face_scalar(word):
        result = basis[0]
        for q in word:
            result = multiply(result, q)
        return result[0]

    for i, j in combinations(range(4), 2):
        word = rng.normal(size=(4, 4))
        word /= np.linalg.norm(word, axis=1)[:, None]
        inverse = np.array([1, -1, -1, -1])
        matrix = np.zeros((4, 4))
        for m, n in product(range(4), repeat=2):
            word[i] = basis[m] * (inverse if i >= 2 else 1)
            word[j] = basis[n] * (inverse if j >= 2 else 1)
            matrix[m, n] = face_scalar(word)
        assert np.max(np.abs(matrix @ matrix.T - np.eye(4))) < 2e-14


if __name__ == "__main__":
    check_quaternion_pair()
    for depth in (1, 2):
        check_slab((3, 3, 3), depth, 0.2, 0.2)
        check_slab((3, 4, 3), depth, 0.1, 0.28)
