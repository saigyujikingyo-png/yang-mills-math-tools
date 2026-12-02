"""Finite-rank thermal certificates with a split low-energy doublet."""

from itertools import combinations, permutations, product

import numpy as np


def probabilities(energies, period):
    weights = np.exp(-period * energies)
    return weights / weights.sum()


def elementary(p, order):
    return sum(np.prod(p[list(indices)]) for indices in combinations(range(len(p)), order))


def determinant_check():
    t = np.array([[1.1, .23, .3], [.23, .94, .18], [.3, .18, 1.05]])
    eigen = np.linalg.eigvalsh(t)
    assert eigen.min() > 0.
    k = np.linalg.matrix_power(t, 2)
    z = np.square(k).sum()
    p = eigen**4 / z
    for order in (2, 3):
        indices = list(product(range(len(t)), repeat=order))
        target = elementary(p, order)
        bounded_mean = 0.
        fact = len(list(permutations(range(order))))
        for left, right in product(indices, repeat=2):
            block = k[np.ix_(left, right)]
            det = np.linalg.det(block)
            terms = [np.prod(block[np.arange(order), perm])
                     for perm in permutations(range(order))]
            score = det**2 / (fact * sum(x*x for x in terms))
            assert 0. <= score <= 1. + 1e-14
            bounded_mean += (terms[0]**2 / z**order) * score
        np.testing.assert_allclose(bounded_mean, target, rtol=1e-12)
        print(f"order {order}  bounded determinant expectation {bounded_mean:.9f}")


def doublet_check():
    mass = .43
    for period in (8., 16., 32., 64., 128.):
        splitting = np.exp(-.28 * period)
        # A symmetric two-state Markov generator can realize any one gap.
        levels = np.sort([i*splitting + (j+k)*mass
                          for i, j, k in product((0, 1), repeat=3)])
        p = probabilities(levels, period)
        e2, e3 = elementary(p, 2), elementary(p, 3)
        tail = p[2:].sum()
        assert tail <= 3 * e3 / e2
        assert p[0] * p[1] >= e2 - tail - 1e-14
        # Use direct positive elementary sums for the very small tail.
        np.testing.assert_allclose(e2, (1 - p@p)/2, atol=1e-15)
        np.testing.assert_allclose(e3, (1 - 3*(p@p) + 2*np.power(p, 3).sum())/6,
                                   atol=1e-15)
        lower = np.log(p[1] / (3*e3/e2)) / period
        assert lower <= levels[2] - levels[1] + 1e-14
        print(f"P={period:5.0f}  purity={p@p:.9f}  E2={e2:.9f}"
              f"  E3/E2={e3/e2:.5g}  certified inter-group gap={lower:.7f}")


if __name__ == "__main__":
    determinant_check()
    doublet_check()
