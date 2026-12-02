"""Deterministic checks used in wall_replica_cost.md."""

from collections import Counter
from itertools import product
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def conditional_distance(joint):
    """Probability mass array indexed by old data, near data, far data."""
    old = joint.sum(axis=(1, 2), keepdims=True)
    product_mass = np.divide(
        joint.sum(axis=2, keepdims=True) * joint.sum(axis=1, keepdims=True),
        old, out=np.zeros_like(joint), where=old > 0,
    )
    return 0.5 * np.square(np.sqrt(joint) - np.sqrt(product_mass)).sum()


def periodic_binary_law(length):
    """Three observations of a positive two-chain transfer, summed exactly."""
    states = np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]])
    start, end = states[:, None, :], states[None, :, :]
    local = 0.45 * states.prod(axis=1) + 0.23 * states[:, 0]
    transfer = np.exp(
        0.72 * start[:, :, 0] * end[:, :, 0] + 0.47 * start[:, :, 1] * end[:, :, 1]
        + 0.5 * (local[:, None] + local[None, :])
    )
    half = np.linalg.matrix_power(transfer, length // 2)
    two_slices = np.square(half)
    two_slices /= two_slices.sum()
    joint = np.zeros((2, 2, 2))
    for i, (c, s) in enumerate(states):
        for j, (_, t) in enumerate(states):
            joint[(c+1)//2, (s+1)//2, (t+1)//2] += two_slices[i, j]
    return joint


def check_integral(joint):
    old = joint.sum(axis=(1, 2), keepdims=True)
    near = joint.sum(axis=2, keepdims=True)
    far = joint.sum(axis=1, keepdims=True)
    u, v = old * joint, near * far
    delta = conditional_distance(joint)
    # Discrete inverse CDF. Each conditional choice is weighted by the
    # length of its interval in a separate, uniform auxiliary coordinate.
    mixture = 0.5 * joint
    for c in range(joint.shape[0]):
        for s in range(joint.shape[1]):
            cumulative = np.r_[0., np.cumsum(far[c, 0])]
            for t in range(joint.shape[2]):
                interval = (cumulative[t+1] - cumulative[t]) / cumulative[-1]
                mixture[c, s, t] += 0.5 * near[c, s, 0] * interval
    score = np.square(np.sqrt(u) - np.sqrt(v)) / (u + v)
    by_positive_integral = np.sum(mixture * score)
    assert abs(by_positive_integral - delta) < 5e-15
    log_ratio = np.log(u/v)
    clipped = np.sum(mixture * np.minimum(1., log_ratio**2))
    assert clipped/9 <= delta + 1e-14
    assert delta <= np.sum(mixture * np.minimum(1., log_ratio**2/8)) + 1e-14
    # Verify the threshold orientation without subtracting close probabilities.
    for cutoff in (0.0001, 0.01, 0.1, 0.9):
        assert np.array_equal(score > cutoff, (1-cutoff)**2 * (u+v)**2 > 4*u*v)
    # Two-, three-, and four-copy identities. Discrete reference is UNIFORM,
    # so densities and probability masses differ by their alphabet sizes.
    n_old, n_near, n_far = joint.shape
    n_cells = n_old * n_near * n_far
    minor = n_old * n_cells * (u-v)
    squared = np.mean(minor**2)
    l1 = 0.5 * np.mean(np.abs(minor))
    assert delta**2 <= l1 + 1e-14
    assert delta**4 <= squared / 4 + 1e-14
    return delta, clipped, l1, squared


def histogram_integral(probabilities, repetitions):
    """Exact multinomial integral, enumerated recursively in logarithms."""
    from math import lgamma
    cells = probabilities.ravel()
    counts = np.zeros(len(cells), dtype=int)
    mass = expected_h = occupied = 0.

    def visit(index, left, log_weight):
        nonlocal mass, expected_h, occupied
        if index == len(cells)-1:
            options = (left,)
        else:
            options = range(left+1)
        for number in options:
            counts[index] = number
            updated = log_weight + number*log(cells[index]) - lgamma(number+1)
            if index == len(cells)-1:
                weight = exp(updated)
                empirical = counts.reshape(probabilities.shape) / repetitions
                mass += weight
                expected_h += weight * sqrt(conditional_distance(empirical))
                occupied += weight * np.count_nonzero(counts)
            else:
                visit(index+1, left-number, updated)

    visit(0, repetitions, lgamma(repetitions+1))
    assert abs(mass-1) < 1e-12
    actual = sqrt(conditional_distance(probabilities))
    error_limit = (1+sqrt(2))*sqrt((len(cells)-1)/(2*repetitions))
    assert abs(actual-expected_h) <= error_limit
    return expected_h, occupied, error_limit


def fisher_check(r):
    norm = quad(lambda a: np.sin(a)**2 * exp(r*(np.cos(a)-1)), 0, pi)[0]
    direct = quad(lambda a: r**2*np.sin(a)**4*exp(r*(np.cos(a)-1)), 0, pi)[0] / norm
    identity = 3 * r * ive(2, r) / ive(1, r)
    assert abs(direct-identity) < 1e-9
    return direct


def cube_tree_check(side):
    """All rooted chord cycles of a three-cube, with their narrow fillings."""
    unit = np.eye(3, dtype=int)
    origin = np.zeros(3, dtype=int)

    def word_edges(word):
        site = origin.copy()
        counts = Counter()
        for ax in word:
            counts[tuple(site), ax] += 1
            site += unit[ax]
        return counts

    def sorted_word(vertex):
        return [axis for axis, length in enumerate(vertex) for _ in range(length)]

    def square_boundary(site, first, second):
        boundary = Counter()
        boundary[tuple(site), first] += 1
        boundary[tuple(site+unit[first]), second] += 1
        boundary[tuple(site+unit[second]), first] -= 1
        boundary[tuple(site), second] -= 1
        return boundary

    cycles, chords, largest = [], set(), 0
    for node in product(range(side+1), repeat=3):
        for direction in range(3):
            if node[direction] == side:
                continue
            word = sorted_word(node) + [direction]
            canonical = sorted_word(np.array(node)+unit[direction])
            if word == canonical:
                continue
            edge = (node, direction)
            chords.add(edge)
            cycle = word_edges(word)
            cycle.subtract(word_edges(canonical))
            pointer = len(word) - 1
            faces = 0
            boundary = Counter()
            while pointer and word[pointer-1] > direction:
                previous = word[pointer-1]
                site = np.bincount(word[:pointer-1], minlength=3)
                boundary.subtract(square_boundary(site, direction, previous))
                word[pointer-1], word[pointer] = word[pointer], word[pointer-1]
                pointer -= 1
                faces += 1
            assert word == canonical and cycle == boundary
            assert faces <= 2*side
            largest = max(largest, faces)
            cycles.append((edge, cycle))
    for edge, cycle in cycles:
        assert cycle[edge] == 1
        assert all(other == edge or coefficient == 0 or other not in chords
                   for other, coefficient in cycle.items())
    assert len(chords) == 3*side*(side+1)**2 - (side+1)**3 + 1
    return len(chords), largest


if __name__ == "__main__":
    for period in (4, 8, 12):
        law = periodic_binary_law(period)
        values = check_integral(law)
        print(f"period={period} delta={values[0]:.10g} clipped={values[1]:.10g} "
              f"minor_l1={values[2]:.10g} minor_square={values[3]:.10g}")
    values = histogram_integral(periodic_binary_law(4), 8)
    print("eight-copy positive histogram integral, mean occupied, error bound:",
          *(f"{v:.9g}" for v in values))
    for r in (0.3, 4.7, 40.):
        print(f"SU(2) staple norm={r:g}, Fisher={fisher_check(r):.10g}")
    for side in (2, 4):
        print(f"3-cube side={side}, chord count and maximum filling area:",
              *cube_tree_check(side))
    q = 2048
    print("4D Wilson sqrt-distance binning error, beta=2.299188, m=12, q=2048:",
          f"{(1+sqrt(2))*sqrt(288*2.299188*12)/(pi*q):.9g}")
