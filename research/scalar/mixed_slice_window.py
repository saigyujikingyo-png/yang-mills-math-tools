"""Haar geometry and Gaussian limit for the four translated Wilson slice labels."""

from itertools import combinations, product
from math import pi, sqrt

import numpy as np
from scipy.special import roots_hermitenorm


def move(vertex, axis, steps, sizes):
    result = list(vertex)
    result[axis] = (result[axis] + steps) % sizes[axis]
    return tuple(result)


def plaquette(vertex, first, second, sizes):
    """Positive unoriented link identifiers, retaining distinct forward links."""
    return frozenset((
        (vertex, first), (move(vertex, first, 1, sizes), second),
        (move(vertex, second, 1, sizes), first), (vertex, second),
    ))


def check_haar_gram(length, shift):
    sizes = (length,) * 3
    shifts = ((0, 0), (1, 0), (0, 1), (1, 1))
    supports = [set() for _ in shifts]
    for site in product(range(length), repeat=3):
        for first, second in combinations(range(3), 2):
            left = plaquette(site, first, second, sizes)
            for pairs, (x_step, y_step) in zip(supports, shifts):
                shifted = move(move(site, 0, shift * x_step, sizes),
                               1, shift * y_step, sizes)
                right = plaquette(shifted, first, second, sizes)
                pairs.add((left, right))
    gram = np.array([[len(a & b) for b in supports] for a in supports])
    assert np.array_equal(gram, 3 * length**3 * np.eye(4, dtype=int))
    sign = np.array([1, -1, -1, 1], dtype=int)
    signed_gram = int(sign @ gram @ sign)
    assert signed_gram == 12 * length**3
    return gram[0, 0], signed_gram / 16


def check_two_layer_tube(length):
    """Both time interfaces are needed to close the lifted spatial square."""
    sizes = (length, length, length, 2)
    bottom = (0, 0, 0, 0)
    top = move(bottom, 3, 1, sizes)
    tubes = []
    for base in (bottom, top):
        square = plaquette(base, 0, 1, sizes)
        tubes.append([plaquette(vertex, direction, 3, sizes)
                      for vertex, direction in square])
    unique_faces = {face for layer in tubes for face in layer}
    assert len(unique_faces) == 8
    for index, faces in enumerate((tubes[0], tubes[1], tubes[0] + tubes[1])):
        odd = set()
        for face in faces:
            odd.symmetric_difference_update(face)
        expected = plaquette(bottom, 0, 1, sizes) ^ plaquette(top, 0, 1, sizes)
        assert odd == (expected if index < 2 else set())
    return len(unique_faces)


def gaussian_loss(a, order):
    """Return E[g | class 00], E[g² | class 00] by three independent normals."""
    nodes, weights = roots_hermitenorm(order)
    weights /= sqrt(2 * pi)
    scale = sqrt(a / 2)
    log_plus = np.logaddexp(a / 2 + scale * nodes, -a / 2 - scale * nodes)
    log_minus = np.logaddexp(scale * nodes, -scale * nodes)
    relative = a / 2 + log_plus[:, None] - log_minus[None, :]
    pair_weights = weights[:, None] * weights[None, :]
    first = second = 0.0
    for center, weight in zip(nodes, weights):
        sign = np.tanh((relative + sqrt(a) * center) / 2)
        first += weight * np.sum(pair_weights * sign)
        second += weight * np.sum(pair_weights * sign**2)
    return first, second


def main():
    for length, shift in ((5, 1), (6, 3), (7, 2), (8, 7)):
        norm, signed = check_haar_gram(length, shift)
        print(f"L={length} s={shift}   Haar Gram = {norm} I_4   signed = {signed:g}")
    print(f"two-layer time tube: {check_two_layer_tube(5)} distinct faces")
    print(" lambda         Psi(3lambda)      a/(4+a)       quadrature check")
    for lam in (0.01, 0.1, 1.0, 3.0, 10.0):
        a = 3 * lam
        previous = gaussian_loss(a, 128)
        first, second = gaussian_loss(a, 180)
        difference = max(abs(first - second), abs(first - previous[0]),
                         abs(second - previous[1]))
        lower = a / (4 + a)
        assert lower <= first < 1.0
        assert difference < 1e-6
        print(f" {lam:5.2f}          {first:.8f}      {lower:.8f}      {difference:.2e}")


if __name__ == "__main__":
    main()
