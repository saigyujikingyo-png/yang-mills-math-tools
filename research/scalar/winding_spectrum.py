"""Check the spatial plaquette coloring and two vacuum transfer examples."""

from itertools import product
from math import exp, log1p

import numpy as np


def check_coloring(length):
    """Every color is independent, and every complete straight line sees it."""
    def color(site, axis):
        layer = sum(site) % length
        if length % 6 and layer == length - 1:
            return None
        return (layer + 2 * axis) % 6

    def shift(site, axis):
        moved = list(site)
        moved[axis] = (moved[axis] + 1) % length
        return tuple(moved)

    minimum = length
    for site in product(range(length), repeat=3):
        for axis in range(3):
            for other in range(axis):
                colors = (color(site, axis), color(shift(site, other), axis),
                          color(site, other), color(shift(site, axis), other))
                selected = [c for c in colors if c is not None]
                assert len(set(selected)) == len(selected)
            if site[axis] == 0:
                line = list(site)
                counts = [0] * 6
                for n in range(length):
                    line[axis] = n
                    shade = color(line, axis)
                    if shade is not None:
                        counts[shade] += 1
                minimum = min(minimum, min(counts))
    assert minimum == length // 6
    return minimum


def check_finite(eta, alpha, r, epsilon):
    """Positive symmetric transfer in counting measure via the vacuum transform."""
    states = np.array(list(product((-1., 1.), repeat=2)))
    s, h = states.T
    pi = (1. + alpha * s * h) / 4.
    u = (h - alpha * s) / np.sqrt(1. - alpha**2)
    basis = np.sqrt(pi)[:, None] * np.column_stack((np.ones(4), s, u, s * u))
    np.testing.assert_allclose(basis.T @ basis, np.eye(4), atol=1e-14)
    eigenvalues = np.array((1., r, epsilon, epsilon))
    ss = np.outer(s, s)
    kernel = 1. + r * ss + epsilon * np.outer(u, u) * (1. + ss)
    transfer = kernel * np.sqrt(pi[:, None] * pi[None, :])
    np.testing.assert_allclose(transfer, (basis * eigenvalues) @ basis.T, atol=1e-14)
    assert kernel.min() > 0.
    np.testing.assert_allclose(kernel @ pi, np.ones(4))
    max_density_deviation = 0.
    for left, right, spin in product(range(4), range(4), (-1., 1.)):
        mask = s == spin
        weights = pi[mask] * kernel[left, mask] * kernel[mask, right]
        deviations = np.abs(2. * weights / weights.sum() - 1.)
        max_density_deviation = max(max_density_deviation, max(deviations))
    assert max_density_deviation <= eta + 1e-13

    vacuum = basis[:, 0]
    winding = np.sqrt(pi) * h
    q = np.eye(4) - np.outer(vacuum, vacuum) - np.outer(winding, winding)
    for n in (1, 7, 64):
        centered = np.linalg.matrix_power(transfer, n) - np.outer(vacuum, vacuum)
        weight = alpha**2 * r**n + (1. - alpha**2) * epsilon**n
        loss = alpha**2 * (r**n - epsilon**n)
        np.testing.assert_allclose(winding @ centered @ winding, weight, atol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(centered @ winding)**2,
                                   alpha**2 * r**(2*n) + (1.-alpha**2) * epsilon**(2*n),
                                   atol=1e-13)
        compressed_top = np.linalg.eigvalsh(q @ centered @ q)[-1]
        np.testing.assert_allclose(r**n - compressed_top, loss, atol=1e-13)
    return max_density_deviation


def dyadic_tail(n, terms=70):
    """Return n^2 C(n)/alpha^2 and the absolute error bound from truncation."""
    total = sum(4.**(-j) * exp(n * log1p(-2.**(-j))) for j in range(1, terms + 1))
    return n*n*total, n*n*4.**(-terms)/3.


if __name__ == "__main__":
    colors = {size: check_coloring(size) for size in (3, 6, 28, 29, 30, 31, 32)}
    print("minimum count over all colors and lines", colors)
    eta, alpha, r = .07, .06, .9999
    print("sharp rank-two conditional deviation", check_finite(eta, eta, r, 0.))
    eps = (1. - r) * (eta - alpha) * (1. - alpha) / (32. * (1. + alpha))
    print("strictly positive spectrum, conditional deviation", eps,
          check_finite(eta, alpha, r, eps))
    for n in (256, 4096, 65536, 1048576):
        value, error = dyadic_tail(n)
        assert 1.3 < value < 1.5 and error < 1e-28
        print(f"n={n:7d} n^2 C(n)/alpha^2={value:.9f} truncation<={error:.2g}")
