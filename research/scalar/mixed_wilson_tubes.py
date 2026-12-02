"""Exact seam coefficients, torus zero sets, and the single-plaquette transfer."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.special import ive


AXES = ((1, 0), (0, 1))
DIAGONALS = ((1, 1), (1, -1))


def seam_coefficients(directions):
    fourier = {(0, 0): Fraction(1)}
    for i, j in directions:
        updated = defaultdict(Fraction)
        for (u, v), c in fourier.items():
            updated[u, v] += c
            updated[u + i, v + j] -= c / 2
            updated[u - i, v - j] -= c / 2
        fourier = updated
    cubic = defaultdict(Fraction)
    for (i, j), c in fourier.items():
        cubic[tuple(sorted((abs(i), abs(j)), reverse=True))] += c
    return dict(sorted((k, v) for k, v in cubic.items() if v))


def grid_check(q):
    momenta = np.array(list(product(range(q), repeat=3)))
    angles = 2 * np.pi * momenta / q
    cosine = np.cos(angles)
    a = 1 - cosine
    two = a[:, 0] * a[:, 1]
    diamond = (cosine[:, 0] - cosine[:, 1])**2
    mixed = two * diamond
    total = np.zeros(len(momenta))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        total += a[:, i] * a[:, j] * (cosine[:, i] - cosine[:, j])**2
    axes = list(product((-1, 0, 1), repeat=3))
    lines = {tuple((h * np.asarray(u)) % q) for h in range(q) for u in axes}
    numerical = {tuple(p) for p, weight in zip(momenta, total) if weight < 1e-15}
    assert lines == numerical
    # At beta=0 a nonconstant Wilson elementary square has one Haar character
    # per spatial anchor and orientation. The translations on each orbit are regular.
    assert np.allclose(two.mean(), 1)
    assert np.allclose(mixed.mean(), .5 if q >= 4 else 0.)
    return two, diamond, mixed, len(lines)


def equality_test():
    q = 12
    p = np.array(list(product(range(q), repeat=3)))
    # A cubic-invariant distribution with correlations between the coordinates.
    energy = np.sum(1 - np.cos(2 * np.pi * p / q), axis=1)
    weight = np.exp(-energy**2 / 3)
    weight /= weight.sum()
    seam = lambda u, v: weight @ np.cos(2 * np.pi * (u*p[:, 0] + v*p[:, 1]) / q)
    d, b, x, _ = grid_check(q)
    for directions, values in [(AXES, d), (DIAGONALS, b), (AXES + DIAGONALS, x)]:
        coefficients = seam_coefficients(directions)
        measured = sum(float(c) * seam(*v) for v, c in coefficients.items())
        assert abs(measured - weight @ values) < 1e-13
    assert abs(2*weight@d + weight@b - 4*(1-seam(1, 0)) + 1-seam(2, 0)) < 1e-13


def finite_kernel_check():
    # A translation invariant strictly positive position kernel in three dimensions.
    q = 6
    p = np.array(list(product(range(q), repeat=3)))
    a = 2 * np.pi * p / q
    heat = np.exp(-.43 * np.sum(1 - np.cos(a), axis=1))
    source = ((1 + .15 * np.sum(np.cos(a), axis=1))**2) / len(p)
    for dirs in (AXES, DIAGONALS, AXES + DIAGONALS):
        chi = np.ones(len(p))
        for i, j in dirs:
            chi *= 1 - np.cos(i * a[:, 0] + j * a[:, 1])
        mass = source @ chi
        rayleigh = source @ (chi * heat) / mass
        n = 10
        # Frame of every translate of the same source, diagonal in momentum.
        lower = mass * rayleigh**n / source.max()
        assert lower <= chi @ heat**n + 1e-12


if __name__ == "__main__":
    for name, dirs in (("axis", AXES), ("diagonal", DIAGONALS), ("four", AXES + DIAGONALS)):
        print(name, " ".join(f"{k}:{v}" for k, v in seam_coefficients(dirs).items()))
    for q in (2, 3, 4, 7, 12):
        a, d, x, count = grid_check(q)
        print(f"order {q}: single-tube coefficients {a.mean():.4g}, "
              f"{d.mean():.4g}, {x.mean():.4g}; blind labels {count}/{q**3}")
    equality_test()
    finite_kernel_check()
    beta = .01
    print(f"one-step Haar plaquette electric eigenvalue at beta={beta}: "
          f"{(ive(2,beta)/ive(1,beta))**4:.12g}")
