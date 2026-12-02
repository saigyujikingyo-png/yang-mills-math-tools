"""Finite-group Parseval, signed bisection, occupied-orbit spectra and registration."""

from itertools import product
from math import exp, log

import numpy as np
from scipy.stats import binom


def spin_lattice():
    sites = list(product(range(2), repeat=3))
    order = len(sites)
    states = 2 ** order
    masks = np.arange(states)
    counts = np.fromiter((int(x).bit_count() for x in masks), dtype=int)
    perm = []
    for shift in sites:
        target = [sites.index(tuple(a ^ b for a, b in zip(x, shift))) for x in sites]
        translated = sum(((masks >> i) & 1) << j for i, j in enumerate(target))
        perm.append(translated)
    phases = np.array([[(-1) ** sum(a * b for a, b in zip(k, g)) for g in sites] for k in sites])
    return sites, counts, np.array(perm), phases


def signed_block_check():
    sites, counts, perm, phases = spin_lattice()
    masks = np.arange(len(counts))
    distance = counts[masks[:, None] ^ masks[None, :]]
    excitation = exp(-0.48)

    def heat(n):
        p = excitation ** n
        return ((1 + p) / 2) ** (len(sites) - distance) * ((1 - p) / 2) ** distance

    def characters(t):
        orbit_kernel = np.array([heat(t)[:, indices] for indices in perm])
        return np.einsum("kg,gij->kij", phases / len(sites), orbit_kernel, optimize=True)

    b = 2
    first, second = characters(b), characters(2 * b)
    for k in range(len(sites)):
        assert np.allclose(first[k] @ first[k], second[k], rtol=5e-12, atol=2e-17)
    mixed = np.array([sum(k) >= 2 for k in sites])
    x, z = 37, 153
    mid_weight = first[0, x, :] * first[0, :, z] / second[0, x, z]
    assert np.isclose(mid_weight.sum(), 1)
    mid_terms = (first[mixed, x, :] / first[0, x, :]) * (first[mixed, :, z] / first[0, :, z])
    average = mid_terms @ mid_weight
    assert np.allclose(average, second[mixed, x, z] / second[0, x, z], atol=1e-15)
    lost = np.sum((mid_terms ** 2) @ mid_weight - average ** 2)
    two_copy = 0.5 * np.dot(mid_weight, np.sum((mid_terms[:, :, None] - mid_terms[:, None, :]) ** 2, axis=0) @ mid_weight)
    assert np.isclose(lost, two_copy, rtol=1e-12)
    mass = np.sum(second ** 2, axis=(1, 2))
    trace_sums = np.einsum("kij,ji->k", second, heat(2 * b))
    assert np.allclose(mass, trace_sums)
    ratio = mass[mixed].sum() / mass[~mixed].sum()

    spectra = np.zeros((len(sites) + 1, len(sites)), dtype=int)
    for state in masks:
        orbit = perm[:, state]
        if state != orbit.min():
            continue
        stabilizer = orbit == state
        spectra[counts[state]] += np.all(phases[:, stabilizer] == 1, axis=1)
    assert spectra.sum() == len(masks)
    assert np.allclose(mass, (excitation ** (4 * b * np.arange(len(sites) + 1))) @ spectra)
    d = len(sites) ** 2
    hidden = [((0, 0, 0), 0.0, 1), ((1, 0, 0), 0.001, 19), ((0, 1, 0), 0.017, 31)]
    by_sector = [[], []]
    for axis, energy, degeneracy in hidden:
        for kj, k in enumerate(sites):
            off_axis = sum(i ^ j for i, j in zip(axis, k)) >= 2
            for particles, multiplicity in enumerate(spectra[:, kj]):
                by_sector[int(off_axis)].append((exp(-b * (0.48 * particles + energy)), degeneracy * multiplicity))
    even, odd = [np.array(vals).T for vals in by_sector]
    q = excitation ** b
    # Both threshold functions are piecewise affine. Their combined break points suffice.
    thresholds = np.unique(np.r_[0, even[0], odd[0] / q])
    for t in thresholds:
        lhs = np.dot(np.maximum(0, odd[0] - q * t), odd[1])
        rhs = q * d * np.dot(np.maximum(0, even[0] - t), even[1])
        assert lhs <= rhs + 1e-10
    print(f"Eight-site orbit check: mixed/axial {ratio:.12g}, erased midpoint variance {lost:.12g}")
    print(f"Axial hidden-spectrum check: {len(thresholds)} threshold endpoints; multiplicity bound {d}")


def registration_error(volume, b, mass):
    pairs = volume // 2
    eta = exp(-mass * b)
    above, below = (1 + eta) ** 2 / 8, (1 - eta) ** 2 / 8
    informative = above + below
    k = np.arange(pairs + 1)
    wrong = binom.cdf((k - 1) // 2, k, above / informative)
    ties = np.where(k % 2 == 0, binom.pmf(k // 2, k, above / informative), 0)
    error = np.dot(binom.pmf(k, pairs, informative), wrong + 0.5 * ties)
    upper = 0.5 * (1 - eta * eta / 2) ** pairs
    assert 0 < error <= upper * (1 + 1e-11)
    return error, upper


def capped_wilson_configuration(side):
    coords = np.indices((side, side, side))
    x, y = coords[:2]
    first = (-1) ** (x * y + y * (y - 1) // 2)
    normal = first * np.roll(first, -1, axis=1)
    assert np.all(normal == (-1) ** (x + y))
    assert np.all(np.prod(first, axis=0) == 1)
    assert np.all(first == np.roll(first, 1, axis=2))
    self_trace = np.sum((2 * normal) ** 2)
    shifted_trace = np.sum((2 * normal) * np.roll(2 * normal, -1, axis=0))
    assert self_trace - shifted_trace == 8 * side ** 3
    return self_trace - shifted_trace


def main():
    signed_block_check()
    print("Two-position half-shift classification: spatial sites, exact optimal error, affinity bound")
    for v in (8, 64, 512, 4096):
        err, upper = registration_error(v, 2, 0.4)
        print(v, f"{err:.10g}", f"{upper:.10g}")
    for size in (8, 12):
        print(f"Actual SU2 center configuration side {size}: first signed pinned tube coefficient {capped_wilson_configuration(size)}")


if __name__ == "__main__":
    main()
