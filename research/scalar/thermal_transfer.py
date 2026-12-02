"""Check cyclic traces, the Wilson link influence count, and a massive lattice field."""

from collections import Counter
from itertools import product
from math import exp, isclose, log, pi

import numpy as np


def check_trace():
    energies = np.array([0, 1., 1.07])
    eigenvectors = np.column_stack([np.ones(3)/np.sqrt(3), np.array([1, -1, 0])/np.sqrt(2),
                                    np.array([1, 1, -2])/np.sqrt(6)])
    assert np.all((eigenvectors * np.exp(-energies)) @ eigenvectors.T > 0)
    probe = eigenvectors.T @ np.diag([1., -1., 0.]) @ eigenvectors
    period, step, start = 8., 1., 1.
    partition = np.exp(-period * energies).sum()

    def correlator(t):
        left = np.diag(np.exp(-(period-t) * energies))
        right = np.diag(np.exp(-t * energies))
        return np.trace(left @ probe @ right @ probe) / partition

    def parts(t):
        weights = []
        for i, j in ((0, 1), (1, 2)):
            delta = energies[j] - energies[i]
            factor = (-np.expm1(-step*delta)) * (-np.expm1(-(period-2*t-step)*delta))
            weights.append(exp(-period*energies[i] - t*delta) * factor * probe[i, j]**2 / partition)
        return np.asarray(weights)

    for t in (1., 2., 3.):
        assert isclose(parts(t).sum(), correlator(t)-correlator(t+step), abs_tol=1e-15)
        upper = exp(-(t-start)) * parts(start)[0] + parts(start)[1]
        assert parts(t).sum() <= upper + 1e-15
    assert parts(start)[1] > 0
    print(f"Three levels: vacuum gap=1, thermal difference=0.07, "
          f"anchored subgap weight={parts(start)[1]:.8e}")

    directions = np.array([[1., 2.], [2., 1.]])
    transfer = np.array([[0.85, 0.11], [0.11, 0.69]])
    r, n = 2, 3
    short = np.linalg.matrix_power(transfer, n)
    buffer = np.linalg.matrix_power(transfer, r)
    diagonal = np.diag(np.linalg.matrix_power(transfer, 2*r+n))
    sector_probability = diagonal / diagonal.sum()
    inside = np.zeros((2, 2))
    means = np.zeros((2, 2))
    for y, probability in enumerate(sector_probability):
        h = buffer[:, y]
        joint = (h[:, None] * short) * h[None, :] / diagonal[y]
        means[y] = joint.sum(axis=1) @ directions
        inside += probability * (directions.T @ joint @ directions
                                 - np.outer(means[y], means[y]))
    period_joint = short * np.linalg.matrix_power(transfer, 2*r).T / diagonal.sum()
    periodic_mean = period_joint.sum(axis=1) @ directions
    periodic_covariance = directions.T @ period_joint @ directions - np.outer(periodic_mean, periodic_mean)
    between = (means.T * sector_probability) @ means - np.outer(periodic_mean, periodic_mean)
    assert np.max(np.abs(periodic_covariance-inside-between)) < 1e-14


def check_finite_range_entropy():
    colors = 1024
    exponent = log(colors) - 3 - log(2) - log(54 * colors)/4
    assert exponent > 0.5
    for length in (4, 16, 28):
        clock = np.arange(length) % 3
        defect_count = np.count_nonzero((np.roll(clock, -1)-clock) % 3 != 1)
        assert defect_count == 1
        assert 3 * length**2 * defect_count == 3 * length**2
    print(f"Finite-range counterexample: small-active-density probability <= exp(-{exponent:.6f} L^3)")


def check_wilson_influences():
    for length in (3, 4, 6):
        dimension = 4
        origin = (0,) * dimension
        base_link = (origin, 0)
        count = Counter()
        units = np.eye(dimension, dtype=int)

        def shift(point, vector):
            return tuple((np.asarray(point) + vector) % length)

        for j in range(1, dimension):
            for corner in (origin, shift(origin, -units[j])):
                square = {(corner, 0), (shift(corner, units[0]), j),
                          (shift(corner, units[j]), 0), (corner, j)}
                assert base_link in square
                count.update(square - {base_link})
        assert sum(count.values()) == 18
        print(f"Wilson torus L={length}: plaquette incidences on one row={sum(count.values())}")


def gaussian_modes(period, spacing, mass):
    length = round(period / spacing)
    assert np.isclose(length * spacing, period)
    one_axis = (2 * np.sin(pi * np.arange(length) / length) / spacing)**2
    momentum_squared = (one_axis[:, None, None] + one_axis[None, :, None]
                        + one_axis[None, None, :])
    values, multiplicity = np.unique(momentum_squared.round(11), return_counts=True)
    energy = 2 / spacing * np.arcsinh(spacing * np.sqrt(mass**2 + values) / 2)
    residue = multiplicity * spacing / (2 * period**3 * np.sinh(spacing * energy))
    return energy, residue, multiplicity


def check_gaussian():
    mass, start, step, cutoff = 1., 0.5, 0.5, 1.5
    for period, spacing in product((4., 8., 16.), (0.5, 0.25)):
        energy, residue, multiplicity = gaussian_modes(period, spacing, mass)
        weights = residue / (-np.expm1(-period * energy))
        forward = weights @ np.exp(-start * energy)
        backward = weights @ np.exp(-(period-start) * energy)
        scattering_bound = 4 * forward * backward
        vacuum = residue @ np.exp(-start * energy)
        difference = 2 * (forward + backward)**2 - 2 * vacuum**2
        assert 2 * energy[0] > cutoff
        assert 0 < scattering_bound < difference
        log_partition = -multiplicity @ np.log1p(-np.exp(-period * energy))
        print(f"Gaussian P={period:g}, a={spacing:g}: log Z={log_partition:.8e}, "
              f"local-composite thermal shift={difference:.8e}, "
              f"subgap upper bound={scattering_bound:.8e}")
        if period / spacing <= 32:
            low = 0.
            for j, low_energy in enumerate(energy):
                gaps = energy[j+1:] - low_energy
                keep = gaps < cutoff
                gaps = gaps[keep]
                filter_weight = (-np.expm1(-step*gaps)
                                 * -np.expm1(-(period-2*start-step)*gaps))
                low += (4 * weights[j] * exp(-period*low_energy)
                        * (weights[j+1:][keep] @ (np.exp(-start*gaps) * filter_weight)))
            assert 0 < low <= scattering_bound

    period, spacing, time = 4., 0.25, 0.75
    length = round(period/spacing)
    temporal_momenta = 2*pi*np.arange(length)/period
    spatial_squared = (2*np.sin(pi/length)/spacing)**2
    inverse = 1 / (mass**2 + spatial_squared
                   + (2*np.sin(temporal_momenta*spacing/2)/spacing)**2)
    matsubara = np.cos(temporal_momenta*time) @ inverse / period
    energy = 2/spacing * np.arcsinh(spacing*np.sqrt(mass**2+spatial_squared)/2)
    image = (spacing / (2*np.sinh(spacing*energy))
             * (exp(-time*energy) + exp(-(period-time)*energy)) / -np.expm1(-period*energy))
    assert isclose(matsubara, image, abs_tol=1e-15)


if __name__ == "__main__":
    check_trace()
    check_finite_range_entropy()
    check_wilson_influences()
    check_gaussian()
