"""Finite character sums for the four-edge SU(2) Wilson ring."""

import math

import numpy as np
from scipy.linalg import eigh
from scipy.special import ive, logsumexp


def limits(ratio):
    root = math.sqrt(ratio * (1 + ratio))
    q = 1 / (1 + 2 * ratio + 2 * root)
    return q**1.5, q**2, 3 / (2 * root), 3 / (2 * root**2)


def ring(beta, ratio, width=9):
    """Truncate the electric multiplier. Entries of the magnetic factor are exact."""
    gamma = beta * ratio
    count = math.ceil(width * math.sqrt(beta) + 12)
    labels = np.arange(1, count + 1)
    electric = (ive(labels, beta) / ive(1, beta))**4
    root = np.sqrt(electric)

    def magnetic(shift):
        rows = labels[:, None] + shift
        cols = labels[None, :]
        return ive(np.abs(rows - cols), gamma) - ive(np.abs(rows + cols), gamma)

    center = magnetic(0)
    adjacent = (magnetic(-1) + magnetic(1)) / 2
    second = (magnetic(-2) + 2 * center + magnetic(2)) / 4
    transfer = root[:, None] * center * root
    values, vectors = eigh(transfer)
    first = values[-1]
    second_ratio = values[-2] / first
    ground = root * vectors[:, -1]
    insertion = beta * (center - adjacent)
    moment = float(ground @ insertion @ ground) / first
    square = beta**2 * (center - 2 * adjacent + second)
    variance = float(ground @ square @ ground) / first - moment**2
    projected = root * (insertion @ ground)
    line = float(vectors[:, -2] @ projected)**2 / (first * values[-2])
    step_vector = projected - moment * first * vectors[:, -1]
    one_step = float(step_vector @ step_vector) / first**2
    lattice_bound = (variance - one_step) / (line * (1 - second_ratio))

    # Independent angle quadrature for both the placement of the magnetic factors
    # and the matrix elements of the physical plaquette multiplication operator.
    angles = np.pi * (np.arange(4 * count) + .5) / (4 * count)
    sines = np.sqrt(2 / len(angles)) * np.sin(np.outer(angles, labels))
    magnetic_half = np.exp(-gamma * np.sin(angles / 2)**2)
    ground_angle = magnetic_half * (sines @ ground) / np.sqrt(first)
    excited_angle = magnetic_half * (sines @ (root * vectors[:, -2])) / np.sqrt(values[-2])
    plaquette = 2 * beta * np.sin(angles / 2)**2
    centered = (plaquette - moment) * ground_angle
    assert abs(np.vdot(ground_angle, ground_angle) - 1) < 1.e-9
    assert np.isclose(np.vdot(centered, centered), variance, rtol=2.e-8)
    assert np.isclose(np.vdot(excited_angle, centered)**2, line, rtol=2.e-8)
    assert np.isclose(np.vdot(ground_angle, plaquette * ground_angle), moment, rtol=2.e-9)

    selected = (values > 1.e-13 * first) & (values < (1 - 1.e-12) * first)
    weights = (vectors[:, selected].T @ projected)**2 / (first * values[selected])
    energy = -np.log(values[selected] / first)
    p = line / variance
    cutoff_error = (ive(count + 1, beta) / ive(1, beta))**4
    return first, second_ratio, moment, variance, p, lattice_bound, cutoff_error, energy, weights


def filtered_check(energies, weights):
    """Stress-test the finite spectral sum in log units even at long times."""
    minimum = energies.min()
    usable = weights > 0
    energies = energies[usable]
    log_weights = np.log(weights[usable])
    worst = 1.
    for start in [0, .1, 1, 20]:
        for step in [1.e-6, .125, 1, 8]:
            log_measure = log_weights - start * (energies - minimum)
            log_measure += np.log(-np.expm1(-step * energies))
            log_measure -= logsumexp(log_measure)
            bottom = np.argmin(energies)
            upper = np.exp(-log_measure[bottom])
            for n in [0, 1, 16, 256, 1.e7]:
                tilt = n * step * (energies - minimum)
                log_j = logsumexp(log_measure - 2 * tilt) - 2 * logsumexp(log_measure - tilt)
                value = np.exp(log_j)
                assert 1 - 1.e-12 <= value <= upper + 1.e-12
                worst = max(worst, value)
    return worst


def main():
    print("beta ratio lambda0   lambda1/lambda0  beta*mean(p)  beta^2 Var(p)  first weight     lattice sup J    real-step sample")
    for ratio, betas in [(1., (8, 32, 128, 512)), (.5, (128,)), (2., (128,))]:
        for beta in betas:
            first, gap, mean, var, p, bound, tail, energies, weights = ring(beta, ratio)
            assert tail < 1.e-15 and abs(weights.sum() / var - 1) < 1.e-6
            j = filtered_check(energies, weights)
            print(f"{beta:4d} {ratio:4.1f}  {first:.8f}  {gap:.8f}       "
                  f"{mean:11.8f}   {var:11.8f}  {p:.11f}    {bound:.11f}    {j:.11f}")
            if ratio == 1 and beta == 8:
                order = 4096
                single_step = 1 - bound * p * (1 - gap)
                product_bound = (1 - single_step**order) / (1 - gap**order)
                product_bound *= math.exp(-order * math.log(p))
                assert 400 < product_bound < 405
                print(f"  centered product of {order} rings, lattice sup J: {product_bound:.6f}")
        first, gap, mean, var = limits(ratio)
        print(f" lim {ratio:4.1f}  {first:.8f}  {gap:.8f}       "
              f"{mean:11.8f}   {var:11.8f}  1                1                1")


if __name__ == "__main__":
    main()
