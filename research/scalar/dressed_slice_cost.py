"""Deterministic open-boundary, thermal slice and random-pin checks."""

from math import ceil, exp, log, pi, sqrt

import numpy as np
from scipy.special import ive


def square_transfer(beta, nodes):
    """One spatial SU(2) plaquette with four Wilson temporal faces per step."""
    theta = pi * np.arange(1, nodes + 1) / (nodes + 1)
    weights = 2 * np.sin(theta) ** 2 / (nodes + 1)
    irreps = np.arange(1, nodes + 1)
    waves = (np.sin(theta[:, None] * irreps) / np.sin(theta)[:, None]) * np.sqrt(weights[:, None])
    assert np.allclose(waves.T @ waves, np.eye(nodes), atol=1e-13)
    electric = (ive(irreps, beta) / ive(1, beta)) ** 4
    magnetic = np.exp(0.5 * beta * np.cos(theta))
    charged = magnetic[:, None] * waves
    return (charged * electric) @ charged.T, weights, 2 * np.cos(theta)


def square_check(beta, b, nodes=44):
    transfer, weights, character = square_transfer(beta, nodes)
    tb = np.linalg.matrix_power(transfer, b)
    reference = np.sqrt(weights)
    raw = tb @ reference
    open_law = raw ** 2 / np.dot(raw, raw)
    free = tb * reference[None, :] / raw[:, None]
    assert np.allclose(free.sum(axis=1), 1)
    ratios = []
    for count in (2 * b, 2 * b + 2):
        full = np.linalg.matrix_power(transfer, count)
        thermal = np.diag(full) / np.trace(full)
        if count == 2 * b:
            collision = (free ** 2 / weights).sum(axis=1)
        else:
            middle = np.linalg.matrix_power(transfer, count - 2 * b) / np.outer(reference, reference)
            collision = (free @ middle * free).sum(axis=1)
        density_ratio = collision / np.dot(open_law, collision)
        assert np.allclose(thermal / open_law, density_ratio, rtol=1e-12)
        affinity = np.dot(np.sqrt(thermal), np.sqrt(open_law))
        assert np.isclose(affinity, np.dot(open_law, np.sqrt(density_ratio)), atol=1e-14)
        # Computing differences via the square root avoids loss at affinity close to one.
        delta = np.sqrt(thermal) - np.sqrt(open_law)
        mean_difference = np.dot(delta * (np.sqrt(thermal) + np.sqrt(open_law)), character)
        rooted_cost = np.dot(delta, delta)
        leading_mean = 2 * (beta / 4) ** (4 * b + 1)
        leading_cost = (beta / 4) ** 2 * (ive(2, beta) / ive(1, beta)) ** (8 * b)
        assert mean_difference > 0
        ratios.append((mean_difference / leading_mean, rooted_cost / leading_cost))
    return np.array(ratios)


def positive_pin():
    """Half-period spatial translation, retaining the actual even-bridge weights."""
    sites, b, period = 8, 2, 7
    angles = 2 * pi * np.arange(sites) / sites
    magnetic = np.exp(0.25 * np.cos(2 * angles))
    thermal = magnetic[:, None] * np.exp(2 * np.cos(angles[:, None] - angles)) * magnetic
    thermal /= np.linalg.eigvalsh(thermal)[-1]
    swap = np.roll(np.eye(sites), sites // 2, axis=0)
    assert np.allclose(thermal @ swap, swap @ thermal)
    identity = np.eye(sites)
    short = np.linalg.matrix_power(thermal, b)
    even = short @ ((identity + swap) / 2)
    odd = short @ ((identity - swap) / 2)
    score = odd / even
    assert np.max(np.abs(score)) < 1.0
    rest = np.linalg.matrix_power(thermal, period - 2 * b)
    full = np.linalg.matrix_power(thermal, period)
    zplus = np.trace(full @ (identity + swap)) / 2
    r = np.trace(full @ (identity - swap)) / (2 * zplus)
    features = np.c_[np.cos(angles), np.sin(angles)]
    cross, fitted, residual = 0.0, 0.0, 0.0
    for y in range(sites):
        pin = even[:, y]
        measure = np.outer(pin, pin) * rest / zplus
        marginal = measure.sum(axis=1)
        fitted_coefficient, *_ = np.linalg.lstsq(
            np.sqrt(marginal)[:, None] * features, np.sqrt(marginal) * score[:, y], rcond=None
        )
        estimate = features @ fitted_coefficient
        fitted += estimate @ measure @ estimate
        cross += score[:, y] @ measure @ score[:, y]
        residual += marginal @ (score[:, y] - estimate) ** 2
    assert np.isclose(r, cross, rtol=1e-12)
    assert abs(sqrt(r) - sqrt(fitted)) <= sqrt(residual)
    return r, fitted, residual


def bose_sum(period, inverse, mass, cutoff):
    grid = np.arange(-cutoff, cutoff + 1, dtype=float)
    squares = grid ** 2
    norm_squares = squares[:, None, None] + squares[None, :, None] + squares[None, None, :]
    omega = np.sqrt(mass ** 2 + (2 * pi / period) ** 2 * norm_squares)
    if mass == 0:
        omega[cutoff, cutoff, cutoff] = np.inf
    return float(np.sum(-np.log1p(-np.exp(-inverse * omega))))


def gaussian_cost(period, t, mass):
    # In max-norm shell n there are 24n²+2 lattice vectors and |k| >= n.
    # The coordinate cutoff makes the omitted log sum <= the following geometric bound.
    inverse = min(4 * t, 2 * period, 2 * t + period)
    rate = 2 * pi * inverse / period
    cutoff = max(2, ceil((37 + 3 * log(1 + 1 / rate)) / rate))
    n = cutoff + 1
    q = exp(-rate)
    tail = (26 * q ** n / (1 - q ** n) *
            (n ** 2 / (1 - q) + 2 * n * q / (1 - q) ** 2 + q * (1 + q) / (1 - q) ** 3))
    opening = bose_sum(period, 4 * t, mass, cutoff) / 2
    finite = opening + bose_sum(period, 2 * period, mass, cutoff) / 2 - bose_sum(period, 2 * t + period, mass, cutoff)
    assert tail < 2e-8
    assert finite >= -2 * tail
    return opening, finite


def main():
    print("SU2 one-square beta, b, mean ratio, squared distance ratio (N=2b, 2b+2)")
    for b, betas in ((1, (0.24, 0.12, 0.08)), (2, (0.42, 0.34, 0.28))):
        for beta in betas:
            ratios = square_check(beta, b)
            repeat = square_check(beta, b, 52)
            assert np.allclose(ratios, repeat, rtol=4e-5)
            assert np.allclose(ratios, 1, rtol=0.15)
            print(beta, b, *(f"{x:.8g}" for x in ratios.ravel()))
    r, fitted, residual = positive_pin()
    print(f"Positive pin: actual odd/even={r:.9g}; two Fourier features Q={fitted:.9g}; residual={residual:.9g}")
    print("Gaussian scalar P, t, m, minus log fid squared to vacuum/thermal")
    for period in (32, 64, 128):
        for mass, t in ((0, 3.0), (0, period ** (2 / 3)), (0.7, 3.0), (0.7, 3 * log(period) / (4 * 0.7))):
            vacuum, original = gaussian_cost(period, t, mass)
            print(period, f"{t:.6g}", mass, f"{vacuum:.10g}", f"{original:.10g}")


if __name__ == "__main__":
    main()
