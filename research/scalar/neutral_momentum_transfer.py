"""Deterministic checks for the projected Wilson-transfer comparisons and their free benchmark."""

from math import e, log, pi, sqrt, tanh

import numpy as np
from scipy.special import logsumexp


def short_arc_check():
    """Test the positive spectral comparison in log coordinates, also for widely separated levels."""
    logs = -np.array([0, 0.0003, 0.006, 0.032, 0.6, 4.0, 70.0])
    left, right = np.meshgrid(logs, logs, indexing="ij")
    z = right - left
    largest = 0.0
    for u, v in ((15, 53), (120, 40), (2500, 4800), (300000, 23450)):
        for b, order in ((1, 2), (2, 4)):
            short = 2
            margin = min(u, v) - short - order * b
            total = u + v
            log_endpoints = np.logaddexp(short * left + (total - short) * right,
                                         (total - short) * left + short * right)
            # 2 |sinh(bz/2)| = exp(b|z|/2) (1-exp(-b|z|)).
            nonzero = z != 0
            abs_bz = b * abs(z[nonzero])
            lhs = (u * left + v * right)[nonzero] + 2 * order * (
                abs_bz / 2 + np.log(-np.expm1(-abs_bz))
            )
            rhs = log_endpoints[nonzero] + 2 * order * log(2 * order * b / (e * margin))
            ratio = float(np.exp(np.max(lhs - rhs)))
            assert ratio <= 1 + 1e-12
            largest = max(largest, ratio)
    return largest


def parity_check(side):
    """A free isotropic 4D lattice scalar with one temporal difference at each end."""
    k = 2 * pi * np.fft.fftfreq(side)
    momenta = [k.reshape([side if j == i else 1 for j in range(4)]) for i in range(4)]
    terms = [4 * np.sin(y / 2) ** 2 for y in momenta]
    # Removing the constant mode is harmless after the temporal difference, even at mass zero.
    denominator = sum(terms)
    denominator[(0,) * 4] = 1
    design = terms[0] / denominator
    time_separation = 4
    # Forward-minus-backward across reflection yields minus the usual stationary finite difference.
    fixed_t = -np.sum(np.cos(momenta[0] * time_separation) * design, axis=0) / side
    shape = [side, 1, 1]
    indices = np.arange(side).reshape(shape)
    c0 = fixed_t.mean()
    opposite = (fixed_t * (-1) ** indices).mean()
    even = (fixed_t * (indices % 2 == 0)).mean()
    odd = (fixed_t * (indices % 2 == 1)).mean()
    assert c0 > 0 and even > 0 and odd > 0
    assert np.isclose(even, (c0 + opposite) / 2, atol=1e-16)
    assert np.isclose(odd, (c0 - opposite) / 2, atol=1e-16)
    return even / c0, odd / c0


def one_momentum_pair(side, mass):
    """Compute (7) by Fourier convolution and independently by positive matching."""
    assert side % 24 == 0
    q_index = (side // 12, side // 6, side // 12)
    grid = 2 * pi * np.fft.fftfreq(side)
    p = np.meshgrid(grid, grid, grid, indexing="ij", sparse=True)
    p2 = sum(k ** 2 for k in p)
    energy = np.sqrt(p2 + mass ** 2)
    # Singlet test weight after three spatial differences, one temporal difference, and a buffer.
    weight = np.exp(-p2 / 2) * (-np.expm1(-energy)) ** 2
    for k in p:
        weight *= (4 * np.sin(k / 2) ** 2) ** 4
    other_index = np.ix_(*[(i - np.arange(side)) % side for i in q_index])
    partner = energy[other_index]
    joint = weight * weight[other_index]
    allowed = joint > 0
    continuous_bottom = sqrt(4 * mass ** 2 + sum((2 * pi * i / side) ** 2 for i in q_index))
    grid_bottom = (energy + partner)[allowed].min()
    assert np.isclose(grid_bottom, continuous_bottom, atol=4e-15)

    damped = weight * np.exp(-3 * energy)
    position = np.fft.ifftn(damped)
    direct = np.mean(damped * damped[other_index])
    fourier = np.fft.fftn(position * position)[q_index]
    assert abs(fourier.imag) < 1e-14 and abs(direct - fourier.real) < 2e-11 * max(1, abs(direct))

    log_weight = np.log(joint[allowed])
    both_energies = (energy + partner)[allowed]
    effective = []
    for time in (16, 64, 512, 4096):
        l0 = logsumexp(log_weight - time * both_energies)
        l1 = logsumexp(log_weight - (time + 1) * both_energies)
        effective.append(l0 - l1)
    assert all(energy_bound >= continuous_bottom - 1e-10 for energy_bound in effective)
    assert all(v1 <= v0 + 1e-10 for v0, v1 in zip(effective, effective[1:]))
    return continuous_bottom, grid_bottom, direct, effective


def thermal_window_check(period):
    """A finite-volume scalar Gibbs trace with both signs of the energy difference in each mode."""
    mass = 0.35
    low, high = 0.5, 1.2
    t0, buffer, step = 1.0, 0.1, 0.5
    numbers = 2 * pi * np.arange(period) / period
    grid = numbers[(low <= numbers) & (numbers <= high)]
    momentum = np.meshgrid(grid, grid, grid, indexing="ij", sparse=True)
    energy = np.sqrt(mass ** 2 + sum(k ** 2 for k in momentum))
    energy_min, energy_max = sqrt(mass ** 2 + 3 * low ** 2), sqrt(mass ** 2 + 3 * high ** 2)
    d2 = np.ones_like(energy)
    for k in momentum:
        d2 *= (4 * np.sin(k / 2) ** 2) ** 4
    occupation = np.exp(-period * energy) / (-np.expm1(-period * energy))
    damp = t0 + 2 * buffer
    positive = d2 * np.exp(-damp * energy) * (-np.expm1(-step * energy)) ** 2 * (1 + occupation) / (2 * energy)
    negative = d2 * np.exp(damp * energy) * np.expm1(step * energy) ** 2 * occupation / (2 * energy)
    lower = (4 * np.sin(low / 2) ** 2) ** 12 * np.exp(-damp * energy_max) * (
        -np.expm1(-step * energy_min)
    ) ** 2 / (2 * energy_max)
    assert np.all((0.9 < energy) & (energy < 2.2))
    assert positive.min() >= lower and np.all(negative > 0)
    assert np.allclose(negative / positive, np.exp(-(period - 2 * damp - 2 * step) * energy),
                       rtol=2e-13, atol=1e-300)
    return energy.size, positive.min(), lower, np.max(negative / positive)


def main():
    print(f"Largest tested left/right ratio in (4): {short_arc_check():.9g}")
    print("Free 4D cube, half-shift parity fractions: L, even, odd")
    for side in (12, 18, 24, 40):
        print(side, *(f"{v:.10g}" for v in parity_check(side)))
    print("Single projected q=(pi/6, pi/3, pi/6): mass, exact edge, finite edge, "
          "density at t=3, effective energies at t=16,64,512,4096")
    for mass in (0, 0.35, 1.0):
        expected, observed, density, effective = one_momentum_pair(48, mass)
        print(f"{mass:g}", *(f"{v:.11g}" for v in (expected, observed, density, *effective)))
    print("Free thermal frequency window [0.9,2.2], U=[0.5,1.2]^3: physical period, "
          "number of frequencies, minimum normalized positive weight, common bound, maximum negative/positive")
    for period in (24, 48, 96, 192):
        count, smallest, lower, negative_ratio = thermal_window_check(period)
        print(period, count, *(f"{v:.9g}" for v in (smallest, lower, negative_ratio)))
    c = 18 * tanh(0.02)
    print(f"Full 4D SU2 at beta=0.02: row sum {c:.12g}, two-cluster rate >= {-2*log(c):.9f}/a")


if __name__ == "__main__":
    main()
