"""Check the spatial sampling identity with three momenta and a joint spectrum."""

from itertools import product

import numpy as np
from scipy.special import kve


def multiplier(momenta, plateau, cutoff):
    radius = np.linalg.norm(momenta, axis=-1)
    phase = np.clip((radius - plateau) / (cutoff - plateau), 0.0, 1.0)
    return (1 + np.cos(np.pi * phase)) / 2


def sample_multipliers(momenta, side, offset, plateau, cutoff):
    """Integrate the trigonometric polynomial on a shifted periodic grid."""
    spacing = 2 * np.pi / side
    indices = np.array(list(product(range(side), repeat=3)))
    grid = offset + spacing * indices
    band = range(-int(np.ceil(cutoff)), int(np.ceil(cutoff)) + 1)
    frequencies = np.array(list(product(band, repeat=3)))
    coefficients = multiplier(frequencies, plateau, cutoff)
    used = coefficients > 0.0
    samples = np.exp(-1j * (grid @ frequencies[used].T)) @ coefficients[used]
    samples /= (2 * np.pi) ** 3
    values = samples.reshape((side,) * 3)
    transformed = (2 * np.pi) ** 3 * np.fft.ifftn(values)
    return np.exp(1j * (momenta @ offset)) * transformed[tuple((momenta % side).T)]


def check_doubling():
    n0 = 16
    n = n0 * 2.0 ** np.arange(26)
    power, cap = 3, (4 / 3) ** 3
    log_cost = power * (2 * np.log1p(n) - np.log1p(2 * n))
    assert np.all(log_cost <= np.log(cap) + power * np.log(n))
    for mass in (0.0, 0.5):
        log_anchor = -mass * n0 - power * np.log1p(n0)
        bound = max(0., -(log_anchor + np.log(cap) + power * np.log(2 * n0)) / n0)
        accumulated = np.sum(2.0 ** -np.arange(1, len(n) + 1) * log_cost)
        partial = -(log_anchor + accumulated) / n0
        assert bound <= mass <= partial + 1e-13 and abs(partial - mass) < 1e-6
        if mass:
            assert bound > 0.32
        print(f"doubling check: threshold {mass:.1f}, certified lower {bound:.6f}")

    def log_transform(index):
        shifted = 1.0 + index
        argument = 2 * np.sqrt(shifted)
        return -0.5 * np.log(shifted) + np.log(kve(1, argument)) - argument

    large = 2**26
    log_j = log_transform(2 * large) - 2 * log_transform(large) + log_transform(0)
    thin_rate = log_j / np.sqrt(large)
    expected = 4 - 2 * np.sqrt(2)
    assert abs(thin_rate - expected) < 0.003
    print(f"thin spectral tail: log(J_n)/sqrt(n) {thin_rate:.6f}; limit {expected:.6f}")


def main():
    side, plateau, cutoff = 8, 1.5, 3.0
    offset = np.array([0.19, 0.28, -0.32])
    momenta = np.array(list(product(range(-10, 11), repeat=3)))
    exact = multiplier(momenta, plateau, cutoff)
    folded = (momenta + side // 2) % side - side // 2
    copies = np.exp(1j * ((momenta - folded) @ offset))
    copies *= multiplier(folded, plateau, cutoff)
    sampled = sample_multipliers(momenta, side, offset, plateau, cutoff)
    residual = np.max(np.abs(copies - sampled))
    assert residual < 2e-13

    # All momentum components occur in this vector, including copied high modes.
    energy = np.sqrt(0.45**2 + np.sum(momenta**2, axis=1))
    weight = (1 + 0.015 * energy**2) ** -2
    weight /= np.sum(weight)
    threshold = side - cutoff
    difference = sampled - exact
    assert np.max(np.abs(difference[energy < threshold])) < 2e-13
    assert np.max(np.abs(sampled[energy < plateau] - 1)) < 2e-13
    low_copy = energy[np.abs(difference) > 2e-12].min()
    assert low_copy >= threshold
    print(f"Fourier copy error {residual:.2e}; first copied energy {low_copy:.6f}")
    for t in (0.1, 0.5, 1.0):
        time_weight = np.exp(-t * energy) * weight
        excess = np.sum(time_weight * (np.abs(sampled)**2 - exact**2))
        orthogonal = np.sum(time_weight * np.abs(difference)**2)
        bound = np.exp(-t * threshold) * np.max(exact)**2
        assert abs(excess - orthogonal) < 2e-14 and 0 < excess <= bound
        print(f"t={t:.1f}: excess {excess:.8g}; upper bound {bound:.8g}")

    # A positive energy with a second low-energy minimum violates the cone.
    doubled = np.sqrt(0.45**2 + np.sum((side / np.pi * np.sin(np.pi * momenta / side))**2, axis=1))
    witness = np.all(momenta == [side, 0, 0], axis=1)
    copied_amplitude = np.abs(difference[witness]).item()
    assert doubled[witness].item() < plateau and abs(copied_amplitude - 1) < 2e-13
    print(f"off-cone control at (8,0,0): energy {doubled[witness].item():.2f}, "
          f"copied amplitude {copied_amplitude:.6f}")
    check_doubling()


if __name__ == "__main__":
    main()
