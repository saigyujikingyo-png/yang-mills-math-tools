"""One-point positive bounds on a phase-selected continuum of exact energies."""

from math import erf, exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def log_gram(time, strength):
    """Log of the normalized true positive integral with one time difference."""
    z = min(1.0, time / strength)
    mode = 1.0 - z
    scale = max(1.0, sqrt(strength), 2 * (time - strength * z))
    low, high = max(-100.0, -mode * scale), min(100.0, z * scale)
    points, weights = roots_legendre(64)
    cutoff = min(2 * time, 65.0)
    w = (points + 1) * cutoff / 2
    weighted_x = weights * np.exp(-w) * (cutoff / (4 * time))

    def integrand(v):
        shift = v / scale
        energy = mode + shift + w / (2 * time)
        time_difference = np.dot(weighted_x, np.expm1(-energy) ** 2)
        change = -strength * shift**2 + (2 * strength * z - 2 * time) * shift
        return exp(change) * time_difference

    area = (quad(integrand, low, 0, epsabs=1e-25)[0] +
            quad(integrand, 0, high, epsabs=1e-25)[0]) / scale
    normalization = sqrt(pi / strength) * erf(sqrt(strength)) / 2
    return -strength * z**2 - 2 * time * mode + log(area / normalization)


def check_direct():
    for time, strength in [(1.1, 0.5), (1.1, 3.0), (2.4, 10.0)]:
        def source(xi):
            def energy_density(x):
                energy = xi + x
                return exp(-2 * time * energy) * np.expm1(-energy) ** 2
            return exp(-strength * (1 - xi)**2) * quad(energy_density, 0, 1)[0]

        direct = quad(source, 0, 1)[0] / quad(lambda xi: exp(-strength * (1 - xi)**2), 0, 1)[0]
        np.testing.assert_allclose(log_gram(time, strength), log(direct), atol=5e-13)


if __name__ == "__main__":
    check_direct()
    time = 100_000.0
    print("M/s   absolute rate    exact limit     one-step energy    exact limit")
    for ratio in [0.25, 0.5, 1.0, 2.0, 4.0]:
        strength = ratio * time
        log_g = log_gram(time, strength)
        rate = -log_g / (2 * time)
        slope = (log_g - log_gram(time + 1, strength)) / 2
        target = ratio / 2 if ratio < 1 else 1 - 1 / (2 * ratio)
        target_slope = max(0.0, 1 - 1 / ratio)
        print(f"{ratio:<4g} {rate:14.8f} {target:14.8f} {slope:17.8f} {target_slope:14.8f}")
        assert abs(rate - target) < 0.0003
        assert abs(slope - target_slope) < 0.005
