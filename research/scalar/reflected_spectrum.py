"""Positive-spectrum constraints from the 12-step thermal circle and two chain sets."""

from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t


def ratio_interval(numerators, denominators, confidence):
    """Fieller inversion retaining paired chain means and their covariance."""
    count = len(numerators)
    numerator, denominator = np.mean(numerators), np.mean(denominators)
    variance_n, covariance, _, variance_d = (
        np.cov(numerators, denominators, ddof=1).ravel() / count
    )
    critical = t.ppf((1 + confidence) / 2, count - 1) ** 2
    leading = denominator**2 - critical * variance_d
    linear = -2 * (numerator * denominator - critical * covariance)
    constant = numerator**2 - critical * variance_n
    discriminant = linear**2 - 4 * leading * constant
    if leading <= 0 or discriminant <= 0:
        raise ValueError("This data set does not give a bounded Fieller interval.")
    return np.array([-linear - np.sqrt(discriminant), -linear + np.sqrt(discriminant)]) / (2 * leading)


def near_ratio(r):
    return (1 + 2 * r - r**2) / np.sqrt(r * (1 + 3 * r))


def r_at_energy(energy):
    return 1 / (1 + 4 * np.sinh(energy) ** 2)


def min_weight_in_band(lower_energy, upper_energy, upper_r, upper_q):
    low_mass = upper_r / r_at_energy(lower_energy)
    high_mass = (upper_q - 1) / (near_ratio(r_at_energy(upper_energy)) - 1)
    return max(0.0, 1 - low_mass - high_mass)


def check_thermal_cone():
    energies = np.array([0.01, 0.23, 1.2, 2.3, 5.0])
    probabilities = np.array([0.02, 0.13, 0.5, 0.3, 0.05])
    r = r_at_energy(energies)
    q = near_ratio(r)
    assert np.allclose(r, np.cosh(energies) / np.cosh(3 * energies))
    assert np.allclose(q, np.cosh(4 * energies) / np.cosh(3 * energies))
    mean_r, mean_q = probabilities @ r, probabilities @ q
    assert mean_q > near_ratio(mean_r)
    for low in [0.1, 0.2, 0.6]:
        for high in [2, 3, 4]:
            truth = probabilities[(energies > low) & (energies < high)].sum()
            assert min_weight_in_band(low, high, mean_r, mean_q) <= truth


def report(path):
    chains = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf8")
    b1, b2, b4 = (chains[f"primary_b{k}"] for k in [1, 2, 4])
    assert len(chains) == 24
    r_interval = ratio_interval(b4, b2, 0.975)
    q_interval = ratio_interval(b1, b2, 0.975)
    upper_r, upper_q = r_interval[1], q_interval[1]
    lower_r = brentq(lambda r: near_ratio(r) - upper_q, 1e-12, 1)
    median_lower = np.arcsinh(0.5 * np.sqrt(1 / (2 * upper_r) - 1))
    median_upper = brentq(lambda e: near_ratio(r_at_energy(e)) - (2 * upper_q - 1), 0, 10)
    print(path.parent.name)
    print(f"97.5% paired Fieller R {r_interval}, Q {q_interval}")
    print(f"Joint nominal 95% spectral ratio [{lower_r:.7f}, {upper_r:.7f}]")
    print(f"Median transition energy [{median_lower:.6f}, {median_upper:.6f}] coarse units")
    print(f"Weight in (0.25, 4) >= {min_weight_in_band(0.25, 4, upper_r, upper_q):.6f}")


if __name__ == "__main__":
    check_thermal_cone()
    base = Path(__file__).resolve().parent / "reflected-sampling"
    for campaign in [base, base / "replication"]:
        report(campaign / "chains.csv")
