"""Check the finite trace, truncation bound and gapless positive spectral example."""

from math import exp, expm1, isclose, log

import numpy as np
from scipy.special import logsumexp


def sym_trace(transfer, band, steps, period, width, stride, order):
    """Trace both orientations by direct matrix multiplication."""
    power = np.linalg.matrix_power
    translation = power(transfer, stride)
    changed = band.copy()
    for _ in range(order):
        changed = translation @ changed - changed @ translation
    remaining = period - 2 * (width + order * stride + steps)
    first = power(transfer, steps)
    second = power(transfer, remaining // 2)
    numerator = 0j
    for orientation in [changed, changed.conj().T]:
        amplitude = first @ orientation @ second
        mapped = amplitude @ transfer if remaining % 2 else amplitude
        numerator += np.vdot(amplitude, mapped)
    assert abs(numerator.imag) <= 1e-12 * max(1.0, abs(numerator.real))
    return numerator.real / (2 * np.trace(power(transfer, period)).real)


def sym_spectrum(eigenvalues, band, steps, period, width, stride, order):
    total = 0.0
    if order == 0:
        total = sum(
            eigenvalue ** (period - 2 * width) * abs(band[i, i]) ** 2
            for i, eigenvalue in enumerate(eigenvalues)
        )
    for i, high in enumerate(eigenvalues):
        for j in range(i + 1, len(eigenvalues)):
            ratio = eigenvalues[j] / high
            amplitude = (abs(band[i, j]) ** 2 + abs(band[j, i]) ** 2) / 2
            arcs = ratio ** (2 * steps) + ratio ** (period - 2 * (width + order * stride + steps))
            total += high ** (period - 2 * width) * amplitude * (1 - ratio**stride) ** (2 * order) * arcs
    return total / sum(eigenvalues**period)


def phi(order, stride, time):
    if time == 0:
        return 1.0
    scale = 2 * order * stride
    return (time / (time + scale)) ** (time / stride) * (scale / (time + scale)) ** (2 * order)


def check_finite_transfer():
    rng = np.random.default_rng(191013)
    eigenvalues = np.array([1.0, 0.96, 0.75, 0.75, 0.3, 0.18])
    size = len(eigenvalues)
    unitary, _ = np.linalg.qr(rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size)))
    transfer = (unitary * eigenvalues) @ unitary.conj().T
    matrices = []
    for j in range(10):
        raw = rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))
        matrices.append(raw * 2.0**j)
    width, stride, buffer = 2, 2, 2
    for period in [61, 62]:
        for order in [1, 2, 3]:
            pairs = []
            cutoff = 3
            for steps in range(buffer, (period - 2 * width - 2 * order * stride - 2 * buffer) // 2 + 1):
                contributions = []
                for j, band in enumerate(matrices, start=1):
                    def pairing(power, position):
                        trace = sym_trace(transfer, band, position, period, width, stride, power)
                        spectrum = sym_spectrum(eigenvalues, unitary.conj().T @ band @ unitary,
                                                position, period, width, stride, power)
                        assert isclose(trace, spectrum, rel_tol=2e-11, abs_tol=2e-14)
                        return trace

                    contributions.append(2.0**(-j) * pairing(order, steps) / (1 + pairing(0, buffer)))
                forward = 2 * (steps - buffer)
                backward = period - 2 * width - 2 * order * stride - 2 * steps - 2 * buffer
                bound = 2.0**(-cutoff) * (phi(order, stride, forward) + phi(order, stride, backward))
                assert sum(contributions[cutoff:]) <= bound + 1e-14
                pairs.append(sum(contributions))
            assert np.all(np.diff(np.log(pairs), n=2) >= -1e-10)
    print("All complex transfer traces, positive tails and log-convexity checks passed.")


def soft_log_signal(time, count):
    energies = 2.0 ** (-np.arange(1, count + 1))
    log_weights = np.log(energies) + 2 * np.log(-np.expm1(-energies))
    return float(logsumexp(log_weights - 2 * time * energies))


def check_soft_spectrum():
    print("s      s^3 D(s)     all-word effective energy    first 4 words")
    for time in [16, 256, 4096, 65536]:
        log_d = soft_log_signal(time, 140)
        effective = (log_d - soft_log_signal(time + 1, 140)) / 2
        truncated = (soft_log_signal(time, 4) - soft_log_signal(time + 1, 4)) / 2
        scaled = exp(3 * log(time) + log_d)
        assert 0.3 < scaled < 0.4
        assert effective < 2 / time
        print(f"{time:<6d} {scaled:10.7f} {effective:20.10f} {truncated:18.10f}")
    assert isclose(truncated, 1 / 16, abs_tol=1e-11)
    energies = np.array([0.3, 0.7, 2.2])
    base = np.array([0.05, 0.2, 0.15]) * 2 * np.expm1(-energies)**2 / energies
    u = -np.expm1(-energies) / energies
    log_moments = [logsumexp(np.log(base) + 2 * order * np.log(u)) for order in range(121)]
    ratios = np.exp(np.diff(log_moments))
    assert np.all(np.diff(ratios) >= -1e-13)
    assert isclose(ratios[-1], (-expm1(-0.3) / 0.3) ** 2, rel_tol=1e-11)


if __name__ == "__main__":
    check_finite_transfer()
    check_soft_spectrum()
