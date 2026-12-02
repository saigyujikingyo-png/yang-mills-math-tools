"""Finite traces, SU(2) character sums, and explicit interacting bounds."""

import math

import numpy as np
from scipy.integrate import quad
from scipy.special import ive, logsumexp


def trace_check():
    energies = np.array([0., .48, .71, .99, 1.38, 2.05])
    a, length, width, shift, buffer, middle = .2, 120, 3, 2, 4, 7
    rng = np.random.default_rng(239715)
    field = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))

    def steps(n):
        return np.diag(np.exp(-n * a * energies))

    def double_word(h):
        c = steps(shift) @ field - field @ steps(shift)
        return steps(buffer) @ c.conj().T @ steps(h) @ c @ steps(buffer)

    d = 2 * (width + shift + buffer) + middle
    b = double_word(middle)
    z = np.trace(steps(length))
    p0 = 1. / z
    q = np.diag([0., 1., 1., 1., 1., 1.])
    exc = np.trace(q @ steps(length - d) @ b).real / z
    four = np.trace(steps(length - 2 * d) @ b @ b).real / z
    assert exc * exc <= (1 - p0) * four + 1e-14
    purity = np.trace(steps(2 * length)) / z ** 2
    entropy_half = 2 * np.log(np.trace(steps(length / 2))) - np.log(z)
    gap = energies[1]
    assert p0 ** 2 <= purity <= p0
    assert 1 - p0 <= np.exp((-gap * a * length + entropy_half) / 2)
    later = double_word(middle + 5)
    assert later[0, 0].real <= np.exp(-5 * a * gap) * b[0, 0].real
    # An arbitrary common scalar normalization of the transfer cancels.
    scale = .97
    rescaled = np.trace(q @ (scale ** (length - d) * steps(length - d))
                        @ (scale ** d * b)).real / (scale ** length * z)
    np.testing.assert_allclose(exc, rescaled, rtol=1e-13)
    print(f"finite matrix 1-p0={1-p0:.9g}  purity={purity:.9f}"
          f"  squared error / four-word bound={exc**2 / ((1-p0)*four):.6g}")


def rotor_logsum(area, beta):
    """log Z minus the extensive vacuum term and its derivative per face."""
    n = np.arange(1, 161)
    bessel = ive(n, beta)
    keep = bessel > 1e-200
    n, bessel = n[keep], bessel[keep]
    logs = area * (np.log(bessel) - np.log(bessel[0]))
    norm = logsumexp(logs)
    slopes = ive(n + 1, beta) / bessel + n / beta
    return norm, np.exp(logs - norm) @ (slopes - slopes[0])


def check_character_sums():
    n, beta = 8, 32.
    area = n ** 2
    full, half, quarter = [rotor_logsum(a, beta)[0]
                           for a in (area, area // 2, area // 4)]
    entropy = 2 * half - full
    cube = 4 * quarter - full

    def derivative(v):
        return area * (rotor_logsum(area // 4, v)[1] - rotor_logsum(area, v)[1])

    area_integral = quad(derivative, 0., beta, epsabs=1e-11)[0]
    np.testing.assert_allclose(cube, area_integral, rtol=1e-10)
    assert 0 < entropy < cube
    print(f"2D square  half-time S2={entropy:.9f}  square difference={cube:.9f}"
          f"  pressure integral error={abs(area_integral-cube):.2g}")
    for period in (1., 2., 4.):
        spins = np.arange(1., 161.)
        limit = np.exp(-logsumexp(-(spins ** 2 - 1.) * period ** 2 / 2))
        estimates = []
        for sites in (32, 64, 128):
            coupling = (sites / period) ** 2
            estimates.append(np.exp(-rotor_logsum(sites ** 2, coupling)[0]))
        assert abs(estimates[-1] - limit) < abs(estimates[0] - limit) + 1e-12
        print(f"2D vacuum weight at physical side {period:g}:"
              f" N=32 {estimates[0]:.9f}  N=128 {estimates[-1]:.9f}"
              f"  continuum {limit:.9f}")


def interacting_bounds():
    beta = .03
    q = 18 * math.tanh(beta)
    for n in (512, 1024):
        cubic_difference = 48 * beta * n ** 4 * q ** (n // 8 - 2) / (1 - q)
        print(f"4D isotropic beta={beta:g}  N={n}  cubic difference <= {cubic_difference:.5g}")
    theta, oscillation = .37, .03
    for k in (64, 128, 256):
        bound = 192 * k ** 4 * oscillation * theta ** (k // 3 - 2) / (1 - theta)
        print(f"continuous-time bound  k={k}  Vs=k^3  S2 <= {bound:.5g}")


if __name__ == "__main__":
    trace_check()
    check_character_sums()
    interacting_bounds()
