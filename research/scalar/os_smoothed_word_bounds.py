"""Check window extraction on exact finite transfers and a massless continuum field."""

from fractions import Fraction
from math import comb, exp, expm1, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad


def finite_transfer_checks():
    hadamard = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                         [1, 1, -1, -1], [1, -1, -1, 1]], dtype=object)
    rotation = hadamard * Fraction(1, 2)
    word = np.array([[Fraction(1 + 3*i - j + i*j, 13) for j in range(4)]
                     for i in range(4)], dtype=object)
    word_eigen = rotation.T @ word @ rotation
    band, buffer = 1, 2
    checks = 0
    for eigen in ([1, Fraction(7, 10), Fraction(2, 5), Fraction(1, 5)],
                  [1, Fraction(3, 5), Fraction(3, 5), Fraction(1, 4)]):
        transfer = rotation @ np.diag(eigen) @ rotation.T
        assert np.all(transfer > 0)
        powers = [np.linalg.matrix_power(transfer, k) for k in range(75)]
        for order in (1, 2, 3, 4):
            for stride in (1, 2):
                for extra in (0, 2):
                    period = 2*band + 2*buffer + 8*order*stride + extra
                    partition = np.trace(powers[period])
                    near = buffer + 2*order*stride
                    far = period - 2*band - buffer - 4*order*stride
                    block = word
                    for _ in range(order):
                        block = powers[stride] @ block - block @ powers[stride]
                    reflected = (np.trace(powers[near] @ block @ powers[far] @ block.T)
                                 / partition)
                    raw = Fraction(0)
                    for j in range(2*order + 1):
                        gap = near + j*stride
                        pair = np.trace(powers[gap] @ word @ powers[period-2*band-gap]
                                        @ word.T) / partition
                        raw += (-1)**j * comb(2*order, j) * pair
                    forward, backward, back_mass = (Fraction(0) for _ in range(3))
                    for i, upper in enumerate(eigen):
                        for j, lower in enumerate(eigen):
                            if lower >= upper:
                                continue
                            ratio = lower / Fraction(upper)
                            base = upper**(period-2*band) * ratio**buffer / partition
                            difference = (1 - ratio**stride)**(2*order)
                            forward += (base * word_eigen[j, i]**2 * difference
                                        * ratio**(2*order*stride))
                            backward += (base * word_eigen[i, j]**2 * difference
                                         * ratio**(far-buffer))
                            back_mass += base * word_eigen[i, j]**2
                    assert reflected == raw == forward + backward
                    assert 16**order * backward <= back_mass * Fraction(16, 27)**(2*order)
                    checks += 1
    return checks


PEAK = log(2)


def scan_integral(order, factor):
    """Integrate the positive density with breaks at the known maximum."""
    def integrand(u):
        if u <= 0:
            return 0.
        log_base = log(4.) - u + log(-expm1(-u))
        return exp(2 * order * log_base) * factor(u) / u

    bounds = (0., PEAK, 2*PEAK, 6., np.inf)
    return sum(quad(integrand, lo, hi, epsabs=1e-13, epsrel=2e-12)[0]
               for lo, hi in zip(bounds, bounds[1:]))


def window(h):
    if h <= .5 or h >= 2.:
        return 0.
    return sin(pi * log(2*h) / log(4))**2


def massless_check():
    # The reference gap is one physical time unit. Integrate in log(h) at fixed u=hE.
    nodes, weights = np.polynomial.legendre.leggauss(64)
    log_steps = log(2.) * nodes
    steps = np.exp(log_steps)
    scan_weights = log(2.) * weights * np.array([window(h) for h in steps])

    def mass_at(u):
        energies = u/steps
        return float(scan_weights @ (energies**2 * np.exp(-energies))) / (4*pi**2)

    target = quad(lambda e: e*exp(-e)*window(PEAK/e)/(4*pi**2),
                  PEAK/2, 2*PEAK, epsabs=1e-14)[0]
    assert target > 0 and abs(target - mass_at(PEAK)) < 1e-13
    print(f"Continuum massless window = {target:.10f}")
    rho = 6.
    gamma_fraction = quad(lambda e: rho**5/24 * e**4 * exp(-rho*e)*window(PEAK/e),
                          PEAK/2, 2*PEAK, epsabs=1e-14)[0]
    scaled = rho * PEAK / steps
    log_step_fraction = float(scan_weights @ (scaled**5 * np.exp(-scaled))) / 24
    assert abs(gamma_fraction - log_step_fraction) < 1e-13
    print(f"Spatially smeared trace UV window fraction (Gamma shape 5) = {gamma_fraction:.10f}")
    for order in (4, 16, 64, 256, 1024):
        norm = scan_integral(order, lambda u: 1.)
        scale_ratio = norm * PEAK * sqrt(2*order/pi)
        scan = scan_integral(order, mass_at)/norm
        print(f"n={order:4d}  c_n/leading={scale_ratio:.8f}  normalized scan={scan:.10f}")
    assert abs(scale_ratio - 1) < .002
    assert abs(scan/target - 1) < .001


if __name__ == "__main__":
    print(f"Exact transfer, backward bound and binomial checks = {finite_transfer_checks()}")
    massless_check()
