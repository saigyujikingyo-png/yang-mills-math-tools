"""Cross-check the tensor identity and the radial moment in ward_audit.md."""

from math import isclose, log, pi, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.special import kv


def integrate(function, lower, upper):
    return quad(function, lower, upper, epsabs=2e-12, epsrel=2e-12)[0]


def rest_polarizations(trace_weight, shear_weight):
    yield np.eye(3) * sqrt(trace_weight) / 3
    modes = [np.diag([1, -1, 0]) / sqrt(2), np.diag([1, 1, -2]) / sqrt(6)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        mode = np.zeros((3, 3))
        mode[i, j] = mode[j, i] = 1 / sqrt(2)
        modes.append(mode)
    for mode in modes:
        yield sqrt(2 * shear_weight) * mode


def tensor_spectrum(k, longitudinal_weight):
    masses = [0.7, 1.4, 1.7]
    trace_weights = [0.9, 0.4, 1.2]
    shear_weights = [0.2, 1.0, 0.5]
    eta = np.diag([1, -1, -1, -1])
    energies, weights = [], []
    for mass, trace_weight, shear_weight in zip(masses, trace_weights, shear_weights):
        energy = sqrt(mass**2 + k**2)
        boost = np.eye(4)
        boost[0, 0] = boost[3, 3] = energy / mass
        boost[3, 0] = boost[0, 3] = k / mass
        squares = np.zeros(3)
        for polarization in rest_polarizations(trace_weight, shear_weight):
            rest = np.zeros((4, 4))
            rest[1:, 1:] = polarization
            lab = boost @ rest @ boost.T
            squares += np.square([lab[0, 0], np.sum(eta * lab), lab[1, 2]])
        energies.append(energy)
        weights.append(squares / (2 * energy))
    null_p = np.array([k, 0, 0, k])
    null_tensor = sqrt(longitudinal_weight) * np.outer(null_p, null_p)
    squares = np.square([null_tensor[0, 0], np.sum(eta * null_tensor), null_tensor[1, 2]])
    energies.append(k)
    weights.append(squares / (2 * k))
    return np.array(energies), np.array(weights)


def check_tensor_identity(k):
    longitudinal_weight = 0.35
    energies, weights = tensor_spectrum(k, longitudinal_weight)
    x = Polynomial([0.0, 1.0])
    test = (x * (1 - x)) ** 5
    shifted_test = test.deriv(4) - 2 * k**2 * test.deriv(2) + k**4 * test

    def correlators(u):
        return np.exp(-(1 + u) * energies) @ weights

    def right_integrand(u):
        _, trace, shear = correlators(u)
        return k**4 * test(u) * (trace / 9 + 4 * shear / 3)

    left = integrate(lambda u: shifted_test(u) * correlators(u)[0], 0, 1)
    right = integrate(right_integrand, 0, 1)
    assert isclose(left, right, rel_tol=3e-8, abs_tol=8e-14), (left, right)
    scaled_energy = np.exp(-400 * (energies - k)) @ weights[:, 0]
    recovered = 2 * scaled_energy / k**3
    assert isclose(recovered, longitudinal_weight, rel_tol=2e-12), recovered
    return abs(left - right), recovered


def check_radial_moment():
    cutoff = 0.8
    masses = [0.08, 0.7, 1.8]
    trace_weights = [0.0002, 0.8, 1.1]

    def radial(r):
        return sum(mass * kv(1, r * mass) * weight
                   for mass, weight in zip(masses, trace_weights)) / (4 * pi**2 * r)

    def tail(y):
        return integrate(lambda u: u**4 * kv(1, u), y, np.inf)

    full_kernel_moment = tail(0.0)
    left = integrate(lambda r: r**5 * radial(r), cutoff, np.inf)
    right = sum(weight * tail(cutoff * mass) / mass**4
                for mass, weight in zip(masses, trace_weights)) / (4 * pi**2)
    assert isclose(full_kernel_moment, 16, rel_tol=2e-12)
    assert isclose(left, right, rel_tol=2e-12)
    return full_kernel_moment, left, right


def check_ultraviolet_coefficient():
    moment = integrate(lambda u: u**6 * kv(1, u), 0, np.inf)
    assert isclose(moment, 384, rel_tol=2e-12)
    log_inverse_distance = 1024

    def integrand(u):
        log_mass_squared = 2 * (log_inverse_distance + log(u))
        if log_mass_squared < 2:
            return 0
        return u**6 * kv(1, u) * (log_inverse_distance / log_mass_squared) ** 2

    scaled_result = integrate(integrand, 0, np.inf) / (2 * pi**2)
    expected_limit = 48 / pi**2
    assert isclose(scaled_result, expected_limit, rel_tol=0.004)
    return moment, scaled_result, expected_limit


if __name__ == "__main__":
    for momentum in (0.6, 1.0, 1.5):
        error, recovered_weight = check_tensor_identity(momentum)
        print(f"k={momentum:g}  weak residual={error:.3g}  null weight={recovered_weight:.12g}")
    moment, radial, spectral = check_radial_moment()
    print(f"F(0)={moment:.12g}  radial integral={radial:.12g}  spectral integral={spectral:.12g}")
    uv_moment, scaled, limit = check_ultraviolet_coefficient()
    print(f"UV kernel moment={uv_moment:.12g}  at log(1/r)=1024: {scaled:.9g}  limit={limit:.9g}")
