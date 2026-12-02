"""Check the Wilson link and two-boundary identities in infrared_identity.md."""

from math import cos, exp, isclose, log, pi, sin, sqrt, tanh

import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def haar_angle(integrand):
    return quad(lambda angle: (2 / pi) * sin(angle)**2 * integrand(angle),
                0, pi, epsabs=3e-13, epsrel=3e-13)[0]


def log_partition(r):
    if r < 1e-6:
        return r**2 / 8
    return log(2 * ive(1, r) / r) + r


def mean_projection(r):
    if r < 1e-6:
        return r / 4
    return ive(2, r) / ive(1, r)


def check_link_identity():
    strength, alignment = 3.7, -0.4

    def terms(angle):
        x = cos(angle)
        mean = alignment * x
        square = mean**2 + (1 - alignment**2) * (1 - x**2) / 3
        density = exp(strength * x - log_partition(strength))
        return density * ((3 + strength * x) * square - strength * alignment * mean), density * (1 - square)

    left = haar_angle(lambda angle: terms(angle)[0])
    right = haar_angle(lambda angle: terms(angle)[1])
    assert isclose(left, right, abs_tol=2e-12)
    return abs(left - right)


def electric_plaquette(beta):
    def moments(angle):
        r = 2 * beta * cos(angle / 2)
        density = exp(log_partition(r) - 2 * log_partition(beta))
        return density, density * (1 - mean_projection(r)**2)

    assert isclose(haar_angle(lambda angle: moments(angle)[0]), 1, abs_tol=2e-12)
    one_link = haar_angle(lambda angle: moments(angle)[1])
    four_links = 1 - (1 - one_link)**4
    mass = -4 * log(mean_projection(beta))
    assert one_link <= four_links <= tanh(mass) + 2e-13
    assert one_link / 4 >= 1 / (1e4 * (1 + 2 * beta)**2)
    return mass, one_link, four_links, tanh(mass)


def check_bridge_and_periodic():
    kernel = np.array([[0.65, 0.25, 0.10], [0.25, 0.47, 0.28], [0.10, 0.28, 0.62]])
    field = np.array([-1.0, 0.2, 0.8])
    square = kernel @ kernel
    identity = np.eye(len(field))
    conditional = (kernel @ np.diag(field) @ kernel) / square
    second = (kernel @ np.diag(field**2) @ kernel) / square
    conditional_variance = second - conditional**2
    endpoint_law = square / len(field)
    v = np.sum(endpoint_law * conditional_variance)
    g = np.linalg.solve(identity + square, kernel @ field)
    correction = np.sum(endpoint_law * (conditional - g[:, None] - g[None, :])**2)
    multiplier = field @ (identity - square) @ np.linalg.solve(identity + square, field) / len(field)
    assert abs(multiplier - v - correction) < 3e-14

    period = 8
    partition = np.trace(np.linalg.matrix_power(kernel, period))
    diagonal = np.diag(field)
    direct = 0.0
    for j in range(period // 2):
        left = np.linalg.matrix_power(kernel, period - 2 * j)
        right = np.linalg.matrix_power(kernel, 2 * j)
        direct += (-1)**j * np.trace(left @ diagonal @ right @ diagonal) / partition
    eigenvalues, eigenvectors = np.linalg.eigh(kernel)
    energies = -np.log(eigenvalues)
    matrix_elements = eigenvectors.T @ diagonal @ eigenvectors
    spectral = 0.0
    for i in range(len(field)):
        for j in range(i):
            weight = (eigenvalues[i]**period - eigenvalues[j]**period) / partition
            spectral += weight * tanh(energies[j] - energies[i]) * matrix_elements[i, j]**2
    circle_endpoints = square * np.linalg.matrix_power(kernel, period - 2).T / partition
    periodic_bound = np.sum(circle_endpoints * conditional_variance)
    assert abs(direct - spectral) < 3e-14 and spectral >= periodic_bound
    return v, correction, periodic_bound, spectral


if __name__ == "__main__":
    print(f"Wilson link SD residual {check_link_identity():.3g}")
    print(" beta        aE       4v_one      4v_four      tanh(aE)")
    for beta in (1, 2.6, 8, 30, 100):
        print(f"{beta:5g}" + "".join(f"{number:12.7f}" for number in electric_plaquette(beta)))
    v, correction, periodic, spectral = check_bridge_and_periodic()
    print(f"bridge variance {v:.9g}, nonlinear correction {correction:.9g}")
    print(f"periodic bridge {periodic:.9g}, periodic spectral sum {spectral:.9g}")
