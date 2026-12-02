"""Check a four-dimensional strong-coupling coefficient and two lattice control models."""

from itertools import product
from math import acosh, exp, isclose, log, pi, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e


def fourth_order_matrix(momentum):
    """Münster (28), coefficient of u^4 with its momentum-independent identity removed."""
    momentum = np.asarray(momentum)
    cosines = 2 * np.cos(momentum / 2)
    direction_mixing = np.outer(cosines, cosines) - np.diag(cosines**2)
    lattice_momentum_squared = np.sum((2 * np.sin(momentum / 2))**2)
    return np.eye(3) * lattice_momentum_squared - 2 * direction_mixing


def check_wilson_coefficient():
    at_rest, vectors = np.linalg.eigh(fourth_order_matrix(np.zeros(3)))
    assert np.allclose(at_rest, [-16, 8, 8])
    assert np.allclose(vectors[:, 0]**2, 1 / 3)
    for momentum in product(np.linspace(0, pi, 11), repeat=3):
        excess = np.linalg.eigvalsh(fourth_order_matrix(momentum))[0] - at_rest[0]
        lattice_squared = np.sum((2 * np.sin(np.asarray(momentum) / 2))**2)
        assert excess >= lattice_squared - 4e-14
    for direction in ([1, 0, 0], [1, 1, 0], [1, 1, 1]):
        momentum = np.asarray(direction) * 0.001 / np.linalg.norm(direction)
        curvature = (np.linalg.eigvalsh(fourth_order_matrix(momentum))[0] - at_rest[0])
        curvature /= momentum @ momentum
        assert isclose(curvature, 7 / 3, abs_tol=5e-7)
        print(f"Wilson fourth-order coefficient, direction {direction}: {curvature:.8f}")


def band_factor(time, curvature, length):
    """One-band local correlator after removing exp(-mass*time)."""
    if length is None:
        return i0e(curvature * time)**3
    momenta = 2 * pi * np.arange(length) / length
    return np.mean(np.exp(-2 * curvature * time * np.sin(momenta / 2)**2))**3


def check_control_band():
    mass, curvature = 0.8, 0.4
    for length in (None, 8, 16, 32):
        def difference(time):
            return (band_factor(time, curvature, length)
                    - exp(-mass) * band_factor(time + 1, curvature, length))

        def doubling(time):
            return difference(0) * difference(2 * time) / difference(time)**2

        if length is None:
            laplace_constant = (1 - exp(-mass)) / (difference(0) * (2 * pi * curvature)**1.5)
            expected = 1 / (2**1.5 * laplace_constant)
            ratio = doubling(100_000) / 100_000**1.5
            assert isclose(ratio, expected, rel_tol=1e-4)
            print(f"Infinite control band: J_n/n^(3/2) = {ratio:.8f}, limit {expected:.8f}")
        else:
            atom_inverse = difference(0) * length**3 / (1 - exp(-mass))
            assert isclose(doubling(100_000), atom_inverse, rel_tol=1e-12)
            for time in (1, 10, 100, 1_000, 100_000):
                assert 1 - 1e-12 <= doubling(time) <= atom_inverse * (1 + 1e-12)
            print(f"Periodic control band L={length}: J_10={doubling(10):.6f}, "
                  f"J_100000={doubling(100_000):.6f}, 1/w_L={atom_inverse:.6f}")


def gaussian_energy(spatial_cosines):
    x, y, z = spatial_cosines
    total = x + y + z
    a = 30 - 4 * total + x*y + y*z + x*z
    gamma = 4 - total
    return acosh(a / gamma)


def check_isotropic_counterexample():
    rest = gaussian_energy([1, 1, 1])
    corner = gaussian_energy([-1, -1, -1])
    assert isclose(rest, acosh(21))
    assert isclose(corner, acosh(45 / 7))
    assert corner < rest
    for cosines in product(np.linspace(-1, 1, 9), repeat=3):
        assert gaussian_energy(cosines) >= corner - 1e-14
    spatial_cosines = np.array([0.4, -0.3, 0.7])
    total = spatial_cosines.sum()
    a = 30 - 4 * total + sum(spatial_cosines[i] * spatial_cosines[j]
                              for i, j in ((0, 1), (0, 2), (1, 2)))
    gamma = 4 - total
    energy = gaussian_energy(spatial_cosines)
    angles = 2 * pi * np.arange(1024) / 1024
    for time in (0, 1, 2, 3, 4):
        integral = np.mean(np.cos(time * angles) / (a - gamma * np.cos(angles)))
        exact = exp(-time * energy) / sqrt(a*a - gamma*gamma)
        assert isclose(integral, exact, abs_tol=1e-16)
    print(f"Hypercubic Gaussian: E(0)={rest:.8f}, E(pi,pi,pi)={corner:.8f}")


def check_thin_mass_saddle():
    """The thin-mass contribution after the spatial integral, to bounded factors."""
    def scaled_log(time):
        fourth_root = time**0.25
        # s=exp(y/n^(1/4))/sqrt(n), removing the saddle height exp(-2 sqrt(n)).
        upper = min(15, fourth_root * log(0.1 * sqrt(time)))
        area = quad(lambda y: exp(y / fourth_root
                                  - 4 * sqrt(time) * sinh(y / (2 * fourth_root))**2),
                    -15, upper, epsabs=1e-12, epsrel=1e-12)[0]
        return -2 * sqrt(time) - 2.25 * log(time) + log(area)

    time = 100_000_000
    slope = (scaled_log(2 * time) - 2 * scaled_log(time)) / sqrt(time)
    expected = 4 - 2 * sqrt(2)
    assert isclose(slope, expected, abs_tol=0.005)
    print(f"Thin-mass saddle: log-doubling/sqrt(n) = {slope:.8f}, limit {expected:.8f}")


if __name__ == "__main__":
    check_wilson_coefficient()
    check_control_band()
    check_isotropic_counterexample()
    check_thin_mass_saddle()
