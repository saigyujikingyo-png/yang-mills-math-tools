"""Check the four-dimensional point-observable examples in local_threshold.md."""

from functools import cache
from math import atan, exp, expm1, isclose, log, log1p, pi, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import k1, kve


@cache
def mixture_log_difference(time, mass_edge):
    """Return log(D(time)) + 2 mass_edge*time, omitting a common constant.

    Set b=ell=1.  The variable v resolves the saddle of exp(-1/r-2tr)
    at r=1/sqrt(2t). The logarithmic coordinates stabilize the time difference.
    """
    saddle_parameter = sqrt(2 * time)
    r_star = 1 / saddle_parameter
    width_scale = sqrt(saddle_parameter)

    def log_integrand(v):
        y = v / width_scale
        r = r_star * exp(y)
        mass = mass_edge + r
        bessel = kve(1, mass * time)
        ratio = (-2 * mass - 2 * log1p(1 / time)
                 + 2 * log(kve(1, mass * (time + 1)) / bessel))
        return (6 * log(mass) - 2 * log(time) + 2 * log(bessel)
                + log(-expm1(ratio)) + log(r)
                - 4 * saddle_parameter * sinh(y / 2)**2)

    baseline = log_integrand(0)
    upper = min(20, width_scale * log(1 / r_star))
    area = quad(lambda v: exp(log_integrand(v) - baseline), -20, upper,
                epsabs=1e-12, epsrel=1e-12)[0]
    return -2 * saddle_parameter + baseline - log(width_scale) + log(area)


def direct_mixture_difference(time, mass_edge):
    """Unscaled quadrature in mass space, for independent small-time checks."""
    def integrand(r):
        mass = mass_edge + r
        now = k1(time * mass) / time
        later = k1((time + 1) * mass) / (time + 1)
        return exp(-1 / r) * mass**6 * (now**2 - later**2)

    return quad(integrand, 0, 1, epsabs=1e-15, epsrel=1e-12)[0]


@cache
def improved_log_difference(time, order):
    """log D_N(t) + 2t for m=ell=1 from invariant two-body phase space."""
    power = 3 + 2 * order

    def integrand(x):
        # x=t*(sqrt(s)-2); t*(s/4-1) stays well conditioned.
        pair_mass = 2 + x / time
        scaled_excess = x * (4 + x / time) / 4
        bessel = kve(1, pair_mass * time)
        ratio = (-pair_mass - log1p(1 / time)
                 + log(kve(1, pair_mass * (time + 1)) / bessel))
        return (2 * pair_mass**2 * scaled_excess**(2 * order + 0.5)
                / sqrt(1 + scaled_excess / time) * sqrt(time) * bessel
                * exp(-x) * (-expm1(ratio)))

    coefficient = quad(integrand, 0, np.inf, epsabs=1e-11, epsrel=1e-11)[0]
    return log(coefficient) - power * log(time)


def log_j(log_difference, n):
    # t0=ell=1. Any linear threshold shift in log_difference cancels.
    return log_difference(1 + 2 * n) + log_difference(1) - 2 * log_difference(1 + n)


def check_gram_example():
    # G(z)=z on the unit disk, crossed point -1/3, M=1.
    radius_ratio = 1 / 3
    h = radius_ratio
    order = 0
    while radius_ratio**(order + 1) / (1 - radius_ratio) > h / 2 + 1e-15:
        order += 1
    gram = np.array([[(1 - 0.5**(i + j + 1)) / (i + j + 1)
                      for j in range(order + 1)] for i in range(order + 1)])
    eigenvalue = np.linalg.eigvalsh(gram)[0]
    eta = h * (1 - radius_ratio) / 2
    width = eta * sqrt(eigenvalue) / 4
    actual = quad(lambda t: (width * t)**2, 0.5, 1)[0]
    lower = eta**2 * eigenvalue * width**(2 * order) / 4
    assert order == 1 and actual >= lower > 0
    print(f"disk Gram example: N={order}, width={width:.6g}, "
          f"integral={actual:.6g}, lower bound={lower:.6g}")


def check_hardy_moment():
    # A free scalar has F=2m^2 and, omitting c2, W3=1/15 at every mass.
    for mass in (0.3, 1, 2):
        threshold = 4 * mass**2
        ward_value = 2 * mass**2

        def physical_density(s):
            return ward_value**2 * sqrt(1 - threshold / s) / s**3

        def angular_density(theta):
            z = np.exp(1j * theta)
            return abs((1 + z) * (1 - z)**1.5 * ward_value
                       / (sqrt(32) * threshold))**2

        moment = quad(physical_density, threshold, np.inf, epsabs=1e-12)[0]
        angular_norm = quad(angular_density, 0, 2 * pi, epsabs=1e-12)[0] / (2 * pi)
        crossed_square = ward_value**2 / (32 * threshold**2)
        assert isclose(moment, 1 / 15, abs_tol=1e-12)
        assert isclose(angular_norm, moment / pi, abs_tol=1e-12)
        assert isclose(crossed_square, 1 / 128, abs_tol=1e-14)
        assert moment >= pi * crossed_square
        for u in (0.1 * mass, mass, 4 * mass):
            v = mass * u
            angle_near = 2 * atan(sqrt(v / (2 * threshold)))
            angle_far = 2 * atan(sqrt(v / threshold))
            q = (angle_far - angle_near) / pi
            band = quad(physical_density, threshold + v / 2, threshold + v)[0] / pi
            arc = quad(angular_density, pi - angle_far, pi - angle_near)[0] / pi
            assert isclose(band, arc, rel_tol=1e-10)
            assert log(band / (angular_norm * q)) >= -1 + log(crossed_square / angular_norm) / q
        print(f"Hardy m={mass:g}: W3/c2={moment:.9f}, "
              f"crossed lower bound={pi * crossed_square:.9f}")


def main():
    coefficient = (4 - 2 * sqrt(2)) * sqrt(2)
    for mass_edge in (0, 0.4):
        for time in (1, 2, 5):
            shifted = mixture_log_difference(time, mass_edge)
            direct = direct_mixture_difference(time, mass_edge)
            assert isclose(shifted - 2 * mass_edge * time, log(direct), abs_tol=2e-11)
        f = lambda t: mixture_log_difference(t, mass_edge)
        rates = [log_j(f, n) / sqrt(n) for n in (10_000, 1_000_000, 10_000_000)]
        assert abs(rates[-1] - coefficient) < 0.035
        print(f"mixture m0={mass_edge:g}: log J_n / sqrt(n) = "
              + ", ".join(f"{r:.6f}" for r in rates) + f"; limit {coefficient:.6f}")
    for order in (0, 1, 3):
        f = lambda t: improved_log_difference(t, order)
        n = 4096
        slope = (log_j(f, 2 * n) - log_j(f, n)) / log(2)
        expected = 3 + 2 * order
        assert abs(slope - expected) < 0.004
        print(f"pure stress N={order}: doubling slope={slope:.6f}, limit={expected}")
    check_gram_example()
    check_hardy_moment()


if __name__ == "__main__":
    main()
