"""Check the Maxwell magnetic energy spectrum in units A=1 (standard library)."""

from fractions import Fraction
from math import factorial, isclose, pi


def simpson(func, left, right, panels=2048):
    assert panels > 0 and panels % 2 == 0
    step = (right - left) / panels
    odd = sum(func(left + j * step) for j in range(1, panels, 2))
    even = sum(func(left + j * step) for j in range(2, panels, 2))
    return step * (func(left) + func(right) + 4 * odd + 2 * even) / 3


def speed_fraction(speed):
    return (35 * speed**3 - 42 * speed**5 + 23 * speed**7) / 16


def fraction_from_two_photons(speed):
    # Energy share x has Beta(4,4) density. The angle cosine density is 3(1+c²)/8.
    def accept_share(share):
        product = share * (1 - share)
        cos_max = max(-1.0, min(1.0, 1 - (1 - speed**2) / (2 * product)))
        angular_cdf = 3 * (cos_max + cos_max**3 / 3 + 4 / 3) / 8
        return 140 * product**3 * angular_cdf

    if speed == 0 or speed == 1:
        return float(speed)
    return simpson(accept_share, (1 - speed) / 2, (1 + speed) / 2)


def position_kernel(time, radius):
    square = time**2 + radius**2
    return (square**2 + 2 * (time**2 - radius**2) ** 2) / (pi**4 * square**6)


def kernel_from_spectrum(time, radius):
    # Angular Fourier average is sinc(E*v*r). Its Laplace integral is elementary.
    def integrand(speed):
        freq = radius * speed
        if freq == 0:
            energy_integral = factorial(7) / time**8
        else:
            energy_integral = factorial(6) * complex(time, -freq) ** -7
            energy_integral = energy_integral.imag / freq
        radial = speed**2 * (15 - 30 * speed**2 + 23 * speed**4)
        return radial * energy_integral / (3840 * pi**4)

    return simpson(integrand, 0, 1)


def density_from_energy_split(energy, momentum):
    # Compare fixed (E, |P|) two-body phase space directly with the polynomial.
    if not 0 < momentum < energy:
        raise ValueError("Use an interior timelike point")

    def integrand(first):
        second = energy - first
        cos_angle = (momentum**2 - first**2 - second**2) / (2 * first * second)
        return (first * second) ** 2 * (1 + cos_angle**2)

    lower, upper = (energy - momentum) / 2, (energy + momentum) / 2
    return 2 * pi * simpson(integrand, lower, upper) / (4 * (2 * pi) ** 6 * momentum)


def main():
    assert speed_fraction(Fraction(1, 2)) == Fraction(415, 2048)
    mass = Fraction(15, 3) - Fraction(30, 5) + Fraction(23, 7)
    assert mass / 3840 == Fraction(1, 1680)
    print("v       angular CDF    two-photon integral")
    for speed in (0.25, 0.5, 0.75):
        actual = fraction_from_two_photons(speed)
        expected = speed_fraction(speed)
        assert isclose(actual, expected, abs_tol=2e-12)
        print(f"{speed:.2f}    {expected:.10f}   {actual:.10f}")
    print("t      r      K(t,r)            transformed density")
    for time, radius in ((1, 0), (1, 0.5), (1, 1), (0.75, 1.5), (1.5, 0.3)):
        actual = kernel_from_spectrum(time, radius)
        expected = position_kernel(time, radius)
        assert isclose(actual, expected, rel_tol=3e-11)
        print(f"{time:.2f}   {radius:.2f}   {expected:.11g}   {actual:.11g}")
    for energy, momentum in ((1.0, 0.1), (2.0, 0.9), (1.0, 0.999)):
        expected = 15 * energy**4 - 30 * energy**2 * momentum**2 + 23 * momentum**4
        assert isclose(density_from_energy_split(energy, momentum),
                       expected / (15360 * pi**5), rel_tol=3e-12)


if __name__ == "__main__":
    main()
