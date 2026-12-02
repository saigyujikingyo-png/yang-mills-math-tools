"""Low-energy localization bounds and a compact massless-field comparison."""

from math import log, pi, sin

from scipy.integrate import quad


def sinc(x):
    return sin(x) / x if x else 1.0


def localization_bound(du, time_to_diameter=1.0):
    """Bound the normalized forward-plus-adjoint low-energy weight."""
    if du < 0 or time_to_diameter <= 0:
        raise ValueError("positive averaging time and nonnegative energy required")
    x = time_to_diameter
    if x * du >= 2 * pi:
        return 1.0
    volume_by_time = 1 / x + 1.5 + x + x**2 / 4
    bound = 2 / (3 * pi) * volume_by_time * (du / sinc(x * du / 2))**2
    return min(1.0, bound)


def triangular_probability(du):
    """Exact massless shell integral for a triangular time test at a spatial point."""
    if du < 0:
        raise ValueError("nonnegative energy required")
    integral, _ = quad(lambda v: v * sinc(v / 2)**4, 0, du / 2)
    return integral / (4 * log(2))


if __name__ == "__main__":
    print("D*u     localized upper bound     massless triangular probe")
    for du in (0.05, 0.1, 0.25, 0.5, 0.75, 1.0):
        print(f"{du:4.2f}    {localization_bound(du):16.10f}"
              f"    {triangular_probability(du):24.10f}")
