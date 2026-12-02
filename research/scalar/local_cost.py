"""Reproduce constants for the four-dimensional free stress-trace examples."""

from fractions import Fraction as Q
from math import cos, factorial, pi


def exp_bounds(x):
    """Enclose exp(x) by a positive Taylor sum and its geometric tail."""
    assert 0 <= x <= 10
    term = total = Q(1)
    for n in range(1, 81):
        term *= x / n
        total += term
    first_omitted = term * x / 81
    return total, total + first_omitted / (1 - x / 82)


def partial_exp(x, degree):
    return sum(x**n / factorial(n) for n in range(degree + 1))


def derivative_sign(x):
    """Sign of x F'_5(x)-2F_5(x), using rational arithmetic."""
    criterion = partial_exp(x, 4) + x**5 / 48
    lower, upper = exp_bounds(x)
    if criterion > upper:
        return 1
    if criterion < lower:
        return -1
    raise ArithmeticError("exponential enclosure too wide")


def gamma_cdf_bounds(x, shape=5):
    lower, upper = exp_bounds(x)
    polynomial = partial_exp(x, shape - 1)
    return 1 - polynomial / lower, 1 - polynomial / upper


def quadratic_cost():
    left, right = Q(3), Q(7)
    assert derivative_sign(left) == 1 and derivative_sign(right) == -1
    for _ in range(47):
        middle = (left + right) / 2
        if derivative_sign(middle) > 0:
            left = middle
        else:
            right = middle
    c_min = 4 * gamma_cdf_bounds(left)[0] / right**2
    c_max = 4 * gamma_cdf_bounds(right)[1] / left**2
    assert Q(41837516822219, 10**13) < left < right < Q(41837516822221, 10**13)
    assert Q(930114007041, 10**13) < c_min < c_max < Q(930114007042, 10**13)
    return left, right, c_min, c_max


def integral_polynomial(coefficients):
    """Integral over [0,1], coefficients in ascending order."""
    return sum(Q(c, n + 1) for n, c in enumerate(coefficients))


def finite_time_witness():
    """Exact projection of exp(-10E) onto twenty slices in 1<τ<2."""
    count = 20
    target = Q(10)
    times = [1 + Q(j + 1, count + 1) for j in range(count)]
    rhs = [(time + target)**-8 for time in times]
    matrix = [[(s + t)**-8 for s in times] + [b] for t, b in zip(times, rhs)]
    for i in range(count):
        for j in range(i + 1, count):
            ratio = matrix[j][i] / matrix[i][i]
            for k in range(i + 1, count + 1):
                matrix[j][k] -= ratio * matrix[i][k]
    coeff = [Q(0)] * count
    for i in reversed(range(count)):
        tail = sum(matrix[i][j] * coeff[j] for j in range(i + 1, count))
        coeff[i] = (matrix[i][-1] - tail) / matrix[i][i]
    for t, b in zip(times, rhs):
        assert sum(a / (t + s)**8 for s, a in zip(times, coeff)) == b
    delta2 = 1 - (2 * target)**8 * sum(a * b for a, b in zip(coeff, rhs))
    assert Q(3, 100) < delta2 < Q(175, 1000)**2
    assert gamma_cdf_bounds(Q(10), 8)[0] > Q(883, 1000)**2
    lower = Q(63, 64) * (Q(883, 1000) - Q(175, 1000))**2 / Q(97, 100)
    assert lower > Q(1, 2)
    assert Q(99, 100) * lower > Q(1, 2)
    assert gamma_cdf_bounds(Q(2))[1] < Q(53, 1000)
    return lower, sum(abs(a) for a in coeff)


def simpson(func, a, b, panels=64):
    step = (b - a) / panels
    terms = (func(a + j * step) * (4 if j % 2 else 2) for j in range(1, panels))
    return step / 3 * (func(a) + func(b) + sum(terms))


def check_paired_frequencies():
    """Use a complex time Fourier component at +k and its conjugate at -k."""
    shift, k, u = 5.0, 0.75, 2.0

    def beam(t):
        return (t * (1 - t))**2 / 24

    def spectrum(energy):
        # The unmodulated beam is real and symmetric about its midpoint.
        freq = energy - shift
        return simpson(lambda t: beam(t) * cos(freq * (t - 0.5)), 0.0, 1.0)**2

    beam0 = simpson(lambda t: beam(t)**2, 0.0, 1.0, 512)
    beam1 = simpson(lambda t: (t * (1 - t) * (1 - 2*t) / 12)**2, 0.0, 1.0, 512)
    h1 = beam1 + shift**2 * beam0
    h2 = 1 / 720 + 6 * shift**2 * beam1 + shift**4 * beam0
    full_den = 2 * pi * (h2 - 2 * k**2 * h1 + k**4 * beam0)
    integrand = lambda e: (e**2 - k**2)**2 * spectrum(e)
    den = full_den - simpson(integrand, -k, k)
    right = simpson(integrand, k, u)
    left = simpson(integrand, -u, -k)
    assert right > 2 * left
    ratio = (left + right) / den
    zero = simpson(lambda e: e**4 * spectrum(e), -u, u) / (2 * pi * h2)
    assert 0 < ratio < zero < u**5 / (3600 * pi)
    return ratio, zero


def main():
    left, right, c_min, c_max = quadratic_cost()
    print(f"maximizing 2τu ≈ {float((left + right) / 2):.13f}")
    print(f"sharp low-energy coefficient / τ² ≈ {float((c_min + c_max) / 2):.13f}")
    t = Q(4, 3)
    heat_cost = t**2 * (2 / (2 + t))**5
    assert heat_cost == Q(432, 3125)
    print(f"sharp heat coefficient / τ² = {heat_cost}")
    # w(t)=t²(1−t)²/24 solves w''''=1 with clamped endpoints.
    area = integral_polynomial([0, 0, 1, -2, 1]) / 24
    energy = integral_polynomial([1, -12, 48, -72, 36]) / 144
    assert area == energy == Q(1, 720)
    radial_weight = integral_polynomial([0, 0, 1, 0, -2, 0, 1])
    assert radial_weight == Q(8, 105)
    print(f"beam integral and bending energy = {area}, radial weight = {radial_weight}")
    ratio, zero = check_paired_frequencies()
    print(f"paired-frequency example at k=0.75: {ratio:.8g}, k=0 comparison: {zero:.8g}")
    lower, magnitude = finite_time_witness()
    print(f"20-slice low-energy fraction ≥ {lower} ≈ {float(lower):.8f}")
    print(f"with smooth positive-time width 1/100 ≥ {float(Q(99, 100) * lower):.8f}")
    print(f"unnormalized projection coefficient sum ≈ {float(magnitude):.7g}")


if __name__ == "__main__":
    main()
