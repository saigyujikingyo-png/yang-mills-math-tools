"""Exact finite checks for compressed iterations and spectral finite differences."""

from fractions import Fraction
from itertools import product


def check_matrix(entries):
    a, c, b, d = entries
    x, y = Fraction(1), Fraction(0)
    exits = [y]
    assert max(abs(a) + abs(b), abs(c) + abs(d)) <= 1
    assert max(abs(a) + abs(c), abs(b) + abs(d)) <= 1
    checks = 0
    for k in range(1, 9):
        x, y = a * x + c * y, b * x + d * y
        exits.append(y)
        reentries = [a ** (k - 1 - j) * c * exits[j] for j in range(1, k)]
        assert x - a**k == sum(reentries)
        assert abs(a) ** k <= abs(x) + sum(map(abs, reentries))
        assert abs(y) <= min(1, k * abs(b))
        assert abs(y) <= abs(b) * sum(abs(d) ** j for j in range(k))
        assert (
            abs(x)
            >= abs(a) ** k
            - abs(c) * sum(min(1, j * abs(b)) for j in range(1, k))
            >= abs(a) ** k - Fraction(k * (k - 1), 2) * abs(b * c)
        )
        checks += 5
        if c == b and a >= 0 and d >= 0 and a * d >= b * b:
            assert x >= a**k
            checks += 1
    return checks


def check_nilpotent_counterexample():
    a = c = Fraction(1, 2)
    b = d = -Fraction(1, 2)
    assert (a * a + c * b, a * c + c * d, b * a + d * b, b * c + d * d) == (
        0, 0, 0, 0
    )
    assert a * a == -c * b == Fraction(1, 4)
    assert a * a + b * b == c * c + d * d == a * c + b * d == Fraction(1, 2)
    return 3


def check_scale_counterexample():
    """The limit uses a separate analytic proof. These are rational witnesses."""
    checks = 0
    for number_of_steps in (8, 16, 32, 64, 128):
        epsilon = Fraction(157, 100 * number_of_steps)
        a = 1 - epsilon**2
        x, y = Fraction(1), Fraction(0)
        for _ in range(number_of_steps):
            x, y = a * x + epsilon * y, -epsilon * x + a * y
        assert a * a + epsilon * epsilon <= 1
        assert abs(x) < Fraction(1, 20)
        assert abs(y) > Fraction(4, 5)
        assert a**number_of_steps > Fraction(7, 10)
        checks += 4
    return checks


def check_spectral_differences():
    checks = 0
    for denominator in range(2, 12):
        lattice_spacing = Fraction(1, denominator)
        eigenvalue = 1 - lattice_spacing**2
        correlations = [eigenvalue**n for n in range(12)]
        for order in range(1, 9):
            correlations = [
                right - left for left, right in zip(correlations, correlations[1:])
            ]
            for time, difference in enumerate(correlations):
                assert (-1) ** order * difference == (
                    eigenvalue**time * lattice_spacing ** (2 * order)
                )
                checks += 1
        assert (1 - eigenvalue) / lattice_spacing == lattice_spacing
        checks += 1
    return checks


if __name__ == "__main__":
    grid = tuple(Fraction(numerator, 4) for numerator in (-2, -1, 0, 1, 2))
    matrix_cases = tuple(product(grid, repeat=4))
    exact_checks = sum(check_matrix(entries) for entries in matrix_cases)
    exact_checks += check_nilpotent_counterexample() + check_scale_counterexample()
    exact_checks += check_spectral_differences()
    print(f"{len(matrix_cases)} contraction matrices, {exact_checks} exact check groups")
