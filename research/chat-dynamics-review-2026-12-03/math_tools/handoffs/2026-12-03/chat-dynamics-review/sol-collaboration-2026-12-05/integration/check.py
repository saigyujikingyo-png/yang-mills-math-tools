#!/usr/bin/env python3
"""Check the scalar early-to-late comparison using exact rational arithmetic."""

import json
from fractions import Fraction
from itertools import product


def main():
    p_values = tuple(map(Fraction, (0, 1, 7, 4608)))
    a_values = (Fraction(0), Fraction(1, 1000), Fraction(1, 2), Fraction(1), Fraction(60))
    l_values = (Fraction(0), Fraction(1, 5), Fraction(6), Fraction(5000))
    t_values = (Fraction(1, 500), Fraction(1, 8), Fraction(1), Fraction(7), Fraction(10000))
    residual_checks = 0
    initial_checks = 0

    for p, a, l_value, t in product(p_values, a_values, l_values, t_values):
        b = max(p + 1, 2 * l_value)
        k = b - p / 2
        denominator = t * (1 + a * t / k)
        h = a + p / (2 * t) + k / denominator
        h_prime = -p / (2 * t * t) - k * (1 + 2 * a * t / k) / denominator**2
        assert h_prime + h * h - p * h / t >= a * a, (p, a, l_value, t)
        residual_checks += 1
        assert t * h >= b, (p, a, l_value, t)
        initial_checks += 1

    result = {
        "passed": residual_checks + initial_checks,
        "checks": {
            "supersolution differential inequality": residual_checks,
            "initial bound t*h(t) >= B": initial_checks,
        },
        "parameters": {
            "p": [str(p) for p in p_values],
            "A": [str(a) for a in a_values],
            "L": [str(l_value) for l_value in l_values],
            "t": [str(t) for t in t_values],
        },
        "scope": "Exact Fraction arithmetic for a scalar comparison. No Wilson chain.",
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
