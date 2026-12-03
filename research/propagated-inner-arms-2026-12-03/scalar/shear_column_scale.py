"""Rational checks for the physically rescaled Wilson column variance."""
from fractions import Fraction
import json

from .shear_column_wall import haar_upper, outward


def check():
    rows = {}
    for beta in (Fraction("2.299188"), Fraction("2.510363")):
        normalizer = haar_upper(2 * beta)
        rows[str(float(beta))] = outward(1 / (1 + normalizer), False, digits=10)
    # The two monomials are the smoothed two-step cost and the whole-step cost.
    checks = 0
    for d in (1, 2, 3, 4, 8, 16, 32, 64):
        maximizer = Fraction(d, d + 1)
        peak = maximizer**d * (1 - maximizer)
        for x in [Fraction(i, 64) for i in range(65)] + [maximizer]:
            cost = x**d * (1 - x)
            assert cost <= peak
            assert 2 * d * cost <= 1 - x**(2 * d)
            checks += 1
        assert 2 * d * peak == 2 * maximizer**(d+1)
    return {"coefficient_per_4d_lower": rows, "rational_scalar_checks": checks}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
