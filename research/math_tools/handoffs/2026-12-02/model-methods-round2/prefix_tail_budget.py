"""Rational upper bound on a hidden low-energy tail from a fixed moment prefix."""

import argparse
from fractions import Fraction

from replay import shifted_legendre, uniform_moment


def evaluate(coefficients, point):
    value = Fraction(0)
    for coefficient in reversed(coefficients):
        value = point * value + coefficient
    return value


def tail_bound(order, threshold):
    """Return the bound and its cost for a common absolute raw-moment error."""
    if order < 0 or not Fraction(1, 2) < threshold <= 1:
        raise ValueError("need a nonnegative order and 1/2 < threshold <= 1")
    degree = order // 2
    kernel = [Fraction(0)] * (degree + 1)
    for j, poly in enumerate(shifted_legendre(degree)):
        factor = (2 * j + 1) * evaluate(poly, threshold)
        for i, value in enumerate(poly):
            kernel[i] += factor * value
    diagonal = evaluate(kernel, threshold)
    normalized = [value / diagonal for value in kernel]
    square = [Fraction(0)] * (2 * degree + 1)
    for i, left in enumerate(normalized):
        for j, right in enumerate(normalized):
            square[i + j] += left * right
    # Direct integration against the reference is independent of kernel evaluation.
    integral = sum(value * uniform_moment(k) for k, value in enumerate(square))
    assert integral == 1 / diagonal and evaluate(square, threshold) == 1
    # Both laws have mass one, so the zeroth raw moment has zero error.
    return integral, sum(abs(value) for value in square[1:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order", type=int)
    parser.add_argument("threshold", type=Fraction)
    args = parser.parse_args()
    upper, cost = tail_bound(args.order, args.threshold)
    print(f"tail upper = {upper} ({float(upper):.12g})")
    print(f"moment error multiplier = {cost} ({float(cost):.12g})")
