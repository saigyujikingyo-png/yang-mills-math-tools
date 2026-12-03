"""Exact finite-moment controls for the internal-model methods handoff."""

import argparse
import json
from fractions import Fraction as F
from math import comb


def uniform_moment(power):
    """Moment of the fixed gapped reference, uniform on [1/4, 1/2]."""
    return 4 * (F(1, 2) ** (power + 1) - F(1, 4) ** (power + 1)) / (power + 1)


def tail_moments(top):
    """Moments of Z=(1+X)/2, X distributed as (U+X')/2, U uniform."""
    x_moments = [F(1)]
    for k in range(1, top + 1):
        terms = (comb(k, i) * x_moments[i] / (k - i + 1) for i in range(k))
        x_moments.append(sum(terms) / (2**k - 1))
    return [sum(comb(k, i) * x_moments[i] for i in range(k + 1)) / 2**k
            for k in range(top + 1)]


def shifted_legendre(top):
    """Monomial coefficients of P_n(8x-3), orthogonal on [1/4, 1/2]."""
    polys = [[F(1)]]
    if top:
        polys.append([F(-3), F(8)])
    for n in range(1, top):
        result = [F(0)] * (n + 2)
        for j, value in enumerate(polys[n]):
            result[j] -= 3 * (2 * n + 1) * value
            result[j + 1] += 8 * (2 * n + 1) * value
        for j, value in enumerate(polys[n - 1]):
            result[j] -= n * value
        polys.append([value / (n + 1) for value in result])
    return polys


def matching_pair(k):
    eta = tail_moments(k + 1)
    basis = shifted_legendre(k + 1)
    coeffs = [F(0)] * (k + 1)
    sup_bound = F(0)
    for n in range(k + 1):
        weight = (2 * n + 1) * sum(a * eta[j] for j, a in enumerate(basis[n]))
        sup_bound += abs(weight)
        for j, a in enumerate(basis[n]):
            coeffs[j] += weight * a
    epsilon = 1 / (2 * sup_bound)
    reference = [uniform_moment(i) for i in range(k + 2)]
    alternative = []
    for i, moment in enumerate(reference):
        correction = sum(a * uniform_moment(i + j) for j, a in enumerate(coeffs))
        alternative.append(moment + epsilon * (eta[i] - correction))
    if reference[:k + 1] != alternative[:k + 1]:
        raise ArithmeticError("finite moments differ")
    next_delta = alternative[-1] - reference[-1]
    prediction = epsilon * sum(a * eta[j] for j, a in enumerate(basis[-1])) / basis[-1][-1]
    if next_delta != prediction or next_delta <= 0:
        raise ArithmeticError("first unused moment failed its independent identity")
    return reference, alternative, {"degree": k, "exact_equalities": k + 1,
                                    "tail_mass": str(epsilon), "next_difference": str(next_delta)}


def paired_circles():
    """Both circles read the same two base measures, tilted by the same D."""
    periods = (6, 12)
    reference, alternative, _ = matching_pair(sum(periods))
    normalizer = sum(reference[i] for i in (0, 6, 12, 18))
    if normalizer != sum(alternative[i] for i in (0, 6, 12, 18)):
        raise ArithmeticError("tilt normalization differs")
    count = 0
    for n, other in (periods, periods[::-1]):
        for k in range(n + 1):
            powers = (k, n - k, k + other, n - k + other)
            if sum(reference[i] for i in powers) != sum(alternative[i] for i in powers):
                raise ArithmeticError("paired-circle readouts differ")
            count += 1
    return {"periods": list(periods), "equal_kernel_readouts": count,
            "common_normalizer": str(normalizer)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", nargs="*", type=int, default=[0, 3, 8, 16, 24])
    args = parser.parse_args()
    if min(args.orders) < 0:
        parser.error("orders must be nonnegative")
    error_probability = F(1, 100)
    local_variance = error_probability * (1 - error_probability)
    print(json.dumps({"finite_prefixes": [matching_pair(k)[2] for k in args.orders],
                      "paired_circles": paired_circles(),
                      "two_correlated_bits": {"variance_of_first_bit": "1/4",
                                              "conditional_variance_given_second": str(local_variance),
                                              "conditional_variance_ratio": str(4 * local_variance)}},
                     indent=2))


if __name__ == "__main__":
    main()
