"""Finite exact controls and one-dimensional quadrature for the audit notes."""

from fractions import Fraction as F
from itertools import product
import json
from math import exp, log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad


def bridge_control():
    rare = F(1, 100)
    states = list(product(range(2), repeat=2))
    stationary = [(rare if r else 1 - rare) / 2 for r, _ in states]
    count = 0
    for x, m in product((F(1, 10), F(9, 10), F(999999, 1000000)), (1, 5, 27)):
        lag = x**m
        transition = [
            [lag * (r == s) / 2 + (1 - lag) * p for (s, _), p in zip(states, stationary)]
            for r, _ in states
        ]
        for event in product((0, 1), repeat=len(states)):
            p_event = sum(p * takes for p, takes in zip(stationary, event))
            if not 0 < p_event <= F(1, 2):
                continue
            h = [sum(chance * takes for chance, takes in zip(row, event)) for row in transition]
            weights = [p * value**2 for p, value in zip(stationary, h)]
            normalizer = sum(weights)
            bridge_return = sum(weight * takes for weight, takes in zip(weights, event)) / normalizer
            assert bridge_return >= normalizer / p_event
            if p_event == F(1, 2):
                tv = sum(abs(weight / normalizer - p) for weight, p in zip(weights, stationary)) / 2
                assert tv <= 3 * rare
            if event == (0, 0, 1, 1) and x > F(99, 100):
                assert bridge_return > F(999, 1000)
            count += 1
    print(f"Bridge checks over {count} exact event cases")
    return count


def normalized_row_control():
    count = 0
    for a, b in [(F(1, 2), 2), (F(2, 3), F(3, 2)), (F(3, 5), F(5, 3))]:
        bound = (b - a) ** 2 / (4 * a * b)
        for i in range(101):
            p = F(i, 100)
            mean = p * a + (1 - p) * b
            chi_square = (p * a * a + (1 - p) * b * b) / mean**2 - 1
            assert chi_square <= bound
            count += 1
        extremizing_p = b / (a + b)
        mean = extremizing_p * a + (1 - extremizing_p) * b
        assert (extremizing_p * a * a + (1 - extremizing_p) * b * b) / mean**2 - 1 == bound
    print(f"Row likelihood checks over {count} exact distributions and three equality cases")
    return count


def interior_peak_control():
    # Evaluate the latent Gaussian channel in units of the unresolved variance exp(-beta/4).
    def scaled_moment(power, t, beta):
        def integrand(z):
            sech = 2 * exp(-z) / (1 + exp(-2 * z))
            return exp(-z * z / (2 * t)) * sech**power

        integral, _ = quad(integrand, 0, float("inf"), epsabs=1e-11)
        return exp(beta / 4 - t / 2) * 2 * integral / sqrt(2 * pi * t)

    beta = 512
    variance = lambda t: 1 + scaled_moment(1, t, beta)
    rate = lambda t: scaled_moment(3, t, beta) / variance(t)
    peak = (beta / 4) * rate(beta / 4)
    endpoint = beta * rate(beta)
    half_to_full = variance(beta / 2) / variance(beta)
    interior_bin = log(variance(beta / 8) / variance(beta / 4))
    assert abs(peak / (beta / 8) - 1) < 0.02
    assert endpoint < 1e-50
    assert 1 < half_to_full < 1.09
    assert abs(interior_bin - (beta / 16 + log(2) / 2)) < 0.02
    print(f"Gaussian channel at beta={beta}")
    print(f"  (beta/4)G(beta/4) = {peak:.8g}")
    print(f"  beta G(beta) = {endpoint:.8g}")
    print(f"  V(beta/2)/V(beta) = {half_to_full:.8g}")
    print(f"  log[V(beta/8)/V(beta/4)] = {interior_bin:.8g}")
    return {
        "beta": beta,
        "quarter_precision_times_rate": peak,
        "full_precision_times_rate": endpoint,
        "half_to_full_variance": half_to_full,
        "eighth_to_quarter_integrated_rate": interior_bin,
    }


if __name__ == "__main__":
    results = {
        "exact_bridge_event_cases": bridge_control(),
        "exact_row_likelihood_distributions": normalized_row_control(),
        "exact_row_likelihood_equality_cases": 3,
        "gaussian_mark_channel_quadrature": interior_peak_control(),
        "passed": True,
    }
    Path(__file__).with_name("CHECKS.json").write_text(json.dumps(results, indent=2) + "\n")
