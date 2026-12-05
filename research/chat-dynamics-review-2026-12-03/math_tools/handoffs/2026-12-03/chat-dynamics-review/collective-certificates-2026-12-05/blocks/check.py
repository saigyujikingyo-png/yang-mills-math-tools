#!/usr/bin/env python3
"""Deterministic arithmetic checks for the weighted heat-bath criterion."""

from fractions import Fraction
from itertools import product
from math import comb, prod
import json


def tent_direct(side, shift):
    points = tuple(product(range(1, side + 1), repeat=4))
    values = {
        u: Fraction(2 * min(min(v, side + 1 - v) for v in u), side + 1)
        for u in points
    }
    covariance = sum(
        value * values.get(tuple(a + b for a, b in zip(u, shift)), 0)
        for u, value in values.items()
    )
    square_sum = sum(value * value for value in values.values())
    return sum(values.values()), square_sum, square_sum - covariance


def tent_shells(side, shifted_axes):
    widths = tuple(side + 2 - 2 * layer for layer in range(1, (side + 1) // 2 + 1))
    scale = Fraction(2, side + 1)
    mass = scale * sum(width**4 for width in widths)
    square_sum = scale**2 * sum(
        (2 * layer - 1) * width**4 for layer, width in enumerate(widths, 1)
    )
    deficit = scale**2 * sum(
        width**4 - width ** (4 - shifted_axes) * (width - 1) ** shifted_axes
        for width in widths
    )
    return mass, square_sum, deficit


def wilson_neighbor_counts(period=7):
    def increment(base, axis):
        return tuple((x + int(i == axis)) % period for i, x in enumerate(base))

    anchor_link = ((0, 0, 0), 0)
    neighbors = set()
    for base in product(range(period), repeat=3):
        for first in range(3):
            for second in range(first + 1, 3):
                plaq = {
                    (base, first),
                    (increment(base, first), second),
                    (increment(base, second), first),
                    (base, second),
                }
                if anchor_link in plaq:
                    neighbors.update((0, x, direction) for x, direction in plaq - {anchor_link})
    neighbors.update((time, (0, 0, 0), 0) for time in (-1, 1))
    axes = [int(time != 0) + sum(value != 0 for value in base) for time, base, _ in neighbors]
    return {key: axes.count(key) for key in sorted(set(axes))}


def strong_certificate(counts):
    for side in range(3, 1000):
        mass, square_sum, _ = tent_shells(side, 0)
        penalty = sum(count * tent_shells(side, shift)[2] for shift, count in counts.items())
        penalty /= square_sum
        local_gap = Fraction(1, side + 1)  # beta=1/28, tanh(beta) <= beta
        margin = mass * local_gap / square_sum - penalty
        if margin > 0:
            assert margin < 1
            return dict(beta="1/28", window_side=side, torus_period_min=side + 2,
                        weighted_gap_lower=str(local_gap), penalty=str(penalty),
                        auxiliary_gap_lower=str(margin))
    raise AssertionError("strict strong-coupling certificate not found")


def norm_sq(weights, values):
    return sum(weights[state] * value * value for state, value in values.items())


def conditional(weights, values, keep):
    masses = {}
    sums = {}
    for state, mass in weights.items():
        key = tuple(state[i] for i in keep)
        masses[key] = masses.get(key, 0) + mass
        sums[key] = sums.get(key, 0) + mass * values[state]
    means = {key: sums[key] / mass for key, mass in masses.items()}
    return {state: means[tuple(state[i] for i in keep)] for state in weights}


def difference(left, right):
    return {state: value - right[state] for state, value in left.items()}


def bridge_check():
    states = list(product((-1, 1), repeat=7))
    raw = {state: prod(4 if a == b else 1 for a, b in zip(state, state[1:]))
           for state in states}
    total = sum(raw.values())
    weights = {state: Fraction(mass, total) for state, mass in raw.items()}
    original = {state: state[3] for state in states}
    first = conditional(weights, original, (0, 5, 6))
    second = conditional(weights, first, (0, 1, 6))
    both_boundary = conditional(weights, original, (0, 6))
    one_boundary = conditional(weights, original, (6,))
    initial_norm = norm_sq(weights, original)
    cumulative = norm_sq(weights, difference(original, first)) + norm_sq(
        weights, difference(first, second)
    )
    bridge_reserve = initial_norm - norm_sq(weights, both_boundary)
    transfer_cost = initial_norm - norm_sq(weights, one_boundary)
    assert cumulative == initial_norm - norm_sq(weights, second)
    assert 0 < cumulative <= bridge_reserve <= transfer_cost == 1 - Fraction(3, 5)**6
    bilayer_cost = 1 - Fraction(3, 5)**2
    one_step_cost = 1 - Fraction(3, 5)
    assert transfer_cost <= 3 * bilayer_cost <= 6 * one_step_cost
    return dict(cumulative_loss=str(cumulative), raw_bridge_reserve=str(bridge_reserve),
                six_step_transfer_cost=str(transfer_cost))


def cyclic_bridge_check():
    rate = Fraction(3, 5)
    separation = 2

    def power(left, right, steps):
        return (1 + left * right * rate**steps) / 2

    previous = Fraction(1)
    for period in (4, 8, 16):
        trace = 1 + rate**period
        weights = {
            (left, right): power(left, right, separation)
            * power(right, left, period - separation) / trace
            for left, right in product((-1, 1), repeat=2)
        }
        correlation = sum(left * right * weight for (left, right), weight in weights.items())
        assert sum(weights.values()) == 1
        assert correlation == (rate**separation + rate**(period - separation)) / trace
        assert rate**separation < correlation < previous
        assert correlation - rate**separation <= rate**(period - separation)
        previous = correlation
    return dict(periods=[4, 8, 16], separation=separation, perron_correlation=str(rate**separation))


def diffusion_check():
    results = []
    for inverse_scale in (16, 64, 256):
        rate = Fraction(inverse_scale - 1, inverse_scale)
        mass_sq = rate + 1 / rate - 2
        sigma = 2 / (2 + mass_sq)
        steps = inverse_scale // 4
        correlation = sum(
            Fraction(comb(2 * steps, index), 2 ** (2 * steps))
            * rate ** (2 * abs(index - steps))
            for index in range(2 * steps + 1)
        )
        loss = 1 - sigma ** (2 * steps) * correlation
        assert 0 < loss <= 1
        assert max(0, loss - steps * mass_sq)**2 <= 2 * steps * mass_sq
        results.append(dict(inverse_scale=inverse_scale, active_layers=steps,
                            exact_bound_verified=True, rounded_loss=float(loss)))
    return results


def main():
    for side in (3, 4, 7):
        for shift in ((0, 0, 0, 0), (0, -1, 0, 0), (1, 0, -1, 0), (1, -1, 1, -1)):
            shifted_axes = sum(value != 0 for value in shift)
            assert tent_direct(side, shift) == tent_shells(side, shifted_axes)
    counts = wilson_neighbor_counts()
    assert counts == {0: 2, 1: 10, 2: 2}
    for side in (3, 7, 31, 63):
        _, square_sum, worst_deficit = tent_shells(side, 4)
        assert worst_deficit / square_sum <= Fraction(128, (side + 1)**2)
    assert 16_384 == 16 * 1024
    for mass in (Fraction(1), Fraction(1, 2), Fraction(1, 17)):
        side_plus_one = 16_384 / mass
        assert side_plus_one.denominator == 1 and side_plus_one % 4 == 0
        assert mass / (8 * side_plus_one) - 1024 / side_plus_one**2 == mass / (16 * side_plus_one)
    print(json.dumps(dict(
        production_wilson_chains_used=False,
        weighted_tent_direct_identity_cases=12,
        actual_wilson_shift_multiplicities=counts,
        exact_strong_coupling=strong_certificate(counts),
        exact_binary_bridge=bridge_check(),
        exact_cyclic_binary_bridge=cyclic_bridge_check(),
        gaussian_massive_margin_identity_cases=3,
        gaussian_microscopic_scan=diffusion_check(),
    ), indent=2))


if __name__ == "__main__":
    main()
