"""Exact finite-circle controls and a uniform strong-coupling Wilson certificate."""

from fractions import Fraction as F
from math import comb, factorial

import numpy as np


def bit_transfer(eigenvalue):
    same, flip = (1 + eigenvalue) / 2, (1 - eigenvalue) / 2
    return np.array([[same, flip], [flip, same]], dtype=object)


def power(matrix, exponent):
    assert exponent >= 0
    return np.linalg.matrix_power(matrix, exponent)


def pairing(first, second, hot, cold):
    """Trace(cold first^T hot second), using real kernels."""
    return np.sum(first * (hot @ second @ cold))


def correlation(transfer, word, band, period, separation):
    return pairing(word, word, power(transfer, separation),
                   power(transfer, period - 2 * band - separation)) / np.trace(power(transfer, period))


def local_circle(transfer, word, band, hot, cold, increments):
    """A real probe of pathwise modulus at most one, on two independent circles."""
    period = 2 * band + hot + cold
    z = np.trace(power(transfer, period))
    background = power(transfer, band)
    assert np.all(np.abs(word) <= background)
    q = np.kron(transfer, transfer)
    source = (np.kron(word, background) - np.kron(background, word)) / 2
    survivor = np.kron(background, background)
    h, k = power(q, hot), power(q, cold)
    mean = np.trace(power(transfer, period - band) @ word) / z
    covariance = correlation(transfer, word, band, period, hot) - mean**2
    signed_norm = pairing(source, source, h, k) / z**2
    assert 2 * signed_norm == covariance
    values = [pairing(survivor, survivor, h, k) / z**2]
    assert values == [1]
    for left_steps, right_steps in increments:
        left, right = power(q, left_steps), power(q, right_steps)
        source = left @ source @ right
        carry = left @ survivor @ right
        hot, cold = hot - 2 * left_steps, cold - 2 * right_steps
        h, k = power(q, hot), power(q, cold)
        assert np.all(carry > 0) and np.all(np.abs(source) <= carry)
        assert pairing(source, source, h, k) / z**2 == signed_norm
        before = pairing(carry, carry, h, k)
        assert before == values[-1] * z**2
        disagreement = (1 - (source / carry) ** 2) / 2
        killed = carry * disagreement
        survivor = carry - killed
        mean_disagreement = pairing(killed, carry, h, k) / before
        both = pairing(killed, killed, h, k) / before
        after = pairing(survivor, survivor, h, k) / z**2
        loss = 1 - after / values[-1]
        assert loss == 2 * mean_disagreement - both
        assert F(3, 2) * mean_disagreement <= loss <= 2 * mean_disagreement - mean_disagreement**2
        assert signed_norm <= after <= values[-1]
        values.append(after)
    return covariance, values


def finite_controls():
    active_eigenvalue = F(1, 3)
    active = bit_transfer(active_eigenvalue)
    word = active @ np.diag([F(1), -F(1, 3)])
    assert not np.array_equal(word, word.T)
    steps = [(1, 1), (1, 2)]
    covariance, values = local_circle(active, word, 1, 5, 7, steps)
    period = 14
    filtered = active @ word - word @ active
    assert np.trace(power(active, period - 2) @ filtered) == 0
    filtered_value = correlation(active, filtered, 2, period, 4)
    base = [correlation(active, word, 1, period, separation) for separation in (4, 5, 6)]
    assert filtered_value == base[0] - 2 * base[1] + base[2] > 0
    assert local_circle(active, filtered / 2, 2, 4, 6, [(1, 1), (1, 1)])[0] == filtered_value / 4

    spectator_eigenvalue = F(63, 64)
    spectator = bit_transfer(spectator_eigenvalue)
    full = np.kron(active, spectator)
    full_word = np.kron(word, spectator)
    full_cov, full_values = local_circle(full, full_word, 1, 5, 7, steps)
    assert full_cov == covariance and full_values == values
    spectator_purity = (1 + spectator_eigenvalue**(2 * period)) / (1 + spectator_eigenvalue**period)**2
    assert spectator_purity**200 < F(1, 10**57)

    # A probe at the cold boundary retains its sign if only the hot side is expanded.
    cold_word = active @ np.diag([F(1), -F(1)])
    for depth in (1, 2, 3, 4):
        gap = 2 * depth
        exact_cov, one_sided = local_circle(active, cold_word, 1, gap, gap, [(1, 0)] * depth)
        spin_cov = (active_eigenvalue**gap + active_eigenvalue**(gap + 2)) / (1 + active_eigenvalue**(2 * gap + 2))
        floor = F(1, 2**depth)
        assert exact_cov == spin_cov
        assert one_sided[-1] == ((1 + floor)**2 + (1 - floor)**2 * spin_cov**2) / 4
        assert one_sided[-1] > F(1, 4)
        _, two_sided = local_circle(active, cold_word, 1, gap, gap, [(1, 1)] * depth)

    # The cold-limit word annihilates the vacuum, but its conditional bridge variance is positive.
    excited = np.array([[F(1, 2), -F(1, 2)], [-F(1, 2), F(1, 2)]], dtype=object)
    smoothed = active @ excited @ active
    bridge = power(active, 3)
    stationary_endpoints = bridge / 2
    conditional = smoothed / bridge
    assert np.sum(stationary_endpoints * conditional) == 0
    assert np.sum(stationary_endpoints * conditional**2) == F(9, 728)
    assert correlation(active, excited, 1, period, 4) == active_eigenvalue**(period - 2) / (1 + active_eigenvalue**period)
    print(f"Non-symmetric band covariance = {covariance}. Filtered four-term moment = {filtered_value}.")
    print(f"Unequal collar test H1, H2 = {float(values[1]):.9f}, {float(values[2]):.9f}.")
    print(f"At depth 4, one-/two-sided H = {float(one_sided[-1]):.9f}, {float(two_sided[-1]):.9f}.")
    print(f"One extra spectator leaves every result identical. 200 spectators' purity = {float(spectator_purity**200):.4g}.")
    print("Zero vacuum vector, positive two-boundary conditional variance = 9/728.")


def decimal_bound(value, places, *, upper):
    scale = 10**places
    integer = -(int((-value * scale) // 1)) if upper else int((value * scale) // 1)
    return f"{integer // scale}.{integer % scale:0{places}d}"


def vMF_mean_upper(parameter):
    """Upper bound z'(x)/z(x) for the unit-three-sphere heat bath."""
    return bessel_interval(1, parameter)[1] / bessel_interval(0, parameter)[0]


def bessel_interval(degree, parameter):
    """Positive-series enclosure of 2 I_(degree+1)(x) / x."""
    term = (parameter / 2)**degree / factorial(degree + 1)
    total = F(0)
    cutoff = 48
    for n in range(cutoff + 1):
        total += term
        term *= parameter**2 / (4 * (n + 1) * (n + degree + 2))
    ratio = parameter**2 / (4 * (cutoff + 2) * (cutoff + degree + 3))
    assert ratio < 1
    return total, total + term / (1 - ratio)


def multiply_by_trace(characters):
    """x U_j(x) = (U_(j-1)(x)+U_(j+1)(x))/2, with U_(-1) = 0."""
    result = [F(0)] * (len(characters) + 1)
    for j, value in enumerate(characters):
        result[j + 1] += value / 2
        if j:
            result[j - 1] += value / 2
    return result


def character_bernstein_bound(coefficients):
    """Lower bound on [-1,1] by degree-preserving Bernstein conversion and bisection."""
    degree = len(coefficients) - 1
    power_coeff = [F(0)] * (degree + 1)
    previous, current = [], [1]
    for coefficient in coefficients:
        following = [0] * (len(current) + 1)
        for j, value in enumerate(current):
            power_coeff[j] += coefficient * value
            following[j] -= 2 * value
            following[j + 1] += 4 * value
        for j, value in enumerate(previous):
            following[j] -= value
        previous, current = current, following
    # U_j(2z-1) were expanded on z in [0,1].
    bernstein = [sum(power_coeff[i] * F(comb(j, i), comb(degree, i)) for i in range(j + 1))
                 for j in range(degree + 1)]
    left, right = [], []
    column = bernstein
    while column:
        left.append(column[0])
        right.append(column[-1])
        column = [(a + b) / 2 for a, b in zip(column, column[1:])]
    return min(left + right)


def certify_plaquette_range(beta, lower, upper):
    """The tilted mean of every rotated four-link convolution lies in [lower, upper]."""
    degree = 17
    mass = [F(0)] * (degree + 1)
    monomial, coefficient = [F(1)], F(1)
    for n in range(degree + 1):
        for j, value in enumerate(monomial):
            mass[j] += coefficient * value
        monomial = multiply_by_trace(monomial)
        coefficient *= beta / (n + 1)
    taylor_tail = coefficient / (1 - beta / (degree + 2))
    numerator = multiply_by_trace(mass)
    mass.append(F(0))
    heat = 5 * beta
    base_lower, base_upper = bessel_interval(0, heat)
    resolution = 10**15
    multipliers = []
    for j in range(degree + 2):
        low, high = bessel_interval(j, heat)
        selected = F(((low / base_upper)**4 * resolution) // 1, resolution)
        assert selected >= 0 and (high / base_lower)**4 - selected <= F(2, resolution)
        multipliers.append(selected)
    for endpoint, sign in ((lower, 1), (upper, -1)):
        terms = [sign * (n - endpoint * d) for n, d in zip(numerator, mass)]
        approximant = [u * v for u, v in zip(terms, multipliers)]
        error = (1 + abs(endpoint)) * taylor_tail + F(2, resolution) * sum(
            (j + 1) * abs(value) for j, value in enumerate(terms))
        assert character_bernstein_bound(approximant) > error


def physical_beta_controls():
    cases = [(F(2299188, 10**6), -F(288, 1000), F(728, 1000)),
             (F(2510363, 10**6), -F(315, 1000), F(750, 1000))]
    for beta, lower, upper in cases:
        bias = (vMF_mean_upper(6 * beta) + vMF_mean_upper(5 * beta)**4) / 2
        certify_plaquette_range(beta, lower, upper)
        cap = (upper - lower) / 2
        assert cap < bias < 1
        inverse_odds = (1 - cap) / (1 + cap)
        losses = []
        for _ in range(4):
            same = (1 + inverse_odds**2) / (1 + inverse_odds)**2
            losses.append(decimal_bound(1 - same**2, 9, upper=False))
            inverse_odds *= inverse_odds
        print(f"Physical beta {float(beta):.6f}, bias <= {cap}, steps 1–4 loss >= {' '.join(losses)}")


def wilson_certificate():
    beta = F(31, 400)
    edge = beta / 2
    temporal = 6 * edge / (1 - 6 * edge)
    spatial = edge * (1 + 2 * temporal) / (1 - 12 * edge - 4 * edge * temporal)
    # This rational supersolution has c (r + 1/r) <= 1 for the spatial recurrence.
    r = F(13, 100)
    assert 18 * edge < 1 and 0 < 2 * temporal < 1 and 0 < 2 * spatial < 1
    assert spatial * (r + 1 / r) < 1
    first_bias = 8 * r**2
    ratio = 2 * r
    exponent = 2 * first_bias**2 / (1 - ratio**2)
    assert exponent < 1
    # Bound the positive exponential series after the linear term by a geometric tail.
    prefactor = 1 + exponent + exponent**2 / (2 * (1 - exponent / 3))
    assert prefactor < F(104, 100)
    for depth in (1, 2, 3, 4, 8):
        bias = first_bias * ratio**(depth - 1)
        loss_lower = 1 - ((1 + bias**2) / 2)**2
        print(f"Wilson step {depth}, loss >= {decimal_bound(loss_lower, 9, upper=False)}")
    print(f"All depths, 4^J H_J <= {decimal_bound(prefactor, 9, upper=True)}.")


if __name__ == "__main__":
    finite_controls()
    physical_beta_controls()
    wilson_certificate()
