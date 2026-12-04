"""Read-only checks for the two-ended Wilson and free-field calculations."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, cos, exp, factorial, pi, sqrt


def solve(matrix, vector):
    size = len(vector)
    rows = [row[:] + [value] for row, value in zip(matrix, vector)]
    for j in range(size):
        pivot = max(range(j, size), key=lambda i: abs(rows[i][j]))
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        assert divisor != 0
        rows[j] = [value / divisor for value in rows[j]]
        for i in range(size):
            if i != j and rows[i][j] != 0:
                scale = rows[i][j]
                rows[i] = [a - scale * b for a, b in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def grouped_neighbours(period, axis, time):
    periods = (4, 4, 4, period)
    origin = (0, 0, 0, time)

    def shift(point, direction, step):
        values = list(point)
        values[direction] = (values[direction] + step) % periods[direction]
        return tuple(values)

    counts = Counter()
    for other in range(4):
        if other == axis:
            continue
        for base in (origin, shift(origin, other, -1)):
            edges = ((base, axis), (shift(base, other, 1), axis),
                     (base, other), (shift(base, axis, 1), other))
            for point, direction in edges:
                if (point, direction) != (origin, axis):
                    counts[point[3], direction == 3] += 1
    assert sum(counts.values()) == 18
    return counts


def hitting_probabilities(period, targets, edge_rate):
    fixed = {(t, False) for t in targets}
    states = [state for state in product(range(period), (False, True))
              if state not in fixed]
    matrix, rhs = [], []
    for t, temporal in states:
        counts = grouped_neighbours(period, 3 if temporal else 0, t)
        matrix.append([F(state == (t, temporal)) - edge_rate * counts[state]
                       for state in states])
        rhs.append(edge_rate * sum(counts[target] for target in fixed))
    return dict(zip(states, solve(matrix, rhs)))


def chebyshev(argument, degree):
    terms = [F(1), argument]
    while len(terms) <= degree:
        terms.append(2 * argument * terms[-1] - terms[-2])
    return terms[degree]


def check_wilson_hitting():
    layouts = 0
    for beta in (F(1, 18), F(7, 100), F(1, 10)):
        rate = beta / 2
        d = 1 - 12 * rate - 24 * rate**2 / (1 - 6 * rate)
        eta = rate + 12 * rate**2 / (1 - 6 * rate)
        argument = d / (2 * eta)
        assert argument > 1
        for period in (6, 8, 12):
            to_centre = hitting_probabilities(period, [0], rate)
            half = period // 2
            for ell in range(1, half):
                to_ends = hitting_probabilities(period, [ell, period - ell], rate)
                outward = 1 / chebyshev(argument, ell)
                inward = chebyshev(argument, half - ell) / chebyshev(argument, half)
                assert to_ends[0, False] == outward
                assert to_centre[ell, False] == to_centre[period - ell, False] == inward
                assert outward * inward <= (9 * beta) ** (2 * ell)
                layouts += 1
    return layouts


def exp_upper(value, terms):
    term = F(1)
    total = term
    for n in range(1, terms + 1):
        term *= value / n
        total += term
    next_term = term * value / (terms + 1)
    ratio = value / (terms + 2)
    assert 0 < ratio < 1
    return total + next_term / (1 - ratio)


def check_wilson_width():
    assert exp_upper(F(4, 3), 8) < 4
    q_lower = 1 / F(1 + 576 * 4 * (73**8 - 1))
    assert q_lower > F(1, 2**61)
    assert exp_upper(F(2, 3), 8) < 2
    shear_lower = 1 / F(1 + 16 * 2 * (73**4 - 1))
    assert shear_lower > F(1, 2**30)
    kappa = F(3, 4)
    error = F(1537, 1535 * 8)
    assert error**2 < kappa / 16
    assert 1 - 2 * kappa / 16 > F(3, 4)**2
    rate = F(1, 36)
    d = 1 - 12 * rate - 24 * rate**2 / (1 - 6 * rate)
    eta = rate + 12 * rate**2 / (1 - 6 * rate)
    assert d / (2 * eta) == F(58, 7) > (16 + F(1, 16)) / 2
    assert F(1, 16)**2 < F(1, 64)
    weak_min = weak_filter(F(1, 64))
    assert weak_min == F(3, 2048)
    cost = (1 + F(11, 64) + F(1, 256)) / weak_min
    assert cost == F(2408, 3) and (cost / 2**12)**2 < kappa / 16
    return q_lower


def check_cube_haar():
    values = ((-1, F(1, 8)), (0, F(3, 4)), (1, F(1, 8)))
    # Each selected face has an exclusive horizontal link. First and second
    # moments of its independent Haar loop trace suffice for all these products.
    moments = [F(0)] * 7
    for row in product(values, repeat=4):
        u, up, v, vp = [item[0] for item in row]
        weight = F(1)
        for _, probability in row:
            weight *= probability
        linear, pair, private = v + vp - u - up, u * up - v * vp, u * up
        shear = u - v
        samples = (linear**2, pair**2, linear * pair, linear * private,
                   pair * private, shear * private, shear * (linear + pair))
        moments = [a + weight * b for a, b in zip(moments, samples)]
    assert moments == [1, F(1, 8), 0, 0, F(1, 16), 0, F(-1, 2)]


def bessel_interval(beta, order, terms=24):
    term = (beta / 2)**order / factorial(order)
    total = term
    for j in range(1, terms + 1):
        term *= beta**2 / (4 * j * (j + order))
        total += term
    upper_ratio = beta**2 / (4 * (terms + 1) * (terms + order + 1))
    assert upper_ratio < 1
    return total, total + term * upper_ratio / (1 - upper_ratio)


def weak_filter(z):
    return z**2 - F(11, 64) * z + F(1, 256)


def electric_side(beta):
    low1, high1 = bessel_interval(beta, 1)
    low2, high2 = bessel_interval(beta, 2)
    lo, hi = (low2 / high1)**8, (high2 / low1)**8
    assert hi < F(11, 128)  # The filter is strictly decreasing on this bracket.
    if weak_filter(hi) > 0:
        return -1
    assert weak_filter(lo) < 0
    return 1


def electric_coupling():
    assert weak_filter(F(26, 1000)) > 0 > weak_filter(F(28, 1000))
    assert weak_filter(F(144, 1000)) < 0 < weak_filter(F(146, 1000))
    assert F(16, 100)**2 < F(26, 1000) and F(16, 100) > F(146, 1000)
    left, right = F(3), F(5)
    assert electric_side(left) == -1 and electric_side(right) == 1
    for _ in range(18):
        middle = (left + right) / 2
        if electric_side(middle) < 0:
            left = middle
        else:
            right = middle
    return left, right


def check_gaussian_bridge():
    for ratio in (F(1, 16), F(1, 2), F(4, 5), F(99, 100)):
        coeff = solve([[F(1), ratio**2], [ratio**2, F(1)]], [ratio, ratio])
        assert 1 - ratio * sum(coeff) == (1 - ratio**2) / (1 + ratio**2)


def sampled_band(period, height, half_step, old_size, added):
    # A finite Fourier cutoff in one nonzero transverse momentum sector.
    centres = [(0, z, False) for z in range(period)]
    endpoints = [(time, z, False) for time in (-half_step, half_step)
                 for z in range(period)]
    target = (0, 0, True)
    wave_numbers = [2 * pi * (j if 2 * j <= period else j - period) / period
                    for j in range(period)]
    energies = [sqrt(1.5 + k * k) for k in wave_numbers]

    def covariance(first, second, via_schur):
        t, z, buffered = first
        u, w, other_buffered = second
        elapsed = abs(t - u) + height * (buffered + other_buffered)
        total = 0
        for k, energy in zip(wave_numbers, energies):
            weight = exp(-elapsed * energy) / (2 * energy)
            if via_schur:
                echo = exp(-2 * half_step * energy)
                weight *= (1 - echo) / (1 + echo)
            total += weight * cos(k * (z - w))
        return total / period

    def prediction(size, via_schur):
        obs = ([] if via_schur else endpoints) + centres[:size]
        cov = [[covariance(a, b, via_schur) for b in obs] for a in obs]
        cross = [covariance(a, target, via_schur) for a in obs]
        return sum(x * y for x, y in zip(cross, solve(cov, cross)))

    direct = prediction(old_size + added, False) - prediction(old_size, False)
    residual = prediction(old_size + added, True) - prediction(old_size, True)
    assert min(direct, residual) > 0
    assert abs(direct - residual) < 2e-12 * covariance(target, target, False)
    return abs(direct - residual) / covariance(target, target, False)


def normal_even_moment(degree):
    return factorial(2 * degree) // (2**degree * factorial(degree))


def gamma_moment(degree):
    moment = F(1)
    for j in range(degree):
        moment *= F(5, 2) + j
    return moment


def limiting_grams(size):
    kernels = [[comb(i, k) * normal_even_moment(i - k) for k in range(i + 1)]
               for i in range(size)]
    band, mother = [], []
    for i in range(size):
        band.append([F(sum(a * b * factorial(r + s + 1)
                           for r, a in enumerate(kernels[i])
                           for s, b in enumerate(kernels[j]))) for j in range(size)])
        mother.append([gamma_moment(i + j) for j in range(size)])
    return band, mother


def positive_definite(matrix):
    rows = [row[:] for row in matrix]
    for i, row in enumerate(rows):
        if row[i] <= 0:
            return False
        for j in range(i + 1, len(rows)):
            scale = rows[j][i] / row[i]
            for k in range(i + 1, len(rows)):
                rows[j][k] -= scale * row[k]
    return True


def minimum_bracket(size, steps=19):
    band, mother = limiting_grams(size)
    assert positive_definite(band) and positive_definite(mother)
    lo, hi = F(0), F(1)
    for _ in range(steps):
        middle = (lo + hi) / 2
        pencil = [[band[i][j] - middle * mother[i][j] for j in range(size)]
                  for i in range(size)]
        if positive_definite(pencil):
            lo = middle
        else:
            hi = middle
    return lo, hi


def check_gaussian_tables():
    band, mother = limiting_grams(2)
    assert band == [[1, 3], [3, 11]]
    assert mother == [[1, F(5, 2)], [F(5, 2), F(35, 4)]]
    for lam in (F(0), F(1), F(2, 5)):
        a, b = band[0][0] - lam * mother[0][0], band[0][1] - lam * mother[0][1]
        c = band[1][1] - lam * mother[1][1]
        assert 4 * (a * c - b**2) == 8 - 19 * lam + 10 * lam**2
    intervals = {n: minimum_bracket(n) for n in (2, 4, 8, 12)}
    assert all(intervals[m][0] > intervals[n][1] for m, n in ((2, 4), (4, 8), (8, 12)))
    return intervals


if __name__ == "__main__":
    layouts = check_wilson_hitting()
    lower = check_wilson_width()
    check_cube_haar()
    beta_lo, beta_hi = electric_coupling()
    check_gaussian_bridge()
    errors = [sampled_band(n, height, step, n // 3, 2)
              for n in (8, 10, 12) for height in (0.4, 1.3) for step in (0.3, 0.9)]
    intervals = check_gaussian_tables()
    print(f"{layouts} exact Wilson double-wall rows; cube Q > {float(lower):.9g} > 2^-61")
    print(f"Electric coupling for j=1 is in [{float(beta_lo):.10f}, {float(beta_hi):.10f}]")
    print(f"{len(errors)} raw Gaussian prefix regressions; max scaled difference {max(errors):.3g}")
    for n, (lo, hi) in intervals.items():
        print(f"n={n:2d}: relative fixed-width coefficient in [{float(lo):.8f}, {float(hi):.8f}]")
