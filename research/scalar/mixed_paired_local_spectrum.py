"""Cooling and local shell tests. All statistics are deterministic finite sums."""

from itertools import product
from math import ceil, exp, log, pi, sinh, sqrt

import numpy as np
from scipy.special import k1


def refresh(size, eigenvalue):
    return eigenvalue * np.eye(size) + (1 - eigenvalue) * np.ones((size, size)) / size


def reset_transfer(labels, delta, omega, time):
    bare = np.kron(np.eye(labels), refresh(2, exp(-omega * time)))
    return exp(-delta * time) * bare + (1 - exp(-delta * time)) * np.ones(bare.shape) / len(bare)


def reset_check():
    labels, delta, omega, unit, n, separation = 4, .8, .11, .4, 9, 3
    transfer = reset_transfer(labels, delta, omega, unit)
    assert transfer.min() > 0 and np.all(np.linalg.eigvalsh(transfer) > 0)
    eigenvalues = np.linalg.eigvalsh(transfer)
    assert np.isclose(-log(eigenvalues[-2] / eigenvalues[-1]) / unit, delta)
    assert np.allclose(np.linalg.matrix_power(transfer, n), reset_transfer(labels, delta, omega, unit * n))
    field = np.diag(np.tile([1., -1.], labels))
    bare = refresh(2, exp(-omega * unit))
    field_bare = np.diag([1., -1.])
    partition = np.trace(np.linalg.matrix_power(transfer, n))
    no_reset_weight = labels * exp(-delta * n * unit) * np.trace(np.linalg.matrix_power(bare, n))
    assert np.isclose(partition - no_reset_weight, 1 - exp(-delta * n * unit))
    two_point = lambda matrix, f: (np.trace(np.linalg.matrix_power(matrix, n - separation) @ f
                                           @ np.linalg.matrix_power(matrix, separation) @ f)
                                   / np.trace(np.linalg.matrix_power(matrix, n)))
    full_moment, bare_moment = two_point(transfer, field), two_point(bare, field_bare)
    assert abs(full_moment - bare_moment) < 2 * (1 - no_reset_weight / partition)
    return no_reset_weight / partition


def hypercubic_check():
    # Count actual hard spatial line constraints on a periodic 2 by 2 by 2 slice.
    side = 2
    counts = []
    for axis in range(3):
        allowed = 0
        for assignment in product(range(2), repeat=side**3):
            tensor = np.array(assignment).reshape((side, side, side))
            allowed += np.array_equal(tensor, np.roll(tensor, 1, axis=axis))
        counts.append(allowed)
    assert counts == [2**(side**2)] * 3
    assert np.prod(counts) == 4096 and 2**(side**3) == 256

    # One spatial site: all 32 discrete states retained and both continuous
    # scalar endpoints integrated analytically. Two time slices for the TV check.
    delta, spacing, penalty = .8, 1., 22.
    masses = (2 * delta, 1.)
    mu = [2 * sinh(spacing * mass / 2) for mass in masses]
    log_leading = [.5 * log(2 * pi) - spacing * mass / 2 for mass in masses]
    shift = (log_leading[0], log_leading[1] + 3 * log(2) + spacing * delta)
    configurations = list(product(range(2), repeat=5))
    hs_error2 = 0.
    hs_base2 = 0.
    hard_paths = []
    finite_paths = []
    for left, right in product(configurations, repeat=2):
        c, c_prime = left[0], right[0]
        pinned_left = (1 - c) * sum(left[1:])
        pinned_right = (1 - c_prime) * sum(right[1:])
        forbidden = .5 * (pinned_left + pinned_right) + (c != c_prime) + (left[4] != right[4])
        transverse = sum(x != y for x, y in zip(left[1:4], right[1:4]))
        hard = float(forbidden == 0)
        finite = exp(-penalty * forbidden - exp(-penalty) * transverse)
        determinant = (1 + mu[c]**2 / 2) * (1 + mu[c_prime]**2 / 2) - 1
        gaussian = pi * exp(-shift[c] - shift[c_prime]) / sqrt(determinant)
        hs_error2 += (finite - hard)**2 * gaussian
        hs_base2 += gaussian
        hard_paths.append(hard**2 * gaussian)
        finite_paths.append(finite**2 * gaussian)
    hs_error = sqrt(hs_error2)
    assert hs_error <= max(exp(-penalty / 2), 12 * exp(-penalty)) * sqrt(hs_base2)
    assert (exp(-spacing * delta) + hs_error) / (1 - hs_error) < exp(-spacing * delta / 2)
    hard_paths, finite_paths = np.array(hard_paths), np.array(finite_paths)
    tv = .5 * np.sum(abs(hard_paths / hard_paths.sum() - finite_paths / finite_paths.sum()))
    assert tv < exp(-penalty) * (hs_base2 + 24)
    heavy_trace = 1 / (1 - exp(-2 * spacing * masses[0]))
    light_trace = 1 / (1 - exp(-2 * spacing * masses[1]))
    assert np.isclose(hard_paths.sum(), heavy_trace + 2 * exp(-2 * spacing * delta) * light_trace)
    return counts, hs_error, tv


def active_shell(gap, length):
    signs = np.array([1, -1])
    transition = refresh(2, exp(-gap))
    width = 4
    inside = np.linalg.matrix_power(transition, width)
    outside = np.linalg.matrix_power(transition, length - width)
    shell = inside * outside.T / np.trace(np.linalg.matrix_power(transition, length))
    shell_mean = np.zeros((2, 2))
    bin_probability = np.zeros(2)
    exact_replica_error = 0.
    for left, right in product(range(2), repeat=2):
        observations = []
        weights = []
        for middle in product(range(2), repeat=3):
            path = np.array([left, *middle, right])
            weights.append(transition[path[:-1], path[1:]].prod() / inside[left, right])
            observations.append(signs[path[1]] * (signs[path[3]] - exp(-gap) * signs[path[2]]))
        weights = np.asarray(weights)
        observations = np.asarray(observations)
        shell_mean[left, right] = weights @ observations
        bin_probability[int(left != right)] += shell[left, right]
        proxy = np.round(shell_mean[left, right], 2)
        errors = observations - proxy
        exact_replica_error += shell[left, right] * np.sum(np.outer(weights, weights) * np.outer(errors, errors))
    assert np.allclose(shell_mean, shell_mean[::-1, ::-1])
    bins = shell_mean[0, :]
    mean = bin_probability @ bins
    direct = lambda s: (exp(-gap * s) + exp(-gap * (length - s))) / (1 + exp(-gap * length))
    assert np.isclose(mean, direct(2) - exp(-gap) * direct(1), atol=1e-14)
    assert np.isclose(exact_replica_error, bin_probability @ (bins - np.round(bins, 2))**2)
    return mean, bin_probability, bins, exact_replica_error


def local_comparison():
    gap, delta = .8, 1.
    for length in (8, 16, 32):
        warm, warm_p, bins, warm_r = active_shell(gap, length)
        colder, cold_p, cold_bins, cold_r = active_shell(gap, 8 * length)
        assert np.allclose(bins, cold_bins)
        assert np.isclose(warm - colder, bins @ (warm_p - cold_p), atol=1e-14)
        assert warm - colder <= np.round(bins, 2) @ (warm_p - cold_p) + np.sqrt(warm_r) + np.sqrt(cold_r)
        labels = ceil(exp(3 * delta * length))
        spectator_purity = (1 + (labels - 1) * exp(-2 * delta * length)) / (1 + (labels - 1) * exp(-delta * length))**2
        active_purity = (1 + exp(-2 * gap * length)) / (1 + exp(-gap * length))**2
        print(f"P={length:2d}  global purity={spectator_purity * active_purity:.5g}  "
              f"local excess={warm:.9g}  local cold change={warm - colder:.9g}")


def torus_covariance(period, image_cut):
    coordinate = np.arange(-image_cut, image_cut + 1)
    distance2 = ((coordinate + 1 / period)**2)[:, None, None, None]
    distance2 = (distance2 + coordinate[None, :, None, None]**2
                 + coordinate[None, None, :, None]**2 + coordinate[None, None, None, :]**2)
    radius = np.sqrt(distance2)
    return np.sum(k1(radius) / radius) / (4 * pi**2 * period**2)


def main():
    print(f"finite reset check, no-reset probability={reset_check():.10f}")
    counts, hs_error, tv = hypercubic_check()
    print(f"hypercubic 2^3 line counts={counts}, one-site J=22: "
          f"exact HS error={hs_error:.9g}, two-step path TV={tv:.9g}")
    local_comparison()
    for period in (32, 128, 512):
        numerical = torus_covariance(period, 12)
        change = numerical - torus_covariance(period, 9)
        print(f"P={period:3d}  G_P(1) with image cutoff 12={numerical:.10f}  "
              f"change from cutoff 9={change:.3g}")
    print(f"massless limit={1 / (4 * pi**2):.10f}")


if __name__ == "__main__":
    main()
