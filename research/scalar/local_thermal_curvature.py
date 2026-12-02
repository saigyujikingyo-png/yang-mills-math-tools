"""Deterministic checks of the thermal momentum criterion and its period doubling."""

from itertools import product
from math import e, exp, expm1, log, pi, sqrt

import numpy as np
from scipy.special import ive, logsumexp


def kernel_and_moments():
    sites = 8
    nodes = np.arange(sites)
    circle = np.exp(5.0 * np.cos(2 * pi * (nodes[:, None] - nodes) / sites))
    circle /= circle[0].sum()
    internal = np.array([[1.0, 0.13], [0.13, 0.84]])
    transfer = np.kron(circle, internal)
    spectrum = np.kron(np.fft.fft(circle[0]).real, np.linalg.eigvalsh(internal))
    spectrum /= spectrum.max()
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    waves = np.exp(2j * pi * nodes[:, None] * nodes / sites) / sqrt(sites)
    basis = np.kron(waves, np.linalg.eigh(internal)[1])
    assert np.allclose(basis.conj().T @ transfer @ basis, np.diag(spectrum))
    half = 20
    count = 2 * half
    kernel = np.linalg.matrix_power(transfer, half)
    z0 = np.square(kernel).sum()
    weights = spectrum ** count / z0
    assert np.isclose(weights.sum(), 1.0)
    endpoint_rows = []
    for shift in (1, 4):
        translated = np.roll(kernel.reshape(sites, 2, -1), shift, axis=0).reshape(kernel.shape)
        r = np.vdot(kernel, translated).real / z0
        phase = np.repeat(np.exp(2j * pi * shift * nodes / sites), 2)
        assert np.isclose(r, np.dot(weights, phase))
        xz = np.square(kernel) / z0
        shifted_law = np.square(translated) / z0
        hell = 0.5 * np.sum((np.sqrt(xz) - np.sqrt(shifted_law)) ** 2)
        assert np.isclose(hell, 1 - r)
        collision = 0.5 * np.einsum('i,j,ij', weights, weights, abs(phase[:, None] - phase) ** 2)
        assert np.isclose(collision, 1 - r * r)
        endpoint_rows.append((shift, r, hell))

    f = np.diag(0.7 + np.sin(np.arange(2 * sites)))
    g = np.diag(0.2 + np.cos(1.2 * np.arange(2 * sites)))
    raw = f @ transfer @ g
    c = basis.conj().T @ raw @ basis
    width, buffer, middle = 1, 1, 2
    band_width = 2 * width + 2 * buffer + middle
    db = np.diag(spectrum ** buffer)
    band = db @ c.conj().T @ np.diag(spectrum ** middle) @ c @ db
    powers = spectrum[:, None] ** (count - 2 * width - middle) * spectrum[None, :] ** middle / z0
    weighted = powers * abs(c.T) ** 2
    reverse = powers * abs(c.conj()) ** 2
    energy = -np.log(spectrum)
    omega = energy[None, :] - energy[:, None]
    assert np.allclose(weighted, np.exp((count - 2 * (width + middle)) * omega) * reverse.T)
    source = np.repeat(np.exp(2j * pi * nodes / sites), 2)
    mean = np.dot(weights, source)
    obs = abs(source - mean) ** 2
    hot = np.dot(obs, weighted.sum(axis=1))
    for power in range(2, 7):
        positive_moment = np.dot(spectrum ** (count - power * band_width), np.diag(np.linalg.matrix_power(band, power)).real) / z0
        assert hot <= 4 ** (1 / power) * np.dot(weights, obs) ** (1 - 1 / power) * positive_moment ** (1 / power) + 1e-12
    middle_opposite = (count - 2 * width) // 2
    opposite_factors = (spectrum[:, None] * spectrum[None, :]) ** middle_opposite / z0
    phase_difference = abs(source[:, None] - source[None, :]) ** 2
    midpoint = np.sum(opposite_factors * abs(c.T) ** 2 * phase_difference)
    for window in (0.05, 0.25, 1.0):
        weight = (weighted * phase_difference)[abs(omega) <= window].sum()
        assert weight <= exp((middle_opposite - middle) * window) * midpoint + 1e-12

    # A hidden, translation-odd degree of freedom changes the screw ratio, while
    # the physical band includes the hidden transfer through its full width.
    spectator = np.array([[1.0, 0.001], [0.001, 1.0]]) / 1.001
    flip = np.array([[0.0, 1.0], [1.0, 0.0]])
    shift = np.kron(np.roll(np.eye(sites), 1, axis=0), np.eye(2))
    visible = shift @ raw @ shift.T - raw
    combined = np.kron(transfer, spectator)
    combined_shift = np.kron(shift, flip)
    combined_raw = np.kron(raw, np.linalg.matrix_power(spectator, width))
    combined_visible = combined_shift @ combined_raw @ combined_shift.T - combined_raw
    middle_kernel = np.linalg.matrix_power(combined, middle_opposite)
    full_kernel = np.linalg.matrix_power(combined, count)
    composite_midpoint = np.trace(middle_kernel @ combined_visible.T @ middle_kernel @ combined_visible) / np.trace(full_kernel)
    assert np.isclose(composite_midpoint, midpoint, rtol=1e-11, atol=1e-15)
    composite_ratio = np.trace(combined_shift @ full_kernel) / np.trace(full_kernel)
    assert composite_ratio < 0.05 * endpoint_rows[0][1]
    return endpoint_rows, (endpoint_rows[0][1], composite_ratio, midpoint, composite_midpoint)


def free_scalar(period, mass, shift, cutoff=36):
    n = np.arange(-cutoff, cutoff + 1)
    k = np.meshgrid(n, n, n, indexing="ij", sparse=True)
    norm2 = sum(z * z for z in k)
    omega = np.sqrt((mass * period) ** 2 + (2 * pi) ** 2 * norm2)
    if mass == 0:
        omega[norm2 == 0] = np.inf
    z = np.exp(-omega)
    deficit = 2 * np.sin(pi * (shift / period) * k[0]) ** 2
    log_cost = 0.5 * np.log1p(2 * z * deficit / (1 - z) ** 2).sum()
    tail_base = exp(-2 * pi / sqrt(3))
    tail = 12 * tail_base ** (cutoff + 1) * (1 + tail_base) ** 2 / (
        (1 - tail_base) ** 3 * (1 - exp(-2 * pi * (cutoff + 1))) ** 2
    )
    assert tail < 1e-8 * log_cost
    return -expm1(-log_cost), tail


def finite_ratio_counterexample(period):
    """Positive swap-symmetric transfer with a short-time parity bias that disappears."""
    states = period ** 3
    bulk = exp(-1)
    epsilon = period ** -2
    # The even matrix is diag(1, bulk,...,bulk) plus epsilon times the uniform rank-one projection.
    # The odd matrix is diagonal with entries 1-epsilon, epsilon,...,epsilon.
    # In position space both (even+odd)/2 and (even-odd)/2 are entrywise strictly positive.
    even_top = np.linalg.eigvalsh(np.array([
        [1 + epsilon / states, epsilon * sqrt(states - 1) / states],
        [epsilon * sqrt(states - 1) / states, bulk + epsilon * (states - 1) / states],
    ]))
    log_even = np.log([even_top[0], even_top[1], bulk])
    log_mult_even = [0, 0, log(states - 2)]
    log_odd = np.log([1 - epsilon, epsilon])
    log_mult_odd = [0, log(states - 1)]

    def logr(n):
        return logsumexp(n * log_odd + log_mult_odd) - logsumexp(n * log_even + log_mult_even)

    def overlap(n, m):
        def same(levels, multiplicity):
            return (logsumexp((n + m) * levels + multiplicity) - logsumexp(n * levels + multiplicity)
                    - logsumexp(m * levels + multiplicity))
        return same(log_odd, log_mult_odd) - same(log_even, log_mult_even)

    depth = max(1, int(log(period / log(period), 2)))
    lengths = [period]
    internal = []
    for _ in range(depth):
        children = []
        for length in lengths:
            left, right = length // 2, (length + 1) // 2
            internal.append(overlap(left, right))
            children.extend((left, right))
        lengths = children
    leaf_log = sum(logr(n) for n in lengths)
    assert abs(logr(period) - leaf_log - sum(internal)) < 1e-9
    return min(lengths), exp(logr(min(lengths))), exp(logr(period)), max(internal)


def minimal_tubes(side):
    """Count oriented-by-axes, unoriented spatial plaquettes fixed by the seam translation."""
    def add(x, axis, scale):
        y = list(x)
        y[axis] = (y[axis] + scale) % side
        return tuple(y)

    faces = set()
    for x in product(range(side), repeat=3):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            faces.add(frozenset((x, add(x, a, 1), add(x, b, 1), add(add(x, a, 1), b, 1))))
    assert len(faces) == 3 * side ** 3
    for shift in range(1, side):
        assert all(frozenset(add(x, 0, shift) for x in face) != face for face in faces)
    return len(faces)


def main():
    print("Positive transfer: displacement, shifted ratio, endpoint Hellinger squared")
    rows, with_spectator = kernel_and_moments()
    for row in rows:
        print(row[0], *(f"{z:.12g}" for z in row[1:]))
    print("Hidden translation: visible and composite screw ratio, visible and composite band midpoint")
    print(*(f"{z:.12g}" for z in with_spectator))
    print("Free massive scalar m=0.4: P, half-shift odd probability/leading term, "
          "fixed-s deficit/leading term, odd rate, fixed-s rate")
    mass = 0.4
    for period in (12, 24, 48, 96, 192):
        half_deficit, _ = free_scalar(period, mass, period / 2)
        fixed_deficit, _ = free_scalar(period, mass, 1)
        base = (mass * period / (2 * pi)) ** 1.5 * exp(-mass * period)
        print(period, *(f"{v:.9g}" for v in (half_deficit / base, fixed_deficit / (base * mass / (2 * period)),
                                               -log(half_deficit / 2) / period, -log(fixed_deficit) / period)))
    print("Massless scalar without constant mode: P, half-shift deficit, P^2 times fixed-shift deficit")
    for period in (12, 48, 192):
        half_deficit, _ = free_scalar(period, 0, period / 2)
        fixed_deficit, _ = free_scalar(period, 0, 1)
        print(period, f"{half_deficit:.12g}", f"{period ** 2 * fixed_deficit:.12g}")
    print("Positive two-sector counterexample: P, short leaf steps, short odds, long odds, largest log collision ratio")
    for period in (80, 160, 320, 640):
        leaf, short, long, cost = finite_ratio_counterexample(period)
        print(period, leaf, *(f"{v:.10g}" for v in (short, long, cost)))
    print("True SU2 tube geometry: spatial side, unshifted minimal tubes, shifted minimal tubes")
    for side in (5, 6, 8):
        print(side, minimal_tubes(side), 0)
    beta, n, side = 0.001, 8, 8
    q = 128 * e * expm1(beta)
    leading = 3 * side ** 3 * sum((ive(j + 1, beta) / ive(1, beta)) ** (4 * n) for j in range(1, 8))
    upper = n * side ** 3 * q ** (4 * n) / 4
    print(f"Actual SU2 analytic 8^4 beta=.001: q={q:.12g}, entire log ratio <= {upper:.12g}, "
          f"minimum-tube contribution {leading:.12g}")


if __name__ == "__main__":
    main()
