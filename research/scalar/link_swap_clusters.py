"""Check local replica constraints, strip gauge fixing, and a Haar orbit."""

from itertools import product

import numpy as np


def haar(rng, shape):
    q = rng.normal(size=(*shape, 4))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def mul(a, b):
    real = a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)
    imag = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:]
    imag += np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((real[..., None], imag), axis=-1)


def inv(a):
    return a * np.array([1., -1., -1., -1.])


def word(factors):
    value = factors[0]
    for element in factors[1:]:
        value = mul(value, element)
    return value


def check_thresholds(rng):
    # In a tree gauge the endpoint plaquettes can each have just one chord.
    # Two exterior factors with a common chord retain both signs in the sum.
    states = np.array(list(product([0, 1], repeat=7)))
    pairs = haar(rng, (7, 2))
    for e in (0, 5):
        pairs[e] = pairs[e, np.argsort(pairs[e, :, 0])[::-1]]
    copies = [pairs[np.arange(7)[None, :], bits] for bits in (states, 1 - states)]
    faces = [(1, 2, -3, -4), (5, 6, -7, -2)]
    weights = []
    for face in faces:
        scores = []
        for fields in copies:
            factors = [
                fields[:, edge - 1] if edge > 0 else inv(fields[:, -edge - 1])
                for edge in face
            ]
            scores.append(word(factors)[:, 0])
        weights.append(np.exp(1.4 * (scores[0] + scores[1])))
    signs = (1 - 2 * states[:, 0]) * (1 - 2 * states[:, 5])
    boltzmann = weights[0] * weights[1]
    direct = (boltzmann @ signs) / boltzmann.sum()
    intervals = []
    for weight in weights:
        levels = np.r_[0., np.unique(weight)]
        intervals.append(list(zip(np.diff(levels), levels[1:], strict=True)))
    total = signed = connected_mass = 0.
    for (w0, h0), (w1, h1) in product(*intervals):
        mask = (weights[0] >= h0) & (weights[1] >= h1)
        if not np.any(mask):
            continue
        # With only these two faces there is a path precisely when both
        # constraints are nonconstant (using the full four-edge hyperedge).
        connected = h0 > weights[0].min() and h1 > weights[1].min()
        odd_sum = signs[mask].sum()
        if not connected:
            assert odd_sum == 0
        mass = w0 * w1 * mask.sum()
        total += mass
        signed += w0 * w1 * odd_sum
        connected_mass += mass * connected
    np.testing.assert_allclose([total, signed / total], [boltzmann.sum(), direct],
                               rtol=5e-13, atol=1e-13)
    amplitudes = np.prod(pairs[[0, 5], 0, 0] - pairs[[0, 5], 1, 0])
    delta_product = (copies[0][:, 0, 0] - copies[1][:, 0, 0]) * (
        copies[0][:, 5, 0] - copies[1][:, 5, 0])
    np.testing.assert_allclose(boltzmann @ delta_product / total, amplitudes * direct)
    return direct, connected_mass / total


def check_strip(rng, count=31):
    rungs = haar(rng, (2, count + 1))
    left, right = haar(rng, (2, 2, count))
    old = word([rungs[:, :-1], right, inv(rungs[:, 1:]), inv(left)])
    gl = np.empty_like(rungs)
    gl[:, 0] = np.array([1., 0., 0., 0.])
    for j in range(count):
        gl[:, j + 1] = mul(gl[:, j], left[:, j])
    gr = mul(gl, rungs)
    gauge_left = word([gl[:, :-1], left, inv(gl[:, 1:])])
    gauge_rung = word([gl, rungs, inv(gr)])
    gauge_right = word([gr[:, :-1], right, inv(gr[:, 1:])])
    for fixed in (gauge_rung, gauge_left):
        np.testing.assert_allclose(fixed[..., 1:], 0., atol=1e-13)
        np.testing.assert_allclose(fixed[..., 0], 1., atol=1e-13)
    assert np.max(np.abs(gauge_right[..., 0] - old[..., 0])) < 1e-13
    # Swap any subset of the remaining chords in the two Wilson actions.
    flips = rng.integers(0, 2, size=count)
    checks = gauge_right[flips, np.arange(count), 0]
    checks += gauge_right[1 - flips, np.arange(count), 0]
    np.testing.assert_allclose(checks, old[..., 0].sum(axis=0), atol=1e-13)
    return np.max(np.abs(gauge_right[..., 0] - old[..., 0]))


def flat_orbits(rng, samples=32768):
    # Use oriented steps around the plaquette, so the product telescopes.
    g = haar(rng, (2, samples, 4))
    links = mul(inv(g), np.roll(g, -1, axis=2))
    shape = (2, samples)
    actual = word([links[:, :, j] for j in range(4)])[..., 0]
    np.testing.assert_allclose(actual, np.ones(shape), atol=1e-13)
    best = np.full(samples, -2.)
    moments = []
    for suffix in list(product([0, 1], repeat=3))[1:]:
        pattern = (0, *suffix)
        traces = [word([links[flip ^ label, :, j] for j, label in enumerate(pattern)])
                  [:, 0] for flip in (0, 1)]
        moments.append((traces[0].mean(), np.square(traces[0]).mean()))
        best = np.maximum(best, traces[0] + traces[1])
    # A Haar SU(2) half trace has mean zero and second moment 1/4.
    assert np.max(np.abs(np.array(moments) - [0., .25])) < .015
    for beta in (2.3, 8., 32., 128.):
        lock = -np.expm1(beta * np.minimum(0., best - 2.))
        print(f"flat Haar orbit beta={beta:5.1f}  lock={lock.mean():.6f}"
              f"  standard error={lock.std(ddof=1) / np.sqrt(samples):.6f}")
    return np.array(moments)


if __name__ == "__main__":
    rng = np.random.default_rng(421906)
    corr, conn = check_thresholds(rng)
    print(f"threshold enumeration: signed correlation={corr:.9f}, connection={conn:.9f}")
    print(f"31-face tree gauge: maximum trace error={check_strip(rng):.3g}")
    orbit_moments = flat_orbits(rng)
    print(f"seven mixed Haar traces: second moments {orbit_moments[:, 1].min():.5f}"
          f" to {orbit_moments[:, 1].max():.5f}")
