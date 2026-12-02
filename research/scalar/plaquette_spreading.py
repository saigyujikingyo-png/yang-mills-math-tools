"""Directionwise Wilson trace Hölder checks on odd periodic lattices."""

from itertools import product
from math import ceil, prod

import numpy as np
from scipy.special import ive, logsumexp


def su2_moments(periods, beta, fraction=0.5):
    """Local and fully repeated insertions from the exact 2D torus sum."""
    volume = prod(periods)
    # Lambda_l <= lambda_0 for a positive kernel. For order n >= beta,
    # I_(n+1)(t)/I_n(t) <= t/[2(n+1)] <= 1/2 by the power series.
    # The omitted sum relative to its first term (l=0) is < 2^(-40 V+1).
    orders = np.arange(1, ceil(beta) + 46)

    def log_coefficients(t):
        return np.log(2 * ive(orders, t) / t)

    original = log_coefficients(beta)
    modified = log_coefficients((1 - fraction) * beta)
    partition = logsumexp(volume * original)
    local = np.exp(logsumexp((volume - 1) * original + modified) - partition)
    repeated = np.exp((logsumexp(volume * modified) - partition) / volume)
    assert 1 <= local <= repeated + 1e-12
    return local, repeated


def z2_slice(beta, fraction):
    """Actual invariant transfer operators on the two-by-two spatial torus."""
    sites = list(product(range(2), repeat=2))
    edges = [(x, axis) for x in sites for axis in range(2)]
    edge_bit = {edge: 1 << index for index, edge in enumerate(edges)}

    def forward(x, axis):
        y = list(x)
        y[axis] ^= 1
        return tuple(y)

    gauge_masks = []
    for gauge in range(0, 1 << len(sites), 2):  # The first vertex is fixed.
        def gauge_at(x):
            return (gauge >> sites.index(x)) & 1

        gauge_masks.append(sum(edge_bit[x, axis] for x, axis in edges
                               if gauge_at(x) != gauge_at(forward(x, axis))))

    count = 1 << len(edges)
    states = np.array([u for u in range(count) if u == min(u ^ mask for mask in gauge_masks)])
    assert len(states) == 32 and len(set(gauge_masks)) == 8
    orbits = states[:, None] ^ np.array(gauge_masks)
    differences = states[:, None, None] ^ orbits[None, :, :]
    plaquettes = [edge_bit[x, 0] ^ edge_bit[forward(x, 0), 1]
                  ^ edge_bit[forward(x, 1), 0] ^ edge_bit[x, 1] for x in sites]
    flux = np.array([[(int(u) & p).bit_count() % 2 for p in plaquettes] for u in states])
    half_magnetic = np.exp(-beta * flux.sum(axis=1))

    def transfer(couplings):
        costs = np.array([sum(t for e, t in enumerate(couplings) if bits & (1 << e))
                          for bits in range(count)])
        # The sum ranges over a complete target orbit with normalized link Haar.
        kinetic = np.exp(-2 * costs[differences]).sum(axis=2) / count
        result = half_magnetic[:, None] * kinetic * half_magnetic[None, :]
        np.testing.assert_allclose(result, result.T, atol=1e-17)
        assert np.linalg.eigvalsh(result).min() >= -1e-15
        return result

    normal = np.full(len(edges), beta)
    changed = normal.copy()
    changed[0] *= 1 - fraction
    return transfer(normal), transfer(changed), np.exp(2 * fraction * beta * flux[:, 0])


def check_odd_transfer(period=3):
    base, temporal, spatial_field = z2_slice(beta=0.41, fraction=0.5)
    eig, basis = np.linalg.eigh(base)
    root = (basis * np.sqrt(np.maximum(eig, 0))) @ basis.T
    spatial = (root * spatial_field) @ root
    partition = np.trace(np.linalg.matrix_power(base, period))
    for name, single in (("spatial", spatial), ("temporal", temporal)):
        local = np.trace(single @ np.linalg.matrix_power(base, period - 1)) / partition
        repeated = (np.trace(np.linalg.matrix_power(single, period)) / partition)**(1 / period)
        if name == "spatial":
            direct = spatial_field @ np.diag(np.linalg.matrix_power(base, period)) / partition
            np.testing.assert_allclose(direct, local, atol=2e-13)
        assert 1 <= local < repeated
        assert np.linalg.norm(base @ single - single @ base) > 1e-10
        print(f"3D Z2, temporal length {period}, {name} face: {local:.9f} <= {repeated:.9f}")


if __name__ == "__main__":
    for shape, coupling in (((5, 7), 4), ((5, 7), 32), ((9, 5), 64)):
        local, repeated = su2_moments(shape, coupling)
        print(f"2D SU(2), {shape}, beta={coupling}: {local:.9f} <= {repeated:.9f}")
    check_odd_transfer()
