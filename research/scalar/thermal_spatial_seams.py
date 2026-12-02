"""Checks for the half-period translation comparison on a Wilson torus."""

from itertools import combinations, product
from math import exp, log, pi

import numpy as np
from scipy.special import ive


def su2_geometry():
    """Compare both presentations of the same skew 4-torus plaquette by plaquette."""
    n, side = 3, 8
    half = side // 2
    eye = np.eye(4, dtype=int)
    rng = np.random.default_rng(240729)
    largest = 0.0
    count = 0
    warm_shape = (n, side, side, side)
    cold_shape = (2 * n, half, side, side)
    for by, bz in product((0, 1), repeat=2):
        period = np.array([n, half, by * half, bz * half])

        def warm(x):
            return tuple((x - (x[0] // n) * period) % warm_shape)

        def cold(x):
            return tuple((x - (x[1] // half) * period) % cold_shape)

        q = rng.normal(size=(*warm_shape, 4, 4))
        q /= np.linalg.norm(q, axis=-1, keepdims=True)
        a, b, c, d = np.moveaxis(q, -1, 0)
        matrices = np.empty((*warm_shape, 4, 2, 2), dtype=complex)
        matrices[..., 0, 0] = a + 1j * b
        matrices[..., 0, 1] = c + 1j * d
        matrices[..., 1, 0] = -c + 1j * d
        matrices[..., 1, 1] = a - 1j * b
        cold_matrices = np.empty((*cold_shape, 4, 2, 2), dtype=complex)
        for position in np.ndindex(cold_shape):
            cold_matrices[position] = matrices[warm(np.array(position))]

        def plaquette(links, wrap, x, i, j):
            value = (links[wrap(x)][i] @ links[wrap(x + eye[i])][j]
                     @ links[wrap(x + eye[j])][i].conj().T
                     @ links[wrap(x)][j].conj().T)
            return value.trace().real / 2

        for site in np.ndindex(warm_shape):
            x = np.array(site)
            for i, j in combinations(range(4), 2):
                first = plaquette(matrices, warm, x, i, j)
                # In the cold presentation x is the transfer direction.
                second = plaquette(cold_matrices, cold, x, j, i)
                largest = max(largest, abs(first - second))
                count += 1
    assert largest < 1e-14
    return count, largest


def ising_log_trace(width, steps, shift, beta):
    """Two-dimensional Ising trace with probability 1/2 at every site."""
    spins = np.array(list(product((-1, 1), repeat=width)))
    indices = {tuple(row): i for i, row in enumerate(spins)}
    shifted = [indices[tuple(np.roll(row, shift))] for row in spins]
    row_energy = np.sum(spins * np.roll(spins, 1, axis=1), axis=1)
    transfer = np.exp(beta * (spins @ spins.T
                              + (row_energy[:, None] + row_energy) / 2)) / 2**width
    power = np.linalg.matrix_power(transfer, steps)
    return log(power[np.arange(len(spins)), shifted].sum())


def thin_wilson_log_trace(width, steps, shift, beta):
    """4D Z2 Wilson with sides width, steps, 1, 1. Omit common volume constants."""
    area = width * steps
    return (np.log1p(np.tanh(beta)**area)
            + 2 * ising_log_trace(width, steps, shift, beta))


def thin_test(beta, n=2, m=6):
    s = m // 2
    z = lambda width, steps, shift=0: thin_wilson_log_trace(width, steps, shift, beta)
    warm, cold = z(m, n), z(2 * n, s)
    skew, rotated = z(m, n, s), z(2 * n, s, n)
    doubled = z(m, 2 * n)
    assert abs(skew - rotated) < 2e-12
    assert abs(doubled - z(2 * n, m)) < 2e-12
    s_w, s_c = 2 * warm - doubled, 2 * cold - doubled
    h_w, h_c = warm - skew, cold - rotated
    assert abs(s_w - (2 * h_w + s_c - 2 * h_c)) < 3e-12
    assert min(s_w, s_c, h_w, h_c) >= -1e-13

    odd = m + 1
    q = s + 1
    odd_entropy = 2 * z(odd, n) - z(odd, 2 * n)
    odd_bound = h_w + z(2 * q, n) - z(2 * q, n, q) + s_c
    assert odd_entropy < odd_bound + 1e-12
    return s_w, h_w, s_c, h_c, odd_entropy, odd_bound


def su2_torus_entropy(beta, area):
    levels = np.arange(1, int(3 * beta + 64))
    powers = (ive(levels, beta) / ive(1, beta))**area
    assert powers[-1] < 1e-30
    return 2 * log(powers.sum()) - log(powers @ powers)


def toron_checks():
    """Check the commutator identity and both radial estimates for beta^3 J."""
    rng = np.random.default_rng(298)
    quats = rng.normal(size=(100, 2, 4))
    quats /= np.linalg.norm(quats, axis=-1, keepdims=True)

    def matrix(q):
        a, b, c, d = q
        return np.array([[a + 1j*b, c + 1j*d], [-c + 1j*d, a - 1j*b]])

    residual = 0.0
    for g, h in quats:
        x, y = matrix(g), matrix(h)
        comm = x @ y @ x.conj().T @ y.conj().T
        target = 2 * np.linalg.norm(np.cross(g[1:], h[1:]))**2
        residual = max(residual, abs(1 - comm.trace().real / 2 - target))
    assert residual < 2e-15
    nodes, weights = np.polynomial.legendre.leggauss(32)
    norm = 1 + nodes[:, None, None]**2 + nodes[None, :, None]**2 + nodes**2
    cube = np.einsum("i,j,k,ijk", weights, weights, weights, norm**-2)
    leading = cube / (2 * pi**4)
    assert abs(leading - 1 / (8 * pi**2)) < 5e-16
    print(f"one-site SU(2) limit beta^3 J/log(beta) {leading:.12f}")
    for beta in (256., 65536., 2.**48):
        log_length = log(beta) / 4 - log(2)
        lower = exp(-1) * log_length / (256 * pi**4)
        upper = 32 + 2048 / (9 * pi**4) * (1 / 12 + log_length)
        print(f"four holonomies beta={beta:g}  analytical bracket for beta^3 J",
              f"[{lower:.8g}, {upper:.8g}]")
    return residual


def scalar_thermal(spatial, steps, mass, axis):
    """Real lattice Gaussian, vacuum-normalized. Mass in inverse lattice units."""
    k = [np.arange(s) for s in spatial]
    sine = [np.sin(np.pi * axis_k / s)**2 for axis_k, s in zip(k, spatial)]
    en = 2 * np.arcsinh(np.sqrt((mass / 2)**2
                                + sine[0][:, None, None]
                                + sine[1][None, :, None] + sine[2]))
    z = np.exp(-steps * en)
    weights = np.log1p(z) - np.log1p(-z)
    return weights.sum(), np.compress(k[axis] % 2 == 1, weights, axis=axis).sum()


def gaussian_test(m, n):
    mass = 1 / m
    sw, hw = scalar_thermal((m, m, m), n, mass, 0)
    sc, hc = scalar_thermal((2 * n, m, m), m // 2, mass, 0)
    assert abs(sw - 2 * hw - sc + 2 * hc) < 1e-8
    return sw, hw, sc, hc


if __name__ == "__main__":
    total, discrepancy = su2_geometry()
    print(f"SU(2) plaquettes {total}, max discrepancy {discrepancy:.3g}")
    print(f"quaternion commutator max discrepancy {toron_checks():.3g}")
    for beta in (0.32, 0.60, 1.4):
        print(f"4D Z2 beta={beta}  Sw,hw,Sc,hc,Sodd,bound",
              " ".join(f"{v:.9f}" for v in thin_test(beta)))
    for beta in (12, 48, 192):
        print(f"2D SU(2) A=24 beta={beta}  S={su2_torus_entropy(beta, 24):.9f}")
    for side, length in ((24, 3), (48, 4), (96, 5)):
        print(f"4D Gaussian M={side} n={length}  Sw,hw,Sc,hc",
              " ".join(f"{v:.9f}" for v in gaussian_test(side, length)))
