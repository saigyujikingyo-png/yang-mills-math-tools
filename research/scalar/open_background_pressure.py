"""Finite checks for the free-ended Wilson background and its four-step Gram."""

from itertools import combinations, product
from math import pi

import numpy as np
from scipy.linalg import block_diag, null_space
from scipy.special import roots_legendre

from scalar.weak_thermal_pressure import rescaled_thermal_integral


def direct_open_determinant(side, steps):
    """Build the curl action on each time slice and fix temporal gauge."""
    sites = list(product(range(side), repeat=3))
    size = len(sites)
    lookup = {site: index for index, site in enumerate(sites)}
    step = np.eye(3, dtype=int)

    def neighbor(site, axis):
        return lookup[tuple((np.asarray(site) + step[axis]) % side)]

    grad = np.zeros((3 * size, size))
    curl = np.zeros((3 * size, 3 * size))
    for index, site in enumerate(sites):
        for axis in range(3):
            grad[3 * index + axis, index] -= 1
            grad[3 * index + axis, neighbor(site, axis)] += 1
        for orient, (i, j) in enumerate(combinations(range(3), 2)):
            row = curl[3 * index + orient]
            row[3 * index + i] += 1
            row[3 * neighbor(site, i) + j] += 1
            row[3 * neighbor(site, j) + i] -= 1
            row[3 * index + j] -= 1
    # Fixed-gauge initial slice, with the three constant harmonic modes pinned.
    first = null_space(grad.T)
    weight = np.ones(steps + 1)
    weight[[0, -1]] = .5
    diff = np.diff(np.eye(steps + 1), axis=0)
    h = (np.kron(diff.T @ diff, np.eye(3 * size))
         + np.kron(np.diag(weight), curl.T @ curl))
    for i in range(3):
        u = np.zeros(3 * size)
        u[i::3] = size**-.5
        h[:3 * size, :3 * size] += np.outer(u, u)
    basis = block_diag(first, np.eye(steps * 3 * size))
    sign, actual = np.linalg.slogdet(basis.T @ h @ basis)
    assert sign == 1
    exact = 0.
    for p in sites[1:]:
        kappa = 4 * np.sum(np.sin(pi * np.asarray(p) / side)**2)
        omega = np.arccosh(1 + kappa / 2)
        exact += 2 * np.log(np.sinh(omega) * np.sinh(steps * omega))
    return abs(exact - actual)


def cap_minimum(delta):
    """Smallest single-link ball Gram relative to full Haar, with stable variance."""
    nodes, weights = roots_legendre(64)
    theta = delta * (nodes + 1) / 2
    measure = weights * delta / pi * np.sin(theta)**2
    z = -2 * np.sin(theta / 2)**2
    mass = measure.sum()
    zmean = (z @ measure) / mass
    # In the Haar-orthonormal basis 1,2 cos(theta), determinant = 4 M^2 Var.
    determinant = 4 * mass * (measure @ (z - zmean)**2)
    trace = measure @ (1 + 4 * (1 + z)**2)
    high = (trace + np.sqrt(trace**2 - 4 * determinant)) / 2
    tangent = 4 / 3 * (measure @ np.sin(theta)**2)
    return min(determinant / high, tangent)


def rescaled_pressure(b, c):
    result = 0.
    for k, weight in [(2 * b, 1.), (2 * c, 1.), (b + c, -2.)]:
        result += weight * (b / (2 * k))**3 * rescaled_thermal_integral(2 * k)
    return 3 * result


def positive_trace_test():
    """A positive kernel on a connected Ising row, with all translations included."""
    width, coupling, b, c, n = 6, .45, 1, 3, 8
    spins = np.array(list(product((-1, 1), repeat=width)))
    spatial = np.sum(spins * np.roll(spins, 1, axis=1), axis=1)
    t = np.exp(coupling * (spins @ spins.T + (spatial[:, None] + spatial) / 2))
    t /= np.linalg.eigvalsh(t)[-1]
    one = np.ones(len(spins)) / np.sqrt(len(spins))
    amp = lambda k: one @ np.linalg.matrix_power(t, k) @ one
    rho = np.linalg.matrix_power(t, n)
    rho /= np.trace(rho)
    ub = np.linalg.matrix_power(t, b) @ one / np.sqrt(amp(2 * b))
    fidelity = amp(b + c)**2 / (amp(2 * b) * amp(2 * c))
    thermal = ub @ rho @ ub
    assert thermal <= fidelity + 1e-13
    return fidelity, thermal


if __name__ == "__main__":
    for side, k in [(2, 1), (2, 4), (3, 3)]:
        error = direct_open_determinant(side, k)
        assert error < 2e-11
        print(f"open curl log determinant, r={side}, k={k}, error {error:.3g}")
    for d in (.3, .1, .03, .01):
        print(f"single-link cap delta={d}, min Gram/delta^7 {cap_minimum(d)/d**7:.10f}")
    exact = 3 * pi**2 / 5760 * (1 + 1/8 - 16/27)
    for b in (2, 4, 8, 16, 32):
        print(f"b={b}, doubling coefficient {rescaled_pressure(b,2*b):.10f}, "
              f"one-step coefficient {b*b*rescaled_pressure(b,b+1):.10f}")
    print(f"limiting coefficient {exact:.10f}; optimum {3*pi**2/5760:.10f}")
    print(f"one-step limit {3*pi**2/1920:.10f}")
    print("connected finite-kernel fidelity and ordinary thermal weight", positive_trace_test())
