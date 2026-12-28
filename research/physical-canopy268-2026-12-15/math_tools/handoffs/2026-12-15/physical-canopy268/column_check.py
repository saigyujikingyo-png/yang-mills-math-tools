"""Finite checks for SH3 and SH5-6 on real positive-transfer circles."""
import itertools
import numpy as np


def heat(h, exponent):
    values, columns = np.linalg.eigh(h)
    return (columns * np.exp(-exponent * values)) @ columns.T


def cycle(kernels):
    result = np.eye(len(kernels[0]))
    for kernel in kernels:
        result = result @ kernel
    return result.trace()


def check(seed):
    rng = np.random.default_rng(seed)
    d, rows, k = 4, 3, 128
    weights = rng.uniform(0.05, 0.27, (d, d))
    weights = (weights + weights.T) / 2
    h = np.diag(weights.sum(axis=0)) - weights
    energy = float(rng.uniform(0.02, 0.25))
    multiplicity = int(rng.integers(2, 5))
    levels = np.array([0.] + [energy] * multiplicity)
    H = np.kron(np.eye(multiplicity + 1), h) + np.kron(np.diag(levels), np.eye(d))
    # R merges whole active copies, A is the support ideal.
    direction = rng.uniform(0.1, 1., len(levels))
    direction[0] = 0.
    direction /= np.linalg.norm(direction)
    R = np.kron(np.outer(direction, direction), np.eye(d))
    A = np.kron(np.diag([0.] + [1.] * multiplicity), np.eye(d))
    q = rng.dirichlet(np.ones(3))
    obs = np.vstack((q, q, rng.dirichlet(np.ones(3), size=d-2)))
    features = np.tile(obs, (len(levels), 1))
    E = np.diag(np.all(np.isclose(features, q), axis=1).astype(float))
    # The physical eigenvectors lift to mutually disjoint microscopic emissions.
    V = np.zeros((3*len(H), len(H)))
    V[np.arange(3*len(H)), np.repeat(np.arange(len(H)), 3)] = np.sqrt(features.ravel())
    step = heat(H, 1/k)
    raw = V @ step @ V.T
    residuals = []
    def same(left, right):
        residuals.append(float(np.max(np.abs(left - right))))
    same(np.linalg.matrix_power(raw, 4*k), V @ heat(H, 4) @ V.T)
    assert raw.min() >= -1.e-12
    for proj in (A, R, E):
        same(proj @ proj, proj)
    same(A @ R, R)
    same(R @ E, E @ R)
    same(R @ step, step @ R)
    assert np.linalg.norm(E @ step - step @ E) > 1.e-5
    for label in range(3):
        mask = (np.arange(len(raw)) % 3 == label).astype(float)
        compressed = V.T @ (mask[:, None] * V)
        same(compressed @ E, q[label] * E)
    small = h[:2, :2] + energy*np.eye(2)
    killed = heat(small, 4).trace()
    Alower = multiplicity*killed
    # Explicit unequal physical spacings and two positive gaps about each read.
    spacings = [k, 3*k//4, 9*k//4]
    kernels = [np.linalg.matrix_power(step, distance) for distance in spacings]
    uncut = cycle([R] + kernels)
    mass = cycle([R] + [E @ t for t in kernels])
    same(cycle([A] + [E @ t for t in kernels]), multiplicity*mass)
    assert uncut >= mass >= killed-1.e-12
    assert cycle([A, heat(H, 4)]) >= Alower
    refined = np.linalg.matrix_power(E @ step @ E, 4*k)
    assert mass+1.e-12 >= np.trace(R @ refined) >= killed-1.e-12
    # Simultaneous tests of all 27 joint cells, with arbitrary non-factorized payoff.
    atoms = list(itertools.product(range(3), repeat=rows))
    target = np.array([mass * np.prod(q[list(a)]) for a in atoms])
    payoff = rng.random(len(target))
    errors = []
    for width in (16, 4, 1, 0):
        t = np.linalg.matrix_power(step, width)
        read = [E @ t @ np.diag(features[:, a]) @ t @ E for a in range(3)]
        bridge = [np.linalg.matrix_power(step, gap-2*width) for gap in spacings]
        cells = np.array([cycle([R] + [read[a] @ s for a, s in zip(atom, bridge)])
                          for atom in atoms])
        assert cells.min() >= -1.e-12 and uncut >= cells.sum()-1.e-12
        errors.append(np.linalg.norm(cells-target, ord=1))
    same(cells, target)
    same(cells @ payoff, target @ payoff)
    assert errors[2] < errors[0]
    return np.max(residuals), np.asarray(errors)


if __name__ == '__main__':
    results = [check(seed) for seed in range(64)]
    err = max(x[0] for x in results)
    assert err < 1.e-10
    print('64 transfer tables, 6912 joint cells, max equality residual %.3g' % err)
    print('worst L1 discrepancies at gap = (16,4,1,0)/128')
    print(np.max([x[1] for x in results], axis=0))
