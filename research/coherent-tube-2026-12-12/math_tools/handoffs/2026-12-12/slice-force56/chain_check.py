"""Numerical check of (25), (28)-(36), (39), (46) on a reversible angular chain.

The integration uses four true coupled angles, a small Galerkin trial space
for the vector fields, and conditional Gaussian quadrature on all three cuts.
No inverse is taken on untested vector modes.
"""

from itertools import product

import numpy as np
from scipy.special import roots_hermitenorm


BETA = 0.1
N = 24
GRID = np.arange(N) * (2 * np.pi / N)
X = np.column_stack((np.cos(GRID), np.sin(GRID)))
TANGENT = np.column_stack((-np.sin(GRID), np.cos(GRID)))
SHAPE = (N,) * 4
I = np.indices(SHAPE)
CONTACT = np.exp(BETA * X @ X.T)
M = np.array([(0.21 + 0.05 * j) * np.cos(GRID - 0.7 * j) for j in range(4)])
DM = np.array([-(0.21 + 0.05 * j) * np.sin(GRID - 0.7 * j) for j in range(4)])
EXT = np.exp(-BETA * M)
MU = np.ones(SHAPE)
for j in range(4):
    MU *= EXT[j, I[j]]
    if j:
        MU *= CONTACT[I[j - 1], I[j]]
MU /= MU.sum()


def avg(a):
    return (MU * a).sum()


def assert_close(x, y, tol=2e-10):
    err = np.max(np.abs(np.array(x) - np.array(y)))
    assert err < tol, (x, y, err)


def data():
    alpha = [EXT[0] / EXT[0].sum()]
    pred = [np.sin(GRID - 0.15) + 0.45 * np.cos(2 * GRID)]
    for j in range(1, 4):
        incoming = alpha[-1] @ CONTACT
        pred.append(((alpha[-1] * pred[-1]) @ CONTACT) / incoming)
        prior = EXT[j] * incoming
        alpha.append(prior / prior.sum())
    f = [pred[j][I[j]] for j in range(4)]
    d = [f[j + 1] - f[j] for j in range(3)]
    for i, j in product(range(3), repeat=2):
        if i != j:
            assert_close(avg(d[i] * d[j]), 0)
    total = sum(avg(a * a) for a in d)
    assert_close(total, avg(f[0]**2 - f[-1]**2))
    return alpha, pred, f, d, total


def divergence(j, v, dv):
    force = (DM[j, I[j]] + np.sin(GRID[I[j]] - GRID[I[j - 1]])
             + np.sin(GRID[I[j]] - GRID[I[j + 1]]))
    return -dv[I[j]] / np.sqrt(BETA) + np.sqrt(BETA) * force * v[I[j]]


def vector_trial(f, d, total):
    basis = np.array([np.ones(N), np.cos(GRID), np.sin(GRID),
                      np.cos(2 * GRID), np.sin(2 * GRID)])
    dbasis = np.array([np.zeros(N), -np.sin(GRID), np.cos(GRID),
                       -2 * np.sin(2 * GRID), 2 * np.cos(2 * GRID)])
    fields = np.zeros((4, N, 2))
    divs = [np.zeros(SHAPE) for _ in range(4)]
    r = np.zeros(4)
    for j in (1, 2):
        jbase = np.array([divergence(j, b, db) for b, db in zip(basis, dbasis)])
        b0 = jbase.reshape(len(basis), -1)
        scalar = basis[:, I[j]].reshape(len(basis), -1)
        cost = (b0 * MU.ravel()) @ b0.T + 2 * (scalar * MU.ravel()) @ scalar.T
        target = b0 @ (MU * f[j]).ravel()
        vec = np.linalg.solve(cost, target)
        v, dv = vec @ basis, vec @ dbasis
        fields[j] = v[:, None] * TANGENT
        divs[j] = divergence(j, v, dv)
        r[j] = target @ vec
        for k in range(4):
            assert_close(avg(f[k] * divs[j]), r[j] if j == k else 0)
        sharp = avg((dv[I[j]]**2 / BETA) + v[I[j]]**2 * (
            -M[j, I[j]] + np.cos(GRID[I[j]] - GRID[I[j - 1]])
            + np.cos(GRID[I[j]] - GRID[I[j + 1]])))
        assert_close(avg(divs[j]**2), sharp)
    m = np.array([avg((fields[j]**2).sum(axis=1)[I[j]]) for j in range(4)])
    cross = avg((fields[1][I[1]] * fields[2][I[2]]).sum(axis=-1))
    assert_close(avg(divs[1] * divs[2]), -cross)
    assert 4 * r.sum() <= total + 1e-12
    assert 4 * (r.sum() + np.sum(np.diff(np.sqrt(m))**2)) <= total + 1e-12
    assert sum((r[k] + r[k + 1])**2 / avg(d[k]**2) for k in range(3)) <= r.sum() + 1e-12
    print(f"Aggregate D = {total:.10f}, restricted 4 R = {4*r.sum():.10f}")
    return fields, divs, r.sum(), m


def channel(alpha, pred, c, order):
    nodes, weights = roots_hermitenorm(order)
    xi = np.stack(np.meshgrid(nodes, nodes), axis=-1).reshape(-1, 2)
    wt = (weights[:, None] * weights / (2 * np.pi)).ravel()
    mean = np.sqrt(BETA) * (c * X[:, None, :] + X[None, :, :] / c)
    h = np.empty((N, N))
    h2 = np.empty_like(h)
    w = np.empty_like(mean)
    for i in range(N):
        z = mean[i, :, None, :] + xi[None, :, :]
        weighted = np.exp(np.sqrt(BETA) * c * z @ X.T) * alpha
        post = weighted @ pred / weighted.sum(axis=-1)
        h[i], h2[i] = post @ wt, (post**2) @ wt
        w[i] = (post * wt) @ xi
    return h, h2, w


def check_costs(arm, data_args, scale, order=36):
    alpha, pred, f, d, total = data_args
    fields, divs, r, m = arm
    residuals = []
    sum_err = sum_high = projection = t_all = 0.0
    for j in range(1, 4):
        c = scale[j - 1]
        h, h2, w = channel(alpha[j - 1], pred[j - 1], c, order)
        pair = (I[j - 1], I[j])
        residual = 2 * h[pair] - f[j - 1] - f[j]
        residuals.append(residual)
        high = h2 - h**2 - (w**2).sum(axis=-1)
        p = c * fields[j - 1, :, None, :] + fields[j, None, :, :] / c
        sum_err += avg((((w - p)**2).sum(axis=-1))[pair])
        sum_high += avg(high[pair])
        t_all += avg(h2[pair])
        projection += avg((p**2).sum(axis=-1)[pair])
        assert_close(avg(residual**2) + 4 * avg((h2 - h**2)[pair]), avg(d[j - 1]**2))
        assert_close(avg(f[j] * residual), 0)
        assert_close(avg(f[j - 1] * h[pair]), avg(h2[pair]))
    for i, j in product(range(3), repeat=2):
        if i != j:
            assert_close(avg(residuals[i] * residuals[j]), 0)
    add = sum((scale[j - 1]**-2 + scale[j]**2 - 2) * m[j] for j in (1, 2))
    assert_close(projection + avg(sum(divs)**2), r + add)
    lhs = total - 4 * r + 4 * add
    rhs = 4 * sum_err + 4 * sum_high + avg((sum(residuals) + 2 * sum(divs))**2)
    assert_close(lhs, rhs)
    print(f"Scales {scale}, exact loss {lhs:.11f}, quadrature mismatch {abs(lhs-rhs):.3g}")
    return t_all


def check_chain():
    args = data()
    arm = vector_trial(*args[2:])
    times = [check_costs(arm, args, [c] * 3) for c in (0.85, 1, 1.3)]
    assert np.all(np.diff(times) > 0)
    check_costs(arm, args, [0.85, 1.3, 1.0])
    print("Nested cuts, signed divergences, first and higher Hermite costs passed")


if __name__ == "__main__":
    check_chain()
