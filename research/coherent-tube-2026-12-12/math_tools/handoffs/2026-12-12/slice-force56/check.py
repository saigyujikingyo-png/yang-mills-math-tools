"""Finite checks for CENTER, MIRROR, REPLACE and BOUNDARY. Requires NumPy/SciPy."""

from fractions import Fraction as R
from math import pi, sqrt

import numpy as np
from scipy.special import expit, logsumexp, roots_legendre


def posterior_and_flow():
    # A finite reversible model checks the spectral constants and iid identities.
    rng = np.random.default_rng(2026121256)
    nx, ny = 7, 5
    beta = 2.3
    theta = np.linspace(0.1, 1.8, nx)
    x = np.column_stack((np.cos(theta), np.sin(theta)))
    y = rng.normal(size=(ny, 2))
    y /= np.linalg.norm(y, axis=1)[:, None]
    s = rng.normal(size=ny) + 1j * rng.normal(size=ny)
    alpha = rng.uniform(size=ny)

    def arms(points):
        b = np.exp(beta * points @ y.T) * alpha
        return b, b / b.sum(axis=1)[:, None]

    b, p = arms(x)
    f = p @ s
    u = np.column_stack((-np.sin(theta), np.cos(theta))) @ y.T
    m = (p * u).sum(axis=1)
    gamma = (p * (u - m[:, None])**2).sum(axis=1)
    df = beta * ((p * u) @ s - f * m)
    dm = beta * gamma - (p * (x @ y.T)).sum(axis=1)
    values = []
    for step in (-1e-5, 1e-5):
        xx = np.column_stack((np.cos(theta + step), np.sin(theta + step)))
        _, pp = arms(xx)
        uu = np.column_stack((-np.sin(theta + step), np.cos(theta + step))) @ y.T
        values.append((pp @ s, (pp * uu).sum(axis=1)))
    assert np.max(abs((values[1][0] - values[0][0]) / 2e-5 - df)) < 3e-9
    assert np.max(abs((values[1][1] - values[0][1]) / 2e-5 - dm)) < 3e-9
    for i in range(nx):
        iid = np.outer(p[i], p[i])
        assert abs((iid * (u[i, :, None] - u[i, None, :])**2).sum() - 2 * gamma[i]) < 1e-12

    law = np.einsum("ij,ik->ijk", b, b)
    law /= law.sum()
    d = np.sum(law * abs(f[:, None, None] - s[None, :, None])**2)
    sbar = (s[:, None] + s[None, :]) / 2
    assert abs(np.sum(law * abs(f[:, None, None] - sbar[None])**2) - d / 2) < 1e-12
    eig, weight = [], []
    for j in range(ny):
        for k in range(ny):
            marginal = law[:, j, k]
            lap = np.zeros((nx, nx))
            for i in range(nx - 1):
                v = np.zeros(nx)
                v[i], v[i + 1] = 1, -1
                lap += np.outer(v, v) * sqrt(marginal[i] * marginal[i + 1])
            root = np.sqrt(marginal)
            values, basis = np.linalg.eigh(lap / np.outer(root, root))
            eig.extend(values[1:])
            weight.extend(abs(basis[:, 1:].T @ (root * f))**2)
    lam, wt = np.array(eig), np.array(weight)
    assert lam.min() > 0 and wt.sum() <= d / 2
    q = wt @ lam
    for t in (0.005, 0.1, 0.7, 3.0):
        a = np.exp(-t * lam)
        qt = wt @ (a**2 * lam)
        assert qt <= min(q, wt.sum() / (2 * np.e * t)) + 1e-12
        assert wt @ (1 - a)**2 <= min(t * q, wt.sum()) + 1e-12
        assert wt @ (lam * a)**2 <= min(q / (2 * np.e * t), wt.sum() / (np.e * t)**2) + 1e-12
        assert wt @ (1 - a**2) <= min(2 * t * q, wt.sum()) + 1e-12
    print("Covariance, iid splitting and conditional heat factors passed")


def change_of_measure():
    rng = np.random.default_rng(2026121257)
    for dim in (1, 3, 7, 31):
        for _ in range(9):
            h, dh = rng.normal(size=(2, dim))
            cap = h @ h + rng.uniform(0.01, 1)
            hpad = sqrt(cap - h @ h)
            hv = np.r_[h, hpad]
            dv = np.r_[dh, -(h @ dh) / hpad]
            assert abs(hv @ hv - cap) < 1e-12 and abs(hv @ dv) < 1e-12
            # Discrete bracket of a deterministic three-step Brownian integral.
            assert abs((0.25 + 0.25 + 0.5) * (hv @ dv)) < 1e-12
    assert R(1, 2) * R(1, 2) == R(1, 4)
    power = R(1, 5)
    assert (1 - power) / 4 == power
    assert (1 + power) / 2 > power
    assert 1 - power == R(4, 5)
    print("Orthogonal likelihood padding, t/4 and beta^(-1/5) exponents passed")


def sinh_log_and_derivative(z):
    # log(sinh(z)/z) and coth(z)-1/z.  z >= 0.
    small = z < 1e-3
    val = np.zeros_like(z)
    derivative = np.zeros_like(z)
    r = z[small]
    val[small] = r**2 / 6 - r**4 / 180 + r**6 / 2835
    derivative[small] = r / 3 - r**3 / 45 + 2 * r**5 / 945
    r = z[~small]
    val[~small] = r + np.log(-np.expm1(-2 * r)) - np.log(2 * r)
    derivative[~small] = 1 / np.tanh(r) - 1 / r
    return val, derivative


def boundary_integrals(beta, n):
    # By parity take x=sin(phi)>=0, and use theta for |Re Y|=cos(theta).
    nodes, weights = roots_legendre(n)
    angles, qweights = (1 + nodes) * pi / 4, weights * pi / 4
    x, s = np.sin(angles), np.cos(angles)
    y0, v = np.cos(angles), np.sin(angles)
    z = beta * np.outer(s, v)
    logav, dlogav = sinh_log_and_derivative(z)
    base = np.log(2 / pi * qweights * v**2) + logav - 4 * beta * v**2
    pieces = []
    for sign in (1, -1):
        logits = base + sign * beta * np.outer(x, y0)
        li = logsumexp(logits, axis=1)
        posterior = np.exp(logits - li[:, None])
        pieces.append((li, sign * (posterior * y0).sum(axis=1),
                       (posterior * dlogav * v).sum(axis=1)))
    (lp, a, b), (lm, c, d) = pieces
    delta = lp - lm
    p = expit(delta)
    logpq = -np.logaddexp(0, delta) - np.logaddexp(0, -delta)
    force = (s * (a - c) - x * (b - d))**2
    logmeasure = np.log(4 / pi * qweights * s**2)
    logz = logsumexp(logmeasure + 2 * np.logaddexp(lp, lm))
    cross = logmeasure + lp + lm + np.log(4) - logz
    loss = logsumexp(cross)
    logroot = cross + logpq + np.log(beta) + np.log(force)
    energy = logsumexp(logroot)
    psame = np.exp(logroot - energy) @ (p**2 + (1 - p)**2)
    return np.array([np.exp(energy - loss) / sqrt(beta), psame, energy / beta])


def boundary():
    assert R(1, 8) - R(1, 18) > 0
    assert R(15, 8) < 3 * pi**2 / 11 < R(15, 4)
    c = R(1, 8) - R(1, 63 * 8)
    assert 4 * R(63, 64) * c == R(31, 64)
    assert R(1, 1) - R(2, 2) + R(2, 3) == R(2, 3)
    expected = np.array([sqrt(31 / (64 * pi)), 2 / 3, -15 / 8])
    print("beta      Q/(D sqrt(beta))     P(equal signs)       log Q / beta")
    previous = np.full(3, np.inf)
    for beta in (10, 40, 160, 640):
        value = boundary_integrals(beta, 320)
        coarse = boundary_integrals(beta, 240)
        assert np.max(abs(value - coarse)) < 2e-6
        print(f"{beta:4d}        {value[0]:.8f}             {value[1]:.8f}         {value[2]:.8f}")
        assert np.all(abs(value - expected) < previous)
        previous = abs(value - expected)
    assert np.all(previous < np.array([0.002, 0.002, 0.04]))
    print("Asymptotic values", expected)


if __name__ == "__main__":
    posterior_and_flow()
    change_of_measure()
    boundary()

