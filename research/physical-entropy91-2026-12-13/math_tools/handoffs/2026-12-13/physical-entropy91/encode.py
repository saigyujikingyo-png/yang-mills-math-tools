"""Finite spectral tests for ENCODING, FOCK and INNOVATION. NumPy only."""
import itertools
import math

import numpy as np


def entropy(roots):
    p = roots[roots > 0]
    return float(-p @ np.log(p))


def binary(p):
    return entropy(np.array([p, 1 - p]))


def boson(x):
    if x == 0:
        return 0.
    return np.log1p(x) + x * np.log1p(1 / x)


def prefix(values, prob):
    rows = range(len(prob))
    v = []
    for k in range(values.shape[1]):
        groups = {}
        for i in rows:
            groups.setdefault(tuple(values[i, :k]), []).append(i)
        var = 0.
        for idx in groups.values():
            px = prob[idx]
            x = values[idx, k]
            var += px @ ((x - (px @ x) / px.sum()) ** 2)
        v.append(var)
    return np.asarray(v)


def qubit_entropy_bound(v, u):
    return float((np.sin(2 * np.sqrt(u)) ** 2 / 4 * np.log(1 / u)) @ v)


def heat_test(seed):
    rng = np.random.default_rng(seed)
    dim = 5 + seed % 7
    M = min(dim - 1, 2 + seed % 5)
    act = rng.normal(size=(dim, dim))
    act = np.exp(act)
    P = act @ act.T
    w, q = np.linalg.eigh(P)
    w /= w[-1]
    P = (q * w) @ q.T
    omega = np.abs(q[:, -1]) if seed % 2 else rng.random(dim)
    omega /= np.linalg.norm(omega)
    pr = omega ** 2
    if seed % 7 == 0:
        # A singular input on purpose.
        raw = rng.integers(-1, 2, (dim, M))
        raw[:, -1] = raw[:, 0]
    elif seed % 3:
        raw = rng.integers(-1, 2, (dim, M))
    else:
        raw = rng.choice([-1, 1], (dim, M))
    f = raw - pr @ raw
    f /= max(1., np.linalg.norm(f, axis=1).max())
    G = f.T @ (pr[:, None] * f)
    d = f[:, None, :] - f[None, :, :]
    a = 1 / (1 + seed % 4)
    D = np.einsum('ab,abi,abj->ij', omega[:, None]*P*omega, d, d) / (2*a)
    c0 = (1 - omega @ P @ omega) / a
    s = a * (1 + seed % 6)
    positive = w > 1e-14
    logZ = np.log((w[positive] ** (s/a)).sum())
    # Test the matrix trial with noncommuting G,D.
    scale, O = np.linalg.eigh(G)
    O = O[:, scale > 1e-10]
    scale = scale[scale > 1e-10]
    if len(scale) == 0:
        raise AssertionError("empty support")
    A = 2 * (O.T @ D @ O) / (scale[:, None] + scale[None, :])
    assert np.linalg.norm(np.diag(scale) @ A + A @ np.diag(scale) - 2*O.T @ D @ O) < 1e-9
    lam, C = np.linalg.eigh(A)
    assert lam.min() >= -1e-9
    V = O @ C
    z = f @ V
    logt = -1 - s * lam
    t = np.exp(logt)
    x = z * np.sqrt(t / 2)
    coh = np.exp(-np.sum((x[:, None, :] - x[None, :, :])**2, axis=2)/2)
    N = np.sum(pr[:, None] * x**2)
    # Direct sandwich trace numerator via the overlap identity.
    two = np.sum(x*x, axis=1)
    cross = (z * np.sqrt(t)) @ z.T
    numerator = pr @ np.exp(-two[:, None] - two + cross) @ pr
    assert numerator <= 1 + 1e-10
    d1 = np.diag(V.T @ D @ V)
    g1 = np.diag(V.T @ G @ V)
    base = -0.5 * ((logt * t) @ g1)
    assert abs(base - s/2 * (t @ d1) - g1 @ t / 2) < 1e-9
    v = prefix(f, pr)
    u = 0.01 + 0.45 * rng.random(M)
    qubit = np.cos(d * np.sqrt(u)).prod(axis=2)
    # Energy, entropy, and compression checked against the direct spectral matrix.
    truncations = 0
    for case, gram, charges, lb in (
        (0, coh, t @ d1 / 2, base - np.log(numerator)),
        (1, qubit, u @ np.diag(D), qubit_entropy_bound(v, u)),
    ):
        rho = omega[:, None]*gram*omega
        peaks = np.linalg.eigvalsh(rho)
        assert peaks.min() > -2e-11 and abs(peaks.sum() - 1) < 1e-10
        S = entropy(peaks)
        assert S + 1e-10 >= lb
        Cfull = c0 + charges
        assert (1 - np.trace(P @ rho)) / a <= Cfull + 1e-9
        for eps in (0.15, 0.45, 0.75, 0.995):
            r = w >= 1 - eps
            p = max(0., min(1., np.trace(q[:, ~r].T @ rho @ q[:, ~r])))
            assert p <= a * Cfull / eps + 1e-9
            L = p * M * math.log(2) if case else (p * M * boson(N/(p*M)) if p > 0 else 0.)
            assert (1-p) * logZ + 1e-9 >= S - binary(p) - L + s*np.log1p(-eps)/eps*Cfull
            if len(w) > r.sum() > 1:
                truncations += 1
    return truncations, int(np.linalg.norm(G@D - D@G) > 1e-8), len(scale) < M


def cube(n):
    # A full set of sign products on a finite spatial torus.
    f = np.array([np.einsum('i,j,k->ijk', sn[:n], sn[n:2*n], sn[2*n:]).reshape(-1)
                  for sn in itertools.product([-1, 1], repeat=3*n)])
    G = f.T @ f
    assert np.array_equal(G, len(f) * np.eye(n**3, dtype=int))
    v = prefix(f, np.full(len(f), 1/len(f)))
    assert np.allclose(sorted(v)[-(3*n-2):], 1)
    assert abs(v.sum() - (3*n-2)) < 1e-8
    return n**3, int(round(v.sum()))


def run():
    data = [heat_test(91*1000+n) for n in range(384)]
    print("ENCODING", len(data), "nontrivial spectral cuts, noncommuting, singular", tuple(map(int, np.sum(data, axis=0))))
    print("INNOVATION", [cube(n) for n in (2, 3, 4)])


if __name__ == "__main__":
    run()
