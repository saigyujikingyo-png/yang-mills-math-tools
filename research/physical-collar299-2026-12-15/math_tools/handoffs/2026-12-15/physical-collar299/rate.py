"""Small independent checks for Rate324. Python 3 and NumPy, no file output."""
from itertools import combinations
import math
import numpy as np


def below(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert np.all(a <= b + 8e-8 * (1 + abs(b))), (a, b)


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-7, atol=2e-8)


def psi(d):
    return d - 3 + 4 * np.exp(-d/2) - np.exp(-d)


def bins(pi, labels):
    n = int(labels.max() + 1)
    mat = np.eye(n)[labels]
    return mat * np.sqrt(pi[:, None] / (pi @ mat))


def spectral(pi, f, v, lambdas, cap):
    # v is orthonormal in counting coordinates. f is the physical amplitude.
    form = v.T @ (np.sqrt(pi) * f)
    diag = v**2 @ lambdas / pi
    h = np.clip(np.log(np.maximum(diag, 1e-300)), 0, cap)
    theta = -np.log(np.maximum(lambdas, 1e-300))
    cut = np.unique(np.clip(np.r_[0, theta, cap], 0, cap))
    cost = np.zeros_like(f)
    for low, high in zip(cut[:-1], cut[1:]):
        component = (v @ (form * (theta <= low))) / np.sqrt(pi)
        cost += (high - low) * np.maximum(0, 1 - abs(component) / f)**2
    charge = cap * (1 - form @ form) + np.minimum(cap, theta) @ (form**2)
    below(psi(np.clip(2 * np.log(f), 0, cap)), h + cost)
    below((pi * f**2) @ cost, charge)
    return charge


def rate(pi, f, K, cap):
    q = pi @ K
    u = np.log(np.maximum(K, 1e-300) / q)
    g = (pi * f) @ K / q
    d = np.clip(2 * np.log(f), 0, cap)
    risk = np.sum(pi[:, None] * K * (f[:, None] - g)**2)
    equal(risk, 1 - q @ (g**2))
    for estimate in [g, np.sqrt((pi * f**2) @ K / q)]:
        r = np.clip(u, 0, cap)
        lost = np.maximum(0, 1 - estimate / f[:, None])**2
        phi = (K * (r + (cap - r) * lost)).sum(1)
        below(psi(d), phi)
        below((pi * f**2) @ phi, (pi * f**2) @ (K * r).sum(1) + cap * risk)
    return risk


def diagonal(rng, H, pi, f, cap):
    root = np.sqrt(pi)
    w, v = np.linalg.eigh(H)
    n = 6
    s, t = rng.uniform(.04, 3), rng.uniform(.05, 9)
    step = (v * np.exp(-w*s/n)) @ v.T
    heat = np.linalg.matrix_power(step, n)
    k = np.diag(heat) / pi
    below(1, k)
    for col in f.T:
        z = col * root
        q = z**2
        energy = s * (z @ H @ z)
        i = 2 * np.log(col)
        below(q @ (i - np.log(k)), energy)
        below(q @ np.log1p(t * col**2/k), energy + np.log1p(t))
        below(q @ np.clip(i, 0, cap), q @ np.minimum(cap, np.log(k)) + energy + np.log(2))
        V = rng.uniform(0, 4, len(pi))
        u = np.exp(V/(2*n))
        T = u[:, None] * step * u
        inc = np.trace(np.linalg.matrix_power(T, n)) - np.trace(heat)
        rhs = (k*pi) @ np.expm1(V)
        below((z @ T @ z)**n - 1, inc)
        below(inc, rhs)
        below(q @ V, energy + np.log1p(rhs))
        h = rng.uniform(0, 1, len(pi))
        def H2(x):
            return -x * np.log(x) - (1-x) * np.log1p(-x)
        below((q*h) @ (i-np.log(k)), energy + H2(q @ h) - q @ H2(h))


def trial(rng, cap):
    n, m = 24, 11
    raw = np.exp(rng.uniform(-6, 2, (n, m)))
    raw[np.arange(n), np.arange(n) % m] *= 35
    p = raw / raw.sum()
    pi, nu = p.sum(1), p.sum(0)
    f = np.sqrt(p / pi[:, None] / nu)
    d = np.clip(2 * np.log(f), 0, cap)
    root = np.sqrt(pi)
    eqf = root[:, None] * f
    rho = np.sqrt(p) @ np.sqrt(p).T
    vals, vecs = np.linalg.eigh(rho)
    vals = np.maximum(vals, 0)
    equal(vecs**2 @ vals, pi)
    # A random weighted graph. Construct the finite Schur complement in (3).
    row, col = np.triu_indices(n, k=1)
    D = np.eye(n)[row] - np.eye(n)[col]
    D *= np.sqrt(rng.uniform(0.4, 1, len(row)))[:, None] / n / root
    H = D.T @ D
    diagonal(rng, H, pi, f, cap)
    base = bins(pi, np.arange(n) % 6)
    orth = np.linalg.qr(np.column_stack([root, base[:, :-1]]))[0]
    V = orth[:, 1:]
    z = np.linalg.solve(H + np.outer(root, root), V)
    G = V.T @ z
    LV = np.linalg.inv(G)
    W = D @ z
    grad = D @ eqf
    smooth = z @ LV @ (V.T @ eqf)
    equal(D @ smooth, W @ np.linalg.solve(W.T @ W, W.T @ grad))
    equal((D @ smooth).T @ (D @ smooth), eqf.T @ V @ LV @ V.T @ eqf)
    below(np.sum((D @ smooth)**2, axis=0), np.sum(grad**2, axis=0))
    energy, rot = np.linalg.eigh(LV)
    test = np.column_stack([root, V @ rot])
    weights = np.r_[1, np.exp(-energy)]
    costs = []
    for j in range(m):
        costs.append(spectral(pi, f[:, j], vecs, vals, cap))
        spectral(pi, f[:, j], test, weights, cap)
        K = rng.lognormal(size=(n, 9))
        K /= K.sum(1, keepdims=True)
        rate(pi, f[:, j], K, cap)
    equal(nu @ costs, vals @ np.minimum(-np.log(np.maximum(vals, 1e-300)), cap))
    below((p * d).sum(), 3 + nu @ costs)
    # Two noncommuting hidden schedules and a random-scan compression.
    codes = np.array(np.unravel_index(np.arange(n), (2, 3, 4))).T
    projs = []
    for i in range(3):
        labels = np.unique(np.delete(codes, i, 1), axis=0, return_inverse=True)[1]
        basis = bins(pi, labels)
        projs.append(basis @ basis.T)
    a, b, c = projs
    mix = 0.3 * (a @ b @ c @ b) + 0.7 * (c @ a @ c)
    walk = np.linalg.matrix_power(sum(projs) / 3, 6)
    for j, v in enumerate(eqf.T):
        losses = np.array([np.linalg.norm(v - Q @ v)**2 for Q in projs])
        for M, coeffs in [(mix, 4 * np.array([1, .6, 1.7])), (walk, np.full(3, 4))]:
            K = np.maximum(0, M * root / root[:, None])
            risk = rate(pi, f[:, j], K, cap)
            equal(risk, 1 - np.linalg.norm(M.T @ v)**2)
            below(risk, coeffs @ losses)
    # Three pairwise records. Direct integral form of (14) and sharp residual.
    J = np.zeros(n)
    records = []
    for zcode in codes.T:
        labels = np.eye(zcode.max() + 1)[zcode]
        records.append(labels)
    for F, G in combinations(records, 2):
        p2 = F.T @ (pi[:, None] * G)
        ratio = p2 / (pi @ F)[:, None] / (pi @ G)
        J = np.maximum(J, np.log((F @ ratio * G).sum(1)))
    J = J[:, None]
    reduced = [F @ (F.T @ (pi[:, None] * f) / (pi @ F)[:, None]) for F in records]
    for g1, g2 in combinations(reduced, 2):
        for t in [0, .5, 1, 2, 5]:
            lhs = ((pi[:, None] * nu) * (2 * np.log(f) > J+t) * g1 * g2).sum()
            below(lhs, math.exp(-t/2))
    a = np.minimum(1, np.array(reduced) / f)
    rem = (1-a)**2
    cross = sum(a[j] * a[k] for j, k in combinations(range(3), 2))
    below(2 * np.maximum(d-J, 0), (np.maximum(cap-J, 0) * rem).sum(0)
          + 2 * np.maximum(d-J, 0) * cross)
    below((p * np.maximum(d-J, 0) * cross).sum(), 6)
    return m


def radial():
    # Check both ground-state transforms by numerical quadrature.
    count = 0
    t = (np.arange(8192) + .5) * (np.pi / 8192)
    s, c = np.sin(t), np.cos(t)
    for kap in [0, .2, 1, 2.5, 4, 10, 40, 100, 400]:
        w = s**2 * np.exp(kap * (c-1))
        gap = max(3, 1.25 + math.sqrt(35)*kap/8)
        for ep in [0, 1]:
            V = 2 / s**2 + ep * kap * c
            for m in [1, 2, 3, 6, 10]:
                v, vp = np.sin(m*t), m*np.cos(m*t)
                form = w @ (vp**2 + V * v**2)
                below(gap * (w @ (v**2)), form)
                if ep:
                    g = vp + (2*c/s - kap*s)*v
                    equal(w @ (g**2), form)
                for alpha in [.5, 1]:
                    a = (ep + alpha) / (3 + 2*alpha)
                    loghp = alpha*c/s + a*kap*s
                    rem = (2-alpha-alpha**2)/s**2 + alpha*(alpha+2) + a*(1-a)*kap**2*s**2
                    equal(w @ ((vp - v*loghp)**2 + rem*v**2), form)
                    count += 1
    return count


def rare():
    # Uniform x and perfect disclosure with probability eps, else '*'.
    # Return density grows with alphabet, actual clipped charge is only eps*b.
    for n in [4, 64, 512]:
        e = .0125
        K = np.column_stack([np.full(n, 1-e), e * np.eye(n)])
        pi = np.full(n, 1/n)
        q = pi @ K
        equal((K**2 / q).sum(1), 1-e + e*n)
        equal((pi[:, None] * K * np.maximum(0, np.log(np.maximum(K, 1e-300)/q))).sum(),
              e * math.log(n))
        # Diagonal posterior, no retained coordinates, direct residual.
        equal(1 - np.linalg.norm(np.sqrt(n) * np.eye(n) @ pi)**2 / n, 1 - 1/n)
    for n in [4, 16, 64]:
        H = np.ones((1, 1))
        while H.shape[0] < n:
            H = np.block([[H, H], [H, -H]])
        M = np.block([[H, -H], [-H, H]])
        d = .75
        p = (1 + d*M) / (2*n)**2
        s, t = (math.sqrt(1+d) + math.sqrt(1-d))/2, (math.sqrt(1+d)-math.sqrt(1-d))/2
        spectrum = np.linalg.svd(np.sqrt(p), compute_uv=False)**2
        equal(spectrum, np.r_[s*s, np.full(n, t*t/n), np.zeros(n-1)])
        below(np.log(p * (2*n)**2), np.log1p(d))


if __name__ == "__main__":
    rng = np.random.default_rng(324)
    n = sum(trial(rng, b) for b in [0.25, 1, 3, 7, 32] for _ in range(12))
    rare()
    print("posterior columns including D1-D5", n, "ground-state tests", radial(),
          "rare tables", 3, "Hadamard tables", 3)
