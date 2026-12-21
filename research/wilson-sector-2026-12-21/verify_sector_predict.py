"""SP.2–5 finite dimensional checks. No estimates from Wilson samples."""
import itertools

import numpy as np


def new_corr(rng, n):
    u = rng.normal(size=(n, n+2))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    return u @ u.T


def one_hot_centered(code, n, weights):
    indicator = np.eye(n)[code, 1:]
    centered = indicator - weights @ indicator
    return np.linalg.qr(np.sqrt(weights)[:, None] * centered)[0]


def markov_chain(rng, n, d):
    # Compare the full variational problem over arbitrary joint past and future
    # functions with the explicit reduction using only single slice functions.
    x = np.asarray(list(itertools.product(range(d), repeat=n+1)))
    tables = rng.uniform(.08, 1., size=(n, d, d))
    pi = np.prod(tables[np.arange(n), x[:, :-1], x[:, 1:]], axis=1)
    pi /= pi.sum()
    z = [one_hot_centered(x[:, t], d, pi) for t in range(n+1)]
    source = z[0] @ rng.normal(size=d-1)
    theta = new_corr(rng, n)
    lam = rng.uniform(.25, 10.)
    cols = []
    for t in range(1, n+1):
        future = x[:, t:] @ d**np.arange(n+1-t)
        past = x[:, :t] @ d**np.arange(t)
        f = one_hot_centered(future, d**(n+1-t), pi)
        b = one_hot_centered(past, d**t, pi)
        cols.append((np.hstack((f, b)), np.hstack((f, 0*b))))
    fsum = np.hstack([f for _, f in cols])
    p = np.zeros((n, len(pi), fsum.shape[1]))
    start = 0
    for i, (v, _) in enumerate(cols):
        p[i, :, start:start+v.shape[1]] = v
        start += v.shape[1]
    penalty = np.einsum('ij,ika,jkb->ab', np.linalg.inv(theta), p, p, optimize=True)
    obj = fsum.T @ fsum + lam * penalty
    vec = fsum.T @ source
    full = vec @ np.linalg.solve(obj, vec)

    op = [z[i].T @ z[i+1] for i in range(n)]
    q = np.vsplit(np.eye((d-1)*n), n)
    mat = (op[0] @ q[0]).T @ (op[0] @ q[0])
    mat0 = mat.copy()
    for t in range(n):
        g = q[t] if t == n-1 else q[t] - op[t+1] @ q[t+1]
        b = np.eye(d-1) - op[t].T @ op[t]
        u = theta[:t, :t].sum()
        v = theta[:t, t].sum()
        assert u >= v*v - 1e-10
        k = lam / (lam+u-v*v)
        mat += lam * g.T @ b @ g + k * (q[t]+v*g).T @ b @ (q[t]+v*g)
        mat0 += lam * g.T @ b @ g + q[t].T @ b @ q[t]
    score = q[0].T @ (z[1].T @ source)
    reduced = score @ np.linalg.solve(mat, score)
    baseline = score @ np.linalg.solve(mat0, score)
    assert reduced <= baseline * (1+0.5/np.sqrt(lam)) + 1e-10
    np.testing.assert_allclose(reduced, full, atol=1e-10, rtol=1e-9)


def gaussian_jump(rng, n):
    # Quadratic Gaussian analogue with one source coordinate and n later ones.
    # A nonlinear source produces a nonzero second-derivative term in SP7.
    beta = rng.uniform(.2, 5.)
    s = rng.uniform(.1, 5.)
    lam = 1.5 * beta * s
    m = n+1
    hess = np.diag(np.full(m, 2.5)) - np.eye(m, k=1) - np.eye(m, k=-1)
    precision = beta * hess
    cov = np.linalg.inv(precision)
    theta = new_corr(rng, n)
    ell = np.tri(m, n, k=-1)
    # G = (x_0^2-E x_0^2)/2. r=(x^T R x - tr(cov R))/2.
    g = np.diag([1.] + [0.]*n)
    op = np.eye(m*m)+s*(np.kron(precision, np.eye(m))+np.kron(np.eye(m), precision))
    r = np.linalg.solve(op, g.ravel()).reshape(m, m)
    grad_cov = r @ cov @ r
    q = .5 * np.trace(g @ cov @ r @ cov)
    normr = .5 * np.trace(r @ cov @ r @ cov)
    w = []
    curled = []
    for j in range(n):
        v = np.diag(ell[:, j]) @ r
        a = s * precision @ v
        w.append(a+a.T)
        curled.append(v-v.T)
    w = np.asarray(w)
    wcov = np.einsum('jab,kba->jk', w @ cov, w @ cov)/2
    curlcov = np.einsum('jab,kab->jk', curled, curled)/2
    second = (theta * curlcov).sum()
    assert second > 0
    diag = np.diag(ell @ theta @ ell.T)
    cost = s * np.trace(grad_cov) - s * np.diag(grad_cov, 1).sum()/1.5
    cost += s/lam * (diag @ np.diag(grad_cov)) + s*s/lam * second
    np.testing.assert_allclose(normr+cost+(theta*wcov).sum()/lam, q, atol=1e-10)


def tensor_blocks(rng):
    # Check the conditional loss sum, using independent finite blocks.
    n, m = 4, 6
    a, b = rng.normal(size=n), rng.normal(size=m)
    def lap(k):
        r = rng.uniform(0, 1, size=(k, k))
        return np.diag((r+r.T).sum(axis=0)) - r - r.T
    x, y = lap(n), lap(m)
    f = (a[:, None]+b).ravel()
    full = np.kron(x, np.eye(m))+np.kron(np.eye(n), y)
    def loss(v, matrix):
        return v @ matrix @ np.linalg.solve(np.eye(len(v))+matrix, v) / len(v)
    np.testing.assert_allclose(loss(f, full), loss(a, x)+loss(b, y), atol=1e-10)


if __name__ == "__main__":
    rng = np.random.default_rng(2026122108)
    for _ in range(12):
        markov_chain(rng, 3, 3)
        markov_chain(rng, 4, 2)
        gaussian_jump(rng, 5)
        tensor_blocks(rng)
    print("SP: 24 full Markov path optimizations, 12 Gaussian graph identities, "
          "12 independent block loss sums passed.")
