"""Recompute the weighted resolvent, Wilson geometry and covered updates."""
from itertools import product, combinations
from math import cosh, exp

import numpy as np

from active_check import close, transfer


def step(x, i, length):
    return tuple((v + (k == i)) % length[k] for k, v in enumerate(x))


def slope_gram():
    size = (4, 4, 4, 6)
    edges = [(x, i) for x in product(*(range(n) for n in size))
             for i in range(4)]
    n = len(edges)
    labels = {e: k for k, e in enumerate(edges)}
    d0 = np.array([0, 0, 1, 2, 2, 1], float)
    d = np.array([(d0[x[3]] + d0[step(x, i, size)[3]])/2 for x, i in edges])
    near = np.zeros((n, n), bool)
    for (x, i) in edges:
        for j in range(i+1, 4):
            f = [(x, i), (step(x, i, size), j), (step(x, j, size), i), (x, j)]
            for e, g in combinations(f, 2):
                near[labels[e], labels[g]] = True
                near[labels[g], labels[e]] = True
    assert np.all(near.sum(0) == 18)
    # Row vectors at alpha=1; endpoints of each spatial edge carry opposite signs.
    columns = {}
    phase = np.zeros((n, 2 * 2 * 3 * 4**3))
    for idx, (x, i) in enumerate(edges):
        t = x[3]
        r = int(t in (4, 5, 0))
        if i == 3 and t in (0, 3):
            continue
        for j in (range(3) if i == 3 else [i]):
            for sign in ((1, -1) if i == 3 else [1]):
                z = list(x[:3])
                z[j] = (z[j] - (sign == -1)) % 4
                label = (r, tuple(z), j)
                k = columns.setdefault(label, 2 * len(columns))
                phase[idx, k] = 1.
                if i == 3:
                    phase[idx, k+1] = sign
    gram = phase @ phase.T
    for eta in (0.02, 0.4, 2.2):
        alpha = (np.sinh(eta/4) / np.sinh(eta/2))**2
        scale = np.array([alpha if i == 3 else 1. for x, i in edges])
        table = gram * scale[None, :] * scale[:, None]
        target = (np.sinh(eta/2*(d[:, None]-d[None, :])) / np.sinh(eta/2))**2
        close(table[near], target[near])
        assert np.max(np.diag(table)) <= 1+1e-12
        np.fill_diagonal(table, 0.)
        assert (table-target).max() < 1e-12
    print("Time-slope Gram / unordered pairs / coface",
          n, n*(n-1)//2, int(near.sum()//2))


def single(rate_count):
    configs, law = transfer(rate_count)[:2]
    n = len(law)
    root = np.sqrt(law)
    losses = []
    for i in range(rate_count):
        rest = np.delete(configs, i, axis=1)
        incidence = np.all(rest[:, None, :] == rest[None, :, :], axis=2)
        proj = incidence * law
        proj /= proj.sum(axis=1)[:, None]
        proj *= root[:, None] / root[None, :]
        losses.append(np.eye(n) - proj)
    return configs, root, losses


def weighted():
    states, root, losses = single(8)
    d = np.array([0, 0, 1, 2, 3, 3, 2, 1], float)
    x = sum(losses)
    n = len(root)
    g = states[:, 1]*root
    w = states[:, 5]*root
    maxerr = 0.
    for eta in (0.035, 0.2, 0.5, 0.8, 1.2):
        b = np.exp(eta*d)
        eps = cosh(eta)-1.
        u = np.linalg.solve(x+eps*np.eye(n), g)
        factors = b[:, None]*np.array([z @ u for z in losses])
        v = factors.sum(0)
        table = factors @ factors.T
        error = ((np.cosh(eta*(d[:, None]-d[None, :]))-1.)*table).sum()
        l2 = np.trace(table)
        maxerr = max(maxerr, abs(g @ v - v @ v - eps*l2-error))
        close(w @ (x @ u), exp(-3*eta)*(w @ v))
        assert error >= -eps*l2-1e-11
        assert np.linalg.norm(v) <= np.linalg.norm(g)+1e-11
        assert abs(w @ (x @ u)) <= exp(-3*eta) * np.linalg.norm(g)*np.linalg.norm(w)+1e-11
    assert maxerr < 1e-10
    print("Weighted single-edge identities / worst error", len(root), maxerr)


def coverage():
    _, root, losses = single(4)
    t = 3.
    y = sum(losses)

    def semi(x):
        lam, u = np.linalg.eigh(x)
        return (u*np.exp(-t*lam)) @ u.T

    h = semi(y)
    k = np.zeros_like(h)
    for mask in product((0, 1), repeat=4):
        active = sum((1-b)*z for b, z in zip(mask, losses))
        k += (-np.exp(-t))**sum(mask) * semi(active)
    k /= (1-np.exp(-t))**4
    close(k @ root, root)
    close(k, k.T)
    assert k.min() > 0
    loss = np.linalg.norm(h-k, 2)
    assert 0 < loss <= 2*(1-(1-exp(-t))**4)
    print("Four independent edge clocks / covered schedule norm error", loss)


PAULI = 1j*np.array([[[0, 1], [1, 0]],
                     [[0, -1j], [1j, 0]],
                     [[1, 0], [0, -1]]], dtype=complex)


def inner(x, y):
    return np.vdot(x, y).real/2


def star(x):
    return x.swapaxes(-1, -2).conj()


def face(u, z, v, w, du, dz, dv, dw):
    # Direct signed derivatives in the two disjoint slots of U Z V* W*.
    links = (u, z, star(v), star(w))
    tangent = (du, dz, star(dv), star(dw))

    def h(i, j):
        a, b, c, d = [tangent[k] if k in (i, j) else links[k] for k in range(4)]
        return -np.trace(a @ b @ c @ d).real/2

    p = u @ z
    q = w @ v
    a = du @ z
    b = w @ dv
    left, right = dw @ star(w), star(z) @ dz
    tp, tq = left @ p-p @ right, left @ q-q @ right
    s0 = inner(a, tp)-inner(b, tq)
    s = h(0, 3)+h(0, 1)+h(2, 3)+h(2, 1)
    err = max(abs(s - inner(b, tp)+inner(a, tq)), abs(h(0, 2)+inner(a, b)))
    return h(0, 2), s, s0, err


def horizontal():
    rng = np.random.default_rng(2301)
    size = (4,)*4
    sites = list(product(range(4), repeat=4))
    n = len(sites)
    labels = {x: i for i, x in enumerate(sites)}
    nxt = np.array([[labels[step(x, j, size)] for j in range(4)] for x in sites])
    unit = np.concatenate([np.eye(2)[None], PAULI])
    coeff = rng.normal(size=(n, 4, 4))
    coeff /= np.linalg.norm(coeff, axis=-1, keepdims=True)
    mat = np.einsum('nkl,lij->nkij', coeff, unit)
    # Project arbitrary Lie vectors onto the nullspace of the exact vertex
    # divergence.  Use actual parallel transport in the incoming frame.
    c = np.zeros((n, 3, n, 4, 3))
    for i, j in product(range(n), range(4)):
        c[i, :, i, j, :] = np.eye(3)
        r = star(mat[i, j]) @ PAULI @ mat[i, j]
        adjoint = np.einsum("abc,dbc->ad", PAULI.conj(), r).real/2
        c[nxt[i, j], :, i, j, :] -= adjoint
    c = c.reshape(3*n, 12*n)
    raw = rng.normal(size=12*n)
    horizontal_vec = raw - c.T @ np.linalg.solve(c @ c.T, c @ raw)
    assert np.linalg.norm(c @ horizontal_vec) < 2e-11
    fields = np.einsum("nka,aij->nkij", horizontal_vec.reshape(n, 4, 3), PAULI)
    d0 = np.array([0, 0, 1, 1], float)
    times = np.array([x[3] for x in sites])
    d = (d0[times, None]+d0[times[nxt]])/2
    worst = 0.
    for eta in (0.12, 1.1):
        vel = (fields*np.exp(eta*d)[:, :, None, None]) @ mat
        chi = (d0[times] != d0[times[nxt[:, 3]]]).astype(float)
        left, right = vel @ star(mat), star(mat) @ vel
        div = left[:, :3].sum(axis=1)
        time_div = left[:, 3]*chi[:, None, None]
        for i in range(n):
            for j in range(3):
                div[nxt[i, j]] -= right[i, j]
            time_div[nxt[i, 3]] -= chi[i]*right[i, 3]
        correction = 0.
        total = 0.
        alpha = (np.sinh(eta/4)/np.sinh(eta/2))**2
        for i in np.flatnonzero(chi):
            for j in range(3):
                indices = ((i, j), (nxt[i, j], 3), (nxt[i, 3], j), (i, 3))
                val, s, s0, e = face(*(mat[k] for k in indices),
                                     *(vel[k] for k in indices))
                correction += s0
                total += val + alpha*s
                worst = max(e, worst)
        worst = max(worst, abs(correction - inner(div, time_div)))
        p2 = inner(vel[:, :3], vel[:, :3])
        q2 = inner(vel[:, 3], vel[:, 3])
        assert correction >= -4*np.exp(eta/2)*q2
        assert total >= -np.sqrt(p2*(p2+(3+2*np.exp(eta/2))*q2))
    assert worst < 1e-9

    signs = np.array([(-1)**sum(x) for x in sites])
    values = np.zeros((n, 4))
    for i, x in enumerate(sites):
        for j in range(4):
            neg = (j == 0 or (j == 1 and x[1] % 2 == 0))
            mat[i, j] = ((-1)**x[3] if neg else 1)*np.eye(2)
            values[i, j] = signs[i]*(1 if j == 3 else (-1 if neg else 1/3))
    divergence = values.sum(axis=1)
    for j in range(4):
        divergence[nxt[:, j]] -= values[:, j]
    close(divergence, np.zeros(n))
    vel = (values[:, :, None, None]*PAULI[0]) @ mat
    total = 0.
    for i, j in product(range(n), range(3)):
        indices = ((i, j), (nxt[i, j], 3), (nxt[i, 3], j), (i, 3))
        val, s, _, _ = face(*(mat[k] for k in indices), *(vel[k] for k in indices))
        total += val+s/4
    ratio = total/inner(vel, vel)
    close(ratio, -1.25)
    print("Horizontal SU(2) divergence / face identities / algebraic ratio",
          2*3*n//2, worst, ratio)


def run():
    slope_gram()
    weighted()
    coverage()
    horizontal()


if __name__ == "__main__":
    run()
