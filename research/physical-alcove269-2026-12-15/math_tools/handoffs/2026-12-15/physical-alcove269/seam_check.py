"""Finite checks for JMS. Only Python and NumPy. No Wilson sampling."""
from itertools import product

import numpy as np


def heat(h, t):
    w, u = np.linalg.eigh(h)
    return (u * np.exp(-t * w)) @ u.T


def graph(rng, n):
    a = rng.uniform(.03, .25, (n, n))
    a = (a + a.T) / 2
    return np.diag(a.sum(axis=0)) - a


def check_gaps(rng):
    # Each of X,Y contains a full binary word. A single shared zero of the
    # extra density makes the entrywise lower bound optimal in this example.
    err = 0.
    cases = 32
    for i in range(cases):
        n = 3 + i % 6
        h = graph(rng, n)

        def segment(t, width):
            table = np.array(list(product([0, 1], repeat=width)))
            q = np.prod(np.where(table, .35, .65), axis=1)
            b = heat(h, t)
            d = b * rng.uniform(.03, .99, b.shape)
            r = rng.uniform(size=(len(q), n, n))
            r[0] = 0
            r /= r.sum(axis=0)
            k = q[:, None, None] * d + (b - d) * r
            return q, k, d

        x, a, d = segment(.4, 3)
        y, b, e = segment(.7, 4)
        g = .1 + rng.uniform()
        mid = heat(h, g)
        half = heat(h, g / 2)
        assert half.min() > 0
        approx = half[:, :-1] @ half[:, :-1].T
        p = np.einsum('aij,jk,bkl->abil', a, mid, b)
        p0 = np.einsum('aij,jk,bkl->abil', a, approx, b)
        q = np.outer(x, y)
        lower = (p / q[:, :, None, None]).min(axis=(0, 1))
        err = max(err, abs(lower - d @ mid @ e).max())
        # Adversarial non-product test for each fixed positive pair.
        for _ in range(8):
            u, v = rng.uniform(size=(2, n))
            u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
            weights = np.einsum('i,abij,j->ab', u, p, v)
            weights0 = np.einsum('i,abij,j->ab', u, p0, v)
            assert abs(weights - weights0).sum() <= np.linalg.norm(mid - approx) + 1e-12
            assert (weights0 - q * (u @ d @ approx @ e @ v)).min() > -1e-12
    return cases, err


def check_forms(rng):
    # Duplicate the base chain; R takes the positive average of the copies.
    # The restrictions are not required to commute with the heat operator.
    err, tail, cases = 0., 0., 32
    for i in range(cases):
        n, m = 6 + i % 4, 2 + i % 3
        h = graph(rng, n)
        h_all = np.kron(np.eye(m), h)
        f = np.arange(1, n - 1)
        smaller = f[(i % 2) * 2:]
        lift = np.kron(np.ones((m, 1)) / np.sqrt(m), np.eye(n))
        u, v = lift[:, f], lift[:, smaller]
        hf, hv = u.T @ h_all @ u, v.T @ h_all @ v
        kf, kv = np.trace(heat(hf, 4)), np.trace(heat(hv, 4))
        j = np.linalg.inv(np.eye(len(f)) + hf)
        jv = np.linalg.inv(np.eye(len(smaller)) + hv)
        diff = u @ j @ u.T - v @ jv @ v.T
        assert np.linalg.eigvalsh(diff).min() >= -1e-12
        assert (kf - kv > 1e-9) == (np.linalg.norm(diff) > 1e-9) == bool(i % 2)
        n_f = np.diag((~np.isin(f, smaller)).astype(float))
        w = heat(hf, 1) @ n_f @ heat(hf, 1)
        cov = np.trace(n_f @ heat(hf, 2) @ n_f @ heat(hf, 2))
        err = max(err, abs(cov - np.linalg.norm(w)**2))
        assert (cov > 1e-9) == bool(i % 2)
        assert cov <= kf - kv + 1e-12
        # Recovery and ordering are asymptotic, so keep this error separate.
        for basis, k in [(u, kf), (v, kv)]:
            prev = np.inf
            for count in (1, 2, 8, 32, 128, 512, 2048, 8192):
                compressed = basis.T @ heat(h_all, 4 / count) @ basis
                value = np.sum(np.linalg.eigvalsh(compressed)**count)
                assert k - 1e-9 <= value <= prev + 1e-9
                prev = value
            tail = max(tail, abs(prev - k))
    assert tail < .001
    return cases, err, tail


def check_auxiliary_window(rng):
    # For each C the mixture over L has common reference marginals.
    # The approximants need not have the correct marginals; clipping tests
    # the uniform nuclear norm bound after correcting large rows/columns.
    err, cases = 0., 48
    for i in range(cases):
        nx, ny, nl = 10 + i % 3, 12 + i % 4, 17
        x, y, w = (rng.uniform(.3, 1, n) for n in (nx, ny, nl))
        x, y, w = x/x.sum(), y/y.sum(), w/w.sum()
        base = np.outer(x, y)
        scale = np.sqrt(base)
        mixture = np.zeros_like(base)
        original = np.zeros_like(base)
        r = 3
        for wl in w:
            a, b = rng.uniform(-1, 1, (nx, r - 1)), rng.uniform(-1, 1, (ny, r - 1))
            a -= x @ a
            b -= y @ b
            joint = base * (1 + .1 * a @ b.T)
            err = max(err, abs(joint.sum(axis=0)-y).max(), abs(joint.sum(axis=1)-x).max())
            assert joint.min() > 0
            original += wl * joint
            k = joint.copy()
            k[rng.integers(nx)] *= 3
            k[:, rng.integers(ny)] *= 3
            dx, dy = k.sum(axis=1), k.sum(axis=0)
            cropped = k * np.outer(dx <= 2*x, dy <= 2*y)
            assert (k - cropped).sum() <= 2*(abs(dx-x).sum()+abs(dy-y).sum()) + 1e-12
            s = np.linalg.svd(cropped / scale, compute_uv=False)
            assert s[0] <= 2 + 1e-12 and s[r] < 1e-12
            mixture += wl * cropped / scale
        u, s, vh = np.linalg.svd(mixture, full_matrices=False)
        assert s.sum() <= 2*r + 1e-12
        for n in (1, 2, 4, 8):
            approx = (u[:, :n] * s[:n]) @ vh[:n]
            assert (abs(mixture - approx)*scale).sum() <= 2*r/np.sqrt(n) + 1e-12
        # A product detects the marginal-preserving perturbation. Centering
        # in the common marginals does not change its pairing.
        delta = original - base
        row = np.argmax(abs(delta).sum(axis=1))
        left = np.eye(nx)[row]
        right = np.sign(delta[row])
        old = left @ delta @ right
        new = (left - x @ left) @ delta @ (right - y @ right)
        assert old > 1e-10
        err = max(err, abs(old-new))
    return cases, err


def flag_pairs(mask, n):
    ids = [i for i in range(n) if mask >> i & 1]
    if len(ids) < 2:
        return
    for a, b in zip(ids, ids[1:] + [ids[0] + n]):
        chi = sum(1 << (i % n) for i in range(a, b))
        yield chi, b - a


def projected_row(n, edge_set, active):
    # Walsh expansion in the link signs. Each unobserved link kills every
    # monomial containing its bit. Sum over all 2**n flag configurations.
    vertex_set = sorted({i % n for e in edge_set for i in [e, e+1]})
    select = sum(1 << i for i in edge_set)
    sign = np.array(list(product([1, -1], repeat=len(edge_set))), dtype=float)
    out = np.zeros((1 << len(vertex_set), len(sign)))
    for mask in range(1 << n):
        row = sum(((mask >> j) & 1) << i for i, j in enumerate(vertex_set))
        p = np.ones(len(sign))
        if active:
            for chi, count in flag_pairs(mask, n):
                weight = min(1., max(0., count / 4 - 1))
                if weight > 0 and chi & ~select == 0:
                    idx = [i for i, j in enumerate(edge_set) if chi >> j & 1]
                    p *= 1 + .5 * weight * np.prod(sign[:, idx], axis=1)
        out[row] += p
    return out / (2**n * len(sign)), vertex_set, sign


def check_row_example():
    # The physical length in this toy check is n/4. Reflection positivity
    # must FAIL. The example only tests the one-row hypotheses in the text.
    n = 12
    for edges in ([0, 1, 2], [0, 1, 2, 3], [0, 1, 2, 4, 5, 6]):
        p, _, _ = projected_row(n, edges, True)
        q, _, _ = projected_row(n, edges, False)
        assert abs(p-q).max() < 1e-12
    p, vertices, signs = projected_row(n, list(range(6)), True)
    q, _, _ = projected_row(n, list(range(6)), False)
    assert abs(p.sum()-1) < 1e-12 and p.min() > 0
    tv = abs(p-q).sum()/2
    assert tv > 0
    flags = np.array([[(a >> i) & 1 for i in range(len(vertices))]
                      for a in range(p.shape[0])])
    gram = np.zeros((2, 2))
    for i, a in enumerate([2, 3]):
        for j, b in enumerate([2, 3]):
            event = (flags[:, 3-a] * flags[:, 3+b] *
                     np.prod(1-flags[:, 4-a:3+b], axis=1))
            chi = np.prod(signs[:, 3-a:3+b], axis=1)
            gram[i, j] = event @ p @ chi
            assert abs(event @ q @ chi) < 1e-12
            expected = 2.**(-(a+b+1)) * .5 * max(0., (a+b)/4 - 1)
            assert abs(gram[i, j]-expected) < 1e-12
    assert np.linalg.det(gram) < -1e-9
    return tv, np.linalg.det(gram)


def check_shared_edges():
    # JMS17-18. Maximize over the left sign, with the right sign then
    # optimal. No sign pattern can improve the cut bound.
    h = np.ones((1, 1))
    best = 0.
    for d in [2, 4, 8, 16]:
        h = np.block([[h, h], [h, -h]])
        assert np.array_equal(h @ h.T, d * np.eye(d))
        assert h.mean() == 1/d
        words = np.arange(1 << d)[:, None]
        u = 2*((words >> np.arange(d)) & 1) - 1
        best = abs(u @ h).sum(axis=1).max()/d**2
        assert best <= 1/np.sqrt(d) + 1e-12
        assert (h*h).mean() == 1
        # Two edges fixed at the center leave a product on the two arms.
        left, right = 1, d-1
        conditioned = np.outer(h[:, left], h[right]) * h[left, right]
        assert np.linalg.matrix_rank(conditioned) == 1
    return best


if __name__ == '__main__':
    rng = np.random.default_rng(269)
    ng, eg = check_gaps(rng)
    nf, ef, tail = check_forms(rng)
    nw, ew = check_auxiliary_window(rng)
    tv, determinant = check_row_example()
    best = check_shared_edges()
    err = max(eg, ef, ew)
    assert err < 1e-11
    print(f'gap={ng} forms={nf} window={nw} max_identity_error={err:.3g}')
    print(f'max_trace_error_at_8192={tail:.3g}')
    print(f'row_TV={tv:.12g} reflection_determinant={determinant:.12g}')
    print(f'Hadamard_d16_max_pairing={best}')
