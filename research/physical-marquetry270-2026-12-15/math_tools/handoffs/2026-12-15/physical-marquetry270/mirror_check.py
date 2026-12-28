"""Finite MJR checks. Two real reflection forms, no Wilson sampling."""
import os
from itertools import permutations

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np


def hadamard(d):
    h = np.ones((1, 1))
    while len(h) < d:
        h = np.block([[h, h], [h, -h]])
    assert np.array_equal(h @ h.T, d * np.eye(d))
    return h


def root(a):
    w, u = np.linalg.eigh(a)
    assert w.min() >= -2e-12
    return (u * np.sqrt(w.clip(min=0))) @ u.T


def positive(rng, n):
    x = rng.uniform(.1, 1., (n, n))
    return x @ x.T + np.eye(n)


def check_circles(rng):
    # Each row has a left and a right symbol. A PSD coupling j joins
    # them. The two identical time chains have transfer k on each side.
    err, trials = 0., 32
    for trial in range(trials):
        n = 3 + trial % 4
        j, k = positive(rng, n), positive(rng, n)
        w = np.sqrt(j.ravel())
        t = np.outer(w, w) * np.kron(k, k)
        t /= np.linalg.eigvalsh(t)[-1]
        assert np.linalg.eigvalsh(t).min() > 0
        for s in (2, 4):
            half = np.linalg.matrix_power(t, s // 2)
            step = half @ half
            ks, k2 = np.trace(step), np.trace(step @ step)
            one = np.diag(step) / ks
            pair = step**2 / k2
            gram = pair.reshape((n,)*4).transpose(0, 2, 1, 3).reshape(n*n, n*n)
            assert np.linalg.eigvalsh(gram).min() > -1e-12
            err = max(err, abs(pair.sum()-1))

            def moment(z):
                return z.ravel() @ pair @ z.ravel()

            def check(u, v):
                g, c, e = u @ v.T, u @ u.T, v @ v.T
                r = moment(g)
                diff = r * k2 - np.linalg.norm((half * g.ravel()) @ half)**2
                assert r >= -1e-12
                assert r*r <= moment(c)*moment(e) + 2e-12
                cost = (one @ abs(c.ravel())) * (one @ abs(e.ravel()))
                assert r*k2 <= ks**2 * cost + 2e-12
                return abs(diff)

            u, v = rng.uniform(-1, 1, (2, n, 1 + trial % 9))
            err = max(err, check(u, v))
            d = 2 if trial % 2 else 4
            h = hadamard(d)
            a, b = rng.integers(d, size=(2, n))
            f, g = rng.uniform(-1, 1, (2, n))
            left, right = np.eye(d)[a]*f[:, None], np.eye(d)[b]*g[:, None]
            err = max(err, check((left @ h)/d**.25, right*d**.25))
            sig = moment(left @ h @ right.T)
            x, y = abs(left @ left.T), abs(right @ right.T)
            assert sig <= d*np.sqrt(moment(x)*moment(y)) + 1e-12
            assert sig*k2 <= d*ks**2*(one @ x.ravel())*(one @ y.ravel()) + 1e-12

            # Keep the complete d^2 by d^2 Gram blocks and check that
            # their best PSD completion attains the nuclear norm bound.
            l2, r2, o = np.kron(left, left), np.kron(right, right), np.kron(h, h)/d
            p, q, cross = l2.T @ gram @ l2, r2.T @ gram @ r2, l2.T @ gram @ r2
            rp, rq = root(p), root(q)
            u, sv, vh = np.linalg.svd(rq @ o.T @ rp)
            best = rp @ vh.T @ u.T @ rq
            assert sig <= d*sv.sum() + 1e-12
            assert sv.sum()**2 <= np.trace(p)*np.trace(q) + 1e-12
            assert np.linalg.eigvalsh(np.block([[p, best], [best.T, q]])).min() >= -1e-12
            err = max(err, abs(sig - d*(o*cross).sum()), abs((o*best).sum()-sv.sum()))
    return trials*2, err


def check_budget():
    err, e = 0., .5
    for d in (2, 4, 8, 16, 32, 64):
        h = hadamard(d)
        signs = np.outer([1., -1.], [1., -1.])
        word = np.kron(h, signs)
        hit = np.kron(np.eye(d), np.ones((2, 2)))
        # A signal hidden on unbiased independent indices violates MJR8
        # when half the time labels use the perturbed row distribution.
        bad = (1+e*word)/(4*d*d)
        unbiased = np.full_like(bad, 1/(4*d*d))
        mixture = (bad, unbiased)
        signal = np.mean([np.sum(m*word)**2 for m in mixture])
        budget = d*np.mean([np.sum(m*hit)**2 for m in mixture])
        err = max(err, abs(signal-e**2/2), abs(budget-1/d))
        assert np.linalg.eigvalsh(bad).min() < 0
        if d > 8:
            assert signal > budget
        # MJR11 adds precisely the two even and odd diagonal blocks.
        p = 1+e*word+e*np.sqrt(d)*np.kron(np.eye(d), 1+signs)
        p /= 4*(d*d+e*d**1.5)
        assert p.min() >= 0 and np.linalg.eigvalsh(p).min() >= -1e-12
        mean, collision = np.sum(p*word), np.sum(p*hit)
        err = max(err, abs(p.sum()-1), abs(mean-e/(1+e/np.sqrt(d))),
                  abs(collision-(1+e*np.sqrt(d))/(d+e*np.sqrt(d))))
        ratio = mean**2/(d*collision**2)
        assert ratio <= 1+1e-12
    return err, signal, budget, ratio


def check_spectral(rng):
    # Low-energy pairing in MJR9 with a genuine high-energy remainder.
    for s in (2, 4):
        for _ in range(24):
            q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
            vals = np.array([0., .01, .03, .05, 1., 2.])
            half = (q*np.exp(-s*vals/2)) @ q.T
            x = rng.uniform(-1, 1, (6, 6))
            g = (x+x.T)/2
            g /= np.linalg.norm(g, 2)
            _, u = np.linalg.eigh(q[:, :4].T @ g @ q[:, :4])
            v, w = (q[:, :4] @ u[:, [0, -1]]).T + 1e-5*q[:, 4:].T
            v, w = v/np.linalg.norm(v), w/np.linalg.norm(w)
            delta = abs(v @ g @ v - w @ g @ w)
            h = (q*vals) @ q.T
            assert abs(w @ g @ w) > 1e-9
            strength = 2*(np.sqrt(v @ h @ v)+np.sqrt(w @ h @ w))
            large = (2*strength/delta)**2
            for cutoff in (.02, .4, large):
                loss = strength/np.sqrt(cutoff)
                lower = .5*np.exp(-2*s*cutoff)*max(delta-loss, 0.)**2
                assert np.linalg.norm(half @ g @ half)**2 + 1e-12 >= lower
                if cutoff == large:
                    assert abs(loss-delta/2) < 1e-12
                    assert lower > 0


def check_support(rng):
    # Same one-side marginals for all labels. Each conditional label is
    # an actual probability table. The off-diagonal ones need not be PSD.
    err, runs, m = 0., 12, 3
    perms = np.eye(m)[list(permutations(range(m)))]
    for _ in range(runs):
        mix = rng.dirichlet(.4*np.ones(len(perms)), size=3)
        x = np.einsum("ik,kab->iab", mix, perms)/np.sqrt(m)
        a = np.einsum("iac,jbc->ijab", x, x)
        err = max(err, abs(a.sum(axis=(2, 3))-1).max(),
                  abs(a.sum(axis=2)-1/m).max(), abs(a.sum(axis=3)-1/m).max())
        assert np.linalg.norm(a[0, 1]-a[0, 1].T) > 1e-8
        weights = positive(rng, 3)
        weights /= weights.sum()
        power = x.copy()
        for n in range(1, 5):
            if n > 1:
                power = np.stack([np.kron(y, z) for y, z in zip(power, x)])
            moment = np.einsum("ij,iac,jbc->ab", weights, power, power, optimize=True)
            assert np.linalg.eigvalsh(moment).min() >= -1e-12
        for i in range(3):
            for j in range(3):
                block = np.block([[a[i, i], a[i, j]], [a[j, i], a[j, j]]])
                assert np.linalg.eigvalsh(block).min() >= -1e-12
        for _ in range(24):
            xx, yy = rng.normal(size=(2, m, 4))
            p, q, r = xx @ xx.T, yy @ yy.T, xx @ yy.T
            dp, dq, dr = ((a*z).sum(axis=(2, 3)) for z in (p, q, r))
            top_p, top_q = np.diag(dp).max(), np.diag(dq).max()
            err = max(err, abs(abs(dp).max()-top_p), abs(abs(dq).max()-top_q))
            assert abs(dr).max()**2 <= top_p*top_q+1e-12
    swap = np.array([[0., 1.], [1., 0.]])
    power = np.ones((1, 1))
    for n in range(1, 7):
        power = np.kron(power, swap)
        assert np.linalg.eigvalsh((np.eye(2**n)+power)/2**(n+1)).min() >= -1e-12
    assert np.linalg.eigvalsh(swap/2)[0] == -.5
    return runs, err


if __name__ == "__main__":
    rng = np.random.default_rng(270)
    trials, err1 = check_circles(rng)
    err2, signal, budget, ratio = check_budget()
    runs, err3 = check_support(rng)
    check_spectral(rng)
    err = max(err1, err2, err3)
    assert err < 1e-11
    print(f"circles={trials} support_laws={runs} directions={runs*24} max_error={err:.3g}")
    print(f"d64 hidden_signal={signal:.8g} hidden_budget={budget:.8g} PSD_ratio={ratio:.8g}")
