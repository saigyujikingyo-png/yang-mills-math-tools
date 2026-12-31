"""Finite checks for the post-observation budget and random color scan."""
from itertools import product
from math import log, exp
import numpy as np


def check_budget(rng):
    count = 0
    for n in range(2, 9):
        rows = 2**n
        for repeat in range(20):
            p = np.exp(rng.uniform(-9, 6, (rows, 5 + repeat)))
            p /= p.sum()
            pa, pb = p.sum(1), p.sum(0)
            before = np.broadcast_to(pb, p.shape)
            c, g, kl, m = np.zeros((4, n, rows))
            for j in range(n):
                stride = rows // 2**(j+1)
                level = p.reshape(-1, stride, p.shape[1]).sum(1)
                after = np.repeat(level / level.sum(1)[:, None], stride, axis=0)
                kl[j] = np.sum(after * np.log(after/before), axis=1)
                m[j] = np.sum(np.maximum(0, np.log(before/pb)) * (after-before), axis=1)
                # Randomly mix advance and realized costs on each prefix tree.
                weights = np.repeat(rng.choice([0, .2, .6, 1, 2], len(level)), stride)
                g[j] = weights * np.log(np.sum(after**2 / before, axis=1))
                rem = (pa * np.maximum(0, kl[j]-g[j])).reshape(-1, 2*stride).sum(1)
                c[j] = np.repeat(rem / pa.reshape(-1, 2*stride).sum(1), 2*stride)
                assert np.max(abs((m[j]*pa).reshape(-1, 2*stride).sum(1))) < 1e-10
                before = after
            vals = c + g
            total = vals.sum(0)
            for cap in [.12, 1., 2., 5.]:
                score = np.sum(before * np.clip(np.log(before/pb), 0, cap), axis=1)
                assert pa @ score <= 1+pa @ np.minimum(cap, total)/(1-exp(-1))
                for h in np.arange(13) * cap / 11:
                    attempted = vals.cumsum(0)-g <= h
                    accepted = vals.cumsum(0) <= h
                    end = 1 + cap * (total>h) + (attempted * (m + np.maximum(0, kl-g))
                                               + accepted * g).sum(0)
                    assert np.all(score <= end+1e-10)
                    assert pa @ end <= 1+cap*(pa @ (total>h))+pa @ np.minimum(h, total)+1e-10
                    count += rows
    print("post-observation leaves checked", count)


def conditional(pi, labels):
    agree = labels[:, None] == labels
    return agree * pi / (agree @ pi)[:, None]


def check_scan(rng):
    n = 8
    d = n-1
    x = np.array(list(product((0,1), repeat=n)))
    z = 2*x-1
    entry, endpoint = np.eye(2)[x[:, 0]], np.eye(2)[x[:, -1]]
    for _ in range(12):
        pi = np.exp((z[:, :-1]*z[:, 1:]) @ rng.uniform(.5, 1.5, d)
                    + z @ rng.uniform(-.3, .3, n))
        pi /= pi.sum()
        p = sum(conditional(pi, y @ 2**np.arange(n//2))
                for y in (x[:,::2], x[:,1::2])) / 2
        qe = conditional(pi, x[:,1:] @ 2**np.arange(d))
        pa, pb = pi @ entry, pi @ endpoint
        f, h = entry / pa - 1, (endpoint/pb-1).T*pi
        target = h @ f
        psi = qe @ f
        for j in range(1,d+1):
            assert np.max(abs(h @ psi-target)) < 1e-11
            psi = p @ psi
        assert np.max(abs(h @ psi-target)) > 1e-8
        root = np.sqrt(pi)
        vals, basis = np.linalg.eigh(p * root[:,None]/root)
        assert np.min(vals) > -1e-10
        v = basis.T @ (root[:, None] * (qe @ f))
        for ls in [(1,2,3), (6,), (2,2,2)]:
            multi = np.ones_like(vals)
            for ell in ls:
                multi /= 1+2*ell*(ell+1)/3*(1-vals**2)
            diff = v.T @ (multi[:,None] * v) - target.T @ (pb[:,None] * target)
            assert np.min(np.linalg.eigvalsh(diff)) >= -1e-10
    print("random color update and terminal heat bath", 12, "nearest-neighbor laws")


def check_selection():
    n, eps = 64, .001
    U = np.zeros((n,n))
    U[0,0] = 1
    U[1:,1:] = 1/(n-1)
    U = (1-eps)*U + eps/n
    py = U[0]
    cost = py @ (np.log(py/U) @ py)
    logk = np.log(n*np.sum(U**2, axis=1))
    fake = 2*cost + logk.mean() + 2*log(2)
    real = 2*cost + py @ logk + 2*log(2)
    lower = (1-eps)**2*(1-1/n)*log((1-eps)*n+eps)
    assert fake < 1.5 < 4 < lower < real
    print("W8 product reading / lower / joint reading", fake, lower, real)


def check_sharp():
    for s in (8,64,512,4096,32768):
        # Saturated tail is handled analytically.
        p = 1/s
        b = s**2*np.log1p(p)
        j = np.arange(1, 2*s+1)
        mass = np.exp((j-1)*np.log1p(-p))*p
        T = j*s**2*np.log1p(p*p)-np.log(mass)
        assert T[-1] >= b
        ratio = 1-mass @ np.maximum(0,1-T/b)
        success = 1-(1-p)**(s*s)-p/(2-p)*(1-(1-p)**(2*s*s))
        print("sharpness s, normalized cost, lower ratio", s, ratio, success/ratio)
    assert abs(ratio-(1-exp(-1))) < .001


if __name__ == "__main__":
    rng = np.random.default_rng(299)
    check_budget(rng)
    check_scan(rng)
    check_selection()
    check_sharp()
