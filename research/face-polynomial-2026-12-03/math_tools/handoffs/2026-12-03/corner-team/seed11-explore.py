"""Local Wilson band checks. No equilibrium sampling or fitting is performed."""

from itertools import product
from math import cosh, sqrt, tanh
from pathlib import Path
import hashlib
import numpy as np


def norm(a, p):
    return np.linalg.norm(np.linalg.svd(a, compute_uv=False), ord=p)


def band():
    """The central width does not divide the circumference."""
    rng = np.random.default_rng(7311)
    n = 9
    step = np.roll(np.eye(n), 1, axis=0)
    val, vec = np.linalg.eigh(0.11 * (2 * np.eye(n) - step - step.T))

    def T(u):
        return (vec * np.exp(-u * val)) @ vec.T

    def shifted(a):
        return step @ a @ step.T

    def hs(a):
        return np.linalg.norm(a)

    worst = np.zeros(5)
    negative = 0.0
    for period, ell, r in ((68, 3, 10), (84, 4, 11), (44, 3, 6), (52, 4, 6)):
        z = np.trace(T(period))
        p = 2 * (period // (4 * ell))
        padded = period / (2 * p)
        extra = padded - ell
        theta = padded / r
        s = period / 4 - r
        assert extra > 0 and theta < 1
        for it in range(40):
            c = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            if it == 0:
                c = np.outer((-1.) ** np.arange(n), np.ones(n))
            a = T(r) @ c @ T(s)
            b = T(r - ell) @ c @ T(s)
            bp = T(r - padded) @ c @ T(s)
            d, m = hs(a)**2 / z, norm(c, 4)**2 / sqrt(z)
            corr = np.vdot(a, shifted(a)).real / (z * d)
            w = T(2 * ell) * np.exp(2j * np.pi * rng.random((n, n)))
            wp = T(extra) @ w @ T(extra)
            row = T(2 * ell) * (b @ b.conj().T).T / z
            assert np.isclose(row.sum(), d)
            negative = max(negative, -np.minimum(row.real, 0).sum() / d)
            delta = np.sum(abs((row - shifted(row)).real)) / (2 * d)
            k = 4
            full, short = a, b
            aa, bb = [], []
            for _ in range(k):
                aa.append(full)
                bb.append(short)
                full, short = shifted(full), shifted(short)
            column = np.stack([x.ravel() for x in aa], axis=1)
            gram = column.conj().T @ column / (z * d)
            summed = np.zeros_like(gram)
            for j in range(k):
                mark = T(ell) * (np.arange(n)[:, None] % k == j)
                out = np.stack([(mark @ x).ravel() for x in bb], axis=1)
                summed += out.conj().T @ out / (z * d)
            eps = 1 / period**2
            upper = (k * m / (d * eps))**theta * (gram + eps * np.eye(k))
            root = np.linalg.cholesky(upper)
            inv = np.linalg.inv(root)
            gram_ratio = np.linalg.eigvalsh(inv @ summed @ inv.conj().T).max()
            ratios = np.array([
                norm(wp, p) / z**(1 / p),
                (norm(bp, 2 * p / (p - 1))**2 / z**(1 - 1 / p))
                / (d**(1 - theta) * m**theta),
                np.sum(abs(row)) / (d**(1 - theta) * m**theta),
                delta / ((2 * m / d)**theta * (1 - corr**2)**((1 - theta) / 2)),
                gram_ratio
            ])
            worst = np.maximum(worst, ratios)
    assert np.max(worst) <= 1 + 1.e-10 and negative > 0.01
    print("160 complex transfers, ratios", *np.round(worst, 8), "negative mass", negative)


def z2():
    """One active link of an open pure-electric Z2 Wilson arm."""
    beta, k = .25, 3
    rho = tanh(beta)
    for length in (1, 3, 8):
        cost = np.zeros(3)
        for u, vp, vm in product((-1, 1), repeat=3):
            prob = (1 + rho * u * vp) * (1 + rho * u * vm) / 8
            rp, rm = np.exp(-2 * beta * u * np.array([vp, vm]))
            mask = (1 + (rp + rm) / (1 + rp * rm)) / (1 + cosh(2 * beta))
            pair = vp * vm * rho**(2 * length - 2)
            cost += prob * np.array([mask, pair, mask * pair])
        assert np.isclose(cost[0], 1 - rho**2)
        assert np.isclose(cost[1] / rho**(2 * length), 1)
        assert abs(cost[2] / cost[1]) < 2.e-13
        alpha = (1 - cost[2] / cost[1]) * cost[0]**(2 * k - 2)
        assert alpha > 1 / k
    print("Z2 central failure, neighbouring successes", alpha)


def packing():
    """Direct finite-dimensional comparison on a cyclic orbit."""
    rng = np.random.default_rng(718)
    worst = 0.
    for k in (2, 3, 5, 8):
        n = 2 * k + 5
        for _ in range(32):
            score = rng.normal(size=n)
            wins = np.ones(n, dtype=bool)
            for h in range(1, k):
                wins &= (score > np.roll(score, h)) & (score > np.roll(score, -h))
            assert np.max(sum(np.roll(wins, j).astype(int) for j in range(k))) == 1
            f = rng.normal(size=n) + 1j * rng.normal(size=n)
            f /= np.linalg.norm(f)
            c = np.vdot(f, np.roll(f, 1)).real
            alpha = np.sum(wins * abs(f)**2)
            grid = np.linspace(.001, .999, 251)
            upper = (1 + grid**2 - 2 * grid * c) / (1 - grid**2)
            upper *= (1 + grid**k) / (1 - grid**k)
            worst = max(worst, alpha / upper.min())
    assert worst <= 1 + 1.e-12
    print("128 packing comparisons, largest ratio", worst)


def wilson():
    folder = Path(__file__).resolve().parents[4] / "scalar" / "mixed_paired_cover_probe_data"
    if not (folder / "chain0_draw16.f32").is_file():
        print("optional Wilson archive absent")
        return
    beta, scale = 2.299188, 1.4
    angle = 2 * np.arcsin(scale / (2 * beta))
    axis, star = (0, 3, 2, 1), np.array([1., -1., -1., -1.])

    def dot(x, y):
        return np.sum(x * y, axis=-1)

    def mul(a, b):
        x, y = a[..., 1:], b[..., 1:]
        real = a[..., 0] * b[..., 0] - dot(x, y)
        vec = a[..., :1] * y + b[..., :1] * x + np.cross(x, y)
        return np.concatenate([real[..., None], vec], axis=-1)

    def ahead(q, i):
        return np.roll(q, -1, axis=axis[i])

    def unit(a):
        length = np.linalg.norm(a, axis=-1, keepdims=True)
        assert length.min() > 1.e-10
        return a / length

    def trial(u):
        link = u[..., 3, :]
        paths = []
        for i in (0, 1, 2):
            edge = u[..., i, :]
            paths += [mul(mul(edge, ahead(link, i)), ahead(edge, 3) * star),
                      np.roll(mul(mul(edge * star, link), ahead(edge, 3)), 1, axis=axis[i])]
        mag = sum(paths[2:])
        h = unit(mag)
        axis_a = paths[2] - paths[3]
        a = unit(axis_a - dot(axis_a, h)[..., None] * h)
        axis_b = paths[4] - paths[5]
        b = unit(axis_b - dot(axis_b, h)[..., None] * h - dot(axis_b, a)[..., None] * a)
        ua, ub = dot(link, a)[..., None], dot(link, b)[..., None]
        samples = []
        for sign in (1, -1):
            du = ((np.cos(angle) - 1) * (ua * a + ub * b)
                  + sign * np.sin(angle) * (ua * b - ub * a))
            assert np.max(abs(dot(du, mag))) < 2.e-11
            assert beta * np.max(np.linalg.norm(du, axis=-1)) < scale + 1.e-12
            rp, rm = (np.exp(beta * dot(du, v)) for v in paths[:2])
            ratio = (rp + rm) / (1 + rp * rm)
            assert ratio.min() >= 1 / cosh(scale) - 1.e-12
            assert ratio.max() <= cosh(scale) + 1.e-12
            samples.append((1 + ratio) / (1 + cosh(scale)))
        p = np.mean(samples, axis=0)
        past = np.roll(p, 2, axis=axis[1])
        future = np.roll(p, -2, axis=axis[1])
        pack = (1 - p) * past * future
        assert np.max(pack + np.roll(pack, 2, axis=axis[1])) <= 1 + 1.e-12
        # A transverse difference of two xz faces at time +/-1. The mask only
        # rotates the central z links, never a link in either source.
        bare = dot(link, paths[2])
        f = ahead(bare, 2) - bare
        left, right = np.roll(f, 1, axis=0), np.roll(f, -1, axis=0)
        pair = left * right
        return np.array([p.mean(), pack.mean(), pair.mean(),
                         (left * np.roll(right, -2, axis=axis[1])).mean(),
                         (pair * pack).mean(), (pair * p).mean()])

    digest, rng = hashlib.sha256(), np.random.default_rng(911)
    means, worst = [], 0.
    for i in range(8):
        rows = []
        for j in (16, 48):
            raw = (folder / f"chain{i}_draw{j}.f32").read_bytes()
            digest.update(raw)
            u = np.frombuffer(raw, dtype="<f4").reshape(6, 12, 12, 12, 4, 4).astype(float)
            u = unit(u)
            g = unit(rng.normal(size=u.shape[:-2] + (4,)))
            v = np.stack([mul(mul(g, u[..., k, :]), ahead(g, k) * star)
                          for k in range(4)], axis=-2)
            base = trial(u)
            worst = max(worst, np.max(abs(trial(v) - base)))
            rows.append(base)
        means.append(np.mean(rows, axis=0))
    assert digest.hexdigest() == "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert worst < 1.e-11
    print("archive p, packing, D, C, marked D, single-bit D")
    print("mean", *np.round(np.mean(means, axis=0), 10))
    print("chain SE", *np.round(np.std(means, axis=0, ddof=1) / sqrt(8), 10))
    print("gauge discrepancy", worst)


if __name__ == "__main__":
    band()
    z2()
    packing()
    wilson()
