"""Finite transfer checks and spatial area asymptotics. Run with Python 3 and NumPy."""

from math import factorial, sqrt
import numpy as np


def columns(words, energy, period, t):
    """Flatten the two-ended operators in the transfer eigenbasis."""
    left = np.exp(-t * energy)
    right = np.exp(-(period / 2 - t) * energy)
    z = np.exp(-period * energy).sum()
    blocks = [left[:, None] * a * right[None, :] / sqrt(z) for a in words]
    return np.stack([a.ravel() for a in blocks], axis=1)


def gram(a, b):
    return (a.conj().T @ b).real


def check_transfer():
    rng = np.random.default_rng(812031)
    least, discrepancy = np.inf, 0.0
    for _ in range(80):
        p, h, delta = 10.0, 1.2, 0.55
        t = p / 4 - h / 2
        e = np.r_[0.0, rng.uniform(0.2, 1.8, 6)]
        aa = rng.normal(size=(8, 7, 7)) + 1j * rng.normal(size=(8, 7, 7))
        aa = (aa + aa.conj().transpose(0, 2, 1)) / 2
        f, v = aa[:3], list(aa[3:]) + [aa[4] + aa[5]]
        w, sw = [columns(f, e, p, u) for u in (t, p / 2 - t)]
        x, sx = [columns(v, e, p, u) for u in (delta, p / 2 - delta)]
        b, r = gram(x, x), gram(x - sx, w)
        d = gram(w, w) - gram(w, sw)
        proj = r.T @ np.linalg.pinv(b, hermitian=True) @ r
        least = min(least, np.linalg.eigvalsh(d - proj).min())
        discrepancy = max(discrepancy, np.max(abs(d - gram(w - sw, w - sw) / 2)))
        # The time shift acts diagonally, also on the negative energy differences.
        du = (e[:, None] - e[None, :]).ravel()
        xh = columns(v, e, p, delta + h)
        assert np.allclose(xh, x * np.exp(-h * du[:, None]))
        # A signed, preselected matrix witness is always below the optimum.
        trial = rng.normal(size=(len(v), len(f)))
        bound = r.T @ trial + trial.T @ r - trial.T @ b @ trial
        assert np.linalg.eigvalsh(proj - bound).min() > -1.0e-10
    assert least > -1.0e-10 and discrepancy < 1.0e-11
    print(f"80 complex transfer tests, least slack {least:.8g}, identity error {discrepancy:.2g}")


def angular(r):
    """Spherical average of |exp(i p_1)-1|^4 for |p|=r."""
    out = 6 - 8 * np.sinc(r / np.pi) + 2 * np.sinc(2 * r / np.pi)
    small = r < 0.12
    x = r[small]
    out[small] = sum(
        (-1) ** n * (2 * 4**n - 8) * x ** (2 * n) / factorial(2 * n + 1)
        for n in range(2, 9)
    )
    return out


def quad_grid(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def spatial_ratio(t, mass, continuum, n, d=0.35, s=1.0, k=2):
    """Spherical |p|<=pi test. The common exp(-2tm) is removed before integration."""
    u, wr = quad_grid(n)
    radius = min(np.pi, sqrt(100 * mass / t + (50 / t) ** 2))
    r = radius * u
    if continuum:
        y, wm = quad_grid(n // 2)
        span = min(1.0, 60 / t)
        m, wm = mass + span * y, span * wm
    else:
        m, wm = np.array([mass]), np.ones(1)
    energy = np.hypot(r[:, None], m)
    gap = (r[:, None] ** 2 + (m - mass) * (m + mass)) / (energy + mass)
    measure = wm[None, :] * np.exp(-2 * d * energy) / (2 * energy)
    a = (measure * np.exp(-2 * t * gap)).sum(axis=1)
    v = (measure * np.exp(-t * gap) * (-np.expm1(-s * energy)) ** k).sum(axis=1)
    w = wr * r**2 * angular(r)
    return (w @ (v**2)) / (w @ a)


def check_spatial():
    limit = np.exp(-0.7) * (1 - np.exp(-1)) ** 4 / 2
    target = np.array([limit, 21.0, 2 * limit])
    print("t  massive   t^3*massless   t*uniform[1,2]")
    for t in (64, 256, 1024, 4096):
        rows = []
        for n in (96, 192):
            rows.append(np.array([spatial_ratio(t, 1.0, False, n),
                                  t**3 * spatial_ratio(t, 0.0, False, n),
                                  t * spatial_ratio(t, 1.0, True, n)]))
        assert np.allclose(*rows, rtol=3.0e-8, atol=1.0e-10)
        print(f"{t:4d}", " ".join(f"{x:.9f}" for x in rows[-1]))
    print("limit", " ".join(f"{x:.9f}" for x in target))
    assert np.allclose(rows[-1], target, rtol=0.004)


def check_hidden():
    """The off-diagonal excited pair is invisible to every one-end function."""
    n = 6
    e0 = np.ones(n) / sqrt(n)
    f, g, z = (np.eye(n)[::2] - np.eye(n)[1::2]) / sqrt(2)
    fg = np.outer(f, g) + np.outer(g, f)
    visible = np.outer(e0, z) + np.outer(z, e0)
    pi = np.outer(e0, e0)
    pairs = [(f, 1), (g, 2), (z, 4)]

    def kernel(t):
        a = np.exp(-t)
        return pi + a * (np.eye(n) - pi) + sum(
            (np.exp(-t * b) - a) * np.outer(v, v) for v, b in pairs
        )

    for u in (0.01, 0.1, 1, 10):
        q = kernel(u)
        assert q.min() > 0 and np.allclose(q.sum(axis=1), 1)
    print("P  ratio  one-pin captured fraction")
    for p in (8, 16, 32):
        l, h = p / 2, 1.0
        t = (l - h) / 2
        kl = kernel(l)
        vis = np.exp(-4 * t) * np.outer(z, e0) + np.exp(-4 * (l - t)) * np.outer(e0, z)
        hidden = np.exp(-2 * l + t) * np.outer(f, g) + np.exp(-l - t) * np.outer(g, f)
        if p == 8:
            assert np.allclose(kernel(t) @ (fg + visible) @ kernel(l - t), vis + hidden)
        assert np.max(abs(np.sum(kl * hidden, axis=1))) < 1.e-14
        a = vis + hidden
        ratio = np.sum(a * a.T) / np.sum(a * a)
        predicted = np.sum(np.sum(kl * vis, axis=1) ** 2 / np.sum(kl**2, axis=1))
        captured = predicted / np.sum(a * a)
        print(f"{p:2d} {ratio:.9f} {captured:.9g}")
    assert abs(ratio - 1 / np.cosh(1.0)) < 2.0e-6 and captured < 3.0e-6


if __name__ == "__main__":
    check_transfer()
    check_spatial()
    check_hidden()
