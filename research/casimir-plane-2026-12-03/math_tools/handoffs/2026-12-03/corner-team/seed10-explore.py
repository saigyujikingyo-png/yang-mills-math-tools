"""Finite rotations, disclosure, resolvent energy, continuous thresholds and SU(2)."""

import hashlib
from math import erf, exp, sqrt
from pathlib import Path

import numpy as np
from scipy.special import iv, j0


def quad(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (a + b + (b - a) * x) / 2, w * (b - a) / 2


def rotation():
    # Two-dimensional circular orbit in a four-dimensional massless scalar kernel.
    err = 0.0
    for q in (7, 10, 17, 32, 64):
        angle = 2 * np.pi / q
        angles = angle * np.arange(q)
        r = np.exp(1j * angles) * (0.42 + 0.26j)
        t = 4.7
        x = t * np.tan(angle)
        dist = np.hypot(t, x)

        def pairing(time, space):
            # Reflection sends the left offset r to -conj(r).
            lengths = abs(time + 1j * space + r.conj()[:, None] + r[None, :]) ** 2
            return 2 / (lengths * (1 + lengths))

        base = pairing(dist, 0)
        off = pairing(t, x)
        for n in range(-2, 3):
            c = np.exp(-1j * n * angles) / q
            a, b = np.vdot(c, base @ c), np.vdot(c, off @ c)
            assert a.real > -1.e-14 and abs(a.imag) < 1.e-14
            err = max(err, abs(b - a * np.exp(-2j * n * angle)) / base.mean())
    assert err < 3.e-14
    print(f"rotation error {err:.3g}")


def disclosure():
    # A correlated finite endpoint model. Conjugate to Euclidean coordinates by sqrt(mu).
    size, lam = 6, 11.0
    states = np.arange(2**size)
    bits = 2 * ((states[:, None] >> np.arange(size)) & 1) - 1
    prob = np.exp(0.45 * (bits * np.roll(bits, 1, axis=1)).sum(axis=1))
    prob /= prob.sum()
    root = np.sqrt(prob)
    eye = np.eye(len(prob))
    signal = bits[:, 0] + 0.35j * bits[:, 1] + 0.6 * bits[:, 1] * bits[:, 3]
    signal = signal - prob @ signal
    m = root * signal
    m /= np.linalg.norm(m)

    def projection(group):
        mask = sum(1 << i for i in group)
        label = states & mask
        den = np.bincount(label, weights=prob)[label]
        return (label[:, None] == label) * np.outer(root, root) / den[:, None]

    def form(mat):
        return np.vdot(m, mat @ m).real

    all_links = set(range(size))
    local = [(eye - projection(all_links - {i})) / size for i in range(size)]
    records = np.zeros((2, size, size + 1))
    errors = []
    nodes, weights = quad(20, 0.0, 1.0)
    for a in range(size):
        group = set()
        for k in range(size + 1):
            gen = sum((local[i] for i in all_links - group), np.zeros_like(eye))
            inv = eye + lam * gen
            response = np.linalg.inv(inv)
            records[:, a, k] = form(projection(group)), form(response)
            if k == size:
                break
            nxt = (a + k) % size
            increment = lam * local[nxt]
            if a == 0:
                exact = form(np.linalg.inv(inv - increment) - response)
                integral = 0
                for s, weight in zip(nodes, weights):
                    y = np.linalg.solve(inv - s * increment, m)
                    integral += weight * np.vdot(y, increment @ y).real
                errors.append(abs(exact - integral))
            group.add(nxt)
    # Check every band on the circle, including the seam contribution.
    increments = np.zeros((2, size))
    cuts = np.zeros_like(increments)
    for a in range(size):
        for k in range(size):
            j = (a + k) % size
            increments[:, j] += (records[:, a, k + 1] - records[:, a, k]) / size
            cuts[:, j] += records[:, a, k] / size
    assert np.min(increments) > -1.e-13
    total = increments.sum(axis=1)
    assert abs(total[0] - 1.0) < 1.e-13
    for k in range(1, size):
        shift = np.roll(bits, k, axis=1)
        idx = ((shift + 1) // 2) @ (1 << np.arange(size))
        overlap = abs(np.vdot(m, m[idx]))
        for b in range(size):
            value = sum(increments[:, (b + i) % size] for i in range(k))
            jump = cuts[:, (b + k) % size] - cuts[:, b]
            assert np.allclose(value, jump + k * total / size)
            assert np.max(abs(jump)) <= sqrt(1 - overlap**2) + 1.e-13
    assert max(errors) < 1.e-12
    print("mass of increments", *np.round(total, 9), "resolvent quadrature", f"{max(errors):.3g}")


def gaussian(t, d, n):
    # Relativistic continuum, uniform mass in [1,2], transverse step one.
    # u=t(m-1), r=|p_perp|sqrt(t), s=p_1 sqrt(t). Remove the common exp(-t).
    u, wu = quad(n // 3, 0, min(40.0, t))
    r, wr = quad(n // 3, 0, 17.0)
    s, ws = quad(n, -17.0, 17.0)
    delta = sqrt(2 * d + d**2 / t)
    mass = 1 + u[:, None, None] / t
    r2 = r[None, :, None] ** 2 + s[None, None, :] ** 2
    energy = np.sqrt(mass**2 + r2 / t)
    cost = (r2 + u[:, None, None] * (mass + 1)) / (energy + 1)
    g = np.exp(-cost / 2) / np.sqrt(2 * energy)
    tr = wu[:, None] * (wr * r * 2 * (1 - j0(r / sqrt(t))))[None, :]
    weight = tr[:, :, None] * g**2 * ws
    ratio = (weight * np.cos(delta * s)).sum() / weight.sum()
    # Fourier kernel for integration over |x_1|<=delta*sqrt(t)/2.
    kernel = delta / (2 * np.pi) * np.sinc(delta * (s[:, None] - s) / (2 * np.pi))
    f = (g * ws).reshape(-1, n)
    area = np.sum(tr.ravel() * np.sum((f @ kernel) * f, axis=1)) / weight.sum()
    assert area**2 + ratio**2 < 1 + 1.e-12
    return ratio, area


def models():
    d = 0.7
    print("T    massive ratio    band mass     massless ratio")
    for t in (64, 256, 1024, 4096):
        coarse, fine = [gaussian(t, d, n) for n in (120, 168)]
        assert np.max(np.abs(np.subtract(coarse, fine))) < 1.e-7
        massless = t**2 * (t**2 + 1) / ((t + d)**2 * ((t + d)**2 + 1))
        print(f"{t:4d} {fine[0]:.9f} {fine[1]:.9f} {massless:.9f}")
    assert np.allclose(fine, (exp(-d), erf(sqrt(d))), atol=0.001)
    print(f"limit {exp(-d):.9f} {erf(sqrt(d)):.9f} 1")


def wilson():
    # The optional archive check only tests the genuine one-link conditional law.
    folder = Path(__file__).resolve().parents[4] / "scalar" / "mixed_paired_cover_probe_data"
    if not (folder / "chain0_draw16.f32").is_file():
        print("optional Wilson archive absent")
        return
    beta, star = 2.299188, np.array([1., -1., -1., -1.])
    axis = (0, 3, 2, 1)

    def mul(a, b):
        x, y = a[..., 1:], b[..., 1:]
        real = a[..., 0] * b[..., 0] - np.sum(x * y, axis=-1)
        vec = a[..., :1] * y + b[..., :1] * x + np.cross(x, y)
        return np.concatenate([real[..., None], vec], axis=-1)

    def ahead(q, i):
        return np.roll(q, -1, axis=axis[i])

    def measure(u):
        # z link. The measured direction is the forward x staple closing an xz face.
        link = u[..., 3, :]
        paths = []
        for i in (0, 1, 2):
            edge = u[..., i, :]
            paths += [mul(mul(edge, ahead(link, i)), ahead(edge, 3) * star),
                      np.roll(mul(mul(edge * star, link), ahead(edge, 3)), 1, axis=axis[i])]
        force = beta * sum(paths)
        radius = np.linalg.norm(force, axis=-1)
        assert 1.e-5 < radius.min() and radius.max() <= 6 * beta + 1.e-12
        cos = np.sum(force * paths[2], axis=-1) / radius
        mean = iv(2, radius) / iv(1, radius)
        longitudinal = 1 - 3 * mean / radius - mean**2
        variance = cos**2 * longitudinal + (1 - cos**2) * mean / radius
        assert variance.min() > 0
        return np.stack([radius, variance])

    rng = np.random.default_rng(20261203)
    digest = hashlib.sha256()
    rows = []
    worst = 0.0
    for i in range(8):
        chain = []
        for j in (16, 48):
            raw = (folder / f"chain{i}_draw{j}.f32").read_bytes()
            digest.update(raw)
            u = np.frombuffer(raw, dtype="<f4").reshape(6, 12, 12, 12, 4, 4).astype(float)
            u /= np.linalg.norm(u, axis=-1, keepdims=True)
            g = rng.normal(size=u.shape[:-2] + (4,))
            g /= np.linalg.norm(g, axis=-1, keepdims=True)
            v = np.stack([mul(mul(g, u[..., k, :]), ahead(g, k) * star)
                          for k in range(4)], axis=-2)
            base = measure(u)
            worst = max(worst, np.max(abs(measure(v) - base)))
            chain.append(base.reshape(2, -1).mean(axis=1))
        rows.append(np.mean(chain, axis=0))
    assert digest.hexdigest() == "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert worst < 1.e-11
    print("Wilson |h|, bare xz conditional variance", *np.mean(rows, axis=0))
    print("chain SE", *(np.std(rows, axis=0, ddof=1) / sqrt(8)), "gauge error", worst)


if __name__ == "__main__":
    rotation()
    disclosure()
    models()
    wilson()
