"""Single-slice tests. The optional Wilson archive is read without resampling."""

from hashlib import sha256
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import asin, ceil, exp, isqrt, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr


def shifted(a, j):
    return np.roll(a, -j, axis=-1)


def trials():
    """Check the local event, the envelope dual, and the two reference signs."""
    rng = np.random.default_rng(88012)
    worst = np.zeros(3)
    for k in (2, 3, 7, 12):
        for j in range(48):
            m = rng.normal(size=(4, 59))
            h = m + rng.normal(size=m.shape) * (j / 24)
            h[:, :5] = m[:, :5] = 0.
            h[:, :2 * k] = 0.
            d = np.mean(m * m, axis=1).sum()
            b = np.mean(h * m, axis=1).sum()
            x = np.array([abs(shifted(h, l)) for l in range(k)])
            y = np.array([shifted(m, l)**2 for l in range(k)])
            total = x.sum(0)
            w = np.divide(x, total, out=np.ones_like(x) / k, where=total > 0)
            a = np.mean((y * w).sum(0), axis=1).sum()
            v = sum(shifted(w[:l+1].sum(0), -l) for l in range(k-1)) / (k-1)
            obs = np.mean(v * (m**2 - shifted(m, 1)**2), axis=1).sum()
            den = np.mean((total / k)**2, axis=1).sum()
            assert 0 <= v.min() and v.max() <= 1 + 1.e-13
            assert a + 1.e-12 >= b**2 / den
            assert np.max(abs(a - d - (k-1) * obs)) < 1.e-11
            z = np.sign(h)
            alpha = rng.normal(size=(m.shape[0], 1))
            c = np.mean(z * (m-shifted(m, 1)) * alpha, axis=1).sum()
            both = 0.
            for sign in (-1, 1):
                pred = (m + sign * alpha) / sqrt(2)
                both += np.mean((1 + sign*z) / 2 *
                                (pred**2 - shifted(pred, 1)**2), axis=1).sum()
            assert abs(c - both) < 1.e-12
            worst = np.maximum(worst, [b**2 / (den * a),
                                       abs(a-d-(k-1)*obs), abs(c-both)])
    print("192 cyclic tests, largest dual ratio and identities", *worst)
    m = np.array([-1., -1., 1., 1.])
    assert np.all(m**2 == shifted(m, 1)**2)
    assert np.mean(m * (m-shifted(m, 1))) / 2 == .5
    print("sign-only model, original and reference", 0., .5)


def gaussian():
    """Two translated Gaussian local probes, including the zero-gap limit."""
    def phi(t):
        return exp(-.5*t*t) / sqrt(2*pi)

    def joint(u, r):
        sd = sqrt(1-r*r)

        def integrand(t):
            return 2*phi(t)*(ndtr((r*t-u)/sd) + ndtr((-r*t-u)/sd))
        return quad(integrand, u, np.inf, epsabs=1.e-32, epsrel=1.e-12)[0]

    for gamma in (.5, .25, .10, .05):
        u = 1 / sqrt(gamma)
        b2 = 4 * gamma * phi(u)**2
        d0 = 2 * ndtr(-u)
        d1 = joint(u, gamma*exp(-4.5))
        null = joint(u, gamma)
        assert d1 < b2 < null and abs(joint(u, 0) / d0**2 - 1) < 1.e-11
        k = max(2, ceil(2 * (d0-d1) / (b2-d1)))
        bound = (b2 / (d1+(d0-d1)/k) - 1) / (k-1)
        assert 0 < bound < 1
        print("Gaussian, gamma, K, TV bound, b2/d1, null b2/d1",
              gamma, k, bound, b2/d1, b2/null)


def spectral():
    """Check finite odd-moment truncations and the absolute-coefficient test."""
    t = (np.arange(65536) + .5) * (2*pi/65536) - pi

    def heat(v):
        return sqrt(2*pi/v)*sum(np.exp(-.5*(t+2*pi*l)**2/v)
                                for l in range(-6, 7))

    rng = np.random.default_rng(199)
    rr = np.arange(1, 8)
    basis = np.cos(rr[:, None]*t[None, :])
    for d in (.003, .02, .2, 1., 3.):
        theta = heat(d)
        root = heat(2*d)
        sharp = np.mean(np.sqrt(theta*(1-np.cos(t))))**2
        assert sharp <= (2*d/pi)**1.5 + 1.e-12
        for _ in range(6):
            a = .5*rng.uniform(.2, 1)*rng.dirichlet(np.ones(len(rr)))
            dist = 1 - 2*np.cumsum(a[:, None]*basis, axis=0)
            costs = np.mean(root*np.sqrt(dist), axis=1)**2 * sqrt(2*d/pi)
            actual = np.mean(np.sqrt(theta*dist[-1]))**2
            assert np.max(np.diff(costs)) <= 1.e-11
            assert actual <= costs[-1] + 1.e-11
            # A non-odd probe deliberately has positive as well as negative moments.
            trial = np.exp(.7*np.cos(t) - .8*np.cos(2*t))
            trial /= trial.mean()
            actual = np.mean(np.sqrt(theta*trial))**2
            for mult in (.75, 1., 2.):
                h = mult*d
                bound = sqrt(h/pi)*np.mean(heat(2*h)*trial) / sqrt(1-d/(2*h))
                assert actual <= bound + 1.e-11
        print("odd difference sharpness d, ratio", d, sharp/(2*d/pi)**1.5)


def haar():
    """The exact Wilson coefficient at beta=0 after rescaling the short arm."""
    def cdf(t):
        return .5 + (asin(t) + t*sqrt(1-t*t)) / pi
    mean_abs = quad(lambda t: 2*cdf(t)*(1-cdf(t)), -1, 1,
                    epsabs=1.e-13, epsrel=1.e-13)[0]
    assert abs(mean_abs - 256/(45*pi**2)) < 1.e-12
    print("Haar difference mean, K=2 TV bound", mean_abs,
          .5 / (.25 + .5 * mean_abs**2) - 1)

    # Central signs of individual Haar links distinguish every off-diagonal
    # product of two elementary faces. Check an induced cube at the same time.
    side = 5
    vertices = list(product(range(side), repeat=3))
    loc = {v: i for i, v in enumerate(vertices)}

    def move(v, j):
        return tuple((w + int(i == j)) % side for i, w in enumerate(v))

    def e(v, j):
        return 1 << (3*loc[v]+j)

    def inside(v):
        return max(v) < 3

    edges = sum(e(v, j) for v in vertices for j in range(3)
                if inside(v) and inside(move(v, j)))
    faces = [e(v, i) | e(v, j) | e(move(v, i), j) | e(move(v, j), i)
             for v in vertices for i, j in combinations(range(3), 2)]
    ext = [a & ~edges for a in faces if a & ~edges]
    assert len(set(ext)) == len(ext) and min(x.bit_count() for x in ext) >= 2
    pairs = {p ^ q for p, q in combinations(faces, 2)}
    r = len(faces)
    assert len(pairs) == r*(r-1)//2 and 0 not in pairs
    rng = np.random.default_rng(701)
    best = 0.
    for _ in range(48):
        a = rng.normal(size=(side, side, side, 3))
        a = a - np.roll(a, 2, axis=0)
        a /= np.linalg.norm(a)
        b = np.roll(a, 1, axis=0).ravel()
        a = a.ravel()
        g = np.outer(a, a) - np.outer(b, b)
        norm = np.linalg.norm(g)
        assert abs(norm - sqrt(2*(1 - (a @ b)**2))) < 1.e-12
        assert norm <= r * np.max(abs(g)) + 1.e-12
        best = max(best, np.max(abs(g)) / 4)
    print("5^3 faces, distinct off-diagonal parities, exterior faces, max trial",
          r, len(pairs), len(ext), best)


def frozen_event():
    """Integer lower enclosure for the actual four-face winner at strong coupling."""
    n, scale = 64, 10**9
    weights = {i: isqrt((7*scale)**2 * (n*n - max(i*i, (i+1)**2))) // (11*n*n)
               for i in range(-n, n)}
    counts = {0: 1}
    for _ in range(4):
        new = defaultdict(int)
        for i, w in weights.items():
            for j, h in counts.items():
                new[i+j] += w*h
        counts = new
    numerator = sum(w*h*max(0, max(0, i, -i-4)**2 - max(j*j, (j+4)**2))
                    for i, w in counts.items() for j, h in counts.items())
    value = Fraction(numerator, n*n*scale**8)
    assert value > Fraction(51408, 100000)
    print("four-face strict rational lower", value)
    print("near and midpoint lower enclosures", float(value), float(value/2))


def wilson():
    folder = Path(__file__).resolve().parents[4] / "scalar" / "mixed_paired_cover_probe_data"
    if not (folder / "chain0_draw16.f32").is_file():
        print("optional Wilson archive absent")
        return
    axis = (0, 3, 2, 1)
    star = np.array([1., -1., -1., -1.])

    def unit(q):
        return q / np.linalg.norm(q, axis=-1, keepdims=True)

    def mul(q, p):
        a, b = q[..., 1:], p[..., 1:]
        s = q[..., 0]*p[..., 0] - (a*b).sum(axis=-1)
        v = q[..., :1]*b + p[..., :1]*a + np.cross(a, b)
        return np.concatenate((s[..., None], v), axis=-1)

    def ahead(q, i, n=1):
        return np.roll(q, -n, axis=axis[i])

    def trial(u):
        y, z = u[..., 2, :], u[..., 3, :]
        plaquette = (mul(y, ahead(z, 2))*mul(z, ahead(y, 3))).sum(axis=-1)
        h = plaquette - ahead(plaquette, 2, 2)
        left, right = ahead(h, 0, -1), ahead(h, 0, 1)
        pair, average = left * right, .5*(left + right)
        x = abs(h)
        y = abs(ahead(h, 1, 2))
        w = np.divide(x, x+y, out=np.full_like(x, .5), where=x+y > 0)
        b = (average*h).mean()
        bk = (ahead(average, 1, 2)*h).mean()
        d0, d1, d = (x*x).mean(), (x*y).mean(), pair.mean()
        diff = ((w-ahead(w, 1, -2))*pair).mean()
        scale = (2.299188/4)**4
        row = 2*scale*b - .5*scale**2*(d0+d1) - d
        return np.array([d, b, bk, d0, d1, diff, row])

    digest = sha256()
    rng = np.random.default_rng(365)
    means, worst = [], 0.
    for i in range(8):
        rows = []
        for j in (16, 48):
            raw = (folder / f"chain{i}_draw{j}.f32").read_bytes()
            digest.update(raw)
            u = unit(np.frombuffer(raw, dtype="<f4").reshape(6, 12, 12, 12, 4, 4).astype(float))
            g = unit(rng.normal(size=u.shape[:-2] + (4,)))
            v = np.stack([mul(mul(g, u[..., l, :]), ahead(g, l) * star)
                          for l in range(4)], axis=-2)
            a = trial(u)
            worst = max(worst, np.max(abs(trial(v)-a)))
            rows.append(a)
        means.append(np.mean(rows, axis=0))
    assert digest.hexdigest() == "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert worst < 1.e-11
    print("archive D, b, b_k, d0, d1, H, linear lower row")
    print("mean", *np.round(np.mean(means, axis=0), 10))
    print("chain SE", *np.round(np.std(means, axis=0, ddof=1)/sqrt(8), 10))
    print("gauge discrepancy", worst)


if __name__ == "__main__":
    trials()
    gaussian()
    spectral()
    haar()
    frozen_event()
    wilson()
