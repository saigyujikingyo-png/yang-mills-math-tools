"""MJF finite checks. No Wilson sampling, continuum or diagonal-cut test."""

from itertools import product
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


class Audit:
    def __init__(self):
        self.equality = 0.
        self.excess = 0.
        self.count = 0

    def compare(self, x, y, *, bound=False):
        diff = np.asarray(x) - np.asarray(y)
        if not np.isfinite(diff).all():
            raise ArithmeticError("nonfinite residual")
        self.count += diff.size
        if bound:
            self.excess = max(self.excess, float(np.max(diff)))
        else:
            self.equality = max(self.equality, float(np.max(abs(diff))))


def bits(n):
    return np.array(list(product(range(2), repeat=n)), dtype=int)


def encode(rows):
    return rows @ (1 << np.arange(rows.shape[-1] - 1, -1, -1))


class Strip:
    """Nearest-neighbour real spin model with a symmetric transfer matrix."""

    def __init__(self, n, coupling):
        self.n = n
        self.rows = bits(n)
        spins = 2. * self.rows - 1.
        energy = (spins * np.roll(spins, 1, axis=1)).sum(1)
        mixed = spins @ spins.T + (energy[:, None] + energy[None, :]) / 2
        kernel = np.exp(coupling * mixed)
        eig = np.linalg.eigvalsh(kernel)
        assert eig[0] > 0
        self.t = kernel / eig[-1]
        self.powers = [np.eye(len(kernel)), self.t]
        self.perms = [encode(np.roll(self.rows, -d, axis=1)) for d in range(n)]
        self._last_frame = None
        self._attached = {}

    def power(self, d):
        assert d >= 0
        while len(self.powers) <= d:
            self.powers.append(self.powers[-1] @ self.t)
        return self.powers[d]

    def frame(self, width, height, weights):
        # Weights are indexed in normal-major order over the strict interior.
        assert width in (2, 3)
        codes = encode(self.rows[:, 1:height])
        if width == 2:
            return (self.t * weights[codes]) @ self.t
        pair = codes[:, None] * (1 << (height - 1)) + codes[None, :]
        return self.t @ (self.t * weights[pair]) @ self.t

    def pair(self, frame, width, circumference, distance, shift):
        # Exact cyclic symmetry lets us translate the attached empty steps.
        if frame is not self._last_frame:
            self._last_frame = frame
            self._attached = {0: frame}
        p = self.perms[shift % self.n]
        d1, d2 = distance - width, circumference - distance - width
        for d in (d1, d2):
            if d not in self._attached:
                self._attached[d] = frame @ self.power(d)
        return np.sum(self._attached[d1] * self._attached[d2].T[np.ix_(p, p)])


def two_axes(audit, rng):
    pairs = centers = 0
    for coupling in (.18, .34):
        tables = {n: Strip(n, coupling) for n in (6, 8)}
        for b, h in product((2, 3), repeat=2):
            count = (b - 1) * (h - 1)
            grid = bits(count).reshape(-1, b - 1, h - 1)
            raw = rng.uniform(.15, .98, size=1 << count)
            # Intersection of a test with its three reflected copies.
            w = np.ones_like(raw)
            for dx, dt in product((1, -1), repeat=2):
                w *= raw[encode(grid[:, ::dx, ::dt].reshape(-1, count))]
            transposed = bits(count).reshape(-1, h - 1, b - 1).transpose(0, 2, 1)
            wt = w[encode(transposed.reshape(-1, count))]
            for length in (6, 8):
                normal_t = tables[length]
                c = normal_t.frame(h, b, wt)
                audit.compare(c, c.T)
                # The very same C is used on both time circles.
                coefficients = []
                for period in (length, 8):
                    normal_x = tables[period]
                    a = normal_x.frame(b, h, w)
                    audit.compare(a, a.T)
                    zx = np.trace(normal_x.power(length))
                    kt = np.trace(normal_t.power(period))
                    for x in range(b, length - b + 1):
                        for u in range(h, period - h + 1):
                            lhs = normal_x.pair(a, b, length, x, u) / zx
                            rhs = normal_t.pair(c, h, period, u, x) / kt
                            audit.compare(lhs, rhs)
                            pairs += 1
                    values = [normal_t.pair(c, h, period, period // 2, x)
                              for x in range(length)]
                    fourier = np.fft.fft(values) / length
                    audit.compare(fourier.imag, 0.)
                    audit.compare(0., fourier.real, bound=True)
                    coefficients.append(fourier.real)
                audit.compare(coefficients[1], coefficients[0], bound=True)
                centers += length
    return pairs, centers


def spectral(audit, rng):
    """Independent quadrature of MJF10 and a cyclic finite momentum table."""
    nodes, weights = np.polynomial.legendre.leggauss(96)
    z, weights = (nodes + 1) / 2, weights / 2
    modes = frequencies = 0
    nsite = 9
    p = np.arange(-4, 5)
    basis = np.exp(2j * np.pi * np.outer(np.arange(nsite), p) / nsite)
    basis = np.kron(basis / np.sqrt(nsite), np.array([[1, 1], [1, -1]]) / np.sqrt(2))
    mom = np.repeat(p, 2)
    ground = int(np.flatnonzero(mom == 0)[0])
    for _ in range(48):
        rate, flip, a = rng.uniform(.2, 1.3, size=3)
        en = a + 2 * rate * (1 - np.cos(2 * np.pi * mom / nsite))
        en[1::2] += 2 * flip
        b = rng.uniform(.001, .12)
        length, ell = 2., 2. - 2 * b
        ztot = np.exp(-length * en).sum()
        gap = np.min(en[en > a]) - a
        k = (basis * np.exp(-b * en / 2)) @ basis.conj().T
        audit.compare(k.imag, 0.)
        audit.compare(0., k.real, bound=True)
        mat = (k.real * rng.uniform(.01, 1, len(en))) @ k.real
        amp = basis.conj().T @ mat @ basis
        spectral_mass = abs(amp)**2
        # Average all real cyclic shifts, independently of the frequency mask.
        avg = sum(np.roll(mat, (2 * i, 2 * i), axis=(0, 1))
                  for i in range(nsite)) / nsite
        e, ortho = np.linalg.eigh((basis * en) @ basis.conj().T)
        avg_sq = abs(ortho.conj().T @ avg @ ortho)**2
        wave = np.exp(-ell * np.outer(1 - z, e))
        signal = ((wave @ avg_sq) * np.exp(-ell * np.outer(z, e))).sum(1) / ztot
        coeff = (mom[:, None] == mom[None, :]) * spectral_mass / ztot
        diff = en[None, :] - en[:, None]
        exp_e = np.exp(-ell * en)
        num = ell * diff * (exp_e[:, None] - exp_e[None, :])
        sel = (mom == 0) & (en > a)
        tail = (spectral_mass[ground, sel] / (1 + en[sel])).sum()
        lower = (ell * np.exp(-ell * a) * (-np.expm1(-ell * gap)) * gap
                 / ((1 + gap) * (ell**2 + 4 * np.pi**2) * ztot))
        for n in range(1, 13):
            via_integral = weights @ (signal * np.cos(2 * np.pi * n * z))
            exact = np.sum(coeff * num / ((ell * diff)**2 + (2 * np.pi * n)**2))
            audit.compare(via_integral, exact)
            audit.compare(lower * tail / n**2, exact, bound=True)
            modes += 1
        f = np.tile(rng.random(2), nsite)
        f = basis.conj().T @ (f / np.linalg.norm(f))
        residual = amp[ground] @ f - amp[ground, ground] * f[ground]
        audit.compare(abs(residual)**2, tail * (1 + abs(f)**2 @ en), bound=True)
        # Check the two half-interval estimates of MJF9 with the actual finite
        # centre bound. Finite cyclic momenta do not prove a uniform strip.
        for n in range(1, 9):
            r, s = np.where(mom[None, :] - mom[:, None] == n)
            mid = np.sum(spectral_mass[r, s] * np.exp(-ell * (en[r] + en[s]) / 2))
            for left, right in ((r, s), (s, r)):
                edge = np.sum(spectral_mass[r, s] * np.exp(-ell * en[left]))
                vals = (np.exp(-ell * (np.outer(1 - z / 2, en[left])
                                        + np.outer(z / 2, en[right]))) @ spectral_mass[r, s])
                audit.compare(vals, edge**(1 - z) * mid**z, bound=True)
                audit.compare(weights @ vals, 2 * edge / n + mid * np.exp(n / 2),
                              bound=True)
                frequencies += 1
    return modes, frequencies


def local_mass(audit, rng):
    # Good hidden states emit the same full-support Bernoulli law.
    # The all-zero word attains the minimal ratio on every set of slots.
    assignments = bits(6)
    covers = 0
    for _ in range(32):
        r = rng.uniform(.04, .4)
        trans = np.array([[1 - r, r], [r, 1 - r]])
        prob = trans[assignments, np.roll(assignments, -1, axis=1)].prod(1)
        prob /= prob.sum()
        q = 10.**rng.uniform(-6, -.3)
        emission = np.array([[q, 1 - q], [0., 1.]])
        windows = [np.arange(3), np.arange(2, 5), np.array([5, 0])]
        ratios = []
        for win in windows + [np.arange(6)]:
            out = bits(len(win))
            law = emission[assignments[:, None, win], out[None, :, :]].prod(2)
            ref = emission[0, out].prod(1)
            ratio = np.min((prob @ law) / ref)
            audit.compare(ratio, prob[(assignments[:, win] == 0).all(1)].sum())
            ratios.append(ratio)
        audit.compare(1 - ratios[-1], sum(1 - p for p in ratios[:-1]), bound=True)
        covers += 1
    return covers


def labelled(audit, rng):
    # Two disjoint ideals with different one-plane laws. The positive-time
    # heat kernel has exactly the lifted physical space as its range.
    words = bits(3)
    for _ in range(32):
        q = rng.uniform(.05, .95, size=2)
        rho = np.array([np.where(words, p, 1 - p).prod(1) for p in q])
        lift = np.zeros((32, 4))
        heat = np.zeros((4, 4))
        for j in range(2):
            start = 2 * j
            section = slice(start, start + 2)
            heat[section, section] = np.exp(-j / 3) * np.array([[.76, .24], [.24, .76]])
            for k in range(start, start + 2):
                lift[8*k:8*k+8, k] = np.sqrt(rho[j])
        full = lift @ heat @ lift.T
        diag = np.diag(full) / np.trace(full)
        g = rng.random((8, 8))
        inserted = full @ (full * np.tile(g, (4, 4))) @ full
        mass = np.linalg.matrix_power(full, 3)
        for j in range(2):
            part = lift[:, 2*j:2*j+2]
            xi = part @ np.ones(2) / np.sqrt(2)
            label = (xi > 0) & (xi**2 >= .01 * diag)
            predicted = rho[j] @ g @ rho[j]
            audit.compare(part.T @ inserted @ part, predicted * (part.T @ mass @ part))
            audit.compare(np.diag(inserted)[label].sum(), predicted * np.diag(mass)[label].sum())
    return 64


if __name__ == "__main__":
    audit = Audit()
    rng = np.random.default_rng(2702401)
    pairs, centers = two_axes(audit, rng)
    modes, bounds = spectral(audit, rng)
    covers = local_mass(audit, rng)
    labels = labelled(audit, rng)
    print(f"MJF pairs={pairs} center_modes={centers} MJF10={modes} "
          f"half_intervals={bounds} covers={covers} labels={labels}")
    print(f"comparisons={audit.count} equality={audit.equality:.3g} "
          f"excess={audit.excess:.3g}")
    if max(audit.equality, audit.excess) > 2e-11:
        raise AssertionError("MJF finite check failed")
