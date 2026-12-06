#!/usr/bin/env python3
"""Independent checks for the cold audit of COL-96-98 (soft-state witnesses, boundary-tilt criterion, twist).

Exact finite reversible chains (random, lazy, block, with split states), brute-force path enumeration, a
Gaussian chain by quadrature, an exactly solvable Wilson model (SU(2) on a circle of N links, d = 2) and the
twisted free Laplacian. No code is shared with the audited packet.

Test ids: P = COL-96, W = COL-97 (W3-W8 test the audit's own Lemma W and Theorem W), Z = exact d = 2 Wilson
example, T = COL-98.

    python -B check_col96_98.py        (about two minutes; writes check_col96_98.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys

import numpy as np
from scipy import optimize, special

from qlib import INFO, check

SQ = 1 / math.sqrt(2)
EPS0 = (math.sqrt(2) - 1) / 4          # eps + 2 eps^2 = 1/8
TOL = 1e-10


# ---------------------------------------------------------------- finite reversible chains

class Chain:
    """Reversible chain with P >= 0 on L2(pi); powers are cached."""

    def __init__(self, p, pi):
        self.p, self.pi, self.n = np.asarray(p, float), np.asarray(pi, float), len(pi)
        self._pw = {0: np.eye(self.n), 1: self.p}
        d = np.sqrt(self.pi)
        sym = (d[:, None] * self.p) / d[None, :]
        lam, vec = np.linalg.eigh((sym + sym.T) / 2)
        self.lam, self.vec = lam, vec / d[:, None]        # columns: eigenfunctions, orthonormal in L2(pi)

    def pw(self, k):
        if k not in self._pw:
            self._pw[k] = np.linalg.matrix_power(self.p, k)
        return self._pw[k]

    def ip(self, f, g):
        return float(np.sum(self.pi * f * g))

    def mean(self, f):
        return float(np.sum(self.pi * f))

    def dk(self, f, k):
        return self.ip(f, f) - self.ip(f, self.pw(k) @ f)

    def x(self):
        """Norm of P on centred functions."""
        return float(self.lam[-2])

    def top(self):
        w = self.vec[:, -2]
        return w / math.sqrt(self.ip(w, w))


def from_conductance(c, power=2):
    c = (c + c.T) / 2
    s = c / c.sum(1, keepdims=True)
    return np.linalg.matrix_power(s, power), c.sum(1) / c.sum()


def random_chain(rng, n):
    return Chain(*from_conductance(rng.uniform(0.05, 1.0, (n, n)) ** 3))


def lazy_chain(rng, n, delta):
    p0, pi = from_conductance(rng.uniform(0.05, 1.0, (n, n)) ** 3)
    return Chain((1 - delta) * np.eye(n) + delta * p0, pi)


def path_chain(n, weak=None):
    """Lazy nearest-neighbour walk on a path (squared), optionally with a weak middle edge (two wells)."""
    c = np.zeros((n, n))
    for i in range(n - 1):
        c[i, i + 1] = c[i + 1, i] = 1.0
    if weak is not None:
        c[n // 2 - 1, n // 2] = c[n // 2, n // 2 - 1] = weak
    c += np.diag(np.full(n, 2.0))
    return Chain(*from_conductance(c))


def block_chain(pi, cells, kappa):
    """P = (1 - kappa) E[. | cells] + kappa E[.]: instant relaxation inside wells, rate kappa between them."""
    pi = np.asarray(pi, float) / np.sum(pi)
    n = len(pi)
    proj = np.zeros((n, n))
    for cell in cells:
        idx = np.array(cell)
        proj[np.ix_(idx, idx)] = pi[idx][None, :] / pi[idx].sum()
    return Chain((1 - kappa) * proj + kappa * np.tile(pi, (n, 1)), pi)


def split_chain(rng, k, r, eps, hold=0.0):
    """k base states, each split into r copies whose rows differ by factors exp(O(eps)); cells = copies.

    `hold` adds weight to staying in the same base state (the copy is redrawn), which makes the chain slow
    without spoiling the ratio bound inside the cells."""
    w0 = rng.uniform(0.05, 1.0, (k, k)) ** 2
    w0 = w0 + w0.T + hold * np.eye(k)
    noise = rng.uniform(-1, 1, (k * r, k * r))
    c = np.kron(w0, np.ones((r, r))) * np.exp(eps * (noise + noise.T) / 2)
    cells = [list(range(i * r, (i + 1) * r)) for i in range(k)]
    return Chain(*from_conductance(c)), cells


def ratio_bound(c, cells):
    """D = max over cells, x, x' in the cell and y of log p(x, y)/p(x', y)."""
    lp = np.log(c.p)
    d = 0.0
    for cell in cells:
        blk = lp[cell]
        d = max(d, float((blk[:, None, :] - blk[None, :, :]).max()))
    return d


def centred(c, w):
    w = w - c.mean(w)
    nrm = math.sqrt(c.ip(w, w))
    return w / nrm if nrm > 1e-13 else np.full(c.n, np.nan)        # constant source: skipped by the callers


def median_witness(c, w):
    order = np.argsort(w, kind="stable")
    cum = np.cumsum(c.pi[order])
    m = w[order][min(int(np.searchsorted(cum, 0.5)), c.n - 1)]
    up, dn = np.clip(w - m, 0, None), np.clip(m - w, 0, None)
    nu, nd = c.ip(up, up), c.ip(dn, dn)
    g = up if nu >= nd else dn
    return g / math.sqrt(max(nu, nd)), m, nu, nd


def random_sources(rng, c):
    n = c.n
    yield centred(c, rng.standard_normal(n))
    yield centred(c, rng.standard_cauchy(n))
    yield centred(c, np.round(rng.standard_normal(n) * 1.5) + 1e-3 * rng.standard_normal(n) * (rng.uniform() < 0.5))
    yield c.top()
    yield centred(c, c.vec[:, -2:-5:-1] @ rng.standard_normal(min(3, n - 1))) if n >= 4 else c.top()


# ---------------------------------------------------------------- P: COL-96

def col96(rng):
    worst = {"Ef": 0.0, "dk_ratio": 0.0, "lin_ratio": 0.0, "sum_err": 0.0, "id_err": 0.0, "n_ratio": -1e9, "r961": 0.0}
    cases = 0
    for trial in range(120):
        n = int(rng.integers(3, 26))
        c = random_chain(rng, n) if trial % 3 else lazy_chain(rng, n, rng.uniform(0.01, 0.5))
        for w in random_sources(rng, c):
            if not np.all(np.isfinite(w)) or abs(c.ip(w, w) - 1) > 1e-9:
                continue                                   # a rounded source can be constant
            f, m, nu, nd = median_witness(c, w)
            d = c.dk(w, 1)
            cases += 1
            worst["sum_err"] = max(worst["sum_err"], abs(nu + nd - (1 + m * m)))
            worst["Ef"] = max(worst["Ef"], c.mean(f))
            ok_pos = f.min() >= 0 and abs(c.ip(f, f) - 1) < 1e-12
            if not ok_pos:
                worst["Ef"] = 9.0
            for k in (1, 2, 3, 7):
                pk = c.pw(k)
                direct = 0.5 * float(np.sum(c.pi[:, None] * pk * (f[:, None] - f[None, :]) ** 2))
                worst["id_err"] = max(worst["id_err"], abs(direct - c.dk(f, k)))
                if c.dk(w, k) > 1e-13:
                    worst["dk_ratio"] = max(worst["dk_ratio"], c.dk(f, k) / (2 * c.dk(w, k)))
                if d > 1e-13:
                    worst["lin_ratio"] = max(worst["lin_ratio"], c.dk(w, k) / (k * d))
            for ell in (1, 2, 5, 20):
                nl = c.ip(f, c.pw(2 * ell) @ f)
                worst["n_ratio"] = max(worst["n_ratio"], (1 - 4 * ell * d) - nl)
                if nl > 1e-12 and d > 1e-13:
                    h = c.pw(ell) @ f / math.sqrt(nl)
                    res = h - c.p @ h
                    worst["r961"] = max(worst["r961"], c.ip(res, res) / (2 * d / ((2 * ell + 1) * nl)))
    INFO["P_cases"] = cases
    INFO["P_worst"] = worst
    check("P1 median witness: f >= 0, ||f|| = 1, E f <= 1/sqrt 2, part norms sum to 1 + m^2",
          worst["Ef"] <= SQ + 1e-12 and worst["sum_err"] < 1e-10, "max E f = %.6f over %d sources" % (worst["Ef"], cases))
    check("P1 d_k(f) = (1/2) E|f(X_0) - f(X_k)|^2 <= 2 d_k(w) and d_k(w) <= k d_1(w)",
          worst["id_err"] < 1e-11 and worst["dk_ratio"] <= 1 + 1e-9 and worst["lin_ratio"] <= 1 + 1e-9,
          "max d_k(f)/(2 d_k(w)) = %.4f, max d_k(w)/(k d) = %.4f" % (worst["dk_ratio"], worst["lin_ratio"]))
    check("P2 n_ell >= 1 - 4 ell d and (96.1)", worst["n_ratio"] <= 1e-10 and worst["r961"] <= 1 + 1e-9,
          "max LHS/RHS of (96.1) = %.4f" % worst["r961"])
    sup = max((2 * ell + 1) * float(np.max(np.linspace(0, 1, 20001) ** (2 * ell) * (1 - np.linspace(0, 1, 20001))))
              for ell in range(1, 60))
    check("P2 scalar inequality x^(2 ell) (1 - x) <= 1/(2 ell + 1) on [0, 1]", sup <= 1.0, "sup of ratio = %.4f" % sup)

    # Perron structure: lambda phi = M^2 K phi with a positive definite, entrywise positive K
    worst = {"perron": 0.0, "rev": 0.0, "spec_lo": 1.0, "spec_hi": 0.0, "fix": 0.0, "top": 0.0, "id962": 0.0, "r962": 0.0,
             "vac": 0.0, "tv_ratio": 0.0, "tail": 0.0, "aff": 0.0, "tvlow": -1e9}
    for trial in range(40):
        n = int(rng.integers(5, 22))
        pts = rng.standard_normal((n, 2))
        kk = np.exp(-((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1) / (2 * rng.uniform(0.5, 2.0) ** 2))
        m2 = np.exp(-rng.uniform(0.5, 4.0) * rng.uniform(0, 1, n))
        ev, evec = np.linalg.eig(m2[:, None] * kk)
        i0 = int(np.argmax(ev.real))
        lam, phi = float(ev[i0].real), np.abs(evec[:, i0].real)
        kphi = kk @ phi
        worst["perron"] = max(worst["perron"], float(np.abs(lam * phi - m2 * kphi).max()))
        pi = phi * kphi
        pi /= pi.sum()
        p = kk * phi[None, :] / kphi[:, None]
        c = Chain(p, pi)
        worst["rev"] = max(worst["rev"], float(np.abs(pi[:, None] * p - (pi[:, None] * p).T).max()),
                           float(np.abs(p.sum(1) - 1).max()))
        worst["spec_lo"], worst["spec_hi"] = min(worst["spec_lo"], float(c.lam[0])), max(worst["spec_hi"], float(c.lam[-1]))
        f = median_witness(c, c.top() if trial % 2 else centred(c, rng.standard_normal(n)))[0]
        for ell in (1, 3):
            nl = c.ip(f, c.pw(2 * ell) @ f)
            h = c.pw(ell) @ f / math.sqrt(nl)
            ph = p @ h
            phih, m2h = phi * h, m2 * h / ph
            worst["fix"] = max(worst["fix"], float(np.abs(lam * phih - m2h * (kk @ phih)).max()))
            mh = np.sqrt(m2h)
            tsym = mh[:, None] * kk * mh[None, :]
            evs, evecs = np.linalg.eigh(tsym)
            worst["top"] = max(worst["top"], abs(evs[-1] - lam),
                               float(np.abs(np.abs(evecs[:, -1]) / np.linalg.norm(evecs[:, -1])
                                            - (phih / mh) / np.linalg.norm(phih / mh)).max()))
            src = h * h * pi
            lhs = float(np.sum(src * (1 - np.sqrt(ph / h)) ** 2))
            mid = c.ip(h - np.sqrt(h * ph), h - np.sqrt(h * ph))
            rhs = c.ip(h - ph, h - ph)
            worst["id962"] = max(worst["id962"], abs(lhs - mid))
            if rhs > 1e-14:
                worst["r962"] = max(worst["r962"], mid / rhs)
            vac = phih * (kk @ phih)
            vac /= vac.sum()
            vac2 = h * ph * pi / c.ip(h, ph)
            worst["vac"] = max(worst["vac"], float(np.abs(vac - vac2).max()))
            if rhs > 1e-14:
                worst["tv_ratio"] = max(worst["tv_ratio"], 0.5 * float(np.abs(vac - src).sum()) / math.sqrt(rhs))
            for t in (0.05, 0.3, 1.0, 2.5):
                prob = float(src[np.abs(np.log(m2h / m2)) > t].sum())
                worst["tail"] = max(worst["tail"], prob - rhs / (1 - math.exp(-t / 2)) ** 2)
            aff = float(np.sum(np.sqrt(src * pi)))
            worst["aff"] = max(worst["aff"], abs(aff - c.mean(h)), aff - 1 / math.sqrt(2 * nl))
            worst["tvlow"] = max(worst["tvlow"], (1 - 1 / math.sqrt(2 * nl)) - 0.5 * float(np.abs(src - pi).sum()))
    INFO["P3_worst"] = worst
    check("P3 Perron model: P g = K(phi g)/(K phi) is reversible for pi = phi K phi with spectrum in [0, 1]",
          worst["perron"] < 1e-9 and worst["rev"] < 1e-12 and worst["spec_lo"] > -1e-10 and worst["spec_hi"] < 1 + 1e-10,
          "spectrum in [%.2e, %.6f]" % (worst["spec_lo"], worst["spec_hi"]))
    check("P3 inverse fixed point lambda phi_h = M_h^2 K phi_h, and lambda is the top eigenvalue of M_h K M_h",
          worst["fix"] < 1e-9 and worst["top"] < 1e-8, "errors %.1e, %.1e" % (worst["fix"], worst["top"]))
    check("P3 (96.2): identity and inequality", worst["id962"] < 1e-12 and worst["r962"] <= 1 + 1e-10,
          "max ||h - sqrt(h Ph)||^2/||h - Ph||^2 = %.4f" % worst["r962"])
    check("P3 modified vacuum is h Ph pi/<h, Ph>; its TV distance to h^2 pi is at most ||h - Ph||",
          worst["vac"] < 1e-12 and worst["tv_ratio"] <= 1 + 1e-10, "max TV/||h - Ph|| = %.4f" % worst["tv_ratio"])
    check("P3 tail bound for log(M_h^2/M^2), affinity E h <= 1/sqrt(2 n_ell), TV >= 1 - 1/sqrt(2 n_ell)",
          worst["tail"] <= 1e-12 and worst["aff"] <= 1e-12 and worst["tvlow"] <= 1e-12)

    # reading of the target on a soft chain
    c = path_chain(40, weak=0.002)
    w = c.top()
    d = c.dk(w, 1)
    f = median_witness(c, w)[0]
    ell = 20
    nl = c.ip(f, c.pw(2 * ell) @ f)
    h = c.pw(ell) @ f / math.sqrt(nl)
    INFO["P4_soft_chain"] = {"d1": d, "ell": ell, "n_ell": nl, "residual_(96.1)": c.ip(h - c.p @ h, h - c.p @ h),
                             "bound_(96.1)": 2 * d / ((2 * ell + 1) * nl),
                             "TV(h^2 pi, pi)": 0.5 * float(np.abs(h * h * c.pi - c.pi).sum())}
    check("P4 soft two-well chain: the witness has residual below (96.1) and TV(h^2 pi, pi) >= 1 - 1/sqrt(2 n_ell)",
          INFO["P4_soft_chain"]["residual_(96.1)"] <= INFO["P4_soft_chain"]["bound_(96.1)"] * (1 + 1e-9)
          and INFO["P4_soft_chain"]["TV(h^2 pi, pi)"] >= 1 - 1 / math.sqrt(2 * nl) - 1e-12,
          "d_1 = %.2e, residual %.2e, TV = %.3f" % (d, INFO["P4_soft_chain"]["residual_(96.1)"],
                                                    INFO["P4_soft_chain"]["TV(h^2 pi, pi)"]))


# ---------------------------------------------------------------- W: COL-97

def window(c, f, m, t1, t2):
    """Density rho_W = u(X_t1) v(X_t2)/cc of the boundary-tilted law on the window, and the law of (X_t1, X_t2)."""
    u, v = c.pw(m + t1) @ f, c.pw(m - t2) @ f
    cc = c.ip(f, c.pw(2 * m) @ f)
    joint = c.pi[:, None] * c.pw(t2 - t1)
    return u, v, cc, joint, np.outer(u, v) / cc


def tv_window(c, f, m, t1, t2):
    _, _, cc, joint, rho = window(c, f, m, t1, t2)
    return 0.5 * float(np.sum(joint * np.abs(rho - 1))), cc


def tv_src_bd(c, f, m):
    pm = c.pw(m)
    cc = c.ip(f, c.pw(2 * m) @ f)
    t3 = (c.pi[:, None] * pm)[:, :, None] * pm[None, :, :]
    return 0.5 * float(np.sum(t3 * np.abs((f * f)[None, :, None] - f[:, None, None] * f[None, None, :] / cc))), cc


def onehot(labels):
    labels = np.asarray(labels)
    return (labels[:, None] == np.arange(labels.max() + 1)[None, :]).astype(float)


def brute_force(rng):
    worst = {"c": 0.0, "dens": 0.0, "tv": 0.0, "norm": 0.0}
    for n, m in ((2, 3), (3, 2), (3, 3), (4, 2)):
        c = random_chain(rng, n)
        f = np.abs(rng.standard_normal(n)) + 0.1
        f /= math.sqrt(c.ip(f, f))
        times = list(range(-m, m + 1))
        paths = np.array(list(itertools.product(range(n), repeat=len(times))))
        mu = c.pi[paths[:, 0]]
        for i in range(len(times) - 1):
            mu = mu * c.p[paths[:, i], paths[:, i + 1]]
        fb = f[paths[:, 0]] * f[paths[:, -1]]
        cc = float(np.sum(mu * fb))
        worst["norm"] = max(worst["norm"], abs(mu.sum() - 1))
        worst["c"] = max(worst["c"], abs(cc - c.ip(f, c.pw(2 * m) @ f)))
        nubd, nusrc = mu * fb / cc, mu * f[paths[:, m]] ** 2
        worst["tv"] = max(worst["tv"], abs(0.5 * float(np.abs(nubd - nusrc).sum()) - tv_src_bd(c, f, m)[0]))
        for t1, t2 in ((-1, 1), (-m + 1, m - 1), (0, 1), (-1, 0)):
            i1, i2 = t1 + m, t2 + m
            key = np.ravel_multi_index(paths[:, i1:i2 + 1].T, (n,) * (i2 - i1 + 1))
            mw = np.bincount(key, weights=mu)
            nw = np.bincount(key, weights=nubd)
            u, v, cc2, _, _ = window(c, f, m, t1, t2)
            first = np.unravel_index(np.arange(len(mw)), (n,) * (i2 - i1 + 1))
            dens = u[first[0]] * v[first[-1]] / cc2
            worst["dens"] = max(worst["dens"], float(np.abs(nw - mw * dens).max()))
    INFO["W0_worst"] = worst
    check("W0 brute force over all paths: c, the window density u(X_t1) v(X_t2)/c and TV(nu_src, nu_bd)",
          max(worst.values()) < 1e-12, "max error %.1e" % max(worst.values()))


def col97(rng):
    brute_force(rng)

    # W1, W2: (97.1) and (97.2) with exact losses of three-time coarse observations
    worst = {"r971": 0.0, "r971b": 0.0, "aff": -1e9, "chain": -1e9, "r972": -1e9}
    cases = 0
    for trial in range(60):
        n = int(rng.integers(4, 15))
        c = lazy_chain(rng, n, 10 ** rng.uniform(-2.5, 0)) if trial % 2 else random_chain(rng, n)
        for w in random_sources(rng, c):
            if not np.all(np.isfinite(w)):
                continue
            f = median_witness(c, w)[0]
            for s in (1, 3):
                for m in (s + 2, s + 5):
                    tvsb, cc = tv_src_bd(c, f, m)
                    dm, d2m = c.dk(f, m), c.dk(f, 2 * m)
                    b1, b2 = math.sqrt(2 * dm) + d2m / 2, math.sqrt(2 * dm) + dm
                    worst["r971"] = max(worst["r971"], tvsb / b1 if b1 > 1e-14 else 0.0)
                    worst["r971b"] = max(worst["r971b"], b1 - b2)
                    t1, t2 = -1, s + 1
                    u, v = c.pw(m + t1) @ f, c.pw(m - t2) @ f
                    t3 = (c.pi[:, None] * c.pw(-t1))[:, :, None] * c.pw(t2)[None, :, :]
                    for _ in range(3):
                        parts = [onehot(rng.integers(0, int(rng.integers(1, n + 1)), n)) for _ in range(3)]
                        if rng.uniform() < 0.3:
                            parts[1] = np.eye(n)
                        agg = lambda arr: np.einsum("axb,ai,xj,bk->ijk", arr, *parts)
                        lmu = agg(t3)
                        lf = agg(t3 * f[None, :, None])
                        lsrc = agg(t3 * (f * f)[None, :, None])
                        lbd = agg(t3 * u[:, None, None] * v[None, None, :] / cc)
                        pos = lmu > 0
                        loss = 1 - float(np.sum(lf[pos] ** 2 / lmu[pos]))
                        aff = float(np.sum(np.sqrt(lsrc * lmu)))
                        tvb = 0.5 * float(np.abs(lbd - lmu).sum())
                        cases += 1
                        worst["aff"] = max(worst["aff"], aff - (c.mean(f) + math.sqrt(max(loss, 0.0))))
                        worst["chain"] = max(worst["chain"], (1 - aff - tvsb) - tvb)
                        worst["r972"] = max(worst["r972"], (1 - SQ - math.sqrt(max(loss, 0.0)) - b2) - tvb)
    INFO["W12_cases"] = cases
    INFO["W12_worst"] = worst
    check("W1 (97.1): TV(nu_src, nu_bd) <= sqrt(2 d_m) + d_2m/2 <= sqrt(2 d_m) + d_m",
          worst["r971"] <= 1 + 1e-10 and worst["r971b"] <= 1e-12, "max ratio %.4f" % worst["r971"])
    check("W2 (97.2) with the exact loss of %d coarse three-time observations" % cases,
          worst["aff"] <= 1e-10 and worst["chain"] <= 1e-10 and worst["r972"] <= 1e-10,
          "max violation %.1e" % max(worst["aff"], worst["chain"], worst["r972"]))

    # W3, W4: Lemma W (window reduction) and the one-slice affinity bound
    worst = {"upper": -1e9, "mult": -1e9, "l2": -1e9, "l2crude": -1e9, "slice": -1e9, "slice_cells": -1e9,
             "mult_use": 0.0, "dmax": 0.0, "dmin": 9.0}
    cases = 0
    for trial in range(60):
        eps = (0.003, 0.02, 0.1, 0.5)[trial % 4]
        c, cells = split_chain(rng, int(rng.integers(2, 6)), int(rng.integers(2, 5)), eps)
        dd = ratio_bound(c, cells)
        worst["dmax"], worst["dmin"] = max(worst["dmax"], dd), min(worst["dmin"], dd)
        theta = (math.exp(dd) - 1) / math.sqrt(2)
        lab = np.zeros(c.n, int)
        for i, cell in enumerate(cells):
            lab[cell] = i
        oh = onehot(lab)
        for w in random_sources(rng, c):
            if not np.all(np.isfinite(w)):
                continue
            f = median_witness(c, w)[0]
            for (m, t1, t2) in ((3, -1, 1), (4, -1, 2), (6, -1, 4), (5, -4, 4), (2, 0, 1)):
                u, v, cc, joint, rho = window(c, f, m, t1, t2)
                tvw = 0.5 * float(np.sum(joint * np.abs(rho - 1)))
                lmu = oh.T @ joint @ oh
                lbd = oh.T @ (joint * rho) @ oh
                tvg = 0.5 * float(np.abs(lbd - lmu).sum())
                up, vp = c.pw(m + t1 - 1) @ f, c.pw(m - t2 - 1) @ f
                l2 = theta * (math.sqrt(max(c.dk(up, 2), 0.0)) * math.sqrt(c.ip(v, v))
                              + math.sqrt(c.ip(u, u)) * math.sqrt(max(c.dk(vp, 2), 0.0))) / cc
                cases += 1
                worst["upper"] = max(worst["upper"], tvg - tvw)
                worst["mult"] = max(worst["mult"], (tvw - (math.exp(2 * dd) - 1) / 2) - tvg)
                worst["l2"] = max(worst["l2"], (tvw - l2) - tvg)
                worst["l2crude"] = max(worst["l2crude"], (tvw - 2 * theta / cc) - tvg)
                if dd < 0.2:
                    worst["mult_use"] = max(worst["mult_use"], 2 * (tvw - tvg) / (math.exp(2 * dd) - 1))
                for t in range(t1, t2 + 1):
                    dens = (c.pw(m + t) @ f) * (c.pw(m - t) @ f) / cc
                    tvs = 0.5 * float(np.sum(c.pi * np.abs(dens - 1)))
                    worst["slice"] = max(worst["slice"], (1 - c.mean(f) / math.sqrt(cc)) - tvs)
                    pc, nc = oh.T @ c.pi, oh.T @ (c.pi * dens)
                    worst["slice_cells"] = max(worst["slice_cells"],
                                               (1 - math.exp(dd) * c.mean(f) / math.sqrt(cc)) - 0.5 * float(np.abs(nc - pc).sum()))
    INFO["W34_cases"] = cases
    INFO["W34_worst"] = worst
    check("W3 Lemma W: TV^W - (e^(2D) - 1)/2 <= TV of the cell labels of the two end slices <= TV^W",
          worst["upper"] <= 1e-12 and worst["mult"] <= 1e-12,
          "%d cases, D in [%.3f, %.2f]; largest 2 (TV^W - TV^G)/(e^(2D) - 1) for D < 0.2: %.3f"
          % (cases, worst["dmin"], worst["dmax"], worst["mult_use"]))
    check("W3 Lemma W, L2 form: TV^W - TV^G <= theta (sqrt d_2(u') ||v|| + ||u|| sqrt d_2(v'))/c <= 2 theta/c",
          worst["l2"] <= 1e-12 and worst["l2crude"] <= 1e-12)
    check("W4 one slice inside the window: TV >= 1 - E f/sqrt(c); with its cells TV >= 1 - e^D E f/sqrt(c)",
          worst["slice"] <= 1e-12 and worst["slice_cells"] <= 1e-12)

    # W5: upper bound of Theorem W(a) for arbitrary nonnegative f
    worst = {"gen": 0.0, "cls": 0.0}
    cases = 0
    for trial in range(200):
        n = int(rng.integers(3, 16))
        c = lazy_chain(rng, n, 10 ** rng.uniform(-2, 0))
        x = c.x()
        for _ in range(4):
            f = np.abs(rng.standard_normal(n)) ** rng.uniform(0.3, 4)
            f /= math.sqrt(c.ip(f, f))
            e = c.mean(f)
            g2 = 1 - e * e
            for (m, t1, t2) in ((2, -1, 1), (5, -1, 3), (9, -1, 3), (12, -6, 6), (30, -1, 20)):
                tvw, cc = tv_window(c, f, m, t1, t2)
                el, er = x ** (m + t1), x ** (m - t2)
                bound = (e * math.sqrt(g2) * (el + er) + 2 * g2 * el * er) / (2 * cc)
                cases += 1
                if bound > 1e-14:
                    worst["gen"] = max(worst["gen"], tvw / bound)
                if e <= SQ and cc >= 0.5:
                    worst["cls"] = max(worst["cls"], tvw / ((el + er) / 2 + 2 * el * er))
    INFO["W5_worst"] = worst
    check("W5 TV^W <= [E f ||g|| (x^bL + x^bR) + 2 ||g||^2 x^(bL + bR)]/(2c) for every f >= 0",
          worst["gen"] <= 1 + 1e-9 and worst["cls"] <= 1 + 1e-9,
          "%d cases, max ratio %.4f (general), %.4f (class form)" % (cases, worst["gen"], worst["cls"]))
    check("W5 threshold arithmetic: eps + 2 eps^2 = 1/8 at eps = (sqrt 2 - 1)/4",
          abs(EPS0 + 2 * EPS0 ** 2 - 0.125) < 1e-15, "eps0 = %.6f, -log eps0 = %.4f" % (EPS0, -math.log(EPS0)))

    # W6a: search for a member of the class beating the bound of Theorem W(a)
    def class_sup(c, m, t1, t2, starts):
        al, ar = c.pw(m + t1), c.pw(m - t2)
        c2 = c.pi[:, None] * c.pw(2 * m)
        joint = c.pi[:, None] * c.pw(t2 - t1)

        def parts(z):
            f = np.abs(z)
            nf = math.sqrt(float(np.sum(c.pi * f * f)))
            if nf < 1e-12:
                return None
            f = f / nf
            cc = float(f @ c2 @ f)
            tv = 0.5 * float(np.sum(joint * np.abs(np.outer(al @ f, ar @ f) / cc - 1)))
            return f, cc, tv

        def obj(z):
            r = parts(z)
            if r is None:
                return 1.0
            f, cc, tv = r
            return -tv + 30 * (max(0.0, float(np.sum(c.pi * f)) - SQ) + max(0.0, 0.5 - cc))

        best = 0.0
        cands = []
        for mask in range(1, 2 ** c.n - 1):
            a = np.array([(mask >> i) & 1 for i in range(c.n)], bool)
            p = float(c.pi[a].sum())
            if p <= 0.5:
                wa = (a - p) / math.sqrt(p * (1 - p))
                cands.append(SQ * (1 + wa))
        for f0 in cands:
            r = parts(f0)
            if r and c.mean(r[0]) <= SQ + 1e-9 and r[1] >= 0.5 - 1e-9:
                best = max(best, r[2])
        order = np.argsort([obj(f0) for f0 in cands])[:starts]
        for i in order:
            res = optimize.minimize(obj, cands[i] + 1e-3 * rng.standard_normal(c.n), method="Nelder-Mead",
                                    options={"maxiter": 3000, "xatol": 1e-10, "fatol": 1e-13})
            r = parts(res.x)
            if r and c.mean(r[0]) <= SQ + 1e-9 and r[1] >= 0.5 - 1e-9:
                best = max(best, r[2])
        return best

    worst = 0.0
    rows = []
    for trial in range(24):
        n = int(rng.integers(3, 8))
        c = lazy_chain(rng, n, rng.uniform(0.2, 1.0))
        x = c.x()
        m, t1, t2 = ((4, -1, 2), (6, -1, 3), (3, -1, 1))[trial % 3]
        el, er = x ** (m + t1), x ** (m - t2)
        bound = (el + er) / 2 + 2 * el * er
        sup = class_sup(c, m, t1, t2, 6)
        worst = max(worst, sup / bound)
        rows.append({"n": n, "x": x, "bL": m + t1, "bR": m - t2, "sup_found": sup, "bound": bound})
    INFO["W6a_search"] = rows
    check("W6a Theorem W(a): no member of the class found above (x^bL + x^bR)/2 + 2 x^(bL + bR)",
          worst <= 1 + 1e-9, "24 chains, largest sup/bound found = %.3f" % worst)

    # W6b: Theorem W(b) and the constant 17/(196 m)
    bad = 0
    cases = 0
    margin = 9.0
    for trial in range(300):
        n = int(rng.integers(3, 14))
        c = lazy_chain(rng, n, 10 ** rng.uniform(-4, -0.5))
        m = int(rng.integers(3, 30))
        s = int(rng.integers(1, m - 1))
        t1, t2 = -1, s + 1
        if t2 >= m:
            continue
        srcs = [c.top()] + [centred(c, c.vec[:, -2:-5:-1] @ (rng.standard_normal(min(3, n - 1)) * [1, 0.2, 0.05][:min(3, n - 1)]))
                            for _ in range(2)]
        for w in srcs:
            d = c.dk(w, 1)
            f = median_witness(c, w)[0]
            cc = c.ip(f, c.pw(2 * m) @ f)
            hyp = (d < 17 / (196 * m)) or (w is srcs[0] and c.x() ** (2 * m) > 81 / 98)
            if not hyp:
                continue
            cases += 1
            for t in range(t1, t2 + 1):
                dens = (c.pw(m + t) @ f) * (c.pw(m - t) @ f) / cc
                tvs = 0.5 * float(np.sum(c.pi * np.abs(dens - 1)))
                margin = min(margin, tvs - 0.125)
                bad += tvs <= 0.125
    INFO["W6b"] = {"cases": cases, "min TV - 1/8": margin}
    check("W6b Theorem W(b): d_1(w) < 17/(196 m) or x^(2m) > 81/98 forces TV > 1/8 on every slice of the window",
          bad == 0 and cases > 100, "%d soft sources, smallest TV - 1/8 = %.4f" % (cases, margin))
    # with cells
    bad = 0
    cases = 0
    dmax = 0.0
    for trial in range(200):
        c, cells = split_chain(rng, int(rng.integers(2, 5)), int(rng.integers(2, 4)), (0.003, 0.02, 0.06)[trial % 3],
                               hold=10 ** rng.uniform(1.5, 4))
        dd = ratio_bound(c, cells)
        lab = np.zeros(c.n, int)
        for i, cell in enumerate(cells):
            lab[cell] = i
        oh = onehot(lab)
        m = int(rng.integers(3, 20))
        if c.x() ** (2 * m) <= 0.5 + (16 / 49) * math.exp(2 * dd):
            continue
        f = median_witness(c, c.top())[0]
        cc = c.ip(f, c.pw(2 * m) @ f)
        cases += 1
        dmax = max(dmax, dd)
        for t in range(-m + 1, m):
            dens = (c.pw(m + t) @ f) * (c.pw(m - t) @ f) / cc
            bad += 0.5 * float(np.abs(oh.T @ (c.pi * dens) - oh.T @ c.pi).sum()) <= 0.125
    check("W6b with cells: x^(2m) > 1/2 + (16/49) e^(2D) forces TV > 1/8 for the cell labels of any interior slice",
          bad == 0 and cases > 20, "%d slow split chains, D up to %.3f" % (cases, dmax))
    # how loose the constant is: symmetric two-state chain, exact
    rows = []
    worst2 = 0.0
    for xm in (0.05, 0.127, 0.3, 0.6, 0.909):
        x, m = xm ** (1 / 8), 8
        c = block_chain([0.5, 0.5], [[0], [1]], 1 - x)
        f = np.array([math.sqrt(2), 0.0])
        cc = c.ip(f, c.pw(2 * m) @ f)
        tv0 = 0.5 * float(np.sum(c.pi * np.abs((c.pw(m) @ f) ** 2 / cc - 1)))
        worst2 = max(worst2, abs(tv0 - xm / (1 + xm * xm)))
        for b in (1, 3):
            tvw = tv_window(c, f, m, -1, m - b)[0]
            worst2 = max(worst2, abs(0.5 * float(np.sum(c.pi * np.abs((c.pw(b) @ f) * (c.pw(2 * m - b) @ f) / cc - 1)))
                                     - 0.5 * (x ** b + x ** (2 * m - b)) / (1 + x ** (2 * m))))
        rows.append({"x^m": xm, "TV_centre_slice": tv0, "bound_1-Ef/sqrt(c)": 1 - SQ / math.sqrt(cc)})
    INFO["W6b_two_state_exact"] = rows
    check("W6b symmetric two-state chain: TV of the centre slice is x^m/(1 + x^(2m)), of the slice at distance b from "
          "the boundary (x^b + x^(2m-b))/(2(1 + x^(2m)))", worst2 < 1e-12,
          "TV = 1/8 at x^m = 0.127, where the general bound 1 - E f/sqrt(c) gives %.4f" % rows[1]["bound_1-Ef/sqrt(c)"])

    # W7: a rare metastable state of intermediate lifetime is not seen by the criterion
    def two_state_sup(p, x, m, t1, t2):
        c = block_chain([p, 1 - p], [[0], [1]], 1 - x)
        best, arg = 0.0, None
        for alpha in np.concatenate([np.linspace(0, 1 / math.sqrt(p), 40001)]):
            rest = 1 - p * alpha * alpha
            if rest < 0:
                continue
            f = np.array([alpha, math.sqrt(rest / (1 - p))])
            if c.mean(f) > SQ + 1e-12:
                continue
            tv, cc = tv_window(c, f, m, t1, t2)
            if cc >= 0.5 and tv > best:
                best, arg = tv, f
        return best, arg

    rows = []
    for p in (0.005, 0.01, 0.0159, 0.05, 0.5):
        m, t1, t2 = 40, -1, 39
        sup, arg = two_state_sup(p, 0.9, m, t1, t2)
        rows.append({"p": p, "x^b": 0.9, "x^(2m)": 0.9 ** 80, "sup_TV": sup, "x^b sqrt(p(1-p))": 0.9 * math.sqrt(p * (1 - p))})
    INFO["W7_two_state"] = rows
    check("W7 two-state chain, x^b = 0.9 (gamma b = 0.105), x^(2m) = 2e-4: the criterion holds for p <= 0.01",
          rows[0]["sup_TV"] < 0.125 and rows[1]["sup_TV"] < 0.125 and rows[3]["sup_TV"] > 0.125 and rows[4]["sup_TV"] > 0.125,
          "sup TV = %.4f (p = 0.005), %.4f (0.01), %.4f (0.05), %.4f (0.5)"
          % (rows[0]["sup_TV"], rows[1]["sup_TV"], rows[3]["sup_TV"], rows[4]["sup_TV"]))
    check("W7 in that regime sup TV = x^b sqrt(p(1-p)) to 1e-3",
          all(abs(r["sup_TV"] - r["x^b sqrt(p(1-p))"]) < 1e-3 for r in rows),
          "largest difference %.1e" % max(abs(r["sup_TV"] - r["x^b sqrt(p(1-p))"]) for r in rows))
    # the same with internal states in the wells (search over the class)
    pi = np.array([0.004, 0.006, 0.3, 0.3, 0.39])
    c = block_chain(pi, [[0, 1], [2, 3, 4]], 0.1)
    sup = 0.0
    al, ar = c.pw(39), c.pw(1)
    joint = c.pi[:, None] * c.pw(40)
    c2 = c.pi[:, None] * c.pw(80)

    def obj(z):
        f = np.abs(z)
        f = f / math.sqrt(c.ip(f, f))
        cc = float(f @ c2 @ f)
        tv = 0.5 * float(np.sum(joint * np.abs(np.outer(al @ f, ar @ f) / cc - 1)))
        return -tv + 30 * (max(0.0, c.mean(f) - SQ) + max(0.0, 0.5 - cc))

    for _ in range(40):
        a = rng.uniform(size=5) < 0.5
        p = float(c.pi[a].sum())
        if not 0 < p <= 0.5:
            continue
        z0 = SQ * (1 + (a - p) / math.sqrt(p * (1 - p))) + 1e-3 * rng.standard_normal(5)
        res = optimize.minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-13})
        sup = max(sup, -res.fun)
    INFO["W7_block_sup"] = sup
    check("W7 block chain with a well of mass 0.01 and internal states: the search stays below 1/8",
          sup < 0.125, "sup found %.4f, x^b sqrt(p(1-p)) = %.4f" % (sup, 0.9 * math.sqrt(0.0099)))

    # W8: balanced sets: flip probability and persistence forms
    worst = {"c_id": 0.0, "flip": -1e9, "pers": -1e9}
    for n in (6, 10, 16):
        for weak in (None, 0.2, 0.01):
            c = path_chain(n, weak)
            a = np.arange(n) < n // 2
            f = math.sqrt(2) * a
            sgn = 2.0 * a - 1
            for (m, t1, t2) in ((3, -1, 1), (6, -1, 4), (12, -1, 5), (25, -1, 20)):
                u, v, cc, joint, rho = window(c, f, m, t1, t2)
                tvw = 0.5 * float(np.sum(joint * np.abs(rho - 1)))
                flip = 0.5 * (1 - c.ip(sgn, c.pw(2 * m) @ sgn))
                worst["c_id"] = max(worst["c_id"], abs(cc - (1 - flip)))
                tv0 = 0.5 * float(np.sum(c.pi * np.abs((c.pw(m) @ f) ** 2 / cc - 1)))
                worst["flip"] = max(worst["flip"], (1 - 1 / math.sqrt(2 * (1 - flip))) - tv0)
                pers = float(np.sum(joint * rho * a[None, :]))
                direct = float(np.sum((c.pi[a][:, None] * c.pw(m + t2)[np.ix_(a, a)])[:, :, None]
                                      * c.pw(m - t2)[np.ix_(a, a)][None, :, :])) / float(np.sum(c.pi[a][:, None] * c.pw(2 * m)[np.ix_(a, a)]))
                worst["pers"] = max(worst["pers"], (pers - 0.5) - tvw, abs(pers - direct))
    INFO["W8_worst"] = worst
    check("W8 balanced set A: c = 1 - (flip probability at lag 2m), TV >= 1 - 1/sqrt(2(1 - flip)), "
          "TV^W >= P(X_t2 in A | X_-m, X_m in A) - 1/2", worst["c_id"] < 1e-12 and worst["flip"] <= 1e-12 and worst["pers"] <= 1e-12)


# ---------------------------------------------------------------- Gaussian chain

def gauss_tv(rho, m, t1, t2, nodes=700):
    """TV^W for the stationary Gaussian AR(1) chain with correlation rho and f = sqrt 2 1(x > 0).

    Gauss-Legendre on [-9, 9]^2 in (X_t1, innovation of X_t2); the integrand has a kink, hence the many nodes."""
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xs = 9 * xg
    ws = 9 * wg * np.exp(-xs * xs / 2) / math.sqrt(2 * math.pi)
    rl, rr, rw = rho ** (m + t1), rho ** (m - t2), rho ** (t2 - t1)
    pf = lambda r, x: math.sqrt(2) * special.ndtr(r * x / math.sqrt(1 - r * r))
    cc = 0.5 + math.asin(rho ** (2 * m)) / math.pi
    x1 = xs[:, None]
    x2 = rw * xs[:, None] + math.sqrt(1 - rw * rw) * xs[None, :]
    dens = pf(rl, x1) * pf(rr, x2) / cc
    return 0.5 * float(np.sum(ws[:, None] * ws[None, :] * np.abs(dens - 1))), cc


def gaussian(rng):
    worst = 0.0
    for rb in (0.1, 0.3, math.sin(math.pi / 8), 0.6, 0.9):
        rho = rb ** (1 / 3)
        tv, _ = gauss_tv(rho, 400, -1, 397)                  # b = 3, long slab
        worst = max(worst, abs(tv - math.asin(rb) / math.pi))
    check("W9 Gaussian chain, long slab: TV^W = arcsin(rho_b)/pi for f = sqrt 2 1(x > 0); 1/8 at rho_b = sin(pi/8)",
          worst < 2e-4, "max error %.1e; threshold gamma b = %.4f" % (worst, -math.log(math.sin(math.pi / 8))))
    rows = []
    worst_a = 0.0
    for b, s in ((1, 1), (1, 5), (1, 50), (3, 3), (5, 5), (20, 5), (5, 50)):
        m = b + s + 1
        g = lambda lr: gauss_tv(math.exp(-math.exp(lr)), m, -1, s + 1)[0] - 0.125
        lr = optimize.brentq(g, math.log(1e-4), math.log(5.0), xtol=1e-6)
        gam = math.exp(lr)
        rows.append({"b": b, "s": s, "m": m, "gamma_b_at_TV=1/8": gam * b, "gamma_m": gam * m})
        for gg in (0.02, 0.1, 0.5, 1.5):
            rho = math.exp(-gg)
            tv, cc = gauss_tv(rho, m, -1, s + 1)
            el, er = rho ** (m - 1), rho ** b
            worst_a = max(worst_a, tv / ((SQ * SQ * (el + er) + 2 * 0.5 * el * er) / (2 * cc)))
    INFO["W9_gaussian_thresholds"] = rows
    check("W9 Gaussian chain: Theorem W(a) bound holds; the witness fails exactly below the tabulated gamma b",
          worst_a <= 1 + 1e-6 and all(0.3 < r["gamma_b_at_TV=1/8"] < -math.log(EPS0) + 1e-9 for r in rows),
          "gamma b at TV = 1/8: " + ", ".join("%.3f (b=%d,s=%d)" % (r["gamma_b_at_TV=1/8"], r["b"], r["s"]) for r in rows))


# ---------------------------------------------------------------- Z: SU(2) Wilson on a circle of N links (d = 2)

def chi(j2, th):
    """Character of spin j = j2/2 at class angle th (eigenvalues exp(+-i th/2))."""
    return np.sin((j2 + 1) * th / 2) / np.sin(th / 2)


def cj(j2, beta):
    return special.ive(j2 + 1, beta) / special.ive(1, beta)


def wilson2d(rng):
    xg, wg = np.polynomial.legendre.leggauss(400)
    th = np.pi * (xg + 1)
    haar = wg * np.pi * np.sin(th / 2) ** 2 / np.pi
    worst = 0.0
    for beta in (0.5, 2.5, 10.0):
        for j2 in range(0, 6):
            for t0 in (0.3, 1.1, 2.0, 3.0, 5.5):
                cc_, ss_ = math.cos(t0 / 2) * np.cos(th / 2), math.sin(t0 / 2) * np.sin(th / 2)
                kern = np.exp(beta * cc_) * np.sinh(beta * ss_) / (beta * ss_)
                lhs = float(np.sum(haar * kern * chi(j2, th)))
                rhs = 2 * special.iv(j2 + 1, beta) / beta * float(chi(j2, np.array([t0]))[0])
                worst = max(worst, abs(lhs - rhs) / (2 * special.iv(1, beta) / beta))
    check("Z1 one link: the gauge-averaged kernel e^(beta cc') sinh(beta ss')/(beta ss') has eigenvalues 2 I_(2j+1)(beta)/beta "
          "on chi_j", worst < 1e-10, "max relative error %.1e" % worst)
    # two links: Monte Carlo over the two temporal links
    beta, nmc = 1.5, 1000000
    u = [q.qunit(rng) for _ in range(4)]                     # U1, U2, U1', U2'
    g1, g2 = q.qunit(rng, nmc), q.qunit(rng, nmc)
    pl1 = q.qmul(q.qmul(q.qmul(u[0], g2), q.qconj(u[2])), q.qconj(g1))[:, 0]
    pl2 = q.qmul(q.qmul(q.qmul(u[1], g1), q.qconj(u[3])), q.qconj(g2))[:, 0]
    vals = np.exp(beta * (pl1 + pl2))
    mc, se = float(vals.mean()), float(vals.std() / math.sqrt(nmc))
    ang = lambda a: 2 * math.acos(max(-1.0, min(1.0, a[0])))
    h, hp = ang(q.qmul(u[0], u[1])), ang(q.qmul(u[2], u[3]))
    exact = sum((2 * special.iv(j2 + 1, beta) / beta) ** 2 * float(chi(j2, np.array([h]))[0]) * float(chi(j2, np.array([hp]))[0])
                for j2 in range(0, 40))
    INFO["Z1b"] = {"mc": mc, "se": se, "exact": exact}
    check("Z1b two links: Monte Carlo of the two-plaquette kernel agrees with sum_j a_j^2 chi_j(H) chi_j(H')",
          abs(mc - exact) < 4 * se + 1e-4, "MC %.5f +- %.5f, character sum %.5f" % (mc, se, exact))

    # holonomy chain: f = sqrt 2 1(tr H > 0)
    xg, wg = np.polynomial.legendre.leggauss(160)
    th = np.concatenate([np.pi * (xg + 1) / 2, np.pi + np.pi * (xg + 1) / 2])
    hw = np.concatenate([wg, wg]) * (np.pi / 2) * np.sin(th / 2) ** 2 / np.pi
    kmax = 500
    ks = np.arange(1, kmax + 1)
    fk = math.sqrt(2) / math.pi * (-1.0) ** (ks + 1) * ks / (ks ** 2 - 0.25)          # coefficients on chi_(k - 1/2)
    chis_half = np.array([chi(2 * k - 1, th) for k in ks])                            # (kmax, grid)
    check("Z2 quadrature and character coefficients of f: sum f_j^2 = 1, Haar weights sum to 1",
          abs(0.5 + float(np.sum(fk ** 2)) - 1) < 2e-3 and abs(hw.sum() - 1) < 1e-12,
          "sum f_j^2 = %.5f (tail of a 1/k^2 series), sum of weights - 1 = %.1e" % (0.5 + float(np.sum(fk ** 2)), hw.sum() - 1))

    def pf(beta, n, k):
        ck = cj(2 * ks - 1, beta) ** (n * k)
        return SQ + (ck * fk) @ chis_half

    def kernel(beta, n, k):
        j2s = np.arange(0, 2 * kmax)
        ck = cj(j2s, beta) ** (n * k)
        keep = ck > 1e-18
        cm = np.array([chi(j2, th) for j2 in j2s[keep]])
        return (cm * ck[keep][:, None]).T @ cm

    def tvw(beta, n, b, s):
        m = b + s + 1
        u, v = pf(beta, n, m - 1), pf(beta, n, b)
        cc = 0.5 + float(np.sum(cj(2 * ks - 1, beta) ** (2 * m * n) * fk ** 2))
        joint = hw[:, None] * hw[None, :] * kernel(beta, n, s + 2)
        return 0.5 * float(np.sum(joint * np.abs(np.outer(u, v) / cc - 1))), cc, float(joint.sum())

    rows = []
    norm_err = 0.0
    ok_a = True
    for n in (1, 4, 8):
        for beta in (2.5, 10.0, 40.0, 160.0):
            x = float(cj(1, beta)) ** n
            gam = -math.log(x)
            tv1, cc, tot = tvw(beta, n, 1, 5)
            norm_err = max(norm_err, abs(tot - 1))
            bstar = 1
            while tvw(beta, n, bstar, 5)[0] > 0.125:
                bstar += 1
            ok_a &= bstar <= math.ceil(-math.log(EPS0) / gam)
            nb = max(1, math.ceil(2.0 / gam))
            rows.append({"N": n, "beta": beta, "x": x, "gamma": gam, "3N/(2 beta)": 1.5 * n / beta, "TV_b=1": tv1,
                         "b_star": bstar, "b_star*gamma": bstar * gam, "TV at b = ceil(2/gamma)": tvw(beta, n, nb, 5)[0]})
    INFO["Z2_table"] = rows
    check("Z2 kernel quadrature is normalised", norm_err < 1e-6, "max |total mass - 1| = %.1e" % norm_err)
    sel = {(r["N"], r["beta"]): r for r in rows}
    check("Z2 one lattice step of buffer: the criterion fails at weak coupling although gamma > 0 "
          "(TV > 1/8 for N = 4, beta = 40 and 160; N = 1, beta >= 10)",
          sel[(4, 40.0)]["TV_b=1"] > 0.125 and sel[(4, 160.0)]["TV_b=1"] > 0.125 and sel[(1, 10.0)]["TV_b=1"] > 0.125,
          "TV = %.3f, %.3f, %.3f" % (sel[(4, 40.0)]["TV_b=1"], sel[(4, 160.0)]["TV_b=1"], sel[(1, 10.0)]["TV_b=1"]))
    check("Z2 buffer needed by this witness: b* <= ceil(2.268/gamma) (Theorem W(a)); at b = ceil(2/gamma) TV < 1/8",
          ok_a and all(r["TV at b = ceil(2/gamma)"] < 0.125 for r in rows),
          "b* gamma between %.2f and %.2f" % (min(r["b_star*gamma"] for r in rows), max(r["b_star*gamma"] for r in rows)))
    check("Z2 gamma = -N log(I_2/I_1) -> 3N/(2 beta): the buffer in lattice steps grows like beta/N",
          all(abs(r["gamma"] / r["3N/(2 beta)"] - 1) < 0.05 for r in rows if r["beta"] >= 40))


# ---------------------------------------------------------------- T: COL-98

def twisted_laplacian(n, r1, r2):
    """Adjoint Laplacian on the n x n torus; crossing the seam in direction mu inserts the rotation r_mu."""
    dim = 3 * n * n
    lap = np.zeros((dim, dim))
    eye = np.eye(3)
    for x in range(n):
        for y in range(n):
            i = x * n + y
            for (j, rot) in (((x + 1) % n * n + y, r1 if x == n - 1 else eye), (x * n + (y + 1) % n, r2 if y == n - 1 else eye)):
                si, sj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
                lap[si, si] += eye
                lap[sj, sj] += eye
                lap[si, sj] -= rot
                lap[sj, si] -= rot.T
    return lap


def col98():
    ai, aj = q.ad3(np.array([0.0, 1, 0, 0])), q.ad3(np.array([0.0, 0, 1, 0]))
    fixed = np.linalg.svd(np.vstack([ai - np.eye(3), aj - np.eye(3)]), compute_uv=False)[-1]
    check("T1 Ad(i) = diag(1,-1,-1), Ad(j) = diag(-1,1,-1): they commute and have no common fixed vector",
          np.allclose(ai, np.diag([1, -1, -1])) and np.allclose(aj, np.diag([-1, 1, -1])) and np.allclose(ai @ aj, aj @ ai)
          and fixed > 1.9, "smallest singular value of [Ad(i) - 1; Ad(j) - 1] = %.3f" % fixed)
    worst, worst_spec = 0.0, 0.0
    for n in range(2, 9):
        ev = np.linalg.eigvalsh(twisted_laplacian(n, ai, aj))
        worst = max(worst, abs(ev[0] - 4 * math.sin(math.pi / (2 * n)) ** 2))
        per = 2 * np.pi * np.arange(n) / n
        anti = (2 * np.arange(n) + 1) * np.pi / n
        s2 = lambda p: 4 * np.sin(p / 2) ** 2
        spec = np.sort(np.concatenate([(s2(a)[:, None] + s2(b)[None, :]).ravel()
                                       for a, b in ((per, anti), (anti, per), (anti, anti))]))
        worst_spec = max(worst_spec, float(np.abs(np.sort(ev) - spec).max()))
    check("T2 twisted adjoint Laplacian: spectrum from (anti)periodic momenta, bottom 4 sin^2(pi/(2N)) for N = 2..8",
          worst < 1e-10 and worst_spec < 1e-9, "max errors %.1e, %.1e" % (worst, worst_spec))
    ok = True
    for n in (2, 3, 5, 10, 100, 10 ** 4, 10 ** 6):
        lam = 4 * math.sin(math.pi / (2 * n)) ** 2
        om = 2 * math.asinh(math.sin(math.pi / (2 * n)))
        ok &= abs(2 * math.cosh(om) - 2 - lam) < 1e-12 and lam >= 4 / n ** 2 and n * om < math.pi
    check("T3 2 cosh(omega_0) = 2 + lambda, lambda >= 4/N^2, N omega_0 increases to pi",
          ok and abs(10 ** 6 * 2 * math.asinh(math.sin(math.pi / (2 * 10 ** 6))) - math.pi) < 1e-9)
    ev = np.linalg.eigvalsh(twisted_laplacian(6, q.ad3(q.qexp(np.array([0.7, 0, 0]))), q.ad3(q.qexp(np.array([-1.9, 0, 0])))))
    check("T4 periodic torus with commuting holonomies: the common axis gives a zero mode",
          abs(ev[0]) < 1e-12 and ev[1] > 1e-3, "two lowest eigenvalues %.1e, %.4f" % (ev[0], ev[1]))


def main():
    rng = np.random.default_rng(20261206)
    col96(rng)
    col97(rng)
    gaussian(rng)
    wilson2d(rng)
    col98()
    return q.finish("check_col96_98.py",
                    "Exact finite chains, brute-force path sums, a Gaussian chain by quadrature and the exactly solvable "
                    "d = 2 Wilson circle. Tests the algebra of COL-96-98 and the audit's Lemma W and Theorem W. No Wilson "
                    "simulation in d = 4; nothing here proves or refutes a mass gap.")


if __name__ == "__main__":
    sys.exit(main())
