#!/usr/bin/env python3
"""check_col63_64.py -- independent attempt to falsify COL-63 and COL-64 (packet
observed-frame-label-semigroup-1205 of the chat branch, with its dependency F381.1) and numerical support
for Lemma B of AUDIT-COL63-64.md (universal tail of the observed three-loop frame).

Written from the statements only; it shares no code with the packets' check.mjs.  Deterministic statements
are tested on the actual cubic tori (sides 4, 5, 6) and on exact finite models; probabilistic statements are
tested by quadrature where a closed form exists and otherwise by Monte Carlo under the exact conditional law
of the packet (given S the observed q_e are independent Gaussians with mean sqrt(t) S_e and unit covariance).
Nothing here is a Wilson simulation and nothing here proves a mass gap.

Run:  python3 -B check_col63_64.py      (about two minutes; exit status 1 if any check fails)
Output: check_col63_64.json next to this file and a table on stdout.
"""
import itertools
import json
import math
import os
import sys
import time

import numpy as np
from scipy import integrate, special, stats

RNG = np.random.default_rng(2026120563)
CHECKS = []
INFO = {}
BETA_REF = 2.299188            # coupling used as reference point elsewhere in this packet
A_LEMMA_B = 27.0 / 8.0         # Lemma B: Pr(lambda_v <= u | S) <= (27/8) u^2 for all t > 0 and all S


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": str(detail)})
    print("%-4s %s%s" % ("PASS" if ok else "FAIL", name, ("   [" + str(detail) + "]") if detail else ""))
    sys.stdout.flush()


# ----------------------------------------------------------------------------- quaternions
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
                     a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                     a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
                     a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0], axis=-1)


def qconj(a):
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def rot_matrix(h):
    """3x3 matrix of xi -> h xi h^-1 for a unit quaternion h (acting on imaginary quaternions)."""
    w, x, y, z = h
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


E_IM = np.array([[0.0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])   # imaginary units as quaternions

# the three loops of F381-01 as step lists (direction index 0,1,2 with sign)
LOOP_STEPS = [[(0, +1), (1, +1), (0, -1), (1, -1)],
              [(1, -1), (2, +1), (1, +1), (2, -1)],
              [(2, -1), (0, -1), (2, +1), (0, +1)]]
PRIVATE_STEP = [2, 1, 1]        # third, second, second step


# ----------------------------------------------------------------------------- torus geometry
class Torus:
    def __init__(self, dims):
        self.dims = tuple(dims)
        self.nv = int(np.prod(dims))
        self.ne = 3 * self.nv

    def vid(self, x):
        l1, l2, l3 = self.dims
        return ((x[0] % l1) * l2 + (x[1] % l2)) * l3 + (x[2] % l3)

    def coords(self, v):
        l1, l2, l3 = self.dims
        return (v // (l2 * l3), (v // l3) % l2, v % l3)

    def shift(self, x, d, s):
        y = list(x)
        y[d] += s
        return tuple(y)

    def edge(self, x, d):
        return 3 * self.vid(x) + d

    def loop(self, v, i):
        """list of (edge index, sign) along loop i based at vertex v; sign -1 = edge traversed backwards."""
        x = self.coords(v)
        out = []
        for d, s in LOOP_STEPS[i]:
            if s > 0:
                out.append((self.edge(x, d), +1))
                x = self.shift(x, d, +1)
            else:
                x = self.shift(x, d, -1)
                out.append((self.edge(x, d), -1))
        assert self.vid(x) == v
        return out

    def plaquette_edges(self, x, d1, d2):
        return frozenset([self.edge(x, d1), self.edge(self.shift(x, d1, 1), d2),
                          self.edge(self.shift(x, d2, 1), d1), self.edge(x, d2)])

    def endpoints(self, e):
        v, d = divmod(e, 3)
        return v, self.vid(self.shift(self.coords(v), d, 1))


def g1_geometry():
    for dims in [(4, 4, 4), (4, 5, 6), (5, 5, 5), (6, 6, 6)]:
        tor = Torus(dims)
        ok_distinct = ok_private = ok_plaq = ok_disjoint_plaq = True
        mult = np.zeros(tor.ne, dtype=int)
        plaq_count = {}
        plaq_of_edge = {}
        for v in range(tor.nv):
            x = tor.coords(v)
            for d1, d2 in [(0, 1), (1, 2), (0, 2)]:
                p = tor.plaquette_edges(x, d1, d2)
                plaq_count[p] = 0
                for e in p:
                    plaq_of_edge.setdefault(e, set()).add(p)
        for v in range(tor.nv):
            x = tor.coords(v)
            loops = [tor.loop(v, i) for i in range(3)]
            edges = [e for lp in loops for e, _ in lp]
            ok_distinct &= len(set(edges)) == 12
            for e in edges:
                mult[e] += 1
            priv = [loops[i][PRIVATE_STEP[i]][0] for i in range(3)]
            stated = [tor.edge(tor.shift(x, 1, 1), 0),
                      tor.edge(tor.shift(x, 1, -1), 2),
                      tor.edge(tor.shift(tor.shift(x, 0, -1), 2, -1), 0)]
            ok_private &= priv == stated
            expected = [tor.plaquette_edges(x, 0, 1),
                        tor.plaquette_edges(tor.shift(x, 1, -1), 1, 2),
                        tor.plaquette_edges(tor.shift(tor.shift(x, 0, -1), 2, -1), 0, 2)]
            for i in range(3):
                p = frozenset(e for e, _ in loops[i])
                ok_plaq &= p == expected[i]
                plaq_count[p] = plaq_count.get(p, 0) + 1
            for i, j in itertools.combinations(range(3), 2):
                ok_disjoint_plaq &= not (plaq_of_edge[priv[i]] & plaq_of_edge[priv[j]])
        check("G1 %s: twelve distinct edges at every vertex" % (dims,), ok_distinct)
        check("G1 %s: private edges are the stated ones and pairwise share no plaquette" % (dims,),
              ok_private and ok_disjoint_plaq)
        check("G1 %s: the 3|V| loops are the spatial plaquettes, each exactly once" % (dims,),
              ok_plaq and len(plaq_count) == 3 * tor.nv and set(plaq_count.values()) == {1})
        check("G1 %s: every edge lies on exactly four of the loops" % (dims,),
              int(mult.min()) == 4 and int(mult.max()) == 4, "min %d max %d" % (mult.min(), mult.max()))


def d_matrix(tor, q):
    """D_q : (imaginary quaternion at each vertex) -> (quaternion at each edge), (D xi)_e = xi_v q_e - q_e xi_u."""
    d = np.zeros((4 * tor.ne, 3 * tor.nv))
    for e in range(tor.ne):
        v, u = tor.endpoints(e)
        for a in range(3):
            d[4 * e:4 * e + 4, 3 * v + a] += qmul(E_IM[a], q[e])
            d[4 * e:4 * e + 4, 3 * u + a] -= qmul(q[e], E_IM[a])
    return d


def loop_data(tor, q, v, i):
    lp = tor.loop(v, i)
    h = np.array([1.0, 0, 0, 0])
    inv_r2 = 0.0
    for e, s in lp:
        r = np.linalg.norm(q[e])
        u = q[e] / r
        h = qmul(h, u if s > 0 else qconj(u))
        inv_r2 += 1.0 / (r * r)
    return h, 1.0 / inv_r2


def l_matrix(tor, q, v):
    lv = np.zeros((3, 3))
    for i in range(3):
        h, g = loop_data(tor, q, v, i)
        m = np.eye(3) - rot_matrix(h)
        lv += g * m.T @ m
    return lv


def random_field(tor, kind):
    n = tor.ne
    if kind == "gauss":
        return RNG.normal(size=(n, 4))
    if kind == "shifted":
        mu = RNG.normal(size=(n, 4))
        mu *= (2.0 * math.sqrt(8.0) / np.linalg.norm(mu, axis=1))[:, None]
        return mu + RNG.normal(size=(n, 4))
    if kind == "wild radii":
        q = RNG.normal(size=(n, 4))
        q /= np.linalg.norm(q, axis=1)[:, None]
        return q * np.exp(RNG.uniform(math.log(1e-3), math.log(1e3), size=n))[:, None]
    if kind == "near flat":
        q = np.tile(np.array([1.0, 0, 0, 0]), (n, 1)) + 0.05 * RNG.normal(size=(n, 4))
        return q * np.exp(RNG.uniform(-1, 1, size=n))[:, None]
    if kind == "abelian":
        th = RNG.uniform(0, 2 * math.pi, size=n)
        q = np.zeros((n, 4))
        q[:, 0], q[:, 1] = np.cos(th), np.sin(th)
        return q * np.exp(RNG.uniform(-1, 1, size=n))[:, None]
    raise ValueError(kind)


def g2_frame_inequality():
    tor = Torus((4, 4, 4))
    worst = {}
    ok_tel = True
    worst_cauchy = 0.0
    worst_ident = 0.0
    for kind in ["gauss", "shifted", "wild radii", "near flat", "abelian"]:
        rel = []
        for _ in range(3):
            q = random_field(tor, kind)
            d = d_matrix(tor, q)
            f = d.T @ d
            lam_blocks = np.zeros_like(f)
            lam_min = np.zeros(tor.nv)
            for v in range(tor.nv):
                lv = l_matrix(tor, q, v)
                lam_blocks[3 * v:3 * v + 3, 3 * v:3 * v + 3] = lv
                lam_min[v] = np.linalg.eigvalsh(lv)[0]
                # identity L_v = 4 sum g_i (|b_i|^2 - b_i b_i^T), b_i = Im H_i
                alt = np.zeros((3, 3))
                for i in range(3):
                    h, g = loop_data(tor, q, v, i)
                    b = h[1:]
                    alt += 4 * g * (b @ b * np.eye(3) - np.outer(b, b))
                worst_ident = max(worst_ident, float(np.abs(alt - lv).max() / max(1e-300, np.abs(lv).max())))
            gap = np.linalg.eigvalsh(f - 0.25 * lam_blocks)[0]
            scale = np.linalg.eigvalsh(f)[-1]
            rel.append(gap / scale)
            # second inequality: (1/4) diag L_v >= (1/4) diag lambda_v, and lambda_min(F) >= min_v lambda_v / 4
            assert np.linalg.eigvalsh(f)[0] >= 0.25 * lam_min.min() - 1e-9 * scale
            # telescoping and weighted Cauchy on a few loops with a random gauge vector
            xi = RNG.normal(size=(tor.nv, 3))
            res = (d @ xi.reshape(-1)).reshape(tor.ne, 4)
            for v in RNG.integers(0, tor.nv, size=6):
                for i in range(3):
                    h, g = loop_data(tor, q, v, i)
                    lhs = (np.eye(3) - rot_matrix(h)) @ xi[v]
                    edge_energy = sum(float(res[e] @ res[e]) for e, _ in tor.loop(v, i))
                    worst_cauchy = max(worst_cauchy, g * float(lhs @ lhs) / edge_energy)
                    # telescoping: transported unit residuals sum to (I - Ad H) xi_v
                    acc = np.zeros(3)
                    hol = np.array([1.0, 0, 0, 0])
                    x = v
                    for e, s in tor.loop(v, i):
                        a, b = tor.endpoints(e)
                        nxt = b if s > 0 else a
                        u = q[e] / np.linalg.norm(q[e])
                        step = u if s > 0 else qconj(u)
                        acc += rot_matrix(hol) @ (xi[x] - rot_matrix(step) @ xi[nxt])
                        hol = qmul(hol, step)
                        x = nxt
                    ok_tel &= np.allclose(acc, lhs, atol=1e-9 * (1 + np.abs(lhs).max()))
        worst[kind] = min(rel)
    INFO["frame_inequality_min_relative_eigenvalue"] = worst
    check("G2 4^3 torus: F_q - (1/4) diag L_v is positive semidefinite (five families, unbounded radii)",
          min(worst.values()) > -1e-10, "min eigenvalue / ||F|| = %.2e" % min(worst.values()))
    check("G2 telescoping of transported residuals equals (I - Ad H) xi_v", ok_tel)
    check("G2 weighted Cauchy: g_i |(I - Ad H_i) xi_v|^2 <= sum of the loop's edge energies",
          worst_cauchy <= 1 + 1e-9, "max ratio %.6f" % worst_cauchy)
    check("G3 identity L_v = 4 sum_i g_i (|b_i|^2 I - b_i b_i^T), b_i = Im H_i", worst_ident < 1e-9,
          "max relative deviation %.1e" % worst_ident)
    # counter-controls: flat field has three exact zero modes and all lambda_v = 0; abelian field keeps one
    q = np.tile(np.array([1.0, 0, 0, 0]), (tor.ne, 1)) * np.exp(RNG.uniform(-1, 1, size=tor.ne))[:, None]
    f = d_matrix(tor, q)
    ev = np.linalg.eigvalsh(f.T @ f)
    lam = max(np.linalg.eigvalsh(l_matrix(tor, q, v))[-1] for v in range(tor.nv))
    check("G2 control: flat field has L_v = 0 and exactly three zero modes of F_q",
          lam < 1e-12 and ev[2] < 1e-9 * ev[-1] and ev[3] > 1e-6 * ev[-1])
    q = random_field(tor, "abelian")
    f = d_matrix(tor, q)
    ev = np.linalg.eigvalsh(f.T @ f)
    lam0 = max(np.linalg.eigvalsh(l_matrix(tor, q, v))[0] for v in range(tor.nv))
    check("G2 control: abelian field has lambda_v = 0 at every vertex and one zero mode of F_q",
          lam0 < 1e-10 and ev[0] < 1e-9 * ev[-1] and ev[1] > 1e-8 * ev[-1])


# ----------------------------------------------------------------------------- COL-63 scalar inputs
def m2(kappa):
    """sup density (w.r.t. the uniform law on S^2) of Ad(U) a when U is von Mises-Fisher(kappa) on S^3."""
    kappa = np.asarray(kappa, dtype=float)
    small = kappa < 1e-6
    k = np.where(small, 1.0, kappa)
    val = k * special.ive(0, k) / (2 * special.ive(1, k))
    return np.where(small, 1.0 + kappa * kappa / 8, val)


def m3(kappa):
    """sup density (w.r.t. Haar on S^3) of von Mises-Fisher(kappa)."""
    kappa = np.asarray(kappa, dtype=float)
    small = kappa < 1e-6
    k = np.where(small, 1.0, kappa)
    return np.where(small, 1.0 + kappa, k / (2 * special.ive(1, k)))


def e_inv_r2(m):
    m = np.asarray(m, dtype=float)
    x = m * m / 2
    return np.where(x < 1e-8, 0.5 - x / 4, -np.expm1(-x) / np.where(x < 1e-8, 1.0, 2 * x))


def e_inv_r(m):
    """E 1/|mu+G| in R^4, |mu| = m:  pi^-1/2 int_0^1/2 sqrt((1-2v)/v) exp(-m^2 v) dv."""
    f = lambda s: 2.0 * math.sqrt(1 - 2 * s * s) * math.exp(-m * m * s * s)       # v = s^2
    return integrate.quad(f, 0, math.sqrt(0.5), epsabs=1e-13, epsrel=1e-12)[0] / math.sqrt(math.pi)


def radial_pdf(r, m):
    """density of r = |mu+G| in R^4 with |mu| = m."""
    if m < 1e-9:
        return 0.5 * r ** 3 * np.exp(-r * r / 2)
    return (r * r / m) * np.exp(-(r - m) ** 2 / 2) * special.ive(1, r * m)


def packet_constants(t):
    m0 = 24 * math.exp(0.5)
    mm = m0 * (2 + 32 * t * (1 + t))
    jj = m0 * (math.sqrt(2) + 8 * t)
    bb = jj + 3 * mm / math.sqrt(2)
    aa = max(1.0, 16 * (bb ** 3 + 12 * mm * bb ** 2))
    return {"M": mm, "J": jj, "B": bb, "A": aa, "C_obs": 4 ** (2 / 3) * math.sqrt(aa)}


def p_scalar_inputs():
    # P1 Gaussian ball, inverse square moment, second moment
    worst = 0.0
    for m in [0.0, 0.3, 1.0, 2.0, 4.0, 8.0]:
        for r in np.geomspace(1e-3, 6.0, 60):
            p = stats.ncx2.cdf(r * r, 4, m * m) if m > 0 else stats.chi2.cdf(r * r, 4)
            worst = max(worst, p / min(1.0, r ** 4 / 8))
    check("P1 Gaussian ball: Pr(|mu+G| <= r) <= r^4/8 in R^4", worst <= 1 + 1e-12, "max ratio %.6f" % worst)
    dev = 0.0
    sup_inv = 0.0
    for m in [0.0, 0.2, 0.7, 1.5, 3.0, 6.0, 12.0]:
        lo, hi = max(0.0, m - 12), m + 12
        num = integrate.quad(lambda r: radial_pdf(r, m) / (r * r), lo, hi, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        dev = max(dev, abs(num - float(e_inv_r2(m))))
        sup_inv = max(sup_inv, num)
        num1 = integrate.quad(lambda r: radial_pdf(r, m) / r, lo, hi, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        dev = max(dev, abs(num1 - e_inv_r(m)))
        num2 = integrate.quad(lambda r: radial_pdf(r, m) * r * r, lo, hi, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        dev = max(dev, abs(num2 - (4 + m * m)) / (4 + m * m))
    check("P1 closed forms: E r^-2 = (1-exp(-m^2/2))/m^2, E r^-1 integral formula, E r^2 = 4+m^2", dev < 1e-9,
          "max deviation %.1e" % dev)
    check("P1 E r^-2 <= 1/2 <= 1/sqrt 2 (packet uses 1/sqrt 2)", sup_inv <= 0.5 + 1e-12, "sup %.6f" % sup_inv)
    # P2 von Mises-Fisher densities
    kap = np.concatenate([[0.0], np.geomspace(1e-4, 1e5, 4000)])
    ratio3 = m3(kap) / (1 + kap) ** 1.5
    ratio2 = m2(kap) / (1 + kap / 2)
    INFO["vmf"] = {"sup m3/(1+kappa)^1.5": float(ratio3.max()), "sqrt(pi/2)": math.sqrt(math.pi / 2),
                   "packet M0": 24 * math.exp(0.5), "sup m2/(1+kappa/2)": float(ratio2.max())}
    check("P2 vMF sup density on S^3: kappa e^kappa/(2 I_1) <= sqrt(pi/2) (1+kappa)^(3/2) <= M0 (1+kappa)^(3/2)",
          ratio3.max() <= math.sqrt(math.pi / 2) + 1e-9, "sup ratio %.5f, M0 = %.2f" % (ratio3.max(), 24 * math.exp(0.5)))
    check("P2 projected (Hopf) sup density: m2(kappa) = kappa I_0/(2 I_1) <= 1 + kappa/2", ratio2.max() <= 1 + 1e-12,
          "sup ratio %.6f" % ratio2.max())
    x = np.linspace(0, 200, 400001)
    val = (1 + x) ** 1.5 / (1 + x * x)
    check("P2 (1+x)^(3/2) <= 2 (1+x^2)", val.max() <= 2, "max of the quotient %.4f at x = %.4f" % (val.max(), x[val.argmax()]))
    # exact cap probability at the worst centre against m2 * eps/4, and sharpness as eps -> 0
    worst_cap, sharp = 0.0, 1.0
    for kappa in [0.5, 3.0, 20.0, 200.0]:
        z = 2 * special.ive(1, kappa) / kappa
        for eps in [1e-4, 1e-2, 0.3, 1.0, 4.0]:
            num = integrate.quad(lambda v: special.ive(0, kappa * math.sqrt(1 - v)) * math.exp(kappa * (math.sqrt(1 - v) - 1)),
                                 0, eps / 4, epsabs=1e-14, epsrel=1e-12)[0]
            ratio = (num / z) / (float(m2(kappa)) * eps / 4)
            worst_cap = max(worst_cap, ratio)
            if eps == 1e-4:
                sharp = min(sharp, ratio)
    check("P2 exact cap probability Pr(|a - Ad(U)a|^2 <= eps) <= m2(kappa) eps/4, attained as eps -> 0",
          worst_cap <= 1 + 1e-9 and sharp > 0.99, "max ratio %.6f, ratio at eps=1e-4 >= %.4f" % (worst_cap, sharp))
    # Monte Carlo of the fibre formula at an off-centre cap: density of y = Ad(U) a is I_0(kappa sqrt((1+a.y)/2))/Z
    kappa, n = 6.0, 1_000_000
    grid = np.linspace(-1, 1, 400001)
    pdf = np.exp(kappa * (grid - 1)) * np.sqrt(np.clip(1 - grid * grid, 0, None))
    cdf = np.concatenate([[0.0], np.cumsum((pdf[1:] + pdf[:-1]) / 2)])
    cdf /= cdf[-1]
    tt = np.interp(RNG.uniform(size=n), cdf, grid)
    om = RNG.normal(size=(n, 3))
    om /= np.linalg.norm(om, axis=1)[:, None]
    u = np.concatenate([tt[:, None], np.sqrt(1 - tt * tt)[:, None] * om], axis=1)
    y1 = 1 - 2 * (u[:, 2] ** 2 + u[:, 3] ** 2)                       # a . Ad(U) a for a = i
    y2 = 2 * (u[:, 1] * u[:, 2] + u[:, 0] * u[:, 3])
    y3 = 2 * (u[:, 1] * u[:, 3] - u[:, 0] * u[:, 2])
    centre = np.array([math.cos(0.7), math.sin(0.7), 0.0])
    eps = 0.2
    emp = float(np.mean((y1 - centre[0]) ** 2 + (y2 - centre[1]) ** 2 + (y3 - centre[2]) ** 2 <= eps))
    zz = 2 * special.ive(1, kappa) / kappa
    dens = lambda ca: special.ive(0, kappa * math.sqrt((1 + ca) / 2)) * math.exp(kappa * (math.sqrt((1 + ca) / 2) - 1)) / zz

    def cap_integral():
        # integrate over the cap around `centre` in polar coordinates (alpha, phi) about the centre
        amax = 2 * math.asin(math.sqrt(eps) / 2)
        e1 = np.array([-math.sin(0.7), math.cos(0.7), 0.0])
        e2 = np.array([0.0, 0.0, 1.0])

        def inner(alpha):
            f = lambda phi: dens((math.cos(alpha) * centre + math.sin(alpha) * (math.cos(phi) * e1 + math.sin(phi) * e2))[0])
            return integrate.quad(f, 0, 2 * math.pi, epsabs=1e-12)[0] * math.sin(alpha) / (4 * math.pi)
        return integrate.quad(inner, 0, amax, epsabs=1e-12)[0]
    exact = cap_integral()
    sig = math.sqrt(exact * (1 - exact) / n)
    check("P2 Monte Carlo: law of Ad(U)a has density I_0(kappa sqrt((1+a.y)/2))/Z (off-centre cap, kappa = 6)",
          abs(emp - exact) < 5 * sig, "empirical %.5f, quadrature %.5f, 5 sigma = %.5f" % (emp, exact, 5 * sig))
    # P3 Haar holonomy
    hq = RNG.normal(size=(2_000_000, 4))
    hq /= np.linalg.norm(hq, axis=1)[:, None]
    val = 4 * (hq[:, 2] ** 2 + hq[:, 3] ** 2)                         # |(I - Ad H) xi|^2 for xi = i
    dev = max(abs(float(np.mean(val <= u)) - u / 4) / math.sqrt(u / 4 / len(val)) for u in [0.01, 0.1, 1.0, 2.0, 3.5])
    check("P3 Haar holonomy: Pr(|(I - Ad H) xi|^2 <= u) = u/4", dev < 5, "max deviation %.2f sigma" % dev)
    # P4 packet arithmetic
    tab = {}
    for t in [0.0, 0.5, 1.0, BETA_REF, 8.0, 32.0]:
        tab["%g" % t] = packet_constants(t)
    INFO["packet_constants"] = tab
    c0 = packet_constants(0.0)
    ok = abs(c0["B"] - 24 * math.exp(0.5) * (math.sqrt(2) + 6 / math.sqrt(2))) < 1e-9
    growth = packet_constants(1e6)["A"] / 1e36
    check("P4 packet constants: B(0) = M0 (sqrt 2 + 6/sqrt 2), A(t) = O((1+t)^6)", ok and 1e9 < growth < 1e14,
          "A(0) = %.3e, A(%g) = %.3e, A(1e6)/1e36 = %.3e" % (c0["A"], BETA_REF, packet_constants(BETA_REF)["A"], growth))
    dev = 0.0
    for p in [0.5, 1.0, 1.5, 1.9]:
        for a in [1.0, 27.0 / 8.0, 1e6]:
            s0 = a ** (p / 2)
            qexp = 2 / p                                   # tail a s^-q, substitute s = s0 exp(y)
            tail = integrate.quad(lambda y: a * s0 ** (1 - qexp) * math.exp((1 - qexp) * y), 0, np.inf,
                                  epsabs=0, epsrel=1e-12)[0]
            dev = max(dev, abs((s0 + tail) / ((2 / (2 - p)) * a ** (p / 2)) - 1))
    check("P4 tail integral: int_0^inf min(1, A s^(-2/p)) ds = (2/(2-p)) A^(p/2)", dev < 1e-9, "max relative deviation %.1e" % dev)
    # P5 net cardinality
    pts = RNG.normal(size=(30000, 3))
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    ok = True
    counts = {}
    for eps in [0.5, 0.25, 0.125]:
        net = np.zeros((0, 3))
        for p in pts:
            if net.shape[0] == 0 or np.min(np.sum((net - p) ** 2, axis=1)) > eps * eps:
                net = np.vstack([net, p])
        counts["%g" % eps] = int(net.shape[0])
        ok &= net.shape[0] <= 16 / eps ** 2
    check("P5 separated sets on S^2 have at most 16/eps^2 points (greedy construction)", ok, str(counts))


# ----------------------------------------------------------------------------- Lemma B
LOOPS12 = [([0, 1, 2, 3], [+1, +1, -1, -1]), ([4, 5, 6, 7], [-1, +1, +1, -1]), ([8, 9, 10, 11], [-1, -1, +1, +1])]


def frame_quantities(q):
    """q: (n, 12, 4).  Returns lambda_v, the three conductances g (n,3) and b_i = Im H_i (n,3,3)."""
    r2 = np.sum(q * q, axis=-1)
    u = q / np.sqrt(r2)[..., None]
    g = np.empty((q.shape[0], 3))
    b = np.empty((q.shape[0], 3, 3))
    for i, (idx, sgn) in enumerate(LOOPS12):
        h = None
        for e, s in zip(idx, sgn):
            f = u[:, e] if s > 0 else qconj(u[:, e])
            h = f if h is None else qmul(h, f)
        b[:, i] = h[:, 1:]
        g[:, i] = 1.0 / np.sum(1.0 / r2[:, idx], axis=1)
    w = np.einsum("ni,nia,nib->nab", g, b, b)
    tr = np.trace(w, axis1=1, axis2=2)
    lam = 4 * (tr - np.linalg.eigvalsh(w)[:, -1])
    return lam, g, b


def lemma_b_deterministic():
    worst = 0.0
    n = 400000
    for kind in range(4):
        q = RNG.normal(size=(n, 12, 4))
        if kind == 1:                                   # nearly commuting holonomies: all links close to one circle
            q[..., 2:] *= 0.02
        elif kind == 2:                                 # wild radii
            q *= np.exp(RNG.uniform(-4, 4, size=(n, 12)))[..., None]
        elif kind == 3:                                 # one loop almost trivial
            q[:, 0:4] = np.array([1.0, 0, 0, 0]) + 0.01 * RNG.normal(size=(n, 4, 4))
        lam, g, b = frame_quantities(q)
        wv = np.sqrt(g)[..., None] * b                  # w_i = sqrt(g_i) b_i
        norm2 = np.sum(wv * wv, axis=-1)
        star = np.argmax(norm2, axis=1)
        xi = wv[np.arange(n), star] / np.sqrt(norm2[np.arange(n), star])[:, None]
        tot = np.zeros(n)
        for j in range(3):
            cr = np.cross(xi, wv[:, j])
            tot += np.where(star != j, 4 * np.sum(cr * cr, axis=1), 0.0)   # g_j |(I - Ad H_j) xi|^2, j != i*
        worst = max(worst, float(np.max(tot / (3 * lam))))
    check("B1 deterministic step of Lemma B: sum_{j != i*} g_j |(I - Ad H_j) n_i*|^2 <= 3 lambda_v",
          worst <= 1 + 1e-9, "max ratio %.6f over 1.6e6 frames" % worst)


def lemma_b_psi():
    ms = np.concatenate([[0.0], np.geomspace(1e-3, 60, 500)])
    psi_cs = e_inv_r2(ms) + 0.5 * np.sqrt(np.clip(2 * (ms * ms / 2) * e_inv_r2(ms), 0, 1))
    psi_lin, psi_sharp = [], []
    for m in ms[::10]:
        psi_lin.append(float(e_inv_r2(m)) + 0.5 * m * e_inv_r(m))
        lo, hi = max(0.0, m - 12), m + 12
        f = lambda r: radial_pdf(r, m) * float(m2(r * m)) / (r * r)
        psi_sharp.append(integrate.quad(f, lo, hi, epsabs=1e-12, epsrel=1e-11, limit=300)[0])
    dev = max(abs(v - 0.5) for v in psi_sharp)
    INFO["lemma_b_psi"] = {"E[m2(r m)/r^2] (exact projected density)": [min(psi_sharp), max(psi_sharp)],
                           "sup of E r^-2 + (m/2) E r^-1": max(psi_lin),
                           "sup of the Cauchy-Schwarz form": float(psi_cs.max())}
    check("B2 exact identity E[m2(r |mu|)/r^2] = 1/2 for every mean (Rice normalisation); cruder forms stay <= 1",
          dev < 1e-9 and max(psi_lin) <= psi_cs.max() + 1e-9 and psi_cs.max() <= 1.0,
          "max |value - 1/2| = %.1e; linear form sup %.4f, Cauchy-Schwarz form sup %.4f" % (dev, max(psi_lin), psi_cs.max()))


def scenario_means(name, rng):
    """hidden signal S on the twelve edges, |S_e| <= 2 (shape (12,4))."""
    one = np.array([1.0, 0, 0, 0])
    if name == "zero":
        return np.zeros((12, 4))
    if name == "flat":
        return np.tile(2 * one, (12, 1))
    if name == "random directions":
        s = rng.normal(size=(12, 4))
        return 2 * s / np.linalg.norm(s, axis=1)[:, None]
    if name == "common axis":
        th = rng.uniform(0, 2 * math.pi, size=12)
        s = np.zeros((12, 4))
        s[:, 0], s[:, 1] = 2 * np.cos(th), 2 * np.sin(th)
        return s
    if name == "private only":
        s = np.zeros((12, 4))
        for i, (idx, _) in enumerate(LOOPS12):
            s[idx[[2, 1, 1][i]]] = 2 * one
        return s
    if name == "random radii":
        s = rng.normal(size=(12, 4))
        return s / np.linalg.norm(s, axis=1)[:, None] * rng.uniform(0, 2, size=12)[:, None]
    raise ValueError(name)


def sample_lambda(mean, n, rng, chunk=200000):
    out = np.empty(n)
    for a in range(0, n, chunk):
        m = min(chunk, n - a)
        out[a:a + m] = frame_quantities(mean[None] + rng.normal(size=(m, 12, 4)))[0]
    return out


def lemma_b_monte_carlo():
    rng = np.random.default_rng(631205)
    us = np.array([0.02, 0.05, 0.1, 0.2, 0.5, 1.0])
    n = 1_000_000
    table = []
    worst_sigma = -1e9
    worst_coeff = 0.0
    worst_m1 = worst_m32 = 0.0
    lower_ok = True
    n_lower = 0
    for t in [0.25, 1.0, BETA_REF, 8.0, 32.0]:
        for name in ["zero", "flat", "random directions", "common axis", "private only", "random radii"]:
            if name == "zero" and t != 0.25:
                continue                                 # the law does not depend on t when S = 0
            lam = sample_lambda(math.sqrt(t) * scenario_means(name, rng), n, rng)
            p = np.array([np.mean(lam <= u) for u in us])
            coeff = p / us ** 2
            sig = np.sqrt(np.maximum(p, 1.0 / n) / n)
            worst_sigma = max(worst_sigma, float(np.max((p - np.minimum(1, A_LEMMA_B * us ** 2)) / sig)))
            worst_coeff = max(worst_coeff, float(coeff.max()))
            m1 = float(np.mean(np.minimum(1 / lam, 1e4)))
            m32 = float(np.mean(np.minimum(lam ** -1.5, 1e6)))
            worst_m1, worst_m32 = max(worst_m1, m1), max(worst_m32, m32)
            count = p[1] * n                             # exponent 2: Pr/u^2 at u = 0.05 against u = 0.2,
            if count >= 100:                             # tested only where the count at u = 0.05 is measurable
                lower_ok &= abs(math.log(coeff[1] / coeff[3])) <= 0.25 + 4 / math.sqrt(count)
                n_lower += 1
            table.append({"t": t, "S": name, "Pr(lambda<=u)/u^2": dict(zip(["%g" % u for u in us], np.round(coeff, 4).tolist())),
                          "E 1/lambda (capped)": round(m1, 4), "E lambda^-1.5 (capped)": round(m32, 4),
                          "median lambda": round(float(np.median(lam)), 4),
                          "packet A(t)": packet_constants(t)["A"]})
    INFO["observed_frame_tail"] = table
    b1, b32 = 2 * math.sqrt(A_LEMMA_B), 4 * A_LEMMA_B ** 0.75
    check("B3 exact conditional law: Pr(lambda_v <= u | S) <= (27/8) u^2 (26 scenarios, 1e6 samples each)",
          worst_sigma < 0, "largest observed Pr/u^2 = %.3f; worst margin %.0f sigma" % (worst_coeff, worst_sigma))
    check("B3 E[1/lambda_v | S] <= 2 sqrt(27/8) and E[lambda_v^-3/2 | S] <= 4 (27/8)^(3/4)",
          worst_m1 <= b1 and worst_m32 <= b32,
          "largest sample means %.3f (bound %.3f) and %.3f (bound %.3f)" % (worst_m1, b1, worst_m32, b32))
    check("B3 the exponent 2 is attained: Pr(lambda_v <= u)/u^2 agrees at u = 0.05 and u = 0.2 wherever it is measurable",
          lower_ok and n_lower >= 10, "%d scenarios with at least 100 counts at u = 0.05; table observed_frame_tail" % n_lower)
    lam0 = sample_lambda(np.zeros((12, 4)), 6_000_000, rng)
    fine = {"%g" % u: float(np.mean(lam0 <= u)) / u ** 2 for u in [0.005, 0.01, 0.02, 0.05, 0.1]}
    INFO["tail_coefficient_at_S=0"] = fine
    vals = list(fine.values())
    check("B3 pure-noise frame (S = 0), 6e6 samples: Pr(lambda_v <= u)/u^2 converges to a positive constant",
          0.25 < min(vals) and max(vals) < 0.55, " ".join("%s:%.3f" % kv for kv in fine.items()))
    # adversarial search over hidden signals
    best = (0.0, None)
    for t in [BETA_REF, 8.0]:
        for trial in range(120):
            kind = ["random directions", "random radii", "common axis"][trial % 3]
            mean = math.sqrt(t) * scenario_means(kind, rng)
            if trial % 4 == 3:                           # perturb around a commuting configuration
                mean = math.sqrt(t) * (scenario_means("common axis", rng) + 0.1 * rng.normal(size=(12, 4)))
                nrm = np.linalg.norm(mean, axis=1)
                mean *= np.minimum(1.0, 2 * math.sqrt(t) / nrm)[:, None]
            lam = sample_lambda(mean, 100000, rng)
            c = float(np.mean(lam <= 0.2)) / 0.04
            if c > best[0]:
                best = (c, {"t": t, "kind": kind, "trial": trial})
    INFO["adversarial_search"] = {"largest Pr(lambda<=0.2)/0.04": best[0], "where": best[1], "candidates": 240}
    check("B4 adversarial search over 240 hidden signals: Pr(lambda_v <= 0.2)/0.04 stays below 27/8", best[0] < A_LEMMA_B,
          "largest %.3f" % best[0])


def lemma_b_single_loop():
    """Steps 3-4 of Lemma B on one loop: for a fixed unit imaginary xi and four independent Gaussian edges with
    arbitrary means, Pr(g |(I - Ad H) xi|^2 <= x) <= x/2.  Equality to leading order when all means vanish."""
    rng = np.random.default_rng(631206)
    n = 1_000_000
    xs = np.array([0.01, 0.05, 0.2, 1.0])
    signs = [+1, +1, -1, -1]
    one = np.array([1.0, 0, 0, 0])
    configs = [("zero", np.zeros((4, 4)))]
    for size in [1.0, 3.0, 10.0, 30.0]:
        m = rng.normal(size=(4, 4))
        configs.append(("random, |mu| = %g" % size, size * m / np.linalg.norm(m, axis=1)[:, None]))
        configs.append(("aligned, |mu| = %g" % size, np.tile(size * one, (4, 1))))
        m1 = np.zeros((4, 4))
        m1[2] = size * one
        configs.append(("one edge, |mu| = %g" % size, m1))
    worst_sigma, worst_ratio, rows = -1e9, 0.0, []
    for name, mean in configs:
        xi = rng.normal(size=3)
        xi /= np.linalg.norm(xi)
        q = mean[None] + rng.normal(size=(n, 4, 4))
        r2 = np.sum(q * q, axis=-1)
        u = q / np.sqrt(r2)[..., None]
        h = np.tile(one, (n, 1))
        for e in range(4):
            h = qmul(h, u[:, e] if signs[e] > 0 else qconj(u[:, e]))
        g = 1.0 / np.sum(1.0 / r2, axis=1)
        cr = np.cross(xi[None], h[:, 1:])
        x = 4.0 * g * np.sum(cr * cr, axis=1)
        pr = np.array([np.mean(x <= v) for v in xs])
        sig = np.sqrt(np.maximum(pr, 1.0 / n) / n)
        worst_sigma = max(worst_sigma, float(np.max((pr - xs / 2) / sig)))
        worst_ratio = max(worst_ratio, float(np.max(pr / (xs / 2))))
        rows.append({"means": name, "Pr(X <= x)/(x/2)": dict(zip(["%g" % v for v in xs], np.round(pr / (xs / 2), 4).tolist()))})
    INFO["single_loop_tail"] = rows
    zero_row = rows[0]["Pr(X <= x)/(x/2)"]
    check("B5 one loop, fixed direction: Pr(g |(I - Ad H) xi|^2 <= x) <= x/2 for 13 mean configurations up to |mu| = 30",
          worst_sigma < 4.0, "largest Pr/(x/2) = %.4f, worst excess %.1f sigma" % (worst_ratio, worst_sigma))
    check("B5 the single-loop bound is attained at zero means as x -> 0",
          0.97 < zero_row["0.01"] < 1.03, "Pr/(x/2) at x = 0.01: %.4f" % zero_row["0.01"])


# ----------------------------------------------------------------------------- COL-64: Ward identity and frame map
def cq_mul(a, b):
    """quaternion product on arrays of length 4 that may be complex (complex-step differentiation)."""
    return np.array([a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
                     a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
                     a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
                     a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]])


def cq_bar(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])


WARD_EDGES = [(0, 1), (1, 2), (2, 0), (0, 1)]           # a triangle with one doubled edge


def invariant(z):
    """a smooth gauge invariant function of four quaternion links (analytic in the 16 real coordinates)."""
    z = z.reshape(4, 4)
    loop_a = cq_mul(cq_mul(z[0], z[1]), z[2])[0]         # Re(z0 z1 z2)
    loop_c = cq_mul(cq_mul(z[3], z[1]), z[2])[0]         # Re(z3 z1 z2)
    dot03 = cq_mul(z[3], cq_bar(z[0]))[0]                # Re(z3 conj z0)
    n1 = np.sum(z[1] * z[1])
    tot = np.sum(z * z)
    return np.sin(0.3 * loop_a) + 0.2 * loop_c * dot03 + 0.05 * n1 * dot03 + 0.01 * tot * tot


def grad_cs(fun, z):
    g = np.empty(z.size)
    for j in range(z.size):
        zz = z.astype(complex)
        zz[j] += 1e-30j
        g[j] = fun(zz).imag / 1e-30
    return g


def small_d(edges, nv, q):
    q = q.reshape(len(edges), 4)
    d = np.zeros((4 * len(edges), 3 * nv))
    for e, (v, u) in enumerate(edges):
        for a in range(3):
            d[4 * e:4 * e + 4, 3 * v + a] += qmul(E_IM[a], q[e])
            d[4 * e:4 * e + 4, 3 * u + a] -= qmul(q[e], E_IM[a])
    return d


def w_ward():
    worst_ward = worst_hs = worst_inv = 0.0
    ok_proj = True
    for _ in range(5):
        z = RNG.normal(size=16) * 1.3
        # invariance under a random gauge transformation
        gq = RNG.normal(size=(3, 4))
        gq /= np.linalg.norm(gq, axis=1)[:, None]
        zt = np.concatenate([qmul(qmul(gq[v], z.reshape(4, 4)[e]), qconj(gq[u])) for e, (v, u) in enumerate(WARD_EDGES)])
        worst_inv = max(worst_inv, abs(invariant(zt) - invariant(z)))
        c = grad_cs(invariant, z)
        hstep = 1e-5
        tmat = np.empty((16, 16))
        for j in range(16):
            dz = np.zeros(16)
            dz[j] = hstep
            tmat[:, j] = (grad_cs(invariant, z + dz) - grad_cs(invariant, z - dz)) / (2 * hstep)
        tmat = (tmat + tmat.T) / 2
        dz_m, dc_m = small_d(WARD_EDGES, 3, z), small_d(WARD_EDGES, 3, c)
        worst_ward = max(worst_ward, float(np.abs(tmat @ dz_m - dc_m).max() / np.abs(dc_m).max()))
        f = dz_m.T @ dz_m
        finv = np.linalg.inv(f)
        v = dz_m @ finv @ dz_m.T
        lhs = float(np.sum((tmat @ v) ** 2))
        rhs = float(np.trace(finv @ dc_m.T @ dc_m))
        worst_hs = max(worst_hs, abs(lhs - rhs) / rhs)
        ok_proj &= lhs <= float(np.sum(tmat ** 2)) * (1 + 1e-9) and np.abs(dz_m.T @ c).max() < 1e-8 * np.abs(c).max() * np.abs(z).max()
    check("W1 test function is gauge invariant", worst_inv < 1e-10, "max change %.1e" % worst_inv)
    check("W1 Ward identity T D_z = D_c and D_z^* c = 0 (complex-step gradient, central Hessian)",
          worst_ward < 1e-6 and ok_proj, "max relative deviation %.1e" % worst_ward)
    check("W1 ||T V_z||_HS^2 = tr(F_z^-1 D_c^* D_c) and ||T V_z||_HS <= ||T||_HS", worst_hs < 1e-6 and ok_proj,
          "max relative deviation %.1e" % worst_hs)


def w_frame_bound():
    tor = Torus((4, 4, 4))
    rows = []
    worst = 0.0
    worst_tr = 0.0
    for t, kind in [(0.5, "gauss"), (BETA_REF, "weak"), (8.0, "weak"), (32.0, "weak"), (BETA_REF, "gauss")]:
        if kind == "gauss":
            s = RNG.normal(size=(tor.ne, 4))
            s = 2 * s / np.linalg.norm(s, axis=1)[:, None]
        else:                                           # weak-coupling-like hidden signal: |S_e| = 2, small curvature
            gq = RNG.normal(size=(tor.nv, 4))
            gq /= np.linalg.norm(gq, axis=1)[:, None]
            s = np.empty((tor.ne, 4))
            for e in range(tor.ne):
                v, u = tor.endpoints(e)
                fl = np.array([1.0, 0, 0, 0]) + RNG.normal(size=4) / math.sqrt(4 * t)
                s[e] = 2 * qmul(qmul(gq[v], fl / np.linalg.norm(fl)), qconj(gq[u]))
        q = math.sqrt(t) * s + RNG.normal(size=(tor.ne, 4))
        d = d_matrix(tor, q)
        fq_inv = np.linalg.inv(d.T @ d)
        lam = np.array([np.linalg.eigvalsh(l_matrix(tor, q, v))[0] for v in range(tor.nv)])
        b = RNG.normal(size=(tor.ne, 4))
        db = d_matrix(tor, b)
        gram = db.T @ db
        lhs = float(np.trace(fq_inv @ gram)) / t         # ||D_b F_z^-1/2||^2 with F_z = t F_q
        inc = np.zeros(tor.nv)
        for e in range(tor.ne):
            v, u = tor.endpoints(e)
            inc[v] += b[e] @ b[e]
            inc[u] += b[e] @ b[e]
        rhs = 12.0 / t * float(np.sum(inc / lam))
        worst = max(worst, lhs / rhs)
        worst_tr = max(worst_tr, max(abs(np.trace(gram[3 * v:3 * v + 3, 3 * v:3 * v + 3]) - 3 * inc[v]) / (3 * inc[v])
                                     for v in range(tor.nv)))
        diag_true = np.array([np.trace(fq_inv[3 * v:3 * v + 3, 3 * v:3 * v + 3]) / 3 for v in range(tor.nv)])
        rows.append({"t": t, "signal": kind, "lhs/rhs": lhs / rhs,
                     "mean tr F_q^-1(v,v)/3": float(diag_true.mean()), "mean 4/lambda_v": float(np.mean(4 / lam)),
                     "median lambda_v": float(np.median(lam)),
                     "t^2 * mean tr F_z^-1(v,v)/3": float(t * diag_true.mean())})
    INFO["frame_bound_tightness"] = rows
    check("W2 4^3 torus: ||D_b F_z^-1/2||_HS^2 <= (12/t) sum_v lambda_v^-1 sum_{e at v} |b_e|^2", worst <= 1,
          "max lhs/rhs %.4f" % worst)
    check("W3 trace of the vertex block of D_b^* D_b equals 3 sum_{e at v} |b_e|^2", worst_tr < 1e-10,
          "max relative deviation %.1e" % worst_tr)


# ----------------------------------------------------------------------------- COL-64: Gaussian chaos inputs
def w_hermite():
    x, w = np.polynomial.hermite_e.hermegauss(120)
    w = w / math.sqrt(2 * math.pi)
    rows = []
    ok_energy = ok_hyper = True
    for k in range(1, 13):
        coef = np.zeros(k + 1)
        coef[k] = 1
        he = np.polynomial.hermite_e.hermeval(x, coef)
        d1 = np.polynomial.hermite_e.hermeval(x, np.polynomial.hermite_e.hermeder(coef))
        d2 = np.polynomial.hermite_e.hermeval(x, np.polynomial.hermite_e.hermeder(coef, 2)) if k >= 2 else 0 * x
        n2 = float(w @ he ** 2)
        ok_energy &= abs(n2 / math.factorial(k) - 1) < 1e-9 and abs(float(w @ d1 ** 2) / n2 - k) < 1e-9 \
            and abs(float(w @ d2 ** 2) / n2 - k * (k - 1)) < 1e-9
        n6 = float(w @ he ** 6) ** (1 / 3)               # ||He_k||_6^2  (degree 6k <= 239 is exact for k <= 12)
        ratio = n6 / n2
        ok_hyper &= ratio <= 5 ** k * (1 + 1e-9)
        rows.append({"k": k, "||He_k||_6^2/||He_k||_2^2": ratio, "5^k": 5.0 ** k, "k-th root": ratio ** (1 / k)})
    INFO["hermite_L6"] = rows
    check("W4 Hermite energies: E|He_k'|^2 = k k!, E|He_k''|^2 = k(k-1) k!", ok_energy)
    check("W4 hypercontractive L^2 -> L^6 constant 5^k holds for He_k, k <= 12, and is exponential in k", ok_hyper
          and rows[-1]["k-th root"] > 3.0, "k-th root of the ratio at k = 12: %.3f" % rows[-1]["k-th root"])
    # random polynomials of degree <= m in two variables, and the vector version through Minkowski in L^3
    x2, w2 = np.polynomial.hermite_e.hermegauss(60)
    w2 = w2 / math.sqrt(2 * math.pi)
    xx, yy = np.meshgrid(x2, x2, indexing="ij")
    ww = np.outer(w2, w2)
    worst = worst_vec = 0.0
    for m in range(0, 7):
        for _ in range(40):
            comps = []
            for _c in range(4):
                coef = RNG.normal(size=(m + 1, m + 1))
                for i in range(m + 1):
                    for j in range(m + 1):
                        if i + j > m:
                            coef[i, j] = 0
                comps.append(np.polynomial.hermite_e.hermeval2d(xx, yy, coef))
            f = comps[0]
            worst = max(worst, float(np.sum(ww * f ** 6)) ** (1 / 3) / (5 ** m * float(np.sum(ww * f ** 2))))
            sq = sum(c * c for c in comps)
            worst_vec = max(worst_vec, float(np.sum(ww * sq ** 3)) ** (1 / 3) / (5 ** m * float(np.sum(ww * sq))))
    check("W4 polynomials of degree <= m in two Gaussians: ||f||_6^2 <= 5^m ||f||_2^2, also for 4-vectors",
          worst <= 1 + 1e-9 and worst_vec <= 1 + 1e-9, "max ratios %.4f (scalar), %.4f (vector)" % (worst, worst_vec))


def w_variance_decomposition():
    """finite hidden signal S in R, U = f(S) + independent noise: E Var(U|Z) = E|U - E_G u_S|^2 + N_t(U)."""
    svals = np.array([-1.3, -0.2, 0.7, 1.8])
    ps = np.array([0.15, 0.35, 0.3, 0.2])
    fvals = np.array([0.9, -1.1, 0.4, 2.0])
    eta_var = 0.25
    t = 0.8
    x, w = np.polynomial.hermite_e.hermegauss(200)
    w = w / math.sqrt(2 * math.pi)

    def h(z):
        logw = np.log(ps)[None, :] + z[:, None] * svals[None, :] - t * svals[None, :] ** 2 / 2
        logw -= logw.max(axis=1, keepdims=True)
        pw = np.exp(logw)
        pw /= pw.sum(axis=1, keepdims=True)
        return pw @ fvals, pw

    eh2 = em2 = efm = stein_dev = 0.0
    for k in range(4):
        z = t * svals[k] + math.sqrt(t) * x
        hz, pw = h(z)
        mk = float(w @ hz)
        eh2 += ps[k] * float(w @ hz ** 2)
        em2 += ps[k] * mk ** 2
        efm += ps[k] * fvals[k] * mk
        # first chaos coefficient equals sqrt(t) E_G[h'] : c_low for K = 1 is E[c(Z_t) | S]
        cz = pw @ (fvals * svals) - hz * (pw @ svals)    # c = Cov(U, S | z)
        stein_dev = max(stein_dev, abs(float(w @ (hz * x)) - math.sqrt(t) * float(w @ cz)))
    eu2 = float(ps @ fvals ** 2) + eta_var
    lhs = eu2 - eh2                                      # E Var(U | Z_t)
    rhs = (eu2 - 2 * efm + em2) + (eh2 - em2)            # E|U - E_G u_S|^2 + N_t(U)
    check("W5 exact finite model: E Var(U|Z_t) = E|U - E_G u_S|^2 + N_t(U) (cross term E[U E_G u_S] = E h^2)",
          abs(efm - eh2) < 1e-10 and abs(lhs - rhs) < 1e-10 and (eh2 - em2) <= lhs, "N_t = %.6f, E Var = %.6f" % (eh2 - em2, lhs))
    check("W6 first chaos of u_S is sqrt(t) G . E[c(Z_t)|S] (so c_low for K = 1 is a function of S alone)",
          stein_dev < 1e-10, "max deviation %.1e" % stein_dev)


def w_seam():
    """V_+(beta) = d(w)/2 on an exact transfer kernel exp(beta x.y) on unit vectors of the plane."""
    npt, beta = 10, 1.7
    th = RNG.uniform(0, 2 * math.pi, size=npt)
    pts = np.stack([np.cos(th), np.sin(th)], axis=1)
    mdiag = np.exp(RNG.uniform(-0.6, 0.6, size=npt))
    tm = mdiag[:, None] * np.exp(beta * pts @ pts.T) * mdiag[None, :]
    ev, evec = np.linalg.eigh(tm)
    lam0, psi = ev[-1], np.abs(evec[:, -1])
    pair = psi[:, None] * tm * psi[None, :] / lam0
    pi0 = psi ** 2
    pmat = tm * psi[None, :] / (lam0 * psi[:, None])
    wv = RNG.normal(size=npt)
    wv -= pi0 @ wv
    dform = float(pi0 @ (wv * (wv - pmat @ wv)))
    wplus = (wv[:, None] + wv[None, :]) / 2
    ssum = pts[:, None, :] + pts[None, :, :]

    def v_plus(t):
        lim = 2 * t + 9 * math.sqrt(t)
        ax = np.linspace(-lim, lim, 501)
        hstep = ax[1] - ax[0]
        zx, zy = np.meshgrid(ax, ax, indexing="ij")
        num = np.zeros_like(zx)
        den = np.zeros_like(zx)
        for i in range(npt):
            for j in range(npt):
                dens = pair[i, j] * np.exp(-((zx - t * ssum[i, j, 0]) ** 2 + (zy - t * ssum[i, j, 1]) ** 2) / (2 * t)) / (2 * math.pi * t)
                num += wplus[i, j] * dens
                den += dens
        eh2 = float(np.sum(num * num / np.maximum(den, 1e-300))) * hstep * hstep
        return float(np.sum(pair * wplus ** 2)) - eh2, float(np.sum(den)) * hstep * hstep

    vb, mass = v_plus(beta)
    vhalf, _ = v_plus(beta / 2)
    # posterior at t = beta is a product law: second singular value of the posterior matrix vanishes
    z = np.array([0.4, -1.1])
    post = pair * np.exp(ssum @ z - beta * np.sum(ssum ** 2, axis=2) / 2)
    sv = np.linalg.svd(post / post.sum(), compute_uv=False)
    check("W7 seam identity on an exact kernel: E Var(W_+ | Z_beta) = d(w)/2, posterior of (X,Y) is a product",
          abs(vb - dform / 2) < 1e-8 and abs(mass - 1) < 1e-9 and sv[1] < 1e-12 * sv[0] and vhalf > vb,
          "V_+(beta) = %.10f, d/2 = %.10f, V_+(beta/2) = %.6f" % (vb, dform / 2, vhalf))


def constants_table():
    c_obs = 4 ** (2 / 3) * math.sqrt(A_LEMMA_B)
    k1 = 24 * 2 * math.sqrt(A_LEMMA_B)
    rows = []
    for t in [0.5, 1.0, BETA_REF, 8.0, 32.0]:
        pk = packet_constants(t)
        rows.append({"t": t, "packet C_obs(t)": pk["C_obs"], "Lemma B C_obs": c_obs,
                     "packet C_K(t), K=1,2,3": [24 * pk["C_obs"] * k * 5 ** (k - 1) / t ** 2 for k in (1, 2, 3)],
                     "Lemma B C_K(t), K=1,2,3": [24 * c_obs * k * 5 ** (k - 1) / t ** 2 for k in (1, 2, 3)]})
    INFO["constants"] = {"A (Lemma B)": A_LEMMA_B, "C_obs (Lemma B)": c_obs, "24 C_obs": 24 * c_obs,
                         "K=1 without Hoelder: 48 sqrt(27/8)": k1, "rows": rows}
    check("C1 arithmetic: 4^(2/3) sqrt(27/8) = 4.629, 24 C_obs = 111.1, K = 1 constant 48 sqrt(27/8) = 88.18",
          abs(c_obs - 4.6292) < 1e-3 and abs(24 * c_obs - 111.10) < 0.02 and abs(k1 - 88.182) < 0.01)


def main():
    t0 = time.time()
    g1_geometry()
    g2_frame_inequality()
    p_scalar_inputs()
    lemma_b_deterministic()
    lemma_b_psi()
    lemma_b_monte_carlo()
    lemma_b_single_loop()
    w_ward()
    w_frame_bound()
    w_hermite()
    w_variance_decomposition()
    w_seam()
    constants_table()
    failed = [c["name"] for c in CHECKS if not c["pass"]]
    out = {"script": "check_col63_64.py", "checks": len(CHECKS), "failed": len(failed), "failed_names": failed,
           "results": CHECKS, "info": INFO, "seconds": round(time.time() - t0, 1),
           "scope": "Exact incidence on cubic tori, dense linear algebra on the 4^3 torus, quadrature of closed forms, "
                    "Monte Carlo under the exact conditional law given S (independent unit Gaussians). "
                    "No Wilson configurations, no mass gap claim."}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_col63_64.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n%d checks, %d failed, %.0f s" % (len(CHECKS), len(failed), time.time() - t0))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
