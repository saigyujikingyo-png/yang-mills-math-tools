"""Independent finite checks for the cold audit of COL-87-89 (chat-side packet gccr-async-ward-clock-1205).

Nothing here is shared with the packet's checker. Models used: the twelve-link frame of the three
edge-disjoint loops at one vertex, the three-dimensional torus with quaternion marks, exact enumeration of
Q8-valued and Z_2-valued Wilson pairs with non-product weights, the continuous SU(2) one-link pair by
quadrature, and exact logistic-clock averages on a fixed grid of offsets.

Test ids: H1-H5 (87a), H6-H7 (87b; H7, H7b and H7c run next to H16, whose quadrature they use), H8-H14 (88a), H15-H20 (88b-c),
H21-H26 (COL-89), H27 (bookkeeping of constants). A single section can be run with its name as argument (87a, 87b, 88a, 88bc,
89, const); such a partial run does not replace the stored result.
Finite and low-dimensional checks only; no statement about a mass gap is made or tested.
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys
import warnings
from fractions import Fraction as Fr

import numpy as np
from scipy import integrate, special

from qlib import INFO, check

rng = np.random.default_rng(878889)


def _show_warning(message, category, filename, lineno, file=None, line=None):
    print("WARNING %s at line %d: %s" % (category.__name__, lineno, message), flush=True)


warnings.showwarning = _show_warning        # warnings stay visible in the log, without file locations

# orientation of the four steps of the three loops at a vertex (first and last edge of each loop meet the vertex)
SIGNS = ((1, 1, -1, -1), (-1, 1, 1, -1), (-1, -1, 1, 1))
LOOP_STEPS = (((0, 1), (1, 1), (0, -1), (1, -1)), ((1, -1), (2, 1), (1, 1), (2, -1)), ((2, -1), (0, -1), (2, 1), (0, 1)))
Q8 = np.vstack([np.eye(4), -np.eye(4)])


def sig(y):
    return special.expit(y)


def qprod(seq):
    out = seq[0]
    for x in seq[1:]:
        out = q.qmul(out, x)
    return out


def imq(v):
    """Imaginary quaternions (0, v) from vectors of shape (n, 3)."""
    return np.concatenate([np.zeros((len(v), 1)), v], axis=1)


def loop_factors(us, j):
    """Signed factors of loop j; us has shape (n, 12, 4) and loop j uses the edges 4j..4j+3."""
    return [us[:, 4 * j + m] if SIGNS[j][m] > 0 else q.qconj(us[:, 4 * j + m]) for m in range(4)]


def frame(zs):
    """Radii, directions, holonomies, conductances, axes w_i = sqrt(g_i) Im H_i and lambda_v for fields (n, 12, 4)."""
    rad = np.linalg.norm(zs, axis=2)
    us = zs / rad[:, :, None]
    hol = np.stack([qprod(loop_factors(us, j)) for j in range(3)], axis=1)
    g = 1.0 / np.sum(rad.reshape(-1, 3, 4) ** -2.0, axis=2)
    w = np.sqrt(g)[:, :, None] * hol[:, :, 1:]
    om = np.linalg.eigvalsh(np.einsum("nia,nib->nab", w, w))
    return rad, us, hol, g, w, 4 * (om[:, 0] + om[:, 1])


def plane_sq(us, rad, axis, j, m):
    """|Pi_E z_e|^2 for the edge at position m of loop j: z_e projected on the real two-plane fixed by the
    unit imaginary `axis` (n, 3) and by the other three directions of loop j (z_e itself is not used for E)."""
    fac = loop_factors(us, j)
    one = np.zeros_like(us[:, 0])
    one[:, 0] = 1.0
    pre, post = qprod([one] + fac[:m]), qprod([one] + fac[m + 1:])
    nq = imq(axis)
    ap = q.qmul(q.qmul(q.qconj(pre), nq), pre)      # a' = Ad(A)^-1 n
    a = q.qmul(q.qmul(post, nq), q.qconj(post))     # a  = Ad(B) n
    u = us[:, 4 * j + m]
    d = q.qmul(ap, u) - q.qmul(u, a) if SIGNS[j][m] > 0 else q.qmul(a, u) - q.qmul(u, ap)
    return rad[:, 4 * j + m] ** 2 * np.sum(d * d, axis=1) / 4


def axis_stats(w):
    """For w (n, k, 3): eigenvalues of W = sum w_i w_i^T (ascending), lambda = two smallest, N_i = sum_j |w_j x n_i|^2."""
    om = np.linalg.eigvalsh(np.einsum("nia,nib->nab", w, w))
    nrm = np.linalg.norm(w, axis=2)
    nn = w / nrm[:, :, None]
    cr = np.cross(w[:, None, :, :], nn[:, :, None, :])      # [n, i, j] = w_j x n_i
    return om, om[:, 0] + om[:, 1], np.sum(cr * cr, axis=(2, 3)), nrm


def linv_trace(w):
    """tr(L_v^-1) for L_v = 4[(tr W) I - W], W = sum_i w_i w_i^T, from axes w of shape (n, 3, 3)."""
    om = np.linalg.eigvalsh(np.einsum("nia,nib->nab", w, w))
    return 0.25 * (1 / (om[:, 0] + om[:, 1]) + 1 / (om[:, 0] + om[:, 2]) + 1 / (om[:, 1] + om[:, 2]))


def m2(kappa):
    kappa = np.asarray(kappa, float)
    return kappa * special.ive(0, kappa) / (2 * special.ive(1, kappa))


def bessel_ratio(kappa):
    """A(kappa) = I_2/I_1, the mean real coordinate of the tilted Haar law exp(kappa Re U) on S^3."""
    kappa = np.asarray(kappa, float)
    small = kappa < 1e-6
    ks = np.where(small, 1.0, kappa)
    return np.where(small, kappa / 4, special.ive(2, ks) / special.ive(1, ks))


# ============================================================================ COL-87a

def sec_87a():
    # ---- H1: quaternion algebra behind L_v, lambda_v, X_j
    hq = q.qunit(rng, 300)
    dev = 0.0
    for h in hq:
        b = h[1:]
        m = np.eye(3) - q.ad3(h)
        dev = max(dev, np.abs(m.T @ m - 4 * ((b @ b) * np.eye(3) - np.outer(b, b))).max())
    check("H1a (87a) (I - Ad H)^T (I - Ad H) = 4 (|b|^2 I - b b^T) with b = Im H", dev < 1e-12, "max dev %.1e, 300 samples" % dev)
    zs = rng.standard_normal((300, 12, 4)) * rng.uniform(0.3, 3.0, size=(300, 12, 1))
    rad, us, hol, g, w, lam = frame(zs)
    d1 = d2 = d3 = d4 = 0.0
    for t in range(300):
        lv = sum(g[t, i] * (np.eye(3) - q.ad3(hol[t, i])).T @ (np.eye(3) - q.ad3(hol[t, i])) for i in range(3))
        wm = w[t].T @ w[t]
        om = np.linalg.eigvalsh(wm)
        d1 = max(d1, np.abs(lv - 4 * (np.trace(wm) * np.eye(3) - wm)).max())
        d2 = max(d2, abs(np.linalg.eigvalsh(lv)[0] - lam[t]) / lam[t])
        n = q.qunit(rng)[1:]
        n /= np.linalg.norm(n)
        for j in range(3):
            xj = g[t, j] * np.sum(((np.eye(3) - q.ad3(hol[t, j])) @ n) ** 2)
            d3 = max(d3, abs(xj - 4 * np.sum(np.cross(w[t, j], n) ** 2)) / (1e-300 + xj))
        e2 = om[0] * om[1] + om[0] * om[2] + om[1] * om[2]
        cb = sum(np.sum(np.cross(w[t, j], w[t, k]) ** 2) for j in range(3) for k in range(j + 1, 3))
        d4 = max(d4, abs(e2 - cb) / cb)
    check("H1b (87a) L_v = 4[(tr W) I - W], lambda_v = 4(omega_2 + omega_3), X_j(n) = 4 |w_j x n|^2 on the three-loop frame",
          max(d1, d2, d3) < 1e-9, "dev %.1e / %.1e / %.1e" % (d1, d2, d3))
    check("H1c (87a) Cauchy-Binet e_2(W) = sum_(j<k) |w_j x w_k|^2", d4 < 1e-10, "max rel dev %.1e" % d4)

    # ---- H2: the axis inequalities
    def families(k, n):
        out = [rng.standard_normal((n, k, 3)),
               rng.standard_normal((n, k, 3)) * np.exp(rng.uniform(-3, 3, size=(n, k, 1))),
               (np.array([1.0, 0, 0]) + 10 ** rng.uniform(-2.5, -0.5, size=(n, 1, 1)) * rng.standard_normal((n, k, 3)))
               * np.exp(rng.uniform(-1, 1, size=(n, k, 1)))]
        return np.concatenate(out)

    w3 = families(3, 100000)
    om, lam3, nn3, nrm = axis_stats(w3)
    longest = nn3[np.arange(len(w3)), np.argmax(nrm, axis=1)]
    r_long, r_min = np.max(longest / lam3), np.max(nn3.min(axis=1) / lam3)
    # explicit near-extremal family for the longest-axis rule: w1 = (1 + delta) e1, w2 = w3 = (cos a, sin a, 0)
    a, delta = 1e-2, 1e-3
    wf = np.array([[[1 + delta, 0, 0], [math.cos(a), math.sin(a), 0], [math.cos(a), math.sin(a), 0]]])
    _, lf, nf, _ = axis_stats(wf)
    check("H2a (87.1) X_j + X_k <= 3 lambda_v for the longest axis; the constant 3 is attained in the limit",
          r_long <= 3 + 1e-9 and nf[0, 0] / lf[0] > 2.99, "sup over 3e5 frames %.4f; explicit family %.4f" % (r_long, nf[0, 0] / lf[0]))
    # equilateral small triangle of equal lengths: all three N_i -> 2 lambda
    c = 1e-2
    tri = np.array([[[1, c * math.cos(t), c * math.sin(t)] for t in (0.0, 2 * math.pi / 3, 4 * math.pi / 3)]])
    _, lt, nt, _ = axis_stats(tri)
    check("H2b (Lemma K) min_i (X_j + X_k) <= 2 lambda_v, sharp: equal axes at a small equilateral triangle give 2 for every i",
          r_min <= 2 + 1e-9 and nt.min() / lt[0] > 1.999, "sup over 3e5 frames %.4f; triangle family %.4f" % (r_min, nt.min() / lt[0]))
    worst, sharp, worst_tr = 0.0, 0.0, 0.0
    for k in (2, 3, 4, 6):
        wk = families(k, 40000)
        om, lam, nn, nrm = axis_stats(wk)
        e2 = om[:, 0] * om[:, 1] + om[:, 0] * om[:, 2] + om[:, 1] * om[:, 2]
        tr = om.sum(axis=1)
        worst = max(worst, np.max(nn * nrm ** 2 / e2[:, None]), np.max(e2 / (lam * tr)))
        rec = (1 / lam) / np.sum(1 / nn, axis=1)
        worst = max(worst, rec.max())
        sharp = max(sharp, rec.max())
        trm = 1 / (om[:, 0] + om[:, 1]) + 1 / (om[:, 0] + om[:, 2]) + 1 / (om[:, 1] + om[:, 2])      # tr M^-1, M = (tr W) I - W
        worst_tr = max(worst_tr, np.max((trm + (k - 3) / tr) / np.sum(1 / nn, axis=1)))
        if k == 2:
            idd = np.max(np.abs(np.sum(1 / nn, axis=1) - (1 / om[:, 1] + 1 / om[:, 2])) * om[:, 1])
    check("H2c (chain of 87.1 kept in reciprocal form) N_i |w_i|^2 <= e_2(W) <= lambda tr W, hence 1/lambda <= sum_i 1/N_i, for k = 2, 3, 4, 6 axes",
          worst <= 1 + 1e-6 and sharp > 0.999, "largest ratio %.7f (bound 1, approached)" % worst)
    check("H2d for two axes sum_i 1/N_i = 1/omega_1 + 1/omega_2 exactly", idd < 1e-6, "max rel dev %.1e" % idd)
    rot = np.array([q.rot3(rng) for _ in range(2000)])
    worth = rot * np.exp(rng.uniform(-2, 2, size=(2000, 3, 1)))            # orthogonal axes of arbitrary lengths
    om, _, nn, _ = axis_stats(worth)
    eq = np.max(np.abs((1 / (om[:, 0] + om[:, 1]) + 1 / (om[:, 0] + om[:, 2]) + 1 / (om[:, 1] + om[:, 2])) / np.sum(1 / nn, axis=1) - 1))
    check("H2e (Lemma K', new) trace form tr M^-1 + (k - 3)/tr W <= sum_i 1/N_i with M = (tr W) I - W, i.e. tr(L_v^-1) <= sum_i (X_j + X_k)^-1; "
          "equality for orthogonal axes of any lengths and for k = 2",
          worst_tr <= 1 + 1e-6 and eq < 1e-10, "largest ratio %.7f over k = 2, 3, 4, 6; orthogonal frames: dev %.1e" % (worst_tr, eq))

    # ---- H3: Hopf fibres and m_2
    dev_f = dev_y = dev_r = 0.0
    phi = np.arange(256) * 2 * math.pi / 256
    for _ in range(40):
        m, q0 = q.qunit(rng), q.qunit(rng)
        av = rng.standard_normal(3)
        av /= np.linalg.norm(av)
        aq = np.concatenate([[0.0], av])
        kap = 10 ** rng.uniform(-1, 1.3)
        fib = np.cos(phi)[:, None] * q0 + np.sin(phi)[:, None] * q.qmul(q0, aq)
        img = q.qmul(q.qmul(fib, aq), q.qconj(fib))
        dev_y = max(dev_y, np.abs(img - img[0]).max())
        rho = math.hypot(m @ q0, m @ q.qmul(q0, aq))
        dev_f = max(dev_f, abs(np.mean(np.exp(kap * fib @ m)) / special.i0(kap * rho) - 1))
        ym = q.qmul(q.qmul(m, aq), q.qconj(m))
        dev_r = max(dev_r, abs(rho ** 2 - (1 + img[0] @ ym) / 2))
    check("H3a (87a) Hopf map q -> Ad(q)a: circle fibres, fibre average of exp(kappa m.q) equals I_0(kappa rho), rho^2 = (1 + <y, y_m>)/2 <= 1",
          max(dev_f, dev_y, dev_r) < 1e-10, "dev %.1e / %.1e / %.1e" % (dev_f, dev_y, dev_r))
    ks = np.concatenate([10 ** np.linspace(-3, 2.7, 80)])
    z4 = np.array([integrate.quad(lambda s, k=k: special.ive(0, k * math.sqrt(s)) * math.exp(k * (math.sqrt(s) - 1)), 0, 1,
                                  epsabs=0, epsrel=1e-12, limit=200)[0] for k in ks])
    dz = np.max(np.abs(z4 / (2 * special.ive(1, ks) / ks) - 1))
    mean_re = np.array([integrate.quad(lambda t, k=k: math.cos(t) * math.sin(t) ** 2 * math.exp(k * (math.cos(t) - 1)), 0, math.pi,
                                       epsabs=0, epsrel=1e-10, limit=200, points=[min(3.0, 8 / math.sqrt(k))])[0]
                        / integrate.quad(lambda t, k=k: math.sin(t) ** 2 * math.exp(k * (math.cos(t) - 1)), 0, math.pi,
                                         epsabs=0, epsrel=1e-10, limit=200, points=[min(3.0, 8 / math.sqrt(k))])[0] for k in ks])
    dm = np.max(np.abs(m2(ks) - (1 + ks / 2 * mean_re)))
    check("H3b (87a) int_(S^2) I_0(kappa rho) = Z_4 = 2 I_1/kappa; m_2 = kappa I_0/(2 I_1) = 1 + (kappa/2) E[Re U] <= 1 + kappa/2",
          dz < 1e-9 and dm < 1e-8 and np.all(m2(ks) <= 1 + ks / 2) and np.all(mean_re <= 1),
          "kappa in [1e-3, 500]: dev %.1e / %.1e; sup m_2/(1 + kappa/2) = %.4f" % (dz, dm, np.max(m2(ks) / (1 + ks / 2))))

    # ---- H4: Rice normalisation E[m_2(r m) r^-2] = 1/2
    worst = 0.0
    for m in (1e-3, 0.3, 1.0, 3.0, 10.0, 30.0):
        dens = lambda r: (r * r / m) * math.exp(-(r - m) ** 2 / 2) * special.ive(1, r * m)
        pts = [m, max(m - 3, 0.1), m + 3]
        nrm = integrate.quad(dens, 0, m + 40, points=pts, epsabs=0, epsrel=1e-12, limit=400)[0]
        val = integrate.quad(lambda r: m2(r * m) / (r * r) * dens(r), 0, m + 40, points=pts, epsabs=0, epsrel=1e-12, limit=400)[0]
        worst = max(worst, abs(nrm - 1), abs(val - 0.5))
    check("H4 (87a) Rice identity E[m_2(r|mu|) r^-2] = 1/2 for q ~ N(mu, I_4), |mu| from 1e-3 to 30", worst < 1e-9, "max dev %.1e" % worst)

    # ---- H5: tails for the observed frame, arbitrary means (Monte Carlo, 4e5 frames per scenario)
    n = 400000
    e0 = np.array([1.0, 0, 0, 0])
    scen = {"zero means": np.zeros((12, 4)), "random means |mu| ~ 2": 2 * q.qunit(rng, 12) * rng.uniform(0.5, 1.5, size=(12, 1)),
            "aligned means 3 e0 (holonomies near 1)": 3 * np.tile(e0, (12, 1))}
    ok = {1: True, 2: True, 3: True}
    top = {1: (0.0, 0, 0.0), 2: (0.0, 0, 0.0), 3: (0.0, 0, 0.0)}     # slot -> (largest ratio, events behind it, threshold)
    rep = {}
    slope = zero_x1 = zero_s12 = None
    for name, mu in scen.items():
        zs = mu + rng.standard_normal((n, 12, 4))
        rad, us, hol, g, w, lam = frame(zs)
        nfix = np.array([0.6, 0.0, 0.8])
        x1 = 4 * np.sum(np.cross(w[:, 1], nfix) ** 2, axis=1)                  # X_j for a fixed unit axis
        n0 = w[:, 0] / np.linalg.norm(w[:, 0], axis=1, keepdims=True)           # axis of loop 0 (independent of loops 1, 2)
        s12 = 4 * (np.sum(np.cross(w[:, 1], n0) ** 2, axis=1) + np.sum(np.cross(w[:, 2], n0) ** 2, axis=1))
        best = [0.0, 0.0, 0.0]
        for x in (0.02, 0.1, 0.5):
            for arr, bound, slot in ((x1, x / 2, 1), (s12, x * x / 8, 2), (lam, 1.5 * x * x, 3)):
                cnt = int(np.count_nonzero(arr <= x))
                p = cnt / n
                se = math.sqrt(max(p, 1 / n) / n)
                ok[slot] = ok[slot] and p - 4 * se <= bound
                best[slot - 1] = max(best[slot - 1], p / bound)
                if p / bound > top[slot][0]:
                    top[slot] = (p / bound, cnt, x)
        rep[name] = [round(float(v), 3) for v in best]
        if name == "zero means":
            zero_x1, zero_s12 = x1, s12
            p1, p2 = np.mean(lam <= 0.1), np.mean(lam <= 0.2)
            slope = math.log2(p2 / p1)
    INFO["H5 max ratio empirical/bound (X_j<=x vs x/2, X_j+X_k<=s vs s^2/8, lambda_v<=u vs 1.5u^2)"] = rep
    crit = "largest ratio %.3f at threshold %g (%d events, relative standard error %.0f%%); criterion p - 4 se <= bound"
    fmt = lambda t: crit % (t[0], t[2], t[1], 100 / math.sqrt(max(t[1], 1)))
    check("H5a (87a) P(X_j <= x | S) <= x/2 for a fixed axis, three mean scenarios (Monte Carlo)", ok[1], fmt(top[1]))
    check("H5b (87a) P(X_j + X_k <= s | S, loop i) <= s^2/8 (Monte Carlo; the smallest threshold has few events, see H5e)", ok[2], fmt(top[2]))
    check("H5c (87.2) P(lambda_v <= u | S) <= (3/2) u^2 <= (27/8) u^2 (Lemma K constant, a fortiori the packet's)", ok[3],
          "ratio to (3/2)u^2: " + fmt(top[3]))
    check("H5d (87a) exponent two is sharp: P(lambda_v <= u) scales like u^2 at zero means", 1.7 < slope < 2.3,
          "log2 P(0.2)/P(0.1) = %.3f" % slope)

    # zero means without the noise of rare events: U_e is Haar and independent of the radii, so X_j = 4 g_j V_j with V_j
    # uniform on [0, 1] (squared length of the projection of a Haar point of S^3 on a real two-plane), V_j and V_k are
    # independent of each other and of the radii, and given the radii both tails are elementary areas
    rng5 = np.random.default_rng(870005)        # separate generator: the main stream is not advanced
    n5 = 2000000
    a5 = 4.0 / np.sum(1.0 / rng5.chisquare(4, size=(n5, 4)), axis=1)      # 4 g_j
    b5 = 4.0 / np.sum(1.0 / rng5.chisquare(4, size=(n5, 4)), axis=1)      # 4 g_k
    ok5, zmax, rows5 = True, 0.0, {}
    for x in (0.02, 0.1, 0.5):
        c1 = np.minimum(1.0, x / a5)
        c2 = (x * x - np.maximum(x - a5, 0) ** 2 - np.maximum(x - b5, 0) ** 2 + np.maximum(x - a5 - b5, 0) ** 2) / (2 * a5 * b5)
        row = []
        for cond, bound, direct in ((c1, x / 2, zero_x1), (c2, x * x / 8, zero_s12)):
            est, se = float(np.mean(cond)), float(np.std(cond)) / math.sqrt(n5)
            pd = float(np.mean(direct <= x))
            sd = math.sqrt(max(pd, 1 / n) / n)
            zmax = max(zmax, abs(pd - est) / math.hypot(se, sd))
            ok5 = ok5 and est - 4 * se <= bound
            row += [round(est / bound, 4), round(se / bound, 4)]
        rows5["threshold %g" % x] = row
    INFO["H5e zero means, conditional estimator: ratio to x/2, its standard error, ratio to s^2/8, its standard error"] = rows5
    check("H5e (87a) zero means: X_j = 4 g_j V_j with V_j uniform on [0, 1] and independent of the radii, so P(X_j <= x) = E min(1, x/(4 g_j)) "
          "and P(X_j + X_k <= s) is the mean of an area; both bounds hold and are approached as x, s -> 0 (2e6 radii, no rare events)",
          ok5 and zmax < 4.5 and rows5["threshold 0.02"][0] > 0.99 and rows5["threshold 0.02"][2] > 0.98,
          "ratios at 0.02, 0.1, 0.5: one loop %s; two loops %s; the direct frames agree within %.1f standard errors"
          % (", ".join("%.4f" % rows5[k][0] for k in rows5), ", ".join("%.4f" % rows5[k][2] for k in rows5), zmax))


# ============================================================================ COL-87b

def q8_states(nlinks):
    return np.array(list(itertools.product(range(8), repeat=nlinks)))


def sec_87b():
    # ---- H6: exact enumeration of a Q8-valued Wilson pair on a triangle (512^2 pairs), genuine endpoint posterior
    idx = q8_states(3)
    xs = Q8[idx]                                               # (512, 3, 4)
    tplaq = qprod([xs[:, 0], xs[:, 1], xs[:, 2]])[:, 0]
    logphi = 0.7 * tplaq + np.log(1 + 0.5 * tplaq ** 2)
    gram = [xs[:, e] @ xs[:, e].T for e in range(3)]           # X_e . Y_e
    ssum = xs[:, None, :, :] + xs[None, :, :, :]               # S = X + Y, (512, 512, 3, 4)

    def posterior(beta, taus, z):
        lw = logphi[:, None] + logphi[None, :]
        for e in range(3):
            lw = lw + beta * gram[e] + ssum[:, :, e] @ z[e] - taus[e] * (2 + 2 * gram[e]) / 2
        p = np.exp(lw - lw.max())
        return p / p.sum()

    phi = np.exp(logphi)
    prod_law = np.outer(phi, phi) / phi.sum() ** 2
    d_prod = d_cov = d_off = d_var = d_t = 0.0
    for beta in (1.0, 4.0, 12.0):
        p = posterior(beta, [beta] * 3, np.zeros((3, 4)))
        d_prod = max(d_prod, np.abs(p - prod_law).max())
        mean = np.einsum("xy,xyea->ea", p, ssum)
        cov = np.einsum("xy,xyea,xyfb->eafb", p, ssum, ssum) - np.einsum("ea,fb->eafb", mean, mean)
        for e in range(3):
            d_cov = max(d_cov, np.abs(cov[e, :, e, :] - np.eye(4) / 2).max(), np.abs(mean).max())
            for f in range(3):
                if f != e:
                    d_off = max(d_off, np.abs(cov[e, :, f, :]).max())
        u = np.sum(ssum[:, :, 0] ** 2, axis=2) - 2             # |S_e|^2 - 2 = 2 X.Y on edge 0
        d_var = max(d_var, abs(np.sum(p * (u / 2) ** 2) - np.sum(p * u / 2) ** 2 - 0.25), abs(np.sum(p * u * u) - 1))
        tee = np.einsum("xy,xy,xya,xyb->ab", p, u - np.sum(p * u), ssum[:, :, 0], ssum[:, :, 0])
        d_t = max(d_t, np.abs(tee - np.eye(4) / 4).max())
    check("H6a (87b) at z = 0 and all precisions beta the posterior of the pair is exactly phi(X) phi(Y) (Q8 triangle, beta = 1, 4, 12)",
          d_prod < 1e-15, "max |posterior - product| = %.1e" % d_prod)
    check("H6b (87.3) E S_e = 0, Cov(S_e) = I_4/2 and vanishing off-diagonal link blocks at that posterior",
          d_cov < 1e-10 and d_off < 1e-10, "dev %.1e, off-diagonal %.1e" % (d_cov, d_off))
    check("H6c (87.4) Var(|S_e|^2/2) = 1/4; the source |S_e|^2 - 2 has variance 1 and T_ee = I_4/4",
          d_var < 1e-10 and d_t < 1e-10, "dev %.1e / %.1e" % (d_var, d_t))
    # persistence on a neighbourhood and failure of C/t along beta
    lows = []
    for beta in (4.0, 12.0):
        z = 0.05 * rng.standard_normal((3, 4))
        p = posterior(beta, [beta] * 3, z)
        mean = np.einsum("xy,xyea->ea", p, ssum)
        cov0 = np.einsum("xy,xya,xyb->ab", p, ssum[:, :, 0], ssum[:, :, 0]) - np.outer(mean[0], mean[0])
        lows.append(beta * np.linalg.eigvalsh(cov0)[-1])
    check("H6d (87b) the violation persists near z = 0: t ||Cov(S_e | z)|| grows like beta/2 at |z| ~ 0.1",
          lows[0] > 1.8 and lows[1] > 5.4, "beta ||Cov|| = %.3f (beta = 4), %.3f (beta = 12)" % tuple(lows))
    # degenerate graph (two parallel links): the off-diagonal block does not vanish, the single block still does its job
    i2 = q8_states(2)
    x2 = Q8[i2]
    ph2 = np.exp(0.7 * q.qmul(x2[:, 0], q.qconj(x2[:, 1]))[:, 0])
    ph2 /= ph2.sum()
    off = 2 * np.einsum("x,xa,xb->ab", ph2, x2[:, 0], x2[:, 1])
    dia = 2 * np.einsum("x,xa,xb->ab", ph2, x2[:, 0], x2[:, 0])
    check("H6e control: on a degenerate two-link ring the off-diagonal block of Cov(S) is non-zero while Cov(S_e) = I_4/2 still holds",
          np.abs(off).max() > 0.05 and np.abs(dia - np.eye(4) / 2).max() < 1e-13, "max |off-diagonal| = %.3f" % np.abs(off).max())


# ============================================================================ COL-88a

class Torus:
    """Three-dimensional torus; edge 3 v + mu runs from v to v + e_mu."""

    def __init__(self, dims):
        self.dims = tuple(dims)
        self.nv = int(np.prod(dims))
        self.ne = 3 * self.nv

    def vid(self, x):
        d = self.dims
        return ((x[0] % d[0]) * d[1] + (x[1] % d[1])) * d[2] + (x[2] % d[2])

    def coords(self, v):
        d = self.dims
        return [v // (d[1] * d[2]), (v // d[2]) % d[1], v % d[2]]

    def edge(self, x, mu):
        return 3 * self.vid(x) + mu

    def ends(self, e):
        x = self.coords(e // 3)
        y = list(x)
        y[e % 3] += 1
        return self.vid(x), self.vid(y)

    def loop(self, v, i):
        x = self.coords(v)
        out = []
        for mu, s in LOOP_STEPS[i]:
            if s > 0:
                out.append((self.edge(x, mu), 1))
                x[mu] += 1
            else:
                x[mu] -= 1
                out.append((self.edge(x, mu), -1))
        return out

    def incident(self, v):
        x = self.coords(v)
        out = []
        for mu in range(3):
            y = list(x)
            y[mu] -= 1
            out += [self.edge(x, mu), self.edge(y, mu)]
        return out


def dmat(tor, z):
    """Matrix (4|E| x 3|V|) of xi -> (xi_v z_e - z_e xi_u) for e = (v -> u)."""
    d = np.zeros((4 * tor.ne, 3 * tor.nv))
    eim = np.eye(4)[1:]
    for e in range(tor.ne):
        v, u = tor.ends(e)
        for a in range(3):
            d[4 * e:4 * e + 4, 3 * v + a] += q.qmul(eim[a], z[e])
            d[4 * e:4 * e + 4, 3 * u + a] -= q.qmul(z[e], eim[a])
    return d


def vertex_frames(tor, z):
    """L_v = sum_i g_i (I - Ad H_i)^T (I - Ad H_i) and lambda_v for every vertex of the field z (|E|, 4)."""
    rad = np.linalg.norm(z, axis=1)
    us = z / rad[:, None]
    lvs = np.zeros((tor.nv, 3, 3))
    for v in range(tor.nv):
        for i in range(3):
            lp = tor.loop(v, i)
            h = qprod([us[e] if s > 0 else q.qconj(us[e]) for e, s in lp])
            m = np.eye(3) - q.ad3(h)
            lvs[v] += m.T @ m / sum(rad[e] ** -2 for e, _ in lp)
    return np.array([np.linalg.eigvalsh(m)[0] for m in lvs]), lvs


class InvariantFunction:
    """h(z) = sum_p alpha_p sin(t_p) + (sum_p kappa_p t_p)^2 / (2 n_p) + sum_e b_e |z_e|^2, t_p = Re(z_a z_b z_c* z_d*)."""

    def __init__(self, tor):
        cols = [[], [], [], []]
        for v in range(tor.nv):
            x = tor.coords(v)
            for d1, d2 in ((0, 1), (0, 2), (1, 2)):
                x1, x2 = list(x), list(x)
                x1[d1] += 1
                x2[d2] += 1
                for c, e in zip(cols, (tor.edge(x, d1), tor.edge(x1, d2), tor.edge(x2, d1), tor.edge(x, d2))):
                    c.append(e)
        self.p = [np.array(c) for c in cols]
        npl = len(cols[0])
        self.alpha, self.kap, self.bet = rng.uniform(0.5, 1.5, npl), rng.standard_normal(npl), rng.uniform(0.1, 0.4, tor.ne)

    def value_grad(self, z):
        pa, pb, pc, pd = self.p
        za, zb, zc, zd = z[pa], z[pb], q.qconj(z[pc]), q.qconj(z[pd])
        ab, cd = q.qmul(za, zb), q.qmul(zc, zd)
        t = q.qmul(ab, cd)[:, 0]
        tot = self.kap @ t
        val = np.sum(self.alpha * np.sin(t)) + tot ** 2 / (2 * len(t)) + np.sum(self.bet * np.sum(z * z, axis=1))
        wgt = (self.alpha * np.cos(t) + self.kap * tot / len(t))[:, None]
        grad = 2 * self.bet[:, None] * z
        np.add.at(grad, pa, wgt * q.qconj(q.qmul(zb, cd)))
        np.add.at(grad, pb, wgt * q.qconj(q.qmul(cd, za)))
        np.add.at(grad, pc, wgt * q.qmul(zd, ab))
        np.add.at(grad, pd, wgt * q.qmul(ab, zc))
        return val, grad


def gauge_act(tor, z, gs):
    out = np.empty_like(z)
    for e in range(tor.ne):
        v, u = tor.ends(e)
        out[e] = q.qmul(q.qmul(gs[v], z[e]), q.qconj(gs[u]))
    return out


def vertical_bound(tor, z, b):
    """tr(D_b F^-1 D_b^T) and the majorant 12 sum_v lambda_v^-1 sum_(l at v) |b_l|^2 at the field z."""
    d = dmat(tor, z)
    db = dmat(tor, b)
    f = d.T @ d
    lhs = np.trace(db @ np.linalg.solve(f, db.T))
    lams, lvs = vertex_frames(tor, z)
    b2 = np.sum(b * b, axis=1)
    rhs = 12 * sum(b2[tor.incident(v)].sum() / lams[v] for v in range(tor.nv))
    rhs_tr = 4 * sum(b2[tor.incident(v)].sum() * np.trace(np.linalg.inv(lvs[v])) for v in range(tor.nv))
    return lhs, rhs, f, lams, lvs, db, rhs_tr


def sec_88a():
    tor = Torus((4, 4, 4))
    fun = InvariantFunction(tor)
    z = q.qunit(rng, tor.ne) * rng.uniform(0.6, 1.4, size=(tor.ne, 1))
    val, c = fun.value_grad(z)
    # ---- H8: Ward relation T D_z = D_c and its rate-weighted form
    gs = q.qunit(rng, tor.nv)
    inv = abs(fun.value_grad(gauge_act(tor, z, gs))[0] - val)
    w = rng.standard_normal(z.shape)
    fd = (fun.value_grad(z + 1e-6 * w)[0] - fun.value_grad(z - 1e-6 * w)[0]) / 2e-6
    check("H8a harness self-check: the test function is gauge invariant and its analytic gradient matches finite differences",
          inv < 1e-9 * max(1, abs(val)) and abs(fd - np.sum(c * w)) < 1e-6 * max(1, abs(fd)),
          "invariance %.1e, gradient %.1e" % (inv, abs(fd - np.sum(c * w))))
    n4 = 4 * tor.ne
    hess = np.zeros((n4, n4))
    eps = 1e-5
    for k in range(n4):
        dz = np.zeros(n4)
        dz[k] = eps
        dz = dz.reshape(-1, 4)
        hess[:, k] = (fun.value_grad(z + dz)[1] - fun.value_grad(z - dz)[1]).ravel() / (2 * eps)
    sym = np.abs(hess - hess.T).max()
    hess = (hess + hess.T) / 2
    dz_, dc_ = dmat(tor, z), dmat(tor, c)
    ward = np.abs(hess @ dz_ - dc_).max() / np.abs(dc_).max()
    far = max(np.abs(hess[:4, 4 * e:4 * e + 4]).max() for e in range(3 * tor.vid([2, 2, 2]), 3 * tor.vid([2, 2, 2]) + 3))
    check("H8b (88a) Ward relation T D_z = D_c for a gauge-invariant function with a non-local Hessian (4^3 torus, 768 x 192)",
          ward < 1e-6 and sym < 1e-5 and far > 1e-4, "max rel dev %.1e; far Hessian block %.1e" % (ward, far))
    v = rng.uniform(0.05, 0.25, tor.ne)
    sq = np.sqrt(np.repeat(v, 4))
    zp, cp, tp = z / np.sqrt(v)[:, None], c * np.sqrt(v)[:, None], sq[:, None] * hess * sq[None, :]
    dzp, dcp = dmat(tor, zp), dmat(tor, cp)
    wardp = np.abs(tp @ dzp - dcp).max() / np.abs(dcp).max()
    check("H8c (88a) rate-weighted Ward relation T' D_(z') = D_(c') with z' = A^-1/2 z, c' = A^1/2 c, T' = A^1/2 T A^1/2, independent v_e",
          wardp < 1e-6, "max rel dev %.1e" % wardp)
    shift = rng.standard_normal(z.shape)
    bad = np.abs(hess @ dz_ - dmat(tor, c + shift)).max() / np.abs(dc_).max()
    check("H8d control: the relation fails for a non-invariant function (h + linear term)", bad > 0.1, "rel dev %.2f" % bad)

    # ---- H9: (88.1)
    lhs, rhs, f, lams, lvs, _, rhs_tr = vertical_bound(tor, zp, cp)
    proj = dzp @ np.linalg.solve(f, dzp.T)
    direct = np.sum((tp @ proj) ** 2)
    lowf = np.linalg.eigvalsh(f - q.blkdiag(list(lvs)) / 4)[0]
    check("H9a (87a/88a) loop telescope F_z = D_z* D_z >= (1/4) diag_v L_v", lowf > -1e-9, "min eigenvalue of the difference %.2e" % lowf)
    check("H9b (88.1) ||T' Pi_(z')||_HS^2 = tr(D_(c') F^-1 D_(c')*) <= 12 sum_v lambda_v^-1 sum_(l at v) |c'_l|^2",
          abs(direct - lhs) < 1e-5 * lhs and lhs <= rhs_tr <= rhs,
          "direct %.6g, trace form %.6g, majorant %.6g; with tr(L_v^-1) in place of 3/lambda_v: %.6g" % (direct, lhs, rhs, rhs_tr))
    worst, trdev, worst_tr = 0.0, 0.0, 0.0
    for t in range(12):
        zz = rng.standard_normal((tor.ne, 4)) * np.exp(rng.uniform(-1.5, 1.5, size=(tor.ne, 1))) + (t % 3) * rng.standard_normal((tor.ne, 4))
        bb = rng.standard_normal((tor.ne, 4)) * np.exp(rng.uniform(-2, 2, size=(tor.ne, 1)))
        l2, r2, f2, lam2, lv2, db, r2tr = vertical_bound(tor, zz, bb)
        worst, worst_tr = max(worst, l2 / r2), max(worst_tr, l2 / r2tr, r2tr / r2)
        g = db.T @ db
        b2 = np.sum(bb * bb, axis=1)
        trdev = max(trdev, max(np.abs(g[3 * x:3 * x + 3, 3 * x:3 * x + 3] - b2[tor.incident(x)].sum() * np.eye(3)).max() for x in range(tor.nv)))
        if np.linalg.eigvalsh(f2 - q.blkdiag(list(lv2)) / 4)[0] < -1e-8 * np.abs(f2).max():
            worst = float("inf")
    check("H9c (88.1) for arbitrary fields b and anisotropic z: tr(D_b F^-1 D_b*) <= 4 sum_v tr(L_v^-1) sum |b_l|^2 <= 12 sum_v lambda_v^-1 sum |b_l|^2; "
          "(D_b* D_b)_vv = (sum_(l at v) |b_l|^2) I_3",
          worst <= 1 and worst_tr <= 1 and trdev < 1e-9, "largest ratio %.4f to the packet's majorant over 12 random pairs" % worst)

    # ---- H10: the two-plane identity and the harmonic form (Lemma H2)
    n = 4000
    zs = rng.standard_normal((n, 12, 4)) * np.exp(rng.uniform(-1.5, 1.5, size=(n, 12, 1))) + rng.standard_normal((1, 12, 4))
    rad, us, hol, g, w, lam = frame(zs)
    axes = [w[:, i] / np.linalg.norm(w[:, i], axis=1, keepdims=True) for i in range(3)]
    rnd = rng.standard_normal((n, 3))
    rnd /= np.linalg.norm(rnd, axis=1, keepdims=True)
    dev_x = dev_h = 0.0
    planes = {}
    for i in range(3):
        for j in range(3):
            if j == i:
                continue
            xj = 4 * np.sum(np.cross(w[:, j], axes[i]) ** 2, axis=1)
            ps = [plane_sq(us, rad, axes[i], j, m) for m in range(4)]
            planes[i, j] = ps
            for m in range(4):
                dev_x = max(dev_x, np.max(np.abs(4 * g[:, j] * ps[m] / rad[:, 4 * j + m] ** 2 / xj - 1)))
            dev_h = max(dev_h, np.max(np.abs(0.25 * sum(1 / p for p in ps) * xj - 1)))
    for j in range(3):
        xr = 4 * np.sum(np.cross(w[:, j], rnd) ** 2, axis=1)
        for m in range(4):
            dev_x = max(dev_x, np.max(np.abs(4 * g[:, j] * plane_sq(us, rad, rnd, j, m) / rad[:, 4 * j + m] ** 2 / xr - 1)))
    check("H10a (88a) X_j = g_j |(I - Ad H_j) n|^2 = 4 g_j |Pi_E z_e|^2 / r_e^2 for every edge e of loop j (both orientations)",
          dev_x < 1e-8, "max rel dev %.1e" % dev_x)
    check("H10b (Lemma HM, new) harmonic form 1/X_j = (1/4) sum_(e in j) |Pi_(E_e) z_e|^-2", dev_h < 1e-8, "max rel dev %.1e" % dev_h)
    dev_p = 0.0
    for t in range(25):
        for j in range(3):
            for m in range(4):
                fac = [f[t] for f in loop_factors(us, j)]
                one = np.array([1.0, 0, 0, 0])
                pre, post = qprod([one] + fac[:m]), qprod([one] + fac[m + 1:])
                nq = np.concatenate([[0.0], rnd[t]])
                ap, a = q.qmul(q.qmul(q.qconj(pre), nq), pre), q.qmul(q.qmul(post, nq), q.qconj(post))
                pi = (np.eye(4) + (q.lmat(ap) @ q.rmat(a) if SIGNS[j][m] > 0 else q.lmat(a) @ q.rmat(ap))) / 2
                ze = zs[t, 4 * j + m]
                dev_p = max(dev_p, np.abs(pi @ pi - pi).max(), np.abs(pi - pi.T).max(), abs(np.trace(pi) - 2),
                            abs(np.sum((pi @ ze) ** 2) - plane_sq(us[t:t + 1], rad[t:t + 1], rnd[t:t + 1], j, m)[0]) / (ze @ ze))
    check("H10c (88a) Pi_E is an orthogonal projection of rank two built from the other three directions of the loop and the axis only",
          dev_p < 1e-10, "max dev %.1e (300 planes)" % dev_p)

    # ---- H11: the pointwise bound (88.2) and its sharpened form
    def s48(pl):
        tot = 0.0
        for i in range(3):
            j, k = [x for x in range(3) if x != i]
            for pe in pl[i, j]:
                for pf in pl[i, k]:
                    tot = tot + 1 / (pe + pf)
        return tot

    ratio = (1 / lam) / s48(planes)
    rec = (1 / lam) / sum(1 / (4 * np.sum(np.cross(w[:, j], axes[i]) ** 2, axis=1) + 4 * np.sum(np.cross(w[:, k], axes[i]) ** 2, axis=1))
                          for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)))
    check("H11a (88.2) lambda_v^-1 <= 3 sum_(48 choices) (|Pi_E z_e|^2 + |Pi_F z_f|^2)^-1 pointwise", np.max(ratio) <= 3,
          "sup of lambda_v^-1 / sum_48 over 4000 frames: %.4f" % np.max(ratio))
    # corner where both steps are tight: one short edge per loop, one dominant axis, the other two axes parallel
    def corner(n, r1, r2, tilt, split):
        zs2 = q.qunit(rng, n * 12).reshape(n, 12, 4)
        base = np.array([1.0, 0, 0])
        for j in range(3):
            dirn = base + tilt * rng.standard_normal((n, 3)) * (1.0 if j == 0 else 0.0)
            if j > 0:
                dirn = base + tilt * np.array([0, 1.0, 0]) + split * tilt * rng.standard_normal((n, 3))
            dirn /= np.linalg.norm(dirn, axis=1, keepdims=True)
            ang = rng.uniform(0.6, 1.2, size=(n, 1))
            target = np.concatenate([np.cos(ang), np.sin(ang) * dirn], axis=1)
            fac = loop_factors(zs2, j)
            last = q.qmul(q.qconj(qprod(fac[:3])), target)
            zs2[:, 4 * j + 3] = last if SIGNS[j][3] > 0 else q.qconj(last)
            radii = np.ones((n, 4))
            radii[:, 1] = r1 if j == 0 else r2
            zs2[:, 4 * j:4 * j + 4] *= radii[:, :, None]
        return zs2

    zc = corner(4000, 1e-2, 1e-4, 1e-2, 1e-3)
    rad2, us2, hol2, g2, w2, lam2 = frame(zc)
    ax2 = [w2[:, i] / np.linalg.norm(w2[:, i], axis=1, keepdims=True) for i in range(3)]
    pl2 = {(i, j): [plane_sq(us2, rad2, ax2[i], j, m) for m in range(4)] for i in range(3) for j in range(3) if j != i}
    ratio2 = (1 / lam2) / s48(pl2)
    tr1, tr2 = linv_trace(w) / s48(planes), linv_trace(w2) / s48(pl2)
    check("H11b (sharpened 88.2, new) lambda_v^-1 <= tr(L_v^-1) <= sum_i (X_j + X_k)^-1 <= (1/4) sum_(48 choices) (...)^-1; the constant 1/4 is approached",
          max(np.max(tr1), np.max(tr2)) <= 0.25 * (1 + 1e-9) and np.max(rec) <= 1 + 1e-9 and np.max(ratio2) > 0.24
          and np.all(tr1 >= ratio * (1 - 1e-12)),
          "sup of tr(L_v^-1)/sum_48: generic %.4f, corner family %.4f; sup of lambda_v^-1/sum_48 in the corner %.4f (bound 0.25)" % (
              np.max(tr1), np.max(tr2), np.max(ratio2)))
    INFO["H11 sup of lambda_v^-1 / sum_48 and of tr(L_v^-1) / sum_48"] = {
        "generic frames": [float(np.max(ratio)), float(np.max(tr1))], "corner family": [float(np.max(ratio2)), float(np.max(tr2))],
        "packet constant for lambda_v^-1": 3, "sharpened constant for tr(L_v^-1)": 0.25}

    # ---- H12: incidence of the three loops
    ok, detail = True, []
    for dims in ((4, 4, 4), (4, 5, 6), (5, 5, 5), (6, 6, 6)):
        t2 = Torus(dims)
        mm = np.zeros((t2.ne, t2.ne), dtype=int)
        cover = np.zeros(t2.ne, dtype=int)
        for x in range(t2.nv):
            le = [e for i in range(3) for e, _ in t2.loop(x, i)]
            inc = t2.incident(x)
            ok = ok and len(set(le)) == 12 and len(set(inc)) == 6 and set(inc) <= set(le)
            ok = ok and all({t2.loop(x, i)[0][0], t2.loop(x, i)[3][0]} <= set(inc) for i in range(3))
            cover[le] += 1
            mm[np.ix_(inc, le)] += 1
        ok = ok and np.all(mm.sum(axis=1) == 24) and np.all(mm.sum(axis=0) == 24) and np.all(cover == 4) and np.all(np.diag(mm) == 2)
        detail.append("%dx%dx%d" % dims)
    terms = [(i, e, f) for i in range(3) for e in range(4) for f in range(4)]
    check("H12 (88a) twelve distinct loop edges containing the six incident links; every link in loops at four bases; row and column sums of M equal 24; M_ll = 2; each loop edge chosen in 8 of the 48 terms",
          ok and len(terms) == 48 and 2 * 4 == 8, "tori " + ", ".join(detail))

    # ---- H13: Gaussian conjugation and the Hardy inequality (88.3)
    xg, wg = np.polynomial.hermite_e.hermegauss(10)
    wg = wg / wg.sum()
    pts = np.array(list(itertools.product(xg, repeat=4)))
    wts = np.prod(np.array(list(itertools.product(wg, repeat=4))), axis=1)
    dev_c, worst_h, selfc = 0.0, 0.0, 0.0
    for trial in range(14):
        te, tf = 10 ** rng.uniform(-0.7, 0.7, size=2)
        sg2 = np.array([te, te, tf, tf])
        mean = rng.standard_normal(4) * (0.0 if trial < 2 else rng.uniform(0.2, 2.5))
        c0, c1, qm = rng.standard_normal(), rng.standard_normal(4), rng.standard_normal((4, 4)) * (trial % 3 > 0)
        qm = (qm + qm.T) / 2
        if trial == 0:
            c0, c1, qm, sg2 = 1.0, np.zeros(4), np.zeros((4, 4)), np.full(4, te)

        def bval(x):
            return c0 + x @ c1 + np.einsum("na,ab,nb->n", x, qm, x)

        x = mean + np.sqrt(sg2) * pts
        b = bval(x)
        gb = c1 + 2 * x @ qm
        sc = (x - mean) / sg2
        lhs_c = wts @ np.sum((gb - b[:, None] * sc / 2) ** 2, axis=1)
        grad2, b2 = wts @ np.sum(gb * gb, axis=1), wts @ (b * b)
        rhs_c = grad2 + (1 / te + 1 / tf if trial else 2 / te) * b2 - 0.25 * wts @ (np.sum(sc * sc, axis=1) * b * b)
        dev_c = max(dev_c, abs(lhs_c - rhs_c) / rhs_c)

        def integrand(s):
            den = 1 + 2 * s * sg2
            pref = np.prod(den ** -0.5) * math.exp(-s * np.sum(mean ** 2 / den))
            return pref * (wts @ bval(mean / den + np.sqrt(sg2 / den) * pts) ** 2)

        hardy = integrate.quad(integrand, 0, np.inf, epsabs=0, epsrel=1e-10, limit=400)[0]
        bound = grad2 + (1 / te + 1 / tf if trial else 2 / te) * b2
        worst_h = max(worst_h, hardy / bound)
        if trial == 0:
            selfc = abs(hardy - 1 / (2 * te)) * 2 * te
    check("H13a (88.3) conjugation identity int |grad(b sqrt(gamma))|^2 dx = int (|grad b|^2 + (1/t_e + 1/t_f) b^2 - |Sigma^-1 (x - m)|^2 b^2 / 4) dgamma",
          dev_c < 1e-10, "max rel dev %.1e, 14 polynomials, shifted anisotropic Gaussians" % dev_c)
    check("H13b (88.3) int b^2/|x|^2 dgamma <= int |grad b|^2 dgamma + (1/t_e + 1/t_f) int b^2 dgamma (arbitrary mean, exact quadrature)",
          worst_h <= 1 and selfc < 1e-8, "largest ratio %.4f; self-check E|x|^-2 = 1/(2t): %.1e" % (worst_h, selfc))
    # sharpness of the constant one: b = (|x|^2 + eps^2)^-1/2, centred isotropic Gaussian of variance t = 1 (radial integrals, w = r^2)
    def radial(fn, eps):
        lo, hi = math.log(eps * eps) - 45, math.log(80.0)
        return integrate.quad(lambda y: fn(math.exp(y)) * math.exp(y), lo, hi, epsabs=0, epsrel=1e-11, limit=2000,
                              points=[math.log(eps * eps), 0.0])[0]

    rows = []
    for eps in (1e-2, 1e-6, 1e-12):
        e2 = eps * eps
        lhs = radial(lambda w_: 0.25 * math.exp(-w_ / 2) / (w_ + e2), eps)
        gr = radial(lambda w_: 0.25 * w_ * w_ / (w_ + e2) ** 3 * math.exp(-w_ / 2), eps)
        bb = radial(lambda w_: 0.25 * w_ / (w_ + e2) * math.exp(-w_ / 2), eps)
        closed = 0.25 * math.exp(e2 / 2) * special.exp1(e2 / 2)
        rows.append((lhs, gr, bb, abs(lhs / closed - 1)))
    lhs, gr, bb, _ = rows[-1]
    check("H13c (88.3) the Hardy constant one is sharp: b = (|x|^2 + eps^2)^-1/2 violates the inequality with 0.9 |grad b|^2 at eps = 1e-12, never with 1",
          all(r[0] <= r[1] + 2 * r[2] for r in rows) and lhs > 0.9 * gr + 2 * bb and max(r[3] for r in rows) < 1e-8,
          "ratio to the true right side %.4f; to the 0.9-version %.4f" % (lhs / (gr + 2 * bb), lhs / (0.9 * gr + 2 * bb)))

    # ---- H14: the chain (88.2) + (88.3) + counting on a genuine Gaussian-mixture posterior over the twelve loop edges
    kst, nmc, chunk = 10, 300000, 25000
    sf = (q.qunit(rng, kst * 12) + q.qunit(rng, kst * 12)).reshape(kst, 48)       # S_e = X_e + Y_e, |S_e| <= 2
    pk, uk = rng.dirichlet(np.full(kst, 2.0)), rng.standard_normal(kst)
    tau, v = rng.uniform(0.3, 1.5, 12), rng.uniform(0.05, 0.25, 12)
    tau4, v4 = np.repeat(tau, 4), np.repeat(v, 4)
    lsel = (0, 5)
    feat = {l: (sf[:, 4 * l:4 * l + 4, None] * sf[:, None, :]).reshape(kst, 192) for l in lsel}
    acc = {l: [0.0, 0.0, np.zeros(12), 0.0, 0.0, 0.0] for l in lsel}
    for _ in range(nmc // chunk):
        ks = rng.choice(kst, size=chunk, p=pk)
        zz = tau4 * sf[ks] + np.sqrt(tau4) * rng.standard_normal((chunk, 48))
        lw = zz @ sf.T - 0.5 * (sf ** 2) @ tau4 + np.log(pk)
        p = np.exp(lw - lw.max(axis=1, keepdims=True))
        p /= p.sum(axis=1, keepdims=True)
        hbar = p @ uk
        du = p * (uk[None, :] - hbar[:, None])
        sbar, cc = p @ sf, du @ sf
        fr_ = frame((zz / np.sqrt(v4)).reshape(chunk, 12, 4))
        lamz, trz = fr_[-1], linv_trace(fr_[4])
        for l in lsel:
            cl, sl = cc[:, 4 * l:4 * l + 4], sbar[:, 4 * l:4 * l + 4]
            tl = (du @ feat[l]).reshape(chunk, 4, 48) - cl[:, :, None] * sbar[:, None, :] - sl[:, :, None] * cc[:, None, :]
            c2 = np.sum(cl * cl, axis=1)
            smp = v[l] * c2 / lamz
            a = acc[l]
            a[0] += smp.sum()
            a[1] += (smp ** 2).sum()
            a[2] += np.sum(tl ** 2, axis=1).reshape(chunk, 12, 4).sum(axis=(0, 2))
            a[3] += c2.sum()
            a[4] += (v[l] * c2 * trz).sum()
            a[5] += ((v[l] * c2 * trz) ** 2).sum()
    out = {}
    ok24 = ok2 = True
    for l in lsel:
        a = acc[l]
        lhs = a[0] / nmc
        se = math.sqrt(max(a[1] / nmc - lhs ** 2, 0) / nmc)
        base = float(np.sum(v[l] * v * a[2] / nmc + (v / tau) * v[l] * a[3] / nmc))
        lhs_tr = a[4] / nmc
        se_tr = math.sqrt(max(a[5] / nmc - lhs_tr ** 2, 0) / nmc)
        out["link %d" % l] = {"E[lambda^-1 |c'_l|^2]": float(lhs), "standard error": float(se), "E[tr(L^-1) |c'_l|^2]": float(lhs_tr),
                              "standard error (trace)": float(se_tr), "sum_e [v_l v_e H_le + (v_e/tau_e) v_l R_l]": base,
                              "ratio": float(lhs / base), "ratio (trace)": float(lhs_tr / base)}
        ok24 = ok24 and lhs - 5 * se <= 24 * base
        ok2 = ok2 and lhs_tr + 5 * se_tr <= 2 * base
    INFO["H14 mixture posterior on the twelve loop edges"] = out
    check("H14a (88a) E[lambda_v^-1 |c'_l|^2] <= 24 sum_e [v_l v_e H_le + (v_e/tau_e) v_l R_l] on a 10-state Gaussian-mixture posterior (3e5 samples)",
          ok24, "empirical constant %s" % ", ".join("%.3f" % o["ratio"] for o in out.values()))
    check("H14b (sharpened, new) E[tr(L_v^-1) |c'_l|^2] <= 2 sum_e [...] (constants 1/4 x 8, for the trace, in place of 3 x 8 for lambda_v^-1)",
          ok2, "empirical constant %s against 2" % ", ".join("%.3f" % o["ratio (trace)"] for o in out.values()))


# ============================================================================ COL-88b, 88c

def discrete_stats(sv, uv, logp, tau, n=64, span=7.5, block=60000):
    """Expectations over the observation z for a finite hidden-state model, by the trapezoid rule on a product grid.

    sv (K, E): scalar marks S_e of the K hidden states; uv (K, m): m sources; logp (K,): normalised log weights;
    tau (E,): precisions, Z_e = tau_e S_e + B_(tau_e). With h = E[U|z], c = grad_z h (posterior covariance of U and S),
    T = Hess_z h (third cumulant) and C = Cov(S|z) the function returns
    V (m,), R (m, E), H (m, E, E), D (m, E, E): V = E Var(U|z), R_l = E c_l^2, H_le = E T_le^2, D_le = E[c_l C_le c_e]."""
    tau = np.asarray(tau, float)
    ne, m = sv.shape[1], uv.shape[1]
    half = np.max(np.abs(sv)) * tau + span * np.sqrt(tau)
    axes = [np.linspace(-half[e], half[e], n) for e in range(ne)]
    wax = [np.exp(-axes[e] ** 2 / (2 * tau[e])) / math.sqrt(2 * math.pi * tau[e]) * (2 * half[e] / (n - 1)) for e in range(ne)]
    grid = np.stack([a.ravel() for a in np.meshgrid(*axes, indexing="ij")], axis=1)
    wgrid = np.prod(np.stack([a.ravel() for a in np.meshgrid(*wax, indexing="ij")], axis=1), axis=1)
    pairs = (sv[:, :, None] * sv[:, None, :]).reshape(len(sv), ne * ne)
    const = logp - 0.5 * (sv ** 2) @ tau
    vv, rr, hh, dd = np.zeros(m), np.zeros((m, ne)), np.zeros((m, ne, ne)), np.zeros((m, ne, ne))
    for start in range(0, len(grid), block):
        zz, ww = grid[start:start + block], wgrid[start:start + block]
        p = np.exp(zz @ sv.T + const)
        gz = p.sum(axis=1)
        p /= gz[:, None]
        ww = ww * gz
        s = p @ sv
        ess = (p @ pairs).reshape(-1, ne, ne)
        cov = ess - s[:, :, None] * s[:, None, :]
        for j in range(m):
            u = uv[:, j]
            h = p @ u
            c = (p * u) @ sv - h[:, None] * s
            t = ((p * u) @ pairs).reshape(-1, ne, ne) - h[:, None, None] * ess - c[:, :, None] * s[:, None, :] - s[:, :, None] * c[:, None, :]
            vv[j] += ww @ (p @ (u * u) - h * h)
            rr[j] += ww @ (c * c)
            hh[j] += np.einsum("n,nle->le", ww, t * t)
            dd[j] += np.einsum("n,nl,nle,ne->le", ww, c, cov, c)
    return vv, rr, hh, dd


def z2_pair(nl, logphi, beta):
    """Z_2-valued pair (X, Y) on nl links with weight phi(X) phi(Y) exp(beta sum_e X_e Y_e); marks S_e = X_e + Y_e."""
    st = np.array(list(itertools.product((-1.0, 1.0), repeat=2 * nl)))
    xs, ys = st[:, :nl], st[:, nl:]
    logp = logphi(xs) + logphi(ys) + beta * np.sum(xs * ys, axis=1)
    logp -= special.logsumexp(logp)
    return xs, ys, logp


def plus_source(wfun, xs, ys, logp):
    """W_+ = (w(X) + w(Y))/2 for the centred normalised w, and d(w) = 1 - E[w(X) w(Y)]."""
    p = np.exp(logp)
    wx, wy = wfun(xs), wfun(ys)
    mean = p @ wx
    sd = math.sqrt(p @ (wx - mean) ** 2)
    wx, wy = (wx - mean) / sd, (wy - mean) / sd
    return (wx + wy) / 2, 1 - p @ (wx * wy)


def fd4(fn, x, d):
    return (8 * (fn(x + d) - fn(x - d)) - (fn(x + 2 * d) - fn(x - 2 * d))) / (12 * d)


def onelink_stats(beta, tau, nth=128, ns=360):
    """Continuous SU(2) one-link pair with density exp(beta X.Y): S = X + Y = l omega, l = 2 cos(theta/2), omega Haar.

    Sources phi(theta) in (cos theta, cos^2 theta): h(z) = H(|z|), c = H' zhat, T = H'' zhat zhat^T + (H'/s)(I - zhat zhat^T),
    C = m' zhat zhat^T + (m/s)(I - zhat zhat^T). Returns per source (V, R, H_ee, D_ee, E[3 H'^2/s^2]), for the linear source
    S_0 the pair (V, R), the normalisation of the radial law of s = |z|, m'(0) and E||Cov(S|z)|| = E max(m', m/s)."""
    xt, wt = np.polynomial.legendre.leggauss(nth)
    th = (xt + 1) * math.pi / 2
    pw = wt * np.sin(th) ** 2 * np.exp(beta * (np.cos(th) - 1))
    pw /= pw.sum()
    ell = 2 * np.cos(th / 2)
    smax = 2 * tau + 9 * math.sqrt(tau)
    xs, ws = np.polynomial.legendre.leggauss(ns)
    s = (xs + 1) * smax / 2
    kap = s[:, None] * ell[None, :]
    i1 = special.ive(1, kap)
    aa = special.ive(2, kap) / i1
    lw = np.log(pw)[None, :] - tau * ell ** 2 / 2 + np.log(2 * i1 / kap) + kap
    p = np.exp(lw)
    mix = p.sum(axis=1)
    p /= mix[:, None]
    dens = s ** 3 / (2 * tau ** 2) * np.exp(-s ** 2 / (2 * tau)) * mix * ws * smax / 2
    g, dg = ell * aa, ell ** 2 * (1 - 3 * aa / kap - aa * aa)
    mean = lambda f: np.sum(p * f, axis=1)
    mg, mgg = mean(g), mean(g * g)
    m1 = mean(dg) + mgg - mg ** 2
    out = {"norm": dens.sum(), "lin": (dens @ ((m1 + 3 * mg / s) / 4), dens @ ((m1 ** 2 + 3 * (mg / s) ** 2) / 4)),
           "avg_cov": float(dens @ np.maximum(m1, mg / s)),
           "m1_at_0": float(np.sum(pw * np.exp(-tau * ell ** 2 / 2) * ell ** 2) / np.sum(pw * np.exp(-tau * ell ** 2 / 2)) / 4)}
    for name, phi in (("cos", np.cos(th)), ("cos2", np.cos(th) ** 2)):
        ph, pg = mean(phi), mean(phi * g)
        h1 = pg - ph * mg
        h2 = mean(phi * dg) - ph * mean(dg) + mean(phi * g * g) - 2 * pg * mg - ph * mgg + 2 * ph * mg ** 2
        out[name] = np.array([dens @ (mean(phi * phi) - ph ** 2), dens @ h1 ** 2, dens @ (h2 ** 2 + 3 * h1 ** 2 / s ** 2),
                              dens @ (h1 ** 2 * m1), dens @ (3 * h1 ** 2 / s ** 2)])
    return out


def clock_weights(ygrid, shift):
    """Trapezoid weights f(y - shift) of the logistic offsets on an integer grid, and their u-derivative times beta."""
    x = ygrid - shift
    w = sig(x) * (1 - sig(x))
    return w, -(1 - 2 * sig(x)) * w


def sec_88bc():
    # ---- H15: (88.5) by finite differences on an exact non-product model (Z_2 Wilson pair on a triangle, distinct precisions)
    beta = 0.7
    xs, ys, logp = z2_pair(3, lambda x: 0.6 * x[:, 0] * x[:, 1] * x[:, 2] + 0.3 * x[:, 0] - 0.2 * x[:, 1], beta)
    sv = xs + ys
    wplus, dw = plus_source(lambda x: x[:, 0] * x[:, 1] * x[:, 2], xs, ys, logp)
    uv = np.stack([wplus, xs[:, 0] * ys[:, 1] + 0.5 * xs[:, 2]], axis=1)
    tau0 = np.array([0.35, 0.5, 0.6])
    base = discrete_stats(sv, uv, logp, tau0, n=72)
    dev_v = dev_r = dev_wrong = 0.0
    drift = 0.0
    for e in range(3):
        def at(x, e=e):
            t = tau0.copy()
            t[e] = x
            vv, rr, _, _ = discrete_stats(sv, uv, logp, t, n=72)
            return np.concatenate([vv, rr.ravel()])
        der = fd4(at, tau0[e], 0.01)
        dv, dr = der[:2], der[2:].reshape(2, 3)
        dev_v = max(dev_v, np.max(np.abs(dv + base[1][:, e]) / base[1][:, e]))
        target = base[2][:, :, e] - 2 * base[3][:, :, e]
        scale = np.abs(base[2][:, :, e]) + np.abs(base[3][:, :, e])
        dev_r = max(dev_r, np.max(np.abs(dr - target) / scale))
        dev_wrong = max(dev_wrong, np.max(np.abs(dr - (base[2][:, :, e] - base[3][:, :, e])) / scale))
        drift = max(drift, np.max(np.abs(base[3][:, :, e]) / scale))
    check("H15a (88.5) d/dtau_e V_U = -R_e by finite differences, exact Z_2 triangle pair with a non-product weight (two sources, three edges)",
          dev_v < 3e-6, "max rel dev %.1e" % dev_v)
    check("H15b (88.5) d/dtau_e R_l = H_le - 2 E[c_l C_le c_e] for all nine pairs (l, e), including l = e",
          dev_r < 3e-6, "max rel dev %.1e" % dev_r)
    check("H15c control: the identity fails with the factor 1 in place of 2 (the drift term is not small in this model)",
          dev_wrong > 1e-2, "rel dev of the wrong version %.3f; largest drift share %.3f" % (dev_wrong, drift))
    pr = np.exp(logp)
    var_u = pr @ wplus ** 2 - (pr @ wplus) ** 2
    vend = discrete_stats(sv, uv, logp, np.full(3, beta), n=72)[0][0]
    check("H15d (section 0) Var(W_+) = 1 - d/2 and V_(W_+)(beta, beta, beta) = d/2 on the same model",
          abs(var_u - (1 - dw / 2)) < 1e-12 and abs(vend - dw / 2) < 1e-8, "d(w) = %.6f, V at the terminal precision %.8f" % (dw, vend))

    # ---- H16: the diagonal case on the continuous SU(2) one-link pair (unit quaternions, Gaussian marks in R^4)
    b1, t1 = 1.5, 0.8
    st0 = onelink_stats(b1, t1)
    der = {k: fd4(lambda x, k=k: np.asarray(onelink_stats(b1, x)[k]), t1, 0.02) for k in ("cos", "cos2", "lin")}
    d_v = max(abs(der[k][0] + st0[k][1]) / st0[k][1] for k in ("cos", "cos2", "lin"))
    d_r = max(abs(der[k][1] - (st0[k][2] - 2 * st0[k][3])) / (st0[k][2] + abs(st0[k][3])) for k in ("cos", "cos2"))
    check("H16a (88.5) continuous SU(2) one-link pair: dV/dtau = -R (three sources) and dR/dtau = H_ee - 2 E[c^T C_ee c] (l = e)",
          abs(st0["norm"] - 1) < 1e-10 and d_v < 1e-6 and d_r < 1e-6, "rel dev %.1e / %.1e; radial law normalised to %.1e" % (d_v, d_r, abs(st0["norm"] - 1)))
    a_b = float(bessel_ratio(b1))
    ends = (onelink_stats(b1, 1e-9)["lin"][0], onelink_stats(b1, b1)["lin"][0])
    check("H16b (section 0) one-link W_+ = S_0: V(0) = (1 + A)/2 = 1 - d/2 and V(beta) = (1 - A)/2 = d/2 with d = 1 - I_2(beta)/I_1(beta)",
          abs(ends[0] - (1 + a_b) / 2) < 1e-7 and abs(ends[1] - (1 - a_b) / 2) < 1e-9, "dev %.1e / %.1e" % (abs(ends[0] - (1 + a_b) / 2), abs(ends[1] - (1 - a_b) / 2)))
    # ---- H7 (87b, placed here because it uses the same quadrature): Cov(S | z = 0, tau = t) = (1 + A(beta - t))/2 I_4
    dev7 = max(abs(onelink_stats(bb, tt)["m1_at_0"] - (1 + float(bessel_ratio(bb - tt))) / 2) for bb, tt in ((2.0, 0.5), (6.0, 6.0), (12.0, 3.0), (12.0, 12.0)))
    check("H7 (87b, extension) continuous one-link pair: Cov(S | z = 0, t) = (1 + I_2/I_1(beta - t))/2 I_4 >= I_4/2 for every t <= beta",
          dev7 < 1e-10, "max dev %.1e; at t = beta the value is exactly 1/2" % dev7)

    avg = {"beta = %g" % bb: [round(tt * onelink_stats(bb, tt)["avg_cov"], 4) for tt in bb * np.array([0.02, 0.1, 0.3, 0.6, 1.0])]
           for bb in (4.0, 16.0, 64.0)}
    INFO["H7b t E||Cov(S | Z_t)|| at t/beta = 0.02, 0.1, 0.3, 0.6, 1 (continuous one-link pair)"] = avg
    top = max(max(v) for v in avg.values())
    check("H7b (87b, averaged form) continuous one-link pair: t E||Cov(S | Z_t)|| stays bounded for t <= beta, beta = 4, 16, 64, "
          "while the pointwise value at z = 0 is t (1 + A(beta - t))/2", top < 1.5, "largest value %.3f" % top)
    # ---- H7c (Lemma E): the estimator Z_e/tau_e has mean square error 4/tau_e, so E tr Cov(S_e | Z) <= 4/tau_e and
    # E Var(a.S_e | Z) <= 1/tau_e for a unit vector a, for any law of the hidden pair and any precision vector
    lem_c = max(tt * onelink_stats(bb, tt)["lin"][0] for bb in (4.0, 16.0, 64.0) for tt in bb * np.array([0.02, 0.1, 0.3, 0.6, 1.0]))
    lem_z, lem_prior = 0.0, True
    prior_var = np.exp(logp) @ sv ** 2 - (np.exp(logp) @ sv) ** 2
    for tvec in ([0.35, 0.5, 0.6], [0.05, 1.2, 0.7], [1.5, 0.2, 1.0]):
        post = discrete_stats(sv, sv, logp, np.array(tvec), n=96)[0]           # E Var(S_e | Z), the marks as sources
        lem_z = max(lem_z, float(np.max(np.array(tvec) * post)))
        lem_prior = lem_prior and bool(np.all(post <= prior_var + 1e-12))
    check("H7c (Lemma E, averaged form of the withdrawn conjecture) tau_e E Var(a.S_e | Z) <= 1, i.e. E tr Cov(S_e | Z) <= 4/tau_e: "
          "continuous one-link pair (beta = 4, 16, 64) and the Z_2 triangle pair with a non-product weight (three precision vectors)",
          lem_c <= 1 and lem_z <= 1 and lem_prior, "largest tau E Var: %.4f (continuous, per coordinate), %.4f (Z_2 triangle)" % (lem_c, lem_z))

    # ---- H17: pointwise backward equations behind (88.5), non-abelian Q8 two-link pair, per-link precisions, marks in R^8
    x2 = Q8[q8_states(2)]
    tx = q.qmul(x2[:, 0], q.qconj(x2[:, 1]))[:, 0]
    lph = 0.6 * tx + np.log(1 + 0.4 * tx ** 2)
    lp = (lph[:, None] + lph[None, :] + 0.8 * (x2[:, 0] @ x2[:, 0].T + x2[:, 1] @ x2[:, 1].T)).ravel()
    s8 = (x2[:, None] + x2[None, :]).reshape(4096, 8)
    srcs = [(tx[:, None] + tx[None, :]).ravel(), (x2[:, None, 0, 1] * x2[None, :, 1, 2]).ravel() + 0.3 * s8[:, 0]]
    sq8 = s8 ** 2

    def moments(z, tau, u):
        lw = lp + s8 @ z - 0.5 * (sq8[:, :4].sum(axis=1) * tau[0] + sq8[:, 4:].sum(axis=1) * tau[1])
        p = np.exp(lw - lw.max())
        p /= p.sum()
        h, s = p @ u, p @ s8
        c = (p * u) @ s8 - h * s
        ess = s8.T @ (p[:, None] * s8)
        t = s8.T @ ((p * u)[:, None] * s8) - h * ess - np.outer(c, s) - np.outer(s, c)
        return h, s, c, t, ess - np.outer(s, s)

    res1 = res2 = selfc = 0.0
    for trial in range(4):
        z = rng.standard_normal(8) * 0.8
        tau = np.array([0.4, 0.9]) if trial % 2 == 0 else np.array([1.3, 0.2])
        for u in srcs:
            h, s, c, t, cov = moments(z, tau, u)
            dirn = rng.standard_normal(8)
            selfc = max(selfc, abs(fd4(lambda x: moments(z + x * dirn, tau, u)[0], 0.0, 1e-3) - c @ dirn) / (1e-12 + abs(c @ dirn)))
            for e in range(2):
                be = slice(4 * e, 4 * e + 4)

                def tau_shift(x, e=e):
                    tt = tau.copy()
                    tt[e] += x
                    m = moments(z, tt, u)
                    return np.concatenate([[m[0]], m[2]])

                dtau = fd4(tau_shift, 0.0, 2e-3)
                lap = np.zeros(8)
                hh = 0.02
                for a in range(4 * e, 4 * e + 4):
                    ea = np.zeros(8)
                    ea[a] = hh
                    lap += (-moments(z + 2 * ea, tau, u)[2] + 16 * moments(z + ea, tau, u)[2] - 30 * c
                            + 16 * moments(z - ea, tau, u)[2] - moments(z - 2 * ea, tau, u)[2]) / (12 * hh * hh)
                r1 = dtau[0] + c[be] @ s[be] + 0.5 * np.trace(t[be, be])
                res1 = max(res1, abs(r1) / (abs(dtau[0]) + abs(c[be] @ s[be]) + 0.5 * abs(np.trace(t[be, be]))))
                for l in range(2):
                    bl = slice(4 * l, 4 * l + 4)
                    terms = [dtau[1:][bl], t[bl, be] @ s[be], 0.5 * lap[bl], cov[bl, be] @ c[be]]
                    res2 = max(res2, np.abs(sum(terms)).max() / max(np.abs(x).max() for x in terms))
    check("H17a (88b) pointwise: d_(tau_e) h + c_e.s_e + (1/2) tr T_ee = 0, i.e. dh = c_e.dW_e (Q8 two-link pair, 4096 hidden states)",
          res1 < 1e-6 and selfc < 1e-6, "max relative residual %.1e; gradient self-check %.1e" % (res1, selfc))
    check("H17b (88b) pointwise: d_(tau_e) c_l + T_le s_e + (1/2) Lap_e c_l + C_le c_e = 0, i.e. dc_l = T_le dW_e - C_le c_e dtau_e, for l = e and l != e",
          res2 < 1e-6, "max relative residual %.1e" % res2)

    # ---- H18: the logistic clock
    worst = 0.0
    okb = True
    for beta in (0.5, 1.0, 7.0):
        v = lambda x: (x / beta) * (1 - x / beta)
        fy = lambda y: sig(y) * (1 - sig(y))
        pu = lambda x, u: fy(np.log(x / (beta - x)) - u / beta) / (beta * v(x))
        x = beta * sig(np.linspace(-30, 30, 4001))
        for u in (-3.0 * beta, 0.4, 5.0 * beta):
            tot = integrate.quad(lambda y: fy(y - u / beta), -60, 60, epsabs=0, epsrel=1e-12, limit=400)[0]
            cdf = integrate.quad(lambda t: pu(t, u), 1e-200, 0.3 * beta, epsabs=0, epsrel=1e-11, limit=400)[0]
            worst = max(worst, abs(tot - 1), abs(cdf - sig(math.log(0.3 / 0.7) - u / beta)))
            flux = v(x) * pu(x, u)
            du, dx = 1e-4, 3e-6 * beta
            xm = x[(x > 0.05 * beta) & (x < 0.95 * beta)]
            cont = (pu(xm, u + du) - pu(xm, u - du)) / (2 * du) + (v(xm + dx) * pu(xm + dx, u) - v(xm - dx) * pu(xm - dx, u)) / (2 * dx)
            score = (np.log(pu(xm, u + du)) - np.log(pu(xm, u - du))) / (2 * du)
            worst = max(worst, np.max(np.abs(cont)) * beta, flux[0] * beta, flux[-1] * beta)
            okb = okb and np.all(np.abs(score) <= 1 / beta + 1e-6) and np.all(v(x) <= 0.25) and np.all(v(x) / x <= 1 / beta + 1e-12)
            okb = okb and np.all(np.abs(1 - 2 * x / beta) / beta <= 1 / beta) and np.all(np.abs((1 - 2 * x / beta) / beta * v(x)) <= v(x) / beta + 1e-18)
    check("H18 (88b) logistic clock: density p_u of tau_e, vanishing flux v p_u at both ends, continuity equation, |score| <= 1/beta, v <= 1/4, v/tau <= 1/beta, |dot v| <= v/beta",
          worst < 1e-6 and okb, "max dev %.1e (beta = 0.5, 1, 7)" % worst)

    # ---- H19: (88.6)-(88.8) and (88.7) exactly, Z_2 pair on two links, non-product and asymmetric weight, exact clock averages
    beta = 1.0
    xs, ys, logp = z2_pair(2, lambda x: 0.5 * x[:, 0] * x[:, 1] + 0.3 * x[:, 0] - 0.2 * x[:, 1], beta)
    sv = xs + ys
    wplus, dw = plus_source(lambda x: x[:, 0] * x[:, 1] + 0.5 * x[:, 0], xs, ys, logp)
    uv = np.stack([wplus, xs[:, 0] * ys[:, 1] + 0.4 * ys[:, 0]], axis=1)
    # offsets on a grid of spacing 1/2 (the trapezoid rule is exact to 1e-15 for the logistic density); the tables are
    # computed for |y| <= 16 and frozen beyond (error below e^-16 times the weight of that region)
    hy, ycut, yext = 0.5, 16.0, 54.0
    yc = np.arange(-ycut, ycut + 1e-9, hy)
    nt = len(yc)
    tv, tr, th, td = np.zeros((nt, nt, 2)), np.zeros((nt, nt, 2, 2)), np.zeros((nt, nt, 2, 2, 2)), np.zeros((nt, nt, 2, 2, 2))
    tc = beta * sig(yc)
    for i in range(nt):
        for j in range(nt):
            tv[i, j], tr[i, j], th[i, j], td[i, j] = discrete_stats(sv, uv, logp, [tc[i], tc[j]], n=64)
    yo = np.arange(-yext, yext + 1e-9, hy)
    idx = np.rint((np.clip(yo, -ycut, ycut) + ycut) / hy).astype(int)
    full = lambda arr: arr[idx][:, idx]
    fv, fr, fh, fd = full(tv), full(tr), full(th), full(td)
    vy = sig(yo) * (1 - sig(yo))                        # v = d tau / du
    dtv = (1 - 2 * sig(yo)) / beta                      # d v / d tau
    dvy = vy * dtv                                      # dot v
    uo = np.arange(-22, 22 + 1e-9, 0.25)                # clock coordinate u / beta (identities tested for |u| <= 8 beta)
    ev = lambda a, b, arr: a @ arr @ b
    dev_a = dev_b = dev_c = acc_gap = 0.0
    r88 = r88ref = racc = 0.0
    rdiag = roff = -np.inf
    adiag = aoff = 0.0
    barv, barr = np.zeros((len(uo), 2)), np.zeros((len(uo), 2))
    for iu, ub in enumerate(uo):
        w, dw_ = clock_weights(yo, ub)
        w, dw_ = w * hy, dw_ * hy / beta
        vfac = lambda l, k: vy ** k if l == 0 else 1.0     # v_l^k on the axis of link 0
        vfac1 = lambda l, k: vy ** k if l == 1 else 1.0    # ... of link 1
        for j in range(2):
            bv = ev(w, w, fv[:, :, j])
            dbv = ev(dw_, w, fv[:, :, j]) + ev(w, dw_, fv[:, :, j])
            brl = [ev(w * vfac(l, 1), w * vfac1(l, 1), fr[:, :, j, l]) for l in range(2)]
            barv[iu, j], barr[iu, j] = bv, sum(brl)
            if abs(ub) > 8:
                continue
            dev_a = max(dev_a, abs(dbv + sum(brl)) / sum(brl))
            dbr = sum(ev(dw_ * vfac(l, 1), w * vfac1(l, 1), fr[:, :, j, l]) + ev(w * vfac(l, 1), dw_ * vfac1(l, 1), fr[:, :, j, l]) for l in range(2))
            wle = lambda l, e: (w * vfac(l, 1) * vfac(e, 1), w * vfac1(l, 1) * vfac1(e, 1))
            prod_h = [[ev(*wle(l, e), fh[:, :, j, l, e]) for e in range(2)] for l in range(2)]
            prod_d = [[ev(*wle(l, e), fd[:, :, j, l, e]) for e in range(2)] for l in range(2)]
            acc = ev(w * dvy, w, fr[:, :, j, 0]) + ev(w, w * dvy, fr[:, :, j, 1])
            rhs = sum(prod_h[l][e] - 2 * prod_d[l][e] for l in range(2) for e in range(2)) + acc
            dev_b = max(dev_b, abs(dbr - rhs) / sum(brl))
            acc_gap = max(acc_gap, abs(acc) / sum(brl))
            racc = max(racc, abs(acc) * beta / sum(brl))
            for l in range(2):
                for e in range(2):
                    lhs = prod_h[l][e] - 2 * prod_d[l][e]            # E_Y[v_l v_e d_(tau_e) R_l]
                    if l != e:
                        a_, b_ = (w * vy, dw_) if l == 0 else (dw_, w * vy)
                        ibp = ev(a_, b_, fr[:, :, j, l])
                        roff = max(roff, ibp * beta / brl[l])
                        aoff = max(aoff, abs(ibp) * beta / brl[l])
                    else:
                        a_, b_ = ((dw_ - w * dtv) * vy, w) if l == 0 else (w, (dw_ - w * dtv) * vy)
                        ibp = ev(a_, b_, fr[:, :, j, l])
                        rdiag = max(rdiag, ibp * beta / (2 * brl[l]))
                        adiag = max(adiag, abs(ibp) * beta / (2 * brl[l]))
                    dev_c = max(dev_c, abs(lhs - ibp) / sum(brl))
                    r88 = max(r88, prod_h[l][e] / ((1 + 2 / beta) * brl[l] + brl[e]))
                    r88ref = max(r88ref, prod_h[l][e] / ((1 + (2 if l == e else 1) / beta) * brl[l] + brl[e]))
    check("H19a (88.6) bar V' = -bar R for the randomised clock (derivative through the score of the offsets, 65 clock times, two sources)",
          dev_a < 1e-6, "max rel dev %.1e" % dev_a)
    check("H19b (88.6) bar R' = E||T'||^2 - 2 E c'^T C' c' + A_U with the acceleration term A_U = E sum_l (dot v_l) |c_l|^2",
          dev_b < 1e-6 and acc_gap > 1e-2 and racc <= 1 + 1e-9,
          "max dev %.1e of bar R; dropping A_U leaves a gap up to %.3f bar R; sup |A_U| beta / bar R = %.3f" % (dev_b, acc_gap, racc))
    check("H19c (88c) integration by parts: E_Y[v_l v_e d_(tau_e) R_l] = E_Y[v_l R_l d_u log p_u(tau_e)] (l != e) and "
          "= E_Y[v_l R_l (d_u log p_u(tau_l) - d_tau v_l)] (l = e); bounds bar R_l/beta and 2 bar R_l/beta",
          dev_c < 1e-6 and roff <= 1 + 1e-9 and rdiag <= 1 + 1e-9 and aoff <= 1 + 1e-9 and adiag <= 1 + 1e-9,
          "max dev %.1e of bar R; sup of the signed ratios to the stated upper bounds: %.3f (l != e), %.3f (l = e); of their absolute values: %.3f, %.3f"
          % (dev_c, roff, rdiag, aoff, adiag))
    check("H19d (88.8) E_Y[v_l v_e H_le] <= (1 + 2/beta) bar R_l + bar R_e for all (l, e) and clock times; refined off-diagonal constant 1 + 1/beta",
          r88 <= 1 and r88ref <= 1, "sup ratio %.4f (packet), %.4f (refined)" % (r88, r88ref))
    # adversarial scan of the diagonal case over Z_2 one-link pairs (coupling and endpoint beta, external field cf)
    scan = {}
    for bsc in (0.25, 0.5, 1.0, 2.0, 4.0):
        for cf in (0.0, 0.6, 1.5):
            x1, y1, lp1 = z2_pair(1, lambda x: cf * x[:, 0], bsc)
            uv1 = np.stack([x1[:, 0] + y1[:, 0], x1[:, 0] * y1[:, 0]], axis=1)
            tabs = [discrete_stats(x1 + y1, uv1, lp1, [t], n=400) for t in bsc * sig(yc)]
            r1 = np.array([t[1][:, 0] for t in tabs])[idx]
            h1 = np.array([t[2][:, 0, 0] for t in tabs])[idx]
            best = 0.0
            for ub in uo[np.abs(uo) <= 8]:
                wsc = clock_weights(yo, ub)[0]
                best = max(best, float(np.max((wsc * vy * vy) @ h1 / ((2 + 2 / bsc) * ((wsc * vy) @ r1)))))
            scan["beta %g, field %g" % (bsc, cf)] = round(best, 4)
    INFO["H19e sup E_Y[v^2 H_ee] / ((2 + 2/beta) bar R), Z_2 one-link pairs"] = scan
    check("H19e (88.8) adversarial scan of the diagonal case: fifteen Z_2 one-link pairs (beta from 1/4 to 4, three external fields, two sources), all clock times",
          max(scan.values()) <= 1, "largest ratio to the bound %.4f" % max(scan.values()))
    # beta dependence of the same coefficient (source S only: for the product source bar R falls below rounding at large beta)
    trend = {}
    for bsc in (8.0, 16.0, 32.0, 64.0):
        for cf in (0.0, 1.5):
            x1, y1, lp1 = z2_pair(1, lambda x: cf * x[:, 0], bsc)
            uv1 = (x1[:, 0] + y1[:, 0])[:, None]
            tabs = [discrete_stats(x1 + y1, uv1, lp1, [t], n=int(40 * (2 * bsc + 7.5 * math.sqrt(bsc)))) for t in bsc * sig(yc)]
            r1 = np.array([t[1][0, 0] for t in tabs])[idx]
            h1 = np.array([t[2][0, 0, 0] for t in tabs])[idx]
            d1 = np.array([t[3][0, 0, 0] for t in tabs])[idx]
            best = bestd = 0.0
            for ub in uo[np.abs(uo) <= 8]:
                wsc = clock_weights(yo, ub)[0]
                den = (wsc * vy) @ r1
                best = max(best, float((wsc * vy * vy) @ h1 / den))
                bestd = max(bestd, float(2 * (wsc * vy * vy) @ d1 / den))
            trend["beta %g, field %g" % (bsc, cf)] = [round(best, 4), round(bsc * best, 3), round(bsc * bestd, 3)]
    INFO["H19g Z_2 one-link pair, source S: sup E_Y[v^2 H_ee]/bar R, beta times it, beta times the drift part 2 E_Y[v^2 D_ee]/bar R"] = trend
    check("H19g (88.8, beta dependence) Z_2 one-link pairs at beta = 8, 16, 32, 64, source S: the true coefficient decays like 1/beta "
          "while the bound 2 + 2/beta tends to 2 (an observation on these models, not a statement of the packet)",
          all(v[1] < 6 and v[2] < 8 for v in trend.values()) and trend["beta 64, field 0"][0] < 0.1,
          "beta x coefficient between %.2f and %.2f; beta x drift part at most %.2f"
          % (min(v[1] for v in trend.values()), max(v[1] for v in trend.values()), max(v[2] for v in trend.values())))
    INFO["H19 Z_2 two-link clock, beta = 1"] = {"sup E[v_l v_e H_le] / ((1 + 2/beta) bar R_l + bar R_e)": float(r88), "refined": float(r88ref),
                                               "sup |A_U| beta / bar R": float(racc)}
    pr = np.exp(logp)
    target = [math.log((pr @ uv[:, j] ** 2 - (pr @ uv[:, j]) ** 2) / discrete_stats(sv, uv, logp, [beta, beta], n=64)[0][j]) for j in range(2)]
    jrand = [integrate.simpson(barr[:, j] / barv[:, j], x=beta * uo) for j in range(2)]
    xg, wg = np.polynomial.legendre.leggauss(40)
    jsync = np.zeros(2)
    for t, wq in zip((xg + 1) * beta / 2, wg * beta / 2):
        vv, rr, _, _ = discrete_stats(sv, uv, logp, [t, t], n=64)
        jsync += wq * rr.sum(axis=1) / vv
    check("H19f (88.7) J_rand = log(Var U / V_U(beta, beta)); for U = W_+ this is log((2 - d)/d); the synchronous clock gives the same number (path independence)",
          max(abs(jrand[j] - target[j]) for j in range(2)) < 1e-4 and max(abs(jsync[j] - target[j]) for j in range(2)) < 1e-6
          and abs(target[0] - math.log((2 - dw) / dw)) < 1e-6,
          "J_rand = %.5f, J_sync = %.5f, log((2 - d)/d) = %.5f, d = %.5f" % (jrand[0], jsync[0], math.log((2 - dw) / dw), dw))

    # ---- H20: continuous SU(2) one-link pair under the clock: diagonal case, beta dependence, truth against (88.9)
    rows = {}
    okd = True
    for beta in (1.0, 4.0, 16.0):
        tabs = [onelink_stats(beta, t) for t in beta * sig(yc)]
        lin = np.array([t["lin"] for t in tabs])[idx]
        tbs = {k: np.array([t[k] for t in tabs])[idx] for k in ("cos", "cos2")}
        dtv_b = (1 - 2 * sig(yo)) / beta
        dev = sup_h = sup_w = 0.0
        jl = []
        for ub in uo:
            w, dw_ = clock_weights(yo, ub)
            w, dw_ = w * hy, dw_ * hy / beta
            jl.append((w * vy) @ lin[:, 1] / (w @ lin[:, 0]))
            if abs(ub) > 8:
                continue
            dev = max(dev, abs(dw_ @ lin[:, 0] + (w * vy) @ lin[:, 1]) / ((w * vy) @ lin[:, 1]))
            for k in ("cos", "cos2"):
                tb = tbs[k]
                br = (w * vy) @ tb[:, 1]
                prod = (w * vy * vy) @ (tb[:, 2] - 2 * tb[:, 3])
                dev = max(dev, abs(dw_ @ tb[:, 0] + br) / br)
                dev = max(dev, abs((dw_ * vy) @ tb[:, 1] - prod - (w * vy * dtv_b) @ tb[:, 1]) / br)
                dev = max(dev, abs(prod - ((dw_ - w * dtv_b) * vy) @ tb[:, 1]) / br)
                sup_h = max(sup_h, (w * vy * vy) @ tb[:, 2] / br)
                sup_w = max(sup_w, (w * vy * vy) @ tb[:, 4] / br)
        a_b = float(bessel_ratio(beta))
        jr = integrate.simpson(np.array(jl), x=beta * uo)
        okd = okd and dev < 1e-6 and sup_h <= 2 + 2 / beta and abs(jr - math.log((1 + a_b) / (1 - a_b))) < 1e-4
        rows["beta = %g" % beta] = {"max dev of the three identities": float(dev), "sup E[v^2 H_ee]/bar R": float(sup_h), "bound 2 + 2/beta": 2 + 2 / beta,
                                    "sup vertical energy / bar R (upper value, tr Pi_ee <= 3)": float(sup_w),
                                    "packet 6912 (2 + 3/beta)": 6912 * (2 + 3 / beta), "sharpened 8 (48 + 50/beta)": 8 * (48 + 50 / beta),
                                    "J_rand (U = S_0)": float(jr), "log((2 - d)/d)": math.log((1 + a_b) / (1 - a_b))}
    INFO["H20 continuous SU(2) one-link pair under the clock"] = rows
    check("H20 (88.6)-(88.8), l = e, continuous SU(2) one-link pair at beta = 1, 4, 16: both derivative identities, E_Y[v^2 H_ee] <= (2 + 2/beta) bar R, "
          "and J_rand = log((2 - d)/d) for W_+ = S_0", okd,
          "sup E[v^2 H_ee]/bar R = %s; identities to %.1e" % (", ".join("%.3f" % r["sup E[v^2 H_ee]/bar R"] for r in rows.values()),
                                                           max(r["max dev of the three identities"] for r in rows.values())))


# ============================================================================ COL-89

def tube_prob(alpha, bperp, r0):
    """P(|Pi_E U| <= r0) for the tilted Haar law exp(H.U) on S^3 with |Pi_E H| = alpha, |Pi_(E perp) H| = bperp (exact quadrature)."""
    kap = math.hypot(alpha, bperp)
    fn = lambda s: special.ive(0, alpha * math.sqrt(s)) * special.ive(0, bperp * math.sqrt(1 - s)) * math.exp(
        alpha * math.sqrt(s) + bperp * math.sqrt(1 - s) - kap)
    return integrate.quad(fn, 0, r0 * r0, epsabs=0, epsrel=1e-11, limit=400)[0] / (2 * special.ive(1, kap) / kap)


def cap_mass(kappa, r):
    """Mass of the chord ball of radius r centred at the mode of the tilted Haar law exp(kappa Re U) on S^3."""
    th0 = 2 * math.asin(r / 2)
    num = integrate.quad(lambda t: math.sin(t) ** 2 * math.exp(kappa * (math.cos(t) - 1)), 0, th0, epsabs=0, epsrel=1e-12)[0]
    den = integrate.quad(lambda t: math.sin(t) ** 2 * math.exp(kappa * (math.cos(t) - 1)), 0, math.pi, epsabs=0, epsrel=1e-12,
                         limit=400, points=[min(math.pi, 6 / math.sqrt(kappa))])[0]
    return num / den


def sec_89():
    # ---- H21: the tube bound (89.1)
    worst, norm_dev, attain = 0.0, 0.0, 0.0
    for kap in (0.5, 3.0, 6.0, 15.0, 60.0):
        for psi in (0.0, 0.4, 1.0, math.pi / 2):
            al, bp = kap * math.cos(psi), kap * math.sin(psi)
            norm_dev = max(norm_dev, abs(tube_prob(al, bp, 1.0) - 1))
            for r0 in (0.02, 0.1, 0.3, 0.7, 1.0):
                ratio = tube_prob(al, bp, r0) / (float(m2(kap)) * r0 * r0)
                worst = max(worst, ratio)
                if psi == math.pi / 2 and r0 == 0.02:
                    attain = max(attain, ratio)
    kap, r0 = 6.0, 0.3
    mean = q.qunit(rng)
    uu = q.vmf_s3(rng, kap, mean, 400000)
    basis = np.linalg.qr(rng.standard_normal((4, 2)))[0]
    pmc = np.mean(np.sum((uu @ basis) ** 2, axis=1) <= r0 * r0)
    al = kap * np.linalg.norm(mean @ basis)
    pex = tube_prob(al, math.sqrt(max(kap * kap - al * al, 0.0)), r0)
    check("H21a harness self-check: the tube probability formula integrates to one and agrees with a direct sample of the tilted Haar law",
          norm_dev < 1e-9 and abs(pmc - pex) < 4 * math.sqrt(pex / 400000), "normalisation %.1e; sample %.5f against %.5f" % (norm_dev, pmc, pex))
    check("H21b (89.1) P(|Pi_E U| <= r0) <= m_2(|H|) r0^2 <= (1 + |H|/2) r0^2 for r0 <= 1; equality as r0 -> 0 with the field orthogonal to E",
          worst <= 1 + 1e-9 and attain > 0.99, "largest ratio %.5f; at r0 = 0.02, field orthogonal to E: %.5f" % (worst, attain))

    # ---- H22: the anchor probability (89.2)
    h1, h2 = rng.standard_normal((20000, 3)) * rng.uniform(0.05, 1, size=(20000, 1)), rng.standard_normal((20000, 3)) * rng.uniform(0.05, 1, size=(20000, 1))
    wm = np.einsum("na,nb->nab", h1, h1) + np.einsum("na,nb->nab", h2, h2)
    lmin = 4 * np.linalg.eigvalsh(wm)[:, 1]
    cross = np.sum(np.cross(h1, h2) ** 2, axis=1) / np.maximum(np.sum(h1 * h1, axis=1), np.sum(h2 * h2, axis=1))
    two_axis = np.min(lmin / (2 * cross))
    betas = np.concatenate([np.linspace(1, 5, 41), 10 ** np.linspace(0.7, 4, 60)])
    coef = 4 * m2(6 * betas) / betas
    check("H22a (89.2) two-axis inequality lambda_min L_v >= 2 |h_short x n_long|^2, and 4 m_2(6 beta)/beta <= 16 for beta >= 1",
          two_axis >= 1 - 1e-9 and np.all(coef <= 16) and abs(coef[0] - 13.15) < 0.01 and abs(coef[-1] - 12) < 0.01,
          "min ratio %.4f; coefficient %.3f at beta = 1, %.3f at beta = 1e4" % (two_axis, coef[0], coef[-1]))
    rep = {}
    okp = True
    n = 400000
    for beta in (1.0, 2.5):
        for label in ("random tilts", "both holonomies tilted to 1", "both tilted to a common rotation"):
            a1, b1, a2, b2 = (q.qunit(rng) for _ in range(4))
            if label == "random tilts":
                m1, m2_ = q.qunit(rng), q.qunit(rng)
            else:
                gq = np.array([1.0, 0, 0, 0]) if "to 1" in label else q.qunit(rng)
                m1 = q.qmul(q.qmul(q.qconj(a1), gq), q.qconj(b1))
                m2_ = q.qmul(q.qmul(q.qconj(a2), gq), q.qconj(b2))
            hol1 = q.qmul(q.qmul(a1, q.vmf_s3(rng, 6 * beta, m1, n)), b1)[:, 1:]
            hol2 = q.qmul(q.qmul(a2, q.vmf_s3(rng, 6 * beta, m2_, n)), b2)[:, 1:]
            lm = 4 * np.linalg.eigvalsh(np.einsum("na,nb->nab", hol1, hol1) + np.einsum("na,nb->nab", hol2, hol2))[:, 1]
            for eps in (1 / 16, 1 / 64):
                p = np.mean(lm <= 4 * eps * eps / beta)
                okp = okp and p - 4 * math.sqrt(max(p, 1 / n) / n) <= 16 * eps * eps
                rep["beta %g, %s, eps = 1/%d" % (beta, label, round(1 / eps))] = round(float(p / (16 * eps * eps)), 4)
    INFO["H22 P(lambda_min L_v <= 4 eps^2/beta) / (16 eps^2), two private links with fields of length 6 beta"] = rep
    check("H22b (89.2) P(lambda_min L_v <= 4 eps^2/beta | exterior) <= 16 eps^2 by direct sampling of two private links (|H| = 6 beta, three tilt geometries)",
          okp, "largest ratio to 16 eps^2: %.3f" % max(rep.values()))

    # ---- H23: Chernoff, pigeonhole and Markov steps of (89.3), exact integer arithmetic
    okm, slack = True, {}
    for qcol in (98, 49, 8, 4):
        best = -1e9
        for bb in range(2, 17):
            n = bb * bb
            for nc in range(0, n + 1):
                kmin = -((-(nc * qcol + n)) // (4 * qcol))                 # ceil(n_c/4 + n/(4 q))
                if kmin > nc:
                    continue
                num = sum(math.comb(nc, k) * 15 ** (nc - k) for k in range(kmin, nc + 1))
                gap = math.log2(num) - 4 * nc + n / qcol
                best = max(best, gap)
                okm = okm and gap <= 1e-9
        slack[qcol] = round(best, 3)
    mgf = all(sum(Fr(math.comb(nc, k)) * Fr(1, 16) ** k * Fr(15, 16) ** (nc - k) * 16 ** k for k in range(nc + 1)) == Fr(31, 16) ** nc
              for nc in range(0, 13))
    okpg = True
    for _ in range(3000):
        qcol = int(rng.choice([4, 8, 49, 98]))
        n = int(rng.integers(2, 17)) ** 2
        ncs = rng.multinomial(n, rng.dirichlet(np.full(qcol, 0.3)))
        xc = np.minimum(ncs, np.floor(ncs / 4 + n / (4 * qcol) - 1e-12).astype(int))      # just below every threshold
        xc = np.where(xc == ncs / 4 + n / (4 * qcol), xc - 1, xc)
        okpg = okpg and 2 * np.clip(xc, 0, None).sum() < n
    check("H23 (89.3) E 16^X = (31/16)^(n_c) for independent Bernoulli(1/16); P(Bin(n_c, 1/16) >= n_c/4 + n/(4q)) <= 2^(-n/q) for q in {98, 49, 8, 4}, B = 2..16; "
          "counts below every threshold sum to less than n/2 (also with empty classes)",
          okm and mgf and okpg, "largest log2(tail) + n/q per q: %s" % slack)
    INFO["H23 block factors at B = 8"] = {"2^(-B^2/98) (packet, 98 colours)": 2 ** (-64 / 98), "2^(-B^2/49) (one time parity)": 2 ** (-64 / 49),
                                         "2^(-B^2/8)": 2 ** -8.0, "2^(-B^2/4)": 2 ** -16.0}

    # ---- H24: arithmetic of (89.4), (89.5) and the sharp cap
    eps = Fr(1, 16)
    c0 = 16 * math.exp(0.5) * 7 ** 1.5 / math.pi
    lag = math.ceil(4 * math.sqrt(5 * 64 / 4 + 4096 * 2.5))
    haar = max((2 * math.asin(r / 2) - math.sin(2 * math.asin(r / 2)) * math.cos(2 * math.asin(r / 2))) / math.pi / (2 * r ** 3 / (3 * math.pi))
               for r in np.linspace(1e-3, 1, 400))
    check("H24a (89.4)/(89.5) arithmetic: 16 beta/eps^2 = 4096 beta at eps = 1/16; lag 407 at B = 8, beta = 2.5; r <= 1/(2048 sqrt beta); "
          "C0 = 155.5 < e^6 < 404; 404/2048^3 < 1/20,000,000; (5e-8)^5 = 3.125e-37; chord-ball Haar mass <= 2 r^3/(3 pi)",
          16 / eps ** 2 == 4096 and lag == 407 and Fr(1, 32) ** 2 * Fr(1, 4096) == Fr(1, 2048) ** 2 and 155.4 < c0 < 155.6 < math.exp(6) < 404
          and Fr(404, 2048 ** 3) < Fr(1, 20000000) and Fr(5, 10 ** 8) ** 5 == Fr(3125, 10 ** 40) and haar <= 1 + 1e-12,
          "C0 = %.2f, 404/2048^3 = %.4e" % (c0, 404 / 2048 ** 3))
    caps = {}
    okc = True
    for beta in (1.0, 2.5, 10.0, 100.0, 1e4):
        r = 1 / (2048 * math.sqrt(beta))
        cm = cap_mass(6 * beta, r)
        const = cm / (beta ** 1.5 * r ** 3)
        okc = okc and cm <= c0 * beta ** 1.5 * r ** 3 and cm < 404 / 2048 ** 3
        caps["beta = %g" % beta] = {"sharp cap mass": cm, "sharp constant in C beta^(3/2) r^3": const, "five sites": cm ** 5}
    INFO["H24 cap ceiling at r = 1/(2048 sqrt beta), field 6 beta"] = caps
    c1 = caps["beta = 1"]
    check("H24b (89.5) sharp value of the cap bound: 4.9e-10 at beta = 1 (limit 4.55e-10) against the packet's 4.7e-8; five sites 2.8e-47 against 3.1e-37",
          okc and abs(c1["sharp cap mass"] / 4.9e-10 - 1) < 0.02 and abs(c1["five sites"] / 2.8e-47 - 1) < 0.05
          and abs(caps["beta = 10000"]["sharp cap mass"] / 4.55e-10 - 1) < 0.01,
          "beta = 1: %.3e, fifth power %.2e; sharp constant %.2f to %.2f against C0 = 155.5 and 404" % (
              c1["sharp cap mass"], c1["five sites"], caps["beta = 10000"]["sharp constant in C beta^(3/2) r^3"], c1["sharp constant in C beta^(3/2) r^3"]))

    # ---- H25: repeated full-complement conditioning (89.5) on an exact finite Gibbs law, with controls
    mval, nsite = 6, 5
    st = np.array(list(itertools.product(range(mval), repeat=nsite)))
    ang = 2 * math.pi * st / mval
    en = 0.2 * sum(np.cos(ang[:, 0] - ang[:, i]) for i in range(1, 5)) + 0.1 * sum(np.cos(ang[:, i] - ang[:, 1 + i % 4]) for i in range(1, 5))
    en = en + sum(0.15 * np.cos(ang[:, i] - 1.0 * i) for i in range(5))
    pj = np.exp(en)
    pj /= pj.sum()
    joint = pj.reshape((mval,) * nsite)
    pstar = max(float(np.max(joint / joint.sum(axis=i, keepdims=True))) for i in range(nsite))    # sup over sites, values and complements
    fixed = np.all(st == np.array([1, 4, 0, 2, 5]), axis=1)
    tri = (st[:, 0] == 3) & (st[:, 1] == (st[:, 0] + 1) % mval) & (st[:, 2] == (st[:, 1] + st[:, 0]) % mval) \
        & (st[:, 3] == (2 * st[:, 2] + 1) % mval) & (st[:, 4] == (st[:, 3] + st[:, 0]) % mval)
    best_fixed = max(pj[np.all(st == np.array(c), axis=1)].sum() for c in itertools.product(range(mval), repeat=nsite))
    mutual = pj[(st[:, 0] == st[:, 1])].sum()                    # A_0 = {u_0 = u_1}, A_1 = {u_1 = u_0}: centres read each other
    check("H25 (89.5) P(all five in their caps) <= p_cap^5 by repeated conditioning when no centre reads a later active site (exact 6^5-state Gibbs law); "
          "control: two centres reading each other give p, not p^2",
          best_fixed <= pstar ** 5 and pj[fixed].sum() <= pstar ** 5 and pj[tri].sum() <= pstar ** 5 and mutual > pstar ** 2,
          "p* = %.4f; sup over fixed centres %.3e <= p*^5 = %.3e; non-anticipating centres %.3e; mutual control %.3f > p*^2 = %.3f" % (
              pstar, best_fixed, pstar ** 5, pj[tri].sum(), mutual, pstar ** 2))

    # ---- H26: the source-square estimate (89.6) on finite reversible chains with a two-component state (a, b)
    worst_src, worst_other, viol = 0.0, 0.0, 0.0
    na, nb = 3, 4
    for trial in range(300):
        ksym = rng.uniform(0.05, 1, size=(na * nb, na * nb)) ** rng.uniform(1, 4)
        ksym = ksym + ksym.T
        pi = ksym.sum(axis=1) / ksym.sum()
        pm = ksym / ksym.sum(axis=1, keepdims=True)
        w = rng.standard_normal(na * nb)
        w -= pi @ w
        w /= math.sqrt(pi @ w ** 2)
        dgap = 1 - (pi * w) @ pm @ w
        path = (pi[:, None] * pm).reshape(na, nb, na * nb)                       # law of (a_0, b_0, X_1)
        cond = path / path.sum(axis=1, keepdims=True)                            # law of b_0 given (a_0, X_1)
        w2 = (w ** 2).reshape(na, nb)
        cap = np.argmax(w2[:, :, None] * cond, axis=1) if trial % 2 else np.argmax(np.broadcast_to(w2[:, :, None], cond.shape), axis=1)
        pg = max(cond[a, cap[a, y], y] for a in range(na) for y in range(na * nb))
        lhs = sum(path[a, cap[a, y], y] * w2[a, cap[a, y]] for a in range(na) for y in range(na * nb))
        worst_src = max(worst_src, lhs / (math.sqrt(pg) + math.sqrt(2 * dgap)) ** 2, lhs / (2 * pg + 4 * dgap))
        viol = max(viol, lhs / pg)
        # the tested site lies in the other slice: G = {b_1 = cap(X_0, a_1)}, the complement contains the whole source slice
        path1 = (pi[:, None] * pm).reshape(na * nb, na, nb)
        cond1 = path1 / path1.sum(axis=2, keepdims=True)
        cap1 = np.argmax(cond1, axis=2)
        pg1 = cond1.max()
        lhs1 = sum(path1[x, a, cap1[x, a]] * w[x] ** 2 for x in range(na * nb) for a in range(na))
        worst_other = max(worst_other, lhs1 / pg1)
    check("H26 (89.6) E[|Jw|^2 1_G] <= (sqrt(p)||w|| + sqrt(2 d(w)))^2 <= 2 p ||w||^2 + 4 d(w) when G sits in the source slice; <= p ||w||^2 when it sits "
          "in another slice (300 reversible chains, adversarial caps); control: p ||w||^2 alone fails in the source slice",
          worst_src <= 1 + 1e-9 and worst_other <= 1 + 1e-9 and viol > 1.5,
          "largest ratios %.3f (source slice), %.3f (other slice); without the d(w) term up to %.2f" % (worst_src, worst_other, viol))


# ============================================================================ bookkeeping of constants

def sec_constants():
    cstar = Fr(3789, 2)
    packet = (12 * 24 == 288 and 288 * 24 == 6912 and 6912 * (2 + 3) == 34560 and 2 * 34560 == 69120 and 3 * 8 == 24 and Fr(27, 8) == Fr(3, 2) ** 3)
    ours = Fr(1, 4) * 8 == 2 and 4 * 2 == 8 and 8 * 24 * 5 == 960 and 8 * (48 + 50) == 784 and 2 * 784 == 1568
    refined = all(24 * (1 + Fr(2) / b) + 2 / Fr(b) + 24 == 48 + Fr(50) / b for b in (1, 2, 7))        # sum over e of M_le, off-diagonal 1 + 1/beta
    check("H27 bookkeeping: packet 12 x 24 = 288, 288 x 24 (2 + 3/beta) = 6912 (2 + 3/beta), 34560, 69120; sharpened 4 x 2 = 8, 192 (2 + 3/beta) <= 960, "
          "and 8 (48 + 50/beta) <= 784 with M_ll = 2 and the off-diagonal constant 1 + 1/beta",
          packet and ours and refined, "(88.10): 69120 C_* = %d against 1568 C_* = %d" % (69120 * cstar, 1568 * cstar))
    INFO["H27 constants [packet, sharpened]"] = {"(88.1) prefactor": ["12 / lambda_v", "4 tr(L_v^-1)"], "(88.2)": ["lambda_v^-1 <= 3 sum_48", "tr(L_v^-1) <= (1/4) sum_48"],
                                                 "(88.4)": [288, 8], "(88.9) coefficient for beta >= 1": [34560, 784], "(88.10) multiple of C_*": [69120, 1568]}


def main(argv):
    sections = (("87a", sec_87a), ("87b", sec_87b), ("88a", sec_88a), ("88bc", sec_88bc), ("89", sec_89), ("const", sec_constants))
    for name, fn in sections:
        if not argv or name in argv:
            fn()
    if argv:        # partial development run: report without replacing the stored result
        bad = [r["name"] for r in q.RESULTS if not r["ok"]]
        print("\npartial run %s: %d checks, %d failed" % (argv, len(q.RESULTS), len(bad)))
        return 1 if bad else 0
    return q.finish("check_col87_89.py",
                    "Finite and low-dimensional checks of the displayed statements of COL-87-89: algebra and tails of the observed "
                    "three-loop frame, the endpoint posterior, the Ward relation and the Hardy chain on finite models, the precision "
                    "derivative identities and the logistic clock on exact non-product posteriors, the anchor and cap estimates. "
                    "Not a proof of the continuous statements and not a proof of any mass gap.")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
