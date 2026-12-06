#!/usr/bin/env python3
"""Independent falsification harness for COL-81-83 (convex chart blocks, time Riccati messages, holonomy lift).

No code is shared with the audited packet.  Every check is a finite computation: continuous statements are
sampled, optimised adversarially, or discretised on grids, and are labelled accordingly in AUDIT-COL81-86.md.

    python -B check_col81_83.py        (about two minutes; writes check_col81_83.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sla
from scipy import integrate, optimize

from qlib import INFO, check

rng = np.random.default_rng(818283)
E0 = np.array([1.0, 0.0, 0.0, 0.0])
TOL = 1e-10


def so4():
    return q.lmat(q.qunit(rng)) @ q.rmat(q.qunit(rng))


def diag1(o):
    m = np.eye(4)
    m[1:, 1:] = o
    return m


def edge_hess(x, y, rp):
    a, b, d = q.graph_edge_blocks(x, y, rp)
    return np.block([[a, b], [b.T, d]])


def lap6(o):
    return np.block([[np.eye(3), -o], [-o.T, np.eye(3)]])


def to_ball(p, r):
    return p * (r / max(np.linalg.norm(p), 1.0))


def near_id(p, delta):
    """S in SO(4) with ||S - I|| <= delta from six free parameters."""
    if delta == 0:
        return np.eye(4)
    k = np.zeros((4, 4))
    k[np.triu_indices(4, 1)] = p
    k = k - k.T
    ang, amax = np.linalg.norm(k, 2), 2 * math.asin(delta / 2)
    if ang > amax:
        k *= amax / ang
    return sla.expm(k)


def slice_hessian(xs, edges, beta, field0=None, haar=True):
    """Hessian of sum_edges -beta Q(x_u).R'Q(x_v) - sum_v field0_v z(x_v) + sum_v log z(x_v)."""
    n = len(xs)
    h = np.zeros((3 * n, 3 * n))
    for u, v, rp in edges:
        a, b, d = q.graph_edge_blocks(xs[u], xs[v], rp)
        su, sv = slice(3 * u, 3 * u + 3), slice(3 * v, 3 * v + 3)
        h[su, su] += beta * a
        h[sv, sv] += beta * d
        h[su, sv] += beta * b
        h[sv, su] += beta * b.T
    for v in range(n):
        sv = slice(3 * v, 3 * v + 3)
        if field0 is not None:
            h[sv, sv] += field0[v] * q.gl(xs[v])
        if haar:
            h[sv, sv] += q.haar_hess_graph(xs[v])
    return h


def torus_edges(l1, l2, transport):
    out = []
    for x in range(l1):
        for y in range(l2):
            out.append((x * l2 + y, ((x + 1) % l1) * l2 + y, transport(x, y, 1)))
            out.append((x * l2 + y, x * l2 + (y + 1) % l2, transport(x, y, 2)))
    return out


# ================================================================ A. COL-81

def sec_a_chart():
    worst, lmin, jerr = 0.0, 9.0, 0.0
    for _ in range(200):
        r = rng.uniform(0.02, 0.6)
        x, y, rp = q.rand_ball(rng, r), q.rand_ball(rng, r), so4()
        fd = q.num_hess(lambda z: -q.gq(z[:3]) @ rp @ q.gq(z[3:]), np.concatenate([x, y]))
        worst = max(worst, np.abs(fd - edge_hess(x, y, rp)).max())
        lmin = min(lmin, np.linalg.eigvalsh(q.gl(x))[0])
        jerr = max(jerr, abs(np.linalg.norm(q.gj(x), 2) - 1 / math.sqrt(1 - x @ x)))
    check("A1 graph-chart edge Hessian blocks A, D, B equal finite differences (200 random R' in SO(4))",
          worst < 2e-5, "max abs diff %.1e" % worst)
    check("A1 L(x) >= I and ||J(x)|| = 1/z(x)", lmin >= 1 - 1e-12 and jerr < 1e-12,
          "min eig L %.6f, norm error %.1e" % (lmin, jerr))

    worst, viol, tight = 0.0, 0.0, 0.0
    for r in (1 / 64, 1 / 16, 0.3, 0.6):
        hr = (1 + r * r) / (1 - r * r) ** 2
        for _ in range(100):
            x = q.rand_ball(rng, r, boundary=rng.uniform() < 0.5)
            fd = q.num_hess(lambda z: 0.5 * math.log(1 - z @ z), x)
            worst = max(worst, np.abs(fd - q.haar_hess_graph(x)).max())
            viol = min(viol, np.linalg.eigvalsh(q.haar_hess_graph(x))[0] + hr)
        tight = max(tight, abs(np.linalg.eigvalsh(q.haar_hess_graph(np.array([r, 0, 0])))[0] + hr))
    check("A2 Hessian of the Haar potential log z equals -I/(1-|x|^2) - 2xx^T/(1-|x|^2)^2 and is >= -H_r",
          worst < 2e-5 and viol > -1e-12, "FD diff %.1e, min slack %.1e" % (worst, viol))
    check("A2 H_r is attained at |x| = r in the radial direction (the Haar price is sharp)", tight < 1e-12)
    r = 0.6
    psi = math.asin(r)
    vol = integrate.quad(lambda p: 4 * math.pi * p * p / math.sqrt(1 - p * p), 0, r)[0]
    cap = 2 * math.pi * (psi - math.sin(psi) * math.cos(psi))
    smp = q.qunit(rng, 2_000_000)
    sel = smp[(smp[:, 0] > 0) & ((smp[:, 1:] ** 2).sum(1) <= r * r)]
    zmean, zexact = sel[:, 0].mean(), (4 / 3) * math.pi * r ** 3 / cap
    zerr = sel[:, 0].std() / math.sqrt(len(sel))
    check("A2 Haar measure in the graph chart has density proportional to 1/z (cap area and E[z | cap])",
          abs(vol - cap) < 1e-9 and abs(len(sel) / len(smp) - cap / (2 * math.pi ** 2)) < 1e-3
          and abs(zmean - zexact) < 5 * zerr, "E z MC %.5f exact %.5f (+-%.5f)" % (zmean, zexact, zerr))


def a3_obj(p, r, delta):
    x, y = to_ball(p[0:3], r), to_ball(p[3:6], r)
    o = q.ad3(p[6:10] / np.linalg.norm(p[6:10]))
    rp = near_id(p[10:16], delta) @ diag1(o)
    return np.linalg.eigvalsh(edge_hess(x, y, rp) - lap6(o))[0]


def sec_a_pair():
    table = []
    ok = True
    for r, delta in ((1 / 16, 1 / 8), (1 / 64, 0.0), (1 / 64, 1 / 256), (0.3, 0.2), (0.5, 0.05)):
        ab = (delta + 2 * r) ** 2 / 2 + (r * r + delta) / (1 - r * r)
        worst = 0.0
        for _ in range(3000):
            o = q.rot3(rng)
            s = q.near_identity_so4(rng, delta) if delta > 0 else np.eye(4)
            x = q.rand_ball(rng, r, boundary=rng.uniform() < 0.5)
            y = q.rand_ball(rng, r, boundary=rng.uniform() < 0.5)
            worst = min(worst, np.linalg.eigvalsh(edge_hess(x, y, s @ diag1(o)) - lap6(o))[0])
        for _ in range(8):
            res = optimize.minimize(a3_obj, rng.standard_normal(16) * 1.5, args=(r, delta), method="Nelder-Mead",
                                    options={"maxiter": 4000, "xatol": 1e-9, "fatol": 1e-13})
            worst = min(worst, res.fun)
        ok &= worst >= -ab - 1e-10
        table.append({"r": r, "delta": delta, "a_r+b_r": ab, "worst_min_eig": worst, "used_fraction": -worst / ab})
    INFO["A3_pair_bound"] = table
    check("A3 (81.1): Hess(edge)/beta - [[I,-O],[-O^T,I]] >= -(a_r+b_r) I for 5 (r, delta), random + Nelder-Mead",
          ok, "fraction of the error budget used: " + ", ".join("%.2f" % t["used_fraction"] for t in table))

    cmin, bmax, emin = 9.0, 0.0, 9.0
    r, delta = 1 / 16, 1 / 8
    c, kappa = 1 - (delta + 2 * r) ** 2 / 2, 1 / (1 - r * r)
    for _ in range(4000):
        rp = q.plane_rotation_e0(rng, delta * rng.uniform() ** 0.2) @ diag1(q.rot3(rng))
        x = q.rand_ball(rng, r, boundary=rng.uniform() < 0.5)
        y = q.rand_ball(rng, r, boundary=rng.uniform() < 0.5)
        a, b, d = q.graph_edge_blocks(x, y, rp)
        cmin = min(cmin, np.linalg.eigvalsh(a)[0], np.linalg.eigvalsh(d)[0])
        bmax = max(bmax, np.linalg.norm(b, 2))
        emin = min(emin, np.linalg.eigvalsh(np.block([[a, b], [b.T, d]]))[0])
    check("A3 diagonal edge blocks >= c = 31/32, ||B|| <= kappa = 256/255, edge block >= c - kappa (r=1/16, delta=1/8)",
          cmin >= c - 1e-12 and bmax <= kappa + 1e-12 and emin >= c - kappa - 1e-12,
          "min diag %.5f (c %.5f), max ||B|| %.6f (kappa %.6f), min edge eig %.5f" % (cmin, c, bmax, kappa, emin))


def sec_a_constants():
    r, delta = Fr(1, 16), Fr(1, 8)
    c = 1 - (delta + 2 * r) ** 2 / 2
    kappa = 1 / (1 - r * r)
    hr = (1 + r * r) / (1 - r * r) ** 2
    m, ell = Fr(1, 2), Fr(1, 4)
    lower = 1 - hr / 4 - 4 * (kappa - c)
    rho = kappa / (m + c + ell)
    check("A4 81c constants: c = 31/32, kappa = 256/255, H_r = 65792/65025 <= 17/16",
          c == Fr(31, 32) and kappa == Fr(256, 255) and hr == Fr(65792, 65025) and hr <= Fr(17, 16))
    check("A4 Hess V_t/beta >= 1 - H_r/beta - 4(kappa - c) >= 1/2 at beta = 4", lower >= Fr(1, 2),
          "lower bound %.5f" % float(lower))
    check("A4 (81.3) with m = 1/2, ell = 1/4: (c - ell)(m + c + ell) = 1265/1024 >= kappa^2; rho = 8192/14025 <= 3/5",
          (c - ell) * (m + c + ell) == Fr(1265, 1024) and Fr(1265, 1024) >= kappa ** 2
          and rho == Fr(8192, 14025) and rho <= Fr(3, 5))
    best = q.best_ell(0.5, float(c), float(kappa))
    INFO["A4_best"] = {"ell_best": best, "rho_best": float(kappa) / (0.5 + float(c) + best)}
    nmin = next(n for n in range(3, 200) if 2 * math.sin(math.pi / n) <= 1 / 8)
    check("A4 slow rotation U_1(j) = exp(2 pi i j/L): neighbour axis mismatch 2 sin(pi/L) <= 1/8 exactly for L >= 51",
          nmin == 51)


def sec_a_slice():
    beta, r, delta = 4.0, 1 / 16, 1 / 8
    worst = 9.0
    for trial in range(120):
        l1, l2 = (4, 4) if trial % 2 == 0 else (8, 1)
        mode = trial % 3

        def transport(x, y, mu):
            if l2 == 1 and mu == 2:
                return None
            o = q.rot3(rng) if mode == 0 else (np.eye(3) if mode == 1 else np.diag([1.0, -1.0, -1.0]))
            return q.plane_rotation_e0(rng, delta) @ diag1(o)

        edges = [e for e in torus_edges(l1, l2, transport) if e[2] is not None]
        xs = np.array([q.rand_ball(rng, r, boundary=True) for _ in range(l1 * l2)])
        h = slice_hessian(xs, edges, beta, field0=np.full(l1 * l2, beta))
        worst = min(worst, np.linalg.eigvalsh(h)[0] / beta)
    check("A5 81c slice Hessian on a 4x4 layer and an 8-ring, field projection exactly beta = 4, arbitrary tangent "
          "transports: lambda_min/beta >= 1/2", worst >= 0.5, "min over 120 configurations %.4f" % worst)


def cube_points(r, n):
    g = np.linspace(-r, r, n)
    xx = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    return xx, g[1] - g[0]


def fd_hess_min(values, mask, n, h):
    """Smallest eigenvalue over interior grid points of the finite-difference Hessian of a function on a masked cube."""
    w = np.full(n ** 3, np.nan)
    w[mask] = values
    w = w.reshape(n, n, n)

    def sh(d):
        return w[tuple(slice(1 + d[k], n - 1 + d[k]) for k in range(3))]

    c = sh((0, 0, 0))
    hs = np.empty(c.shape + (3, 3))
    for i in range(3):
        ei = [0, 0, 0]
        ei[i] = 1
        mi = [-v for v in ei]
        hs[..., i, i] = (sh(ei) - 2 * c + sh(mi)) / h ** 2
        for j in range(i + 1, 3):
            pp, pm, mp, mm = list(ei), list(ei), list(mi), list(mi)
            pp[j], pm[j], mp[j], mm[j] = 1, -1, 1, -1
            hs[..., i, j] = hs[..., j, i] = (sh(pp) - sh(pm) - sh(mp) + sh(mm)) / (4 * h * h)
    good = ~np.isnan(hs).any(axis=(-1, -2))
    return np.linalg.eigvalsh(hs[good])[:, 0].min()


def chain_maxcorr(ws, ks, bl, br, t, lags):
    """Markov chain with slice weights ws[i], bond kernels ks[i] (slice i to i+1) and boundary messages bl, br.
    Returns the maximal correlation between slices t and t+lag (second singular value of the normalised joint law)
    and the list of left messages."""
    n = len(ws)
    a = [bl / bl.max()]
    for i in range(n - 1):
        nxt = (a[i] * ws[i]) @ ks[i]
        a.append(nxt / nxt.max())
    b = [None] * n
    b[n - 1] = br / br.max()
    for i in range(n - 2, -1, -1):
        v = ks[i] @ (ws[i + 1] * b[i + 1])
        b[i] = v / v.max()
    out = {}
    for lag in lags:
        m = ks[t]
        for i in range(t + 1, t + lag):
            m = (m * ws[i][None, :]) @ ks[i]
        j = (a[t] * ws[t])[:, None] * m * (ws[t + lag] * b[t + lag])[None, :]
        j /= j.sum()
        s = j / np.sqrt(np.outer(j.sum(1), j.sum(0)))
        g = s @ s.T if s.shape[0] <= s.shape[1] else s.T @ s
        ev = sla.eigh(g, eigvals_only=True, subset_by_index=[len(g) - 2, len(g) - 1])
        assert abs(ev[1] - 1) < 1e-8
        out[lag] = math.sqrt(max(ev[0], 0.0))
    return out, a


def sec_a_chain():
    r, n, nt = 1 / 16, 17, 8
    xx, sp = cube_points(r, n)
    mask = (xx ** 2).sum(1) <= r * r * (1 + 1e-12)
    pts = xx[mask]
    z = np.sqrt(1 - (pts ** 2).sum(1))
    qq = np.column_stack([z, pts])
    kappa, hr = 1 / (1 - r * r), (1 + r * r) / (1 - r * r) ** 2
    rows, ok_rho, ok_packet, ok_msg = [], True, True, True
    for beta, h, delta in ((4.0, 4.0, 0.0), (64.0, 64.0, 0.0), (1024.0, 1024.0, 0.0), (4096.0, 4096.0, 0.0),
                           (1024.0, 1024.0, 1 / 8), (4096.0, 8192.0, 1 / 8)):
        rp = np.eye(4)
        if delta > 0:
            t = 2 * math.asin(delta / 2)
            rp[:2, :2] = [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]
        kern = np.exp(beta * (qq @ rp @ qq.T - 1.0))
        w = np.exp(h * (z - 1.0)) / z
        bl = np.exp(beta * (qq @ (rp.T @ E0) - 1.0))
        br = np.exp(beta * (qq @ (rp @ E0) - 1.0))
        corr, msgs = chain_maxcorr([w] * nt, [kern] * (nt - 1), bl, br, nt // 2 - 1, (1, 2))
        m, c = (h - hr) / beta, 1 - (delta + 2 * r) ** 2 / 2
        ell = q.best_ell(m, c, kappa)
        rho = kappa / (m + c + ell)
        lt, slack = c, 9.0
        for a in msgs:
            slack = min(slack, fd_hess_min(-np.log(a), mask, n, sp) / beta - lt)
            lt = c - kappa ** 2 / (m + c + lt)
        ok_rho &= corr[1] <= rho + 1e-9 and corr[2] <= rho ** 2 + 1e-9
        ok_packet &= corr[1] <= 0.6 and corr[2] <= 9 / 25
        ok_msg &= slack >= -2e-3
        rows.append({"beta": beta, "field": h, "delta_time": delta, "points": int(mask.sum()), "maxcorr_lag1": corr[1],
                     "maxcorr_lag2": corr[2], "rho_bound_best_ell": rho, "min_message_hess_minus_recursion": slack})
    INFO["A6_single_site_chain"] = rows
    gauss = 1.5 - math.sqrt(1.25)
    check("A6 exact S^3 single-site chain on a 3D grid (6 cases): adjacent maximal correlation <= kappa/(m+c+ell_best) "
          "and lag 2 <= its square", ok_rho,
          "; ".join("b=%g d=%g: %.4f <= %.4f" % (t["beta"], t["delta_time"], t["maxcorr_lag1"], t["rho_bound_best_ell"])
                    for t in rows))
    check("A6 same chains: 81c numbers, adjacent <= 3/5 and lag 2 <= 9/25", ok_packet)
    check("A6 message Hessians (finite differences of -log a_t) obey the Riccati recursion (81.2) at every slice",
          ok_msg, "min slack/beta %.2e" % min(t["min_message_hess_minus_recursion"] for t in rows))
    check("A6 beta = h = 4096: measured adjacent correlation reproduces the Gaussian value (3 - sqrt 5)/2 = 0.38197 "
          "and sits below the bound", abs(rows[3]["maxcorr_lag1"] - gauss) < 2e-3,
          "measured %.5f, bound %.5f" % (rows[3]["maxcorr_lag1"], rows[3]["rho_bound_best_ell"]))


# ================================================================ B. COL-82

def path_lap(b):
    m = 2 * np.eye(b) - np.eye(b, k=1) - np.eye(b, k=-1)
    m[0, 0] = m[-1, -1] = 1
    return m


def sec_b():
    ok = True
    for b in range(2, 41):
        lam = np.linalg.eigvalsh(path_lap(b))[1]
        ok &= abs(lam - 4 * math.sin(math.pi / (2 * b)) ** 2) < 1e-10 and lam >= 4 / b ** 2
        if b <= 10:
            grid = np.kron(path_lap(b), np.eye(b)) + np.kron(np.eye(b), path_lap(b))
            ok &= abs(np.linalg.eigvalsh(grid)[1] - lam) < 1e-10
    check("B1 free-end path and BxB block: first nonzero Laplacian eigenvalue = 4 sin^2(pi/2B) >= 4/B^2 (B = 2..40)", ok)

    ok1 = ok2 = ok3 = True
    worst_m = Fr(99)
    for b in range(2, 257):
        r, db, beta = Fr(1, 32 * b), Fr(1, 64 * b * b), 2 * b * b
        ar = (db + 2 * r) ** 2 / 2
        br = (r * r + db) / (1 - r * r)
        hr = (1 + r * r) / (1 - r * r) ** 2
        ok1 &= ar <= Fr(1, 64 * b * b) and ar + br <= Fr(1, 32 * b * b) and hr <= 2
        lower = Fr(4, b * b) - 4 * (ar + br) - hr / beta
        ok1 &= lower >= Fr(2, b * b)
        worst_m = min(worst_m, lower * b * b)
        m, c, kappa, ell = Fr(2, b * b), 1 - Fr(1, 64 * b * b), 1 + Fr(1, 512 * b * b), Fr(1, 2 * b)
        ok2 &= 1 - ar >= c and 1 / (1 - r * r) <= kappa
        ok2 &= (c - ell) * (m + c + ell) >= kappa ** 2 and kappa * (1 + ell) <= m + c + ell
        ok3 &= (1 + Fr(1, 2 * b)) ** (2 * b) >= 2
    check("B2 82a arithmetic for B = 2..256: a_r <= 1/(64B^2), a_r+b_r <= 1/(32B^2), H_r <= 2, (82.1) >= 2 beta/B^2",
          ok1, "min of B^2 x lower bound = %.4f" % float(worst_m))
    check("B2 82b: temporal c, kappa safe; (81.3) with ell = 1/(2B); rho_B <= (1+1/(2B))^-1 (B = 2..256)", ok2)
    check("B2 Bernoulli (1 + 1/(2B))^(2B) >= 2", ok3)

    rows, ok = [], True
    for b in (2, 3, 4):
        length, beta, r, db = 2 * b, 2.0 * b * b, 1 / (32 * b), 1 / (64 * b * b)
        nv = length * length
        cons = np.zeros((3 * 4, 3 * nv))
        for x in range(length):
            for y in range(length):
                blk = (x // b) * 2 + (y // b)
                for k in range(3):
                    cons[3 * blk + k, 3 * (x * length + y) + k] = 1
        zsp = sla.null_space(cons)
        worst = 9.0
        for _ in range(12):
            edges = torus_edges(length, length, lambda x, y, mu: q.near_identity_so4(rng, db))
            xs = np.array([q.rand_ball(rng, r, boundary=rng.uniform() < 0.7) for _ in range(nv)])
            h = slice_hessian(xs, edges, beta)
            worst = min(worst, np.linalg.eigvalsh(zsp.T @ h @ zsp)[0] / beta)
        ok &= worst >= 2 / b ** 2
        rows.append({"B": b, "min_eig_over_beta": worst, "claimed": 2 / b ** 2})
    INFO["B3_block_hessian"] = rows
    check("B3 (82.1) on 2Bx2B layers with four blocks, beta = 2B^2, zero field, exact Hessian on the block-mean-zero "
          "tangent space (B = 2, 3, 4)", ok, ", ".join("B=%d: %.3f >= %.3f" % (t["B"], t["min_eig_over_beta"], t["claimed"])
                                                        for t in rows))

    r, n, nt, db = 1 / 64, 15, 6, 1 / 256
    xx, _ = cube_points(r, n)
    rows, ok = [], True
    for beta, shifted in ((8.0, False), (8192.0, False), (65536.0, False), (65536.0, True)):
        mus = [np.zeros(3)] * nt if not shifted else [q.rand_ball(rng, r / 3) for _ in range(nt)]
        sp_rot = q.near_identity_so4(rng, db)
        ws, pts = [], []
        for mu in mus:
            mk = (((xx + mu) ** 2).sum(1) <= r * r) & (((xx - mu) ** 2).sum(1) <= r * r)
            d = xx[mk]
            qa = np.column_stack([np.sqrt(1 - ((mu + d) ** 2).sum(1)), mu + d])
            qb = np.column_stack([np.sqrt(1 - ((mu - d) ** 2).sum(1)), mu - d])
            ws.append(np.exp(beta * (np.einsum("ij,jk,ik->i", qa, sp_rot, qb) - 1.0)) / (qa[:, 0] * qb[:, 0]))
            pts.append((qa, qb))
        ks = [np.exp(beta * (pts[i][0] @ pts[i + 1][0].T + pts[i][1] @ pts[i + 1][1].T - 2.0)) for i in range(nt - 1)]
        bl = np.exp(beta * (pts[0][0][:, 0] + pts[0][1][:, 0] - 2.0))
        br = np.exp(beta * (pts[-1][0][:, 0] + pts[-1][1][:, 0] - 2.0))
        corr, _ = chain_maxcorr(ws, ks, bl, br, 0, (1, 2, 4))
        mid, _ = chain_maxcorr(ws, ks, bl, br, 2, (1,))
        ok &= max(corr[1], mid[1]) <= 0.8 and corr[4] <= 0.5
        rows.append({"beta": beta, "shifted_means": shifted, "lag1_first": corr[1], "lag1_mid": mid[1], "lag4": corr[4]})
    INFO["B4_two_site_block_chain"] = rows
    check("B4 exact two-site block chain with fixed means (B = 2, lens domains, 4 cases): adjacent maximal correlation "
          "<= 4/5 and lag 2B = 4 <= 1/2", ok,
          "; ".join("b=%g: %.4f, lag4 %.1e" % (t["beta"], t["lag1_mid"], t["lag4"]) for t in rows))
    check("B4 large beta r^2: adjacent correlation approaches the Gaussian value 2 - sqrt 3 = 0.26795",
          abs(rows[2]["lag1_mid"] - (2 - math.sqrt(3))) < 5e-3, "measured %.5f" % rows[2]["lag1_mid"])


# ================================================================ C. COL-83

def qm(a, b):
    return (a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0])


def qc(a):
    return (a[0], -a[1], -a[2], -a[3])


def lam_hol(theta):
    c, s = math.cos(theta), math.sin(theta)
    return min(4 * c * c * s ** 6, 2 * c ** 4 * s ** 4)


def const_plane(theta, l1, l2):
    u = np.array([math.cos(theta), math.sin(theta), 0, 0])
    v = np.array([math.cos(theta), 0, math.sin(theta), 0])
    return np.tile(u, (l1, l2, 1)), np.tile(v, (l1, l2, 1))


def kfloor(theta, ks1, ks2):
    """min over the supplied momenta of the smallest eigenvalue of K(k) = sum_mu (2 - e^{ik}O_mu - e^{-ik}O_mu^T)."""
    o1 = q.ad3(np.array([math.cos(theta), math.sin(theta), 0, 0]))
    o2 = q.ad3(np.array([math.cos(theta), 0, math.sin(theta), 0]))
    k1, k2 = np.meshgrid(ks1, ks2, indexing="ij")
    e1, e2 = np.exp(1j * k1)[..., None, None], np.exp(1j * k2)[..., None, None]
    kk = 4 * np.eye(3) - e1 * o1 - np.conj(e1) * o1.T - e2 * o2 - np.conj(e2) * o2.T
    ev = np.linalg.eigvalsh(kk)[..., 0]
    i = np.unravel_index(np.argmin(ev), ev.shape)
    return ev[i], (k1[i], k2[i])


def floor_inf(theta):
    val, k0 = kfloor(theta, np.linspace(-math.pi, math.pi, 241), np.linspace(-math.pi, math.pi, 241))
    res = optimize.minimize(lambda k: kfloor(theta, [k[0]], [k[1]])[0], k0, method="Nelder-Mead",
                            options={"xatol": 1e-11, "fatol": 1e-15})
    return min(val, res.fun), res.x


def sec_c_holonomy():
    u, v = (Fr(3, 5), Fr(4, 5), Fr(0), Fr(0)), (Fr(3, 5), Fr(0), Fr(4, 5), Fr(0))
    hp, hm = qm(qm(u, v), qm(qc(u), qc(v))), qm(qm(qc(u), qc(v)), qm(u, v))
    check("C1 (3+4i)/5, (3+4j)/5: H_+ = (113, 384, -384, 288)/625, H_- = (113, -384, 384, 288)/625 (exact rationals)",
          hp == (Fr(113, 625), Fr(384, 625), Fr(-384, 625), Fr(288, 625))
          and hm == (Fr(113, 625), Fr(-384, 625), Fr(384, 625), Fr(288, 625)))
    c, s = Fr(3, 5), Fr(4, 5)
    check("C1 lambda_hol = min(4 c^2 s^6, 2 c^4 s^4) = 41472/390625 > 1/10 for that example",
          min(4 * c * c * s ** 6, 2 * c ** 4 * s ** 4) == Fr(41472, 390625) and Fr(41472, 390625) > Fr(1, 10))
    worst = wid = wre = 0.0
    for theta in np.linspace(0.01, math.pi / 2 - 0.01, 60):
        uu, vv = const_plane(theta, 3, 3)
        hs = [q.path_holonomy(uu, vv, 0, 0, lp) for lp in q.LOOPS2]
        worst = max(worst, abs(np.linalg.eigvalsh(q.loop_gram(hs))[0] / 16 - lam_hol(theta)))
        wre = max(wre, abs(hs[0][0] - (1 - 2 * math.sin(theta) ** 4)), abs(hs[1][0] - (1 - 2 * math.sin(theta) ** 4)))
        for hq in hs:
            m = np.eye(3) - q.ad3(hq)
            hv = hq[1:]
            wid = max(wid, np.abs(m.T @ m - 4 * ((hv @ hv) * np.eye(3) - np.outer(hv, hv))).max())
    check("C1 (83.2): smallest eigenvalue of L_hol/16 equals min(4 c^2 s^6, 2 c^4 s^4); Re H = 1 - 2 s^4 (60 angles)",
          worst < 1e-13 and wre < 1e-13, "max deviation %.1e" % worst)
    check("C1 (I - Ad H)^T (I - Ad H) = 4(|h|^2 I - h h^T)", wid < 1e-13)

    worst = 0.0
    for _ in range(500):
        um, up, qa, qb = q.qunit(rng), q.qunit(rng), q.qunit(rng), q.qunit(rng)
        plaq = q.qmul(q.qmul(um, qb), q.qmul(q.qconj(up), q.qconj(qa)))[0]
        worst = max(worst, abs(plaq - qa @ (q.lmat(um) @ q.rmat(q.qconj(up)) @ qb)))
        worst = max(worst, abs(q.qmul(q.qmul(um, qb), q.qmul(q.qconj(um), q.qconj(qa)))[0] - qa @ (q.ad4(um) @ qb)))
    check("C2 vertical Wilson plaquette Re(U^- q' (U^+)^-1 q^-1) = q . L_{U^-} R_{(U^+)^-1} q'; equal layers give "
          "q . Ad(U) q' = q . diag(1, O) q'", worst < 1e-13 and np.abs(q.ad4(q.qunit(rng))[0, 1:]).max() < 1e-15)

    ok = True
    for l1, l2 in ((4, 4), (5, 4), (6, 7)):
        cnt = {}
        for x in range(l1):
            for y in range(l2):
                for lp in q.LOOPS2:
                    px, py = x, y
                    for s in lp:
                        if s == 1:
                            e = (px % l1, py % l2, 1)
                            px += 1
                        elif s == -1:
                            px -= 1
                            e = (px % l1, py % l2, 1)
                        elif s == 2:
                            e = (px % l1, py % l2, 2)
                            py += 1
                        else:
                            py -= 1
                            e = (px % l1, py % l2, 2)
                        cnt[e] = cnt.get(e, 0) + 1
        ok &= len(cnt) == 2 * l1 * l2 and set(cnt.values()) == {4}
    check("C2 the two opposite elementary loops at every vertex cover each plane edge exactly four times", ok)


def sec_c_floor():
    theta0 = math.asin(0.8)
    rows = []
    for theta in (0.005, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, theta0, 1.2, math.pi / 2 - 0.05):
        fl, kmin = floor_inf(theta)
        frame = max(lam_hol(ell * theta) / ell ** 2 for ell in range(1, 400))
        rows.append({"theta": theta, "floor": fl, "floor_over_theta2": fl / theta ** 2, "lambda_hol": lam_hol(theta),
                     "ratio": fl / lam_hol(theta), "multi_loop_frame": frame, "kmin": [float(kmin[0]), float(kmin[1])]})
    INFO["C3_exact_floor"] = rows
    check("C3 exact floor of the covariant Laplacian for the constant connection is >= lambda_hol at every angle "
          "(so (83.1)-(83.2) are valid lower bounds)", all(t["floor"] >= t["lambda_hol"] - 1e-12 for t in rows),
          "ratio floor/lambda_hol: " + ", ".join("%.3g" % t["ratio"] for t in rows))
    check("C3 small-angle law: floor = (7/4) theta^2 + O(theta^4), i.e. Theta(defect^(1/2)), not O(theta^6)",
          abs(rows[0]["floor_over_theta2"] - 1.75) < 1e-3 and abs(rows[1]["floor_over_theta2"] - 1.75) < 2e-3,
          "floor/theta^2 = %.5f, %.5f, %.5f" % tuple(t["floor_over_theta2"] for t in rows[:3]))
    kap = math.hypot(*rows[1]["kmin"]) / (2 * rows[1]["theta"])
    check("C3 the minimiser sits at |k| = sqrt(15/16) * 2 theta (continuum 2x2 block: kappa^2 + 3/2 - sqrt(1/4 + 4 kappa^2))",
          abs(kap - math.sqrt(15 / 16)) < 2e-2, "|k|/(2 theta) = %.4f" % kap)
    check("C3 packet example theta = asin(4/5): exact floor 0.8763 against lambda_hol 0.10617",
          abs(rows[7]["floor"] - 0.876299) < 2e-6 and abs(rows[7]["lambda_hol"] - 0.10616832) < 1e-12,
          "floor %.6f" % rows[7]["floor"])
    xs = np.linspace(0.01, 1.5, 15000)
    gmax = max(lam_hol(x) / x ** 2 for x in xs)
    xstar = math.atan(1 / math.sqrt(2))
    gstar = lam_hol(xstar) / xstar ** 2
    check("C3 multi-scale loop frame for the constant connection: sup_x g(x)/x^2 = (8/81)/arctan(1/sqrt 2)^2 = 0.2607, "
          "attained at the kink x = arctan(1/sqrt 2)",
          abs(gstar - (8 / 81) / xstar ** 2) < 1e-12 and gstar - 2e-4 <= gmax <= gstar + 1e-12,
          "sup = %.5f" % gstar)
    check("C3 the multi-scale frame bound never exceeds the exact floor and is Theta(theta^2) at small angles",
          all(t["multi_loop_frame"] <= t["floor"] + 1e-12 for t in rows)
          and all(t["multi_loop_frame"] / t["theta"] ** 2 > 0.24 for t in rows[:5]),
          "frame/theta^2: " + ", ".join("%.4f" % (t["multi_loop_frame"] / t["theta"] ** 2) for t in rows[:5]))

    worst, tor = 0.0, {}
    for length in (4, 5, 6, 8):
        u1, u2 = const_plane(theta0, length, length)
        direct = np.linalg.eigvalsh(q.cov_laplacian(q.adjoint_field(u1), q.adjoint_field(u2)))[0]
        ks = 2 * math.pi * np.arange(length) / length
        worst = max(worst, abs(direct - kfloor(theta0, ks, ks)[0]))
        tor[length] = direct
    INFO["C3_torus_floor_theta0"] = tor
    check("C3 torus floors by direct diagonalisation agree with the Fourier symbol (L = 4, 5, 6, 8)", worst < 1e-10,
          ", ".join("L=%d: %.6f" % kv for kv in tor.items()))

    ok, used = True, []
    for trial in range(8):
        l1, l2 = (6, 6) if trial % 2 == 0 else (5, 7)
        if trial < 4:
            u1 = q.qunit(rng, l1 * l2).reshape(l1, l2, 4)
            u2 = q.qunit(rng, l1 * l2).reshape(l1, l2, 4)
        else:
            u1 = q.vmf_s3(rng, 8.0, E0, l1 * l2).reshape(l1, l2, 4)
            u2 = q.vmf_s3(rng, 8.0, E0, l1 * l2).reshape(l1, l2, 4)
        lap = q.cov_laplacian(q.adjoint_field(u1), q.adjoint_field(u2))
        for ell in (1, 2, 3):
            gr = q.plane_grams(u1, u2, q.big_loops(ell)).reshape(-1, 3, 3)
            ev = np.linalg.eigvalsh(16 * ell * ell * lap - q.blkdiag(gr))[0]
            ok &= ev >= -1e-9
        g4 = q.plane_grams(u1, u2, q.LOOPS4).reshape(-1, 3, 3)
        ok &= np.linalg.eigvalsh(32 * lap - q.blkdiag(g4))[0] >= -1e-9
        g2 = q.plane_grams(u1, u2, q.LOOPS2).reshape(-1, 3, 3)
        used.append(np.linalg.eigvalsh(lap)[0] / max(np.linalg.eigvalsh(q.blkdiag(g2))[0] / 16, 1e-300))
    INFO["C3_true_floor_over_loop_bound_random"] = used
    check("C3 loop frames as matrix inequalities on random SU(2) planes: 16 l^2 E_cov >= sum_v L_v^(l) for l = 1, 2, 3 "
          "(l = 1 is (83.1)/(84c)) and 32 E_cov >= sum_v L_v^(4 loops)", ok)


def sec_c_layer():
    theta0, r, beta, length = math.asin(0.8), 1 / 64, 64.0, 5
    o1 = q.ad3(np.array([0.6, 0.8, 0, 0]))
    o2 = q.ad3(np.array([0.6, 0, 0.8, 0]))
    edges = torus_edges(length, length, lambda x, y, mu: diag1(o1 if mu == 1 else o2))
    worst = 9.0
    for _ in range(20):
        xs = np.array([q.rand_ball(rng, r, boundary=rng.uniform() < 0.7) for _ in range(length * length)])
        worst = min(worst, np.linalg.eigvalsh(slice_hessian(xs, edges, beta))[0] / beta)
    ar_br, hr = 2 * r * r + r * r / (1 - r * r), (1 + r * r) / (1 - r * r) ** 2
    fl = INFO["C3_torus_floor_theta0"][5]
    check("C4 83a layer Hessian (5x5 torus, r = 1/64, beta = 64): lambda_min/beta >= 1/16, and >= exact floor - 4(a_r+b_r) - H_r/beta",
          worst >= 1 / 16 and worst >= fl - 4 * ar_br - hr / beta - 1e-9,
          "measured %.4f, packet bound 0.0625, exact-floor bound %.4f" % (worst, fl - 4 * ar_br - hr / beta))

    rq = Fr(1, 64)
    c, kappa, m, ell = 1 - 2 * rq * rq, 1 / (1 - rq * rq), Fr(1, 16), Fr(1, 8)
    rho = kappa / (m + c + ell)
    lower = Fr(1, 10) - 4 * (2 * rq * rq + rq * rq / (1 - rq * rq)) - Fr(2, 64)
    check("C5 83a constants: Hess V_t/beta >= 1/10 - 4[2r^2 + r^2/(1-r^2)] - 2/beta >= 1/16; c = 1 - 1/2048, "
          "kappa = 4096/4095; (81.3) with ell = 1/8; rho <= 6/7; (6/7)^5 < 1/2",
          lower >= Fr(1, 16) and c == 1 - Fr(1, 2048) and kappa == Fr(4096, 4095)
          and (c - ell) * (m + c + ell) >= kappa ** 2 and rho <= Fr(6, 7) and Fr(6, 7) ** 5 < Fr(1, 2),
          "rho = %.5f" % float(rho))
    fl_inf = [t for t in INFO["C3_exact_floor"] if abs(t["theta"] - theta0) < 1e-12][0]["floor"]
    m2 = fl_inf - 4 * float(2 * rq * rq + rq * rq / (1 - rq * rq)) - 2 / 64
    ell2 = q.best_ell(m2, float(c), float(kappa))
    rho2 = float(kappa) / (m2 + float(c) + ell2)
    INFO["C5_with_exact_floor"] = {"m": m2, "ell": ell2, "rho": rho2}
    check("C5 with the exact floor in place of lambda_hol the same hypotheses give rho < 1/2 at lag ONE (packet: lag five)",
          rho2 < 0.5, "m = %.4f, rho = %.4f" % (m2, rho2))


def finite_chain(seed, nt, ta, tb, beta, nu=2, nv=3, thr=0.5):
    """Stationary reversible chain on states (u, v); label = (X_0, X_(nt+1), u_1..u_nt); sources at slices ta, tb."""
    rg = np.random.default_rng(seed)
    n = nu * nv
    cl = rg.standard_normal((nu, 3))
    vec = 1.2 * np.repeat(cl, nv, axis=0) + rg.standard_normal((n, 3))
    vec /= np.linalg.norm(vec, axis=1, keepdims=True)
    kern = np.exp(beta * vec @ vec.T)
    d = kern.sum(1)
    p, pi = kern / d[:, None], d / d.sum()
    st = [list(range(u * nv, (u + 1) * nv)) for u in range(nu)]
    gram_all, gram_g = np.zeros((n, n)), np.zeros((n, n))
    gram_gb, marg_ga, marg_gb, bad = np.zeros((n, n)), np.zeros(n), np.zeros(n), np.zeros(n)
    total = mass_g = 0.0
    for useq in itertools.product(range(nu), repeat=nt):
        ms = [p[np.ix_(st[useq[t]], st[useq[t + 1]])] for t in range(nt - 1)]

        def prod(lo, hi):
            out = np.eye(nv)
            for t in range(lo, hi):
                out = out @ ms[t]
            return out

        alpha = (pi[:, None] * p[:, st[useq[0]]]) @ prod(0, ta - 1)
        mid = prod(ta - 1, tb - 1)
        bet = prod(tb - 1, nt - 1) @ p[st[useq[-1]], :]
        ia, ib = np.ix_(st[useq[ta - 1]], st[useq[ta - 1]]), np.ix_(st[useq[tb - 1]], st[useq[tb - 1]])
        for x0 in range(n):
            for x1 in range(n):
                j = alpha[x0][:, None] * mid * bet[:, x1][None, :]
                pl = j.sum()
                if pl <= 0:
                    continue
                total += pl
                ma, mb = j.sum(1), j.sum(0)
                sv = np.linalg.svd(j / np.sqrt(np.outer(ma, mb)), compute_uv=False)
                gram_all[ia] += np.outer(ma, ma) / pl
                if sv[1] <= thr:
                    mass_g += pl
                    gram_g[ia] += np.outer(ma, ma) / pl
                    gram_gb[ib] += np.outer(mb, mb) / pl
                    marg_ga[st[useq[ta - 1]]] += ma
                    marg_gb[st[useq[tb - 1]]] += mb
                else:
                    bad[st[useq[ta - 1]]] += ma
    return {"p": p, "pi": pi, "gram_all": gram_all, "gram_g": gram_g, "gram_gb": gram_gb, "marg_ga": marg_ga,
            "marg_gb": marg_gb, "bad": bad, "total": total, "mass_g": mass_g}


def gen_max(a, b, pi):
    """Largest generalised eigenvalue of a against b on the pi-centred subspace."""
    n = len(pi)
    z = sla.null_space(pi[None, :])
    return sla.eigh(z.T @ a @ z, z.T @ b @ z, eigvals_only=True)[-1]


def sec_c_bridge():
    rows, ok_main, ok_refl, ok_triv, ok_norm = [], True, True, True, True
    for nt, ta, tb in ((4, 1, 4), (7, 3, 5)):
        s, k = tb - ta, ta
        for seed, beta in ((1, 0.8), (2, 1.5), (3, 2.5), (4, 4.0)):
            d = finite_chain(seed, nt, ta, tb, beta)
            p, pi = d["p"], d["pi"]
            big = np.diag(pi)
            ps = np.linalg.matrix_power(p, s)
            rhs = 2 * (big - big @ ps) + np.diag(d["bad"])
            ok_norm &= abs(d["total"] - 1) < 1e-10 and np.abs(big @ p - (big @ p).T).max() < 1e-12
            ok_main &= np.linalg.eigvalsh(rhs - (big - d["gram_g"]))[0] >= -1e-12
            va, vb = np.diag(d["marg_ga"]) - d["gram_g"], np.diag(d["marg_gb"]) - d["gram_gb"]
            ok_refl &= np.abs(va - vb).max() < 1e-12
            ok_triv &= np.linalg.eigvalsh(d["gram_all"] - big @ np.linalg.matrix_power(p, 2 * k))[0] >= -1e-12
            lam2 = np.sort(np.linalg.eigvals(p).real)[-2]
            rows.append({"slab": nt, "k": k, "s": s, "beta": beta, "mass_good": d["mass_g"], "lambda_2": lam2,
                         "loss_all_labels_over_2(I-P^s)": gen_max(big - d["gram_all"], 2 * (big - big @ ps), pi),
                         "trivial_(I-P^2k)_over_2(I-P^s)": gen_max(big - big @ np.linalg.matrix_power(p, 2 * k),
                                                                    2 * (big - big @ ps), pi),
                         "pmin": float(np.linalg.eigvalsh(np.diag(np.sqrt(pi)) @ p @ np.diag(1 / np.sqrt(pi)))[0])})
    INFO["C6_finite_reversible_chain"] = rows
    check("C6 finite reversible chains (8 models, 576 to 4608 labels each): path law normalised, P reversible and >= 0",
          ok_norm and all(t["pmin"] >= -1e-12 for t in rows))
    check("C6 (83.3) as a matrix inequality: I - Q_g*Q_g <= 2(I - P^s) + J*1_(G^c)J with G = labels whose conditional "
          "maximal correlation is <= 1/2", ok_main, "good-label mass: " + ", ".join("%.2f" % t["mass_good"] for t in rows))
    check("C6 time reflection: E[1_G Var(w(X_ta)|F)] and E[1_G Var(w(X_tb)|F)] are the same quadratic form", ok_refl)
    check("C6 slice bound: I - Q*Q <= I - P^(2k) whenever the slice at distance k from the source is recorded "
          "(no contraction estimate used)", ok_triv)
    k1 = [t for t in rows if t["k"] == 1]
    k3 = [t for t in rows if t["k"] == 3]
    check("C6 packet geometry (k = 1, slab = s + 1): the slice bound alone already implies 2(I - P^s)",
          all(t["trivial_(I-P^2k)_over_2(I-P^s)"] <= 1 + 1e-12 for t in k1),
          "max ratio (I-P^2)/(2(I-P^s)) = %.3f" % max(t["trivial_(I-P^2k)_over_2(I-P^s)"] for t in k1))
    INFO["C6_note"] = ("for k = 3 > s = 2 the ratio trivial/(2(I-P^s)) is " +
                       ", ".join("%.3f" % t["trivial_(I-P^2k)_over_2(I-P^s)"] for t in k3) +
                       "; it exceeds 1 only when lambda_2^2 + lambda_2^4 > 1")
    ok = True
    xs = np.linspace(0, 1, 2001)
    for s in range(2, 65):
        for ell in range(1, s // 2 + 1):
            for a in (0.0, 1.0, 10.0, 100.0):
                lhs = (1 - xs ** (2 * ell)) + 2 * xs ** (2 * ell) * (1 - xs ** s) + a * xs ** (2 * ell) * (1 - xs)
                ok &= np.all(lhs <= (2 + 4 * ell / s + a / (2 * ell)) * (1 - xs ** s) + 1e-12)
    check("C7 (83.4) scalar absorption: (1-x^2l) + 2x^2l(1-x^s) + A x^2l(1-x) <= [2 + 4l/s + A/(2l)](1-x^s) on [0,1], "
          "s <= 64, 1 <= 2l <= s", ok)
    ok = all(1 - x ** (2 * k) <= 2 * (1 - x ** s) + 1e-12 for x in xs for s in range(1, 13) for k in range(1, s + 1))
    bad = any(1 - x ** (2 * k) > 2 * (1 - x ** s) + 1e-9 for x in xs for s in range(1, 13) for k in (s + 1, 2 * s))
    check("C7 1 - x^(2k) <= 2(1 - x^s) on [0,1] for every k <= s, and it fails for k > s near x = 1", ok and bad)


def main():
    sec_a_chart()
    sec_a_pair()
    sec_a_constants()
    sec_a_slice()
    sec_a_chain()
    sec_b()
    sec_c_holonomy()
    sec_c_floor()
    sec_c_layer()
    sec_c_bridge()
    return q.finish("check_col81_83.py", "Finite checks of COL-81-83 statements and of the sharpened floor/loop-frame "
                    "lemmas; sampled or discretised where the statement is continuous. Not a proof of any mass gap.")


if __name__ == "__main__":
    sys.exit(main())
