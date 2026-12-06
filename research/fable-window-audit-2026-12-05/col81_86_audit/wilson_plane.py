#!/usr/bin/env python3
"""Anchor and covariant-floor statistics of horizontal planes at Wilson equilibrium (SU(2), four dimensions).

A plain checkerboard heat bath (Kennedy-Pendleton) on a periodic 12^4 lattice with action -beta sum_p Re U_p
(quaternion real part = half trace).  Everything measured is gauge invariant, so the periodic ensemble has the
same statistics as the temporal-gauge representative used in COL-84.  Small lattice, short runs: the numbers are
orientation data with the stated spread, not production results.

    python -B wilson_plane.py          (about four minutes; writes wilson_plane.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import math
import sys

import numpy as np
from scipy.special import ive

from qlib import INFO, check

L = 12


def m2(r):
    return r * ive(0, r) / (2 * ive(1, r))


def staple_sum(u, mu):
    """W with sum_(p containing the link) Re U_p = Re(U_mu(x) W(x)); u has shape (4, L, L, L, L, 4)."""
    tot = np.zeros_like(u[mu])
    for nu in range(4):
        if nu == mu:
            continue
        fwd = np.roll(u[nu], -1, axis=mu)
        tot += q.qmul(q.qmul(fwd, q.qconj(np.roll(u[mu], -1, axis=nu))), q.qconj(u[nu]))
        tot += q.qmul(q.qmul(q.qconj(np.roll(fwd, 1, axis=nu)), q.qconj(np.roll(u[mu], 1, axis=nu))),
                      np.roll(u[nu], 1, axis=nu))
    return tot


def kp_sample(alpha, rg):
    """x0 in [-1, 1] with density sqrt(1 - x0^2) exp(alpha x0)."""
    res = np.empty(alpha.size)
    todo = np.arange(alpha.size)
    while todo.size:
        a = alpha[todo]
        r = rg.uniform(size=(4, todo.size))
        lam2 = -(np.log(1 - r[0]) + np.cos(2 * np.pi * r[1]) ** 2 * np.log(1 - r[2])) / (2 * a)
        acc = r[3] ** 2 <= 1 - lam2
        res[todo[acc]] = 1 - 2 * lam2[acc]
        todo = todo[~acc]
    return res


def sweep(u, beta, rg, parity):
    for mu in range(4):
        for p in (0, 1):
            mask = parity == p
            w = staple_sum(u, mu)[mask]
            a = np.linalg.norm(w, axis=1)
            x0 = kp_sample(beta * a, rg)
            v = rg.standard_normal((a.size, 3))
            v *= (np.sqrt(1 - x0 * x0) / np.linalg.norm(v, axis=1))[:, None]
            u[mu][mask] = q.qmul(np.column_stack([x0, v]), q.qconj(w / a[:, None]))


def plaquette(u):
    return sum((q.qmul(u[mu], staple_sum(u, mu))[..., 0]).sum() for mu in range(4)) / (24 * L ** 4)


def open_block_laplacian(o1, o2):
    """Covariant Laplacian of an open b x b block: only the edges inside the block."""
    b = o1.shape[0]
    m = np.zeros((3 * b * b, 3 * b * b))
    eye = np.eye(3)
    for x in range(b):
        for y in range(b):
            i = x * b + y
            for o, j, inside in ((o1[x, y], (x + 1) * b + y, x + 1 < b), (o2[x, y], x * b + y + 1, y + 1 < b)):
                if inside:
                    si, sj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
                    m[si, si] += eye
                    m[sj, sj] += eye
                    m[si, sj] -= o
                    m[sj, si] -= o.T
    return m


def measure(u):
    out = {"lam2": [], "lam4": [], "big2": [], "big3": [], "floor": {4: [], 6: [], 12: []}, "anchor_mu": {4: [], 6: []},
           "torus": []}
    for z, t in ((0, 0), (5, 3), (9, 7)):
        u1, u2 = u[0][:, :, z, t, :], u[1][:, :, z, t, :]
        o1, o2 = q.adjoint_field(u1), q.adjoint_field(u2)
        lam2 = np.linalg.eigvalsh(q.plane_grams(u1, u2, q.LOOPS2))[..., 0]
        lam4 = np.linalg.eigvalsh(q.plane_grams(u1, u2, q.LOOPS4))[..., 0]
        out["lam2"].append(lam2.ravel())
        for ell in (2, 3):
            out["big%d" % ell].append(np.linalg.eigvalsh(q.plane_grams(u1, u2, q.big_loops(ell)))[..., 0].ravel() / ell ** 2)
        out["lam4"].append(lam4.ravel())
        out["torus"].append(np.linalg.eigvalsh(q.cov_laplacian(o1, o2))[0])
        for b in (4, 6, 12):
            for bx in range(L // b):
                for by in range(L // b):
                    sl = (slice(bx * b, (bx + 1) * b), slice(by * b, (by + 1) * b))
                    fl = np.linalg.eigvalsh(open_block_laplacian(o1[sl], o2[sl]))[0]
                    out["floor"][b].append(fl)
                    if b < 12:
                        tau = np.sort(lam2[sl].ravel())[b * b // 2 - 1]          # more than half the sites exceed tau
                        out["anchor_mu"][b].append(1 / (5 * b * b / 4 + 64 / tau))
    return out


def main():
    par = np.indices((L, L, L, L)).sum(0) % 2
    ref = {2.5: (0.6520, 0.004), 4.0: (None, None), 10.0: (None, None)}
    rows, ok_plaq, ok_tail = [], True, True
    for beta in (2.5, 4.0, 10.0):
        rg = np.random.default_rng(int(1000 * beta))
        u = np.zeros((4, L, L, L, L, 4))
        u[..., 0] = 1.0
        for _ in range(200):
            sweep(u, beta, rg, par)
        plq, acc = [], None
        for _ in range(24):
            for _ in range(8):
                sweep(u, beta, rg, par)
            plq.append(plaquette(u))
            m = measure(u)
            if acc is None:
                acc = m
            else:
                for key in ("lam2", "lam4", "big2", "big3", "torus"):
                    acc[key] += m[key]
                for b in m["floor"]:
                    acc["floor"][b] += m["floor"][b]
                for b in m["anchor_mu"]:
                    acc["anchor_mu"][b] += m["anchor_mu"][b]
        norm = float(np.abs(np.linalg.norm(u, axis=-1) - 1).max())
        lam2, lam4 = np.concatenate(acc["lam2"]), np.concatenate(acc["lam4"])
        pm, pe = float(np.mean(plq)), float(np.std(plq) / math.sqrt(len(plq)))
        weak = 1 - 3 / (4 * beta)
        if ref[beta][0] is not None:
            ok_plaq &= abs(pm - ref[beta][0]) < ref[beta][1]
        ok_plaq &= norm < 1e-12 and (beta < 5 or abs(pm - weak) < 0.004)
        row = {"beta": beta, "plaquette": pm, "plaquette_err": pe, "one_loop_1-3/(4beta)": weak, "vertices": int(lam2.size)}
        for name, lam, k in (("two", lam2, 2), ("four", lam4, 4)):
            row["beta_lam_min_%s_quantiles_1_10_50_pct" % name] = [float(beta * np.quantile(lam, p)) for p in (0.01, 0.1, 0.5)]
            cdf = {}
            for ub in (0.03, 0.1, 0.3, 1.0):
                u_thr = ub / beta
                bound = k * (m2(6 * beta) * u_thr / 2) ** (k - 1) / math.factorial(k - 1)
                ph = float((lam <= u_thr).mean())
                cdf["beta*u=%g" % ub] = {"empirical": ph, "bound": min(bound, 1.0)}
                ok_tail &= ph <= bound + 4 * math.sqrt(max(ph, 1e-6) / lam.size * 50)
            row["cdf_%s" % name] = cdf
        for ell in (2, 3):
            big = np.concatenate(acc["big%d" % ell])
            row["beta_lam_min_over_l^2_two_loops_side_%d_quantiles_10_50_pct" % ell] = [float(beta * np.quantile(big, p))
                                                                                      for p in (0.1, 0.5)]
        for b in (4, 6, 12):
            fl = np.array(acc["floor"][b])
            row["beta_open_block_floor_B=%d_min_median" % b] = [float(beta * fl.min()), float(beta * np.median(fl))]
            if b < 12:
                ratio = fl / np.array(acc["anchor_mu"][b])
                row["block_floor_over_anchor_bound_B=%d_min_median" % b] = [float(ratio.min()), float(np.median(ratio))]
        row["beta_torus_floor_min_median"] = [float(beta * min(acc["torus"])), float(beta * np.median(acc["torus"]))]
        rows.append(row)
        print("beta %.1f  plaquette %.5f +- %.5f  beta*floor(B=4,6,12 median) %.3f %.3f %.3f" % (
            beta, pm, pe, row["beta_open_block_floor_B=4_min_median"][1], row["beta_open_block_floor_B=6_min_median"][1],
            row["beta_open_block_floor_B=12_min_median"][1]), flush=True)
    INFO["wilson_rows"] = rows
    check("W1 heat bath sanity: links stay unit quaternions, plaquette 0.652 at beta = 2.5 (literature value 0.6520) and "
          "within 0.004 of 1 - 3/(4 beta) at beta = 10", ok_plaq,
          ", ".join("b=%g: %.4f" % (t["beta"], t["plaquette"]) for t in rows))
    check("W2 equilibrium tails of the anchor Gram: Pr(lambda_min L_v <= u) <= m_2(6 beta) u (two loops) and "
          "<= (m_2 u)^3/12 (four loops) at beta u = 0.03, 0.1, 0.3, 1", ok_tail)
    check("W3 at Wilson equilibrium the anchor bound [5B^2/4 + 64/tau]^-1 (tau = block median of lambda_min L_v) is a valid "
          "but loose lower bound for the open-block covariant floor (B = 4, 6)",
          all(t["block_floor_over_anchor_bound_B=%d_min_median" % b][0] >= 1 for t in rows for b in (4, 6)),
          "floor/bound, median: " + ", ".join("b=%g B=%d: %.0f" % (t["beta"], b, t["block_floor_over_anchor_bound_B=%d_min_median" % b][1])
                                              for t in rows for b in (4, 6)))
    return q.finish("wilson_plane.py", "Short heat-bath runs on a 12^4 periodic lattice (200 thermalisation sweeps, 24 "
                    "configurations 8 sweeps apart, 3 planes each). Orientation data only; errors ignore autocorrelation.")


if __name__ == "__main__":
    sys.exit(main())
