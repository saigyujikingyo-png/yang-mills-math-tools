#!/usr/bin/env python3
"""Centre-sector persistence at Wilson equilibrium (SU(2), four dimensions) against the window criterion of COL-97.

A plain checkerboard heat bath (Kennedy-Pendleton) on periodic boxes L^3 x T with action -beta sum_p Re U_p.  The
measured variable is gauge invariant and centre odd: eps_i(t) = sign of the spatial Polyakov loop in direction i,
averaged over the transverse plane of the time slice t.  By the centre symmetry of the slice law the set
A = {eps_i = +1} has probability 1/2 exactly, so f = sqrt(2) 1_A is in the class of COL-97 (E f = 1/sqrt 2) as soon as
c = <f, P^(2m) f> = 1 - q_(2m) >= 1/2, and the window law nu_bd of COL-97 with end slices at -m and m satisfies

    TV(nu_bd restricted to the slice t2, mu) >= P(eps(t2) = + | eps(-m) = eps(m) = +) - 1/2 .

The script measures q_b = P(eps(t) != eps(t + b)) and the conditional frequency above along the time direction of the
lattice (source at 0, lag s = 1, t2 = s + 1, buffer b = m - s - 1).  The time direction is periodic with T >= 4m, which
is treated as stationary.  Small lattices, short runs: orientation data with the stated counts, not production results.

    python -B wilson_box.py            (about six minutes; writes wilson_box.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import math
import sys

import numpy as np

from qlib import INFO, check


def staple_sum(u, mu):
    """W with sum_(p containing the link) Re U_p = Re(U_mu(x) W(x)); u[mu] has shape (L, L, L, T, 4)."""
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
    return sum((q.qmul(u[mu], staple_sum(u, mu))[..., 0]).sum() for mu in range(4)) / (24 * u[0][..., 0].size)


def polyakov(u, i):
    """Plane-averaged spatial Polyakov loop in direction i for every time slice: array of length T."""
    n = u[i].shape[i]
    prod = np.take(u[i], 0, axis=i)
    for x in range(1, n):
        prod = q.qmul(prod, np.take(u[i], x, axis=i))
    return prod[..., 0].mean(axis=(0, 1))


def run(ls, lt, beta, n_therm, n_meas, n_skip, seed):
    rg = np.random.default_rng(seed)
    shape = (ls, ls, ls, lt)
    par = np.indices(shape).sum(0) % 2
    u = np.zeros((4,) + shape + (4,))
    u[..., 0] = 1.0
    for _ in range(n_therm):
        sweep(u, beta, rg, par)
    series, plq = [], []
    for _ in range(n_meas):
        for _ in range(n_skip):
            sweep(u, beta, rg, par)
        plq.append(plaquette(u))
        series.append(np.array([polyakov(u, i) for i in range(3)]))            # (3, T)
    return np.array(series), float(np.mean(plq)), float(np.abs(np.linalg.norm(u, axis=-1) - 1).max())


def analyse(series, lags, ms, s=1):
    """series has shape (n_meas, 3, T).  Flip frequencies q_b and the conditional frequency of the witness."""
    eps = np.sign(series)
    lt = eps.shape[-1]
    out = {"mean_abs_P": float(np.abs(series).mean()), "q": {}, "witness": {}}
    for b in lags:
        if 2 * b <= lt:
            out["q"][b] = [int((eps != np.roll(eps, -b, axis=-1)).sum()), int(eps.size)]
    for m in ms:
        if 4 * m > lt:
            continue
        left, right, mid = np.roll(eps, m, axis=-1), np.roll(eps, -m, axis=-1), np.roll(eps, -(s + 1), axis=-1)
        same = left == right
        den, num = same.sum(axis=(1, 2)).astype(float), (same & (mid == left)).sum(axis=(1, 2)).astype(float)
        blocks = np.array_split(np.arange(len(eps)), 10)                      # jackknife over ten blocks of measurements
        jk = np.array([(num.sum() - num[b].sum()) / (den.sum() - den[b].sum()) for b in blocks])
        out["witness"][m] = {"buffer": m - s - 1, "ends_equal": int(den.sum()), "middle_equal_too": int(num.sum()),
                             "jackknife_se": float(np.sqrt(9 / 10 * ((jk - jk.mean()) ** 2).sum())),
                             "q_2m": float((eps != np.roll(eps, -2 * m, axis=-1)).mean())}
    return out


def main():
    lags = (1, 2, 4, 8, 16)
    ms = (3, 4, 6, 10)
    runs = (
        # (L, T, beta, thermalisation sweeps, measurements, sweeps between measurements)
        (4, 40, 2.3, 400, 400, 5),
        (4, 40, 2.5, 400, 400, 5),
        (4, 40, 2.8, 400, 400, 5),
        (6, 40, 2.5, 400, 300, 5),
        (6, 40, 2.8, 400, 300, 5),
        (8, 40, 2.3, 400, 120, 5),
    )
    rows, ok_norm = [], True
    for ls, lt, beta, n_therm, n_meas, n_skip in runs:
        series, plq, norm = run(ls, lt, beta, n_therm, n_meas, n_skip, seed=int(1000 * beta) + 17 * ls)
        ok_norm &= norm < 1e-10
        a = analyse(series, lags, ms)
        row = {"L": ls, "T": lt, "beta": beta, "plaquette": plq, "mean_abs_P": a["mean_abs_P"], "measurements": n_meas,
               "q": {b: v[0] / v[1] for b, v in a["q"].items()}, "q_counts": a["q"], "witness": {}}
        for m, wv in a["witness"].items():
            freq = wv["middle_equal_too"] / max(wv["ends_equal"], 1)
            row["witness"][m] = {"buffer": wv["buffer"], "P(middle in A | ends in A)": freq, "TV_lower": freq - 0.5,
                                 "se": wv["jackknife_se"], "c = 1 - q_2m": 1 - wv["q_2m"], "pairs": wv["ends_equal"]}
        rows.append(row)
        print("L=%d T=%d beta=%.1f  plaq %.4f  <|P|> %.3f  q_1 %.4f q_4 %.4f q_16 %.4f  TV_lower(m): %s" % (
            ls, lt, beta, plq, a["mean_abs_P"], row["q"][1], row["q"][4], row["q"][16],
            ", ".join("%d: %.3f(%.0f)" % (m, v["TV_lower"], 1000 * v["se"]) for m, v in row["witness"].items())), flush=True)
    INFO["rows"] = rows
    check("B0 the links stay on the group and the plaquette at beta = 2.5 is in the known range", ok_norm
          and all(0.63 < r["plaquette"] < 0.67 for r in rows if r["beta"] == 2.5),
          ", ".join("%.4f (L=%d)" % (r["plaquette"], r["L"]) for r in rows if r["beta"] == 2.5))
    small = [r for r in rows if (r["L"] == 4 and r["beta"] >= 2.5) or (r["L"] == 6 and r["beta"] >= 2.8)]
    check("B1 boxes 4^3 (beta = 2.5, 2.8) and 6^3 (beta = 2.8): c = 1 - q_2m >= 1/2 and the witness gives a lower bound on TV that "
          "exceeds 1/8 by more than three jackknife standard errors at every tested buffer (1, 2, 4, 8 lattice steps)",
          all(v["c = 1 - q_2m"] >= 0.5 and v["TV_lower"] - 3 * v["se"] > 0.125 for r in small for v in r["witness"].values()),
          "; ".join("L %d beta %.1f: " % (r["L"], r["beta"]) + ", ".join("%.3f" % v["TV_lower"] for v in r["witness"].values())
                    for r in small))
    mid = [r for r in rows if (r["L"] == 4 and r["beta"] == 2.3) or (r["L"] == 6 and r["beta"] == 2.5)]
    check("B1b boxes 4^3 at beta = 2.3 and 6^3 at beta = 2.5: the same holds at the buffers 1 and 2, and no longer at the buffer 8",
          all(r["witness"][m]["TV_lower"] - 3 * r["witness"][m]["se"] > 0.125 for r in mid for m in (3, 4))
          and all(r["witness"][10]["TV_lower"] < 0.125 for r in mid),
          "; ".join("L %d beta %.1f: " % (r["L"], r["beta"]) + ", ".join("%.3f" % v["TV_lower"] for v in r["witness"].values())
                    for r in mid))
    big = [r for r in rows if r["L"] == 8]
    check("B2 box 8^3 at beta = 2.3 (confined): the same witness gives nothing (lower bound below 1/8 by three standard errors)",
          all(v["TV_lower"] + 3 * v["se"] < 0.125 for r in big for v in r["witness"].values()),
          "; ".join(", ".join("%.3f" % v["TV_lower"] for v in r["witness"].values()) for r in big))
    return q.finish("wilson_box.py",
                    "Heat-bath runs on periodic boxes L^3 x 40 for L = 4, 6, 8; flips of the centre sector along the time "
                    "direction. Orientation data with the stated counts (autocorrelated measurements, no error analysis); "
                    "the time direction is periodic and treated as stationary. No mass gap is claimed.")


if __name__ == "__main__":
    sys.exit(main())
