#!/usr/bin/env python3
"""Gaussian-control calibration of the finite-window gates (FWA-1..FWA-7).

Run:  python3 -B calibrate.py [--quick] [--only=fwa4t,fwa6]      (numpy + scipy only)
      full run writes CHECKS.json, --quick writes CHECKS-quick.json, --only writes CHECKS-partial.json

Everything here is a statement about exactly solvable Gaussian controls and
about exact lattice geometry.  Nothing here is a statement about the Wilson
measure at weak coupling.  See MATH.md for the propositions being checked.
"""
import json
import math
import sys
import time
from fractions import Fraction as Fr

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import hyp1f1
from scipy.sparse.linalg import LinearOperator, eigsh

QUICK = "--quick" in sys.argv
OUT = {"checks": [], "tables": {}}
NFAIL = 0


def check(name, ok, detail=""):
    global NFAIL
    OUT["checks"].append({"name": name, "ok": bool(ok), "detail": detail})
    if not ok:
        NFAIL += 1
    print(("PASS " if ok else "FAIL ") + name + ("  | " + detail if detail else ""))


# --------------------------------------------------------------------------
# FWA-1.  Exact geometry of the sup-norm tent (round-13 criterion).
# --------------------------------------------------------------------------
def tent_closed(b, dim=4):
    """c_Sigma, c_0, d_1, d_2 from the nested-cube formulas (exact rationals)."""
    N = (b + 1) // 2
    n = [b + 2 - 2 * l for l in range(1, N + 1)]
    cS = Fr(2, b + 1) * sum(x ** dim for x in n)
    c0 = Fr(4, (b + 1) ** 2) * sum((2 * l - 1) * n[l - 1] ** dim for l in range(1, N + 1))

    def d(j):
        return Fr(4, (b + 1) ** 2) * sum(x ** dim - x ** (dim - j) * (x - 1) ** j for x in n)

    return cS, c0, d(1), d(2)


def tent_brute(b, dim=4):
    """Same four numbers by direct summation over Z^dim."""
    pad = 2
    shape = (b + 2 * pad,) * dim
    idx = np.indices(shape) - pad + 1  # coordinates u_j, window is 1..b
    m = np.minimum(idx, b + 1 - idx).min(axis=0)
    m = np.where(m > 0, m, 0).astype(object)
    S1 = int(m.sum())
    S2 = int((m * m).sum())
    sh1 = np.roll(m, 1, axis=0)
    sh2 = np.roll(np.roll(m, 1, axis=0), 1, axis=1)
    D1 = int(((m - sh1) ** 2).sum())
    D2 = int(((m - sh2) ** 2).sum())
    f = Fr(4, (b + 1) ** 2)
    return Fr(2, b + 1) * S1, f * S2, f * D1 / 2, f * D2 / 2


def fwa1():
    for b in range(3, 8 if QUICK else 10):
        check(f"FWA-1 closed tent formulas = brute force, b={b}", tent_closed(b) == tent_brute(b))
    cS, c0, d1, d2 = tent_closed(34)
    B = (10 * d1 + 2 * d2) / c0
    check("FWA-1 round-13 number B_34 = 6391/75398", B == Fr(6391, 75398), str(B))
    gam = cS / c0 * Fr(1, 35) - B
    check("FWA-1 round-13 number gamma(b=34, lambda=1/35) = 14/37699", gam == Fr(14, 37699), str(gam))
    rows = []
    for b in (15, 31, 63, 127, 255, 1023):
        cS, c0, d1, d2 = tent_closed(b)
        rows.append({"b": b, "cS/c0": float(cS / c0),
                     "(b+1)^2 B_wilson": float((b + 1) ** 2 * (10 * d1 + 2 * d2) / c0),
                     "(b+1)^2 B_scalar": float((b + 1) ** 2 * 8 * d1 / c0)})
    OUT["tables"]["tent_limits"] = rows
    last = rows[-1]
    check("FWA-1 limits cS/c0 -> 3, (b+1)^2 B -> 105 (Wilson raw graph), 60 (scalar graph)",
          abs(last["cS/c0"] - 3) < 0.02 and abs(last["(b+1)^2 B_wilson"] - 105) < 1
          and abs(last["(b+1)^2 B_scalar"] - 60) < 0.6, json.dumps(last))


# --------------------------------------------------------------------------
# FWA-2.  Boundary-layer ("lattice hydrogen") problems.
#   E(mu) = inf  sum_y [ (f_y - f_{y-1})^2 + mu^2 f_y^2 ] / sum_y f_y^2 / y ,  f_0 = 0.
# --------------------------------------------------------------------------
def hydrogen_1d(mu2, Y, free_end=False):
    """Smallest eigenvalue of y^{1/2} (mu2 + Delta_1) y^{1/2} on y = 1..Y.
    free_end=False: Dirichlet at Y+1.  free_end=True: no bond beyond Y."""
    y = np.arange(1, Y + 1, dtype=float)
    diag = y * (mu2 + 2.0)
    if free_end:
        diag[-1] = y[-1] * (mu2 + 1.0)
    off = -np.sqrt(y[:-1] * y[1:])
    return float(eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))[0][0])


def corner_lowest(mu, Y, dim, tol=1e-9):
    """Smallest eigenvalue of m^{1/2} (mu^2 + Delta_dim) m^{1/2} on [1..Y]^dim with
    m(u) = min_j u_j  (only the faces u_j = 0 carry the tent; far faces Dirichlet)."""
    shape = (Y,) * dim
    idx = np.indices(shape) + 1
    m = idx.min(axis=0).astype(float)
    return _lowest(m, mu, dim, tol)


def _lowest(m, mu, dim, tol=1e-9, k=1):
    shape = m.shape
    sw = np.sqrt(m)
    lo = [tuple(slice(0, -1) if a == ax else slice(None) for a in range(dim)) for ax in range(dim)]
    hi = [tuple(slice(1, None) if a == ax else slice(None) for a in range(dim)) for ax in range(dim)]

    def mv(x):
        g = sw * x.reshape(shape)
        out = (mu * mu + 2 * dim) * g
        for ax in range(dim):
            out[lo[ax]] -= g[hi[ax]]
            out[hi[ax]] -= g[lo[ax]]
        return (sw * out).ravel()

    n = m.size
    A = LinearOperator((n, n), matvec=mv, dtype=float)
    v0 = (sw * np.exp(-mu * m)).ravel()  # boundary-layer shaped start vector
    vals = eigsh(A, k=k, which="SA", tol=tol, v0=v0, ncv=max(24, 2 * k + 8), maxiter=20000,
                 return_eigenvectors=False)
    return float(np.min(vals))


def window_lmin(b, mu, dim=4, tol=1e-9):
    """lambda_min( W^{1/2} (mu^2 + Delta_dim) W^{1/2} ) for the sup-norm tent on {1..b}^dim."""
    idx = np.indices((b,) * dim) + 1
    m = np.minimum(idx, b + 1 - idx).min(axis=0).astype(float)
    return _lowest(m, mu, dim, tol) * 2.0 / (b + 1)


def fwa2():
    # (a) continuum constant: E(mu)/mu -> 2 (hydrogen ground state f = y exp(-mu y)).
    rows = []
    for mu in (0.4, 0.2, 0.1, 0.05, 0.025):
        E = hydrogen_1d(mu * mu, int(60 / mu))
        rows.append({"mu": mu, "E1/mu": E / mu})
    OUT["tables"]["hydrogen_1d"] = rows
    check("FWA-2a lattice hydrogen: E1(mu)/mu -> 2 as mu -> 0",
          abs(rows[-1]["E1/mu"] - 2) < 0.03 and rows[-1]["E1/mu"] < rows[0]["E1/mu"] + 1e-9 or
          abs(rows[-1]["E1/mu"] - 2) < 0.03, json.dumps(rows))
    # exact identity check of the continuum ground state: f = y exp(-y), integrals of
    # polynomial * exp(-2y) are k!/2^(k+1):  num = 1/4 + 1/4, den = 1/4.
    g = lambda k: Fr(math.factorial(k), 2 ** (k + 1))
    num = (g(0) - 2 * g(1) + g(2)) + g(2)
    den = g(1)
    check("FWA-2a continuum Rayleigh quotient of y*exp(-y) equals 2 (exact)", num / den == 2, str(num / den))
    # (b) free-end (pyramid) constant: e_N(mu, D) = min over D of the free-end problem.
    rows = []
    for mu in (0.2, 0.1, 0.05):
        Ds = range(1, int(40 / mu))
        vals = [hydrogen_1d(mu * mu, D, free_end=True) for D in Ds]
        j = int(np.argmin(vals))
        rows.append({"mu": mu, "min_D E_free/mu": vals[j] / mu, "argmin D*mu": Ds[j] * mu,
                     "E_free(D=1)/mu": vals[0] / mu})
    OUT["tables"]["hydrogen_free_end"] = rows
    check("FWA-2b free-end constant: 1.5 < min_D E_free/mu < 2 (two-sided calibration window)",
          all(1.5 < r["min_D E_free/mu"] < 2 for r in rows), json.dumps(rows))
    # (c) do edges / corners bind below the face value?  (compare with the same-box face problem)
    rows = []
    cases = [(0.25, 64, 2), (0.125, 128, 2), (0.3, 40, 3)]
    if not QUICK:
        cases += [(0.2, 60, 3), (0.4, 26, 4)]
    for mu, Y, dim in cases:
        t0 = time.time()
        Ec = corner_lowest(mu, Y, dim)
        # face reference in the same finite box: hydrogen normal to one face times lowest
        # Dirichlet sines in the other directions (exact for weight m = u_1).
        sig = 2 - 2 * math.cos(math.pi / (Y + 1))
        Ef = hydrogen_1d(mu * mu + (dim - 1) * sig, Y)
        Einf = hydrogen_1d(mu * mu, int(60 / mu))
        rows.append({"mu": mu, "Y": Y, "dim": dim, "E_corner/mu": Ec / mu, "E_face_samebox/mu": Ef / mu,
                     "E_face_infinite/mu": Einf / mu, "ratio": Ec / Ef, "ratio_to_infinite_face": Ec / Einf,
                     "sec": round(time.time() - t0, 1)})
        print("   corner", rows[-1])
    OUT["tables"]["corner_vs_face"] = rows
    check("FWA-2c edges/corners lower the face constant by less than 12% (inside the rigorous bracket)",
          all(0.88 < r["ratio_to_infinite_face"] < 1.02 for r in rows),
          json.dumps([round(r["ratio_to_infinite_face"], 4) for r in rows]))


# --------------------------------------------------------------------------
# FWA-3.  Round-13 weighted criterion in the massive scalar Gaussian control.
#   lambda_b = lambda_min(W^{1/2} J W^{1/2}) / kappa,  J = mu^2 + Delta_4,  kappa = 8 + mu^2
#   gamma    = (c_Sigma/c_0) lambda_b - 8 d_1 / c_0      (scalar graph: 8 axial neighbours)
#   true heat-bath gap of the infinite system: mu^2 / kappa.
# --------------------------------------------------------------------------
def upper_bound_lmin(b, mu, dim=4):
    """Rigorous Rayleigh upper bound: trial f = g(u_1) * prod_{j>1} sin(pi u_j/(b+1)),
    g supported in u_1 <= floor((b+1)/2).  Uses w(u) <= 2 u_1/(b+1)."""
    sig = 2 - 2 * math.cos(math.pi / (b + 1))
    Y = (b + 1) // 2
    return 2.0 / (b + 1) * hydrogen_1d(mu * mu + (dim - 1) * sig, Y)


def lower_bound_lmin(b, mu):
    """Rigorous lower bound from normal lines in the face pyramids (free-end 1D problems)."""
    Dmax = (b + 1) // 2
    return 2.0 / (b + 1) * min(hydrogen_1d(mu * mu, D, free_end=True) for D in range(1, Dmax + 1))


def fwa3():
    dim = 4
    rows = []
    cases = [(1.0, 15), (1.0, 23), (1.0, 31), (2.0, 15), (2.0, 23)]
    if not QUICK:
        cases += [(1.0, 39), (1.0, 47), (2.0, 31), (0.5, 31), (0.5, 47)]
    for mu, b in cases:
        t0 = time.time()
        lm = window_lmin(b, mu, dim)
        ub = upper_bound_lmin(b, mu, dim)
        lb = lower_bound_lmin(b, mu)
        kap = 8 + mu * mu
        cS, c0, d1, d2 = tent_closed(b)
        gam = float(cS / c0) * lm / kap - float(8 * d1 / c0)
        rows.append({"mu": mu, "b": b, "s=mu(b+1)": mu * (b + 1), "lmin": lm, "lower": lb, "upper": ub,
                     "gamma": gam, "gamma/true_gap": gam / (mu * mu / kap), "sec": round(time.time() - t0, 1)})
        print("   window", rows[-1])
    OUT["tables"]["window_4d"] = rows
    check("FWA-3 two-sided bounds bracket the exact 4D weighted window eigenvalue",
          all(r["lower"] <= r["lmin"] * (1 + 1e-7) and r["lmin"] <= r["upper"] * (1 + 1e-7) for r in rows))
    # Threshold window size from the rigorous bounds, for a range of masses.
    thr = []
    for mu in (2.0, 1.0, 0.5, 0.25, 0.1, 0.05, 0.02):
        kap = 8 + mu * mu

        def gam_with(fn, b):
            cS, c0, d1, d2 = tent_closed(b)
            return float(cS / c0) * fn(b, mu) / kap - float(8 * d1 / c0)

        def first_b(fn):
            b = 3
            while gam_with(fn, b) <= 0:
                b += 1 if b < 200 else max(1, b // 200)
                if b > 200000:
                    return None
            return b

        b_nec = first_b(upper_bound_lmin)   # criterion cannot pass below this window
        b_suf = first_b(lower_bound_lmin)   # criterion certainly passes from here on (monotone in b checked below)
        # best certified fraction of the true heat-bath gap, using the rigorous lower bound
        best = max((gam_with(lower_bound_lmin, b) / (mu * mu / kap), b)
                   for b in sorted(set(int(x) for x in np.geomspace(b_suf, 6 * b_suf, 60))))
        bestU = max((gam_with(upper_bound_lmin, b) / (mu * mu / kap), b)
                    for b in sorted(set(int(x) for x in np.geomspace(b_nec, 6 * b_nec, 60))))
        thr.append({"mu": mu, "b_necessary": b_nec, "b_sufficient": b_suf,
                    "mu*b_necessary": mu * b_nec, "mu*b_sufficient": mu * b_suf,
                    "max_efficiency_lower": best[0], "at_b": best[1],
                    "max_efficiency_upper": bestU[0], "at_b_upper": bestU[1]})
        print("   threshold", thr[-1])
    OUT["tables"]["window_threshold"] = thr
    small = [t for t in thr if t["mu"] <= 0.1]
    check("FWA-3 scaling window: criterion (2) needs b >= ~40/mu and passes by ~55/mu in the scalar control",
          all(36 < t["mu*b_necessary"] < 44 and t["mu*b_sufficient"] < 60 for t in small),
          json.dumps([(t["mu"], round(t["mu*b_necessary"], 2), round(t["mu*b_sufficient"], 2)) for t in small]))
    check("FWA-3 efficiency: certified gamma never exceeds 8% of the true heat-bath gap mu^2/kappa (small mu)",
          all(t["max_efficiency_upper"] < 0.08 for t in small),
          json.dumps([(t["mu"], round(t["max_efficiency_upper"], 4)) for t in small]))


# --------------------------------------------------------------------------
# FWA-4.  COL-61/62 fused gate with flat spatial weights, massive Gaussian control.
# --------------------------------------------------------------------------
def lambda_col_gauss(mu2, bs, T):
    """Exact unweighted whole-column gap of the scalar control on a b_s^3 x T Dirichlet window."""
    tau1 = 2 - 2 * math.cos(math.pi / (T + 1))
    sig = 6 * (1 - math.cos(math.pi / (bs + 1)))
    return (mu2 + tau1 + sig) / (mu2 + 6 + tau1)


def lambda_col_bruteforce(mu2, bs, T):
    """Same number from the block-Jacobi matrix D^{-1/2} J D^{-1/2} (dense, small sizes)."""
    n = bs ** 3 * T
    idx = np.arange(n).reshape(bs, bs, bs, T)
    J = np.zeros((n, n))
    D = np.zeros((n, n))
    for x in range(bs):
        for y in range(bs):
            for z in range(bs):
                for t in range(T):
                    i = idx[x, y, z, t]
                    J[i, i] = mu2 + 8
                    D[i, i] = mu2 + 8
                    for (dx, dy, dz, dt) in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
                        X, Yy, Z, Tt = x + dx, y + dy, z + dz, t + dt
                        if X < bs and Yy < bs and Z < bs and Tt < T:
                            j = idx[X, Yy, Z, Tt]
                            J[i, j] = J[j, i] = -1
                            if dt == 1:
                                D[i, j] = D[j, i] = -1
    w, V = np.linalg.eigh(D)
    Dm = V @ np.diag(w ** -0.5) @ V.T
    return float(np.linalg.eigvalsh(Dm @ J @ Dm)[0])


def gate_gamma(lam_col, m, bs, kappaR, wilson=True):
    if wilson:
        Ss, nc = 12.0 / bs - 2.0 / bs ** 2, 26.0
    else:  # scalar graph: 6 spatial neighbours
        Ss, nc = 6.0 / bs, 14.0
    Dt = 3.0 / (2 * m * m + 1)
    return 3 * m * (1 - kappaR) / (2 * m * m + 1) * lam_col - 3 * Ss - (nc - 2 * Ss) * Dt


def fwa4():
    for (mu2, bs, T) in ((0.3, 3, 5), (1.0, 2, 7), (0.05, 3, 3)):
        a, bf = lambda_col_gauss(mu2, bs, T), lambda_col_bruteforce(mu2, bs, T)
        check(f"FWA-4 column gap formula = block-Jacobi matrix (mu2={mu2}, bs={bs}, T={T})",
              abs(a - bf) < 1e-10, f"{a:.12f} vs {bf:.12f}")
    # (a) COL-62 continuum scale balance: b_s = L_ref/a, R = ceil(a^-alpha), m = h_ref/(a R), mu = a m_phys.
    rows = []
    worst_margin = -1e9
    for alpha in (0.55, 0.7, 0.8, 0.95):
        for a in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
            Lref = href = mphys = 1.0
            bs = max(3, round(Lref / a))
            R = math.ceil(a ** -alpha)
            m = max(2, round(href / (a * R)))
            lam = lambda_col_gauss((a * mphys) ** 2, bs, 2 * m * R - 1)
            G = gate_gamma(lam, m, bs, 0.0, wilson=True)
            Gs = gate_gamma(lam, m, bs, 0.0, wilson=False)
            rows.append({"alpha": alpha, "a": a, "b_s": bs, "R": R, "m": m, "lambda_col": lam,
                         "60/m": 60.0 / m, "lambda_col*m/60": lam * m / 60, "Gamma_wilson_graph": G,
                         "Gamma_scalar_graph": Gs})
            worst_margin = max(worst_margin, G, Gs)
    OUT["tables"]["col62_scale_balance"] = rows
    check("FWA-4a COL-62 scale balance: Gamma < 0 and lambda_col < 60/m at every sampled (alpha, a)",
          worst_margin < 0 and all(r["lambda_col*m/60"] < 1 for r in rows), f"max Gamma = {worst_margin:.4g}")
    # (b) exhaustive scan: where can the gate pass at all in the control (kappa_R = 0, scalar-graph constants)?
    best = None
    passes = []
    for mu in (1.0, 0.7, 0.5, 0.35, 0.25):
        mu2 = mu * mu
        found = None
        for bs in sorted(set(int(x) for x in np.geomspace(3, 3e7, 400))):
            ms = sorted(set(int(x) for x in np.geomspace(2, 3e4, 240)))
            g = max((gate_gamma(lambda_col_gauss(mu2, bs, 2 * m * 1 - 1), m, bs, 0.0, wilson=False), m) for m in ms)
            if g[0] > 0:
                found = (bs, g[1])
                break
        passes.append({"mu": mu, "first b_s with Gamma>0": found[0] if found else None,
                       "m": found[1] if found else None,
                       "b_s*mu^4": found[0] * mu ** 4 if found else None,
                       "analytic lower bound 22000/mu^4": 22000 / mu ** 4})
        print("   gate scan", passes[-1])
    OUT["tables"]["col61_first_pass"] = passes
    check("FWA-4b gate can pass only for b_s >= 2.2e4/mu^4 (scalar constants, kappa_R=0, R=1)",
          all(p["first b_s with Gamma>0"] is not None and p["first b_s with Gamma>0"] >= 22000 / p["mu"] ** 4
              for p in passes), json.dumps([(p["mu"], p["first b_s with Gamma>0"]) for p in passes]))
    # (c) the directly certified variant: lambda_w <= 2(mu^2+sigma+tau_1)/(mu^2+6); needs b_s >~ 36/mu^2.
    rows = []
    for mu in (1.0, 0.5, 0.25, 0.1):
        mu2 = mu * mu
        found = None
        for bs in sorted(set(int(x) for x in np.geomspace(3, 1e6, 600))):
            for m in sorted(set(int(x) for x in np.geomspace(2, 1e4, 200))):
                T = 2 * m - 1
                tau1 = 2 - 2 * math.cos(math.pi / (T + 1))
                sig = 6 * (1 - math.cos(math.pi / (bs + 1)))
                lam_w_upper = 2 * (mu2 + sig + tau1) / (mu2 + 6)
                Ss, nc, Dt = 6.0 / bs, 14.0, 3.0 / (2 * m * m + 1)
                if 3 * m * m / (2 * m * m + 1) * lam_w_upper - 3 * Ss - (nc - 2 * Ss) * Dt > 0:
                    found = (bs, m)
                    break
            if found:
                break
        rows.append({"mu": mu, "first b_s": found[0] if found else None, "m": found[1] if found else None,
                     "b_s*mu^2": found[0] * mu2 if found else None})
    OUT["tables"]["col61_direct_variant"] = rows
    check("FWA-4c directly-certified variant still needs b_s >= 35/mu^2 (flat spatial weights)",
          all(r["first b_s"] is not None and r["b_s*mu^2"] >= 35 for r in rows), json.dumps(rows))


# --------------------------------------------------------------------------
# FWA-4.5  Temporal obstruction for fused time blocks (block family of COL-61).
#   Blocks (x, j): one spatial site at the 2R-1 times I_j = {(j-1)R+1 .. (j+1)R-1}, j = 1..2m-1,
#   T = 2mR-1.  For weights w(x,j) <= tau_j = min(j,2m-j)/m the weighted block constant obeys
#   lambda_w <= lambda_t(nu2) := lambda_min(J_t^{1/2} M_t J_t^{1/2}),  J_t = nu2 + Delta_T,
#   M_t = sum_j tau_j P_j^T (kappa0 + Delta_{I_j})^{-1} P_j,  nu2 = mu^2 + sigma, kappa0 = mu^2 + 2 d_s.
# --------------------------------------------------------------------------
def _path_laplacian(n, shift):
    return sp.diags([np.full(n, shift + 2.0), -np.ones(n - 1), -np.ones(n - 1)], [0, 1, -1], format="csc")


def fused_time_matrices(nu2, R, m, kappa0):
    T = 2 * m * R - 1
    L = 2 * R - 1
    J = _path_laplacian(T, nu2)
    JIinv = np.linalg.inv(_path_laplacian(L, kappa0).toarray())
    rows, cols, vals = [], [], []
    ii, jj = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    for j in range(1, 2 * m):
        s0 = (j - 1) * R
        rows.append((ii + s0).ravel())
        cols.append((jj + s0).ravel())
        vals.append((min(j, 2 * m - j) / m) * JIinv.ravel())
    M = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(T, T))
    return J, M


def fused_time_lambda(nu2, R, m, kappa0):
    """lambda_t: smallest eigenvalue of the pencil (J M J) h = lam J h."""
    J, M = fused_time_matrices(nu2, R, m, kappa0)
    T = J.shape[0]
    A = (J @ M @ J).tocsc()
    if T <= 400:
        return float(eigh(A.toarray(), J.toarray(), eigvals_only=True, subset_by_index=[0, 0])[0])
    v0 = np.sin(np.pi * np.arange(1, T + 1) / (T + 1))
    val = eigsh(A, k=1, M=J, sigma=0.0, which="LM", v0=v0, tol=1e-11, return_eigenvectors=False)
    return float(val[0])


def cutoff_coulomb(nu2, R, T):
    """E_R(nu2; T) = min g^T (nu2 + Delta_T) g / sum_t g_t^2/(t+R-1)   (tridiagonal)."""
    y = np.arange(1, T + 1, dtype=float) + (R - 1)
    return float(eigh_tridiagonal(y * (nu2 + 2), -np.sqrt(y[:-1] * y[1:]), select="i", select_range=(0, 0))[0][0])


def fused_block_bruteforce(mu2, bs, R, m):
    """Exact weighted block constant of the (1 space + 1 time) scalar control with flat spatial weights."""
    T = 2 * m * R - 1
    L = 2 * R - 1
    n = bs * T
    idx = np.arange(n).reshape(bs, T)
    J = np.zeros((n, n))
    for x in range(bs):
        for t in range(T):
            i = idx[x, t]
            J[i, i] = mu2 + 4
            if x + 1 < bs:
                J[i, idx[x + 1, t]] = J[idx[x + 1, t], i] = -1
            if t + 1 < T:
                J[i, idx[x, t + 1]] = J[idx[x, t + 1], i] = -1
    M = np.zeros((n, n))
    for x in range(bs):
        for j in range(1, 2 * m):
            blk = idx[x, (j - 1) * R:(j - 1) * R + L]
            M[np.ix_(blk, blk)] += (min(j, 2 * m - j) / m) * np.linalg.inv(J[np.ix_(blk, blk)])
    return float(eigh(J @ M @ J, J, eigvals_only=True, subset_by_index=[0, 0])[0])


def sup_tent_aniso(bs, bt):
    """c_Sigma/c_0 and normalised shift losses of w = min(spatial tent, temporal tent) on bs^3 x bt."""
    xs = 2.0 * np.minimum(np.arange(1, bs + 1), bs - np.arange(0, bs)) / (bs + 1)
    ts = 2.0 * np.minimum(np.arange(1, bt + 1), bt - np.arange(0, bt)) / (bt + 1)
    w = np.minimum(np.minimum(xs[:, None, None, None], xs[None, :, None, None]),
                   np.minimum(xs[None, None, :, None], ts[None, None, None, :]))
    wp = np.pad(w, 1)
    c0, cS = float((w * w).sum()), float(w.sum())
    d_s = 0.5 * float(((wp[1:, :, :, :] - wp[:-1, :, :, :]) ** 2).sum())
    d_t = 0.5 * float(((wp[:, :, :, 1:] - wp[:, :, :, :-1]) ** 2).sum())
    d_st = 0.5 * float(((wp[1:, :, :, 1:] - wp[:-1, :, :, :-1]) ** 2).sum())
    return {"b_s": bs, "b_t": bt, "cS/c0": cS / c0, "(b_s+1)^2 d_s/c0": (bs + 1) ** 2 * d_s / c0,
            "(b_t+1)^2 d_t/c0": (bt + 1) ** 2 * d_t / c0,
            "d_st/(d_s+d_t)": d_st / (d_s + d_t)}


def fwa4t():
    # (a) the temporal reduction is exact for flat spatial weights (1+1 dimensional instance)
    for (mu2, bs, R, m) in ((0.3, 4, 2, 3), (0.05, 3, 3, 2), (1.0, 5, 1, 4)):
        sig1 = 2 - 2 * math.cos(math.pi / (bs + 1))
        full = fused_block_bruteforce(mu2, bs, R, m)
        red = fused_time_lambda(mu2 + sig1, R, m, mu2 + 2)
        check(f"FWA-4.5a temporal reduction = full fused-block constant (1+1 dim, mu2={mu2}, bs={bs}, R={R}, m={m})",
              abs(full - red) < 1e-9, f"{full:.12f} vs {red:.12f}")
    # (b) lambda_t <= 2 E_R/(kappa0 m R)  and  E_R <= E_H/(1-(R-1)(1-r^2)) for long windows
    rows = []
    ok = True
    for (nu, R, m) in ((0.2, 1, 60), (0.2, 2, 120), (0.2, 4, 240), (0.1, 1, 150), (0.1, 3, 300), (0.4, 2, 40),
                       (0.1, 8, 200), (0.05, 2, 500)):
        nu2 = nu * nu
        T = 2 * m * R - 1
        lam = fused_time_lambda(nu2, R, m, nu2 + 6)
        ER = cutoff_coulomb(nu2, R, T)
        bound = 2 * ER / ((nu2 + 6) * m * R)
        EH = nu * math.sqrt(4 + nu2)
        r = (2 + nu2 - EH) / 2
        half = EH / (1 - (R - 1) * (1 - r * r)) if (R - 1) * (1 - r * r) < 1 else float("inf")
        rows.append({"nu": nu, "R": R, "m": m, "T": T, "lambda_t": lam, "bound 2E_R/(kappa0 m R)": bound,
                     "lambda_t/bound": lam / bound, "E_R/nu": ER / nu, "half-line bound/nu": half / nu})
        ok = ok and lam <= bound * (1 + 1e-9) and ER <= half * (1 + 1e-6)
    OUT["tables"]["fused_time_bound"] = rows
    check("FWA-4.5b lambda_t <= 2 E_R/(kappa0 m R) and E_R <= E_H/(1-(R-1)(1-r^2))", ok,
          json.dumps([(r["nu"], r["R"], round(r["lambda_t/bound"], 3), round(r["E_R/nu"], 3)) for r in rows]))
    # (c) thresholds in m (number of half-blocks), sigma = 0 (b_s = infinity), kappa0 = nu^2 + 6.
    #     Gate necessary conditions:  m^2 lambda_w > n_c = 14   (COL-61 flat x tent weights, scalar block graph)
    #                                 m^2 lambda_w > 8.75        (sup-norm tent, asymptotic constants 3, 14*(15/2)/(2m)^2)
    #     m_low : first m at which the RIGOROUS upper bound 2 m E_R/(kappa0 R) exceeds the constant
    #             (exhaustive scan, so every m < m_low fails);
    #     m_star: first m at which the exact m^2 lambda_t exceeds it (bisection on [m_low, ...]; monotonicity
    #             checked on a grid there, not proved).
    cases = [(0.4, 1), (0.2, 1), (0.2, 2), (0.1, 1)] if QUICK else \
            [(0.4, 1), (0.4, 2), (0.4, 4), (0.2, 1), (0.2, 2), (0.2, 4), (0.1, 1), (0.1, 2), (0.1, 4), (0.1, 8),
             (0.05, 1), (0.05, 2), (0.05, 4), (0.025, 1), (0.025, 4)]
    rows = []
    consistent = True
    for (nu, R) in cases:
        nu2 = nu * nu
        k0 = nu2 + 6
        row = {"nu": nu, "R": R, "R*nu": R * nu}

        def exact(m):
            return m * m * fused_time_lambda(nu2, R, m, k0)

        for (thr, tag) in ((14.0, "col61"), (8.75, "sup")):
            m = 2
            while 2 * m * cutoff_coulomb(nu2, R, 2 * m * R - 1) / (k0 * R) <= thr:
                m += 1
            m_low = m
            lo, hi = m_low - 1, m_low           # exact(lo) <= thr is guaranteed by the bound
            while exact(hi) <= thr:
                lo, hi = hi, 2 * hi
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if exact(mid) > thr:
                    hi = mid
                else:
                    lo = mid
            m_star = hi
            # monotonicity is only needed (and only claimed) on the bisection range [m_low, m_star];
            # below m_low the rigorous bound already excludes the gate (m^2 lambda_t is not monotone at m = 2, 3).
            grid = sorted(set(int(x) for x in np.geomspace(max(2, m_low - 1), 2 * m_star, 14)))
            vals = [exact(g) for g in grid]
            mono = all(v2 >= v1 * (1 - 1e-9) for v1, v2 in zip(vals, vals[1:]))
            consistent = consistent and mono and m_low <= m_star and exact(m_star - 1) <= thr < exact(m_star)
            row.update({f"m_low_{tag}": m_low, f"m_low_{tag}*nu/R": m_low * nu / R, f"m_star_{tag}": m_star,
                        f"m_star_{tag}*nu/R": m_star * nu / R, f"monotone_on_grid_{tag}": mono})
        row["time extent 2*m_low_col61*R*nu"] = 2 * row["m_low_col61"] * R * nu
        row["time extent 2*m_star_col61*R*nu"] = 2 * row["m_star_col61"] * R * nu
        rows.append(row)
        print("   fused threshold", row)
    OUT["tables"]["fused_time_threshold"] = rows
    small = [r for r in rows if r["R*nu"] <= 0.125 + 1e-12]
    check("FWA-4.5c exact threshold m_star >= rigorous m_low; m^2 lambda_t monotone on a grid over [m_low, 2 m_star]", consistent,
          json.dumps([(r["nu"], r["R"], r["m_low_col61"], r["m_star_col61"]) for r in rows]))
    check("FWA-4.5c fused blocks (COL-61 weights): every m < 15 R/nu fails whenever R nu <= 1/8",
          len(small) > 0 and all(r["m_low_col61"] >= 15 * r["R"] / r["nu"] for r in small),
          json.dumps([(r["nu"], r["R"], round(r["m_low_col61*nu/R"], 2), round(r["m_star_col61*nu/R"], 2))
                      for r in small]))
    check("FWA-4.5c first passing time extent grows like R^2/nu: 2 m R nu >= 30 R^2 (rigorous) for R nu <= 1/8",
          all(r["time extent 2*m_low_col61*R*nu"] >= 30 * r["R"] ** 2 for r in small),
          json.dumps([(r["nu"], r["R"], round(r["time extent 2*m_low_col61*R*nu"], 1),
                       round(r["time extent 2*m_star_col61*R*nu"], 1)) for r in rows]))
    check("FWA-4.5c sup-norm tent with fused blocks: m_low >= 9 R/nu whenever R nu <= 1/8 (asymptotic constants)",
          all(r["m_low_sup"] >= 9 * r["R"] / r["nu"] for r in small),
          json.dumps([(r["nu"], r["R"], round(r["m_low_sup*nu/R"], 2), round(r["m_star_sup*nu/R"], 2))
                      for r in small]))
    # (d) geometry of the anisotropic sup-norm tent (used for the sup-norm column of the table)
    boxes = [(16, 48), (24, 12)] if QUICK else [(16, 48), (24, 12), (32, 96), (48, 24)]
    geo = [sup_tent_aniso(bs, bt) for (bs, bt) in boxes]
    OUT["tables"]["sup_tent_anisotropic"] = geo
    big = geo[-2:]
    check("FWA-6 anisotropic sup-norm tent: cS/c0 ~ 3, per-axis shift loss ~ (15/2)/(b_j+1)^2, mixed loss ~ sum",
          all(abs(g["cS/c0"] - 3) < 0.25 and abs(g["(b_s+1)^2 d_s/c0"] - 7.5) < 1.2
              and abs(g["(b_t+1)^2 d_t/c0"] - 7.5) < 1.2 and abs(g["d_st/(d_s+d_t)"] - 1) < 0.1 for g in big),
          json.dumps([{k: round(v, 3) for k, v in g.items()} for g in geo]))


# --------------------------------------------------------------------------
# FWA-5.  Temporal-gauge massive LINK Gaussian control (Wilson raw graph, g = 14).
#   Q(A) = sum (A_e(t+1)-A_e(t))^2 + sum_p (curl A)_p(t)^2 + mu^2 sum A_e(t)^2 ,  kappa = 6 + mu^2.
#   A pure-gauge trial vector (gradient of a one-site potential, smooth in time) has no
#   magnetic energy, so it can sit in the low-weight layer next to a spatial face.
# --------------------------------------------------------------------------
def link_trial_quotient(b, mu2):
    """Exact Rayleigh quotient f^T J f / sum f^2/w of the trial vector of Proposition FWA-5."""
    tau = 2 - 2 * math.cos(math.pi / (b - 1))
    return 24.0 * (mu2 + tau) / (7.0 * (b + 1))


def link_bruteforce(b, mu2):
    """Dense check on a small window: build J for the link control on {1..b}^4, the tent
    weights, the trial vector, and return (lambda_min(W^1/2 J W^1/2), trial quotient)."""
    import itertools
    sites = list(itertools.product(range(1, b + 1), repeat=4))  # (t, x1, x2, x3)
    var = {}
    for u in sites:
        for nu in (1, 2, 3):
            var[(u, nu)] = len(var)
    n = len(var)
    J = np.zeros((n, n))

    def add_form(coeffs):  # add (sum c_i A_i)^2 ; variables outside the window are frozen at 0
        items = [(var[k], c) for k, c in coeffs if k in var]
        for i, ci in items:
            for j, cj in items:
                J[i, j] += ci * cj

    def sh(u, ax, k=1):
        v = list(u); v[ax] += k
        return tuple(v)

    big = list(itertools.product(range(0, b + 1), repeat=4))
    for u in big:
        for nu in (1, 2, 3):
            add_form([((sh(u, 0), nu), 1.0), ((u, nu), -1.0)])          # electric term
        for (m_, n_) in ((1, 2), (1, 3), (2, 3)):                        # magnetic plaquettes
            add_form([((u, m_), 1.0), ((sh(u, m_), n_), 1.0), ((sh(u, n_), m_), -1.0), ((u, n_), -1.0)])
    J += mu2 * np.eye(n)
    w = np.zeros(n)
    for (u, nu), i in var.items():
        w[i] = 2.0 * min(min(c, b + 1 - c) for c in u) / (b + 1)
    kap = np.diag(J)
    assert np.allclose(kap, 6 + mu2), "interior diagonal must be 6 + mu^2"
    deg = (np.abs(J - np.diag(kap)) > 1e-12).sum(axis=1).max()
    M = np.sqrt(w)[:, None] * J * np.sqrt(w)[None, :]
    lmin = float(np.linalg.eigvalsh(M)[0])
    h = (b + 1) // 2
    f = np.zeros(n)
    for t in range(2, b):
        c = math.sin(math.pi * (t - 1) / (b - 1))
        x0 = (t, 2, h, h)
        for nu in (1, 2, 3):
            f[var[(x0, nu)]] = -c
            f[var[(sh(x0, nu, -1), nu)]] = c
    quo = float(f @ J @ f / np.sum(f * f / w))
    return lmin, quo, int(deg)


def fwa5():
    b, mu2 = 5, 0.09
    lmin, quo, deg = link_bruteforce(b, mu2)
    check("FWA-5 link control: interaction degree is 14 (Wilson raw graph)", deg == 14, str(deg))
    check("FWA-5 link control: trial quotient matches closed form and bounds lambda_min (b=5)",
          abs(quo - link_trial_quotient(b, mu2)) < 1e-10 and lmin <= quo + 1e-12,
          f"lambda_min={lmin:.6f}, trial={quo:.6f}")
    rows = []
    for mu in (1.0, 0.5, 0.25, 0.1, 0.05):
        mu2 = mu * mu
        kap = 6 + mu2
        bb = 5
        while True:
            cS, c0, d1, d2 = tent_closed(bb)
            gam_up = float(cS / c0) * link_trial_quotient(bb, mu2) / kap - float((10 * d1 + 2 * d2) / c0)
            if gam_up > 0:
                break
            bb += 1 if bb < 400 else bb // 400
        rows.append({"mu": mu, "first b with gamma_upper>0": bb, "b*mu^2": bb * mu2, "b*mu": bb * mu})
    OUT["tables"]["link_control_threshold"] = rows
    check("FWA-5 link control with one common mass: criterion (2) needs b >= ~60/mu^2 (not ~40/mu)",
          all(r["b*mu^2"] > 55 for r in rows), json.dumps(rows))


# --------------------------------------------------------------------------
# FWA-6.  Weight design: lambda(w) <= min w in every model, so product tents never pass.
# --------------------------------------------------------------------------
def fwa6():
    ok = True
    worst = None
    for b in range(3, 400):
        t = [Fr(2 * min(u, b + 1 - u), b + 1) for u in range(1, b + 1)]
        s1, s2 = sum(t), sum(x * x for x in t)
        dd = sum((t[i] - (t[i + 1] if i + 1 < b else 0)) ** 2 for i in range(b)) + t[0] ** 2
        d1 = Fr(1, 2) * dd * s2 ** 3            # one-axis shift loss of the product tent
        c0, cS = s2 ** 4, s1 ** 4
        gam_best = cS / c0 * Fr(2, b + 1) ** 4 - 8 * d1 / c0   # uses lambda <= min w, scalar graph
        ok = ok and gam_best < 0
        worst = gam_best if worst is None else max(worst, gam_best)
    check("FWA-6 product tent: (c_Sigma/c_0) min(w) - B < 0 for every 3 <= b < 400 (model independent)",
          ok, f"max over b = {float(worst):.4g}")


# --------------------------------------------------------------------------
# FWA-7.  Trapezoid weight  w(u) = min(depth(u), l)/l  (ramp of l sites, plateau 1).
#   Lemma: if mu^2 <= Lambda(l) then lambda_min(W^{1/2} J W^{1/2}) >= mu^2 for every box size, i.e. the
#   weighted window gap is the full bulk gap.  Lambda(l) l^2 -> x_c^2, x_c = 1.7590250...
# --------------------------------------------------------------------------
def trap_closed(b, l, dim=4):
    """c_Sigma, c_0, d_1, d_2 of the trapezoid (exact rationals); l = (b+1)//2 reproduces the tent up to scale."""
    assert 1 <= l <= (b + 1) // 2
    n = [b + 2 - 2 * k for k in range(1, l + 1)]
    cS = Fr(1, l) * sum(x ** dim for x in n)
    c0 = Fr(1, l * l) * sum((2 * k - 1) * n[k - 1] ** dim for k in range(1, l + 1))

    def d(j):
        return Fr(1, l * l) * sum(x ** dim - x ** (dim - j) * (x - 1) ** j for x in n)

    return cS, c0, d(1), d(2)


def trap_brute(b, l, dim=4):
    pad = 2
    shape = (b + 2 * pad,) * dim
    idx = np.indices(shape) - pad + 1
    m = np.minimum(idx, b + 1 - idx).min(axis=0)
    m = np.where(m > 0, np.minimum(m, l), 0).astype(object)
    S1, S2 = int(m.sum()), int((m * m).sum())
    sh1 = np.roll(m, 1, axis=0)
    sh2 = np.roll(np.roll(m, 1, axis=0), 1, axis=1)
    D1, D2 = int(((m - sh1) ** 2).sum()), int(((m - sh2) ** 2).sum())
    return Fr(S1, l), Fr(S2, l * l), Fr(D1, 2 * l * l), Fr(D2, 2 * l * l)


def trap_geom(b, l):
    """float version of trap_closed (dim = 4) for large windows."""
    k = np.arange(1, l + 1, dtype=float)
    n = b + 2 - 2 * k
    return ((n ** 4).sum() / l, ((2 * k - 1) * n ** 4).sum() / l ** 2,
            (n ** 3).sum() / l ** 2, (n ** 4 - n ** 2 * (n - 1) ** 2).sum() / l ** 2)


def ramp_lambda(l):
    """Lambda(l) = min  sum_{k=1}^{l-1} (g_k - g_{k-1})^2 / sum_{k=1}^{l-1} g_k^2 (l-k)/k ,  g_0 = 0."""
    if l <= 1:
        return math.inf
    k = np.arange(1, l, dtype=float)
    pot = (l - k) / k
    diag = np.full(l - 1, 2.0)
    diag[-1] = 1.0
    if l == 2:
        return float(diag[0] / pot[0])
    return float(eigh_tridiagonal(diag / pot, -1.0 / np.sqrt(pot[:-1] * pot[1:]), select="i",
                                  select_range=(0, 0))[0][0])


def kummer_xc():
    """x_c: root of d/dy [ y exp(-y) M(1 - x/2, 2, 2y) ] at y = x  (continuum threshold -g''+g = x g/y, g'(x)=0)."""
    def gp(x):
        a = 1 - x / 2
        return (1 - x) * hyp1f1(a, 2, 2 * x) + x * a * hyp1f1(a + 1, 3, 2 * x)
    return float(brentq(gp, 1.5, 1.9, xtol=1e-14))


def lines_ok(mu2, l, Dmax, E=None):
    """True iff every free-end normal line of length D <= Dmax satisfies
    sum_k [(g_k-g_{k-1})^2 + mu2 g_k^2] >= E sum_k g_k^2/min(k,l)   (default E = mu2*l):
    all pivots p_1 = a_1, p_k = a_k - 1/p_{k-1}, a_k = mu2 + 2 - E/min(k,l), must be >= 1."""
    E = mu2 * l if E is None else E
    p = math.inf
    for k in range(1, Dmax + 1):
        p = mu2 + 2.0 - E / min(k, l) - 1.0 / p
        if p < 1.0 - 1e-12:
            return False
    return True


def free_min_vec(mu2, Dmax, ls):
    """min_{1<=D<=Dmax} of the free-end 1D constant with weight 1/min(k,l), for an array of ramp lengths
    (bisection on E using the pivot criterion of lines_ok; l = inf gives the pure 1/k weight of FWA-2)."""
    ls = np.asarray(ls, dtype=float)
    lo = np.zeros_like(ls)
    hi = np.full(ls.shape, 1.0 + mu2)             # D = 1: E_free = 1 + mu2
    for _ in range(64):
        E = 0.5 * (lo + hi)
        ok = np.ones(ls.shape, dtype=bool)
        p = np.full(ls.shape, np.inf)
        for k in range(1, Dmax + 1):
            p = np.where(ok, mu2 + 2.0 - E / np.minimum(k, ls) - 1.0 / p, 2.0)
            ok &= p >= 1.0
        lo = np.where(ok, E, lo)
        hi = np.where(ok, hi, E)
    return lo


def dir_trap(nu2, Y, l):
    """min g^T (nu2 + Delta_Y) g / sum_k g_k^2/min(k,l)   (Dirichlet at Y+1): Rayleigh upper bound ingredient."""
    y = np.minimum(np.arange(1, Y + 1, dtype=float), l)
    return float(eigh_tridiagonal(y * (nu2 + 2.0), -np.sqrt(y[:-1] * y[1:]), select="i", select_range=(0, 0))[0][0])


def window_lmin_trap(b, l, mu, dim=4, tol=1e-9):
    idx = np.indices((b,) * dim) + 1
    m = np.minimum(np.minimum(idx, b + 1 - idx).min(axis=0), l).astype(float)
    return _lowest(m, mu, dim, tol) / l


def fwa7():
    # (a) exact geometry
    for (b, l) in ((5, 1), (5, 2), (6, 3), (7, 2), (8, 4), (9, 3)) if not QUICK else ((5, 2), (6, 3), (7, 2)):
        check(f"FWA-7a closed trapezoid formulas = brute force, b={b}, l={l}", trap_closed(b, l) == trap_brute(b, l))
    cS, c0, d1, d2 = trap_closed(23, 12)
    tS, t0, t1, t2 = tent_closed(23)
    check("FWA-7a trapezoid with l = (b+1)/2 is the tent (scale-invariant ratios agree)",
          cS * cS / c0 == tS * tS / t0 and d1 / c0 == t1 / t0 and d2 / c0 == t2 / t0)
    # (b) the critical ramp constant x_c and its identification with the free-end hydrogen constant e_N
    xc = kummer_xc()
    lam_rows = [{"l": l, "Lambda(l)": ramp_lambda(l), "Lambda(l)*l^2": ramp_lambda(l) * l * l}
                for l in (2, 3, 4, 5, 8, 16, 32, 64, 128, 256, 512)]
    eN = [{"mu": mu, "min_D E_free/mu": float(free_min_vec(mu * mu, int(12 / mu), [np.inf])[0]) / mu}
          for mu in (0.1, 0.05, 0.02, 0.01)]
    OUT["tables"]["ramp_threshold"] = {"x_c": xc, "x_c^2": xc * xc, "Lambda": lam_rows, "e_N": eN}
    check("FWA-7b x_c = 1.7590250 (Kummer threshold equation)", abs(xc - 1.7590250020) < 1e-8, f"{xc:.12f}")
    check("FWA-7b Lambda(l) l^2 -> x_c^2 and Lambda(2) = 1",
          abs(lam_rows[-1]["Lambda(l)*l^2"] / (xc * xc) - 1) < 0.01 and abs(lam_rows[0]["Lambda(l)"] - 1) < 1e-12,
          json.dumps([(r["l"], round(r["Lambda(l)*l^2"], 4)) for r in lam_rows]))
    check("FWA-7b free-end hydrogen constant e_N(mu) -> x_c (same number as the critical ramp)",
          abs(eN[-1]["min_D E_free/mu"] - xc) < 2e-4 and all(r["min_D E_free/mu"] > xc for r in eN),
          json.dumps([(r["mu"], round(r["min_D E_free/mu"], 6)) for r in eN]))
    # (c) Lemma FWA-7.1 and its sharpness, checked through the pivot recursion on all line lengths <= 5000
    ok_in, ok_out = True, True
    for l in (2, 3, 5, 10, 40, 200):
        L = ramp_lambda(l)
        ok_in = ok_in and lines_ok(L * (1 - 1e-9), l, 5000)
        ok_out = ok_out and not lines_ok(L * 1.02, l, 5000)
    check("FWA-7c mu^2 <= Lambda(l)  =>  every normal line has constant mu^2 (all D <= 5000)", ok_in)
    check("FWA-7c sharp: mu^2 = 1.02 Lambda(l) violates the line inequality", ok_out)
    # (d) direct 4D eigenvalues of trapezoid windows:  mu^2 <= lambda_min <= mu^2 + 4 sigma_b
    cases = [(1.0, 15, 2), (1.0, 23, 2), (0.6, 23, 3)]
    if not QUICK:
        cases += [(0.6, 31, 3), (0.45, 31, 4), (1.0, 39, 2)]
    rows = []
    for mu, b, l in cases:
        t0_ = time.time()
        lm = window_lmin_trap(b, l, mu)
        sig = 2 - 2 * math.cos(math.pi / (b + 1))
        kap = 8 + mu * mu
        cS, c0, d1, d2 = trap_geom(b, l)
        gam = cS / c0 * lm / kap - 8 * d1 / c0
        tS, t0, t1, t2 = tent_closed(b)
        gam_tent_upper = float(tS / t0) * upper_bound_lmin(b, mu) / kap - float(8 * t1 / t0)
        rows.append({"mu": mu, "b": b, "l": l, "Lambda(l)": ramp_lambda(l), "lmin": lm, "mu^2": mu * mu,
                     "mu^2+4sigma_b": mu * mu + 4 * sig, "gamma_trapezoid": gam,
                     "gamma_trapezoid/true_gap": gam / (mu * mu / kap),
                     "gamma_tent_upper/true_gap": gam_tent_upper / (mu * mu / kap),
                     "sec": round(time.time() - t0_, 1)})
        print("   trapezoid window", rows[-1])
    OUT["tables"]["trapezoid_window_4d"] = rows
    check("FWA-7d exact 4D trapezoid eigenvalue lies in [mu^2, mu^2 + 4 sigma_b] when mu^2 <= Lambda(l)",
          all(r["mu^2"] <= r["Lambda(l)"] * (1 + 1e-12) and r["mu^2"] * (1 - 1e-7) <= r["lmin"]
              <= r["mu^2+4sigma_b"] * (1 + 1e-7) for r in rows))
    # (e) scaling tables: rigorous margin at l = l_c(mu) from the Lemma, bracket optimum over l, tent for reference
    mus = (0.2, 0.1) if QUICK else (0.2, 0.1, 0.05)
    s_list = (32, 36, 40, 64, 128) if QUICK else (30, 32, 34, 36, 38, 40, 48, 64, 96, 128, 256, 512)
    tab, thr = [], []
    for mu in mus:
        mu2, kap = mu * mu, 8 + mu * mu
        lc = 1
        while ramp_lambda(lc + 1) >= mu2:
            lc += 1

        def eff_rig(b):
            cS, c0, d1, d2 = trap_geom(b, min(lc, (b + 1) // 2))
            return (cS / c0 * mu2 / kap - 8 * d1 / c0) * kap / mu2

        def eff_upper_best(b, ls):
            sig = 2 - 2 * math.cos(math.pi / (b + 1))
            best = (-1e9, None)
            for l in ls:
                cS, c0, d1, d2 = trap_geom(b, int(l))
                up = min(dir_trap(mu2 + 3 * sig, b, int(l)) / l, mu2 + 4 * sig)
                best = max(best, ((cS / c0 * up / kap - 8 * d1 / c0) * kap / mu2, int(l)))
            return best

        for s in s_list:
            b = int(round(s / mu))
            Dmax = (b + 1) // 2
            ls = np.unique(np.concatenate([np.arange(1, min(Dmax, int(6 / mu)) + 1),
                                           np.geomspace(1, Dmax, 60).astype(int), [Dmax]]))
            low = free_min_vec(mu2, Dmax, ls) / ls
            effs_lo = []
            for l, lam in zip(ls, low):
                cS, c0, d1, d2 = trap_geom(b, int(l))
                effs_lo.append((cS / c0 * lam / kap - 8 * d1 / c0) * kap / mu2)
            i = int(np.argmax(effs_lo))
            up = eff_upper_best(b, ls)
            tab.append({"mu": mu, "s": s, "b": b, "l_c": lc, "eff_rigorous_at_l_c": eff_rig(b),
                        "eff_lower_best": effs_lo[i], "best_l*mu": float(ls[i] * mu),
                        "eff_upper_best": up[0], "upper_best_l*mu": up[1] * mu,
                        "eff_tent_lower": effs_lo[-1], "s*(1-eff_rigorous)": s * (1 - eff_rig(b)),
                        "s*(1-eff_upper_best)": s * (1 - up[0])})
            print("   trapezoid scaling", tab[-1])
        b = int(20 / mu)
        while eff_rig(b) <= 0:
            b += 1
        b_suf = b
        # necessary side: Rayleigh upper bounds.  For mu >= 0.1 the scan is exhaustive (every window 3 <= b and
        # every ramp 1 <= l <= (b+1)/2); for smaller mu it starts at 28/mu and uses a grid of ramps.
        exhaustive = mu >= 0.1 - 1e-12

        def all_ramps(b):
            Dmax = (b + 1) // 2
            if exhaustive:
                return np.arange(1, Dmax + 1)
            fine = np.arange(1, min(Dmax, int(6 / mu)) + 1, max(1, int(0.1 / mu)))
            return np.unique(np.concatenate([fine, np.geomspace(min(Dmax, 6 / mu), Dmax, 24).astype(int), [Dmax]]))

        b = 3 if exhaustive else int(28 / mu)
        while eff_upper_best(b, all_ramps(b))[0] <= 0:
            b += 1 if exhaustive else max(1, int(0.1 / mu))
        thr.append({"mu": mu, "l_c": lc, "l_c*mu": lc * mu, "b_sufficient_trapezoid": b_suf,
                    "mu*b_sufficient": mu * b_suf, "b_necessary_any_ramp": b, "mu*b_necessary": mu * b,
                    "necessary_scan_exhaustive": exhaustive})
        print("   trapezoid threshold", thr[-1])
    OUT["tables"]["trapezoid_scaling"] = tab
    OUT["tables"]["trapezoid_threshold"] = thr
    small = [t for t in thr if t["mu"] <= 0.1]
    check("FWA-7e trapezoid at l_c passes rigorously from b = 40/mu on (mu <= 0.1); no ramp passes below 33/mu",
          all(t["mu*b_sufficient"] <= 40 and t["mu*b_necessary"] >= 33 for t in small)
          and all(t["mu*b_necessary"] >= 33 for t in thr),
          json.dumps([(t["mu"], t["l_c"], round(t["mu*b_sufficient"], 2), round(t["mu*b_necessary"], 2)) for t in thr]))
    big = [r for r in tab if r["mu"] <= 0.1 and r["s"] >= 64]
    check("FWA-7e certified fraction = 1 - c/s with 33 < c < 38 (s >= 64, mu <= 0.1); tent stays below 7.6%",
          all(r["s*(1-eff_rigorous)"] < 38 and r["s*(1-eff_upper_best)"] > 33 and r["eff_tent_lower"] < 0.076
              for r in big),
          json.dumps([(r["mu"], r["s"], round(r["eff_rigorous_at_l_c"], 4), round(r["eff_upper_best"], 4),
                       round(r["eff_tent_lower"], 4)) for r in big]))
    # (f) the gauge-direction obstruction of FWA-5 is not removed by the trapezoid: link control, same trial vector.
    #     Criterion  c_Sigma lambda > 10 d_1 + 2 d_2  <=>  l lambda > need(l) := sum_k (14 n_k^3 - 2 n_k^2) / sum_k n_k^4,
    #     and the trial gives  l lambda <= 12 (mu^2+tau')/(7 (6+mu^2))  for l >= 2  (five base points at depth 2, one
    #     at depth 1),  lambda <= (mu^2+tau')/(6+mu^2)  for l = 1.  The scan is exhaustive: every window 5 <= b < "first b"
    #     and every ramp 1 <= l <= (b+1)/2 fails.
    rows = []
    for mu in (0.25, 0.1) if QUICK else (0.25, 0.1, 0.05):
        mu2 = mu * mu
        b, found = 5, None
        while found is None:
            tau = 2 - 2 * math.cos(math.pi / (b - 1))
            n = b + 2 - 2 * np.arange(1, (b + 1) // 2 + 1, dtype=float)
            need = np.cumsum(14 * n ** 3 - 2 * n ** 2) / np.cumsum(n ** 4)
            have = np.full(n.shape, 12 * (mu2 + tau) / (7 * (6 + mu2)))
            have[0] = (mu2 + tau) / (6 + mu2)
            ok = np.nonzero(have > need)[0]
            if ok.size:
                found = (b, int(ok[0]) + 1)
            b += 1
        rows.append({"mu": mu, "first b": found[0], "l": found[1], "b*mu^2": found[0] * mu2})
    OUT["tables"]["link_control_trapezoid"] = rows
    check("FWA-7f link control with trapezoid weights still needs b >= 49/mu^2 (gauge directions; all b, all ramps)",
          all(r["b*mu^2"] >= 49 for r in rows), json.dumps(rows))
    # (g) what the Wilson raw graph (10 axial + 2 two-component neighbours) asks of a window:
    #     lambda_required = (10 d_1 + 2 d_2)/c_Sigma, against the a-priori cap lambda <= min w of FWA-6 (i)
    #     (1/l for the trapezoid, 2/(b+1) for the tent).  Exact rationals.
    rows = []
    for b in (16, 24, 34, 48, 64, 96, 128, 256):
        tS, t0, t1, t2 = tent_closed(b)
        req = (10 * t1 + 2 * t2) / tS
        rows.append({"b": b, "l": "tent", "lambda_required": float(req), "cap": 2 / (b + 1),
                     "required/cap": float(req * (b + 1) / 2), "required*(b+1)^2": float(req * (b + 1) ** 2)})
        for l in (1, 2, 3, 4, 6, 8, 12, 16):
            if l > (b + 1) // 2:
                continue
            cS, c0, d1, d2 = trap_closed(b, l)
            req = (10 * d1 + 2 * d2) / cS
            rows.append({"b": b, "l": l, "lambda_required": float(req), "cap": 1 / l, "required/cap": float(req * l),
                         "required*b*l": float(req * b * l)})
    OUT["tables"]["wilson_required_input"] = rows
    tS, t0, t1, t2 = tent_closed(34)
    req34 = (10 * t1 + 2 * t2) / tS
    big = [r for r in rows if r["b"] == 256]
    check("FWA-7g Wilson raw graph: required input -> 14/(b l) (trapezoid) and 35/(b+1)^2 (tent); 1/36 < req(34) < 1/35",
          Fr(1, 36) < req34 < Fr(1, 35)
          and all(13.9 < r["required*b*l"] < 14 * (1 + 2.5 * r["l"] / 256) for r in big if r["l"] != "tent")
          and all(abs(r["required*(b+1)^2"] / 35 - 1) < 0.03 for r in big if r["l"] == "tent"),
          json.dumps([(r["l"], round(r["lambda_required"], 6), round(r["required/cap"], 4)) for r in rows if r["b"] == 34]))


if __name__ == "__main__":
    t0 = time.time()
    sections = {"fwa1": fwa1, "fwa2": fwa2, "fwa3": fwa3, "fwa4": fwa4, "fwa4t": fwa4t, "fwa5": fwa5, "fwa6": fwa6,
                "fwa7": fwa7}
    only = [a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")]
    names = only[0] if only else list(sections)
    for nm in names:
        sections[nm]()
    OUT["summary"] = {"failed": NFAIL, "total": len(OUT["checks"]), "seconds": round(time.time() - t0, 1),
                      "quick": QUICK, "sections": names}
    target = "CHECKS-partial.json" if only else ("CHECKS-quick.json" if QUICK else "CHECKS.json")
    with open(__file__.replace("calibrate.py", target), "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(json.dumps(OUT["summary"]))
    sys.exit(1 if NFAIL else 0)
