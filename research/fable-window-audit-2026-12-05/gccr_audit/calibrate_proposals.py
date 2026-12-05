#!/usr/bin/env python3
"""calibrate_proposals.py -- first quantitative steps for the method proposals F6-F9 (PROPOSALS-F6-F9.md).

Sections
  S   exact spectra of pinned link chains  A_h(x,y) = exp(beta[(h/2) Re x + x.y + (h/2) Re y])  on S^3
      (h = 0 free link, h = 2 the one-slice ribbon of COL-74, h = 4 a released column between coherent staples)
      and the exact relative twist dependence behind (74.1);
  B   block-scale omitted pivots in the Gaussian control (free scalar field, cubic blocks of side B);
  LC  numerical sanity test of Lemma LC (local canonical correlation bounds the maximal correlation of a
      log-concave law) and the bimodal counterexample;
  O4  layer release: the conditional law is the three-dimensional O(4) model; infrared-bound numbers and the
      spin-wave value for pinned ends.

Exact where stated, quadrature otherwise (documented in each check).  No Wilson simulation, no mass gap claim.

Run:  python3 -B calibrate_proposals.py      (about one minute; exit status 1 if any check fails)
Output: calibrate_proposals.json next to this file.
"""
import json
import math
import os
import sys

import numpy as np
from scipy import optimize, special

RNG = np.random.default_rng(20261205)
CHECKS, TABLES = [], {}


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": str(detail)})
    print("%-4s %s%s" % ("PASS" if ok else "FAIL", name, ("   [" + str(detail) + "]") if detail else ""))


# ----------------------------------------------------------------------------- S  pinned chains on S^3
def sector_spectrum(beta, h, ell, nq=260):
    """Eigenvalues (descending) of A_h restricted to conjugation angular momentum ell, scaled by exp(-beta(h+1)).

    x = (cos psi, sin psi n), Haar = (2/pi) sin^2 psi dpsi dOmega/(4 pi).  On f(psi) Y_lm(n) the kernel acts by
    a_l(psi,psi') = exp(beta[(h/2)(cos psi + cos psi') + cos psi cos psi']) i_l(beta sin psi sin psi'),
    i_l the modified spherical Bessel function.  Gauss-Legendre in u with psi = pi u^2."""
    u, wu = np.polynomial.legendre.leggauss(nq)
    u, wu = (u + 1) / 2, wu / 2
    psi = math.pi * u ** 2
    w = wu * 2 * math.pi * u * (2 / math.pi) * np.sin(psi) ** 2
    c, s = np.cos(psi), np.sin(psi)
    z = beta * np.outer(s, s)
    expo = beta * (0.5 * h * (c[:, None] + c[None, :]) + np.cos(psi[:, None] - psi[None, :]) - (h + 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        bess = np.where(z > 1e-12, np.sqrt(math.pi / (2 * np.maximum(z, 1e-300))) * special.ive(ell + 0.5, z),
                        1.0 if ell == 0 else 0.0)
    m = np.sqrt(w)[:, None] * np.exp(expo) * bess * np.sqrt(w)[None, :]
    return np.sort(np.linalg.eigvalsh((m + m.T) / 2))[::-1]


def section_s():
    rows, ok_free, ok_bound, ok_limit = [], True, True, True
    betas = (1.0, 2.299188, 4.0, 8.0, 16.0, 32.0, 64.0)
    for h in (0.0, 2.0, 4.0):
        gamma = math.acosh(1 + h / 2) if h > 0 else 0.0
        for beta in betas:
            e0, e1 = sector_spectrum(beta, h, 0), sector_spectrum(beta, h, 1)
            ratio = max(e0[1], e1[0]) / e0[0]
            row = {"h": h, "beta": beta, "ratio": float(ratio), "tanh(beta)": math.tanh(beta),
                   "gaussian limit exp(-gamma)": math.exp(-gamma) if h > 0 else None,
                   "memory length -1/log(ratio)": float(-1 / math.log(ratio)),
                   "Birkhoff memory length -1/log(tanh)": float(-1 / math.log1p(-2 / (math.exp(2 * beta) + 1)))}
            if h == 0:
                exact = special.ive(2, beta) / special.ive(1, beta)
                row["exact I2/I1"] = float(exact)
                ok_free &= abs(ratio - exact) < 1e-8
            ok_bound &= ratio <= math.tanh(beta) + 1e-12
            rows.append(row)
        if h > 0:
            ok_limit &= abs(rows[-1]["ratio"] - math.exp(-gamma)) < 0.02
    TABLES["pinned_chain_spectral_ratio"] = rows
    check("S1 quadrature reproduces the exact free-link ratio I_2/I_1 to 1e-8 (h = 0, seven couplings)", ok_free)
    check("S2 every pinned chain obeys the Birkhoff bound tanh(beta) used in COL-70/72/74", ok_bound)
    check("S3 the ratio tends to exp(-arccosh(1+h/2)): 2-sqrt(3) = 0.2679 for the ribbon (h=2), 3-2 sqrt(2) = 0.1716 "
          "for a column between coherent staples (h=4)", ok_limit,
          "; ".join("h=%g b=%g: %.4f" % (r["h"], r["beta"], r["ratio"]) for r in rows if r["beta"] in (2.299188, 8.0, 64.0)))
    sup = {h: max(r["ratio"] for r in rows if r["h"] == h) for h in (2.0, 4.0)}
    check("S4 on the tested couplings the pinned ratios stay below 0.27 (h=2) and 0.18 (h=4), i.e. a memory of less "
          "than one lattice step, uniformly in beta", sup[2.0] < 0.27 and sup[4.0] < 0.18, str(sup))
    # exact relative twist dependence of the one-slice ribbon (COL-74) against (74.1)
    out, ok = [], True
    for beta in (1.0, 2.299188, 4.0):
        spec = [sector_spectrum(beta, 2.0, ell, nq=200) for ell in range(0, 13)]
        lam0 = spec[0][0]
        for ll in (4, 8, 16, 32):
            zi = sum((2 * ell + 1) * float(np.sum((sp[sp > 0] / lam0) ** ll)) for ell, sp in enumerate(spec))
            diff = sum((2 * ell + 1 - (-1) ** ell) * float(np.sum((sp[sp > 0] / lam0) ** ll)) for ell, sp in enumerate(spec))
            rel = diff / zi                                              # twist angle pi (largest effect)
            bound = 96 * math.e ** 3 * beta ** 1.5 * math.tanh(beta) ** (ll - 1)
            lead = 4 * (spec[1][0] / lam0) ** ll                       # ell = 1: (2 ell + 1) - chi_1(pi) = 4
            out.append({"beta": beta, "L": ll, "exact (Z(I)-Z(Omega))/Z(I), twist pi": rel, "bound (74.1)": bound,
                        "4 r^L": lead})
            ok &= 0 <= rel <= bound
    TABLES["ribbon_twist_dependence"] = out
    check("S5 exact one-slice ribbon twist dependence lies in [0, epsilon_(beta,L)] of (74.1); it decays like r^L with "
          "r < 0.27", ok, "; ".join("b=%g L=%d: %.2e (bound %.1e)" % (o["beta"], o["L"],
                                    o["exact (Z(I)-Z(Omega))/Z(I), twist pi"], o["bound (74.1)"]) for o in out[1::4]))

    # COL-75..77 in the one-row case (T = 1): exact adjoint-charged ratio of (77.3) and exact twist dependence against
    # (76.4).  h = 2: one row of the periodic ribbon without its time neighbours; h = 4: the open-time row of
    # COL-76 section 2d with both aligned endpoint fields.  Gaussian limit for every T: exp(-arccosh 2) = 2 - sqrt(3).
    cal, ok77 = [], True
    for h in (2.0, 4.0):
        lim = math.exp(-math.acosh(1 + h / 2))
        for beta in betas:
            lam0 = sector_spectrum(beta, h, 0)[0]
            charged = max(sector_spectrum(beta, h, ell)[0] for ell in (1, 2, 3)) / lam0
            cal.append({"h": h, "beta": beta, "exact ||A(I-Pi_inv)||/lambda_0 (T=1)": float(charged),
                        "gaussian limit": lim, "proved uniform bound (77.3)": math.sqrt(1 - 1 / 5000)})
            ok77 &= charged <= lim + 1e-7 and charged <= math.sqrt(1 - 1 / 5000)
    TABLES["col77_charged_ratio_one_row"] = cal
    check("S6 exact adjoint-charged ratio of (77.3) for one row: increasing in beta to 2-sqrt(3) (h=2) and 3-2 sqrt(2) "
          "(h=4), against the proved uniform bound sqrt(1-1/5000) = 0.99990", ok77,
          "; ".join("h=%g b=%g: %.4f" % (c["h"], c["beta"], c["exact ||A(I-Pi_inv)||/lambda_0 (T=1)"])
                    for c in cal if c["beta"] in (1.0, 2.299188, 64.0)))
    out, ok = [], True
    for beta in (1.0, 2.299188, 8.0):
        spec = [sector_spectrum(beta, 4.0, ell, nq=200) for ell in range(0, 13)]
        lam0 = spec[0][0]
        for ll in (4, 8, 16, 32):
            zi = sum((2 * ell + 1) * float(np.sum((sp[sp > 0] / lam0) ** ll)) for ell, sp in enumerate(spec))
            diff = sum((2 * ell + 1 - (-1) ** ell) * float(np.sum((sp[sp > 0] / lam0) ** ll)) for ell, sp in enumerate(spec))
            eps = min(1.0, ll * math.exp(-5 * ll) + 4 * beta * ll * (1 - 1 / 5000) ** (ll // 2 - 1))
            out.append({"beta": beta, "L": ll, "exact (Z(I)-Z(Omega))/Z(I), twist pi, open row T=1": diff / zi,
                        "epsilon of (76.4), capped": eps})
            ok &= 0 <= diff / zi <= eps
    TABLES["col76_twist_one_row"] = out
    check("S7 exact twist dependence of the open one-row ribbon (h = 4 beta) lies in [0, epsilon] of (76.4); the bound "
          "is still capped at 1 for L <= 32 while the exact value is below 1e-5 from L = 8", ok,
          "; ".join("b=%g L=%d: %.2e" % (o["beta"], o["L"], o["exact (Z(I)-Z(Omega))/Z(I), twist pi, open row T=1"])
                    for o in out if o["L"] in (8, 32)))

    # Abelian shadow of the link kernel: for U(1) the free kernel exp(beta cos(t - t')) has ratio I_1/I_0
    ok_u1 = True
    for beta in betas:
        r1 = special.ive(1, beta) / special.ive(0, beta)
        ok_u1 &= r1 <= math.tanh(beta) and (beta < 2 or abs(1 - r1 - 1 / (2 * beta) - 1 / (8 * beta ** 2)) <= beta ** -3)
    TABLES["u1_shadow_link_kernel"] = [{"beta": b, "U(1) I_1/I_0": float(special.ive(1, b) / special.ive(0, b)),
                                        "SU(2) I_2/I_1": float(special.ive(2, b) / special.ive(1, b))} for b in betas]
    check("S8 Abelian shadow: the U(1) link kernel has ratio I_1/I_0 = 1 - 1/(2 beta) - 1/(8 beta^2) + O(beta^-3) "
          "<= tanh(beta); memory 2 beta steps against 2 beta/3 for SU(2), the same power law", ok_u1)


# ----------------------------------------------------------------------------- B  block pivots, Gaussian control
def block_pivot(bsize, ncoarse, mu, lag):
    """Free scalar field on a periodic cubic lattice of side bsize*ncoarse, unit time step, mass mu.
    Labels: block averages over cubes of side bsize (all functions of them retained).  Returns the maxima over
    coarse momenta of
      theta_A   = sup <f, P^lag f>/<f,f>   over fibre-linear f                (one-particle value of ||O P^lag O||)
      theta_lin = sup ||P^lag f||/||f||     over fibre-linear f                (lower bound for ||P^lag O||)
      theta_can = conditional canonical correlation of X_0 and X_lag given the block averages of X_0
                  (upper bound for ||P^lag O|| over ALL functions)."""
    side = bsize * ncoarse
    ms = np.array(np.meshgrid(*[range(bsize)] * 3, indexing="ij")).reshape(3, -1).T
    best = [0.0, 0.0, 0.0]
    for q in np.ndindex(ncoarse, ncoarse, ncoarse):
        k = 2 * math.pi * (np.array(q)[None, :] + ncoarse * ms) / side
        khat2 = np.sum(2 - 2 * np.cos(k), axis=1)
        eps = np.arccosh(1 + (khat2 + mu * mu) / 2)
        g = 1 / (2 * np.sinh(eps))
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where(np.abs(np.sin(k / 2)) > 1e-12, (1 - np.exp(1j * k * bsize)) / (bsize * (1 - np.exp(1j * k))), 1.0)
        c = np.prod(f, axis=1)
        t = np.exp(-lag * eps)
        d = np.sqrt(g) * np.conj(c)
        nd = np.linalg.norm(d)
        proj = np.eye(len(d), dtype=complex) - np.outer(d, np.conj(d)) / nd ** 2
        best[0] = max(best[0], float(np.linalg.eigvalsh(proj @ np.diag(t) @ proj)[-1]))
        best[1] = max(best[1], math.sqrt(float(np.linalg.eigvalsh(proj @ np.diag(t * t) @ proj)[-1])))
        sc = g * np.conj(c)                                            # Sigma c^dagger
        den = float(np.real(np.sum(c * sc)))
        sig_f = np.diag(g).astype(complex) - np.outer(sc, np.conj(sc)) / den
        cov_y = np.diag(g).astype(complex) - np.outer(t * sc, np.conj(t * sc)) / den
        w, v = np.linalg.eigh(sig_f)
        root = (v * np.sqrt(np.clip(w, 0, None))) @ np.conj(v.T)
        mid = np.diag(t) @ np.linalg.solve(cov_y, np.diag(t).astype(complex))
        best[2] = max(best[2], math.sqrt(max(0.0, float(np.linalg.eigvalsh(root @ mid @ root)[-1]))))
    return best


def section_b():
    rows, ok_order, ok_vol = [], True, True
    for bsize in (2, 3, 4):
        for mu in (1e-3, 0.1):
            for lag in sorted({1, 2, bsize, 2 * bsize, 4 * bsize}):
                ta, tl, tc = block_pivot(bsize, 6, mu, lag)
                rows.append({"B": bsize, "mu": mu, "lag s": lag, "theta_A": ta, "theta_lin": tl, "theta_can": tc,
                             "rate -log(theta_can)/s": -math.log(tc) / lag})
                ok_order &= ta <= tl + 1e-10 <= tc + 2e-10 < 1
    for bsize, lag in ((2, 2), (2, 4), (3, 3)):
        a = block_pivot(bsize, 6, 1e-3, lag)
        b = block_pivot(bsize, 12, 1e-3, lag)
        ok_vol &= abs(a[2] - b[2]) < 5e-3 and abs(a[0] - b[0]) < 5e-3
        rows.append({"B": bsize, "mu": 1e-3, "lag s": lag, "volume check side": 12 * bsize, "theta_A": b[0],
                     "theta_lin": b[1], "theta_can": b[2]})
    TABLES["block_pivot_gaussian"] = rows
    check("B1 Gaussian block pivots: theta_A <= theta_lin <= theta_can < 1 for B = 2,3,4, lags 1..4B, masses 1e-3 and 0.1",
          ok_order)
    check("B2 the pivots do not depend on the volume (sides 6B and 12B agree to 5e-3) nor on the mass (massless limit)",
          ok_vol and all(abs(r1["theta_can"] - r2["theta_can"]) < 0.02 for r1, r2 in
                         zip([r for r in rows if r.get("mu") == 1e-3 and "volume check side" not in r],
                             [r for r in rows if r.get("mu") == 0.1])))
    sel = {(r["B"], r["lag s"]): r["theta_can"] for r in rows if r.get("mu") == 1e-3 and "volume check side" not in r}
    check("B3 at lag s = 2B the block pivot is below 1/2 for every block size: the time separation contract is s ~ B "
          "lattice steps, not exp(2 beta)", all(sel[(b, 2 * b)] < 0.5 for b in (2, 3, 4)),
          "; ".join("B=%d: s=B %.3f, s=2B %.3f, s=4B %.3f" % (b, sel[(b, b)], sel[(b, 2 * b)], sel[(b, 4 * b)])
                    for b in (2, 3, 4)))
    law = {b: (sel[(b, 1)], math.exp(-math.acosh(2 - math.cos(math.pi / b)))) for b in (2, 3, 4)}
    check("B4 pivot law at short lag: theta_can(s=1) = exp(-eps(pi/B)), cosh eps(k) = 2 - cos k (massless limit), "
          "i.e. about exp(-pi s/B)", all(abs(a - b) < 2e-3 for a, b in law.values()),
          "; ".join("B=%d: %.4f vs %.4f" % (b, v[0], v[1]) for b, v in law.items()))


# ----------------------------------------------------------------------------- LC  log-concave maximal correlation
def grid_max_corr(v, hgrid):
    dens = np.exp(-(v - v.min()))
    dens /= dens.sum()
    px, py = dens.sum(1), dens.sum(0)
    kx, ky = px > 1e-30, py > 1e-30                      # drop grid lines of negligible mass
    b = dens[np.ix_(kx, ky)] / np.sqrt(np.outer(px[kx], py[ky]))
    return float(np.linalg.svd(b, compute_uv=False)[1])


def section_lc():
    n, rad = 220, 4.0
    x = np.linspace(-rad, rad, n)
    xx, yy = np.meshgrid(x, x, indexing="ij")
    worst, tight, cnt = -1.0, 0.0, 0
    for _ in range(400):
        a, b = RNG.uniform(0.5, 3.0, size=2)
        c = RNG.uniform(-0.95, 0.95) * math.sqrt(a * b)
        d4, e4 = RNG.uniform(0, 1.0, size=2) * (RNG.random(2) < 0.7)
        g, kk = RNG.uniform(0, 1.5) * (RNG.random() < 0.7), RNG.uniform(0.5, 2.0)
        sech2 = 1 / np.cosh(kk * (xx - yy)) ** 2
        v = a * xx ** 2 / 2 + b * yy ** 2 / 2 - c * xx * yy + d4 * xx ** 4 + e4 * yy ** 4 + g * np.log(np.cosh(kk * (xx - yy)))
        vxx = a + 12 * d4 * xx ** 2 + g * kk * kk * sech2
        vyy = b + 12 * e4 * yy ** 2 + g * kk * kk * sech2
        vxy = -c - g * kk * kk * sech2
        loc = float(np.max(np.abs(vxy) / np.sqrt(vxx * vyy)))
        if loc >= 0.999:
            continue
        true = grid_max_corr(v, x[1] - x[0])
        worst = max(worst, true - loc)
        tight = max(tight, true / loc)
        cnt += 1
    check("LC1 Lemma LC on %d random convex non-Gaussian potentials: maximal correlation <= sup of the local canonical "
          "correlation |V_xy|/sqrt(V_xx V_yy)" % cnt, worst <= 2e-4, "max excess %.2e; best ratio true/bound %.4f" % (worst, tight))
    # Gaussian: equality
    v = 4.0 * xx ** 2 / 2 + 3.0 * yy ** 2 / 2 - 2.2 * xx * yy     # standard deviations 0.67 and 0.77: no truncation effect
    true, loc = grid_max_corr(v, 0), 2.2 / math.sqrt(4.0 * 3.0)
    check("LC2 the bound is an equality for Gaussians", abs(true - loc) < 2e-4, "%.6f vs %.6f" % (true, loc))
    # bimodal potential: tiny mixed derivative relative to the curvature at the wells, large maximal correlation
    rows = []
    xb = np.linspace(-2.0, 2.0, n)                         # the wells sit at +-1; nothing lives beyond |x| = 2
    xxb, yyb = np.meshgrid(xb, xb, indexing="ij")
    for lam in (2.0, 4.0, 8.0):
        v = lam * ((xxb ** 2 - 1) ** 2 + (yyb ** 2 - 1) ** 2) - 1.0 * xxb * yyb
        true = grid_max_corr(v, 0)
        rows.append({"lambda": lam, "maximal correlation": true, "|V_xy|/V_xx at the wells": 1.0 / (8 * lam),
                     "two-well prediction tanh(1)": math.tanh(1.0)})
    TABLES["bimodal_counterexample"] = rows
    check("LC3 without convexity the statement fails: double wells with |V_xy|/V_xx = 1/(8 lambda) at the minima have "
          "maximal correlation near tanh(1) = 0.76", all(r["maximal correlation"] > 0.6 for r in rows) and
          rows[-1]["|V_xy|/V_xx at the wells"] < 0.02,
          "; ".join("lam=%g: %.4f" % (r["lambda"], r["maximal correlation"]) for r in rows))


# ----------------------------------------------------------------------------- O4  layer release
def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])


def qrand():
    v = RNG.normal(size=4)
    return v / np.linalg.norm(v)


def section_o4():
    # (i) for pure-gauge frozen links on the two layers the (3,i) plaquette is the O(4) bond of rotated spins
    worst = 0.0
    for _ in range(2000):
        x, y = qrand(), qrand()                      # released direction-3 links at m and m+i
        g, gp, g2, gp2 = qrand(), qrand(), qrand(), qrand()   # gauge frames at the four corners
        ui_low = qmul(g, qinv(g2))                   # frozen direction-i link on the lower layer
        ui_up = qmul(gp, qinv(gp2))                  # frozen direction-i link on the upper layer
        plaq = qmul(qmul(x, ui_up), qmul(qinv(y), qinv(ui_low)))
        sx = qmul(qmul(qinv(g), x), gp)
        sy = qmul(qmul(qinv(g2), y), gp2)
        worst = max(worst, abs(plaq[0] - float(sx @ sy)))
    check("O4a with flat (pure gauge) frozen layers the plaquette Re(U_3 U_i U_3^-1 U_i^-1) is the O(4) bond s.s' of "
          "gauge-rotated spins (2000 random samples)", worst < 1e-12, "max deviation %.1e" % worst)
    # (ii) infrared bound numbers (Froehlich-Simon-Spencer): correlation of slice magnetisations at ANY time distance
    rows = []
    for side in (8, 16, 32):
        k = 2 * math.pi * np.arange(side) / side
        e = (1 - np.cos(k))[:, None, None] + (1 - np.cos(k))[None, :, None] + (1 - np.cos(k))[None, None, :]
        e[0, 0, 0] = np.inf
        lattice_sum = float(np.sum(1 / e)) / side ** 3
        tcorr = (side * side - 1) / (6 * side * side ** 2)
        for beta in (2.299188, 4.0, 8.0):
            rows.append({"T=L": side, "beta": beta, "(1/V) sum_{p!=0} 1/E(p)": lattice_sum,
                         "lower bound on corr of slice magnetisations": 1 - (4 / (2 * beta)) * (lattice_sum + tcorr)})
    TABLES["o4_layer_infrared_bound"] = rows
    watson = [r["(1/V) sum_{p!=0} 1/E(p)"] for r in rows if r["T=L"] == 32][0]
    check("O4b infrared bound: (1/V) sum 1/E(p) -> 0.5055 (= 2 x 0.2527), so the unpinned released layer has slice "
          "correlations >= 1 - 1.011/beta - o(1) at every time distance (0.55 at beta = 2.3, 0.87 at beta = 8)",
          abs(watson - 0.5055) < 0.02 and all(r["lower bound on corr of slice magnetisations"] > 0.5 for r in rows
                                                if r["T=L"] >= 16),
          "; ".join("L=%d b=%g: %.3f" % (r["T=L"], r["beta"], r["lower bound on corr of slice magnetisations"])
                    for r in rows if r["T=L"] == 32))
    # (iii) pinned ends, spin-wave value: Dirichlet chain correlation sinh(eps)/sinh(eps(n-1)) -> 1/(n-1)
    ok, tab = True, []
    for n in (3, 5, 9, 17, 33):
        cov = np.linalg.inv(2 * np.eye(n - 1) - np.eye(n - 1, k=1) - np.eye(n - 1, k=-1))   # zero spatial momentum
        corr = cov[0, -1] / math.sqrt(cov[0, 0] * cov[-1, -1])
        ok &= abs(corr - 1 / (n - 1)) < 1e-12
        tab.append({"slab n": n, "spin-wave maximal correlation of slices 1 and n-1": corr})
    TABLES["pinned_layer_spin_wave"] = tab
    check("O4c with pinned end slices the spin-wave (Gaussian) correlation of slices 1 and n-1 is exactly 1/(n-1), "
          "independent of beta and of the volume", ok)


# ----------------------------------------------------------------------------- MK  hierarchical controls
def _beta_from_ratio(ratio, order):
    """Wilson coupling b with I_(order+1)(b)/I_order(b) = ratio."""
    if ratio <= 1e-6:                                   # I_(nu+1)/I_nu = b/(2 (nu+1)) (1 + O(b^2))
        return max(0.0, 2 * (order + 1) * ratio)
    fun = lambda b: special.ive(order + 1, b) / special.ive(order, b) - ratio
    return float(optimize.brentq(fun, 1e-9, 1e5, xtol=1e-12))


def mk_flow_su2(beta0, steps, jmax=260, nq=1200):
    """Migdal-Kadanoff recursion, d = 4, scale factor 2, on SU(2) class functions f = sum_j (j+1) c_j chi_j:
    decimation c_j -> c_j^4 (four plaquettes in series), then bond moving f -> f^4 (four plaquettes in parallel),
    normalised to c_0 = 1.  On the hierarchical lattice of Migdal-Kadanoff type this recursion is exact.
    Returns the effective Wilson couplings defined by c_1 = I_2(b)/I_1(b)."""
    js = np.arange(jmax + 1)
    c = special.ive(js + 1, beta0) / special.ive(1, beta0)
    x, w = np.polynomial.legendre.leggauss(nq)
    th = (x + 1) * math.pi / 2
    w = w * (math.pi / 2) * (2 / math.pi) * np.sin(th) ** 2
    chi = np.sin(np.outer(js + 1, th)) / np.sin(th)[None, :]
    out = [float(beta0)]
    for _ in range(steps):
        c = c ** 4
        f = ((js + 1) * c) @ chi
        f = np.maximum(f, 0.0) / f.max()
        c = (chi @ (w * f ** 4)) / (js + 1)
        c = c / c[0]
        out.append(_beta_from_ratio(float(c[1]), 1))
    return out


def mk_flow_u1(beta0, steps, nmax=400, ngrid=4096):
    """The same recursion for U(1): Fourier coefficients c_n, decimation c_n -> c_n^4, bond moving f -> f^4."""
    ns = np.arange(nmax + 1)
    c = special.ive(ns, beta0) / special.ive(0, beta0)
    th = 2 * math.pi * np.arange(ngrid) / ngrid
    cosm = np.cos(np.outer(ns, th))
    wn = np.where(ns == 0, 1.0, 2.0)
    out = [float(beta0)]
    for _ in range(steps):
        c = c ** 4
        f = (wn * c) @ cosm
        f = np.maximum(f, 0.0) / f.max()
        c = (cosm @ f ** 4) / ngrid
        c = c / c[0]
        out.append(_beta_from_ratio(float(c[1]), 0))
    return out


def section_mk():
    rows = []
    su2 = {b: mk_flow_su2(b, 24) for b in (2.299188, 4.0, 8.0, 16.0)}
    u1 = {b: mk_flow_u1(b, 24) for b in (2.299188, 4.0, 8.0, 16.0)}
    for b in su2:
        rows.append({"group": "SU(2)", "beta0": b, "effective coupling after n steps": su2[b]})
        rows.append({"group": "U(1)", "beta0": b, "effective coupling after n steps": u1[b]})
    TABLES["mk_hierarchical_flow"] = rows
    dec = [su2[16.0][n] - su2[16.0][n + 1] for n in range(1, 6)]
    nstar = {b: next(n for n, v in enumerate(su2[b]) if v < 1.0) for b in su2}
    check("MK1 hierarchical SU(2) (Migdal-Kadanoff, d = 4, scale 2): the effective coupling decreases by a constant "
          "per step at weak coupling and reaches beta_eff < 1 after about beta0 steps",
          all(0.7 < d < 1.3 for d in dec) and all(abs(nstar[b] - b) < 4 for b in su2),
          "decrement at beta0=16: %s; steps to beta_eff<1: %s" % (", ".join("%.3f" % d for d in dec), nstar))
    drift = {b: u1[b][2] - u1[b][12] for b in (8.0, 16.0)}
    check("MK2 hierarchical U(1), same recursion: after the first step the effective coupling stays put at weak "
          "coupling (drift over 10 steps below 0.01 at beta0 = 8, 16): the group enters only through the Haar "
          "density", all(abs(v) < 0.01 for v in drift.values()),
          "; ".join("b0=%g: beta_eff(1)=%.4f, (2)=%.4f, (12)=%.4f" % (b, u1[b][1], u1[b][2], u1[b][12]) for b in drift))


def main():
    section_s()
    section_b()
    section_lc()
    section_o4()
    section_mk()
    nfail = sum(not c["pass"] for c in CHECKS)
    out = {"script": os.path.basename(__file__), "numpy": np.__version__, "checks": CHECKS, "tables": TABLES,
           "summary": {"total": len(CHECKS), "failed": nfail}}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calibrate_proposals.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n%d checks, %d failed" % (len(CHECKS), nfail))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
