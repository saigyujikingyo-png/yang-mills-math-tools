#!/usr/bin/env python3
"""Independent falsification harness for COL-90-92 (source-weighted action density, transported strip anchors,
pruned finite observation, relative Schur price).

No code is shared with the audited packet.  Continuous statements are checked by quadrature, exact finite
reversible chains, unit-quaternion lattice geometry (random and adversarial configurations), numerical Hessians,
exhaustive enumeration of a small discrete model and a short heat-bath run, as labelled in AUDIT-COL87-98.md.

    python -B check_col90_92.py        (under one minute; writes check_col90_92.json)

A list of section letters (A B C D E F) restricts the run; every section has its own fixed random stream, so a
partial run reproduces the corresponding part of the full run.  The stored output is from the full run.
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sla
from scipy import integrate
from scipy.special import ive

from qlib import INFO, check

rng = np.random.default_rng(909192)
SQ2PI = math.sqrt(2 / math.pi)
A0_PACKET = 10 + math.log(48)
C0 = 2 ** 21


def qm(a, b):
    return q.qmul(a, b)


def qc(a):
    return q.qconj(a)


def min_eig(a):
    return float(np.linalg.eigvalsh((a + a.T) / 2)[0])


def max_eig(a):
    return float(np.linalg.eigvalsh((a + a.T) / 2)[-1])


# ================================================================ A. COL-90: normalisation, bad events, densities

def a_beta(b):
    """a_beta = int exp(beta (q0 - 1)) dq for probability Haar on SU(2); equals 2 I_1(beta) e^-beta / beta."""
    return 2 * ive(1, b) / b


def a_quad(b):
    f = lambda th: math.exp(-b * (1 - math.cos(th))) * math.sin(th) ** 2
    cut = min(math.pi, 12 / math.sqrt(b))
    val = integrate.quad(f, 0, cut, epsabs=0, epsrel=1e-12, limit=400)[0]
    if cut < math.pi:
        val += integrate.quad(f, cut, math.pi, epsabs=1e-300, epsrel=1e-10, limit=400)[0]
    return 2 / math.pi * val


def chord_cap_vol(rho):
    """Haar mass of the chord cap {|q - 1| <= rho}."""
    th = 2 * np.arcsin(np.minimum(1.0, np.asarray(rho, float) / 2))
    series = 2 * th ** 3 / 3 - 2 * th ** 5 / 15 + 4 * th ** 7 / 315      # theta - sin(2 theta)/2 without cancellation
    return np.where(th < 0.02, series, th - np.sin(th) * np.cos(th)) / math.pi


def slow_chain(n, rg, eps):
    """Reversible chain with P >= 0 in the symmetric picture: S = T/lambda with T = G G^T entrywise positive.

    v = psi w maps L^2(pi), pi = psi^2, unitarily onto R^n; P becomes S and multiplication operators stay diagonal.
    Small eps gives slow chains (spectrum of S near 1)."""
    g = np.eye(n) + eps * rg.uniform(0.05, 1.0, size=(n, n))
    t = g @ g.T
    lam, vec = np.linalg.eigh(t)
    return t / lam[-1], np.abs(vec[:, -1])


def link_chain(n, beta, rg):
    """One-link model on n random points z_x of S^3: T = M K M, K = exp(beta z_x.z_y) (positive definite),
    M = exp(-beta V/2) with V in [0, 2].  Returns S, psi, V and D(x, y) = 1 - z_x.z_y."""
    z = q.qunit(rg, n)
    d = 1 - z @ z.T
    v = rg.uniform(0, 2, size=n)
    mm = np.exp(-beta * v / 2)
    t = mm[:, None] * np.exp(-beta * d) * mm[None, :]
    lam, vec = np.linalg.eigh(t)
    return t / lam[-1], np.abs(vec[:, -1]), v, d, lam[-1]


def sec_a():
    # ---- K1
    errs = [abs(a_quad(b) / a_beta(b) - 1) for b in (2.0, 7.5, 40.0, 300.0, 5000.0, 2e5)]
    bs = np.geomspace(2, 1e8, 4000)
    ab, ah = a_beta(bs), a_beta(bs / 2)
    low_p = ab / (math.exp(-0.5) * bs ** -1.5 / 48)
    up_p = ah / (bs / 2) ** -1.5
    sharp_lo = ab / (SQ2PI * bs ** -1.5 * (1 - 3 / (4 * bs)))
    sharp_up = ab / (SQ2PI * bs ** -1.5)
    check("K1 a_beta = 2 I_1(beta) e^-beta/beta (quadrature); packet bounds a_beta >= e^-1/2 beta^-3/2/48 and "
          "a_(beta/2) <= (beta/2)^-3/2 for beta >= 2; sharp two-sided bound "
          "sqrt(2/pi) beta^-3/2 (1 - 3/(4 beta)) <= a_beta <= sqrt(2/pi) beta^-3/2",
          max(errs) < 1e-9 and low_p.min() >= 1 and up_p.max() <= 1 and sharp_lo.min() >= 1 - 1e-12
          and sharp_up.max() <= 1 + 1e-12,
          "quadrature rel. err %.1e; packet lower bound loose by %.1f to %.1f, upper by %.2f to %.2f"
          % (max(errs), low_p.min(), low_p.max(), 1 / up_p.max(), 1 / up_p.min()))
    # ---- K2
    rat = ah / ab
    rig = 2 ** 1.5 / (1 - 3 / (4 * bs))
    check("K2 a_(beta/2)/a_beta < 256 for beta >= 2; the ratio increases to its supremum 2^(3/2) and is below the "
          "elementary bound 2^(3/2)/(1 - 3/(4 beta)) <= 4.53",
          rat.max() < 256 and rat.max() <= 2 ** 1.5 and np.all(np.diff(rat) > -1e-13) and np.all(rat <= rig)
          and rig.max() <= 4.5255,
          "max ratio %.6f (2^1.5 = %.6f), at beta = 2: %.4f" % (rat.max(), 2 ** 1.5, rat[0]))
    # ---- K3
    b1 = np.geomspace(1, 1e8, 3000)
    f1 = 10 + np.log(a_beta(b1) / chord_cap_vol(b1 ** -0.5))
    cs = np.linspace(0.05, 1.3, 600)
    fopt = np.array([(10 * cs ** 2 + np.log(a_beta(b) / chord_cap_vol(cs / math.sqrt(b)))).min() for b in b1])
    c2 = 3 / 20
    closed = np.array([10 * c2 + math.log(1.5 * math.sqrt(2 * math.pi)) - 1.5 * math.log(c2)
                       - math.log(1 - 3 * c2 / (20 * b)) for b in b1])
    actual_c2 = 10 * c2 + np.log(a_beta(b1) / chord_cap_vol(math.sqrt(c2) / np.sqrt(b1)))
    rho = rng.uniform(0.01, 1.0, size=200000)
    th = 2 * np.arcsin(rho / 2)
    caps = [q.qexp(th[:, None] * unit_ball(rng, (rho.size,))) for _ in range(6)]
    for c in caps:
        assert np.all(np.linalg.norm(c - np.array([1.0, 0, 0, 0]), axis=1) <= rho + 1e-12)
    plq = 1 - qm(qm(caps[0], caps[1]), qm(qc(caps[2]), qc(caps[3])))[:, 0]
    seam = 1 - np.sum(caps[4] * caps[5], axis=1)
    u = q.qexp(np.column_stack([th, 0 * th, 0 * th]))
    worst = 1 - qm(qm(u, u), qm(u, u))[:, 0]                      # U U (U^-1)^-1 (U^-1)^-1 = U^4
    INFO["K3_perron"] = {"A0_packet": A0_PACKET, "F_at_c=1_max_over_beta>=1": float(f1.max()),
                         "optimised_radius_max_over_beta>=1": float(fopt.max()),
                         "closed_form_bound_c^2=3/20_at_beta=1": float(closed.max())}
    check("K3 Perron lower bound re-derived: the indicator of the product of chord caps of radius c beta^-1/2 gives "
          "-log(lambda_beta)/N <= 10 c^2 + log(a_beta/vol); at c = 1 this is below A0 = 10 + log 48 for beta >= 1, "
          "and c^2 = 3/20 gives the sharper A0* = 5.70; in a cap 1 - Re U_p <= 8 rho^2 and 1 - x.y <= 2 rho^2",
          f1.max() <= A0_PACKET and fopt.max() <= 5.70 and closed.max() <= 5.70 and np.all(actual_c2 <= closed + 1e-12)
          and np.all(plq <= 8 * rho ** 2 + 1e-12) and np.all(seam <= 2 * rho ** 2 + 1e-12)
          and np.all(worst <= 8 * rho ** 2 + 1e-12),
          "c = 1: at most %.3f (A0 = %.3f); optimised radius: at most %.3f; plaquette bound attained to %.4f"
          % (f1.max(), A0_PACKET, fopt.max(), (worst / (8 * rho ** 2)).max()))
    # ---- K4: one link, exact zonal spectrum of the electric bad-event kernel
    ok, neg, rows = True, 0, []
    for beta, u in ((4.0, 0.5), (4.0, 1.2), (16.0, 0.3), (16.0, 1.0), (64.0, 0.1), (64.0, 0.5)):
        thu = math.acos(1 - u)
        ev = []
        for d in range(1, 17):
            f = lambda th, d=d: math.exp(-beta * (1 - math.cos(th))) * math.sin(d * th) * math.sin(th)
            g = lambda th, d=d: math.exp(-beta * (1 - math.cos(th) - u)) * math.sin(d * th) * math.sin(th)
            full = integrate.quad(f, 0, math.pi, epsabs=1e-13, epsrel=1e-10, limit=400)[0]
            tail = math.exp(-beta * u) * integrate.quad(g, thu, math.pi, epsabs=1e-14, epsrel=1e-11, limit=400)[0]
            lam_full = 2 / (math.pi * d * a_beta(beta)) * full
            ok &= abs(lam_full - ive(d, beta) / ive(1, beta)) < 1e-9          # unrestricted: I_d/I_1 > 0
            ev.append(2 / (math.pi * d * a_beta(beta)) * tail)
        ev = np.array(ev)
        bound = math.exp(-beta * u / 2) * a_beta(beta / 2) / a_beta(beta)
        ok &= np.all(np.abs(ev) <= ev[0] * (1 + 1e-9)) and ev[0] <= bound
        neg += int(ev.min() < -1e-3 * ev[0])
        rows.append({"beta": beta, "u": u, "norm": float(ev[0]), "bound": bound,
                     "most_negative/norm": float(ev.min() / ev[0])})
    INFO["K4_one_link_electric_kernel"] = rows
    check("K4 one link, exact zonal spectrum: the unrestricted kernel has eigenvalues I_d/I_1 > 0; the kernel "
          "restricted to {1 - x.y >= u} has negative eigenvalues (not positive semidefinite, as the packet says) and "
          "norm = its eigenvalue on constants <= e^(-beta u/2) a_(beta/2)/a_beta",
          ok and neg == len(rows), "negative eigenvalue in %d of %d cases; norm/bound between %.2e and %.2f"
          % (neg, len(rows), min(r["norm"] / r["bound"] for r in rows), max(r["norm"] / r["bound"] for r in rows)))
    # ---- K5, K6: finite reversible chains
    worst_id, slack_m, slack_e, n_notpsd, dom = 0.0, [], [], 0, True
    slack_901, slack_902 = [], []
    n_inst = 0
    for trial in range(60):
        n = int(rng.integers(8, 40))
        if trial % 2:
            beta = float(rng.uniform(1, 12))
            s, psi, v, d, lam = link_chain(n, beta, rng)
            f, g = v, d                                             # densities in [0, 2]
        else:
            s, psi = slow_chain(n, rng, float(10 ** rng.uniform(-2.5, 0)))
            f = rng.uniform(0, 2, size=n)
            g = rng.uniform(0, 2, size=(n, n))
            g = (g + g.T) / 2
        eye = np.eye(n)
        for u in (0.4, 1.0, 1.6):
            bset = f >= u
            eset = g >= u
            kb = np.linalg.norm(s[bset], 2) if bset.any() else 0.0
            se = s * eset
            ke = np.abs(np.linalg.eigvalsh(se)).max()
            n_notpsd += int(np.linalg.eigvalsh(se)[0] < -1e-10)
            e_x = (se @ psi) / psi                                  # P(x, E_x)
            # exact pair-reversal identity for a complex source
            w = rng.standard_normal(n) + 1j * rng.standard_normal(n)
            mxy = psi[:, None] * se * psi[None, :]                  # pi(x) P(x, y) 1_E
            lhs = np.sum(mxy * np.abs(w[:, None]) ** 2)
            rhs = np.real(np.sum(mxy * np.conj(w)[:, None] * w[None, :])) \
                + 0.5 * np.sum(mxy * np.abs(w[:, None] - w[None, :]) ** 2)
            worst_id = max(worst_id, abs(lhs - rhs) / max(1.0, abs(lhs)))
            slack_m.append(min_eig(2 * kb ** 2 * eye + 2 * (eye - s) - np.diag(bset.astype(float))))
            slack_e.append(min_eig(ke * eye + (eye - s) - np.diag(e_x)))
            if trial % 2:                                          # kernel domination of the packet, one link
                dom &= ke <= math.exp(-beta * u / 2) * np.linalg.norm(np.exp(-beta * d / 2), 2) / lam + 1e-12
            ghat = ((s * g) @ psi) / psi                            # E[g(X, Y) | X = x]
            slack_901.append(min_eig((u + 4 * kb ** 2) * eye + 4 * (eye - s) - np.diag(f)))
            slack_901.append(min_eig((u + 2 * ke) * eye + 2 * (eye - s) - np.diag(ghat)))
            sp = eye.copy()
            for lag in range(0, 7):
                pf = (sp @ (psi * f)) / psi                         # (P^lag f)(x)
                pg = (sp @ (psi * ghat)) / psi
                slack_902.append(min_eig(2 * (u + 4 * kb ** 2) * eye + 8 * (1 + lag) * (eye - s) - np.diag(pf)))
                slack_902.append(min_eig(2 * (u + 2 * ke) * eye + 8 * (1 + lag) * (eye - s) - np.diag(pg)))
                sp = sp @ s
            n_inst += 1
    check("K5 finite reversible chains (P >= 0): exact pair-reversal identity for complex sources and a symmetric pair "
          "event; magnetic mass 1_B <= 2 ||1_B P||^2 + 2(I - P); electric mass diag P(x, E_x) <= ||P_E|| + (I - P) "
          "as operator inequalities; the restricted kernel is not positive semidefinite; kernel domination",
          worst_id < 1e-12 and min(slack_m) > -1e-10 and min(slack_e) > -1e-10 and n_notpsd > 0 and dom,
          "%d instances; identity error %.1e; least slack %.2e (magnetic), %.2e (electric); restricted kernel "
          "indefinite in %d" % (n_inst, worst_id, min(slack_m), min(slack_e), n_notpsd))
    check("K6 (90.1) and (90.2) as operator inequalities on the same chains: density f in [0, 2] with bad set "
          "{f >= u}, pair density g in [0, 2] with bad event {g >= u}, time shifts |t - 1| = 0..6, with the exact "
          "norms in place of e^-N", min(slack_901) > -1e-10 and min(slack_902) > -1e-10,
          "least slack %.2e in (90.1), %.2e in (90.2), %d and %d inequalities"
          % (min(slack_901), min(slack_902), len(slack_901), len(slack_902)))
    # ---- K7: constants of 90a
    need_packet = 2 * (1 + A0_PACKET + math.log(256))
    need_sharp = 2 * (1 + 5.70 + math.log(2 ** 1.5 * 8 / 5))
    INFO["K7_u_constants"] = {"beta*u needed with packet constants": need_packet,
                              "beta*u needed with A0* = 5.70 and ratio <= 4.53": need_sharp,
                              "weak-coupling mean of V_sp/N is about 0.75/beta": 0.75}
    check("K7 with u = 64/beta both bad-event norms are <= e^-N (A0 + log 256 < 20 < 31); the same holds with "
          "u = 17/beta for beta >= 2 (A0* = 5.70, ratio <= 4.53), so u_beta = 17/beta + 4 e^-N is admissible",
          A0_PACKET + math.log(256) < 20 and 32 - A0_PACKET - math.log(256) >= 1 and 32 - A0_PACKET >= 1
          and need_packet <= 64 and need_sharp <= 17 and 17 / 2 - 5.70 >= 1,
          "beta u needed: %.2f (packet constants), %.2f (sharpened)" % (need_packet, need_sharp))


# ================================================================ B. COL-91: geometry of the observation

def cell_rep(x, m):
    """Representative of the cell of x: partition of S^3 by the radial projection of the grid with m cells per
    axis on the faces of the cube [-1, 1]^4.  Cells have chord diameter <= 2 sqrt(3)/m."""
    lead = np.abs(x).argmax(-1)[..., None]
    piv = np.take_along_axis(x, lead, -1)
    p = x / np.abs(piv)
    idx = np.clip(np.floor((p + 1) * (m / 2)), 0, m - 1)
    pc = -1 + (idx + 0.5) * (2.0 / m)
    np.put_along_axis(pc, lead, np.sign(piv), -1)
    return pc / np.linalg.norm(pc, axis=-1, keepdims=True)


def mesh_cells(eta):
    return int(math.ceil(2 * math.sqrt(3) / eta))


def transport(uh, qv, ax):
    """R_(s, s+e) q_(s+e) = U^-(s) q(s+e) U^+(s)^-1 with U^+ the same horizontal link one layer up (n3 + 1).
    Arrays have shape (..., L1, L2, L3, 4); ax is the (negative) lattice axis of the bond direction."""
    return qm(qm(uh, np.roll(qv, -1, axis=ax)), qc(np.roll(uh, -1, axis=-2)))


def plaq_defect(a, b, ax_a, ax_b):
    """1 - Re U_A(s) U_B(s+A) U_A(s+B)^-1 U_B(s)^-1."""
    p = qm(qm(a, np.roll(b, -1, axis=ax_a)), qm(qc(np.roll(a, -1, axis=ax_b)), qc(b)))
    return 1 - p[..., 0]


AX = {0: -4, 1: -3, 2: -2}          # lattice axes of the three spatial directions in (..., L1, L2, L3, 4)


def slab_action(x):
    """V_sp of every slice and D of every seam for a slab x[t, d, n1, n2, n3, :]."""
    vsp = np.zeros(x.shape[0])
    for a, b in ((0, 1), (0, 2), (1, 2)):
        vsp += plaq_defect(x[:, a], x[:, b], AX[a], AX[b]).sum(axis=(1, 2, 3))
    seam = (1 - np.sum(x[:-1] * x[1:], axis=-1)).sum(axis=(1, 2, 3, 4))
    return vsp, seam


def scheme(x, bb, eta, alt_mask=False):
    """The observation of 91a on a slab x[t, d, n1, n2, n3, :], t = 0..T+1, d = 0, 1 horizontal, d = 2 released."""
    t2, _, l1, l2, l3, _ = x.shape
    tt = t2 - 2
    r = 1.0 / (32 * bb)
    m = mesh_cells(eta)
    u1, u2, q3 = x[:, 0], x[:, 1], x[:, 2]
    u1b, u2b, q3b = cell_rep(u1, m), cell_rep(u2, m), cell_rep(q3, m)
    anchor = np.arange(l1) % bb == 0
    n = np.empty_like(q3)
    n[0], n[-1] = q3b[0], q3b[-1]
    for i in range(l1):
        if anchor[i]:
            n[1:-1, i] = q3b[1:-1, i]
        else:
            lo = u1b[1:-1, i - 1]
            n[1:-1, i] = qm(qm(qc(lo), n[1:-1, i - 1]), np.roll(lo, -1, axis=-2))
    b1 = np.linalg.norm(q3 - transport(u1, q3, -4), axis=-1)
    b2 = np.linalg.norm(q3 - transport(u2, q3, -3), axis=-1)
    bt = np.linalg.norm(q3[:-1] - q3[1:], axis=-1)
    d1 = np.linalg.norm(n - transport(u1b, n, -4), axis=-1)
    d2 = np.linalg.norm(n - transport(u2b, n, -3), axis=-1)
    dt = np.linalg.norm(n[:-1] - n[1:], axis=-1)
    bit = np.sum(q3 * n, axis=-1) >= math.cos(r)
    bit[0] = bit[-1] = True
    fail = ~bit
    bad = fail.copy()
    for ax in (1, 2):
        bad |= np.roll(fail, 1, axis=ax) | np.roll(fail, -1, axis=ax)
    bad[1:-1] |= fail[:-2] | fail[2:]
    if alt_mask:        # control: a rule that reads the actual defects, hence within-cap coordinates
        e1, e2, et = b1 > r / 2, b2 > r / 2, bt > r / 2
    else:
        e1, e2, et = d1 > r, d2 > r, dt > r
    e1, e2 = e1.copy(), e2.copy()
    e1[0] = e1[-1] = e2[0] = e2[-1] = False
    inc = e1 | np.roll(e1, 1, axis=1) | e2 | np.roll(e2, 1, axis=2)
    inc[1:] |= et
    inc[:-1] |= et
    keep = (bad | inc | anchor[None, :, None, None])[1:-1]
    vsp, seam = slab_action(x)
    vv = l1 * l2 * l3
    e2sum = np.sum((q3 - n) ** 2, axis=-1)
    out = {"T": tt, "V": vv, "r": r, "m": m, "eta": eta, "B": bb, "u1b": u1b, "u2b": u2b, "q3b": q3b, "n": n,
           "bit": bit, "keep": keep, "anchor": anchor, "b1": b1, "b2": b2, "bt": bt, "d1": d1, "d2": d2, "dt": dt,
           "K_keep": int(keep.sum()), "f_keep": float(keep.mean()), "n_fail": int(fail.sum()),
           "E0": float(e2sum.sum()), "E0_int": float(e2sum[1:-1].sum()),
           "D_slab": float(vsp[1:-1].sum() + seam.sum()),
           "D13": float(plaq_defect(u1[1:-1], q3[1:-1], -4, -2).sum()),
           "sum_delta2": float((d1[1:-1] ** 2).sum() + (d2[1:-1] ** 2).sum() + (dt ** 2).sum()),
           "n_bad_edges": int(e1.sum() + e2.sum() + et.sum()),
           "anchor_frac": float(anchor.mean())}
    return out


def gauge(x, g):
    out = np.empty_like(x)
    for d in range(3):
        out[:, d] = qm(qm(g, x[:, d]), qc(np.roll(g, -1, axis=AX[d])))
    return out


def unit_ball(rg, shape):
    v = rg.standard_normal(shape + (3,))
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    return v * rg.uniform(size=shape + (1,)) ** (1 / 3)


def make_cfg(kind, dims, rg, sigma=0.0, phi=0.0, bb=2):
    t2, l1, l2, l3 = dims
    shp = (t2, 3, l1, l2, l3)
    x = np.zeros(shp + (4,))
    x[..., 0] = 1.0
    if kind == "haar":
        x = q.qunit(rg, int(np.prod(shp))).reshape(shp + (4,))
    elif kind == "noise":
        x = q.qexp(sigma * rg.standard_normal(shp + (3,)))
    elif kind == "static":
        x = np.repeat(q.qexp(sigma * rg.standard_normal((1,) + shp[1:] + (3,))), t2, axis=0)
    elif kind == "patchy":
        amp = sigma * (10.0 ** rg.uniform(-2, 0.5, size=(t2, 1, l1, l2, 1, 1)))
        x = q.qexp(amp * rg.standard_normal(shp + (3,)))
    elif kind == "twist":       # uniform (1,3) plaquette defect: U_1(s) = exp(phi n3 i)
        ang = np.zeros(shp[:1] + (l1, l2, l3, 3))
        ang[..., 0] = phi * np.arange(l3)[None, None, None, :]
        x[:, 0] = q.qexp(ang)
    elif kind == "saw":         # drift of the released link along each interval
        ang = np.zeros(shp[:1] + (l1, l2, l3, 3))
        ang[..., 0] = phi * (np.arange(l1) % bb)[None, :, None, None]
        x[:, 2] = q.qexp(ang)
    elif kind == "kink":        # all non-anchor released links rotated by the same angle
        ang = np.zeros(shp[:1] + (l1, l2, l3, 3))
        ang[..., 1] = phi * (np.arange(l1) % bb != 0)[None, :, None, None]
        x[:, 2] = q.qexp(ang)
    else:
        raise ValueError(kind)
    return x


def ineq_ratios(o):
    """Left side / right side of the displayed inequalities of 91b for one scheme output."""
    bb, tt, vv, eta, r = o["B"], o["T"], o["V"], o["eta"], o["r"]
    vt = vv * tt
    cb = 1 / (4 * math.sin(math.pi / (4 * bb - 2)) ** 2)
    res = {"91.1": o["E0"] / (4 * bb ** 2 * o["D_slab"] + 8 * bb ** 2 * vv * (tt + 2) * eta ** 2),
           "91.2": o["sum_delta2"] / (24 * o["E0"] + 8 * o["D_slab"] + 32 * vt * eta ** 2),
           "count": o["K_keep"] / (2 * vt / bb + (76 * o["E0"] + 16 * o["D_slab"] + 64 * vt * eta ** 2) / r ** 2),
           "fail": o["n_fail"] / max(1e-300, 4 * o["E0"] / r ** 2),
           "91.1_sharp": o["E0"] / (4 * cb * o["D13"] + ((8 * bb ** 2 - 2) / 3 * tt + 2) * vv * eta ** 2),
           "count_sharp": o["K_keep"] / (o["anchor_frac"] * vt + 7 * o["E0_int"] / (4 * math.sin(r / 2) ** 2)
                                         + 2 * o["sum_delta2"] / r ** 2)}
    if tt >= 9:
        res["91.3"] = o["f_keep"] / (2 / bb + C0 * bb ** 4 * (o["D_slab"] / vt + eta ** 2))
        res["91.3_C0=2^18"] = o["f_keep"] / (2 / bb + 2 ** 18 * bb ** 4 * (o["D_slab"] / vt + eta ** 2))
    return res


def family(dims, bb, rg):
    """(name, configuration, eta) for a range of deterministic and random configurations."""
    r = 1 / (32 * bb)
    out = []
    for sig in (3e-5, 1e-4, 3e-4, 1e-3, 2e-3, 4e-3, 8e-3, 2e-2, 0.1, 0.5):
        out.append(("noise", make_cfg("noise", dims, rg, sigma=sig), r / 16))
        out.append(("static", make_cfg("static", dims, rg, sigma=sig), r / 4))
        out.append(("patchy", make_cfg("patchy", dims, rg, sigma=sig), r / 8))
    out.append(("haar", make_cfg("haar", dims, rg), r / 2))
    g = q.qunit(rg, int(np.prod(dims[1:]))).reshape((1,) + dims[1:] + (4,))
    one = make_cfg("noise", dims, rg, sigma=0.0)
    for eta in (r / 2, r / 4, r / 8, r / 32, r / 256):
        out.append(("flat", gauge(one, g), eta))                 # pure gauge, D_slab = 0: only rounding acts
    gt = q.qunit(rg, int(np.prod(dims))).reshape(dims + (4,))
    out.append(("gauge(t)", gauge(one, gt), r / 4))
    for sig in (1e-4, 1e-3, 5e-3):
        out.append(("flat+noise", gauge(make_cfg("noise", dims, rg, sigma=sig), g), r / 16))
    for f in (0.2, 0.5, 0.9, 1.01, 1.5, 3.0, 10.0):
        phi = f * r / max(1, bb - 1)
        out.append(("twist", make_cfg("twist", dims, rg, phi=phi), r / 64))
        out.append(("saw", make_cfg("saw", dims, rg, phi=phi, bb=bb), r / 64))
        out.append(("kink", make_cfg("kink", dims, rg, phi=f * r, bb=bb), r / 64))
        out.append(("twist+gauge", gauge(make_cfg("twist", dims, rg, phi=phi), g), r / 64))
    return out


def resample_in_fibre(x, o, rg):
    """Move every variable inside the product set that 91c claims to be the fibre of the observation."""
    eta, r, m = o["eta"], o["r"], o["m"]
    y = x.copy()

    def jitter(arr, extra=None):
        step = qexp_ball(rg, arr.shape[:-1], 0.7 * eta)
        prop = qm(arr, step)
        acc = np.all(cell_rep(prop, m) == cell_rep(arr, m), axis=-1)
        if extra is not None:
            acc &= extra(prop)
        return np.where(acc[..., None], prop, arr)

    y[:, 0], y[:, 1] = jitter(x[:, 0]), jitter(x[:, 1])
    y[0, 2], y[-1, 2] = jitter(x[0, 2]), jitter(x[-1, 2])
    n_int, bit_int = o["n"][1:-1], o["bit"][1:-1]
    cosr = math.cos(r)
    ret = jitter(x[1:-1, 2], extra=lambda p: (np.sum(p * n_int, axis=-1) >= cosr) == bit_int)
    free = qm(n_int, qexp_ball(rg, n_int.shape[:-1], 0.999 * r))
    y[1:-1, 2] = np.where(o["keep"][..., None], ret, free)
    return y


def qexp_ball(rg, shape, rad):
    return q.qexp(rad * unit_ball(rg, shape))


def same_label(o1, o2):
    k = o1["keep"]
    return (np.array_equal(o1["u1b"], o2["u1b"]) and np.array_equal(o1["u2b"], o2["u2b"])
            and np.array_equal(o1["q3b"][0], o2["q3b"][0]) and np.array_equal(o1["q3b"][-1], o2["q3b"][-1])
            and np.array_equal(o1["bit"], o2["bit"]) and np.array_equal(k, o2["keep"])
            and np.array_equal(o1["q3b"][1:-1][k], o2["q3b"][1:-1][k]))


def zn_toy(n, rho, beta, pb, pt, alt):
    """Exhaustive discrete analogue of 91a/91c: one open row of three released links q0 (anchor), q1, q2 in Z_n,
    lower/upper horizontal links a_j, c_j, one interior time between fixed endpoint slices with representatives
    pb, pt.  Cells are pairs {2k, 2k+1}, the cap of a frame is the set of points within rho steps."""
    g = np.arange(n, dtype=np.int16)
    q0, q1, q2, a0, a1, c0, c1 = [v.ravel() for v in np.meshgrid(*([g] * 7), indexing="ij")]
    rep = lambda v: v - v % 2
    dist = lambda u, v: np.minimum((u - v) % n, (v - u) % n)
    n0 = rep(q0)
    n1 = (n0 - rep(a0) + rep(c0)) % n
    n2 = (n1 - rep(a1) + rep(c1)) % n
    bit1, bit2 = dist(q1, n1) <= rho, dist(q2, n2) <= rho
    inc1 = (dist(n1, pb[1]) > rho) | (dist(n1, pt[1]) > rho)
    inc2 = (dist(n2, pb[2]) > rho) | (dist(n2, pt[2]) > rho)
    keep1 = ~bit1 | ~bit2 | inc1
    keep2 = ~bit2 | ~bit1 | inc2
    if alt:             # control: the mask reads the actual plaquette defects
        keep1 |= dist((a0 + q1 - c0 - q0) % n, 0) > rho
        keep2 |= dist((a1 + q2 - c1 - q1) % n, 0) > rho
    h = n // 2
    parts = [a0 // 2, a1 // 2, c0 // 2, c1 // 2, q0 // 2, bit1, bit2, keep1 * (1 + q1 // 2), keep2 * (1 + q2 // 2)]
    radix = [h, h, h, h, h, 2, 2, h + 1, h + 1]
    lab = np.zeros(q0.size, dtype=np.int64)
    for p, rdx in zip(parts, radix):
        lab = lab * rdx + p.astype(np.int64)
    ids, inv, cnt = np.unique(lab, return_inverse=True, return_counts=True)
    prod = np.ones(len(ids))
    coords = [q0, q1, q2, a0, a1, c0, c1]
    for arr in coords:
        uk = np.unique(inv.astype(np.int64) * n + arr)
        prod *= np.bincount(uk // n, minlength=len(ids))
    n_bad = int(np.sum(prod != cnt))
    res = {"fibres": len(ids), "non_product": n_bad, "free_fibres": int(np.sum(np.bincount(inv, weights=(~keep1) | (~keep2)) > 0))}
    if alt:
        return res
    # exact conditional law on every fibre against the reference law (representatives substituted in the action)
    th = 2 * math.pi / n
    eta = 2 * math.sin(math.pi / n)

    def fmin(arr):
        mins = np.full(len(ids), n, dtype=np.int64)
        np.minimum.at(mins, inv, arr.astype(np.int64))
        return mins[inv]

    def action(q0_, q1_, q2_, a0_, a1_, c0_, c1_, pb_, pt_):
        act = (1 - np.cos(th * (a0_ + q1_ - c0_ - q0_))) + (1 - np.cos(th * (a1_ + q2_ - c1_ - q1_)))
        for qq, j in ((q0_, 0), (q1_, 1), (q2_, 2)):
            act = act + (1 - np.cos(th * (qq - pb_[j]))) + (1 - np.cos(th * (qq - pt_[j])))
        return act

    f64 = lambda v: v.astype(np.float64)
    q1r = np.where(keep1, fmin(q1), q1)
    q2r = np.where(keep2, fmin(q2), q2)
    a_ref = action(f64(rep(q0)), f64(q1r), f64(q2r), f64(rep(a0)), f64(rep(a1)), f64(rep(c0)), f64(rep(c1)), pb, pt)
    w_ref = np.exp(-beta * a_ref)
    z_ref = np.bincount(inv, weights=w_ref)
    worst = 0.0
    for shift in ((0, 0, 0), (1, 1, 1), (1, 0, 1)):                 # actual exterior inside the endpoint cells
        pb_act = [pb[j] + shift[j] for j in range(3)]
        pt_act = [pt[j] + shift[2 - j] for j in range(3)]
        a_act = action(f64(q0), f64(q1), f64(q2), f64(a0), f64(a1), f64(c0), f64(c1), pb_act, pt_act)
        w_act = np.exp(-beta * a_act)
        z_act = np.bincount(inv, weights=w_act)
        lr = -beta * (a_act - a_ref) - np.log(z_act[inv]) + np.log(z_ref[inv])
        worst = max(worst, float(np.abs(lr).max()))
    res["max_abs_log_RN"] = worst
    res["2*D0"] = 2 * 20 * beta * eta                                # 20 variable-term incidences at most
    return res


def sec_b():
    # ---- K8: cells, plaquette identity, rounding of transports, frames
    ok, dmax = True, 0.0
    for eta in (0.2, 0.03, 1 / 128, 1e-3):
        m = mesh_cells(eta)
        xs = q.qunit(rng, 200000)
        rp = cell_rep(xs, m)
        ys = qm(xs, qexp_ball(rng, (xs.shape[0],), 0.9 * eta))
        same = np.all(cell_rep(ys, m) == rp, axis=-1)
        dmax = max(dmax, float(np.linalg.norm(xs - ys, axis=-1)[same].max() / eta),
                   float(np.linalg.norm(xs - rp, axis=-1).max() / eta))
        ok &= np.array_equal(cell_rep(rp, m), rp) and same.any()
    dims = (5, 6, 4, 4)
    x = make_cfg("haar", dims, rng)
    o = scheme(x, 3, 1 / 200)
    ident = max(np.abs(o["b1"] ** 2 - 2 * plaq_defect(x[:, 0], x[:, 2], -4, -2)).max(),
                np.abs(o["b2"] ** 2 - 2 * plaq_defect(x[:, 1], x[:, 2], -3, -2)).max(),
                np.abs(o["bt"] ** 2 - 2 * (1 - np.sum(x[:-1, 2] * x[1:, 2], axis=-1))).max())
    rnd = max(np.linalg.norm(transport(x[:, 0], x[:, 2], -4) - transport(o["u1b"], x[:, 2], -4), axis=-1).max(),
              np.linalg.norm(transport(x[:, 1], x[:, 2], -3) - transport(o["u2b"], x[:, 2], -3), axis=-1).max())
    internal = o["d1"][1:-1][:, np.arange(6) % 3 != 2]              # bonds inside an interval (B = 3)
    endpoint_caps = np.linalg.norm(x[[0, -1], 2] - o["n"][[0, -1]], axis=-1).max()
    check("K8 partition used by the harness: cells of chord diameter <= eta, representative inside its cell; "
          "b_uv^2 = 2(1 - Re U_p) and b_t^2 = 2(1 - q_t.q_(t+1)); rounding changes a transport by <= 2 eta; "
          "transported frames have delta = 0 on bonds inside an interval; endpoint frames within eta",
          ok and dmax <= 1 and ident < 1e-12 and rnd <= 2 / 200 and internal.max() < 1e-12 and endpoint_caps <= 1 / 200,
          "cell diameter/eta <= %.3f; identity error %.1e; rounding/(2 eta) = %.3f"
          % (dmax, ident, rnd / (2 / 200)))
    # ---- K9, K10: deterministic inequalities on families of configurations
    worst = {}
    table = {}
    n_cfg = 0
    for dims, bb in (((11, 6, 4, 4), 2), ((11, 6, 4, 4), 3), ((12, 8, 4, 4), 4), ((5, 9, 4, 4), 4), ((4, 5, 4, 4), 5),
                     ((11, 7, 4, 4), 3)):
        for name, x, eta in family(dims, bb, rng):
            o = scheme(x, bb, eta)
            rr = ineq_ratios(o)
            n_cfg += 1
            for key, val in rr.items():
                worst[key] = max(worst.get(key, 0.0), val)
                tk = "%s %s" % (name, key)
                table[tk] = max(table.get(tk, 0.0), val)
    INFO["K9_K10_worst_ratio_lhs_over_rhs"] = worst
    INFO["K9_K10_by_family"] = {k: round(v, 6) for k, v in sorted(table.items()) if k.split()[1] in
                                ("91.1", "91.1_sharp", "count", "count_sharp", "91.3")}
    check("K9 (91.1) E0 <= 4 B^2 D_slab + 8 B^2 V (T+2) eta^2 on %d configurations (noise of ten amplitudes, patchy, "
          "static, Haar, pure gauge with five meshes, twists, sawtooth, kinks; B = 2..5; interval lengths not "
          "dividing L1), and the sharper E0 <= 4 C_B D_13 + ((8B^2-2)T/3 + 2) V eta^2 with "
          "C_B = 1/(4 sin^2(pi/(4B-2)))" % n_cfg, worst["91.1"] <= 1 and worst["91.1_sharp"] <= 1,
          "largest lhs/rhs %.4f (packet), %.4f (sharper)" % (worst["91.1"], worst["91.1_sharp"]))
    check("K10 (91.2), the failure count, the retained count K_keep <= 2VT/B + [76 E0 + 16 D_slab + 64 VT eta^2]/r^2 "
          "and (91.3) with C0 = 2^21 (T >= 9) on the same configurations; also with C0 = 2^18 and with the sharper "
          "count anchors + 7 E0_int/(4 sin^2(r/2)) + 2 sum delta^2/r^2",
          worst["91.2"] <= 1 and worst["count"] <= 1 and worst["fail"] <= 1 and worst["91.3"] <= 1
          and worst["91.3_C0=2^18"] <= 1 and worst["count_sharp"] <= 1,
          "largest lhs/rhs: (91.2) %.4f, count %.4f, (91.3) %.2e, (91.3) with 2^18 %.2e, sharper count %.4f"
          % (worst["91.2"], worst["count"], worst["91.3"], worst["91.3_C0=2^18"], worst["count_sharp"]))
    # ---- K11: the constant C0, exact arithmetic
    ok = True
    worst_d, worst_e, sharp_d, sharp_e = Fr(0), Fr(0), 0.0, 0.0
    for bb in range(2, 200):
        for tt in (9, 10, 17, 100, 10 ** 6):
            cd = Fr(1024 * bb ** 2 * (304 * bb ** 2 + 16), bb ** 4)
            ce = Fr(1024 * bb ** 2) * (Fr(608 * bb ** 2 * (tt + 2), tt) + 64) / bb ** 4
            ok &= cd <= 315392 and ce <= 777330 and cd <= C0 and ce <= C0
            worst_d, worst_e = max(worst_d, cd), max(worst_e, ce)
    k7max = 0.0
    for bb in list(range(2, 3000)) + [10 ** 4, 10 ** 5, 10 ** 6]:
        for tt in (9, 10, 17, 100, 10 ** 6):
            r = 1 / (32 * bb)
            cb = 1 / (4 * math.sin(math.pi / (4 * bb - 2)) ** 2)
            ok &= cb <= (2 * bb - 1) ** 2 / 4 < bb ** 2             # sin x >= 2x/pi
            k7 = 7 * r ** 2 / (4 * math.sin(r / 2) ** 2) + 48
            k7max = max(k7max, k7)
            sharp_d = max(sharp_d, 1024 * bb ** 2 * (k7 * 4 * cb + 16) / bb ** 4)
            sharp_e = max(sharp_e, 1024 * bb ** 2 * (k7 * ((8 * bb ** 2 - 2) / 3 + 2 / tt) + 64) / bb ** 4)
    lim_d = 1024 * 220 * 4 / math.pi ** 2                           # limit of the D coefficient as B -> infinity
    crude_d = 1024 * (k7max * 4 + 4)                                # every B >= 2, from C_B < B^2
    crude_e = 1024 * (k7max * (8 / 3 + 2 / 36) + 16)
    INFO["K11_C0"] = {"packet_steps_D_coefficient": float(worst_d), "packet_steps_eta2_coefficient": float(worst_e),
                      "sharper_D_coefficient": sharp_d, "sharper_eta2_coefficient": sharp_e, "C0_packet": C0,
                      "sharper_D_coefficient_limit_B_to_infinity": lim_d,
                      "sharper_coefficients_from_C_B<B^2_(all B)": [crude_d, crude_e]}
    check("K11 the constant of (91.3): with the packet's own steps the coefficient of D_slab/(VT) is "
          "1024(304 B^2 + 16)/B^2 <= 315392 and that of eta^2 is <= 777330 for T >= 9, B >= 2 (exact arithmetic), so "
          "C0 = 2^21 is valid and 2^20 suffices; with the sharp row constant C_B <= (2B-1)^2/4 and the failure "
          "threshold 2 sin(r/2) both coefficients are below 2^18 for every B >= 2",
          ok and sharp_d <= lim_d < 2 ** 17 and sharp_e <= 2 ** 18 and crude_d < 2 ** 18 and crude_e < 2 ** 18,
          "packet steps: %.0f and %.0f; sharper: at most %.0f (limit %.0f) and %.0f; from C_B < B^2 alone: %.0f and "
          "%.0f" % (float(worst_d), float(worst_e), sharp_d, lim_d, sharp_e, crude_d, crude_e))
    # ---- K12: the fibre of the observation is the product set (resampling), with a control
    n_same, n_try, moved, n_alt_changed, n_alt_try, free_fracs = 0, 0, [], 0, 0, []
    mid = []
    for bb, dims in ((2, (6, 6, 4, 4)), (3, (6, 6, 4, 4)), (4, (5, 8, 4, 4)), (3, (11, 7, 4, 4))):
        for kind in ("noise", "patchy"):
            for sf in (0.03, 0.05, 0.08, 0.12, 0.2, 0.4):
                x = make_cfg(kind, dims, rng, sigma=sf / (32 * bb))
                o = scheme(x, bb, 1 / (32 * bb * 8))
                if 1 - o["f_keep"] > 0.05 and o["f_keep"] - o["anchor_frac"] > 0.05:   # free and retained non-anchors
                    mid.append((x, bb, 1 / (32 * bb * 8)))
    for x, bb, eta in mid:
        o = scheme(x, bb, eta)
        free_fracs.append(1 - o["f_keep"])
        for _ in range(4):
            y = resample_in_fibre(x, o, rng)
            n_try += 1
            n_same += int(same_label(o, scheme(y, bb, eta)))
            moved.append(float(np.linalg.norm(x[1:-1, 2] - y[1:-1, 2], axis=-1)[~o["keep"]].mean() / o["r"]))
        oa = scheme(x, bb, eta, alt_mask=True)
        if (~oa["keep"]).any():
            for _ in range(4):
                y = resample_in_fibre(x, oa, rng)
                n_alt_try += 1
                n_alt_changed += int(not same_label(oa, scheme(y, bb, eta, alt_mask=True)))
    check("K12 product support of 91c on the quaternion lattice: after moving every free link anywhere in its cap, "
          "every retained link inside (cell and cap status), every horizontal and endpoint link inside its cell, "
          "the whole label (cells, cap bits, mask, retained cells) is unchanged; a control rule that reads actual "
          "plaquette defects fails this test", len(mid) >= 8 and n_same == n_try and n_alt_try > 0
          and n_alt_changed > 0,
          "%d configurations with free and retained non-anchor links (free fraction %.2f to %.2f); %d of %d "
          "resamplings keep the label (mean move of a free link %.2f r); control: label changed in %d of %d"
          % (len(mid), min(free_fracs), max(free_fracs), n_same, n_try, float(np.mean(moved)), n_alt_changed,
             n_alt_try))
    # ---- K13: exhaustive discrete analogue
    rows, ok, ctrl = [], True, 0
    for pb, pt in (((0, 0, 0), (0, 0, 0)), ((0, 2, 6), (0, 4, 6)), ((2, 2, 4), (2, 0, 4))):
        res = zn_toy(8, 1, 1.5, pb, pt, alt=False)
        rows.append(res)
        ok &= res["non_product"] == 0 and res["max_abs_log_RN"] <= res["2*D0"] and res["free_fibres"] > 0
        ctrl += zn_toy(8, 1, 1.5, pb, pt, alt=True)["non_product"]
    INFO["K13_discrete_analogue"] = rows
    check("K13 exhaustive discrete analogue (Z_8, 8^7 configurations, three endpoint labels): every fibre of the "
          "observation is a product of its coordinate projections; the exact conditional law of every fibre has "
          "log-density within 2 D0 of the reference law (representatives substituted in the action only) for three "
          "exteriors in the endpoint cells; with a mask reading actual defects the fibres are not products",
          ok and ctrl > 0, "%d fibres per endpoint label, %d with free variables; max |log RN| / (2 D0) = %.3f; "
          "control: %d non-product fibres" % (rows[0]["fibres"], rows[0]["free_fibres"],
                                              max(r["max_abs_log_RN"] / r["2*D0"] for r in rows), ctrl))
    # ---- K14: time sum of (91.4)
    ok, mx_u, mx_d = True, Fr(0), Fr(0)
    for tt in range(1, 400):
        terms = [(1, abs(t - 1)) for t in range(1, tt + 1)] + [(1, abs(t - 1)) for t in range(0, tt + 1)]
        cu = Fr(3, tt) * 2 * len(terms)
        cd = Fr(3, tt) * sum(8 * (1 + lag) for _, lag in terms)
        ok &= cu == 12 + Fr(6, tt) and cd == 24 * (tt + 1 + Fr(2, tt)) and cu <= 18 and cd <= 72 * (tt + 2)
        if tt >= 9:
            mx_u, mx_d = max(mx_u, cu), max(mx_d, cd / (tt + 2))
    check("K14 time sum behind (91.4): the 2T+1 action terms give exactly (12 + 6/T) u_beta ||w||^2 + "
          "24 (T + 1 + 2/T) d(w), below the packet's 18 u_beta and 72 (T+2); for T >= 9 the exact coefficients are "
          "at most 12.67 and 24 (T+2)", ok and mx_u <= Fr(38, 3) and mx_d <= 24,
          "T >= 9: u coefficient <= %.3f, d coefficient <= %.2f (T+2)" % (float(mx_u), float(mx_d)))


# ================================================================ C. 91c: reference law, convexity, correlation

def qlog(u):
    """Imaginary quaternion x with exp(x) = u (|x| < pi)."""
    v = u[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.arctan2(nv, u[..., :1])
    return np.where(nv > 1e-300, ang * v / np.where(nv > 1e-300, nv, 1.0), 0.0)


def layer_potential(nfr, um1, up1, um2, up2, free, qfix):
    """Sum over the spatial bonds of one layer and time of 1 - q_u.(Ubar^- q_v Ubar^+^-1), free links in the
    exponential chart q = n exp(x), all other links at fixed reference values (per unit beta, without Haar term)."""
    def f(xflat):
        qq = qfix.copy()
        qq[free] = qm(nfr[free], q.qexp(xflat.reshape(-1, 3)))
        t1 = qm(qm(um1, np.roll(qq, -1, axis=0)), qc(up1))
        t2 = qm(qm(um2, np.roll(qq, -1, axis=1)), qc(up2))
        return float(np.sum(1 - np.sum(qq * t1, axis=-1)) + np.sum(1 - np.sum(qq * t2, axis=-1)))
    return f


def adversarial_layer(l1, l2, bb, rg, delta_scale=1.0):
    """Frames and reference transports with delta = r (times delta_scale) on every bond that is not inside an
    interval; all non-anchor sites free."""
    r = 1 / (32 * bb)
    anchor = np.arange(l1) % bb == 0
    um1, up1 = q.qunit(rg, l1 * l2).reshape(l1, l2, 4), q.qunit(rg, l1 * l2).reshape(l1, l2, 4)
    um2, up2 = q.qunit(rg, l1 * l2).reshape(l1, l2, 4), q.qunit(rg, l1 * l2).reshape(l1, l2, 4)
    n = np.empty((l1, l2, 4))
    for i in range(l1):
        n[i] = q.qunit(rg, l2) if anchor[i] else qm(qm(qc(um1[i - 1]), n[i - 1]), up1[i - 1])
    ang = 2 * math.asin(delta_scale * r / 2)

    def mism(shape):
        v = rg.standard_normal(shape + (3,))
        return q.qexp(ang * v / np.linalg.norm(v, axis=-1, keepdims=True))

    for i in range(l1):
        if anchor[(i + 1) % l1]:                                   # bond leaving an interval
            um1[i] = qm(qm(qm(n[i], mism((l2,))), up1[i]), qc(n[(i + 1) % l1]))
    um2 = qm(qm(qm(n, mism((l1, l2))), up2), qc(np.roll(n, -1, axis=1)))
    free = np.repeat((~anchor)[:, None], l2, axis=1)
    return n, um1, up1, um2, up2, free, r


def gauss_chain(bb, tt, ns, rg, pfree=0.8, homog=False):
    """Gaussian chain with the constants of 91c per unit beta: slice curvature >= m, each free site carries the
    diagonal 2c of its two temporal bonds, mixed blocks -1 between sites free at both times."""
    m, c = 1 / (4 * bb * bb), 1 - 1 / (128 * bb * bb)
    free = np.ones((tt, ns), bool) if homog else rg.uniform(size=(tt, ns)) < pfree
    idx = -np.ones((tt, ns), int)
    idx[free] = np.arange(free.sum())
    h = np.zeros((int(free.sum()),) * 2)
    for t in range(tt):
        sites = np.flatnonzero(free[t])
        k = len(sites)
        if k == 0:
            continue
        mt = m * np.eye(k)
        if not homog and k > 1:
            w = np.triu(rg.uniform(0, 2, size=(k, k)) * (rg.uniform(size=(k, k)) < 0.5), 1)
            w = w + w.T
            mt = mt + np.diag(w.sum(1)) - w
        ii = idx[t, sites]
        h[np.ix_(ii, ii)] = mt + 2 * c * np.eye(k)
        if t + 1 < tt:
            for v in np.flatnonzero(free[t] & free[t + 1]):
                h[idx[t, v], idx[t + 1, v]] = h[idx[t + 1, v], idx[t, v]] = -1.0
    return h, free, idx


def canon_corr(cov, i1, i2):
    if len(i1) == 0 or len(i2) == 0:
        return 0.0
    l1 = np.linalg.cholesky(cov[np.ix_(i1, i1)])
    l2 = np.linalg.cholesky(cov[np.ix_(i2, i2)])
    mid = sla.solve_triangular(l1, cov[np.ix_(i1, i2)], lower=True)
    mid = sla.solve_triangular(l2, mid.T, lower=True)
    return float(np.linalg.svd(mid, compute_uv=False)[0])


def sec_c():
    # ---- K15: D0
    worst, worst_lip = 0.0, 0.0
    for dims, bb, sig in (((6, 6, 4, 4), 2, 2e-3), ((6, 6, 4, 4), 3, 1e-3), ((5, 8, 4, 4), 4, 0.3), ((11, 6, 4, 4), 3, 4e-3)):
        for eta_f in (0.5, 0.1):
            x = make_cfg("noise", dims, rng, sigma=sig)
            bet = 7.0
            eta = eta_f / (32 * bb)
            o = scheme(x, bb, eta)
            y = x.copy()
            y[:, 0], y[:, 1] = o["u1b"], o["u2b"]
            y[0, 2], y[-1, 2] = o["q3b"][0], o["q3b"][-1]
            y[1:-1, 2] = np.where(o["keep"][..., None], o["q3b"][1:-1], x[1:-1, 2])
            act = lambda z: bet * (slab_action(z)[0][1:-1].sum() + slab_action(z)[1].sum())
            diff = abs(act(x) - act(y))
            nn = 3 * o["V"]
            worst = max(worst, diff / (6 * bet * nn * (o["T"] + 2) * eta))
            worst_lip = max(worst_lip, diff / (6 * bet * np.linalg.norm(x - y, axis=-1).sum()))
            assert np.linalg.norm(x - y, axis=-1).max() <= eta
    check("K15 reference action of 91c: substituting the cell representatives for all horizontal, retained and "
          "endpoint links changes beta (sum V_sp + sum D) by at most D0 = 6 beta N (T+2) eta, and by at most "
          "6 beta times the total chord displacement", worst <= 1 and worst_lip <= 1,
          "largest |change|/D0 = %.4f; against 6 beta sum|dx|: %.4f" % (worst, worst_lip))
    # ---- K16: constants
    ok, min_gap, ratio_rate = True, Fr(10), []
    for bb in list(range(2, 300)) + [10 ** 3, 10 ** 6]:
        r = Fr(1, 32 * bb)
        m, c, ls = Fr(1, 4 * bb * bb), 1 - Fr(1, 128 * bb * bb), Fr(1, 4 * bb)
        ok &= 80 * r * r == Fr(5, 64 * bb * bb) and Fr(1, 2 * bb * bb) - 80 * r * r == Fr(27, 64 * bb * bb) >= m
        ok &= 1 - 2 * (2 * r) ** 2 == c and c - ls >= Fr(1, 2) and m + c >= 1
        gap = (c - ls) * (m + c + ls) - 1
        ok &= gap >= Fr(3, 64 * bb * bb) - Fr(1, 10 ** 9) and gap > 0
        min_gap = min(min_gap, gap * bb * bb)
        if bb < 300:
            ok &= (1 + Fr(1, 4 * bb)) ** (4 * bb) >= 2                # rho_B^(4B) <= 1/2, exactly
        ok &= 4 * bb * math.log1p(1 / (4 * bb)) >= math.log(2)
        lbest = q.best_ell(float(m), float(c), 1.0)
        ratio_rate.append(math.log(float(m + c) + lbest) / math.log(1 + 1 / (4 * bb)))
    check("K16 constants of 91c in exact arithmetic (B = 2..299, 10^3, 10^6): 80 r^2 = 5/(64 B^2), "
          "1/(2B^2) - 80 r^2 = 27/(64 B^2) >= m = 1/(4B^2), c = 1 - 8 r^2, c - l* >= 1/2, m + c >= 1, "
          "(c - l*)(m + c + l*) - 1 >= 3/(64 B^2) > 0 with l* = 1/(4B), and (1 + 1/(4B))^(4B) >= 2",
          ok, "least (gap) B^2 = %.5f; the best l of (81.3) gives a rate %.2f to %.2f times log(1 + 1/(4B))"
          % (float(min_gap), min(ratio_rate), max(ratio_rate)))
    # ---- K17: row Dirichlet constant
    ok, rows = True, {}
    for nlen in range(2, 40):
        lap = 2 * np.eye(nlen - 1) - np.eye(nlen - 1, k=1) - np.eye(nlen - 1, k=-1)
        lap[-1, -1] = 1.0                                           # pinned at the anchor, free at the far end
        best = 1 / np.linalg.eigvalsh(lap)[0]
        exact = 1 / (4 * math.sin(math.pi / (4 * nlen - 2)) ** 2)
        tri = np.tril(np.ones((nlen - 1, nlen - 1)))
        ok &= abs(best - exact) < 1e-8 * exact and best <= nlen ** 2 and abs(np.linalg.norm(tri, 2) ** 2 - exact) < 1e-8 * exact
        rows[nlen] = exact / nlen ** 2
        for _ in range(20):                                        # covariant version with masks
            xi = rng.standard_normal((nlen, 3)) * (rng.uniform(size=(nlen, 1)) < 0.7)
            xi[0] = 0
            rots = [q.rot3(rng) for _ in range(nlen - 1)]
            en = sum(np.sum((xi[j] - rots[j] @ xi[j + 1]) ** 2) for j in range(nlen - 1))
            ok &= np.sum(xi ** 2) <= exact * en + 1e-12
    check("K17 row Dirichlet estimate: for a field vanishing at the anchor of an interval of n <= B sites, "
          "sum |xi|^2 <= C_n sum |xi_u - O xi_v|^2 with the exact constant C_n = 1/(4 sin^2(pi/(4n-2))) <= n^2 "
          "(arbitrary rotations O and extra zeros); the same C_n is the sharp constant of the frame drift in (91.1)",
          ok, "C_n/n^2 = %.3f (n = 2), %.3f (n = 3), %.3f (n = 39); limit 4/pi^2 = %.3f"
          % (rows[2], rows[3], rows[39], 4 / math.pi ** 2))
    # ---- K18: slice Hessian and temporal blocks
    least, rows = [], []
    for bb, l1, l2 in ((2, 6, 4), (3, 6, 4), (4, 8, 3)):
        m = 1 / (4 * bb * bb)
        for trial in range(3):
            n, um1, up1, um2, up2, free, r = adversarial_layer(l1, l2, bb, rng, delta_scale=1.0)
            qfix = n.copy()
            f = layer_potential(n, um1, up1, um2, up2, free, qfix)
            nf = int(free.sum())
            v = rng.standard_normal((nf, 3))
            x0 = (r * (1.0 if trial else 0.5) * v / np.linalg.norm(v, axis=1, keepdims=True)).ravel()
            hess = q.num_hess(f, x0, h=3e-4)
            lam = np.linalg.eigvalsh(hess)[0]
            least.append(lam / m)
            rows.append({"B": bb, "lambda_min": float(lam), "m": m,
                         "Dirichlet_only": 0.5 * 4 * math.sin(math.pi / (4 * bb - 2)) ** 2 - 80 * r * r})
    # scheme output of a noisy configuration: actual masks, frames and retained neighbours
    n_sch = 0
    for bb, sig in ((2, 1.2e-3), (3, 8e-4)):
        dims = (4, 6, 4, 4)
        x = make_cfg("noise", dims, rng, sigma=sig)
        o = scheme(x, bb, 1 / (32 * bb * 16))
        t, z = 1, 1
        free = ~o["keep"][t - 1, :, :, z]
        if free.sum() < 3:
            continue
        nfr = o["n"][t, :, :, z]
        qfix = x[t, 2, :, :, z].copy()
        f = layer_potential(nfr, o["u1b"][t, :, :, z], o["u1b"][t, :, :, (z + 1) % 4], o["u2b"][t, :, :, z],
                            o["u2b"][t, :, :, (z + 1) % 4], free, qfix)
        x0 = qlog(qm(qc(nfr[free]), qfix[free])).ravel()
        assert np.linalg.norm(x0.reshape(-1, 3), axis=1).max() <= o["r"] * (1 + 1e-9)
        lam = np.linalg.eigvalsh(q.num_hess(f, x0, h=3e-4))[0]
        least.append(lam / (1 / (4 * bb * bb)))
        n_sch += 1
        rows.append({"B": bb, "lambda_min": float(lam), "m": 1 / (4 * bb * bb), "free_sites": int(free.sum()),
                     "from": "scheme output"})
    INFO["K18_slice_hessian"] = rows
    # temporal bond
    tmin, tmix = 1e9, 0.0
    for _ in range(300):
        bb = int(rng.integers(2, 9))
        r = 1 / (32 * bb)
        dl = r * rng.uniform()
        wv = rng.standard_normal(3)
        w = q.qexp(2 * math.asin(dl / 2) * wv / np.linalg.norm(wv))
        f = lambda p: -float(np.sum(q.qexp(p[:3]) * qm(w, q.qexp(p[3:]))))
        p0 = np.concatenate([q.rand_ball(rng, r, boundary=True), q.rand_ball(rng, r, boundary=True)])
        hess = q.num_hess(f, p0, h=2e-4)
        tmin = min(tmin, (np.linalg.eigvalsh(hess[:3, :3])[0] - (1 - 2 * (r + dl) ** 2)),
                   (np.linalg.eigvalsh(hess[3:, 3:])[0] - (1 - 2 * (r + dl) ** 2)))
        tmix = max(tmix, np.linalg.norm(hess[:3, 3:], 2))
    check("K18 conditional convexity of 91c by numerical Hessians: the spatial bond sum of one layer in exponential "
          "charts, at chart radius up to r = 1/(32B) with mismatch delta = r on every bond outside the intervals "
          "(adversarial frames) and on actual scheme outputs, is >= m = 1/(4B^2); temporal bond: diagonal blocks "
          ">= 1 - 2(r+delta)^2, mixed norm <= 1", min(least) >= 1 and n_sch >= 1 and tmin > -1e-6 and tmix <= 1 + 1e-6,
          "lambda_min/m between %.1f and %.1f; temporal diagonal slack %.1e, mixed norm %.6f"
          % (min(least), max(least), tmin, tmix))
    # ---- K19: Gaussian chains with variable masks
    worst, n_ch, homog = 0.0, 0, []
    for trial in range(120):
        bb = int(rng.integers(2, 7))
        tt = int(rng.integers(3, 12))
        h, free, idx = gauss_chain(bb, tt, int(rng.integers(1, 7)), rng, pfree=float(rng.uniform(0.4, 1.0)))
        if h.shape[0] < 2:
            continue
        cov = np.linalg.inv(h)
        rho = 1 / (1 + 1 / (4 * bb))
        for t1 in range(tt):
            for t2 in range(t1 + 1, tt):
                cc = canon_corr(cov, idx[t1][free[t1]], idx[t2][free[t2]])
                worst = max(worst, cc / rho ** (t2 - t1))
        n_ch += 1
    for bb in (2, 3, 5, 8):
        m, c = 1 / (4 * bb * bb), 1 - 1 / (128 * bb * bb)
        theta = math.acosh((m + 2 * c) / 2)
        half = int(math.ceil(10 / theta))                          # boundary effects e^(-2 theta half) < 1e-8
        h, free, idx = gauss_chain(bb, 2 * half + 2, 1, rng, homog=True)
        cov = np.linalg.inv(h)
        homog.append({"B": bb, "adjacent_correlation_mid_chain": canon_corr(cov, idx[half], idx[half + 1]),
                      "exp(-theta)": math.exp(-theta), "rho_B": 1 / (1 + 1 / (4 * bb)),
                      "kappa/(m+c+l_best)": 1 / (m + c + q.best_ell(m, c, 1.0))})
    INFO["K19_homogeneous_chain"] = homog
    check("K19 LC with variable masks, Gaussian case: for chains with the constants m, c, kappa = 1 of 91c, random "
          "free sets changing from slice to slice (including empty slices) and random extra slice curvature, the "
          "canonical correlation of slices t1 < t2 is <= rho_B^(t2 - t1), rho_B = (1 + 1/(4B))^-1",
          worst <= 1 + 1e-9 and n_ch > 80 and all(abs(r["adjacent_correlation_mid_chain"] - r["exp(-theta)"]) < 1e-6
                                                  and r["exp(-theta)"] <= r["kappa/(m+c+l_best)"] + 1e-12
                                                  <= r["rho_B"] + 1e-12 for r in homog),
          "%d chains, largest correlation/rho_B^lag = %.4f; homogeneous chain B = 2: %.4f against rho_B = %.4f"
          % (n_ch, worst, homog[0]["adjacent_correlation_mid_chain"], homog[0]["rho_B"]))
    # ---- K20: transfer from the reference law to the actual conditional law
    least, tight = 1e9, 0.0
    for trial in range(300):
        n1, n2 = int(rng.integers(2, 9)), int(rng.integers(2, 9))
        d0 = float(rng.uniform(0, 0.6))
        ref = rng.uniform(size=(n1, n2)) ** float(rng.uniform(0.5, 6)) + 1e-3 * (trial % 3 == 0)
        if trial % 4 == 0:
            ref = ref + 3 * np.eye(n1, n2)
        ref /= ref.sum()
        mx, my = ref.sum(1), ref.sum(0)
        rho = np.linalg.svd(ref / np.sqrt(np.outer(mx, my)), compute_uv=False)[1]
        dens = np.exp(d0 * rng.uniform(-1, 1, size=(n1, n2)))
        if trial % 2:
            dens = np.exp(d0 * rng.choice([-1.0, 1.0], size=(n1, n2)))
        act = ref * dens
        act /= act.sum()
        assert np.abs(np.log(act / ref)).max() <= 2 * d0 + 1e-12
        ax, ay = act.sum(1), act.sum(0)
        lhs = np.block([[np.diag(ax), -act], [-act.T, np.diag(ay)]])
        var = np.block([[np.diag(ax) - np.outer(ax, ax), np.zeros((n1, n2))],
                        [np.zeros((n2, n1)), np.diag(ay) - np.outer(ay, ay)]])
        cst = math.exp(-4 * d0) * (1 - rho)
        least = min(least, min_eig(lhs - cst * var))
        ev = sla.eigh(lhs + 1e-13 * np.eye(n1 + n2), var + 1e-9 * np.eye(n1 + n2), eigvals_only=True)
        tight = max(tight, cst / ev[1] if ev[1] > 0 else 0.0)        # ev[0] ~ 0 belongs to the constants
    check("K20 transfer step of (91.5) on finite joint laws: if the reference law of (X_1, X_T) has maximal "
          "correlation rho' and the actual law has density in [e^-2D0, e^2D0] with respect to it, then "
          "E_act |f(X_1) - g(X_T)|^2 >= e^-4D0 (1 - rho') [Var_act f + Var_act g] for all f, g",
          least > -1e-10, "300 laws, least slack %.1e; constant used / best constant up to %.3f" % (least, tight))


# ================================================================ D. COL-92

def obs_model(n, tt, ncell, rg, eps, chain=None):
    """Finite stationary reversible chain with the observation 'cell of every slice t = 0..T+1'.
    Returns S, psi and the joint law J[label, x1] of the labels and X_1."""
    s, psi = slow_chain(n, rg, eps) if chain is None else chain
    pi = psi ** 2
    pm = s * psi[None, :] / psi[:, None]
    cells = [rg.integers(0, ncell[t], size=n) for t in range(tt + 2)]
    labs = list(itertools.product(*[range(k) for k in ncell]))
    jj = np.zeros((len(labs), n))
    for li, lab in enumerate(labs):
        alpha = ((pi * (cells[0] == lab[0])) @ pm) * (cells[1] == lab[1])
        back = (cells[tt + 1] == lab[tt + 1]).astype(float)
        for t in range(tt, 1, -1):
            back = (cells[t] == lab[t]) * (pm @ back)
        jj[li] = alpha * (pm @ back)
    jj = jj[jj.sum(1) > 1e-300]
    return s, psi, jj, cells


def gram_q(jj, psi, sel=None):
    """Q*Q in the symmetric picture for Qw = E[w(X_1) | label], optionally restricted to a set of labels."""
    p = jj.sum(1)
    wgt = 1 / p if sel is None else sel / p
    return (jj.T * wgt) @ jj / np.outer(psi, psi)


def gram_cells(sym, psi, cell, k=1):
    """Q*Q in the symmetric picture for Qw = E[w(X_k) | cell of X_0]: sum_c v_c v_c^T / p_c with
    v_c = S^k (1_c psi), p_c = |1_c psi|^2 (no division by psi)."""
    sk = np.linalg.matrix_power(sym, k)
    g = np.zeros_like(sym)
    for c in np.unique(cell):
        loc = np.where(cell == c, psi, 0.0)
        v = sk @ loc
        g += np.outer(v, v) / (loc @ loc)
    return g


def centred_basis(psi):
    qq, _ = np.linalg.qr(np.column_stack([psi, np.eye(len(psi))[:, 1:]]))
    return qq[:, 1:]


def best_const(a, b):
    """Smallest C with a <= C b for symmetric a and positive definite b."""
    return float(sla.eigh(a, b, eigvals_only=True)[-1])


def range_proj(mat, tol=1e-10):
    u, sv, _ = np.linalg.svd(mat, full_matrices=False)
    u = u[:, sv > tol * max(1.0, sv[0])]
    return u @ u.T, u.shape[1]


def sec_d():
    # ---- K21: scalar inequalities of 92a
    xs = np.concatenate([np.linspace(0, 1, 4001), 1 - np.geomspace(1e-12, 1e-2, 400)])
    worst1, worst2, sup2 = -1e9, -1e9, 0.0
    for ell in (1, 2, 5, 17, 300):
        for s in (1, 2, 8, 40, 1000):
            big = s + 2 * ell
            for c in (1.0, 1.0001, 1.5, 7.0):
                worst1 = max(worst1, float((1 - xs ** (2 * ell) + c * xs ** (2 * ell) * (1 - xs ** s)
                                            - c * (1 - xs ** big)).max()))
            lhs = xs ** (2 * ell) * (1 - xs)
            worst2 = max(worst2, float((lhs - (1 - xs ** big) / (2 * ell)).max()))
            with np.errstate(invalid="ignore", divide="ignore"):
                sup2 = max(sup2, float(np.nanmax(np.where(xs < 1, 2 * ell * lhs / (1 - xs ** big), 0.0))))
    check("K21 scalar steps of (92.2) on [0, 1]: 1 - x^(2l) + C x^(2l)(1 - x^s) <= C(1 - x^S) for C >= 1 (the "
          "difference is (C-1)(1 - x^(2l))), and x^(2l)(1 - x) <= (1 - x^S)/(2l), S = s + 2l",
          worst1 <= 1e-12 and worst2 <= 1e-12, "largest violation %.1e, %.1e; sup of 2l x^(2l)(1-x)/(1-x^S) = %.3f"
          % (max(worst1, 0.0), max(worst2, 0.0), sup2))
    # ---- K22: (92.1)-(92.3) and Lemma R on finite chains with a path observation
    sl1, sl2, sl3, n_eps, rank_ok, n_inst, mono = [], [], [], 0, True, 0, []
    for trial in range(40):
        n = int(rng.integers(10, 26))
        tt = int(rng.integers(1, 4))
        ncell = [int(rng.integers(2, 4)) for _ in range(tt + 2)]
        s, psi, jj, cells = obs_model(n, tt, ncell, rng, float(10 ** rng.uniform(-2.2, -0.3)))
        eye = np.eye(n)
        z = centred_basis(psi)
        gq = gram_q(jj, psi)
        lag = tt - 1 if tt > 1 else 1                              # any lag may be used for the test of the algebra
        cbest = best_const(z.T @ (eye - gq) @ z, z.T @ (eye - np.linalg.matrix_power(s, lag)) @ z)
        cc = max(1.0, cbest)
        flab = np.clip(rng.uniform(0, 1, size=jj.shape[0]) ** 3 * rng.choice([0.2, 1.0], size=jj.shape[0],
                                                                             p=[0.8, 0.2]), 0, 1)
        fhat = (jj.T @ flab) / psi ** 2                              # E[f(label) | X_1 = x]
        for dc in (0.0, 0.7, 5.0):
            aa = max(0.0, max_eig(np.diag(fhat) - dc * (eye - s)))
            for vth in (0.15, 0.5):
                good = (flab <= vth).astype(float)
                gg = gram_q(jj, psi, sel=good)
                sl1.append(min_eig(cc * (eye - np.linalg.matrix_power(s, lag)) + (aa / vth) * eye
                                   + (dc / vth) * (eye - s) - (eye - gg)))
                for ell in (1, 3):
                    big = lag + 2 * ell
                    sl_, sb_ = np.linalg.matrix_power(s, ell), np.linalg.matrix_power(s, big)
                    ctil, eps = cc + dc / (2 * vth * ell), aa / vth
                    sl2.append(min_eig(ctil * (eye - sb_) + eps * eye - (eye - sl_ @ gg @ sl_)))
                    if eps < 1:
                        n_eps += 1
                        dtil = 1 - (1 - eps) / ctil
                        et, rk = range_proj(sl_ @ (jj.T * good).T.T / psi[:, None])
                        ot = eye - et
                        sl3.append(dtil - np.linalg.norm(sb_ @ ot, 2) ** 2)
                        sl3.append(dtil - max_eig(ot @ sb_ @ ot))
                        lam = np.sort(np.linalg.eigvalsh(s))[::-1]
                        if rk < n:                                   # Lemma R: lambda_(rank+1)^S <= delta_tilde
                            rank_ok &= lam[rk] ** big <= dtil + 1e-10
        # monotonicity: the full path observation loses less than the cells of X_0 alone
        j0 = np.array([(psi ** 2 * (cells[0] == k)) @ (s * psi[None, :] / psi[:, None]) for k in range(ncell[0])])
        j0 = j0[j0.sum(1) > 0]
        mono.append(min_eig(gq - gram_q(j0, psi)))
        n_inst += 1
    check("K22 (92.1), (92.2), (92.3) on finite stationary reversible chains with a path observation (cells of "
          "every slice), a label function f in [0, 1], thresholds 0.15 and 0.5, and the best constants of the two "
          "hypotheses: all three hold as operator inequalities; Lemma R: lambda_(rank+1)(P)^S <= delta_tilde; the "
          "path observation loses no more than the cells of X_0 alone (Q*Q >= Q_0*Q_0)",
          min(sl1) > -1e-9 and min(sl2) > -1e-9 and n_eps > 20 and min(sl3) > -1e-9 and rank_ok and min(mono) > -1e-10,
          "%d chains; least slack %.1e (92.1), %.1e (92.2), %.1e (92.3, %d cases with epsilon < 1), %.1e "
          "(monotonicity)" % (n_inst, min(sl1), min(sl2), min(sl3), n_eps, min(mono)))
    # ---- K23: relative Schur price
    slA, sl5, sl6, tight, n_inst = [], [], [], 0.0, 0
    for trial in range(120):
        n = int(rng.integers(6, 30))
        if trial % 3 == 0:                                         # from a chain and an observation, centred space
            tt = 2
            s, psi, jj, _ = obs_model(n, tt, [2, 2, 2, 2], rng, float(10 ** rng.uniform(-2, -0.3)))
            z = centred_basis(psi)
            ps = z.T @ s @ z
            gq = z.T @ gram_q(jj, psi) @ z
            e, rk = range_proj(gq, tol=1e-9)
        else:                                                      # abstract positive contraction and subspace
            orth, _ = np.linalg.qr(rng.standard_normal((n, n)))
            ps = (orth * rng.uniform(0, 0.999, size=n) ** float(rng.uniform(0.2, 3))) @ orth.T
            rk = int(rng.integers(1, n))
            basis, _ = np.linalg.qr(rng.standard_normal((n, rk)))
            e = basis @ basis.T
        if rk == 0 or rk >= e.shape[0]:
            continue
        nn = e.shape[0]
        eye = np.eye(nn)
        o = eye - e
        ev, evec = np.linalg.eigh(e)
        ub, ob = evec[:, ev > 0.5], evec[:, ev <= 0.5]
        inv = np.linalg.inv(eye - ps)
        cbest = max_eig(ob.T @ inv @ ob)                           # smallest C with O <= C (I - P^s)
        for cfac in (1.0, 1.3):
            c = cbest * cfac
            delta = 1 - 1 / c
            if delta <= 0:
                continue
            kk, ff, aa = ub.T @ ps @ ub, ob.T @ ps @ ub, ob.T @ ps @ ob
            slA.append(delta - max_eig(aa))
            for zf in (0.05, 0.4, 0.9):
                zeta = delta + (1 - delta) * zf
                ret = ff.T @ np.linalg.solve(zeta * np.eye(aa.shape[0]) - aa, ff)
                ik = np.eye(kk.shape[0]) - kk
                sl5.append(min_eig((delta / zeta) * ik - ret))
                sch = zeta * np.eye(kk.shape[0]) - kk - ret
                sl6.append(min_eig(sch - ((1 - delta / zeta) * ik - (1 - zeta) * np.eye(kk.shape[0]))))
                if cfac == 1.0:
                    tight = max(tight, best_const(ret, ik + 1e-12 * np.eye(kk.shape[0])) / (delta / zeta))
        n_inst += 1
    check("K23 (92.5), (92.6) on %d positive contractions with a subspace E (from chains with observations, centred, "
          "and abstract non-commuting ones), with the best and a slack constant C: A <= delta, "
          "F*(zeta - A)^-1 F <= (delta/zeta)(I - K), S(zeta) >= (1 - delta/zeta)(I - K) - (1 - zeta)" % n_inst,
          min(slA) > -1e-9 and min(sl5) > -1e-9 and min(sl6) > -1e-9,
          "least slack %.1e, %.1e, %.1e; largest return/(bound) with the best C: %.3f"
          % (min(slA), min(sl5), min(sl6), tight))
    # ---- K24: label counts
    rows = []
    ok = True
    for beta, logn in ((32.0, math.log(1e6)), (1e3, math.log(1e6)), (1e3, 3 * 1e3 / 0.3715), (1e6, math.log(1e9)),
                       (1e12, math.log(1e12)), (1e47, math.log(1e30)), (1e94, 3 * 1e94 / 0.3715)):
        bb = max(2, math.floor(beta ** 0.2 + 1e-9))
        k = math.ceil(math.log2(beta) - 1e-12)
        tt = 4 * bb * k + 1
        vth = beta ** -0.1
        r = 1 / (32 * bb)
        log_eta = min(math.log(r / 2), -(math.log(48) + 2 * math.log(beta) + logn + math.log(tt + 2)))
        log_m = math.log(8) + 3 * (math.log(2 * math.sqrt(3)) - log_eta)   # cells of the cube-face partition
        pruned = ((6 + 2 * tt + vth * tt) * log_m + tt * math.log(4)) / ((6 + 3 * tt) * log_m)
        rows.append({"beta": beta, "log N": logn, "B": bb, "k": k, "T": tt, "vartheta": vth, "log M": log_m,
                     "log-count ratio (92.4)/full": pruned, "one endpoint slice / full": 1 / (tt + 2),
                     "both endpoint slices / full": 2 / (tt + 2),
                     "(92.4) / one endpoint slice": pruned * (tt + 2)})
        ok &= pruned >= 2 / 3 * (2 * tt + 6) / (2 * tt + 4) - 1e-12 and pruned > 2 / (tt + 2)
    INFO["K24_label_counts"] = rows
    # exact identity of the limit
    lim = Fr(2, 3)
    exact = [Fr(6 + 2 * t, 6 + 3 * t) for t in (9, 41, 10 ** 6)]
    check("K24 label counts: log of (92.4) over log of the full count M^(2N+3VT) is "
          "[(6 + (2 + vartheta) T) log M + T log 4]/[(6 + 3T) log M] >= (6 + 2T)/(6 + 3T) > 2/3, while the cells of "
          "the endpoint slice X_0 alone have log-count ratio 1/(T+2) (both endpoint slices: 2/(T+2))",
          ok and all(e > lim for e in exact),
          "; ".join("beta=%.0e, log N=%.0f: %.3f vs %.4f" % (r["beta"], r["log N"], r["log-count ratio (92.4)/full"],
                                                             r["one endpoint slice / full"]) for r in rows[:4]))


# ================================================================ E. Baseline (Lemmas S', R), ceiling, thresholds

def two_link_model(beta, eta, ncl, per, rg, spread=None):
    """Two SU(2)-valued links restricted to finite point sets made of ncl clusters of per points and chord
    diameter <= eta each; V = 1 - Re(x_1 x_2^-1) (a two-link plaquette), D = sum_e (1 - x_e.y_e).  The cluster
    centres are Haar distributed, or within geodesic distance `spread` of one point (this keeps the chain well
    conditioned at larger beta: the Perron vector must be resolved by the eigensolver)."""
    pts = []
    base = q.qunit(rg, 1)
    for _ in range(2):
        cen = q.qunit(rg, ncl) if spread is None else qm(np.repeat(base, ncl, axis=0), qexp_ball(rg, (ncl,), spread))
        p = qm(np.repeat(cen, per, axis=0), qexp_ball(rg, (ncl * per,), 0.5 * eta))
        pts.append(p)
    npt = ncl * per
    i1, i2 = [v.ravel() for v in np.meshgrid(np.arange(npt), np.arange(npt), indexing="ij")]
    x1, x2 = pts[0][i1], pts[1][i2]
    vsp = 1 - qm(x1, qc(x2))[:, 0]
    d = (1 - x1 @ x1.T) + (1 - x2 @ x2.T)
    mm = np.exp(-beta * vsp / 2)
    t = mm[:, None] * np.exp(-beta * d) * mm[None, :]
    lam, vec = np.linalg.eigh(t)
    cell = (i1 // per) * ncl + (i2 // per)
    diam = max(max(np.linalg.norm(p[a] - p[b]) for c in range(ncl) for a in range(c * per, (c + 1) * per)
                   for b in range(c * per, (c + 1) * per)) for p in pts)
    return t / lam[-1], np.abs(vec[:, -1]), cell, diam


def cap_mass(kappa, r, offset=0.0):
    """Mass of the geodesic ball of radius r whose centre is at angle `offset` from the mode, for the law
    proportional to exp(kappa cos(theta)) on S^3 (the conditional law of one link has kappa <= 6 beta)."""
    def f(rho):
        a = kappa * math.sin(rho) * math.sin(offset)
        base = math.exp(kappa * (math.cos(rho - offset) - 1)) * math.sin(rho) ** 2
        return base * ((1 - math.exp(-2 * a)) / (2 * a) if a > 1e-8 else 1.0)
    brk = sorted({min(r, v) for v in (8 / math.sqrt(kappa), abs(offset), r)} - {0.0})
    num, lo = 0.0, 0.0
    for hi in brk:
        num += integrate.quad(f, lo, hi, epsabs=0, epsrel=1e-11, limit=400)[0]
        lo = hi
    return num / (math.pi * ive(1, kappa) / kappa)


def chi3_cdf(x):
    return math.erf(x / math.sqrt(2)) - SQ2PI * x * math.exp(-x * x / 2)


def cap_mass_vec(kappa, r, offset, nodes=256):
    """cap_mass for arrays of kappa and offset (Gauss-Legendre in the radial variable of the ball)."""
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    rho, wg = 0.5 * r * (xg + 1), 0.5 * r * wg
    kappa = np.maximum(np.asarray(kappa, float), 1e-9)[..., None]
    off = np.asarray(offset, float)[..., None]
    a = kappa * np.sin(rho) * np.sin(off)
    g = np.where(a > 1e-8, -np.expm1(-2 * a) / np.maximum(2 * a, 1e-300), 1.0)
    f = np.sin(rho) ** 2 * np.exp(kappa * (np.cos(rho - off) - 1)) * g
    return (f * wg).sum(-1) * kappa[..., 0] / (math.pi * ive(1, kappa[..., 0]))


def local_field(x):
    """H with conditional density of a released link proportional to exp(beta <q, H>) given all other links:
    four spatial staples in its n3 layer and the two temporal neighbours; interior times of the slab only."""
    u1, u2, q3 = x[:, 0], x[:, 1], x[:, 2]

    def back(uh, ax):
        return np.roll(qm(qm(qc(uh), q3), np.roll(uh, -1, axis=-2)), 1, axis=ax)
    hsp = transport(u1, q3, -4) + back(u1, -4) + transport(u2, q3, -3) + back(u2, -3)
    return hsp[1:-1] + q3[:-2] + q3[2:], hsp[1:-1]


def sec_e():
    # ---- K25: Lemma S' on an SU(2)-valued finite model
    rows, ok = [], True
    for beta, eta, spread in ((3.0, 0.05, None), (6.0, 0.02, 1.0), (1.5, 0.3, None), (10.0, 0.004, 0.6),
                              (30.0, 0.002, 0.35)):
        s, psi, cell, diam = two_link_model(beta, eta, 5, 3, rng, spread)
        n = len(psi)
        ok &= psi.min() > 1e-6                                      # conditioning of the finite model
        pm = s * psi[None, :] / psi[:, None]                        # transition probabilities P(x, y)
        dens = pm / (psi ** 2)[None, :]                             # density with respect to pi
        dex = 0.0
        for c in np.unique(cell):
            mem = np.flatnonzero(cell == c)
            lg = np.log(dens[mem])
            dex = max(dex, float((lg.max(axis=0) - lg.min(axis=0)).max()))
        g0 = gram_cells(s, psi, cell)
        nlab = len(np.unique(cell))
        eye = np.eye(n)
        s2 = s @ s
        z = centred_basis(psi)
        actual = best_const(z.T @ (eye - g0) @ z, z.T @ (eye - s2) @ z)
        dbound = 2 * beta * 2 * diam
        cs = 1 + (math.exp(dex) - 1) ** 2 / 2
        ok &= dex <= dbound + 1e-12 and diam <= eta and min_eig(cs * (eye - s2) - (eye - g0)) > -1e-10
        ok &= min_eig((eye - g0) - (eye - s2)) > -1e-10 and actual <= cs + 1e-9
        # omitted pivot of the one-slice observation, already at lag one
        e0, rk = range_proj(z.T @ g0 @ z, tol=1e-9)
        o0 = np.eye(n - 1) - e0
        sc = z.T @ s @ z
        dprime = 1 - 1 / cs
        ok &= np.linalg.norm(sc @ o0, 2) ** 2 <= dprime + 1e-10
        # source at distance k from the rounded slice (Lemma S'_k)
        slack_k = []
        for kk in (2, 3, 5):
            gk = gram_cells(s, psi, cell, kk)
            s2k, s2km = np.linalg.matrix_power(s, 2 * kk), np.linalg.matrix_power(s, 2 * kk - 2)
            refined = (eye - s2k) + 0.5 * (math.exp(dex) - 1) ** 2 * (s2km - s2k)
            ok &= min_eig(refined - (eye - gk)) > -1e-10 and min_eig((eye - gk) - (eye - s2k)) > -1e-10
            ok &= min_eig(cs * (eye - s2k) - refined) > -1e-10
            slack_k.append(float(min_eig(refined - (eye - gk))))
        rows.append({"beta": beta, "eta": eta, "states": n, "labels": int(nlab), "D_exact": dex,
                     "smallest Perron weight": float(psi.min()),
                     "2 beta N eta": dbound, "1+(e^D-1)^2/2": cs, "actual sup (I-Q*Q)/(I-P^2)": actual,
                     "||P O||^2": float(np.linalg.norm(sc @ o0, 2) ** 2), "delta'": dprime, "rank": rk,
                     "least slack, k = 2, 3, 5": slack_k})
    INFO["K25_lemma_S_prime"] = rows
    check("K25 Lemma S' on an exact SU(2)-valued finite model (two links on finite point sets, T = M K M, cells of "
          "chord diameter eta): the transition density varies by at most e^D, D <= 2 beta N eta, inside a cell of "
          "X_0; the one-slice observation c(X_0) has I - P^2 <= I - Q*Q <= [1 + (e^D-1)^2/2](I - P^2); its omitted "
          "space has ||P O||^2 <= delta' = 1 - 1/C' already at lag one; for a source at distance k = 2, 3, 5, "
          "I - P^(2k) <= I - Q_k*Q_k <= (I - P^(2k)) + ((e^D-1)^2/2)(P^(2k-2) - P^(2k))", ok,
          "; ".join("D=%.3f<=%.3f, loss ratio %.5f<=%.5f" % (r["D_exact"], r["2 beta N eta"],
                                                              r["actual sup (I-Q*Q)/(I-P^2)"], r["1+(e^D-1)^2/2"])
                    for r in rows))
    # ---- K26: the constants of the baseline against C_beta with the packet's mesh
    rows, ok = [], True
    for beta in (2.0, 8.0, 32.0, 1e3, 1e6, 1e12):
        bb = max(2, math.floor(beta ** 0.2 + 1e-9))
        k = math.ceil(math.log2(beta) - 1e-12)
        tt = 4 * bb * k + 1
        d = 1 / (24 * beta * (tt + 2))                              # 2 beta N eta with eta = 1/(48 beta^2 N (T+2))
        cs_excess = math.expm1(d) ** 2 / 2
        cb_excess_min = 1 / (2 ** k - 1)                            # C_beta - 1 >= 2^-k/(1 - 2^-k)
        cb_excess_max = math.exp(1 / (2 * beta)) / (1 - 2.0 ** -k) - 1
        ok &= cs_excess < cb_excess_min and (1 + cs_excess) <= math.exp(2 * d) <= math.exp(1 / (2 * beta))
        rows.append({"beta": beta, "B": bb, "k": k, "s": 4 * bb * k, "T": tt, "D": d, "C'-1 (lag 2)": cs_excess,
                     "C_beta-1 at least (lag s)": cb_excess_min, "C_beta-1 at most": cb_excess_max})
    INFO["K26_baseline_constants"] = rows
    us = np.linspace(0, 5, 2001)
    check("K26 baseline against (91.5) with the packet's mesh eta = 1/(48 beta^2 N (T+2)): D = 2 beta N eta = "
          "1/(24 beta (T+2)) = D0/(3(T+2)), and C' - 1 = (e^D-1)^2/2 is below C_beta - 1 >= 1/(2^k - 1) at lag 2 "
          "instead of s = 4Bk; for every mesh 1 + (e^D-1)^2/2 <= e^(2D) <= e^(4 D0)",
          ok and np.all(1 + us ** 2 / 2 <= (1 + us) ** 2),
          "; ".join("beta=%g: C'-1=%.1e, C_beta-1>=%.1e, s=%d" % (r["beta"], r["C'-1 (lag 2)"],
                                                                 r["C_beta-1 at least (lag s)"], r["s"])
                    for r in rows[:4]))
    # ---- K27: ceiling lemma
    ok, rows = True, []
    for kappa, r in ((15.0, 1 / 64), (60.0, 1 / 64), (60.0, 1 / 96), (600.0, 0.05), (6e4, 1 / 96), (6e6, 1 / 96)):
        m0 = cap_mass(kappa, r)
        offs = [cap_mass(kappa, r, off) for off in np.linspace(0, math.pi, 25)[1:]]
        ok &= all(o <= m0 * (1 + 1e-9) for o in offs) and np.all(np.diff([m0] + offs) <= 1e-12)
        kap = [cap_mass(kk, r) for kk in np.geomspace(kappa / 50, kappa, 12)]
        ok &= np.all(np.diff(kap) >= -1e-9)                          # quadrature accuracy near mass 1
        x = r * math.sqrt(kappa)
        rows.append({"kappa": kappa, "r": r, "cap": m0, "chi3_cdf(r sqrt kappa)": chi3_cdf(x),
                     "sqrt(2/pi) x^3/3": SQ2PI * x ** 3 / 3})
        ok &= abs(m0 / chi3_cdf(x) - 1) < 0.2
    # Monte Carlo cross-check of the off-centre formula
    smp = q.vmf_s3(rng, 40.0, np.array([1.0, 0, 0, 0]), 400000)
    cen = np.array([math.cos(0.3), math.sin(0.3), 0, 0])
    mc = float(np.mean(smp @ cen >= math.cos(0.25)))
    ex = cap_mass(40.0, 0.25, 0.3)
    ok &= abs(mc - ex) < 5 * math.sqrt(ex / 400000)
    table = []
    for beta in (2.5, 4.0, 10.0, 100.0, 1e3, 1e4, 1e5):
        for bb in (2, 3, 5):
            cp = cap_mass(6 * beta, 1 / (32 * bb))
            table.append({"beta": beta, "B": bb, "x = r sqrt(6 beta)": math.sqrt(6 * beta) / (32 * bb),
                          "cap(6 beta, r)": cp, "cap^3": cp ** 3, "cap^5": cp ** 5,
                          "cap(6 beta, 5r)^3": cap_mass(6 * beta, 5 / (32 * bb)) ** 3})
    ok &= all(row["cap(6 beta, 5r)^3"] < 1e-3 for row in table if row["beta"] <= 10)   # robust to a fivefold radius
    INFO["K27_ceiling"] = table
    INFO["K27_cap_formula"] = rows
    lo, hi = 0.5, 6.0
    for _ in range(80):
        mid_ = (lo + hi) / 2
        lo, hi = (mid_, hi) if chi3_cdf(mid_) ** 5 < 0.5 else (lo, mid_)
    INFO["K27_x_needed_for_cap^5=1/2"] = lo
    # closed form: cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa)), F_3 the chi-3 distribution function
    worst = 0.0
    for kappa in np.geomspace(1.0, 1e7, 43):
        for r in (1 / 160, 1 / 96, 1 / 64, 0.05, 0.3, 1.0, 2.0):
            worst = max(worst, cap_mass(kappa, r) * (1 - 3 / (4 * kappa)) / chi3_cdf(r * math.sqrt(kappa)))
    ok &= worst <= 1 + 1e-9
    check("K27 ceiling lemma for sampled anchors: the mass of a geodesic ball of radius r under exp(kappa q.m) is "
          "largest for the ball centred at the mode and increases with kappa (quadrature; Monte Carlo cross-check); "
          "so P(cap bit = 1 | all other links) <= cap(6 beta, 1/(32B)) for every interior non-anchor link; closed "
          "form cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa)) with F_3 the chi-3 distribution function; at "
          "beta <= 10 the ceiling cap^3 stays below 10^-3 even for a five times larger radius",
          ok, "cap(6 beta, r), B = 2: %.1e (beta = 2.5), %.1e (4), %.1e (10); with a fivefold radius cap^3 is still "
          "%.1e, %.1e, %.1e; cap^5 = 1/2 needs r sqrt(6 beta) = %.2f; largest cap (1 - 3/(4 kappa))/F_3 on the grid: "
          "%.4f" % (table[0]["cap(6 beta, r)"], table[3]["cap(6 beta, r)"], table[6]["cap(6 beta, r)"],
                    table[0]["cap(6 beta, 5r)^3"], table[3]["cap(6 beta, 5r)^3"], table[6]["cap(6 beta, 5r)^3"],
                    lo, worst))
    # ---- K28: thresholds of (91.3), (91.4), (92.3)
    plaq = {2.5: 0.348, 4.0: 0.200, 10.0: 0.077}
    rows = []
    for beta, p in plaq.items():
        for bb in (2, 3):
            tt = 4 * bb * math.ceil(math.log2(beta)) + 1
            dens = 3 * (2 * tt + 1) / tt * p
            rows.append({"beta": beta, "B": bb, "D_slab/(VT) at equilibrium": dens,
                         "rhs of (91.3)": 2 / bb + C0 * bb ** 4 * dens,
                         "A_beta of (91.4)": 2 / bb + C0 * bb ** 4 * 18 * 64 / beta})
    best_b = min(range(3, 60), key=lambda b: b ** 4 / (1 - 2 / b))
    thr_913 = C0 * best_b ** 4 * 4.5 / (1 - 2 / best_b)
    thr_914 = C0 * best_b ** 4 * 18 * 64 / (1 - 2 / best_b)

    def c_sharp(b):                                                 # D coefficient of K11 with the sharp row constant
        r = 1 / (32 * b)
        cb = 1 / (4 * math.sin(math.pi / (4 * b - 2)) ** 2)
        return 1024 * b ** 2 * ((7 * r ** 2 / (4 * math.sin(r / 2) ** 2) + 48) * 4 * cb + 16)

    thr_913_sharp = min(c_sharp(b) * 4.5 / (1 - 2 / b) for b in range(3, 60))
    thr_914_sharp = min(c_sharp(b) * 12 * 17 / (1 - 2 / b) for b in range(3, 60))

    def a_packet(beta):
        bb = max(2, math.floor(beta ** 0.2 + 1e-9))
        return 2 / bb + C0 * bb ** 4 * 18 * 64 / beta

    def first_beta(cond):
        lo, hi = 1.0, 1e120
        for _ in range(400):
            mid_ = math.sqrt(lo * hi)
            lo, hi = (lo, mid_) if all(cond(mid_ * f) for f in (1, 1.5, 3, 10, 100)) else (mid_, hi)
        return hi

    thr_a = first_beta(lambda b: a_packet(b) < 1)
    thr_eps = first_beta(lambda b: a_packet(b) < b ** -0.1)
    INFO["K28_thresholds"] = {"rows": rows, "best_B": best_b, "(91.3)<1 at equilibrium needs beta >": thr_913,
                              "A_beta<1 needs beta > (any fixed B)": thr_914,
                              "A_beta<1 with sharpened constants (K7, K11, K14) needs beta >": thr_914_sharp,
                              "(91.3)<1 at equilibrium with the sharpened constant needs beta >": thr_913_sharp,
                              "A_beta<1 with B = floor(beta^(1/5)) needs beta >": thr_a,
                              "epsilon = A_beta/vartheta < 1 with vartheta = beta^(-1/10) needs beta >": thr_eps,
                              "action density needed for (91.3) < 1": (1 - 2 / best_b) / (C0 * best_b ** 4)}
    check("K28 where the bounds say something: at beta = 2.5, 4, 10 the right side of (91.3) is above 10^6; "
          "(91.3) < 1 needs D_slab/(VT) < 2.0e-9 (B = 3), i.e. beta > 2.2e9 at equilibrium; A_beta < 1 needs "
          "beta > 5.8e11; with B = floor(beta^(1/5)) it needs beta > 8e46, and epsilon = A_beta/vartheta < 1 in "
          "(92.3) needs beta > 6e93",
          min(r["rhs of (91.3)"] for r in rows) > 1e6 and best_b == 3 and 2.2e9 < thr_913 < 2.4e9
          and 5.8e11 < thr_914 < 5.9e11 and 8e46 < thr_a < 9e46 and 6e93 < thr_eps < 8e93,
          "thresholds: %.2e, %.2e, %.2e, %.2e; with the sharpened constants of K7, K11, K14: (91.3) < 1 needs "
          "beta > %.1e and A_beta < 1 needs beta > %.1e" % (thr_913, thr_914, thr_a, thr_eps, thr_913_sharp,
                                                            thr_914_sharp))


# ================================================================ F. Wilson equilibrium (orientation)

LAT = (6, 6, 6, 12)


def staple_sum(u, mu):
    """W with sum_(p containing the link) Re U_p = Re(U_mu(x) W(x)); u has shape (4, L1, L2, L3, Lt, 4)."""
    tot = np.zeros_like(u[mu])
    for nu in range(4):
        if nu == mu:
            continue
        fwd = np.roll(u[nu], -1, axis=mu)
        tot += qm(qm(fwd, qc(np.roll(u[mu], -1, axis=nu))), qc(u[nu]))
        tot += qm(qm(qc(np.roll(fwd, 1, axis=nu)), qc(np.roll(u[mu], 1, axis=nu))), np.roll(u[nu], 1, axis=nu))
    return tot


def kp_sample(alpha, rg):
    """x0 in [-1, 1] with density sqrt(1 - x0^2) exp(alpha x0) (Kennedy-Pendleton)."""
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
            v *= (np.sqrt(np.clip(1 - x0 * x0, 0, None)) / np.linalg.norm(v, axis=1))[:, None]
            new = qm(np.column_stack([x0, v]), qc(w / a[:, None]))
            u[mu][mask] = new / np.linalg.norm(new, axis=1, keepdims=True)


def plaquette(u):
    return sum((qm(u[mu], staple_sum(u, mu))[..., 0]).sum() for mu in range(4)) / (24 * np.prod(LAT))


def temporal_gauge_slab(u):
    """Spatial links of all Lt slices in the gauge where the temporal links between consecutive slices are 1
    (open slab: the last temporal link, closing the period, is not used)."""
    l1, l2, l3, lt = LAT
    om = np.zeros((l1, l2, l3, 4))
    om[..., 0] = 1.0
    out = np.empty((lt, 3, l1, l2, l3, 4))
    for t in range(lt):
        for i in range(3):
            out[t, i] = qm(qm(om, u[i][:, :, :, t]), qc(np.roll(om, -1, axis=i)))
        om = qm(om, u[3][:, :, :, t])
    return out


def sec_f():
    par = np.indices(LAT).sum(0) % 2
    rows, ok_sane, ok_ineq, ok_ceiling, ok_field, ok_rb = [], True, True, True, True, True
    free_practical = 0
    struct = {"nonanchor ok": 0, "nonanchor trials": 0, "anchor moved frames": 0, "anchor trials": 0}
    ok_g = True
    rg0 = np.random.default_rng(31)
    kk, oo = 10 ** rg0.uniform(0, 4.5, 24), rg0.uniform(0, 0.2, 24)
    vec_err = max(abs(cap_mass_vec(np.array([k_]), 1 / 64, np.array([o_]))[0] / cap_mass(k_, 1 / 64, o_) - 1)
                  for k_, o_ in zip(kk, oo))
    for beta in (2.5, 4.0, 10.0, 1e3, 1e4, 1e5, 1e6):
        rg = np.random.default_rng(int(beta * 10) + 7)
        u = np.zeros((4,) + LAT + (4,))
        u[..., 0] = 1.0
        for _ in range(150):
            sweep(u, beta, rg, par)
        acc = {}
        plq = []
        for cfg in range(4):
            for _ in range(15):
                sweep(u, beta, rg, par)
            plq.append(plaquette(u))
            x = temporal_gauge_slab(u)
            seam_mean = float(1 - np.sum(x[:-1] * x[1:], axis=-1).mean())
            hh, hsp = local_field(x)
            hn = np.linalg.norm(hh, axis=-1)
            ok_field &= hn.max() <= 6 + 1e-12
            two_p = 2 * sum(float((1 - plaq_defect(x[1:-1, d], x[1:-1, 2], AX[d], AX[2])).sum()) for d in (0, 1))
            ok_field &= abs(float(np.sum(x[1:-1, 2] * hsp)) - two_p) < 1e-8 * abs(two_p)
            for bb in (2, 3):
                o = scheme(x, bb, 1 / (32 * bb * 64))
                rr = ineq_ratios(o)
                ok_ineq &= all(v <= 1 for v in rr.values())
                na = ~o["anchor"]
                key = bb
                a = acc.setdefault(key, {"f_keep": [], "bit": [], "dens": [], "rhs": [], "seam": [],
                                         "count": 0, "pred": 0.0, "var": 0.0, "pmax": 0.0,
                                         "g3": 0, "g5": 0, "n3": 0, "n5": 0})
                gam = np.arccos(np.clip(np.sum(o["n"][1:-1] * hh, axis=-1) / hn, -1, 1))
                pc = cap_mass_vec(beta * hn, o["r"], gam)[:, na]
                bi = o["bit"][1:-1]
                g3 = bi & np.roll(bi, 1, axis=2) & np.roll(bi, -1, axis=2)
                g5 = g3[1:-1] & bi[:-2] & bi[2:]
                a["g3"] += int(g3[:, na].sum())
                a["g5"] += int(g5[:, na].sum())
                a["n3"] += g3[:, na].size
                a["n5"] += g5[:, na].size
                if beta == 1e4 and cfg == 0:
                    for trial in range(12):
                        y = x.copy()
                        site = (int(rg0.integers(1, 11)), 2, int(rg0.choice(np.flatnonzero(na if trial % 2 else ~na))),
                                int(rg0.integers(6)), int(rg0.integers(6)))
                        y[site] = q.qunit(rg0, 1)[0]
                        o2 = scheme(y, bb, 1 / (32 * bb * 64))
                        same_n = np.array_equal(o2["n"], o["n"])
                        dbit = o2["bit"] != o["bit"]
                        dbit[site[0], site[2], site[3], site[4]] = False
                        if trial % 2:           # non-anchor: no frame and no other cap bit may change
                            struct["nonanchor ok"] += int(same_n and not dbit.any())
                            struct["nonanchor trials"] += 1
                        else:                   # anchor (control): its cell moves the frames of its interval
                            struct["anchor moved frames"] += int(not same_n)
                            struct["anchor trials"] += 1
                a["count"] += int(o["bit"][1:-1][:, na].sum())
                a["pred"] += float(pc.sum())
                a["var"] += float((pc * (1 - pc)).sum())
                a["pmax"] = max(a["pmax"], float(pc.max()))
                a["f_keep"].append(o["f_keep"])
                a["bit"].append(float(o["bit"][1:-1][:, na].mean()))
                a["dens"].append(o["D_slab"] / (o["V"] * o["T"]))
                a["rhs"].append(2 / bb + C0 * bb ** 4 * (o["D_slab"] / (o["V"] * o["T"]) + o["eta"] ** 2))
                a["seam"].append(seam_mean)
        pm = float(np.mean(plq))
        weak = 1 - 3 / (4 * beta)
        ok_sane &= abs(np.linalg.norm(u, axis=-1) - 1).max() < 1e-12
        ok_sane &= (abs(pm - 0.652) < 0.012) if beta == 2.5 else (abs((1 - pm) / (1 - weak) - 1) < 0.2 if beta >= 10 else True)
        for bb in (2, 3):
            a = acc[bb]
            cp = cap_mass(6 * beta, 1 / (32 * bb))
            free = 1 - float(np.mean(a["f_keep"]))
            bitm = float(np.mean(a["bit"]))
            nslots = 4 * 216 * 10 * (1 - 1 / bb)
            ok_ceiling &= a["pmax"] <= cp * (1 + 1e-6)                      # every slot: conditional mass <= ceiling
            ok_ceiling &= free <= (1 - 1 / bb) * cp ** 3 + 1e-9
            ok_rb &= abs(a["count"] - a["pred"]) <= 6 * math.sqrt(a["var"]) + 0.02 * a["pred"] + 3
            f3, f5 = a["g3"] / a["n3"], a["g5"] / a["n5"]
            ok_g &= f3 <= cp ** 3 + 6 * math.sqrt(cp ** 3 / a["n3"]) and f5 <= cp ** 5 + 6 * math.sqrt(cp ** 5 / a["n5"])
            ok_sane &= abs(float(np.mean(a["seam"])) / (1 - pm) - 1) < 0.15
            if beta <= 10:
                free_practical += int(round(free * 4 * 216 * 10))
            rows.append({"beta": beta, "B": bb, "plaquette": pm, "f_keep": float(np.mean(a["f_keep"])),
                         "free fraction": free, "cap-positive fraction of non-anchors": bitm,
                         "cap-positive non-anchor slots (count)": a["count"],
                         "sum of conditional cap probabilities": a["pred"],
                         "mean conditional cap probability": a["pred"] / nslots,
                         "largest conditional cap probability": a["pmax"],
                         "frequency of three cap bits (v, v +- e2)": f3, "frequency of five cap bits (with t +- 1)": f5,
                         "ceiling cap(6 beta, r)": cp, "ceiling on free fraction (1-1/B) cap^3": (1 - 1 / bb) * cp ** 3,
                         "D_slab/(VT)": float(np.mean(a["dens"])), "rhs of (91.3)": float(np.mean(a["rhs"]))})
        print("beta %-8g plaquette %.6f  f_keep(B=2) %.4f  f_keep(B=3) %.4f" % (
            beta, pm, float(np.mean(acc[2]["f_keep"])), float(np.mean(acc[3]["f_keep"]))), flush=True)
    INFO["K29_K32_wilson_rows"] = rows
    r10 = [r for r in rows if r["beta"] == 10.0 and r["B"] == 2][0]
    big = {r["beta"]: r for r in rows if r["B"] == 3}
    two = {r["beta"]: r for r in rows if r["B"] == 2}
    check("K29 heat bath on a periodic 6^3 x 12 lattice, slab of T = 10 interior slices in temporal gauge "
          "(orientation data): links stay unit quaternions, plaquette 0.652 at beta = 2.5 and 1 - 3/(4 beta) within "
          "20 per cent for beta >= 10, electric seam density equal to the plaquette defect; the deterministic inequalities "
          "(91.1), (91.2), the counts and (91.3) hold on every equilibrium configuration", ok_sane and ok_ineq,
          "plaquette %.4f, %.4f, %.4f at beta = 2.5, 4, 10" % (rows[0]["plaquette"], rows[2]["plaquette"],
                                                             rows[4]["plaquette"]))
    lowb = [r for r in rows if r["beta"] <= 10]
    check("K30 conditional law of a released link at equilibrium: the local field (four spatial staples and two "
          "temporal neighbours) has norm <= 6 and reproduces the plaquette sum; for every interior non-anchor slot "
          "the conditional probability of its cap, computed from the actual field and the actual transported "
          "centre, is <= cap(6 beta, r); the sum of these probabilities agrees with the observed number of "
          "cap-positive slots (Rao-Blackwell consistency of the claimed conditional law)",
          ok_field and ok_rb and vec_err < 1e-7
          and all(r["largest conditional cap probability"] <= r["ceiling cap(6 beta, r)"] * (1 + 1e-6) for r in rows),
          "observed / predicted counts at beta = 1e3: %d / %.1f (B = 2), %d / %.1f (B = 3); at 1e4: %d / %.1f, "
          "%d / %.1f; mean conditional cap probability at beta = 2.5, 4, 10 (B = 2): %.1e, %.1e, %.1e; largest "
          "single-slot probability / ceiling at beta <= 10: %.3f; quadrature cross-check %.1e" % (
              two[1e3]["cap-positive non-anchor slots (count)"], two[1e3]["sum of conditional cap probabilities"],
              big[1e3]["cap-positive non-anchor slots (count)"], big[1e3]["sum of conditional cap probabilities"],
              two[1e4]["cap-positive non-anchor slots (count)"], two[1e4]["sum of conditional cap probabilities"],
              big[1e4]["cap-positive non-anchor slots (count)"], big[1e4]["sum of conditional cap probabilities"],
              two[2.5]["mean conditional cap probability"], two[4.0]["mean conditional cap probability"],
              two[10.0]["mean conditional cap probability"],
              max(r["largest conditional cap probability"] / r["ceiling cap(6 beta, r)"] for r in lowb), vec_err))
    check("K31 structure and product form of the ceiling lemma: replacing one non-anchor released link by a Haar "
          "value changes no frame and no other cap bit (replacing an anchor does move frames: control); the "
          "frequency of three (v, v +- e2) and of five (with t +- 1) simultaneous cap bits on non-anchor slots is "
          "below cap(6 beta, r)^3 and cap(6 beta, r)^5 at every beta",
          struct["nonanchor ok"] == struct["nonanchor trials"] == 12
          and struct["anchor moved frames"] == struct["anchor trials"] == 12 and ok_g,
          "non-anchor replacements leaving all frames and other bits unchanged: %d of %d; anchor replacements "
          "moving frames: %d of %d; three-bit frequency / cap^3 at beta = 1e3, 1e4: %.3f, %.3f (B = 2), %.3f, %.3f "
          "(B = 3)" % (struct["nonanchor ok"], struct["nonanchor trials"], struct["anchor moved frames"],
                       struct["anchor trials"],
                       two[1e3]["frequency of three cap bits (v, v +- e2)"] / two[1e3]["ceiling cap(6 beta, r)"] ** 3,
                       two[1e4]["frequency of three cap bits (v, v +- e2)"] / two[1e4]["ceiling cap(6 beta, r)"] ** 3,
                       big[1e3]["frequency of three cap bits (v, v +- e2)"] / big[1e3]["ceiling cap(6 beta, r)"] ** 3,
                       big[1e4]["frequency of three cap bits (v, v +- e2)"] / big[1e4]["ceiling cap(6 beta, r)"] ** 3))
    check("K32 retained fraction at Wilson equilibrium: at beta = 2.5, 4, 10 (B = 2, 3) no free slot occurs in "
          "any sampled configuration (f_keep = 1) while the right side of (91.3) exceeds 10^6; the measured free "
          "fraction is below the ceiling (1 - 1/B) cap(6 beta, r)^3 at every beta; deletion sets in between "
          "beta = 10^3 and 10^5 and only anchors are read at beta = 10^6",
          free_practical == 0 and ok_ceiling and min(r["rhs of (91.3)"] for r in rows if r["beta"] <= 10) > 1e6
          and big[1e6]["free fraction"] > 0.3 and big[1e3]["free fraction"] < 1e-3
          and two[1e6]["free fraction"] > 0.3 and two[1e3]["free fraction"] < 1e-3,
          "free fraction at beta = 1e3, 1e4, 1e5, 1e6: %.4f, %.4f, %.4f, %.4f (B = 2), %.4f, %.4f, %.4f, %.4f "
          "(B = 3); rhs of (91.3) at beta = 10, B = 2: %.1e, at beta = 1e6, B = 3: %.1e" % (
              two[1e3]["free fraction"], two[1e4]["free fraction"], two[1e5]["free fraction"],
              two[1e6]["free fraction"], big[1e3]["free fraction"], big[1e4]["free fraction"],
              big[1e5]["free fraction"], big[1e6]["free fraction"], r10["rhs of (91.3)"],
              big[1e6]["rhs of (91.3)"]))


SECTIONS = (("A", sec_a), ("B", sec_b), ("C", sec_c), ("D", sec_d), ("E", sec_e), ("F", sec_f))


def main():
    global rng
    want = set(sys.argv[1:])
    for i, (name, fn) in enumerate(SECTIONS):
        if not want or name in want:
            rng = np.random.default_rng(909192 + i)                 # each section has its own fixed stream
            fn()
    return q.finish("check_col90_92.py", "Finite checks of the displayed statements of COL-90-92 and of the "
                    "baseline, ceiling and sharpened-constant remarks of the audit: quadrature, exact finite "
                    "reversible chains, quaternion lattice geometry, numerical Hessians, exhaustive enumeration of "
                    "a discrete analogue, and a short heat-bath run (orientation only). Not a proof of any mass gap.")


if __name__ == "__main__":
    sys.exit(main())
