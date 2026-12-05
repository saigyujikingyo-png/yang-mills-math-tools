#!/usr/bin/env python3
"""check_gccr.py -- independent attempt to falsify the GCCR statements COL-66 ... COL-80 and the partner
response (PR #1, gccr-response-2026-12-05) on exact finite models and by direct recomputation.

Written from the statements only (AUDIT-GCCR.md lists them); it shares no code with the packets' check.mjs /
check.py.  Every test either enumerates a finite model exactly (floating point linear algebra, tolerance 1e-9)
or recomputes a quoted constant.  Nothing here is a Wilson simulation and nothing here proves a mass gap.

Run:  python3 -B check_gccr.py          (a few seconds; exit status 1 if any check fails)
Output: check_gccr.json next to this file and a table on stdout.
"""
import itertools
import json
import math
import os
import sys

import numpy as np
from scipy import integrate, special

TOL = 1e-9
RNG = np.random.default_rng(20261205)
CHECKS = []
INFO = {}


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": str(detail)})
    print("%-4s %s%s" % ("PASS" if ok else "FAIL", name, ("   [" + str(detail) + "]") if detail else ""))


# ----------------------------------------------------------------------------- helpers
def sym_eigmax(a):
    return float(np.linalg.eigvalsh((a + a.T) / 2)[-1])


def max_correlation(joint):
    """Maximal correlation of a finite joint law (matrix of probabilities)."""
    px, py = joint.sum(1), joint.sum(0)
    keep_x, keep_y = px > 0, py > 0
    j = joint[np.ix_(keep_x, keep_y)]
    b = j / np.sqrt(np.outer(px[keep_x], py[keep_y]))
    s = np.linalg.svd(b, compute_uv=False)
    return float(s[1]) if len(s) > 1 else 0.0


def log_cross_ratio_diameter(kern):
    """sup over x,x',y,y' of log [k(x,y) k(x',y') / (k(x,y') k(x',y))] for a positive matrix."""
    lk = np.log(kern)
    best = 0.0
    for x in range(kern.shape[0]):
        d = lk[x][None, :] - lk                       # rows x minus rows x'
        best = max(best, float((d.max(1) - d.min(1)).max()))
    return best


def perron(t):
    w, v = np.linalg.eigh((t + t.T) / 2)
    psi = np.abs(v[:, -1])
    return float(w[-1]), psi / np.linalg.norm(psi)


def random_transfer(m, beta, dim=3):
    """T = M K M with K_xy = exp(beta s_x . s_y) (positive semidefinite, positive entries), M positive diagonal."""
    s = RNG.normal(size=(m, dim))
    s /= np.linalg.norm(s, axis=1)[:, None]
    k = np.exp(beta * s @ s.T)
    mm = np.exp(-RNG.uniform(0, 1.5, size=m))
    return mm[:, None] * k * mm[None, :]


# ----------------------------------------------------------------------------- T1 channel lemma (COL-66)
def t1_channel():
    worst = -1.0
    for _ in range(4000):
        n, m = RNG.integers(2, 6), RNG.integers(2, 6)
        kern = np.exp(RNG.uniform(0.2, 3.0) * RNG.normal(size=(n, m)))
        mu, nu = RNG.dirichlet(np.ones(n)), RNG.dirichlet(np.ones(m))
        joint = mu[:, None] * kern * nu[None, :]
        joint /= joint.sum()
        delta = log_cross_ratio_diameter(kern)
        worst = max(worst, max_correlation(joint) - math.tanh(delta / 4))
    check("T1a channel lemma: maximal correlation <= tanh(Delta/4) (4000 random positive kernels)", worst <= TOL,
          "max excess %.3e" % worst)
    # sharpness: symmetric 2x2
    ok = True
    for r in (1.5, 3.0, 20.0):
        joint = np.array([[r, 1.0], [1.0, r]])
        joint /= joint.sum()
        ok &= abs(max_correlation(joint) - math.tanh(2 * math.log(r) / 4)) < 1e-12
    check("T1b channel lemma is attained by the symmetric two-point kernel", ok)
    # the free electric kernel exp(beta x.y) on S^3: exact second eigenvalue ratio I_2/I_1 versus tanh(beta)
    rows = []
    for beta in (1.0, 2.299188, 4.0, 8.0, 16.0):
        exact = special.ive(2, beta) / special.ive(1, beta)
        rows.append({"beta": beta, "I2/I1": exact, "tanh(beta)": math.tanh(beta),
                     "1-I2/I1": 1 - exact, "1-tanh": 1 - math.tanh(beta)})
    INFO["free_link_kernel"] = rows
    check("T1c free link kernel: exact spectral ratio I_2/I_1 <= tanh(beta), and 1 - I_2/I_1 = 3/(2 beta) - 3/(8 beta^2)"
          " up to beta^-3 for beta >= 2", all(r["I2/I1"] <= r["tanh(beta)"] for r in rows) and
          all(abs(1 - r["I2/I1"] - (1.5 / r["beta"] - 0.375 / r["beta"] ** 2)) <= r["beta"] ** -3
              for r in rows if r["beta"] >= 2),
          "; ".join("b=%g: %.6f vs %.6f" % (r["beta"], r["I2/I1"], r["tanh(beta)"]) for r in rows))
    # antipodal two-point unary tilt attains tanh(beta): the bound cannot be improved for arbitrary unary factors
    ok = True
    for beta in (0.5, 2.0, 5.0):
        joint = np.array([[math.exp(beta), math.exp(-beta)], [math.exp(-beta), math.exp(beta)]])
        joint /= joint.sum()
        ok &= abs(max_correlation(joint) - math.tanh(beta)) < 1e-12
    check("T1d with unary factors supported on an antipodal pair the link kernel attains tanh(beta) exactly", ok)


# ----------------------------------------------------------------------------- T2 orbit-cell omission (66.1), (66.2)
def t2_cells():
    worst_662, worst_661, worst_lemma, n_inst = -1.0, -1.0, -1.0, 0
    for _ in range(400):
        m = int(RNG.integers(4, 9))
        t = random_transfer(m, RNG.uniform(0.3, 3.0))
        lam, psi = perron(t)
        p = (t * psi[None, :]) / (lam * psi[:, None])            # Markov, reversible w.r.t. pi = psi^2
        pi = psi ** 2
        cells = RNG.integers(0, max(2, m // 2), size=m)
        labels = np.unique(cells)
        d = np.sqrt(pi)
        ps = d[:, None] * p / d[None, :]                          # symmetric representative on l^2
        e = np.zeros((m, m))
        theta_true, theta_cr = 0.0, 0.0
        for c in labels:
            idx = np.where(cells == c)[0]
            v = np.zeros(m)
            v[idx] = d[idx]
            v /= np.linalg.norm(v)
            e += np.outer(v, v)
            if len(idx) > 1:
                joint = pi[idx][:, None] * p[idx]                 # law of (X_0, X_1) restricted to the cell
                theta_true = max(theta_true, max_correlation(joint / joint.sum()))
                theta_cr = max(theta_cr, math.tanh(log_cross_ratio_diameter(t[idx]) / 4))
        o = np.eye(m) - e
        n_inst += 1
        worst_lemma = max(worst_lemma, theta_true - theta_cr)
        worst_662 = max(worst_662, np.linalg.norm(ps @ o, 2) - theta_true)
        if theta_true < 1 - 1e-6:
            worst_661 = max(worst_661, sym_eigmax(o - (np.eye(m) - ps @ ps) / (1 - theta_true ** 2)))
    check("T2a (66.2) ||P O|| <= theta with theta the within-cell maximal correlation (%d exact models)" % n_inst,
          worst_662 <= TOL, "max excess %.3e" % worst_662)
    check("T2b (66.1) O <= (1-theta^2)^-1 (I-P^2)", worst_661 <= TOL, "max excess %.3e" % worst_661)
    check("T2c within-cell maximal correlation <= tanh(cell cross-ratio diameter / 4)", worst_lemma <= TOL,
          "max excess %.3e" % worst_lemma)


# ----------------------------------------------------------------------------- T3 Schur complement (67.1)-(67.3)
def t3_schur():
    worst_equiv, worst_tail, worst_ret, n_inst = 0, -1.0, -1.0, 0
    for _ in range(600):
        n, r = int(RNG.integers(4, 10)), int(RNG.integers(1, 4))
        g = RNG.normal(size=(n, n))
        p = g @ g.T
        p /= np.linalg.eigvalsh(p)[-1] * RNG.uniform(1.0, 1.6)     # 0 <= P < 1
        q, _ = np.linalg.qr(RNG.normal(size=(n, n)))
        j, jo = q[:, :r], q[:, r:]                                  # retained isometry and a basis of the omitted space
        k1, a, f = j.T @ p @ j, jo.T @ p @ jo, jo.T @ p @ j
        theta = float(np.linalg.eigvalsh(a)[-1])
        top = float(np.linalg.eigvalsh(p)[-1])
        for zeta in (theta + 0.3 * (1 - theta), theta + 0.7 * (1 - theta), 0.5 * (theta + top), top + 1e-3):
            if zeta <= theta + 1e-6:
                continue
            s = zeta * np.eye(r) - k1 - f.T @ np.linalg.solve(zeta * np.eye(n - r) - a, f)
            smin = float(np.linalg.eigvalsh((s + s.T) / 2)[0])
            if abs(smin) > 1e-7 and abs(zeta - top) > 1e-7:
                worst_equiv += int((smin >= 0) != (top <= zeta))
            b2 = f.T @ f
            for nn in (1, 2, 5):
                sn = zeta * np.eye(r) - k1 - sum(zeta ** (-1 - mm) * f.T @ np.linalg.matrix_power(a, mm) @ f
                                                 for mm in range(nn))
                diff = sn - s
                worst_tail = max(worst_tail, -float(np.linalg.eigvalsh((diff + diff.T) / 2)[0]),
                                 sym_eigmax(diff - (theta / zeta) ** nn / (zeta - theta) * b2))
        # first-return expansion K_n = sum_{j=1}^n B_j K_{n-j}
        kk = [np.eye(r)] + [j.T @ np.linalg.matrix_power(p, i) @ j for i in range(1, 7)]
        bb = [None, k1] + [f.T @ np.linalg.matrix_power(a, i - 2) @ f for i in range(2, 7)]
        for nn in range(1, 7):
            worst_ret = max(worst_ret, float(np.abs(kk[nn] - sum(bb[i] @ kk[nn - i] for i in range(1, nn + 1))).max()))
        n_inst += 1
    check("T3a (67.2) P <= zeta  iff  S(zeta) >= 0 (%d random instances, 4 values of zeta)" % n_inst, worst_equiv == 0,
          "%d disagreements" % worst_equiv)
    check("T3b (67.3) 0 <= S_N - S(zeta) <= (theta/zeta)^N/(zeta-theta) B_2", worst_tail <= 1e-8,
          "max excess %.3e" % worst_tail)
    check("T3c first-return expansion K_n = sum_j B_j K_(n-j), B_2 = K_2 - K_1^2", worst_ret <= 1e-9,
          "max deviation %.3e" % worst_ret)


# ----------------------------------------------------------------------------- T5 two-projection lemma (69.1)
def random_projection(n, k):
    q, _ = np.linalg.qr(RNG.normal(size=(n, k)))
    return q @ q.T


def t5_two_projections():
    worst_sharp, best_ratio, worst_packet = -1.0, 0.0, -1.0
    for _ in range(3000):
        n = int(RNG.integers(3, 9))
        ki, kj, kc, kk = (int(RNG.integers(1, 3)) for _ in range(4))
        if ki + kj + kc + kk > n + 2:
            continue
        # common range C, generic parts U and V at controlled angles, common kernel = the rest
        basis, _ = np.linalg.qr(RNG.normal(size=(n, n)))
        c = basis[:, :min(kc, n - 2)] if RNG.random() < 0.5 else basis[:, :0]
        rest = basis[:, c.shape[1]:]
        k = min(ki, kj, rest.shape[1] // 2)
        if k == 0:
            continue
        u = rest[:, :k]
        ang = RNG.uniform(0.05, 1.5, size=k)
        v = rest[:, :k] * np.cos(ang) + rest[:, k:2 * k] * np.sin(ang)
        qi = c @ c.T + u @ u.T
        qj = c @ c.T + v @ v.T
        rho = float(np.cos(ang).max())
        hi, hj = np.eye(n) - qi, np.eye(n) - qj
        for _ in range(40):
            f = RNG.normal(size=n)
            lhs = np.linalg.norm(hi @ qj @ f)
            a, b = np.linalg.norm(hi @ f), np.linalg.norm(hj @ f)
            worst_sharp = max(worst_sharp, lhs - a - rho * b)
            worst_packet = max(worst_packet, lhs - a - 2 * rho * b)
        # extremal vector: f in U along the smallest principal angle
        f = u[:, int(np.argmax(np.cos(ang)))]
        b = np.linalg.norm(hj @ f)
        best_ratio = max(best_ratio, (np.linalg.norm(hi @ qj @ f) - np.linalg.norm(hi @ f)) / b / rho)
    check("T5a (69.1) holds with the sharp constant rho: ||h_i Q_j f|| <= ||h_i f|| + rho ||h_j f||  (any rho < 1)",
          worst_sharp <= TOL, "max excess %.3e" % worst_sharp)
    check("T5b (69.1) as stated (constant 2 rho) holds a fortiori", worst_packet <= TOL)
    check("T5c the constant rho in (69.1) is attained", abs(best_ratio - 1) < 1e-9, "best ratio/rho = %.12f" % best_ratio)


# ----------------------------------------------------------------------------- T6 weighted scan (69.2)
def t6_scan():
    worst_sharp, worst_packet, n_inst = -1.0, -1.0, 0
    for _ in range(250):
        sizes = [int(RNG.integers(2, 4)) for _ in range(int(RNG.integers(2, 5)))]
        states = list(itertools.product(*[range(s) for s in sizes]))
        nst = len(states)
        if nst > 81:
            continue
        # positive density with pair interactions of random strength
        logw = np.zeros(nst)
        for a in range(len(sizes)):
            for b in range(a + 1, len(sizes)):
                jab = RNG.normal(size=(sizes[a], sizes[b])) * RNG.uniform(0.0, 1.2)
                logw += np.array([jab[s[a], s[b]] for s in states])
        mu = np.exp(logw)
        mu /= mu.sum()
        d = np.sqrt(mu)

        def cond_exp(coords):
            """orthogonal projection (on l^2 after the unitary f -> sqrt(mu) f) integrating out `coords`."""
            key = {}
            for idx, s in enumerate(states):
                key.setdefault(tuple(x for i, x in enumerate(s) if i not in coords), []).append(idx)
            pr = np.zeros((nst, nst))
            for idx in key.values():
                vv = np.zeros(nst)
                vv[idx] = d[idx]
                vv /= np.linalg.norm(vv)
                pr += np.outer(vv, vv)
            return pr

        qs = [cond_exp({i}) for i in range(len(sizes))]
        one = d / np.linalg.norm(d)
        cen = np.eye(nst) - np.outer(one, one)
        nq = len(qs)
        w = np.zeros((nq, nq))
        for a in range(nq):
            for b in range(a + 1, nq):
                w[a, b] = w[b, a] = np.linalg.norm(qs[a] @ qs[b] - cond_exp({a, b}), 2)
        haux = sum(np.eye(nst) - q for q in qs)
        ev = np.linalg.eigvalsh(cen @ haux @ cen)
        gamma = float(np.sort(ev)[1])                                # smallest eigenvalue on the centered space
        order = RNG.permutation(nq)
        qcal = np.eye(nst)
        for i in order:
            qcal = qs[i] @ qcal
        top = sym_eigmax(cen @ qcal.T @ qcal @ cen)                  # sup ||Qcal f||^2 / ||f||^2, f centered
        wn = np.linalg.norm(w, 2)
        if wn < 1e-12:
            continue
        worst_sharp = max(worst_sharp, top - wn ** 2 / (gamma + wn ** 2))
        worst_packet = max(worst_packet, top - (2 * wn) ** 2 / (gamma + (2 * wn) ** 2))
        n_inst += 1
    check("T6a (69.2) with W_ij = rho_ij: centered spectrum of Qcal*Qcal <= ||W||^2/(gamma+||W||^2) (%d exact models)"
          % n_inst, worst_sharp <= TOL, "max excess %.3e" % worst_sharp)
    check("T6b (69.2) as stated (W_ij = 2 rho_ij)", worst_packet <= TOL, "max excess %.3e" % worst_packet)


# ----------------------------------------------------------------------------- T7 path labels with pins (72.1)
def t7_pins():
    worst_sym, worst_asym, asym_needs_two, n_inst = -1.0, -1.0, 0.0, 0
    for trial in range(120):
        m = 3
        n = int(RNG.choice([4, 5, 6]))
        t = random_transfer(m, RNG.uniform(0.3, 2.5), dim=2)
        lam, psi = perron(t)
        pi = psi ** 2
        p = (t * psi[None, :]) / (lam * psi[:, None])
        cell = RNG.integers(0, 2, size=m)                           # one partition, used at all labelled times
        symmetric = trial % 2 == 0
        if symmetric:
            pins = {tt for tt in range(2, n - 1) if RNG.random() < 0.5}
            pins |= {n - tt for tt in pins}
        else:
            pins = {tt for tt in range(2, n - 1) if RNG.random() < 0.5}
        paths = list(itertools.product(range(m), repeat=n + 1))
        prob = np.array([pi[x[0]] * np.prod([p[x[i], x[i + 1]] for i in range(n)]) for x in paths])
        lab = {}
        for idx, x in enumerate(paths):
            b = (cell[x[0]], cell[x[n]]) + tuple(cell[x[tt]] for tt in sorted(pins))
            lab.setdefault(b, []).append(idx)
        rho_max = 0.0
        qmat, pb = [], []
        for b, idx in lab.items():
            joint = np.zeros((m, m))
            for i in idx:
                joint[paths[i][1], paths[i][n - 1]] += prob[i]
            pb.append(joint.sum())
            qmat.append(joint.sum(1) / joint.sum())
            rho_max = max(rho_max, max_correlation(joint / joint.sum()))
        qmat, pb = np.array(qmat), np.array(pb)
        d = np.sqrt(pi)
        qs = np.sqrt(pb)[:, None] * qmat / d[None, :]               # Q as a map l^2(pi) -> l^2(law of B)
        ps = d[:, None] * np.linalg.matrix_power(p, n - 2) / d[None, :]
        cen = np.eye(m) - np.outer(d, d)
        lhs = cen @ (np.eye(m) - qs.T @ qs) @ cen
        rhs = cen @ (np.eye(m) - ps) @ cen
        if rho_max > 1 - 1e-7:
            continue
        n_inst += 1
        if symmetric:
            worst_sym = max(worst_sym, sym_eigmax(lhs - rhs / (1 - rho_max)))
        else:
            worst_asym = max(worst_asym, sym_eigmax(lhs - 2 * rhs / (1 - rho_max)))
            asym_needs_two = max(asym_needs_two, sym_eigmax(lhs - rhs / (1 - rho_max)))
    check("T7a (72.1) core: reversal-symmetric labels give I - Q*Q <= (1-rho_max)^-1 (I - P^(n-2)) (%d exact path models)"
          % n_inst, worst_sym <= 1e-9, "max excess %.3e" % worst_sym)
    check("T7b without reversal symmetry the same holds with the extra factor 2", worst_asym <= 1e-9,
          "max excess %.3e; excess without the factor 2: %.3e" % (worst_asym, asym_needs_two))
    # the carrier kernel: L(x,y) = sum_{u,v} exp(beta s_x.s_u) W(u,v) exp(beta s_v.s_y), W arbitrary nonnegative
    worst = -1.0
    for _ in range(2000):
        k, beta = int(RNG.integers(3, 8)), RNG.uniform(0.2, 3.0)
        s = RNG.normal(size=(k, 4))
        s /= np.linalg.norm(s, axis=1)[:, None]
        e = np.exp(beta * s @ s.T)
        w = RNG.exponential(size=(k, k)) * (RNG.random((k, k)) < 0.7) + 1e-12
        kern = e @ w @ e.T
        worst = max(worst, log_cross_ratio_diameter(kern) - 4 * beta)
        mu = RNG.dirichlet(np.ones(k))
        joint = mu[:, None] * kern * RNG.dirichlet(np.ones(k))[None, :]
        worst = max(worst, max_correlation(joint / joint.sum()) - math.tanh(beta))
    check("T7c carrier kernels through arbitrary nonnegative internal weights: cross-ratio <= 4 beta, correlation <= tanh(beta)",
          worst <= TOL, "max excess %.3e" % worst)
    # constants and forecasts quoted in COL-72
    c2 = math.exp(0.5) * 2
    k23 = math.ceil(math.log(2) / -math.log(math.tanh(2.299188)))
    k8 = math.ceil(math.log(2) / -math.log(math.tanh(8.0)))
    mesh = 1 / (48 * 2.299188 * 192 * 149)
    reads = (192 - 32) * 147 + (32 - 8) * (148 // 4 - 1) + 2 * 192
    check("T7d COL-72 constants: 2 e^(1/2) < 10/3, k(2.299188)=35, k(8)=3079692, mesh 3.1674e-7, 24768 of 28608 reads",
          c2 < 10 / 3 and k23 == 35 and k8 == 3079692 and abs(mesh - 3.1674e-7) < 1e-10 and reads == 24768
          and 192 * 149 == 28608, "2e^0.5=%.6f k=%d,%d mesh=%.5e reads=%d" % (c2, k23, k8, mesh, reads))


# ----------------------------------------------------------------------------- T8 hybrid (73.1)
def t8_hybrid():
    worst, worst_662 = -1.0, -1.0
    for _ in range(600):
        n = int(RNG.integers(5, 11))
        g = RNG.normal(size=(n, n))
        p = g @ g.T
        p /= np.linalg.eigvalsh(p)[-1] * RNG.uniform(1.0, 1.4)
        ohi = random_projection(n, int(RNG.integers(1, 3)))
        ehi = np.eye(n) - ohi
        kappa = np.linalg.norm(p @ ohi, 2)
        r = int(RNG.integers(1, n - 1))
        qm = RNG.normal(size=(r, n))
        qm /= np.linalg.norm(qm, 2) * RNG.uniform(1.0, 1.5)        # contraction Q
        loss = np.eye(n) - qm.T @ qm
        gap = np.eye(n) - p
        ck = float(np.max(np.linalg.eigvals(np.linalg.solve(gap, loss)).real))  # smallest C with loss <= C gap
        tau = float(RNG.choice([0.0, 0.2, 0.5]))
        w, v = np.linalg.eigh(qm.T @ qm)
        sel = (w >= tau) if tau > 0 else (w > 1e-10)
        etau = v[:, sel] @ v[:, sel].T
        gen = ehi @ etau
        b = RNG.normal(size=(n, 1))
        basis = np.linalg.svd(np.hstack([gen, b]), full_matrices=False)
        rr = basis[0][:, basis[1] > 1e-10]
        o_r = np.eye(n) - rr @ rr.T
        worst = max(worst, np.linalg.norm(p @ o_r, 2) - math.sqrt(kappa ** 2 + 1 - (1 - tau) / ck))
        otau = np.eye(n) - etau
        worst_662 = max(worst_662, np.linalg.norm(p @ otau, 2) ** 2 - (1 - (1 - tau) / ck))
    check("T8a ||P O_tau||^2 <= 1 - (1-tau)/C for the spectral cutoff of Q*Q (random instances)", worst_662 <= 1e-9,
          "max excess %.3e" % worst_662)
    check("T8b (73.1) ||P O_R|| <= sqrt(kappa^2 + 1 - (1-tau)/C) with the cross term kept", worst <= 1e-9,
          "max excess %.3e" % worst)


# ----------------------------------------------------------------------------- T10 quoted constants
def t10_constants():
    c = 11 / (3 * math.pi ** 2)
    check("T10a SU(2) one-loop slope c = 11/(3 pi^2) = 0.3715 < 1/2; SU(3) slope 33/(4 pi^2) = 0.836 > 1/2",
          abs(c - 0.37152) < 1e-4 and 33 / (4 * math.pi ** 2) > 0.5, "c=%.5f, SU(3) %.4f" % (c, 33 / (4 * math.pi ** 2)))

    def rmin(beta):
        r = 1
        lt = math.log(math.tanh(beta))
        return max(1, math.ceil(1 + (math.log(1 / (4 * beta))) / lt)) if 4 * beta > 1 else r

    r23, r8 = rmin(2.299188), rmin(8.0)
    ok = (4 * 2.299188 * math.tanh(2.299188) ** (r23 - 1) <= 1 < 4 * 2.299188 * math.tanh(2.299188) ** (r23 - 2))
    check("T10b COL-70 forecasts: R_min(2.299188) = 112, s = 409 R = 45808, R_min(8) = 15398458",
          r23 == 112 and 409 * r23 == 45808 and r8 == 15398458 and ok, "R=%d, %d" % (r23, r8))
    t6 = math.cosh(6 * math.acosh(1 + 1 / 32))
    check("T10c Chebyshev T_6(1+1/32) >= 2.125 and 4 e^(1/4) <= 16/3, sqrt(1-3/16) = sqrt(13)/4",
          t6 >= 2.125 and 4 * math.exp(0.25) <= 16 / 3 and abs(math.sqrt(1 - 3 / 16) - math.sqrt(13) / 4) < 1e-15,
          "T_6=%.5f, 4e^0.25=%.5f" % (t6, 4 * math.exp(0.25)))
    ok = True
    for beta in (1.0, 2.3, 8.0, 50.0):
        for tt in (10, 1000, 10 ** 6):
            eta = min(1.0, 1 / (56 * beta * math.sqrt(tt + 1)))
            ok &= 7 * beta * eta * math.sqrt(tt) + 3.5 * beta * eta ** 2 <= 3 / 16
    check("T10d COL-70 mesh: 7 beta eta sqrt(T) + (7/2) beta eta^2 <= 3/16 for eta = 1/(56 beta sqrt(T+1))", ok)
    cd = 2 * math.cosh(0.5) ** 2
    check("T10e COL-66 constants at beta*delta = 1: C_delta = 2.543080..., theta = 0.46211715...",
          abs(cd - 2.5430806348) < 1e-9 and abs(math.tanh(0.5) - 0.4621171573) < 1e-9, "%.10f %.10f" % (cd, math.tanh(0.5)))
    eps = [96 * math.e ** 3 * b ** 1.5 * math.tanh(b) ** (ll - 1) for b, ll in ((2.3, 2000), (4.0, 10 ** 5))]
    check("T10f (74.1) is informative only for L >> e^(2 beta): epsilon(2.3, 2000) and epsilon(4, 1e5) below 1e-10",
          all(e < 1e-10 for e in eps), "%.2e %.2e" % tuple(eps))


# ----------------------------------------------------------------------------- T11 partner response (PR #1)
def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])


def qrand(scale=None):
    if scale is None:
        v = RNG.normal(size=4)
    else:
        v = np.array([1.0, 0, 0, 0]) + scale * RNG.normal(size=4)
    return v / np.linalg.norm(v)


def t11_partner():
    w1 = w2 = 0.0
    for _ in range(5000):
        u, v = qrand(), qrand()
        comm = qmul(qmul(u, v), qmul(qinv(u), qinv(v)))
        cr = np.cross(u[1:], v[1:])
        w1 = max(w1, abs(1 - comm[0] - 2 * cr @ cr))
        f1, f2, f12 = u[0], v[0], qmul(u, v)[0]
        w2 = max(w2, abs(f1 ** 2 + f2 ** 2 + f12 ** 2 - 2 * f1 * f2 * f12 - (1 - cr @ cr)),
                 max(0.0, (1 - cr @ cr) / 2 - (f1 ** 2 + f2 ** 2 + f12 ** 2)))
    check("T11a quaternion identities: 1-Re[U,V] = 2|u x v|^2; f1^2+f2^2+f12^2-2 f1 f2 f12 = 1-|u x v|^2; sum of squares >= half",
          w1 < 1e-12 and w2 < 1e-12, "%.1e %.1e" % (w1, w2))
    # plaquette swapping on a periodic L x L plane: |H1 H2 - H2 H1| <= sum_p |U_p - 1|
    worst = -1.0
    for _ in range(300):
        ll = int(RNG.integers(2, 5))
        sc = RNG.choice([None, 0.3, 0.05])
        ux = [[qrand(sc) for _ in range(ll)] for _ in range(ll)]     # link in direction 1 at (i, j)
        uy = [[qrand(sc) for _ in range(ll)] for _ in range(ll)]     # link in direction 2 at (i, j)
        h1 = np.array([1.0, 0, 0, 0])
        h2 = np.array([1.0, 0, 0, 0])
        for i in range(ll):
            h1 = qmul(h1, ux[i][0])
            h2 = qmul(h2, uy[0][i])
        plaq = 0.0
        for i in range(ll):
            for j in range(ll):
                up = qmul(qmul(ux[i][j], uy[(i + 1) % ll][j]), qmul(qinv(ux[i][(j + 1) % ll]), qinv(uy[i][j])))
                plaq += np.linalg.norm(up - np.array([1.0, 0, 0, 0]))
        worst = max(worst, np.linalg.norm(qmul(h1, h2) - qmul(h2, h1)) - plaq)
    check("T11b winding commutator: |H1 H2 - H2 H1| <= sum of |U_p - 1| over the L^2 plaquettes of the plane (300 random planes)",
          worst <= 1e-10, "max excess %.3e" % worst)
    # one-link normaliser and cap measure
    ok = True
    for beta in (1.0, 2.0, 5.0, 20.0, 200.0):
        a = integrate.quad(lambda q0: 2 / math.pi * math.sqrt(1 - q0 * q0) * math.exp(beta * (q0 - 1)), -1, 1,
                           points=[1 - 10 / beta] if beta > 10 else None, limit=400)[0]
        ok &= math.exp(-0.5) * beta ** -1.5 / 48 <= a <= math.sqrt(2 / math.pi) * beta ** -1.5
        r = beta ** -0.5
        psi = 2 * math.asin(r / 2)
        cap = (2 / math.pi) * (psi / 2 - math.sin(2 * psi) / 4)
        ok &= cap >= r ** 3 / 48
    a0 = 10 + math.log(48)
    check("T11c a_beta in [e^(-1/2) beta^(-3/2)/48, sqrt(2/pi) beta^(-3/2)], cap(r) >= r^3/48, A_0 = 10+log 48 < 14, "
          "(1+2 A_0 N)/N <= 29 for N >= 192, 4(A_0+6) <= 80", ok and a0 < 14 and (1 + 2 * a0 * 192) / 192 <= 29
          and 4 * (a0 + 6) <= 80, "A_0=%.4f" % a0)


# ----------------------------------------------------------------------------- T12  COL-75 ... COL-80
def log_a(d, k, h, terms=600):
    """log of (75.1):  a_(d,k)(h) = sum_m h^(r+2m) / (2^m m! D_(d-k+m)),  r = d-2k,  D_j = 2^j (j+1)!."""
    r = d - 2 * k
    m = np.arange(terms)
    j = d - k + m
    lg = (r + 2 * m) * math.log(h) - m * math.log(2) - special.gammaln(m + 1) - j * math.log(2) - special.gammaln(j + 2)
    top = float(lg.max())
    return top + math.log(float(np.exp(lg - top).sum()))


def kill_prob(h, d):
    return h * h / (h * h + 4 * (d - 1) * (4 + 2 * d + h))


def partial_matchings(stubs):
    if not stubs:
        yield ()
        return
    first, rest = stubs[0], stubs[1:]
    for pm in partial_matchings(rest):
        yield pm
    for i, other in enumerate(rest):
        for pm in partial_matchings(rest[:i] + rest[i + 1:]):
            yield ((first, other),) + pm


def split_map_brute_force(nv, edges, h):
    """Exact test of the split-map lemma behind (76.2) on a small multigraph.

    edges: list of (u, v, multiplicity).  The untwisted matching law has weight prod_v a_(d_v,k_v)(h) 4^(cycles).
    For every vertex v, every stub s at v and EVERY configuration of the other vertices, the conditional
    probability that s is unmatched must be >= p(h, d_v).  Returns the smallest ratio probability / p."""
    stubs = [[] for _ in range(nv)]                   # half-edges at each vertex
    strands, hid = [], 0
    for (u, v, mult) in edges:
        for _ in range(mult):
            stubs[u].append(hid)
            stubs[v].append(hid + 1)
            strands.append((hid, hid + 1))
            hid += 2
    matchings = [list(partial_matchings(tuple(s))) for s in stubs]
    la = [{k: log_a(len(stubs[v]), k, h) for k in range(len(stubs[v]) // 2 + 1)} for v in range(nv)]

    def weight(config):
        parent = list(range(hid))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        matched = [False] * hid
        for a, b in strands:
            parent[find(a)] = find(b)
        for pm in config:
            for a, b in pm:
                matched[a] = matched[b] = True
                parent[find(a)] = find(b)
        open_comp = {find(x) for x in range(hid) if not matched[x]}
        cycles = len({find(x) for x in range(hid)} - open_comp)
        return math.exp(sum(la[v][len(pm)] for v, pm in enumerate(config))) * 4.0 ** cycles

    worst = float("inf")
    for v in range(nv):
        d = len(stubs[v])
        others = [matchings[u] if u != v else [None] for u in range(nv)]
        for eta in itertools.product(*others):
            ws = []
            for pm in matchings[v]:
                cfg = tuple(pm if u == v else eta[u] for u in range(nv))
                ws.append((pm, weight(cfg)))
            tot = sum(w for _, w in ws)
            for s in stubs[v]:
                unmatched = sum(w for pm, w in ws if all(s not in pair for pair in pm))
                worst = min(worst, (unmatched / tot) / kill_prob(h, d))
    return worst


def t12_ribbon_and_weak_field():
    # (a) spherical moments on S^3 and D_j
    ok = True
    for j in range(0, 9):
        dj = 1.0
        for i in range(j):
            dj *= 4 + 2 * i
        ok &= abs(dj - 2.0 ** j * math.factorial(j + 1)) < 1e-9 * dj
        mom = integrate.quad(lambda x: x ** (2 * j) * (2 / math.pi) * math.sqrt(max(0.0, 1 - x * x)), -1, 1,
                             epsabs=1e-13, epsrel=1e-13)[0]
        dfact = float(np.prod(np.arange(2 * j - 1, 0, -2))) if j else 1.0
        ok &= abs(mom - dfact / dj) < 1e-10
    check("T12a S^3 moments: E (q^0)^(2j) = (2j-1)!!/D_j with D_j = 4*6*...*(2j+2) = 2^j (j+1)!  (j <= 8)", ok)

    # (b) one-vertex identity behind (75.1): integrals against exp(h q^0) equal sums over partial matchings
    worst = 0.0
    dens = lambda x: (2 / math.pi) * math.sqrt(max(0.0, 1 - x * x))
    for h in (0.3, 2.0, 6.0):
        for d in range(1, 8):
            lhs = integrate.quad(lambda x: x ** d * math.exp(h * x) * dens(x), -1, 1, epsabs=1e-13, epsrel=1e-13)[0]
            rhs = sum(math.factorial(d) / (2 ** k * math.factorial(k) * math.factorial(d - 2 * k))
                      * math.exp(log_a(d, k, h)) for k in range(d // 2 + 1))
            worst = max(worst, abs(lhs - rhs) / abs(lhs))
            if d >= 2:                                   # two stubs carry the colour index 1, the rest index 0
                lhs = integrate.quad(lambda x: (1 - x * x) / 3 * x ** (d - 2) * math.exp(h * x) * dens(x), -1, 1,
                                     epsabs=1e-13, epsrel=1e-13)[0]
                n = d - 2
                rhs = sum(math.factorial(n) / (2 ** k * math.factorial(k) * math.factorial(n - 2 * k))
                          * math.exp(log_a(d, k + 1, h)) for k in range(n // 2 + 1))
                worst = max(worst, abs(lhs - rhs) / abs(lhs))
    check("T12b (75.1): vertex integrals of q^(i1)...q^(id) exp(h q^0) equal the partial-matching sums with "
          "coefficients a_(d,k)(h)  (d <= 7, two colour patterns, three fields)", worst < 1e-9,
          "max relative deviation %.1e" % worst)

    # (c) (76.1) on a grid
    worst = float("inf")
    for h in (0.05, 1.0, 2.0, 4.598376, 16.0, 60.0):
        for d in range(2, 81):
            for k in range(1, d // 2 + 1):
                ratio = math.exp(log_a(d, k - 1, h) - log_a(d, k, h))
                worst = min(worst, ratio / (h * h / (4 + 2 * d + h)))
    check("T12c (76.1) pair-splitting ratio a_(d,k-1)/a_(d,k) >= h^2/(4+2d+h)  (d <= 80, all k, six fields)",
          worst >= 1 - 1e-9, "min ratio/bound = %.4f" % worst)

    # (d) the uniform constant 1/4897 of COL-76 and p_min of (79.3)
    ok, pmin_ok, worst = True, True, float("inf")
    for beta in (1.0, 1.5, 2.299188, 4.0, 8.0, 20.0, 50.0):
        for d in range(1, int(48 * beta) + 1):
            for mult in (2.0, 3.0, 10.0):
                p = kill_prob(mult * beta, d)
                worst = min(worst, p * 4897)
                ok &= p >= 1 / 4897 - 1e-15
            for eps0 in (1.0, 0.1, math.exp(-42)):
                pmin_ok &= kill_prob(eps0 * math.sqrt(beta), d) >= eps0 ** 2 / (20000 * beta) * (1 - 1e-12)
    check("T12d (76.2): p(h,d) >= 1/4897 for beta >= 1, h >= 2 beta, d <= 48 beta; and p >= eps0^2/(20000 beta) "
          "for h = eps0 sqrt(beta)", ok and pmin_ok, "min p*4897 = %.4f" % worst)

    # (e) the split map with all other vertices fixed: brute force over every partial matching
    cases = [(3, [(0, 1, 2), (1, 2, 1), (0, 2, 1)]), (3, [(0, 1, 2), (1, 2, 2), (0, 2, 2)]),
             (4, [(0, 1, 1), (1, 2, 2), (2, 3, 1), (0, 3, 2)]), (2, [(0, 1, 4)]), (2, [(0, 1, 5)]),
             (3, [(0, 1, 3), (1, 2, 1), (0, 2, 2)])]
    worst = float("inf")
    for nv, edges in cases:
        for h in (0.3, 2.0, 4.598376, 16.0):
            worst = min(worst, split_map_brute_force(nv, edges, h))
    check("T12e split-map lemma of (76.2), strongest form: for every vertex, stub and every matching of the other "
          "vertices, P(stub unmatched) >= p(h,d) in the untwisted law with the 4^cycles factor (6 multigraphs, "
          "4 fields)", worst >= 1 - 1e-9, "min probability/p = %.3f" % worst)

    # (f) arithmetic of COL-76/78/79
    c0 = 16 * math.exp(0.5) * 7 ** 1.5 / math.pi
    ok = (24 - 4 * (math.e - 1) >= 17 and math.log(32) - 8.5 <= -5 and c0 < math.exp(6)
          and c0 * math.exp(-126) <= math.exp(-120) and math.log(32) - 5 <= -1 and math.log(32) - 17 / 4 <= -0.75
          and 4 * 48 * 51 // 2 + 1 == 4897 and all(4 + 98 * b <= 102 * b for b in (1.0, 2.3, 9.0)))
    check("T12f arithmetic: Chernoff 24-4(e-1) >= 17, log 32 - 17/2 <= -5, C0 = 16 e^(1/2) 7^(3/2)/pi < e^6, "
          "C0 e^-126 <= e^-120, log 32 - 5 <= -1, log 32 - 17/4 <= -3/4", ok, "C0 = %.2f" % c0)

    # (g) one-link cap density and chord-ball mass
    ok = True
    for r in np.concatenate([np.linspace(0.01, 5, 60), np.linspace(5, 300, 120)]):
        ok &= r / (2 * special.ive(1, r)) <= 24 * math.exp(0.5) * (1 + r) ** 1.5      # exact sup density e^r r/(2 I_1(r))
    for eps in np.linspace(0.01, 1.0, 100):
        mass = integrate.quad(dens, 1 - eps * eps / 2, 1, epsabs=1e-14, epsrel=1e-12)[0]
        ok &= mass <= 2 * eps ** 3 / (3 * math.pi) * (1 + 1e-9)
    check("T12g COL-78: tilted one-link density <= 24 e^(1/2) (1+r)^(3/2); chord ball of radius eps has Haar mass "
          "<= 2 eps^3/(3 pi)", ok)

    # (h) scalar absorption (80.2)
    worst = -float("inf")
    xs = np.concatenate([np.linspace(0, 1, 2001), 1 - np.logspace(-9, -1, 200)])
    for s in (2, 3, 4, 7, 16, 35, 100, 1000, 30000):
        for ell in sorted({1, 2, max(1, int(math.isqrt(s))), max(1, s // 4), max(1, s // 2)}):
            if 2 * ell > s:
                continue
            lhs = 1 - xs ** (2 * ell) + (10 / 3) * xs ** (2 * ell) * (1 - xs ** s) + 48 * xs ** (2 * ell) * (1 - xs)
            rhs = (10 / 3 + 20 * ell / (7 * s) + 24 / ell) * (1 - xs ** s)
            worst = max(worst, float((lhs - rhs).max()))
    check("T12h (80.2): 1-x^(2l) + C x^(2l)(1-x^s) + 48 x^(2l)(1-x) <= (10/3 + 20 l/(7 s) + 24/l)(1-x^s) on [0,1], "
          "2l <= s", worst <= 1e-12, "max excess %.2e" % worst)

    # (i) reflection-even part of a minimal rotation and the one-edge case of (80.4)
    ok = True
    j0 = np.diag([1.0, -1.0, -1.0, -1.0])
    for _ in range(200):
        a = np.zeros(4)
        a[1:] = RNG.normal(size=3)
        a /= np.linalg.norm(a)
        th = RNG.uniform(0, math.pi)
        e0 = np.array([1.0, 0, 0, 0])
        v = (np.eye(4) + (math.cos(th) - 1) * (np.outer(e0, e0) + np.outer(a, a))
             + math.sin(th) * (np.outer(a, e0) - np.outer(e0, a)))
        even = (v - np.eye(4) + j0 @ (v - np.eye(4)) @ j0) / 2
        delta = np.linalg.norm(v @ e0 - e0)
        ok &= abs(np.linalg.norm(even, 2) - delta ** 2 / 2) < 1e-12
    worst = float("inf")
    for beta in (0.5, 1.0, 2.299188, 8.0, 30.0):
        for h in (0.0, 0.5, 2.0, 2 * beta, 10 * beta):
            js = np.arange(0, 400)
            bb = 2 * (js + 1) / beta * special.ive(js + 1, beta)                 # e^(beta cos) = sum_j b_j chi_j, scaled
            bh = (2 * (js + 1) / h * special.ive(js + 1, h)) if h > 0 else (js == 0).astype(float)
            for alpha in np.linspace(0.02, math.pi - 1e-3, 60):
                chi = np.sin((js + 1) * alpha) / math.sin(alpha)
                z_alpha = float(np.sum(bh ** 2 * bb * chi / (js + 1) ** 2))
                z_zero = float(np.sum(bh ** 2 * bb / (js + 1)))          # chi_j(0) = j + 1
                lower = math.exp(-beta * (1 - math.cos(alpha)))
                if lower < 1e-7:                         # the alternating character sum loses all digits there
                    continue
                worst = min(worst, (z_alpha / z_zero) / lower)
    check("T12i (80.4): even part of a minimal rotation has norm delta^2/2; one-edge case "
          "Z(alpha)/Z(0) >= exp(-beta delta^2/2) by exact character expansion (5 couplings, 5 fields, angles with "
          "bound >= 1e-7)", ok and worst >= 1 - 1e-6, "min ratio/bound = %.6f" % worst)

    # (k) factorial-moment conversion used in (77.2)
    ok = all(x ** 4 == x * (x - 1) * (x - 2) * (x - 3) + 6 * x * (x - 1) * (x - 2) + 7 * x * (x - 1) + x
             and x ** 2 == x * (x - 1) + x for x in range(0, 40))
    lmin = {}
    for beta, tt in ((2.299188, 1), (2.299188, 32), (8.0, 32)):
        ll = 4
        while ll * tt * math.exp(-5 * ll) + 4 * beta * ll * tt * (1 - 1 / 5000) ** (ll // 2 - 1) >= 1:
            ll = int(ll * 1.02) + 2
        lmin["beta=%g T=%d" % (beta, tt)] = ll
    INFO["col76_first_L_with_epsilon_below_1 (2% grid)"] = lmin
    INFO["col79_one_over_p_min at beta=2.299188"] = 20000 * 2.299188 * math.exp(84)
    check("T12k x^4 = (x)_4 + 6 (x)_3 + 7 (x)_2 + (x)_1; (76.4) is below 1 only for L of order 1e5 "
          "(recorded), (79.3) needs m of order 20000 beta e^84", ok, str(lmin))


def main():
    t1_channel()
    t2_cells()
    t3_schur()
    t5_two_projections()
    t6_scan()
    t7_pins()
    t8_hybrid()
    t10_constants()
    t11_partner()
    t12_ribbon_and_weak_field()
    nfail = sum(not c["pass"] for c in CHECKS)
    out = {"script": os.path.basename(__file__), "numpy": np.__version__, "checks": CHECKS, "tables": INFO,
           "summary": {"total": len(CHECKS), "failed": nfail}}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_gccr.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n%d checks, %d failed" % (len(CHECKS), nfail))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
