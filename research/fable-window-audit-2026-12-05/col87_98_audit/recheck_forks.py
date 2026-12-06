#!/usr/bin/env python3
"""Second reading of the lemmas added by the two forked sub-sessions (COL-87-89 and COL-90-92).

The main session re-derived the proofs by hand; this script re-tests the statements with code written separately
from check_col87_89.py and check_col90_92.py (only the quaternion product of qlib is shared).

    X1  Lemma K'      tr M^-1 + (k - 3)/tr W <= sum_i 1/N_i, with equality for k = 2 and for orthogonal axes
    X2  Lemma HM      X_j = 4 g_j |Pi_E z_e|^2 / r_e^2 for every edge, with Pi_E a rank-two projection that does not
                      depend on z_e; harmonic identity; two-loop inequality; the constant 1/4 is approached
    X3  incidence     the three loops of the packet at a vertex: twelve distinct edges, the six incident links among
                      them, row and column sums of M equal to 24, M_ll = 2, each loop edge in 8 of the 48 terms;
                      bookkeeping 8 (48 + 50/beta) <= 784 against 288 * 24 (2 + 3/beta) <= 34560
    X4  Lemma E       E Var(a.S | Z) <= min(Var(a.S), 1/tau) on a non-Gaussian bounded signal (exact quadrature)
    X5  Lemma G (ii)  cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa)), monotone in kappa; a ball that is not centred
                      at the mode has smaller mass; the values of p and of the ceiling quoted in the audit
    X6  Lemma S'_k    I - Q_k*Q_k <= (I - P^(2k)) + ((e^D - 1)^2/2)(P^(2k-2) - P^(2k)) on random reversible chains with
                      a partition, and I - Q_k*Q_k >= I - P^(2k)
    X7  thresholds    the couplings at which (91.3) and (91.4) of COL-91 start to say something

    python -B recheck_forks.py            (a few seconds; writes recheck_forks.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys

import numpy as np
from scipy import integrate, special

from qlib import INFO, check

RG = np.random.default_rng(871998)


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def left(a):
    """Matrix of x -> a x on R^4."""
    return np.column_stack([q.qmul(a, e) for e in np.eye(4)])


def right(a):
    """Matrix of x -> x a on R^4."""
    return np.column_stack([q.qmul(e, a) for e in np.eye(4)])


def imag(v3):
    return np.concatenate([[0.0], v3])


# ------------------------------------------------------------------------------------------------ X1  Lemma K'
def x1():
    worst, eq2, eq_orth = 0.0, 0.0, 0.0
    for k in (2, 3, 4, 6):
        for trial in range(4000):
            w = RG.standard_normal((k, 3)) * np.exp(RG.uniform(-3, 3, size=(k, 1)))
            if trial % 4 == 1:                      # nearly parallel axes (relative spread 1e-3)
                w = unit(unit(w[0]) + 1e-3 * RG.standard_normal((k, 3))) * np.exp(RG.uniform(-2, 2, size=(k, 1)))
            if trial % 4 == 2 and k == 3:           # orthogonal axes of arbitrary lengths
                w = np.linalg.qr(RG.standard_normal((3, 3)))[0] * np.exp(RG.uniform(-3, 3, size=(3, 1)))
            # M = (tr W) I - W = sum_j [w_j]x^T [w_j]x; the cross-product form avoids the cancellation in tr W - n.W n
            t = float(np.sum(w * w))
            n = unit(w)
            ni = np.array([np.sum(np.cross(w, n[i]) ** 2) for i in range(k)])
            stack = np.concatenate([np.cross(np.eye(3), wj) for wj in w])       # rows: e_a x w_j
            lhs = np.sum(np.linalg.svd(stack, compute_uv=False) ** -2.0) + (k - 3) / t
            rhs = np.sum(1 / ni)
            worst = max(worst, lhs / rhs)
            if k == 2:
                eq2 = max(eq2, abs(lhs / rhs - 1))
            if trial % 4 == 2 and k == 3:
                eq_orth = max(eq_orth, abs(lhs / rhs - 1))
    check("X1 Lemma K': tr M^-1 + (k - 3)/tr W <= sum_i 1/N_i for k = 2, 3, 4, 6; equality for k = 2 and for orthogonal axes",
          worst <= 1 + 1e-7 and eq2 < 1e-6 and eq_orth < 1e-9,
          "largest lhs/rhs %.9f; equality defects %.1e (k = 2), %.1e (orthogonal)" % (worst, eq2, eq_orth))


# ------------------------------------------------------------------------------------------------ X2  Lemma HM
def loop_data(rad=None):
    """A loop of four edges: z_e = r_e U_e, traversal signs s_e, holonomy H = prod U_e^(s_e)."""
    u = q.qunit(RG, 4)
    s = RG.choice([1, -1], size=4)
    r = np.exp(RG.uniform(-2, 2, size=4)) if rad is None else rad
    return u, s, r


def holonomy(u, s):
    h = np.array([1.0, 0, 0, 0])
    for ue, se in zip(u, s):
        h = q.qmul(h, ue if se > 0 else q.qconj(ue))
    return h


def plane(u, s, e, n):
    """Projection Pi_E for the edge e of the loop and the imaginary unit n: it uses the other three links only."""
    a_ = np.array([1.0, 0, 0, 0])
    for ue, se in zip(u[:e], s[:e]):
        a_ = q.qmul(a_, ue if se > 0 else q.qconj(ue))
    b_ = np.array([1.0, 0, 0, 0])
    for ue, se in zip(u[e + 1:], s[e + 1:]):
        b_ = q.qmul(b_, ue if se > 0 else q.qconj(ue))
    ap = q.qmul(q.qmul(q.qconj(a_), n), a_)          # Ad(A)^-1 n
    a = q.qmul(q.qmul(b_, n), q.qconj(b_))           # Ad(B) n
    return (np.eye(4) + (left(ap) @ right(a) if s[e] > 0 else left(a) @ right(ap))) / 2


def x_of(u, s, r, n):
    h = holonomy(u, s)
    g = 1 / np.sum(r ** -2.0)
    d = q.qmul(n, h) - q.qmul(h, n)
    return g * float(d @ d), g


def x2():
    dev_proj, dev_x, dev_h, worst2, indep = 0.0, 0.0, 0.0, 0.0, 0.0
    for _ in range(600):
        n = imag(unit(RG.standard_normal(3)))
        u, s, r = loop_data()
        xj, g = x_of(u, s, r, n)
        inv = 0.0
        for e in range(4):
            pe = plane(u, s, e, n)
            dev_proj = max(dev_proj, np.abs(pe @ pe - pe).max(), np.abs(pe - pe.T).max(), abs(np.trace(pe) - 2))
            ze = r[e] * u[e]
            sq = float((pe @ ze) @ (pe @ ze))
            dev_x = max(dev_x, abs(4 * g * sq / r[e] ** 2 / xj - 1))
            inv += 1 / sq
            u2 = u.copy()
            u2[e] = q.qunit(RG)                       # the plane must not move when the edge itself is replaced
            indep = max(indep, np.abs(plane(u2, s, e, n) - pe).max())
        dev_h = max(dev_h, abs(inv / 4 * xj - 1))
        uk, sk, rk = loop_data()
        xk, _ = x_of(uk, sk, rk, n)
        tot = 0.0
        for e in range(4):
            pe = plane(u, s, e, n) @ (r[e] * u[e])
            for f in range(4):
                pf = plane(uk, sk, f, n) @ (rk[f] * uk[f])
                tot += 1 / (pe @ pe + pf @ pf)
        worst2 = max(worst2, (1 / (xj + xk)) / (tot / 4))
    # the constant 1/4 is approached when one edge of each loop is much shorter than the other three
    best = 0.0
    for _ in range(200):
        n = imag(unit(RG.standard_normal(3)))
        rad = np.array([1e-3, 1.0, 1.0, 1.0])
        u, s, r = loop_data(rad * np.exp(RG.uniform(-0.1, 0.1, 4)))
        uk, sk, rk = loop_data(rad * np.exp(RG.uniform(-0.1, 0.1, 4)))
        xj, _ = x_of(u, s, r, n)
        xk, _ = x_of(uk, sk, rk, n)
        tot = sum(1 / (np.sum((plane(u, s, e, n) @ (r[e] * u[e])) ** 2) + np.sum((plane(uk, sk, f, n) @ (rk[f] * uk[f])) ** 2))
                  for e in range(4) for f in range(4))
        best = max(best, (1 / (xj + xk)) / tot)
    check("X2 Lemma HM: Pi_E is a symmetric projection of rank two that does not depend on the edge itself; X_j = 4 g_j |Pi_E z_e|^2/r_e^2 "
          "for every edge; 1/X_j = (1/4) sum_e |Pi_E z_e|^-2; (X_j + X_k)^-1 <= (1/4) sum_(16) (...)^-1, the constant 1/4 approached",
          dev_proj < 1e-12 and dev_x < 1e-9 and dev_h < 1e-9 and indep < 1e-12 and worst2 <= 1 + 1e-9 and 0.24 < best <= 0.25 + 1e-9,
          "deviations %.1e, %.1e, %.1e; largest two-loop ratio to the bound %.4f; best constant found %.5f" % (
              dev_proj, dev_x, dev_h, worst2, best))


# ------------------------------------------------------------------------------------------------ X3  incidence
def x3():
    paths = ((1, 2, -1, -2), (-2, 3, 2, -3), (-3, -1, 3, 1))     # the three loops of the packet at a vertex
    ok, sizes = True, []
    for dims in ((4, 4, 4), (4, 5, 6), (5, 5, 5)):
        nv = dims[0] * dims[1] * dims[2]

        def idx(p):
            return (p[0] % dims[0]) + dims[0] * ((p[1] % dims[1]) + dims[1] * (p[2] % dims[2]))

        def step(p, d):
            p2 = list(p)
            p2[abs(d) - 1] += 1 if d > 0 else -1
            return tuple(p2)

        def edge(p, d):
            return 3 * idx(p) + d - 1 if d > 0 else 3 * idx(step(p, d)) + (-d) - 1

        m = np.zeros((3 * nv, 3 * nv), dtype=int)
        for p in itertools.product(*[range(n) for n in dims]):
            loops = []
            for path in paths:
                cur, es = p, []
                for d in path:
                    es.append(edge(cur, d))
                    cur = step(cur, d)
                ok = ok and idx(cur) == idx(p)
                loops.append(es)
            flat = [e for es in loops for e in es]
            inc = [edge(p, d) for d in (1, 2, 3, -1, -2, -3)]
            ok = ok and len(set(flat)) == 12 and set(inc) <= set(flat)
            for l in inc:
                for e in flat:
                    m[l, e] += 1
        ok = ok and np.all(m.sum(0) == 24) and np.all(m.sum(1) == 24) and np.all(np.diag(m) == 2)
        sizes.append("x".join(map(str, dims)))
    # an edge of loop j is chosen in the terms with i != j (two axes) and any of the four edges of the third loop
    terms = [(i, j, e, k, f) for i in range(3) for j, k in [tuple(x for x in range(3) if x != i)] for e in range(4) for f in range(4)]
    per_edge = {}
    for i, j, e, k, f in terms:
        per_edge[(j, e)] = per_edge.get((j, e), 0) + 1
        per_edge[(k, f)] = per_edge.get((k, f), 0) + 1
    ok = ok and len(terms) == 48 and set(per_edge.values()) == {8}
    # bookkeeping: sum_le M_le [(1 + 1/beta) R_l + R_e + R_l/beta] + sum_l M_ll R_l/beta with row and column sums 24, M_ll = 2
    sharp = lambda beta: 8 * (24 * (1 + 2 / beta) + 24 + 2 / beta)
    packet = lambda beta: 288 * (24 * (1 + 3 / beta) + 24)
    ok = ok and abs(sharp(1.0) - 784) < 1e-12 and abs(packet(1.0) - 34560) < 1e-9
    ok = ok and all(abs(sharp(b) - 8 * (48 + 50 / b)) < 1e-9 and abs(packet(b) - 6912 * (2 + 3 / b)) < 1e-6 for b in (1.0, 2.5, 40.0))
    check("X3 incidence of the packet's three loops: twelve distinct edges containing the six incident links, row and column sums 24, "
          "M_ll = 2, each loop edge in 8 of the 48 terms; constants 8 (48 + 50/beta) <= 784 and 6912 (2 + 3/beta) <= 34560 for beta >= 1",
          ok, "tori " + ", ".join(sizes) + "; ratio of the constants at beta = 1: %.1f" % (packet(1.0) / sharp(1.0)))


# ------------------------------------------------------------------------------------------------ X4  Lemma E
def x4():
    vals = np.array([-2.0, -0.7, 0.4, 1.9])
    prob = np.array([0.1, 0.45, 0.25, 0.2])
    var = float(prob @ vals ** 2 - (prob @ vals) ** 2)
    worst, taus = 0.0, (0.05, 0.3, 1.0, 4.0, 30.0)
    xg, wg = np.polynomial.hermite_e.hermegauss(120)
    wg = wg / wg.sum()
    for tau in taus:
        mmse = 0.0
        for s0, p0 in zip(vals, prob):                 # Z = tau S + sqrt(tau) G
            z = tau * s0 + math.sqrt(tau) * xg
            logw = np.log(prob)[None, :] + z[:, None] * vals[None, :] - tau * vals[None, :] ** 2 / 2
            w = np.exp(logw - logw.max(axis=1, keepdims=True))
            w /= w.sum(axis=1, keepdims=True)
            cvar = w @ vals ** 2 - (w @ vals) ** 2
            mmse += p0 * float(wg @ cvar)
        worst = max(worst, mmse / min(var, 1 / tau))
    check("X4 Lemma E: E Var(S | Z) <= min(Var S, 1/tau) for a four-point signal, Z = tau S + sqrt(tau) G",
          worst <= 1 + 1e-9, "largest ratio %.4f over tau in %s" % (worst, taus))


# ------------------------------------------------------------------------------------------------ X5  Lemma G (ii)
def cap(kappa, r, centre_angle=0.0):
    """Mass of the geodesic ball of radius r whose centre makes the angle centre_angle with the mode, law exp(kappa q.m) on S^3."""
    if centre_angle == 0.0:
        num = integrate.quad(lambda th: math.exp(kappa * (math.cos(th) - 1)) * math.sin(th) ** 2, 0, r, epsabs=0, epsrel=1e-12)[0]
    else:
        # coordinates about the centre: angle a from the centre, azimuth b; q.m = cos a cos c + sin a sin c cos b
        c = centre_angle
        num = integrate.dblquad(lambda b, a: math.exp(kappa * (math.cos(a) * math.cos(c) + math.sin(a) * math.sin(c) * math.cos(b) - 1))
                                * math.sin(a) ** 2 * math.sin(b) / 2, 0, r, 0, math.pi, epsabs=0, epsrel=1e-10)[0]
    pts = [x for x in (3 / math.sqrt(kappa), 10 / math.sqrt(kappa)) if x < math.pi] if kappa > 1 else None
    den = integrate.quad(lambda th: math.exp(kappa * (math.cos(th) - 1)) * math.sin(th) ** 2, 0, math.pi, points=pts,
                         epsabs=0, epsrel=1e-12, limit=400)[0]
    return num / den


def f3(x):
    return math.erf(x / math.sqrt(2)) - math.sqrt(2 / math.pi) * x * math.exp(-x * x / 2)


def x5():
    worst, mono, off = 0.0, True, 0.0
    for r in (1 / 64, 1 / 96, 5 / 64, 0.3):
        prev = 0.0
        for kappa in (1.0, 3.0, 15.0, 24.0, 60.0, 600.0, 6000.0, 6e4):
            c = cap(kappa, r)
            mono = mono and c >= prev * (1 - 1e-9)
            prev = c
            worst = max(worst, c / (f3(r * math.sqrt(kappa)) / (1 - 3 / (4 * kappa))))
            if kappa <= 600.0 and r >= 5 / 64:
                off = max(off, max(cap(kappa, r, ang) for ang in (0.2, 1.0, 2.5)) / c)
    table = {}
    for beta in (2.5, 4.0, 10.0):
        p2, p3 = cap(6 * beta, 1 / 64), cap(6 * beta, 1 / 96)
        table[beta] = {"p (B=2)": p2, "ceiling (B=2)": 0.5 * p2 ** 3, "ceiling (B=3)": (2 / 3) * p3 ** 3}
    INFO["X5 cap probabilities"] = table
    quoted = {2.5: (6.0e-5, 1.1e-13, 3.8e-15), 4.0: (1.2e-4, 8.9e-13, 3.1e-14), 10.0: (4.7e-4, 5.3e-11, 1.8e-12)}
    agree = all(abs(table[b]["p (B=2)"] / quoted[b][0] - 1) < 0.05 and abs(table[b]["ceiling (B=2)"] / quoted[b][1] - 1) < 0.06
                and abs(table[b]["ceiling (B=3)"] / quoted[b][2] - 1) < 0.06 for b in quoted)
    check("X5 Lemma G (ii): cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa)), non-decreasing in kappa, largest for the ball centred at "
          "the mode; the values quoted in the audit for beta = 2.5, 4, 10",
          worst <= 1 + 1e-9 and mono and off <= 1 + 1e-7 and agree,
          "largest ratio to the closed form %.4f; off-centre balls at most %.4f of the centred one; p = %s" % (
              worst, off, ", ".join("%.2e" % table[b]["p (B=2)"] for b in table)))


# ------------------------------------------------------------------------------------------------ X6  Lemma S'_k
def x6():
    worst_up, worst_lo, dmax = -1.0, -1.0, 0.0
    for trial in range(60):
        n, ncell = 12, 4
        cells = np.repeat(np.arange(ncell), n // ncell)
        base = RG.uniform(0.2, 1.0, size=(ncell, n))
        sym = np.exp(RG.uniform(-1, 1) * RG.standard_normal((n, n)))
        sym = (sym + sym.T) / 2 * (base[cells] + base[cells].T)            # symmetric positive weights
        pi = sym.sum(1) / sym.sum()
        p = sym / sym.sum(1, keepdims=True)                                # reversible with respect to pi
        dens = p / pi[None, :]                                             # p(x, y) with respect to pi
        dd = max(np.log(dens[x] / dens[y]).max() for c in range(ncell) for x in np.where(cells == c)[0]
                 for y in np.where(cells == c)[0])
        dmax = max(dmax, dd)
        sq = np.sqrt(pi)
        ps = sq[:, None] * p / sq[None, :]                                 # symmetric picture
        for k in (1, 2, 3):
            pk = np.linalg.matrix_power(ps, k)
            proj = np.zeros((n, n))
            for c in range(ncell):
                v = np.where(cells == c, sq, 0.0)
                proj += np.outer(v, v) / (v @ v)
            qq = pk @ proj @ pk                                            # Q_k* Q_k in the symmetric picture
            p2k, p2k2 = np.linalg.matrix_power(ps, 2 * k), np.linalg.matrix_power(ps, 2 * k - 2)
            upper = (np.eye(n) - p2k) + (math.exp(dd) - 1) ** 2 / 2 * (p2k2 - p2k) - (np.eye(n) - qq)
            lower = (np.eye(n) - qq) - (np.eye(n) - p2k)
            worst_up = max(worst_up, -np.linalg.eigvalsh((upper + upper.T) / 2).min())
            worst_lo = max(worst_lo, -np.linalg.eigvalsh((lower + lower.T) / 2).min())
    check("X6 Lemma S'_k: I - P^(2k) <= I - Q_k*Q_k <= (I - P^(2k)) + ((e^D - 1)^2/2)(P^(2k-2) - P^(2k)), k = 1, 2, 3, on 60 reversible "
          "chains with a four-cell partition", worst_up < 1e-10 and worst_lo < 1e-10,
          "largest violations %.1e and %.1e; D up to %.2f" % (max(worst_up, 0), max(worst_lo, 0), dmax))


# ------------------------------------------------------------------------------------------------ X7  thresholds
def x7():
    c0 = 2 ** 21
    best = max(((1 - 2 / b) / (c0 * b ** 4), b) for b in range(3, 40))        # (91.3) below one needs D_slab/(VT) below this
    dens = 4.5                                                               # D_slab/(VT) is about 4.5/beta at weak coupling
    beta_913 = dens / best[0]
    beta_914 = min(1152 * c0 * b ** 4 / (1 - 2 / b) for b in range(3, 40))
    INFO["X7 thresholds"] = {"largest admissible D_slab/(VT)": (1 - 2 / 3) / (c0 * 81), "beta for (91.3)": beta_913, "beta for A_beta < 1": beta_914}
    check("X7 the right side of (91.3) is below one only if D_slab/(VT) < 1.96e-9 (B = 3), about beta > 2.3e9; A_beta < 1 needs beta > 5.9e11",
          abs((1 - 2 / 3) / (c0 * 81) / 1.962e-9 - 1) < 1e-3 and abs(beta_913 / 2.29e9 - 1) < 0.01 and abs(beta_914 / 5.87e11 - 1) < 0.01
          and best[1] == 3,
          "%.3e, %.2e, %.2e" % ((1 - 2 / 3) / (c0 * 81), beta_913, beta_914))


def main():
    x1()
    x2()
    x3()
    x4()
    x5()
    x6()
    x7()
    return q.finish("recheck_forks.py",
                    "Second reading, by the main session, of the lemmas added by the forked sub-sessions: Lemma K', Lemma HM, the "
                    "incidence bookkeeping, Lemma E, Lemma G (ii), Lemma S'_k and the thresholds of COL-91. Finite and numerical "
                    "controls of statements whose proofs were re-derived by hand. No mass gap is claimed.")


if __name__ == "__main__":
    sys.exit(main())
