#!/usr/bin/env python3
"""high_chaos.py -- the high-chaos residual of COL-64 at an exact conditional law (AUDIT-COL63-64.md, section 5).

Model.  The ordinary SU(2) Wilson Perron pair at bare coupling beta = 0: X and Y are independent Haar fields,
S = X + Y, Z_t = t S + B_t.  Every link is then independent, |S_e| = l has density l^2 sqrt(4 - l^2)/pi on
[0, 2], and for the gauge-invariant one-link variable phi_e = |S_e|^2 - 2 = 2 <X_e, Y_e> (centred, variance 1)
the posterior mean is a radial function H(|z_e|).  All one-link quantities are computed by Gauss-Legendre
quadrature.  The sources are U_k = prod_{e in M} phi_e for a matching M of k links.

HC1  one-link quantities, the lower bound  E||T V_z||^2 / N_t(U_k) >= k omega_lb rho^(k-1)/(rho^k - mu^k),
     the share of N_t(U_k) carried by conditional chaos of order <= K, and E||T||^2 against E Var(U_k | Z_t).
HC2  one-link signed balance: label-loss identity, exact evolution of E|c|^2, Lemma C (time-averaged Hessian
     energy against the drop of the label loss), orbital drift against vertical Hessian energy.
HC3  4^3 torus at beta = 0: exact vertical projector V_z, exact vertical energy of U_1, U_2, U_3 by Monte
     Carlo, and the share of the mixed block (I - V) T V.

beta = 0 with t > 0 is inside the stated range of (64.1) (every t > 0) and outside the physical window
t <= beta.  Nothing here is a Wilson simulation at beta > 0 and nothing here proves a mass gap.

Run:  python3 -B high_chaos.py      (under a minute; exit status 1 if any check fails)
Output: high_chaos.json next to this file and a table on stdout.
"""
import json
import math
import os
import sys
import time

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "2")          # the matrices are small; more threads only add overhead

import numpy as np
from scipy import special, stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_col63_64 import Torus, d_matrix          # torus incidence and the gauge map D_q only

CHECKS = []
INFO = {}
BETA_REF = 2.299188
T_LIST = [0.25, 0.5, 1.0, BETA_REF, 4.0, 8.0]


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": str(detail)})
    print("%-4s %s%s" % ("PASS" if ok else "FAIL", name, ("   [" + str(detail) + "]") if detail else ""))
    sys.stdout.flush()


def gauss_legendre(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def bessel_ratio(kappa):
    """A(kappa) = I_2/I_1 and v(kappa) = A'(kappa) = 1 - 3 A/kappa - A^2 (axial variance of vMF on S^3)."""
    a = special.ive(2, kappa) / special.ive(1, kappa)
    return a, 1.0 - 3.0 * a / kappa - a * a


# ----------------------------------------------------------------------------- one link at beta = 0
class OneLink:
    """Exact one-link posterior at beta = 0 for phi = l^2 - 2, l = |X + Y|."""

    def __init__(self, t, n_l=160, n_s=1400):
        self.t = float(t)
        ang, w_ang = gauss_legendre(0.0, 0.5 * math.pi, n_l)             # l = 2 sin(angle): smooth weight
        self.l = 2.0 * np.sin(ang)
        self.wl = w_ang * (16.0 / math.pi) * np.sin(ang) ** 2 * np.cos(ang) ** 2      # prior mass of the node
        self.phi = self.l ** 2 - 2.0
        self.smax = 2.0 * t + 12.0 * math.sqrt(t)
        self.s, self.ws = gauss_legendre(0.0, self.smax, n_s)
        self.lik = self.likelihood(self.s)                               # f(s | l)
        self.p = self.lik @ self.wl                                      # density of s = |z_e|
        st = self.posterior(self.s)
        self.H, self.H1, self.H2 = st["H"], st["H1"], st["H2"]
        self.orb, self.shape, self.var_phi, self.trans = st["orb"], st["shape"], st["var_phi"], st["trans"]

    def likelihood(self, s):
        s = np.asarray(s, dtype=float)[:, None]
        l = self.l[None, :]
        t = self.t
        return s * s / (t * t * l) * special.ive(1, s * l) * np.exp(-(s - t * l) ** 2 / (2.0 * t))

    def posterior(self, s):
        """H = E[phi | s], H' = Cov(phi, l A(l s) | s), H'' = Cov(phi, l^2 v(l s) | s) + kappa_3(phi, g, g | s),
        orb = E[l^2 v(l s) | s] (variance of S along z inside the gauge orbit), shape = Var(l A(l s) | s),
        trans = E[l A(l s) | s]/s (variance of S in each direction orthogonal to z)."""
        s = np.asarray(s, dtype=float)
        f = self.likelihood(s) * self.wl[None, :]
        post = f / f.sum(axis=1, keepdims=True)
        kap = s[:, None] * self.l[None, :]
        a, v = bessel_ratio(kap)
        g = self.l[None, :] * a
        phi = self.phi[None, :]
        h = (post * phi).sum(axis=1)
        eg = (post * g).sum(axis=1)
        dphi, dg = phi - h[:, None], g - eg[:, None]
        l2v = self.l[None, :] ** 2 * v
        return {"H": h, "H1": (post * dphi * dg).sum(axis=1),
                "H2": (post * dphi * l2v).sum(axis=1) + (post * dphi * dg * dg).sum(axis=1),
                "orb": (post * l2v).sum(axis=1), "shape": (post * dg * dg).sum(axis=1),
                "var_phi": (post * dphi * dphi).sum(axis=1), "trans": eg / s}

    def mean(self, values):
        return float(np.sum(self.ws * self.p * values))

    def summary(self):
        t = self.t
        m_l = (self.ws[:, None] * self.lik * self.H[:, None]).sum(axis=0)          # E[H(s) | l]
        a_sl, _ = bessel_ratio(self.s[:, None] * self.l[None, :])
        cbar = (self.ws[:, None] * self.lik * (self.H1[:, None] * a_sl)).sum(axis=0)   # |E[c | S]| as a function of l
        rho = self.mean(self.H ** 2)
        out = {"t": t, "norm": float(np.sum(self.ws * self.p)), "E s^2": self.mean(self.s ** 2),
               "E H": self.mean(self.H), "rho": rho, "mu": float(np.sum(self.wl * m_l ** 2)),
               "gamma": self.mean(self.H1 ** 2),
               "tau": self.mean(self.H2 ** 2 + 3.0 * self.H1 ** 2 / self.s ** 2),
               "tau_vertical": self.mean(3.0 * self.H1 ** 2 / self.s ** 2),
               "tau_horizontal": self.mean(self.H2 ** 2),
               "omega_lb": self.mean(3.0 * self.H1 ** 2 / (self.s ** 2 + 5.0 * (2.0 * t * t + 4.0 * t))),
               "E Var(phi|s)": self.mean(self.var_phi),
               "first chaos": t * float(np.sum(self.wl * cbar ** 2)),
               "orbital drift": self.mean(2.0 * self.H1 ** 2 * self.orb),
               "shape drift": self.mean(2.0 * self.H1 ** 2 * self.shape)}
        out["N_t"] = out["rho"] - out["mu"]
        return out


def hc1_one_link():
    models = {}
    rows = []
    ok_norm = ok_fd = ok_order = ok_poinc = True
    worst_norm = worst_fd = 0.0
    for t in T_LIST:
        mdl = OneLink(t)
        models[t] = mdl
        q = mdl.summary()
        rows.append(q)
        dev = max(abs(q["norm"] - 1), abs(q["E s^2"] / (2 * t * t + 4 * t) - 1), abs(q["E H"]),
                  abs(q["E Var(phi|s)"] + q["rho"] - 1))
        worst_norm = max(worst_norm, dev)
        ok_norm &= dev < 1e-9
        # derivative formulas against central differences of H
        pick = np.arange(40, len(mdl.s) - 40, 97)
        s0 = mdl.s[pick]
        keep = mdl.p[pick] > 1e-12
        s0, pk = s0[keep], pick[keep]
        d = 1e-4
        hp, hm = mdl.posterior(s0 + d)["H"], mdl.posterior(s0 - d)["H"]
        fd1 = (hp - hm) / (2 * d)
        fd2 = (hp - 2 * mdl.H[pk] + hm) / d ** 2
        e1 = float(np.max(np.abs(fd1 - mdl.H1[pk]))) / float(np.max(np.abs(mdl.H1[pk])))
        e2 = float(np.max(np.abs(fd2 - mdl.H2[pk]))) / float(np.max(np.abs(mdl.H2[pk])))
        worst_fd = max(worst_fd, e1, e2)
        ok_fd &= e1 < 1e-6 and e2 < 2e-4
        ok_order &= 0 < q["mu"] < q["rho"] < 1
        ok_poinc &= (q["first chaos"] <= q["N_t"] * (1 + 1e-9) and q["N_t"] <= t * q["gamma"] * (1 + 1e-9)
                     and q["N_t"] <= q["first chaos"] + 0.5 * t * t * q["tau"] + 1e-12)
    INFO["one_link"] = rows
    check("HC1 one link at beta = 0: normalisation, E|z|^2 = 2t^2 + 4t, E H = 0, E Var(phi|z) + E H^2 = 1",
          ok_norm, "max deviation %.1e" % worst_norm)
    check("HC1 closed forms H' = Cov(phi, l I_2/I_1(l s)) and H'' = Cov(phi, l^2 v) + kappa_3 against differences of H",
          ok_fd, "max relative deviation %.1e" % worst_fd)
    check("HC1 0 < mu < rho < 1 for every t", ok_order,
          " ".join("t=%g: rho=%.4g mu=%.4g" % (q["t"], q["rho"], q["mu"]) for q in rows))
    check("HC1 first chaos <= N_t <= min(t E|c|^2, first chaos + (t^2/2) E||T||^2)", ok_poinc)
    small = OneLink(0.01).summary()
    r = [small["rho"] / (0.01 ** 2 / 8), small["gamma"] / (0.01 / 4), small["tau"] / 0.25, small["N_t"] / (0.01 ** 2 / 8)]
    INFO["small_t_limit"] = {"t": 0.01, "rho/(t^2/8)": r[0], "gamma/(t/4)": r[1], "tau/(1/4)": r[2], "N_t/(t^2/8)": r[3]}
    check("HC1 t -> 0: rho ~ t^2/8, E|c|^2 ~ t/4, E||T||^2 -> ||T_0||^2 = 1/4, N_t ~ (t^2/2)||T_0||^2",
          all(abs(x - 1) < 0.05 for x in r), "ratios at t = 0.01: " + " ".join("%.4f" % x for x in r))

    # the sources U_k
    ks = [1, 2, 4, 8, 16, 32, 64, 128, 256]
    table = []
    ok_growth = ok_total = True
    worst_total = 0.0
    for q in rows:
        t, rho, mu, gam, tau, om = q["t"], q["rho"], q["mu"], q["gamma"], q["tau"], q["omega_lb"]
        lower = [k * om / rho / (1.0 - (mu / rho) ** k) for k in ks]      # = k om rho^(k-1)/(rho^k - mu^k)
        ok_growth &= all(lower[i + 1] > 1.9 * lower[i] for i in range(3, len(ks) - 1))
        ok_growth &= all(lw >= k * om / rho * (1 - 1e-12) for k, lw in zip(ks, lower))
        kk = np.arange(1, 4001, dtype=float)
        total = kk * tau * rho ** (kk - 1) + kk * (kk - 1) * gam ** 2 * rho ** (kk - 2)
        loss = 1.0 - rho ** kk
        worst = float(np.max(total / loss))
        worst_total = max(worst_total, worst)
        ok_total &= worst <= 8.0
        p_active = 1.0 - mu / rho                       # a factor contributes chaos order >= 1 with this weight
        low = {}
        for k in [8, 32, 128]:
            for cap in [2, 4, 8]:
                num = stats.binom.cdf(cap, k, p_active) - (1 - p_active) ** k
                low["k=%d,K=%d" % (k, cap)] = float(num / (1 - (1 - p_active) ** k))
        table.append({"t": t, "omega_lb": om, "k omega_lb rho^(k-1)/(rho^k - mu^k)": dict(zip(map(str, ks), lower)),
                      "t^2 times that, k = 64": t * t * lower[6],
                      "max_k E||T||^2/E Var(U_k|Z_t)": worst, "argmax k": int(kk[int(np.argmax(total / loss))]),
                      "mean chaos order of one factor, t E|c|^2/N_t": t * gam / q["N_t"],
                      "share of N_t(U_k) in chaos <= K (upper bound)": low})
    INFO["product_sources"] = table
    check("HC1 lower bound for E||T V_z||^2/N_t(U_k) is at least k omega_lb/rho and doubles with k (no chaos-free payment by N_t)",
          ok_growth, "values at k = 64: " + " ".join("t=%g: %.3g" % (r_["t"], r_["k omega_lb rho^(k-1)/(rho^k - mu^k)"]["64"]) for r_ in table))
    check("HC1 the same sources are paid by the label loss: E||T||_HS^2 <= 8 E Var(U_k | Z_t) for k <= 4000",
          ok_total, "largest ratio %.4f" % worst_total)
    worst_low = max(r_["share of N_t(U_k) in chaos <= K (upper bound)"]["k=32,K=4"] for r_ in table if r_["t"] >= 1.0)
    check("HC1 conditional chaos of order <= 4 carries a small share of N_t(U_32) for t >= 1",
          worst_low < 0.2, "largest share %.3g; table product_sources" % worst_low)
    return models


# ----------------------------------------------------------------------------- one-link signed balance
def hc2_signed_balance(models):
    kap = np.concatenate([np.linspace(1e-3, 50, 200001), np.geomspace(50, 3000, 4001)])
    _, v = bessel_ratio(kap)
    k2v = kap * kap * v
    check("HC2 axial variance of vMF on S^3: kappa^2 v(kappa) increases to 3/2 (orbital drift never overpays)",
          float(k2v.max()) <= 1.5 and bool(np.all(np.diff(k2v[:200001]) > 0)), "sup %.6f" % float(k2v.max()))
    tail = {str(k): float(k * (3 - 2 * k * k * bessel_ratio(np.array([float(k)]))[1][0])) for k in [25, 50, 100, 200]}
    INFO["kappa (3 - 2 kappa^2 v)"] = tail
    check("HC2 remainder 3 - 2 kappa^2 v = 3/(2 kappa) + 9/(4 kappa^2) + ...",
          all(abs(val - 1.5 - 2.25 / float(k)) < 0.01 for k, val in tail.items()), str(tail))
    rows = []
    ok_evo = ok_point = ok_mmse = True
    worst = worst_mmse = 0.0
    for t in T_LIST:
        mdl = models[t]
        q = mdl.summary()
        d = 1e-3 * t
        qp, qm = OneLink(t + d).summary(), OneLink(t - d).summary()
        gp, gm = qp["gamma"], qm["gamma"]
        dev_mmse = abs((qp["rho"] - qm["rho"]) / (2 * d) - q["gamma"]) / q["gamma"]
        worst_mmse = max(worst_mmse, dev_mmse)
        ok_mmse &= dev_mmse < 1e-5
        lhs = (gp - gm) / (2 * d)
        rhs = q["tau"] - q["orbital drift"] - q["shape drift"]
        dev = abs(lhs - rhs) / max(q["tau"], 1e-300)
        worst = max(worst, dev)
        ok_evo &= dev < 1e-5
        dens = mdl.p > 1e-14
        ok_point &= bool(np.all(2 * mdl.s[dens] ** 2 * mdl.orb[dens] <= 3.0 + 1e-9))
        rows.append({"t": t, "d/dt E|c|^2": lhs, "E||T||^2": q["tau"], "vertical E||T V||^2": q["tau_vertical"],
                     "horizontal": q["tau_horizontal"], "orbital drift 2E[c*C_orb c]": q["orbital drift"],
                     "shape drift 2E[c*C_shape c]": q["shape drift"],
                     "orbital drift / vertical energy": q["orbital drift"] / q["tau_vertical"],
                     "shape drift / horizontal energy": q["shape drift"] / q["tau_horizontal"]})
    INFO["one_link_balance"] = rows
    check("HC2 label-loss identity d/dt E Var(U|Z_t) = -E|c|^2 under the exact one-link law", ok_mmse,
          "max relative deviation %.1e" % worst_mmse)
    check("HC2 exact evolution d/dt E|c|^2 = E||T||_HS^2 - 2 E[c* Cov(S|z) c] under the exact one-link law",
          ok_evo, "max relative deviation %.1e" % worst)
    # Lemma C: time-averaged Hessian energy against the drop of the label loss, using only sup ||Cov(S|z)||
    lemma_c = []
    ok_c = True
    for t1, t2 in [(0.25, 1.0), (0.5, 4.0), (2.0, 8.0)]:
        tt, wt = gauss_legendre(t1, t2, 25)
        w = np.sin(math.pi * (tt - t1) / (t2 - t1)) ** 2
        dw = math.pi / (t2 - t1) * np.sin(2 * math.pi * (tt - t1) / (t2 - t1))
        tau, sig2 = [], []
        for t in tt:
            mdl = OneLink(t, n_s=900)
            tau.append(mdl.summary()["tau"])
            sig2.append(float(max(np.max(mdl.orb + mdl.shape), np.max(mdl.trans))))
        tau, sig2 = np.array(tau), np.array(sig2)
        lhs = float(np.sum(wt * w * tau))
        drop = OneLink(t2).summary()["rho"] - OneLink(t1).summary()["rho"]       # V(t1) - V(t2)
        rhs = float(np.max(2 * sig2 * w + np.abs(dw))) * drop
        ok_c &= lhs <= rhs
        lemma_c.append({"t1": t1, "t2": t2, "int E||T||^2 w dt": lhs, "sup ||Cov(S|z)|| on the window": float(sig2.max()),
                        "V(t1) - V(t2)": drop, "bound": rhs, "ratio": lhs / rhs})
    INFO["lemma_c"] = lemma_c
    check("HC2 Lemma C: int E||T||^2 w dt <= max(2 sigma^2 w + |w'|) (V(t1) - V(t2)), w = sin^2 window",
          ok_c, " ".join("[%g,%g]: %.3f" % (r_["t1"], r_["t2"], r_["ratio"]) for r_ in lemma_c))
    check("HC2 pointwise 2 c* C_orb c <= ||T V_z||_HS^2 on one link (2 s^2 E[l^2 v(l s)|s] <= 3)", ok_point,
          "paid share: " + " ".join("t=%g: %.3f" % (r_["t"], r_["orbital drift / vertical energy"]) for r_ in rows))


# ----------------------------------------------------------------------------- 4^3 torus at beta = 0
def haar(n, rng):
    x = rng.normal(size=(n, 4))
    return x / np.linalg.norm(x, axis=1)[:, None]


def hc3_torus(models):
    rng = np.random.default_rng(641205)
    tor = Torus((4, 4, 4))
    inc = [[] for _ in range(tor.nv)]
    for e in range(tor.ne):
        v, u = tor.endpoints(e)
        inc[v].append(e)
        inc[u].append(e)
    inc = np.array(inc)
    tails = np.array([tor.endpoints(e)[0] for e in range(tor.ne)])
    matching = np.array([tor.edge(tor.coords(v), 0) for v in range(tor.nv) if tor.coords(v)[0] % 2 == 0])
    ends = [x for e in matching for x in tor.endpoints(e)]
    check("HC3 the 32 chosen links form a perfect matching of the 4^3 torus; every vertex has six links",
          len(set(ends)) == tor.nv and inc.shape == (tor.nv, 6))
    n_samples, n_sub = 300, 200
    rows = []
    ok_kernel = ok_rank = ok_chain = ok_sandwich = ok_mixed = True
    worst_kernel = worst_rank = 0.0
    for t in [0.5, BETA_REF, 8.0]:
        mdl = models[t]
        q = mdl.summary()
        acc = {key: [] for key in ["omega", "omega_pv", "mixed_num", "mixed_den", "tr2", "u1", "u2", "u3"]}
        subsets = {k: np.array([rng.choice(len(matching), size=k, replace=False) for _ in range(n_sub)]) for k in (2, 3)}
        for _ in range(n_samples):
            z = t * (haar(tor.ne, rng) + haar(tor.ne, rng)) + math.sqrt(t) * rng.normal(size=(tor.ne, 4))
            s = np.linalg.norm(z, axis=1)
            d = d_matrix(tor, z)
            f = d.T @ d
            g = np.linalg.solve(f, d.T).T                                    # D F^-1
            blocks = np.einsum("eai,ebi->eab", g.reshape(tor.ne, 4, -1), d.reshape(tor.ne, 4, -1))
            radial = np.einsum("eab,eb->ea", blocks, z / s[:, None])
            worst_kernel = max(worst_kernel, float(np.max(np.abs(radial))))
            nu = np.linalg.eigvalsh(0.5 * (blocks + blocks.transpose(0, 2, 1)))
            tr1, tr2 = nu.sum(axis=1), (nu ** 2).sum(axis=1)
            worst_rank = max(worst_rank, abs(float(tr1.sum()) - 3 * tor.nv))
            st = mdl.posterior(s)
            a2 = (st["H1"] / s) ** 2
            h2 = st["H"] ** 2
            acc["omega"].append(float(np.mean(a2 * tr1)))
            acc["omega_pv"].append(float(np.mean(a2 * 3 * s ** 2 / (s[inc[tails]] ** 2).sum(axis=1))))
            acc["mixed_num"].append(float(np.sum(a2 * (tr1 - tr2))))
            acc["mixed_den"].append(float(np.sum(a2 * tr1)))
            acc["tr2"].append(float(np.mean(tr2)))
            em = matching
            acc["u1"].append(float(np.mean(a2[em] * tr1[em])))
            for k in (2, 3):
                idx = em[subsets[k]]                                         # (n_sub, k) edge indices
                w = a2[idx] * tr1[idx]
                hh = h2[idx]
                tot = np.zeros(n_sub)
                for j in range(k):
                    others = np.prod(np.delete(hh, j, axis=1), axis=1)
                    tot += w[:, j] * others
                acc["u%d" % k].append(float(np.mean(tot)))
        mean = {key: float(np.mean(val)) for key, val in acc.items()}
        sem = {key: float(np.std(val, ddof=1) / math.sqrt(n_samples)) for key, val in acc.items()}
        rho, mu, gam, tau, om = q["rho"], q["mu"], q["gamma"], q["tau"], q["omega_lb"]
        ok_chain &= (mean["omega"] + 4 * sem["omega"] >= mean["omega_pv"] - 4 * sem["omega_pv"]
                     and mean["omega_pv"] + 4 * sem["omega_pv"] >= om)
        ks = {}
        for k in (1, 2, 3):
            lower = k * om * rho ** (k - 1)
            upper = k * tau * rho ** (k - 1) + k * (k - 1) * gam ** 2 * rho ** (k - 2)
            val, err = mean["u%d" % k], sem["u%d" % k]
            ok_sandwich &= lower <= val + 4 * err and val - 4 * err <= upper
            n_t = rho ** k - mu ** k
            ks[str(k)] = {"E||T V_z||^2 (Monte Carlo)": val, "standard error": err, "proved lower bound": lower,
                          "E||T||^2": upper, "N_t(U_k)": n_t, "E||T V_z||^2/N_t": val / n_t,
                          "lower bound/N_t": lower / n_t}
        share = mean["mixed_num"] / mean["mixed_den"]
        ok_mixed &= 0.3 < share < 0.9
        rows.append({"t": t, "omega exact (Monte Carlo)": mean["omega"], "standard error": sem["omega"],
                     "one-vertex bound E[3 H'^2/sum_f s_f^2]": mean["omega_pv"], "omega_lb (Jensen, quadrature)": om,
                     "mean of sum nu_i^2 (sum nu_i = 1 on average)": mean["tr2"],
                     "share of the mixed block (I-V) T V in E||T V||^2, one-link source": share,
                     "sources U_k": ks})
    INFO["torus_beta0"] = rows
    check("HC3 radial direction z_e lies in the kernel of the edge block of V_z; sum_e tr V_ee = 3|V|",
          worst_kernel < 1e-9 and worst_rank < 1e-8, "max |V_ee z_e/|z_e|| = %.1e, rank deviation %.1e" % (worst_kernel, worst_rank))
    check("HC3 chain omega_exact >= one-vertex bound >= omega_lb (Monte Carlo, 4 standard errors)", ok_chain,
          " ".join("t=%g: %.4g >= %.4g >= %.4g" % (r_["t"], r_["omega exact (Monte Carlo)"],
                                                   r_["one-vertex bound E[3 H'^2/sum_f s_f^2]"],
                                                   r_["omega_lb (Jensen, quadrature)"]) for r_ in rows))
    check("HC3 exact vertical energy of U_1, U_2, U_3 lies between the proved lower bound and E||T||^2", ok_sandwich,
          " ".join("t=%g: " % r_["t"] + "/".join("%.3g" % r_["sources U_k"][str(k)]["E||T V_z||^2/N_t"] for k in (1, 2, 3))
                   for r_ in rows))
    check("HC3 the mixed block (I-V) T V carries most of the vertical energy of a one-link source", ok_mixed,
          " ".join("t=%g: %.3f" % (r_["t"], r_["share of the mixed block (I-V) T V in E||T V||^2, one-link source"]) for r_ in rows))


def main():
    t0 = time.time()
    models = hc1_one_link()
    hc2_signed_balance(models)
    hc3_torus(models)
    failed = [c["name"] for c in CHECKS if not c["pass"]]
    out = {"script": "high_chaos.py", "checks": len(CHECKS), "failed": len(failed), "failed_names": failed,
           "results": CHECKS, "info": INFO, "seconds": round(time.time() - t0, 1),
           "scope": "Ordinary SU(2) Wilson Perron pair at beta = 0 (independent Haar slices), exact one-link quadrature "
                    "and Monte Carlo on the 4^3 torus. Inside the stated range of (64.1) (every t > 0), outside the "
                    "physical window t <= beta. No Wilson configurations at beta > 0, no mass gap claim."}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "high_chaos.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n%d checks, %d failed, %.0f s" % (len(CHECKS), len(failed), time.time() - t0))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
