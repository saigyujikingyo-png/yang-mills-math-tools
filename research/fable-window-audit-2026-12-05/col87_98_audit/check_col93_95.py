#!/usr/bin/env python3
"""Independent checks for the cold audit of COL-93-95 (mesoscopic seam, precision clock, locality control).

Finite compact "link" models with the exact seam structure (unit vectors, pair law phi(X) phi(Y) exp(beta X.Y),
Gaussian marks on X + Y) treated by deterministic quadrature; the exactly solvable Wilson model on a circle
(d = 2), where the whole clock of COL-93/94 reduces to one single-link function; class-angle reductions of the
COL-95 control model; an Ising transfer matrix as a local model with a soft mode. No code is shared with the
audited packet.

Test ids: M = COL-93, Q and L = COL-94, C = exact clock of the d = 2 Wilson circle, N = COL-95. L8 (the barrier
profile of section 3.7 of the audit) and C3 (the product formula of Proposition J4 on a Q8 circle) run last, each on
a random stream of its own.

    python -B check_col93_95.py        (about five minutes; writes check_col93_95.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys

import numpy as np
from scipy import integrate, interpolate, special

from qlib import INFO, check


def gl(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w


def sigmoid(t):
    return 1 / (1 + np.exp(-t))


# ---------------------------------------------------------------- finite link models with Gaussian marks

class Slice:
    """Slice states are tuples of unit vectors; K(x, y) = exp(beta x.y); P g = K(phi g)/(K phi)."""

    def __init__(self, links, beta, phi):
        self.vecs = np.array([np.concatenate(v) for v in itertools.product(*links)])       # (n, d)
        self.blocks, pos = [], 0
        for l in links:
            self.blocks.append(np.arange(pos, pos + len(l[0])))
            pos += len(l[0])
        self.n, self.d, self.beta = len(self.vecs), pos, beta
        self.kern = np.exp(beta * self.vecs @ self.vecs.T)
        self.phi = phi
        kphi = self.kern @ phi
        self.p = self.kern * phi[None, :] / kphi[:, None]
        self.pi = phi * kphi / float(phi @ kphi)
        self.pair = (phi[:, None] * self.kern * phi[None, :]) / float(phi @ kphi)             # law of (X, Y)

    def ip(self, f, g):
        return float(np.sum(self.pi * f * g))

    def centred(self, w):
        w = w - float(np.sum(self.pi * w))
        return w / math.sqrt(self.ip(w, w))


def ising_link():
    return [np.array([1.0]), np.array([-1.0])]


def circle_link(npts, phase=0.0):
    return [np.array([math.cos(phase + 2 * math.pi * i / npts), math.sin(phase + 2 * math.pi * i / npts)]) for i in range(npts)]


class Marks:
    """A finite prior (weights p_i, vectors s_i) observed through Z_c = tau_c s_c + sqrt(tau_c) G_c."""

    def __init__(self, p, s, blocks):
        self.p, self.s, self.blocks = np.asarray(p, float), np.asarray(s, float), blocks
        self.smax = np.abs(self.s).max(0) + 1e-12

    def stats(self, tau_blocks, u, acc=1.0, second=False, chunk=20000):
        """E Var(U | Z); R_l = E|c_l|^2; with second=True also H_le = E|T_le|^2, D_le = E c_l^T C_le c_e.

        Trapezoid rule on a box that contains every Gaussian component up to 8.5 standard deviations, with spacing
        min(0.8 sqrt(tau), 0.16)/acc: the integrand is analytic in the strip |Im z| < pi/4 (the posterior weights have
        no pole there because |s_i - s_j| <= 4), so the error is of order exp(-2 pi (pi/4)/0.16) = 4e-14 times a
        bounded factor.  The test Q0 below measures it by halving the spacing.
        """
        d = self.s.shape[1]
        tau = np.empty(d)
        for b, t in zip(self.blocks, tau_blocks):
            tau[b] = t
        axes = []
        for c in range(d):
            sd = math.sqrt(tau[c])
            half = self.smax[c] * tau[c] + 8.5 * sd
            n = int(math.ceil(2 * half / (min(0.8 * sd, 0.16) / acc))) + 1
            x = np.linspace(-half, half, n)
            axes.append((x, np.full(n, x[1] - x[0])))
        grids = np.meshgrid(*[a[0] for a in axes], indexing="ij")
        z = np.stack([g.ravel() for g in grids], axis=1)
        wz = np.ones(len(z))
        for c, g in enumerate(np.meshgrid(*[a[1] for a in axes], indexing="ij")):
            wz = wz * g.ravel()
        nb = len(self.blocks)
        tot, eh2 = 0.0, 0.0
        rr, hh, dd = np.zeros(nb), np.zeros((nb, nb)), np.zeros((nb, nb))
        lognorm = -0.5 * float(np.sum(np.log(2 * math.pi * tau)))
        for i0 in range(0, len(z), chunk):
            zz, ww = z[i0:i0 + chunk], wz[i0:i0 + chunk]
            logn = -0.5 * (((zz[:, None, :] - tau * self.s[None, :, :]) ** 2) / tau).sum(-1) + lognorm
            dens = np.exp(logn) * self.p[None, :]
            pz = dens.sum(1)
            wgt = dens / np.maximum(pz, 1e-300)[:, None]
            mass = ww * pz
            h = wgt @ u
            m = wgt @ self.s
            cvec = wgt @ (u[:, None] * self.s) - h[:, None] * m
            tot += float(mass.sum())
            eh2 += float(np.sum(mass * h * h))
            for l, bl in enumerate(self.blocks):
                rr[l] += float(np.sum(mass * (cvec[:, bl] ** 2).sum(1)))
            if second:
                du = u[None, :] - h[:, None]
                ds = self.s[None, :, :] - m[:, None, :]
                cov = np.einsum("mi,mia,mib->mab", wgt, ds, ds)
                third = np.einsum("mi,mia,mib->mab", wgt * du, ds, ds)
                for l, bl in enumerate(self.blocks):
                    for e, be in enumerate(self.blocks):
                        hh[l, e] += float(np.sum(mass * (third[:, bl][:, :, be] ** 2).sum((1, 2))))
                        dd[l, e] += float(np.sum(mass * np.einsum("ma,mab,mb->m", cvec[:, bl], cov[:, bl][:, :, be], cvec[:, be])))
        var = float(np.sum(self.p * u * u)) - eh2
        return {"V": var, "R": rr, "H": hh, "D": dd, "mass": tot}


def pair_marks(sl):
    idx = np.array(list(itertools.product(range(sl.n), repeat=2)))
    return Marks(sl.pair[idx[:, 0], idx[:, 1]], sl.vecs[idx[:, 0]] + sl.vecs[idx[:, 1]], sl.blocks), idx


def arm_marks(sl, r):
    """States (a, x, y, b) = (X_-r, X_0, X_1, X_(r+1)); the marks see x + y only."""
    pr = np.linalg.matrix_power(sl.p, r)
    idx = np.array(list(itertools.product(range(sl.n), repeat=4)))
    a, x, y, b = idx.T
    wgt = sl.pi[a] * pr[a, x] * sl.p[x, y] * pr[y, b]
    return Marks(wgt, sl.vecs[x] + sl.vecs[y], sl.blocks), idx


# ---------------------------------------------------------------- M: COL-93

def col93(rng):
    worst = {"mass": 0.0, "931": 0.0, "v0": 0.0, "vbeta": 0.0, "ds": 0.0, "iid": 0.0, "mono": -1e9}
    comp = {"sqrt": -1e9, "934a": -1e9, "934b": -1e9, "935": -1e9, "936": -1e9, "one_line": -1e9, "auto_lo": -1e9, "auto_hi": -1e9}
    n936 = 0
    for trial in range(8):
        beta = float(rng.uniform(0.4, 2.2))
        if trial % 2 == 0:
            sl = Slice([ising_link(), ising_link()], beta, rng.uniform(0.3, 2.0, 4))
        else:
            sl = Slice([circle_link(5, 0.3)], beta, rng.uniform(0.3, 2.0, 5))
        for r in (1, 2):
            s = 2 * r + 1
            w = sl.centred(rng.standard_normal(sl.n))
            pr = np.linalg.matrix_power(sl.p, r)
            v = pr @ w
            ds = 1 - sl.ip(w, np.linalg.matrix_power(sl.p, s) @ w)
            worst["ds"] = max(worst["ds"], abs(ds - (1 - sl.ip(v, v) + sl.ip(v, v) - sl.ip(v, sl.p @ v))))
            fs = (1 - sl.ip(v, v)) / 2
            am, idx = arm_marks(sl, r)
            us = (w[idx[:, 0]] + w[idx[:, 3]]) / 2
            uv = (v[idx[:, 1]] + v[idx[:, 2]]) / 2
            nb = len(sl.blocks)
            prev = None
            for frac in (1e-7, 0.2, 0.6, 1.0):
                tau = np.full(nb, beta * frac)
                if nb == 2 and 0.1 < frac < 1:
                    tau = np.array([beta * frac, beta * frac / 3])
                st = am.stats(tau, us)
                sv = am.stats(tau, uv)
                worst["mass"] = max(worst["mass"], abs(st["mass"] - 1))
                worst["931"] = max(worst["931"], abs(st["V"] - (fs + sv["V"])))
                if frac < 1e-6:
                    worst["v0"] = max(worst["v0"], abs(st["V"] - (1 - ds / 2)))
                if frac == 1.0:
                    worst["vbeta"] = max(worst["vbeta"], abs(st["V"] - ds / 2))
                if prev is not None and np.all(tau >= prev[1]):
                    worst["mono"] = max(worst["mono"], st["V"] - prev[0])
                prev = (st["V"], tau)
            # labels: coarse cells of the two arm ends
            cells = rng.integers(0, 2, sl.n) if sl.n > 2 else np.arange(sl.n)
            key = cells[idx[:, 0]] * 2 + cells[idx[:, 3]]
            ul = np.zeros(len(us))
            for kk in np.unique(key):
                sel = key == kk
                ul[sel] = np.sum(am.p[sel] * us[sel]) / np.sum(am.p[sel])
            ue2 = float(np.sum(am.p * (us - ul) ** 2))
            for cfac in (1.0, 2.5):
                cc = cfac * ue2 / ds                                   # any constant with ||U_E||^2 <= C d_s
                ends = {}
                for name, frac in (("lo", 1e-7), ("mid", 0.5), ("hi", 1.0)):
                    tau = np.full(nb, beta * frac)
                    vs, vl = am.stats(tau, us)["V"], am.stats(tau, ul)["V"]
                    ends[name] = (vs, vl)
                    vreg = vl + cc * ds
                    comp["sqrt"] = max(comp["sqrt"], abs(math.sqrt(vs) - math.sqrt(max(vl, 0))) - math.sqrt(ue2))
                    comp["934a"] = max(comp["934a"], 0.5 * vs - vreg)
                    comp["934b"] = max(comp["934b"], vreg - (2 + 6 * cc) * vs)
                js = math.log(ends["lo"][0] / ends["hi"][0])
                jreg = math.log((ends["lo"][1] + cc * ds) / (ends["hi"][1] + cc * ds))
                comp["935"] = max(comp["935"], abs(jreg - js) - math.log(4 + 12 * cc))
                comp["one_line"] = max(comp["one_line"], ends["hi"][1] / (1 + 2 * cc) - ds)
                comp["auto_lo"] = max(comp["auto_lo"], cc * ds - (ends["hi"][1] + cc * ds))
                comp["auto_hi"] = max(comp["auto_hi"], (ends["hi"][1] + cc * ds) - (1 + 3 * cc) * ds)
                if cc * ds <= ends["lo"][0] / 4 and ends["hi"][1] > 1e-12:
                    n936 += 1
                    comp["936"] = max(comp["936"], js - math.log(ends["lo"][1] / ends["hi"][1]) - math.log(8 + 16 * cc))
        # conditional independence at tau = beta
        pm, pidx = pair_marks(sl)
        zz = rng.standard_normal((5, sl.d)) * beta
        for zpt in zz:
            lw = np.log(pm.p) + pm.s @ zpt - 0.5 * beta * (pm.s ** 2).sum(1)
            post = np.exp(lw - lw.max())
            post = (post / post.sum()).reshape(sl.n, sl.n)
            worst["iid"] = max(worst["iid"], float(np.abs(post - np.outer(post.sum(1), post.sum(0))).max()),
                               float(np.abs(post.sum(1) - post.sum(0)).max()))
    INFO["M_worst"] = worst
    INFO["M_comparison_worst"] = comp
    check("M1 quadrature of the marks is normalised", worst["mass"] < 1e-9, "max |mass - 1| = %.1e" % worst["mass"])
    check("M1 (93.1): E Var(U_s | tau, Z) = f_s + E Var(U_v | tau, Z), brute force over (X_-r, X_0, X_1, X_(r+1))",
          worst["931"] < 1e-9, "max error %.1e" % worst["931"])
    check("M1 (93.2): V_s(0) = 1 - d_s/2, V_s(beta) = d_s/2, d_s = 1 - ||P^r w||^2 + d_1(P^r w); V_s decreases in tau",
          worst["v0"] < 1e-6 and worst["vbeta"] < 1e-9 and worst["ds"] < 1e-12 and worst["mono"] <= 1e-10,
          "errors %.1e (tau -> 0), %.1e (tau = beta)" % (worst["v0"], worst["vbeta"]))
    check("M1 at tau = beta the central pair is conditionally iid given the marks", worst["iid"] < 1e-12)
    ok = True
    for d in (0.3, 1e-2, 1e-5):
        j = math.log((2 - d) / d)
        ok &= abs(2 / (1 + math.exp(j)) - d) < 1e-12
    rho = 1 - 1e-7
    drift = [math.log((2 - (1 - rho ** s)) / (1 - rho ** s)) - math.log((2 - (1 - rho)) / (1 - rho)) + math.log(s) for s in (3, 30, 300)]
    check("M2 (93.3): d_s = 2/(1 + e^J); J_s - J_1 + log s -> 0 when s d_1 -> 0", ok and max(abs(x) for x in drift) < 1e-4,
          "J_s - J_1 + log s = %.1e, %.1e, %.1e" % tuple(drift))
    ok = True
    for a_s, cst, d1a in ((0.01, 3.0, None), (1e-4, 0.5, None)):
        # a uniform J_s <= log(1/(a s)) + C gives d_1/a >= 2/(a s + e^C): check on the extremal value
        ds = 2 / (1 + math.exp(math.log(1 / a_s) + cst))
        ok &= abs(ds - 2 * a_s / (a_s + math.exp(cst))) < 1e-15
    check("M2 implication J_s <= log(1/(as)) + C  =>  d_s >= 2as/(as + e^C)  (and d_s <= s d_1)", ok)
    check("M3 93b: |sqrt V_s - sqrt V_L| <= ||U_E||; (93.4); (93.5) with any C >= ||U_E||^2/d_s",
          comp["sqrt"] <= 1e-9 and comp["934a"] <= 1e-9 and comp["934b"] <= 1e-9 and comp["935"] <= 1e-9)
    check("M3 (93.6) on the %d cases satisfying its premise" % n936, n936 >= 3 and comp["936"] <= 1e-9,
          "max J_s - J_L - log(8 + 16C) = %.3f" % comp["936"])
    check("M3 audit remarks: d_s >= V_L(beta)/(1 + 2C); C d_s <= V_reg(beta) <= (1 + 3C) d_s whatever the labels",
          comp["one_line"] <= 1e-9 and comp["auto_lo"] <= 1e-12 and comp["auto_hi"] <= 1e-9)


# ---------------------------------------------------------------- L: COL-94

def clock_x(x0, u, beta):
    k = math.exp(u / beta)
    return k * x0 / (1 - x0 + k * x0)


def clock_density(tau, u, beta):
    k, x = math.exp(u / beta), tau / beta
    return 6 * k * k * x * (1 - x) / (beta * (k + (1 - k) * x) ** 4)


def clock_score(tau, u, beta):
    k, x = math.exp(u / beta), tau / beta
    return (4 * x / (k + (1 - k) * x) - 2) / beta


def col94(rng):
    worst = {"norm": 0.0, "cdf": 0.0, "score": 0.0, "score0": 0.0, "amax": 0.0, "amean": 0.0, "cont": 0.0, "tail": -1e9, "bint": 0.0, "bprime": 0.0}
    for beta in (0.7, 2.5, 9.0):
        for ub in (-5.0, -1.0, 0.0, 0.8, 4.0):
            u = ub * beta
            k = math.exp(u / beta)
            pts = [0, beta * k / (1 + k)] + [beta]
            norm = integrate.quad(clock_density, 0, beta, args=(u, beta), points=pts[1:2], limit=400, epsabs=1e-12, epsrel=1e-12)[0]
            worst["norm"] = max(worst["norm"], abs(norm - 1))
            mean_a = integrate.quad(lambda t: clock_score(t, u, beta) * clock_density(t, u, beta), 0, beta, points=pts[1:2],
                                    limit=400, epsabs=1e-12, epsrel=1e-12)[0]
            worst["amean"] = max(worst["amean"], abs(mean_a) * beta)
            for x0 in rng.uniform(0.02, 0.98, 6):
                tau = beta * clock_x(x0, u, beta)
                x = tau / beta
                cdf = integrate.quad(clock_density, 0, tau, args=(u, beta), limit=400, epsabs=1e-13, epsrel=1e-12)[0]
                worst["cdf"] = max(worst["cdf"], abs(cdf - (3 * x0 ** 2 - 2 * x0 ** 3)))
                hh = 1e-5 * beta
                fd = (math.log(clock_density(tau, u + hh, beta)) - math.log(clock_density(tau, u - hh, beta))) / (2 * hh)
                worst["score"] = max(worst["score"], abs(fd - clock_score(tau, u, beta)) * beta)
                worst["score0"] = max(worst["score0"], abs(clock_score(tau, u, beta) - (4 * x0 - 2) / beta) * beta)
                worst["amax"] = max(worst["amax"], abs(clock_score(tau, u, beta)) * beta)
                vp = lambda t, uu: (t / beta) * (1 - t / beta) * clock_density(t, uu, beta)
                ht = 1e-4 * min(tau, beta - tau)
                du_p = (clock_density(tau, u + hh, beta) - clock_density(tau, u - hh, beta)) / (2 * hh)
                dt_flux = (vp(tau + ht, u) - vp(tau - ht, u)) / (2 * ht)
                worst["cont"] = max(worst["cont"], abs(du_p + dt_flux) / (abs(du_p) + abs(dt_flux) + 1e-300))
                y = math.log(x0 / (1 - x0))
                b = sigmoid(u / beta) * (1 - sigmoid(u / beta))
                worst["tail"] = max(worst["tail"], x * (1 - x) / b - math.exp(abs(y)))
            th = beta * sigmoid(u / beta)
            bfun = lambda uu: sigmoid(uu / beta) * (1 - sigmoid(uu / beta))
            worst["bprime"] = max(worst["bprime"], abs((bfun(u + 1e-5) - bfun(u - 1e-5)) / 2e-5 / bfun(u) - (1 - 2 * th / beta) / beta) * beta)
        worst["bint"] = max(worst["bint"], abs(integrate.quad(lambda uu: sigmoid(uu / beta) * (1 - sigmoid(uu / beta)), -60 * beta, 60 * beta,
                                                             limit=400)[0] - beta) / beta)
    ey = integrate.quad(lambda x: 6 * x * (1 - x) * x / (1 - x), 0, 1)[0]
    INFO["L1_worst"] = worst
    check("L1 logit-Beta(2,2) clock: density p_u, its CDF, score a = (4x/D - 2)/beta = (4 sigma(Y) - 2)/beta, |a| <= 2/beta, E a = 0",
          worst["norm"] < 1e-9 and worst["cdf"] < 1e-9 and worst["score"] < 1e-6 and worst["score0"] < 1e-12
          and worst["amax"] <= 2 + 1e-12 and worst["amean"] < 1e-9, "max beta|a| = %.4f" % worst["amax"])
    check("L1 continuity equation, v/b <= e^|Y|, E e^Y = 2, int b = beta, b'/b = (1 - 2 theta/beta)/beta",
          worst["cont"] < 1e-6 and worst["tail"] <= 1e-12 and abs(ey - 2) < 1e-10 and worst["bint"] < 1e-9 and worst["bprime"] < 1e-6,
          "relative residual of the continuity equation %.1e" % worst["cont"])

    # L2: (94.1) by finite differences, three block structures
    worst = {"dV": 0.0, "dR": 0.0, "grad": 0.0, "hess": 0.0, "quad": 0.0}
    models = []
    beta = 1.3
    models.append((Slice([ising_link(), ising_link()], beta, rng.uniform(0.4, 1.8, 4)), np.array([0.5, 0.9])))
    models.append((Slice([circle_link(5, 0.2)], beta, rng.uniform(0.4, 1.8, 5)), np.array([0.7])))
    models.append((Slice([ising_link(), circle_link(4, 0.4)], beta, rng.uniform(0.4, 1.8, 8)), np.array([0.6, 0.35])))
    for sl, tau in models:
        pm, idx = pair_marks(sl)
        u = rng.standard_normal(len(pm.p))
        base = pm.stats(tau, u, second=True)
        if sl.d <= 2:                                              # Q0: the quadrature error, measured by halving the spacing
            fine = pm.stats(tau, u, acc=2.0, second=True)
            worst["quad"] = max(worst["quad"], abs(fine["V"] - base["V"]), float(np.abs(fine["R"] - base["R"]).max()),
                                float(np.abs(fine["H"] - base["H"]).max()), float(np.abs(fine["D"] - base["D"]).max()),
                                abs(base["mass"] - 1))
        hstep = 2e-4
        for e in range(len(tau)):
            tp, tm = tau.copy(), tau.copy()
            tp[e] += hstep
            tm[e] -= hstep
            sp, sm = pm.stats(tp, u), pm.stats(tm, u)
            worst["dV"] = max(worst["dV"], abs((sp["V"] - sm["V"]) / (2 * hstep) + base["R"][e]))
            for l in range(len(tau)):
                worst["dR"] = max(worst["dR"], abs((sp["R"][l] - sm["R"][l]) / (2 * hstep) - (base["H"][l, e] - 2 * base["D"][l, e])))
        # c = grad_z h and T = Hess_z h in the natural coordinates of the marks
        tfull = np.empty(sl.d)
        for b, t in zip(sl.blocks, tau):
            tfull[b] = t

        def post(zpt):
            lw = np.log(pm.p) + pm.s @ zpt - 0.5 * (tfull * pm.s ** 2).sum(1)
            w = np.exp(lw - lw.max())
            return w / w.sum()

        for zpt in rng.standard_normal((3, sl.d)):
            w = post(zpt)
            h = float(w @ u)
            m = w @ pm.s
            cvec = w @ (u[:, None] * pm.s) - h * m
            third = np.einsum("i,ia,ib->ab", w * (u - h), pm.s - m, pm.s - m)
            hh = 1e-4
            grad = np.array([(post(zpt + hh * np.eye(sl.d)[c]) @ u - post(zpt - hh * np.eye(sl.d)[c]) @ u) / (2 * hh) for c in range(sl.d)])
            hess = q.num_hess(lambda zz: float(post(zz) @ u), zpt, 3e-4)
            worst["grad"] = max(worst["grad"], float(np.abs(grad - cvec).max()))
            worst["hess"] = max(worst["hess"], float(np.abs(hess - third).max()))
    INFO["L2_worst"] = worst
    check("Q0 trapezoid quadrature of the marks: halving the spacing changes V, R, H, D by less than 1e-10", worst["quad"] < 1e-10,
          "max change %.1e" % worst["quad"])
    check("L2 (94.1): d V_U/d tau_e = -R_e and d R_l/d tau_e = H_le - 2 D_le (scalar, 2x2 and mixed blocks, l = e included)",
          worst["dV"] < 2e-6 and worst["dR"] < 2e-5, "max errors %.1e, %.1e" % (worst["dV"], worst["dR"]))
    check("L2 in the coordinates Z = tau S + sqrt(tau) G: grad_z E[U|Z] = Cov(U, S|Z), Hess_z = third cumulant",
          worst["grad"] < 1e-7 and worst["hess"] < 1e-5, "max errors %.1e, %.1e" % (worst["grad"], worst["hess"]))

    # L3: averaged clock: score identity, by-parts form with acceleration, mask split, local price
    sl = Slice([ising_link(), ising_link()], 1.3, np.array([1.0, 1.0, 1.0, 1.0]) * rng.uniform(0.6, 1.5, 4))
    beta = sl.beta
    pm, idx = pair_marks(sl)
    u_src = rng.standard_normal(len(pm.p))
    xb, wb = gl(20, 0.0, 1.0)            # the by-parts identities are exact for the exact outer integral: 14 nodes leave 1e-6
    wb = wb * 6 * xb * (1 - xb)

    def averaged(u, nodes=None):
        xq, wq = (xb, wb) if nodes is None else nodes
        out = {"V": 0.0, "R": 0.0, "score": 0.0, "N": 0.0, "F": 0.0, "byparts_far": 0.0, "byparts_diag": 0.0, "A": 0.0}
        for i, j in itertools.product(range(len(xq)), repeat=2):
            x = np.array([clock_x(xq[i], u, beta), clock_x(xq[j], u, beta)])
            tau = beta * x
            v = x * (1 - x)
            a = np.array([(4 * xq[i] - 2) / beta, (4 * xq[j] - 2) / beta])
            st = pm.stats(tau, u_src, second=True)
            wt = wq[i] * wq[j]
            out["V"] += wt * st["V"]
            out["R"] += wt * float(v @ st["R"])
            out["score"] += wt * float(v @ st["R"]) * a.sum()
            out["N"] += wt * float(np.sum(v * st["R"] * a))
            out["F"] += wt * float(v[0] * st["R"][0] * a[1] + v[1] * st["R"][1] * a[0])
            g = st["H"] - 2 * st["D"]
            out["byparts_far"] += wt * float(v[0] * v[1] * (g[0, 1] + g[1, 0]))
            out["byparts_diag"] += wt * float(v[0] ** 2 * g[0, 0] + v[1] ** 2 * g[1, 1])
            out["A"] += wt * float(np.sum(v * (1 - 2 * x) / beta * st["R"]))
        return out

    worst = {"dV": 0.0, "dR": 0.0, "far": 0.0, "diag": 0.0, "price": -1e9, "acc": -1e9, "ode": 0.0}
    rows = []
    for ub in (-2.0, -0.5, 0.4, 1.5):
        u = ub * beta
        hu = 0.01 * beta
        c0, cp, cm = averaged(u), averaged(u + hu), averaged(u - hu)
        dv, dr = (cp["V"] - cm["V"]) / (2 * hu), (cp["R"] - cm["R"]) / (2 * hu)
        worst["dV"] = max(worst["dV"], abs(dv + c0["R"]) / c0["R"])
        worst["dR"] = max(worst["dR"], abs(dr - c0["score"]) / c0["R"] * beta)
        worst["far"] = max(worst["far"], abs(c0["F"] - c0["byparts_far"]) / c0["R"] * beta)
        worst["diag"] = max(worst["diag"], abs(c0["N"] - (c0["byparts_diag"] + c0["A"])) / c0["R"] * beta)
        worst["price"] = max(worst["price"], abs(c0["N"]) - 2 / beta * c0["R"])
        worst["acc"] = max(worst["acc"], abs(c0["A"]) - c0["R"] / beta)
        b = float(sigmoid(u / beta) * (1 - sigmoid(u / beta)))
        bp = b * (1 - 2 * float(sigmoid(u / beta))) / beta
        g_of = lambda cc, uu: cc["R"] / (float(sigmoid(uu / beta) * (1 - sigmoid(uu / beta))) * cc["V"])
        gprime = (g_of(cp, u + hu) - g_of(cm, u - hu)) / (2 * hu)
        gg = g_of(c0, u)
        worst["ode"] = max(worst["ode"], abs(gprime - (b * gg * gg + (c0["N"] + c0["F"]) / (b * c0["V"]) - bp / b * gg)) / max(gg, 1e-9) * beta)
        rows.append({"u/beta": ub, "V": c0["V"], "R": c0["R"], "N_U": c0["N"], "F_U": c0["F"], "A_U": c0["A"], "G": gg})
    INFO["L3_rows"] = rows
    INFO["L3_worst"] = worst
    check("L3 averaged clock: V' = -R and R' = E[sum_l v_l R_l sum_e a_e] (score identity)",
          worst["dV"] < 1e-4 and worst["dR"] < 2e-3, "relative errors %.1e, %.1e" % (worst["dV"], worst["dR"]))
    # the residual of the by-parts identities is the error of the outer rule; it is largest at u = 1.5 beta
    x28, w28 = gl(28, 0.0, 1.0)
    c28 = averaged(1.5 * beta, (x28, w28 * 6 * x28 * (1 - x28)))
    fine = max(abs(c28["F"] - c28["byparts_far"]), abs(c28["N"] - (c28["byparts_diag"] + c28["A"]))) / c28["R"] * beta
    INFO["L3_byparts_28_nodes"] = fine
    check("L3 (94.4): far part = sum_(l != e) E[v_l v_e (H_le - 2 D_le)]; local part = diagonal blocks + acceleration A_U",
          worst["far"] < 1e-5 and worst["diag"] < 1e-5 and fine < 1e-6 and fine < 0.1 * max(worst["far"], worst["diag"]),
          "errors %.1e, %.1e with 20 clock nodes, %.1e with 28 nodes at the worst clock time (units of R/beta)"
          % (worst["far"], worst["diag"], fine))
    check("L3 (94.3) price |N_U| <= (2 D0/beta) R with D0 = 1, |A_U| <= R/beta, and the identity (94.6) for G",
          worst["price"] <= 1e-12 and worst["acc"] <= 1e-12 and worst["ode"] < 5e-3)
    # end values of the rate of the randomised clock
    g_at = lambda cc, uu: cc["R"] / (float(sigmoid(uu / beta) * (1 - sigmoid(uu / beta))) * cc["V"])
    mean_u = float(np.sum(pm.p * u_src))
    cov0 = (pm.p * (u_src - mean_u)) @ pm.s
    var_u = float(np.sum(pm.p * (u_src - mean_u) ** 2))
    st_end = pm.stats(np.array([beta, beta]), u_src)
    g_minus, g_plus = 2 * float(cov0 @ cov0) / var_u, 2 * float(st_end["R"].sum()) / st_end["V"]
    # the left end is approached slowly, like k log(1/k) with k = e^(u/beta), because E e^(2Y) diverges logarithmically
    num_m9, num_minus, num_plus = (g_at(averaged(-9 * beta), -9 * beta), g_at(averaged(-14 * beta), -14 * beta),
                                   g_at(averaged(9 * beta), 9 * beta))
    INFO["L3_end_values"] = {"G(-inf)": g_minus, "numerical at u = -9 beta": num_m9, "numerical at u = -14 beta": num_minus,
                             "G(+inf)": g_plus, "numerical at u = 9 beta": num_plus}
    check("L3 end values: G(-inf) = 2 sum_l |Cov(U, S_l)|^2/Var U and G(+inf) = 2 R_sync(beta)/V(beta) (E e^Y = E e^-Y = 2)",
          abs(num_minus / g_minus - 1) < 2e-3 and abs(num_plus / g_plus - 1) < 2e-3
          and abs(num_minus / g_minus - 1) < 0.2 * abs(num_m9 / g_minus - 1),
          "%.4f (u = -9 beta), %.4f (u = -14 beta) against %.4f; %.4f against %.4f" % (num_m9, num_minus, g_minus, num_plus, g_plus))
    # invariance kills the first-order response at zero precision
    sl2 = Slice([ising_link(), ising_link()], 1.1, np.array([0.7, 1.9, 0.7, 1.9]))      # phi depends on the second link only
    pm2, idx2 = pair_marks(sl2)
    x1, y1 = sl2.vecs[idx2[:, 0], 0], sl2.vecs[idx2[:, 1], 0]
    x2, y2 = sl2.vecs[idx2[:, 0], 1], sl2.vecs[idx2[:, 1], 1]
    inv = x1 * y1 + 0.3 * x2 - 0.8 * x2 * y2
    cov1 = float(np.sum(pm2.p * inv * (x1 + y1)) - np.sum(pm2.p * inv) * np.sum(pm2.p * (x1 + y1)))
    r_a = pm2.stats(np.array([1e-5, 1e-5]), inv)["R"]
    r_b = pm2.stats(np.array([1e-6, 1e-6]), inv)["R"]
    check("L3 a source invariant under the sign flip of a link in both slices has Cov(U, S_e) = 0, so R_e(tau) = O(tau) at zero "
          "precision, while a link without that invariance has R_e(0) > 0",
          abs(cov1) < 1e-13 and r_a[0] < 5e-5 and abs(r_a[0] / r_b[0] - 10) < 0.01 and r_a[1] > 1e-4 and abs(r_a[1] / r_b[1] - 1) < 1e-3,
          "R_1 = %.2e, %.2e at tau = 1e-5, 1e-6; R_2 = %.3f" % (r_a[0], r_b[0], r_a[1]))

    # L5: barrier comparison (94.8) and damping (94.10)
    beta, a_bar = 3.0, 1.4
    worst = {"bar": -1e9, "damp": -1e9}
    for trial in range(40):
        ph = rng.uniform(0, 6.28, 4)
        amp = rng.uniform(0, 3, 2)
        gam = float(rng.uniform(0.3, 2.0))
        with_err = trial % 2 == 1
        bf = lambda uu: float(sigmoid(uu / beta) * (1 - sigmoid(uu / beta)))
        lam = lambda uu: amp[0] * math.sin(0.7 * uu + ph[0]) + amp[1] * math.sin(0.23 * uu + ph[1])
        err = lambda uu: (0.4 * math.exp(-((uu - 3 * math.sin(ph[2])) / 2.0) ** 2)) if with_err else 0.0

        def rhs(uu, y):
            g = y[0]
            coeff = bf(uu) * g + lam(uu)
            if with_err and g > a_bar:
                coeff = min(coeff, -gam * bf(uu))                 # damping on the excess region
            slack = rng.uniform(0, 0.2) * 0                        # equality case is the extremal one
            return [coeff * (g - a_bar) + err(uu) - slack, bf(uu) * g]

        sol = integrate.solve_ivp(rhs, (-40 * beta, 40 * beta), [a_bar * rng.uniform(0.0, 0.9), 0.0], rtol=1e-9, atol=1e-11, max_step=0.2)
        gmax, jl = float(sol.y[0].max()), float(sol.y[1][-1])
        if not with_err:
            worst["bar"] = max(worst["bar"], gmax - a_bar, jl - a_bar * beta)
        else:
            eint = integrate.quad(err, -40 * beta, 40 * beta, limit=400)[0]
            worst["damp"] = max(worst["damp"], jl - (a_bar * beta + eint / gam))
    check("L5 (94.8) => G <= A and J_L <= A beta; (94.10) J_L <= A beta + (1/gamma) int e", worst["bar"] <= 1e-6 and worst["damp"] <= 1e-6)
    b0 = 11 / (24 * math.pi ** 2)
    check("L6 one-loop slope for SU(2): log(1/(a Lambda)) = beta/(8 b_0) = (3 pi^2/11) beta",
          abs(1 / (8 * b0) - 3 * math.pi ** 2 / 11) < 1e-12, "3 pi^2/11 = %.4f" % (3 * math.pi ** 2 / 11))


def jump_index(rng):
    """L7: the synchronous rate G(t) = R(t)/V(t) = E|Cov(U, S|Z_t)|^2 / E Var(U|Z_t) for a jump seam and a diffusive seam."""

    def sync_clock(sl, w, ts):
        pm, idx = pair_marks(sl)
        u = (w[idx[:, 0]] + w[idx[:, 1]]) / 2
        out = []
        for t in ts:
            st = pm.stats(np.full(len(sl.blocks), t), u)
            out.append((t, st["V"], float(st["R"].sum())))
        return out

    rows, ok_ising = [], True
    for beta in (3.0, 5.0):
        sl = Slice([ising_link()], beta, np.ones(2))
        w = sl.centred(np.array([1.0, -1.0]))
        d = 1 - sl.ip(w, sl.p @ w)
        res = sync_clock(sl, w, [beta * f for f in (0.25, 0.5, 0.75, 1.0)])
        j = math.log((2 - d) / d)
        ratio, suptg = res[1][1] / res[3][1], max(t * r / v for t, v, r in res)
        ok_ising &= abs(j - 2 * beta) < 1e-9 and abs(res[3][1] - d / 2) < 1e-12 and ratio > math.exp(0.7 * beta) and suptg > 0.6 * beta
        rows.append({"seam": "Ising link", "beta": beta, "d_1": d, "J": j, "V(beta/2)/V(beta)": ratio, "sup t G": suptg,
                     "G at t/beta = 1/4, 1/2, 3/4, 1": [r / v for t, v, r in res]})
    beta, npts = 6.0, 32
    sl = Slice([circle_link(npts)], beta, np.ones(npts))
    w = sl.centred(np.cos(2 * math.pi * np.arange(npts) / npts))
    d = 1 - sl.ip(w, sl.p @ w)
    res = sync_clock(sl, w, [beta * f for f in (0.25, 0.5, 1.0)])
    ratio, suptg = res[1][1] / res[2][1], max(t * r / v for t, v, r in res)
    rows.append({"seam": "circle link with 32 points", "beta": beta, "d_1": d, "J": math.log((2 - d) / d), "V(beta/2)/V(beta)": ratio,
                 "sup t G": suptg, "G at t/beta = 1/4, 1/2, 1": [r / v for t, v, r in res]})
    INFO["L7_rows"] = rows
    check("L7 jump seam (one Ising link): J = 2 beta exactly, V(beta/2)/V(beta) > e^(0.7 beta) and sup t G > 0.6 beta",
          ok_ising, "V(beta/2)/V(beta) = %.1f (beta = 3), %.1f (beta = 5)" % (rows[0]["V(beta/2)/V(beta)"], rows[1]["V(beta/2)/V(beta)"]))
    check("L7 diffusive seam (circle link, beta = 6): V(beta/2)/V(beta) < 2.2 and t G(t) < 1.1 at t = beta/4, beta/2, beta",
          abs(res[2][1] - d / 2) < 1e-12 and ratio < 2.2 and suptg < 1.1, "V(beta/2)/V(beta) = %.3f, sup t G = %.3f" % (ratio, suptg))


# ---------------------------------------------------------------- C: exact clock of the Wilson circle (d = 2)

def mu_link(beta, tau, nz=700, na=500):
    """One link pair (X, Y) ~ exp(beta X.Y) on S^3 x S^3 observed through Z = tau (X + Y) + sqrt(tau) G.

    Returns mu = E|E[X | Z]|^2, its derivative mu' = E||Cov(X, X + Y | Z)||_HS^2 (computed directly, not by differences),
    the mass of the quadrature and E|E[X.z | Z] - E[Y.z | Z]| (zero by exchangeability; tests the conditional law of Y).
    """
    zs, wz = gl(nz, 0.0, 2 * tau + 10 * math.sqrt(tau))
    al, wa = gl(na, 0.0, math.pi)
    c = np.cos(al)[None, :]
    hw = (wa * (2 / math.pi) * np.sin(al) ** 2)[None, :]
    z = zs[:, None]
    kap = np.maximum(np.sqrt((beta - tau) ** 2 + z ** 2 + 2 * (beta - tau) * z * c), 1e-12)     # Y | X, Z is vMF(kap)
    i1 = special.ive(1, kap)
    expo = z * c + np.log(2 * i1 / kap) + kap - z ** 2 / (2 * tau) - tau - (beta + math.log(2 * special.ive(1, beta) / beta))
    wgt = hw * np.exp(expo)
    nn = wgt.sum(1)
    post = wgt / np.maximum(nn, 1e-300)[:, None]
    a_k = special.ive(2, kap) / i1
    ybar = a_k * ((beta - tau) * c + z) / kap                 # E[Y.zhat | X, Z]
    xy = a_k * ((beta - tau) + z * c) / kap                   # E[X.Y | X, Z]
    m = (post * c).sum(1)
    cs = (post * c * (c + ybar)).sum(1)                       # E[(X.zhat)(S.zhat) | Z]
    alpha = cs - 2 * m * m                                    # Cov(X, S | Z) = alpha zhat zhat^T + gamma (I - zhat zhat^T)
    gamma = (1 + (post * xy).sum(1) - cs) / 3
    rad = 2 * math.pi ** 2 * zs ** 3 * (2 * math.pi * tau) ** -2 * nn
    return (float(np.sum(wz * rad * m * m)), float(np.sum(wz * rad * (alpha ** 2 + 3 * gamma ** 2))), float(np.sum(wz * rad)),
            float(np.sum(wz * rad * np.abs(m - (post * ybar).sum(1)))))


def wilson_clock(rng):
    worst = {"norm": 0.0, "end": 0.0, "mono": -1e9, "exch": 0.0, "deriv": 0.0}
    for beta in (1.0, 6.0, 30.0):
        prev = 0.0
        for frac in (0.02, 0.1, 0.3, 0.6, 1.0):
            mu, dmu, mass, exch = mu_link(beta, beta * frac)
            worst["norm"] = max(worst["norm"], abs(mass - 1))
            worst["exch"] = max(worst["exch"], exch)
            worst["mono"] = max(worst["mono"], prev - mu)
            prev = mu
            if frac < 1:
                hh = 1e-4 * beta * frac
                fd = (mu_link(beta, beta * frac + hh)[0] - mu_link(beta, beta * frac - hh)[0]) / (2 * hh)
                worst["deriv"] = max(worst["deriv"], abs(fd / dmu - 1))
        worst["end"] = max(worst["end"], abs(prev - special.ive(2, beta) / special.ive(1, beta)))
    INFO["C1_worst"] = worst
    check("C1 single link: mu(tau) = E|E[X|Z]|^2 is increasing, mu(beta) = I_2(beta)/I_1(beta) (the seam identity), and "
          "mu' = E||Cov(X, S|Z)||^2 agrees with the difference quotient",
          worst["norm"] < 1e-8 and worst["end"] < 1e-8 and worst["mono"] <= 0 and worst["exch"] < 1e-10 and worst["deriv"] < 1e-5,
          "max |mu(beta) - k_beta| = %.1e, relative error of mu' %.1e" % (worst["end"], worst["deriv"]))
    # Monte Carlo cross-check of the posterior mean (Nishimori identity E X.E[X|Z] = E|E[X|Z]|^2)
    beta, tau, nmc = 6.0, 2.0, 400000
    x = q.qunit(rng, nmc)
    y = np.empty_like(x)
    for i0 in range(0, nmc, 50000):
        blk = x[i0:i0 + 50000]
        e0 = q.vmf_s3(rng, beta, np.array([1.0, 0, 0, 0]), len(blk))
        y[i0:i0 + 50000] = q.qmul(blk, e0)
    z = tau * (x + y) + math.sqrt(tau) * rng.standard_normal((nmc, 4))
    zn = np.linalg.norm(z, axis=1)
    zs = np.linspace(0, zn.max() * 1.001, 1500)
    al, wa = gl(500, 0.0, math.pi)
    c = np.cos(al)
    hw = wa * (2 / math.pi) * np.sin(al) ** 2
    kap = np.maximum(np.sqrt((beta - tau) ** 2 + zs[:, None] ** 2 + 2 * (beta - tau) * zs[:, None] * c[None, :]), 1e-12)
    wgt = hw[None, :] * np.exp(zs[:, None] * (c[None, :] - 1) + np.log(2 * special.ive(1, kap) / kap) + kap - (beta - tau) - zs[:, None])
    mfun = (wgt * c[None, :]).sum(1) / wgt.sum(1)
    mz = np.interp(zn, zs, mfun)
    lhs = np.sum(x * z, axis=1) / zn * mz
    mu_mc, se = float(lhs.mean()), float(lhs.std() / math.sqrt(nmc))
    mu_q = mu_link(beta, tau)[0]
    mu_mc2 = float((mz ** 2).mean())
    INFO["C1_mc"] = {"E X.E[X|Z]": mu_mc, "se": se, "E|E[X|Z]|^2 (sample)": mu_mc2, "quadrature": mu_q}
    check("C1 Monte Carlo: E[X . E[X|Z]] = E|E[X|Z]|^2 = quadrature value (beta = 6, tau = 2)",
          abs(mu_mc - mu_q) < 4 * se + 1e-4 and abs(mu_mc2 - mu_q) < 5e-3, "%.5f +- %.5f, %.5f, %.5f" % (mu_mc, se, mu_mc2, mu_q))

    # the whole clock for the holonomy source w = tr H on a circle of N links (lag s = 2r + 1):
    #     V_s(tau) = (1 + k^(N s))/2 - k^(2 N r) prod_e mu(tau_e)
    rows = []
    ok = {"mass": True, "ends": True, "J": True, "init1": True, "initN": True, "supN": True, "term": True, "wiener": True,
          "sync": True, "ceil": True, "lossy": True}
    cases = ((10.0, 1, 0), (40.0, 1, 0), (40.0, 1, 3), (40.0, 4, 0), (160.0, 1, 0), (160.0, 4, 1), (160.0, 16, 0), (640.0, 4, 0),
             (2560.0, 16, 1))
    for beta, n_links, r in cases:
        s = 2 * r + 1
        k = special.ive(2, beta) / special.ive(1, beta)
        lg = np.linspace(-16.0, 12.0, 113)
        xs = sigmoid(lg)
        vals = np.array([mu_link(beta, beta * x, nz=500, na=400) for x in xs])
        mus, dmus = vals[:, 0], vals[:, 1]
        ok["mass"] &= float(np.abs(vals[:, 2] - 1).max()) < 1e-9
        ds = 1 - k ** (n_links * s)
        j_exact = math.log((2 - ds) / ds)
        pref = k ** (2 * n_links * r)
        # synchronous clock, on the grid points only (no interpolation)
        t = beta * xs
        v_sync = (1 + k ** (n_links * s)) / 2 - pref * mus ** n_links
        g_sync = pref * n_links * mus ** (n_links - 1) * dmus / v_sync
        tg = t * g_sync
        ok["sync"] &= float(tg.max()) <= 1.0
        ok["ceil"] &= float(np.max(v_sync * t / (beta * ds / 2))) <= 1 + 1e-4          # last grid point is beta (1 - 6e-6)
        # randomised clock: tau_e = beta sigma(u/beta + Y_e), sigma(Y) ~ Beta(2,2)
        sp_mu = interpolate.CubicSpline(lg, np.log(mus))
        sp_d = interpolate.CubicSpline(lg, np.log(dmus))

        def mu_of(x):
            ll = np.log(x / (1 - x))
            lc = np.clip(ll, lg[0], lg[-1])
            mu, dmu = np.exp(sp_mu(lc)), np.exp(sp_d(lc))
            tau, tauc = beta * x, beta * sigmoid(lc)
            mu = np.where(ll < lg[0], mu * tau / tauc, np.where(ll > lg[-1], mu + dmu * (tau - tauc), mu))
            return mu, dmu

        x0, w0 = gl(200, 0.0, 1.0)
        w0 = w0 * 6 * x0 * (1 - x0)
        ulo = -(13 + math.log(beta)) * beta                       # mean precision 2 e^-13 at the left end, whatever beta
        us = np.linspace(ulo, 13 * beta, int(round((13 * beta - ulo) / (0.05 * beta))) + 1)
        vv, gg = np.empty(len(us)), np.empty(len(us))
        for i, u in enumerate(us):
            kk = math.exp(u / beta)
            x = np.clip(kk * x0 / (1 - x0 + kk * x0), 1e-17, 1 - 1e-16)
            mu, dmu = mu_of(x)
            mubar, dmubar = float(np.sum(w0 * mu)), float(np.sum(w0 * x * (1 - x) * dmu))
            vv[i] = (1 + k ** (n_links * s)) / 2 - pref * mubar ** n_links
            bb = float(sigmoid(u / beta) * (1 - sigmoid(u / beta)))
            gg[i] = pref * n_links * mubar ** (n_links - 1) * dmubar / (bb * vv[i])
        th = beta * sigmoid(us / beta)
        bb = sigmoid(us / beta) * (1 - sigmoid(us / beta))
        j_num = float(np.sum(0.5 * (bb[1:] * gg[1:] + bb[:-1] * gg[:-1]) * np.diff(us)))
        diag = {"V(+inf) rel": abs(vv[-1] - ds / 2) / ds, "V(-inf) abs": abs(vv[0] - (1 - ds / 2)), "J quadrature": abs(j_num - j_exact),
                "J ends": abs(math.log(vv[0] / vv[-1]) - j_exact)}
        ok["ends"] &= diag["V(+inf) rel"] < 1e-4 and diag["V(-inf) abs"] < 1e-4
        ok["J"] &= diag["J quadrature"] < 5e-3 and diag["J ends"] < 5e-4
        imax = int(np.argmax(gg))
        if n_links == 1:
            g_init = pref * (1 + k) ** 2 / (1 + k ** s)               # 2 |Cov(U, S)|^2 / Var U
            diag["G(-inf) ratio"] = gg[0] / g_init
            ok["init1"] &= abs(gg[0] / g_init - 1) < 1e-2
        else:
            diag["G(-inf)"] = float(gg[0])
            ok["initN"] &= gg[0] < 1e-4
            ok["supN"] &= 0.3 < n_links * gg[imax] < 0.75 and 0.3 < th[imax] / n_links < 1.6
            ok["lossy"] &= gg[imax] * beta > 1.5 * j_exact
        diag["G(+inf) ratio"] = float(gg[-1] / (2 * g_sync[-1]))
        ok["term"] &= abs(gg[-1] / (2 * g_sync[-1]) - 1) < 1e-2          # G(+inf) = 2 R_sync(beta)/V(beta)
        locked = (th > 30 * n_links) & (th < 0.999 * beta)
        dev = np.abs(gg[locked] * th[locked] * (1 + (2 * r - 1) * th[locked] / (2 * beta)) - 1) if locked.sum() > 2 else None
        if beta / n_links >= 100:
            ok["wiener"] &= dev is not None and float(dev.max()) < 0.15
        rows.append({"beta": beta, "N": n_links, "r": r, "d_s": ds, "J_s": j_exact, "sup_G": float(gg[imax]),
                     "theta_at_sup": float(th[imax]), "N*sup_G": n_links * float(gg[imax]), "sup_G*beta/J_s": float(gg[imax]) * beta / j_exact,
                     "G(-inf)": float(gg[0]), "G(+inf)*beta": float(gg[-1]) * beta, "sync: sup t*G": float(tg.max()), "diagnostics": diag,
                     "sync: G(beta)*beta*s": float(g_sync[-1]) * beta * s, "sync: V(beta/2)/V(beta)": float(np.interp(0.0, lg, v_sync) / (ds / 2)),
                     "random clock: max |G theta (1 + (2r-1) theta/(2 beta)) - 1| for 30 N < theta < beta": None if dev is None else float(dev.max())})
    INFO["C2_table"] = rows
    check("C2 Wilson circle, holonomy source, randomised clock: V(-inf) = 1 - d_s/2, V(+inf) = d_s/2 and int b G du = "
          "log((2 - d_s)/d_s), with G computed from mu and mu' (no numerical differentiation)", ok["mass"] and ok["ends"] and ok["J"])
    check("C2 end values of the rate: G(-inf) = 2|Cov(U, S)|^2/Var U (= k^(2r)(1 + k)^2/(1 + k^s) for one link, 0 for N >= 2), "
          "G(+inf) = 2 R_sync(beta)/V(beta)", ok["init1"] and ok["initN"] and ok["term"],
          "G(+inf) beta: " + ", ".join("%.2f" % r["G(+inf)*beta"] for r in rows))
    check("C2 shape for N >= 2: sup G = c/N with 0.3 < c < 0.75, attained at mean precision between 0.3 N and 1.6 N; a "
          "u-independent barrier A >= sup G gives A beta > 1.5 J_s in every case", ok["supN"] and ok["lossy"],
          "N sup G: " + ", ".join("%.2f" % r["N*sup_G"] for r in rows if r["N"] > 1) + "; sup G beta/J_s: "
          + ", ".join("%.1f" % r["sup_G*beta/J_s"] for r in rows if r["N"] > 1))
    check("C2 Wiener range of the randomised clock (beta/N >= 100): G theta (1 + (2r - 1) theta/(2 beta)) = 1 within 15% for "
          "30 N < theta < beta", ok["wiener"])
    check("C2 synchronous clock: t G(t) <= 1 on the whole grid in all nine cases, hence V_s(t) <= (beta/t) d_s/2",
          ok["sync"] and ok["ceil"], "sup t G: " + ", ".join("%.4f" % r["sync: sup t*G"] for r in rows))
    # reduction of the N-link statement to the one-link inequality t mu'(t) + mu(t) <= (1 + k)/2
    worst_red = -1e9
    for kk in np.linspace(0.02, 1.0, 50):
        for nn in (2, 3, 7, 40):
            mu = np.linspace(0, kk, 400)
            hfun = (1 + kk ** nn) / 2 + (nn - 1) * mu ** nn - nn * (1 + kk) / 2 * mu ** (nn - 1)
            worst_red = max(worst_red, float(-hfun.min()))
    check("C2 reduction: (1 + k^N)/2 - mu^N - N mu^(N-1)((1 + k)/2 - mu) >= 0 for 0 <= mu <= k <= 1, so the N-link "
          "inequality follows from the one-link one", worst_red <= 1e-12, "max violation %.1e" % worst_red)


# ---------------------------------------------------------------- N: COL-95

def chi(j2, th):
    return np.sin((j2 + 1) * th / 2) / np.sin(th / 2)


def col95(rng):
    worst = 0.0
    for beta in (0.3, 1.0, 4.0, 30.0):
        num = integrate.quad(lambda c: c * math.sqrt(1 - c * c) * math.exp(beta * (c - 1)), -1, 1, limit=400)[0]
        den = integrate.quad(lambda c: math.sqrt(1 - c * c) * math.exp(beta * (c - 1)), -1, 1, limit=400)[0]
        worst = max(worst, abs(num / den - special.ive(2, beta) / special.ive(1, beta)))
    grid = np.concatenate([np.linspace(1, 50, 400), np.logspace(1.7, 5, 200)])
    kb = special.ive(2, grid) / special.ive(1, grid)
    low = math.exp(-1) / (4 * math.sqrt(math.pi) * grid)
    den_ok = all(integrate.quad(lambda t: math.sqrt(t * (2 - t)) * math.exp(-b * t), 0, 2, limit=400)[0] <= math.sqrt(math.pi / 2) * b ** -1.5
                 for b in (1.0, 3.0, 20.0, 300.0))
    check("N1 k_beta = I_2(beta)/I_1(beta) is the tilted Haar mean of q_0, increasing, and 1 - k_beta >= e^-1/(4 sqrt(pi) beta) for beta >= 1",
          worst < 1e-10 and np.all(np.diff(kb) > 0) and np.all(1 - kb >= low) and den_ok,
          "smallest (1 - k) beta = %.3f against %.3f" % (float(np.min((1 - kb) * grid)), math.exp(-1) / (4 * math.sqrt(math.pi))))
    # K chi = k^4 chi by Monte Carlo
    beta, nmc = 2.0, 400000
    k = special.ive(2, beta) / special.ive(1, beta)
    xs = [q.qunit(rng) for _ in range(4)]
    plq = lambda a, b, c, d: q.qmul(q.qmul(a, b), q.qmul(q.qconj(c), q.qconj(d)))[..., 0]
    ys = [q.qmul(np.broadcast_to(x, (nmc, 4)), q.vmf_s3(rng, beta, np.array([1.0, 0, 0, 0]), nmc)) for x in xs]
    vals = plq(*ys)
    mc, se = float(vals.mean()), float(vals.std() / math.sqrt(nmc))
    haar = plq(*[q.qunit(rng, nmc) for _ in range(4)])
    check("N2 chi = Re U_p: Haar variance 1/4 and K_beta chi = k_beta^4 chi (Monte Carlo over the four links)",
          abs(mc - k ** 4 * float(plq(*xs))) < 4 * se and abs(float((haar ** 2).mean()) - 0.25) < 3e-3 and abs(float(haar.mean())) < 3e-3,
          "E chi(Y) = %.5f +- %.5f, k^4 chi(X) = %.5f" % (mc, se, k ** 4 * float(plq(*xs))))
    # two plaquettes, exact reduction to class angles: the electric kernel acts on chi_j of a plaquette by c_j^4
    worst = {"Z": 0.0, "m": 0.0, "mean": 0.0, "951": -1e9, "B": 0.0}
    rows = []
    th, wt = gl(44, 0.0, 2 * math.pi)
    hw = wt * np.sin(th / 2) ** 2 / math.pi
    cth = np.cos(th / 2)
    for beta, eps in ((1.0, 0.9), (2.5, 0.6), (6.0, 0.95)):
        cj = special.ive(np.arange(0, 60) + 1, beta) / special.ive(1, beta)
        kap = sum(cj[j2] ** 4 * np.outer(chi(j2, th), chi(j2, th)) for j2 in range(60))
        k = cj[1]
        bb = eps ** 2 * k ** 4 / 4
        qq = (1 - bb) / (1 + bb)
        one = float(np.einsum("i,j,ij,i,j->", hw, hw, kap, 1 + eps * cth, 1 + eps * cth))
        worst["B"] = max(worst["B"], abs(one - (1 + bb)))
        phi0 = 2 * (1 + eps ** 2 * np.outer(cth, cth))
        uu = eps * (cth[:, None] + cth[None, :]) / (1 + eps ** 2 * np.outer(cth, cth))
        h2 = np.outer(hw, hw)
        zz = float(np.einsum("ab,ab,ac,bd,cd,cd->", h2, phi0, kap, kap, h2, phi0))
        m = float(np.einsum("ab,ab,ac,bd,cd,cd->", h2, phi0 * uu, kap, kap, h2, phi0 * uu)) / zz
        mean = float(np.einsum("ab,ab,ac,bd,cd,cd->", h2, phi0 * uu, kap, kap, h2, phi0)) / zz
        u2 = float(np.einsum("ab,ab,ac,bd,cd,cd->", h2, phi0 * uu * uu, kap, kap, h2, phi0)) / zz
        worst["Z"] = max(worst["Z"], abs(zz - 2 * ((1 + bb) ** 2 + (1 - bb) ** 2)))
        worst["m"] = max(worst["m"], abs(m - (1 - qq ** 2) / (1 + qq ** 2)))
        worst["mean"] = max(worst["mean"], abs(mean))
        worst["951"] = max(worst["951"], (1 - m / u2) - 2 * qq ** 2 / (1 - qq ** 2), m - u2)
        rows.append({"beta": beta, "eps": eps, "B": bb, "m": m, "||u||^2": u2, "d_1": 1 - m / u2, "bound_(95.1)": 2 * qq ** 2 / (1 - qq ** 2)})
    INFO["N3_rows"] = rows
    check("N3 control model with n = 2 plaquettes by quadrature on class angles: <1 + eps chi, K(1 + eps chi)> = 1 + B, "
          "Z = 2[(1+B)^2 + (1-B)^2], E u = 0, m = (1 - q^2)/(1 + q^2), (95.1)",
          worst["B"] < 1e-10 and worst["Z"] < 1e-9 and worst["m"] < 1e-10 and worst["mean"] < 1e-10 and worst["951"] <= 1e-10,
          "max errors %.1e" % max(worst["B"], worst["Z"], worst["m"], worst["mean"]))
    # (95.2): cross ratios of a Perron vector with a local multiplier
    worst = {"cr": 0.0, "power": 9.0}
    for trial in range(30):
        qs = int(rng.integers(2, 4))
        states = list(itertools.product(range(qs), repeat=3))
        ns = len(states)
        pts = rng.standard_normal((ns, 3))
        kk = np.exp(-((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1) / 3.0)
        v13, v23, v12 = rng.uniform(0, 2, (qs, qs)), rng.uniform(0, 2, (qs, qs)), rng.uniform(0, 2, (qs, qs))

        def perron(with12):
            m2 = np.array([math.exp(-(v13[s[0], s[2]] + v23[s[1], s[2]] + (v12[s[0], s[1]] if with12 else 0.0))) for s in states])
            ev, evec = np.linalg.eig(m2[:, None] * kk)
            return np.abs(evec[:, int(np.argmax(ev.real))].real)

        def crmax(phi):
            kphi = kk @ phi
            out = 0.0
            index = {s: i for i, s in enumerate(states)}
            for s in states:
                for a1 in range(qs):
                    for a2 in range(qs):
                        if a1 == s[0] or a2 == s[1]:
                            continue
                        i, ia, ib, iab = index[s], index[(a1, s[1], s[2])], index[(s[0], a2, s[2])], index[(a1, a2, s[2])]
                        cr = lambda f: f[i] * f[iab] / (f[ia] * f[ib])
                        out = max(out, abs(math.log(cr(phi)) - math.log(cr(kphi))))
            return out

        worst["cr"] = max(worst["cr"], crmax(perron(False)))
        worst["power"] = min(worst["power"], crmax(perron(True)))
    check("N4 (95.2): CR(phi) = CR(K phi) when the multiplier has no term coupling the two changed coordinates "
          "(and fails with such a term)", worst["cr"] < 1e-9 and worst["power"] > 1e-3,
          "max |log CR(phi) - log CR(K phi)| = %.1e; with a coupling term at least %.3f" % (worst["cr"], worst["power"]))
    ok = True
    for eps, beta in ((0.3, 1.0), (0.9, 4.0), (0.6, 60.0)):
        k = special.ive(2, beta) / special.ive(1, beta)
        f = lambda s1, s2, kk: (1 + eps * kk * s1) * (1 + eps * kk * s2) + (1 - eps * kk * s1) * (1 - eps * kk * s2)
        cr0 = f(1, 1, 1) * f(-1, -1, 1) / (f(1, -1, 1) * f(-1, 1, 1))
        cr1 = f(1, 1, k ** 4) * f(-1, -1, k ** 4) / (f(1, -1, k ** 4) * f(-1, 1, k ** 4))
        dcr = math.log(cr0) - math.log(cr1)
        ok &= abs(cr0 - ((1 + eps ** 2) / (1 - eps ** 2)) ** 2) < 1e-12 and abs(cr1 - ((1 + eps ** 2 * k ** 8) / (1 - eps ** 2 * k ** 8)) ** 2) < 1e-12
        ok &= abs(dcr - 4 * (math.atanh(eps ** 2) - math.atanh(eps ** 2 * k ** 8))) < 1e-12 and dcr >= 4 * eps ** 2 * (1 - k ** 8)
        ok &= dcr / 8 >= eps ** 2 / 2 * (1 - k ** 8) and (beta < 1 or eps ** 2 / 2 * (1 - k ** 8) >= eps ** 2 * math.exp(-1) / (8 * math.sqrt(math.pi) * beta))
    check("N5 (95.3)-(95.4): cross ratios of phi_0 and K phi_0, D_CR, and eta >= D_CR/8 >= (eps^2/2)(1 - k^8)", ok)
    # 95c on Perron chains
    worst = {"id": 0.0, "norm": -1e9}
    for trial in range(40):
        n = int(rng.integers(4, 16))
        pts = rng.standard_normal((n, 2))
        kk = np.exp(-((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1) / 2.0)
        m2 = np.exp(-rng.uniform(0, 2, n))
        ev, evec = np.linalg.eig(m2[:, None] * kk)
        phi = np.abs(evec[:, int(np.argmax(ev.real))].real)
        kphi = kk @ phi
        p = kk * phi[None, :] / kphi[:, None]
        pi = phi * kphi / float(phi @ kphi)
        w = rng.standard_normal(n)
        w = w - float(pi @ w)
        w = w / math.sqrt(float(pi @ (w * w)))
        eps = 0.5 / float(np.abs(w).max())
        d1 = 1 - float(pi @ (w * (p @ w)))
        for sgn in (1, -1):
            phis = phi * (1 + sgn * eps * w)
            lhs = np.log(phis / (kk @ phis)) - np.log(phi / kphi)
            rhs = np.log(1 + sgn * eps * w) - np.log(1 + sgn * eps * (p @ w))
            worst["id"] = max(worst["id"], float(np.abs(lhs - rhs).max()))
            worst["norm"] = max(worst["norm"], math.sqrt(float(pi @ (lhs * lhs))) - 2 * eps * math.sqrt(d1))
    check("N6 95c: log(phi_+-/K phi_+-) - log(phi/K phi) = log(1 +- eps w) - log(1 +- eps Pw), L2 norm <= 2 eps sqrt(d_1(w))",
          worst["id"] < 1e-10 and worst["norm"] <= 1e-12)
    # a local model with the identity (95.2) and a soft mode: rows of the two-dimensional Ising model
    rows = []
    cr_err, cr_adj = 0.0, 9.0
    for n in (4, 6, 8, 10):
        bs = bt = 0.7
        spins = np.array(list(itertools.product((1.0, -1.0), repeat=n)))
        m2 = np.exp(bs * np.sum(spins * np.roll(spins, -1, axis=1), axis=1))
        k1 = np.array([[math.exp(bt), math.exp(-bt)], [math.exp(-bt), math.exp(bt)]]) / (2 * math.cosh(bt))
        kk = k1
        for _ in range(n - 1):
            kk = np.kron(kk, k1)
        mh = np.sqrt(m2)
        ev, evec = np.linalg.eigh(mh[:, None] * kk * mh[None, :])
        phi = np.abs(mh * evec[:, -1])
        kphi = kk @ phi
        gap = 1 - ev[-2] / ev[-1]
        code = {tuple(s): i for i, s in enumerate(spins)}
        for _ in range(60):
            s = spins[int(rng.integers(len(spins)))].copy()
            i = int(rng.integers(n))
            for j, far in (((i + 2) % n, True), ((i + 1) % n, False)):
                if far and (n < 4 or (j + 1) % n == i):
                    continue
                sa, sb, sab = s.copy(), s.copy(), s.copy()
                sa[i] *= -1
                sb[j] *= -1
                sab[i] *= -1
                sab[j] *= -1
                ids = [code[tuple(t)] for t in (s, sa, sb, sab)]
                cr = lambda f: f[ids[0]] * f[ids[3]] / (f[ids[1]] * f[ids[2]])
                diff = abs(math.log(cr(phi)) - math.log(cr(kphi)))
                if far:
                    cr_err = max(cr_err, diff)
                else:
                    cr_adj = min(cr_adj, diff)
        rows.append({"n": n, "gap": float(gap), "lambda_1/lambda_0": float(ev[-2] / ev[-1])})
    INFO["N7_ising_rows"] = rows
    slope = math.log(rows[1]["gap"] / rows[3]["gap"]) / 4
    check("N7 Ising rows (beta_s = beta_t = 0.7): (95.2) holds exactly for non-adjacent flips while the gap decays "
          "exponentially in the row length", cr_err < 1e-9 and cr_adj > 1e-3 and rows[3]["gap"] < 1e-3 and slope > 0.5,
          "gap = " + ", ".join("%.2e (n=%d)" % (r["gap"], r["n"]) for r in rows) + "; rate %.2f per site" % slope)


def barrier_profile():
    """L8: the certificate (94.7) with a barrier A(u), and what its feasibility amounts to."""
    rng = np.random.default_rng(20261208)        # a stream of its own: the earlier sections are not disturbed
    beta, d0 = 3.0, 1.0

    def sg(uu):
        return 1.0 / (1.0 + np.exp(-np.asarray(uu, dtype=float) / beta))

    def bfun(uu):
        return sg(uu) * (1 - sg(uu))

    def dlogb(uu):
        return (1 - 2 * sg(uu)) / beta

    # (a) comparison with a barrier depending on u
    worst, closest = -1e9, 1e9
    for trial in range(40):
        ph = rng.uniform(0, 6.28, 3)
        amp = rng.uniform(0, 0.6, 2)       # moderate multipliers: G - A is never contracted to the level of the solver noise
        a0, a1, uc, wd = rng.uniform(0.2, 1.0), rng.uniform(0.5, 3.0), rng.uniform(-6, 6), rng.uniform(1.0, 4.0)
        slack = float(rng.uniform(0, 0.3)) * (trial % 2)
        start = float(rng.uniform(0.0, 0.8))

        def abar(uu):
            return a0 + a1 / (1 + math.exp((uu - uc) / wd)) + 0.1 * a0 * math.sin(0.4 * uu + ph[2])

        def dabar(uu):
            ex = math.exp((uu - uc) / wd)
            return -a1 * ex / (wd * (1 + ex) ** 2) + 0.04 * a0 * math.cos(0.4 * uu + ph[2])

        def lam(uu):
            return amp[0] * math.sin(0.7 * uu + ph[0]) + amp[1] * math.sin(0.23 * uu + ph[1])

        def rhs(uu, y):
            g, b = y[0], float(bfun(uu))
            return [(b * g + lam(uu)) * (g - abar(uu)) + dabar(uu) - slack * b, b * g, b * abar(uu)]

        u0 = -40 * beta
        sol = integrate.solve_ivp(rhs, (u0, 40 * beta), [abar(u0) * start, 0.0, 0.0], rtol=1e-9, atol=1e-11, max_step=0.2)
        gap = max(float(g - abar(uu)) for uu, g in zip(sol.t, sol.y[0]))
        worst = max(worst, gap, float(sol.y[1][-1] - sol.y[2][-1]))
        closest = min(closest, min(float(abar(uu) - g) for uu, g in zip(sol.t, sol.y[0])))
    check("L8 barrier A(u): G' <= (bG + lambda)(G - A) + A' and G(u0) <= A(u0) give G <= A(u) for all u and J_L <= int b A du",
          worst <= 1e-6 and closest > 1e-6, "largest G - A = %.1e, smallest A - G = %.1e over 40 trajectories" % (worst, closest))

    # (b) one source: every barrier strictly above G is admissible
    us = np.linspace(-30 * beta, 30 * beta, 24001)
    b, dlb = bfun(us), dlogb(us)
    worst_id, worst_budget, lam_sup, rows = 0.0, 0.0, 0.0, []
    for trial in range(20):
        g0, g1, uc, wd = rng.uniform(0.05, 0.3), rng.uniform(0.3, 2.0), rng.uniform(-5, 5), rng.uniform(1.5, 5.0)
        gg = g0 + g1 * np.exp(-((us - uc) / wd) ** 2)
        dgg = -2 * (us - uc) / wd ** 2 * g1 * np.exp(-((us - uc) / wd) ** 2)
        v = np.exp(-integrate.cumulative_trapezoid(b * gg, us, initial=0.0))        # V' = -R = -b G V
        r = b * gg * v
        dr = dlb * r + b * dgg * v - b * gg * r                                     # R' from R = b G V
        kap = float(rng.uniform(0, 1)) * np.sin(0.3 * us + rng.uniform(0, 6.28))
        nloc = kap * (2 * d0 / beta) * r                                            # |N_U| <= (2 D0/beta) R
        f = dr - nloc                                                               # R' = N_U + F_U
        e = ((2 * d0 / beta) * r - nloc) / (b * v)                                  # slack of the local price, >= 0
        eps, phd = float(rng.choice([1e-1, 1e-2, 1e-3])), rng.uniform(0, 6.28)
        delta = eps * (1 + 0.5 * np.sin(0.17 * us + phd))
        ddelta = eps * 0.5 * 0.17 * np.cos(0.17 * us + phd)
        a, da = gg + delta, dgg + ddelta
        lam = (ddelta - e) / delta - b * gg
        lhs = f + (a * b + 2 * d0 / beta - dlb) * r
        rhs_ = lam * (r - a * b * v) + da * b * v
        scale = np.abs(f) + np.abs(r) + b * v * (1 + np.abs(lam) * delta)
        worst_id = max(worst_id, float(np.max(np.abs(lhs - rhs_) / scale)))
        j, ja = float(integrate.trapezoid(b * gg, us)), float(integrate.trapezoid(b * a, us))
        worst_budget = max(worst_budget, (ja - j) / (1.5 * eps * beta))
        lam_sup = max(lam_sup, float(np.max(np.abs(lam))))
        a_const = float(gg.max())
        rows.append({"J": j, "eps": eps, "int b A - J": ja - j, "constant barrier sup G * beta / J": a_const * beta / j,
                     "min e": float(e.min()), "sup |lambda|": float(np.max(np.abs(lam)))})
    INFO["L8_one_source"] = rows
    check("L8 one source: A = G + delta satisfies the certificate with equality for lambda = (delta' - e)/delta - bG, e >= 0 the slack "
          "of the local price; the multiplier is bounded and int b A du - J <= 1.5 eps beta",
          worst_id <= 1e-10 and worst_budget <= 1 + 1e-9 and np.isfinite(lam_sup) and min(row["min e"] for row in rows) >= -1e-12,
          "identity to %.1e; excess budget at most %.2f of 1.5 eps beta; constant barrier costs up to %.1f J"
          % (worst_id, worst_budget, max(row["constant barrier sup G * beta / J"] for row in rows)))

    # (c) a span of sources: (94.7) is feasible as soon as A > sup_u lambda_max(R(u), b(u) V(u))
    n = 3
    us = np.linspace(-20 * beta, 20 * beta, 8001)
    b, dlb = bfun(us), dlogb(us)
    eye = np.eye(n)
    worst_min, lam_big, ok, rows = 0.0, 0.0, True, []
    for trial in range(10):
        s0, s1, s2 = rng.normal(size=(n, n)), rng.normal(size=(n, n)), rng.normal(size=(n, n))
        w1, w2 = rng.uniform(0.1, 0.4), rng.uniform(0.05, 0.2)
        env_c, env_w = rng.uniform(-5, 5), rng.uniform(2.0, 6.0)
        env = 0.1 + np.exp(-((us - env_c) / env_w) ** 2)
        denv = -2 * (us - env_c) / env_w ** 2 * np.exp(-((us - env_c) / env_w) ** 2)
        s = s0[None] + np.sin(w1 * us)[:, None, None] * s1[None] + np.cos(w2 * us)[:, None, None] * s2[None]
        ds = (w1 * np.cos(w1 * us))[:, None, None] * s1[None] - (w2 * np.sin(w2 * us))[:, None, None] * s2[None]
        m = np.einsum("uij,ukj->uik", s, s) + 0.05 * eye[None]
        dm = np.einsum("uij,ukj->uik", ds, s) + np.einsum("uij,ukj->uik", s, ds)
        r = (b * env)[:, None, None] * m                                            # R(u) >= 0, not commuting at different u
        dr = (b * (dlb * env + denv))[:, None, None] * m + (b * env)[:, None, None] * dm
        tail = integrate.cumulative_trapezoid(r[::-1], us[::-1], axis=0, initial=0.0)[::-1]
        v = 0.05 * eye[None] - tail                                                 # V' = -R, V(+inf) = 0.05 I
        kap = float(rng.uniform(0, 1)) * np.sin(0.3 * us + rng.uniform(0, 6.28))
        f = dr - (kap * 2 * d0 / beta)[:, None, None] * r                           # R' = N + F, |N| <= (2 D0/beta) R
        chol = np.linalg.cholesky(v)
        inv = np.linalg.inv(chol)
        top = np.linalg.eigvalsh(np.einsum("uij,ujk,ulk->uil", inv, r, inv))[:, -1] / b      # sup over the span of G_U(u)
        a_star = float(top.max())
        j_env = float(integrate.trapezoid(b * top, us))
        j_best = math.log(float(np.linalg.eigvalsh(inv[-1] @ v[0] @ inv[-1].T)[-1]))  # sup_U log(V_U(start)/V_U(end))
        ok &= j_env >= j_best - 1e-6 and a_star * beta >= j_env - 1e-9
        for factor in (1.05, 1.5):
            a = factor * a_star
            p = a * b[:, None, None] * v - r                                        # positive definite
            qm = f + (a * b + 2 * d0 / beta - dlb)[:, None, None] * r
            pc = np.linalg.inv(np.linalg.cholesky(p))
            big = np.maximum(np.linalg.eigvalsh(np.einsum("uij,ujk,ulk->uil", pc, qm, pc))[:, -1], 0.0)
            resid = big[:, None, None] * p - qm                                     # -lambda (A b V - R) - F - c R with lambda = -big
            mins = np.linalg.eigvalsh(resid)[:, 0] / (np.abs(resid).max(axis=(1, 2)) + 1e-300)
            worst_min = min(worst_min, float(mins.min()))
            lam_big = max(lam_big, float(big.max()))
            ok &= float(np.linalg.eigvalsh(p)[:, 0].min()) > 0
        rows.append({"sup_u lambda_max": a_star, "A* beta": a_star * beta, "int b lambda_max du": j_env, "sup_U J_U": j_best})
    INFO["L8_span"] = rows
    check("L8 span of three sources with non-commuting R(u): for A = 1.05 and 1.5 times sup_u lambda_max(R, bV) the Loewner inequality "
          "(94.7) holds with the bounded multiplier lambda = -lambda_max(F + cR, A b V - R)_+; "
          "sup_U J_U <= int b lambda_max du <= A* beta",
          ok and worst_min >= -1e-9 and np.isfinite(lam_big),
          "smallest relative eigenvalue of the residual %.1e; sup |lambda| = %.1f; (sup_U J_U, int b lambda_max, A* beta) = %s"
          % (worst_min, lam_big, ", ".join("(%.2f, %.2f, %.2f)" % (row["sup_U J_U"], row["int b lambda_max du"], row["A* beta"]) for row in rows[:3])))


def product_formula():
    """C3: Proposition J4(i) for a circle of two links with values in Q8, against the joint posterior over all hidden states."""
    rng = np.random.default_rng(20261209)        # a stream of its own
    q8 = np.concatenate([np.eye(4), -np.eye(4)])                    # +-1, +-i, +-j, +-k
    ix, iy = np.meshgrid(np.arange(8), np.arange(8), indexing="ij")
    ix, iy = ix.ravel(), iy.ravel()                                 # the 64 states (x, y) of one link pair
    dot = np.einsum("ia,ia->i", q8[ix], q8[iy])
    ssum = q8[ix] + q8[iy]                                          # S = X + Y
    s2 = np.einsum("ia,ia->i", ssum, ssum)
    # w(x1 x2) = 2 Re(x1 x2), the character of the two-dimensional representation at the holonomy of the two links
    re_prod = 2 * q.qmul(q8[:, None, :], q8[None, :, :])[..., 0]
    u = (re_prod[ix[:, None], ix[None, :]] + re_prod[iy[:, None], iy[None, :]]) / 2      # W_+ on the 64 x 64 joint states
    gh_x, gh_w = np.polynomial.hermite_e.hermegauss(20)
    gh_w = gh_w / gh_w.sum()
    grid = np.stack(np.meshgrid(gh_x, gh_x, gh_x, gh_x, indexing="ij"), axis=-1).reshape(-1, 4)
    gw = np.einsum("i,j,k,l->ijkl", gh_w, gh_w, gh_w, gh_w).ravel()

    def posterior(z, tau, logprior):
        logw = z @ ssum.T - tau * s2[None, :] / 2 + logprior[None, :]
        logw -= logw.max(axis=1, keepdims=True)
        post = np.exp(logw)
        return post / post.sum(axis=1, keepdims=True)

    def mu_q8(prior, tau):
        """E|E[X | Z]|^2 for one link, Z = tau (X + Y) + sqrt(tau) g: Gauss-Hermite quadrature in R^4, hidden states grouped by S."""
        groups = {}
        for h in range(64):
            groups[tuple(ssum[h])] = groups.get(tuple(ssum[h]), 0.0) + prior[h]
        tot = 0.0
        for sv, wgt in groups.items():
            m = posterior(tau * np.array(sv)[None, :] + math.sqrt(tau) * grid, tau, np.log(prior)) @ q8[ix]
            tot += wgt * float(gw @ np.einsum("na,na->n", m, m))
        return tot

    rows, worst, seam = [], 0.0, 0.0
    for beta, taus in ((1.5, (0.45, 0.45)), (1.5, (1.5, 0.6)), (2.5, (2.5, 2.5)), (2.5, (0.25, 2.25)), (2.5, (1.0, 1.6))):
        prior = np.exp(beta * dot)
        prior /= prior.sum()
        k = float(prior @ dot)                                      # E[X.Y] for one link
        seam = max(seam, abs(mu_q8(prior, beta) - k))               # the seam identity mu(beta) = k
        joint = prior[:, None] * prior[None, :]
        var_plus = float((joint * u ** 2).sum() - (joint * u).sum() ** 2)
        formula = (1 + k ** 2) / 2 - mu_q8(prior, taus[0]) * mu_q8(prior, taus[1])
        nsamp, chunk, acc, acc2 = 200000, 20000, 0.0, 0.0
        for _ in range(nsamp // chunk):
            posts = []
            for tau in taus:
                hh = rng.choice(64, size=chunk, p=prior)
                posts.append(posterior(tau * ssum[hh] + math.sqrt(tau) * rng.normal(size=(chunk, 4)), tau, np.log(prior)))
            mean = np.einsum("na,ab,nb->n", posts[0], u, posts[1])  # E[U | Z] over the 4096 joint hidden states
            var = np.einsum("na,ab,nb->n", posts[0], u ** 2, posts[1]) - mean ** 2
            acc += float(var.sum())
            acc2 += float((var ** 2).sum())
        v_mc = acc / nsamp
        se = math.sqrt(max(acc2 / nsamp - v_mc ** 2, 0.0) / nsamp)
        worst = max(worst, abs(v_mc - formula) / se)
        rows.append({"beta": beta, "tau": list(taus), "k": k, "Var W_+": var_plus, "(1 + k^2)/2": (1 + k ** 2) / 2,
                     "formula": float(formula), "direct": v_mc, "standard error": se})
    INFO["C3_rows"] = rows
    ok_var = all(abs(row["Var W_+"] - row["(1 + k^2)/2"]) < 1e-12 for row in rows)
    check("C3 Proposition J4(i) on a circle of two links with values in Q8: V(tau) = (1 + k^2)/2 - mu(tau_1) mu(tau_2) against the "
          "posterior variance of W_+ taken over the joint posterior of the 4096 hidden states (2e5 sampled marks per case); "
          "mu(beta) = k by quadrature",
          ok_var and worst < 4.0 and seam < 1e-6,
          "largest deviation %.1f standard errors; e.g. formula %.5f, direct %.5f +- %.5f; |mu(beta) - k| <= %.1e"
          % (worst, rows[1]["formula"], rows[1]["direct"], rows[1]["standard error"], seam))


def main():
    rng = np.random.default_rng(20261207)
    col93(rng)
    col94(rng)
    jump_index(rng)
    wilson_clock(rng)
    col95(rng)
    barrier_profile()
    product_formula()
    return q.finish("check_col93_95.py",
                    "Finite compact link models with exact Gaussian marks (deterministic quadrature), the exactly solvable d = 2 "
                    "Wilson circle, class-angle reductions of the COL-95 control and an Ising transfer matrix. Tests the algebra "
                    "of COL-93-95; no four-dimensional Wilson posterior is sampled here and no mass gap is claimed.")


if __name__ == "__main__":
    sys.exit(main())
