#!/usr/bin/env python3
"""Independent falsification harness for COL-84-86 (random holonomy anchors, exponential chart, guarded blocks).

No code is shared with the audited packet.  Continuous statements are checked by quadrature, Monte Carlo,
adversarial optimisation or exhaustive enumeration of small models, as labelled in AUDIT-COL81-86.md.

    python -B check_col84_86.py        (a few minutes; writes check_col84_86.json)
"""
import qlib as q  # imported first: it caps the BLAS thread count before numpy is loaded

import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sla
from scipy import integrate, optimize
from scipy.special import i0e, ive

from qlib import INFO, check

rng = np.random.default_rng(848586)
E0 = np.array([1.0, 0.0, 0.0, 0.0])


def m2(r):
    """Sharp tube constant r I_0(r) / (2 I_1(r))."""
    return 1.0 if r < 1e-9 else r * ive(0, r) / (2 * ive(1, r))


def zs(r):
    """Z(r) e^{-r} for the tilted Haar law on S^3, Z(r) = 2 I_1(r)/r."""
    return 1.0 if r < 1e-9 else 2 * ive(1, r) / r


def lap6(o):
    return np.block([[np.eye(3), -o], [-o.T, np.eye(3)]])


# ================================================================ D. COL-84

def tube_prob(r, gam, t):
    """Pr(|Pi_E U| <= t) for U ~ exp(H.U), |H| = r, gam = angle between H and the plane orthogonal to E."""
    a, b = r * math.sin(gam), r * math.cos(gam)

    def f(u):
        su, sv = math.sqrt(u), math.sqrt(1 - u)
        return i0e(a * su) * i0e(b * sv) * math.exp(a * su + b * sv - r)

    return integrate.quad(f, 0.0, t * t, epsabs=1e-14, epsrel=1e-11, limit=200)[0] / zs(r)


def sec_d_tube():
    rs = (0.0, 0.5, 2.0, 6.0, 15.0, 60.0, 240.0, 600.0)
    gams = np.linspace(0, math.pi / 2, 7)
    ts = (1e-3, 0.01, 0.05, 0.1, 0.25, 0.5, 0.9, 1.0)
    norm = max(abs(tube_prob(r, g, 1.0) - 1) for r in rs for g in gams)
    check("D1 tube law: Pr(|Pi_E U| <= 1) = 1 from the disintegration I_0(|a| rho) I_0(|b| sqrt(1-rho^2)) d(rho^2)/Z",
          norm < 1e-9, "max normalisation error %.1e" % norm)
    ratio = max(tube_prob(r, g, t) / (m2(r) * t * t) for r in rs for g in gams for t in ts)
    sharp = tube_prob(60.0, 0.0, 1e-3) / (m2(60.0) * 1e-6)
    check("D1 sharp tube bound Pr(|Pi_E U| <= t) <= m_2(r) t^2 for all 0 <= t <= 1, m_2 = r I_0/(2 I_1)",
          ratio <= 1 + 1e-9, "max ratio %.6f over %d cases" % (ratio, len(rs) * len(gams) * len(ts)))
    check("D1 the constant m_2 is attained as t -> 0 when the field is orthogonal to E", abs(sharp - 1) < 1e-4,
          "ratio %.6f" % sharp)
    packet = max(tube_prob(r, g, t) / (200 * (1 + r) * t * t) for r in rs for g in gams for t in ts if t <= 0.25)
    gain = [200 * (1 + r) / m2(r) for r in rs]
    check("D1 (84.1) Pr <= 200(1+r) t^2 for t <= 1/4", packet <= 1, "max ratio %.2e; packet/sharp constant between "
          "%.0f and %.0f" % (packet, min(gain), max(gain)))
    xs = np.concatenate([np.linspace(0, 5, 501), np.geomspace(5, 5000, 400)])
    ok = all(i0e(x) <= 2 / math.sqrt(1 + x) for x in xs)
    ok &= all(zs(x) >= math.exp(-0.5) / (24 * (1 + x) ** 1.5) for x in xs)
    ok &= all(abs(m2(x) - (1 + 0.5 * x * ive(2, x) / ive(1, x))) < 1e-9 * (1 + x) and m2(x) <= 1 + x / 2 + 1e-12
              for x in xs[1:])
    check("D1 packet auxiliaries I_0(x) <= 2 e^x/sqrt(1+x), Z_4(r) >= e^(r-1/2)/(24 (1+r)^(3/2)); "
          "m_2 = 1 + (r/2) I_2/I_1 <= 1 + r/2", ok)
    dens = 0.0
    for r in rs:
        for g in gams:
            a, b = r * math.sin(g), r * math.cos(g)
            for rho in np.linspace(0, 0.25, 26):
                sv = math.sqrt(1 - rho * rho)
                dens = max(dens, math.exp(a * rho + b * sv - r) * i0e(b * sv) / zs(r) / (1 + r))
    check("D1 pointwise projected density f(z) <= 96 e^(1/2)(1+r)/pi on |z| <= 1/4", dens <= 96 * math.exp(0.5),
          "max of pi f/(1+r) = %.3f (packet constant 158.3)" % dens)
    worst = 0.0
    for kappa, gam in ((12.0, 0.0), (12.0, 0.7), (40.0, 1.2)):
        mean = np.array([math.cos(gam), 0.0, math.sin(gam), 0.0])
        smp = q.vmf_s3(rng, kappa, mean, 1_500_000)
        rad = np.hypot(smp[:, 2], smp[:, 3])
        for t in (0.1, 0.3):
            pe, px = (rad <= t).mean(), tube_prob(kappa, gam, t)
            worst = max(worst, abs(pe - px) / math.sqrt(px / len(smp)))
    check("D1 Monte Carlo (von Mises-Fisher sampler) reproduces the tube probabilities", worst < 4.5,
          "max deviation %.2f sigma" % worst)
    worst = 0.0
    for _ in range(300):
        u, n = q.qunit(rng), rng.standard_normal(3)
        n /= np.linalg.norm(n)
        perp = u[1:] - (u[1:] @ n) * n
        worst = max(worst, abs(np.sum((n - q.ad3(u) @ n) ** 2) - 4 * perp @ perp))
    check("D1 |n - Ad(U) n|^2 = 4 |Pi_E U|^2 with E the imaginary plane orthogonal to n", worst < 1e-13)


def axis_ratio(hs):
    """min_i n_i^T M n_i / lambda_min(M) for M = sum_j (|h_j|^2 I - h_j h_j^T); hs has shape (S, k, 3)."""
    g = np.einsum("ski,skj->sij", hs, hs)
    tr = np.trace(g, axis1=1, axis2=2)
    lam = tr - np.linalg.eigvalsh(g)[:, -1]
    n = hs / np.linalg.norm(hs, axis=2, keepdims=True)
    quad = tr[:, None] - np.einsum("ski,sij,skj->sk", n, g, n)
    return quad.min(1) / lam, lam


def sec_d_axes():
    worst, near = 0.0, 0.0
    for k in (2, 3, 4, 6):
        hs = rng.standard_normal((200_000, k, 3)) * rng.uniform(0.05, 1.0, (200_000, k, 1))
        ratio, lam = axis_ratio(hs)
        worst = max(worst, ratio[lam > 1e-12].max())
        base = rng.standard_normal((100_000, 1, 3))
        base /= np.linalg.norm(base, axis=2, keepdims=True)
        ratio, lam = axis_ratio(base + 1e-3 * rng.standard_normal((100_000, k, 3)))
        worst = max(worst, ratio.max())
        if k == 2:
            near = ratio.max()
    check("D2 axis lemma: min_i sum_(j != i) |n_i x h_j|^2 <= 2 lambda_min(sum_j (|h_j|^2 I - h_j h_j^T)) for k = 2, 3, 4, 6 "
          "(k = 2 is the packet's two-axis inequality)", worst <= 2 + 1e-9, "max ratio %.6f" % worst)
    check("D2 the constant 2 is sharp (two nearly parallel axes of equal length)", near > 1.99, "ratio %.5f" % near)


def lattice_plaquettes(dims):
    def lk(site, mu):
        return (tuple(s % d for s, d in zip(site, dims)), mu)

    out = []
    for site in itertools.product(*[range(d) for d in dims]):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                smu, snu = list(site), list(site)
                smu[mu] += 1
                snu[nu] += 1
                out.append((lk(site, mu), lk(smu, nu), lk(snu, mu), lk(site, nu)))
    return out


def walk(base, loop, dims, z, t):
    x, y = base
    out = []
    for s in loop:
        if s == 1:
            out.append(((x % dims[0], y % dims[1], z, t), 0))
            x += 1
        elif s == -1:
            x -= 1
            out.append(((x % dims[0], y % dims[1], z, t), 0))
        elif s == 2:
            out.append(((x % dims[0], y % dims[1], z, t), 1))
            y += 1
        else:
            y -= 1
            out.append(((x % dims[0], y % dims[1], z, t), 1))
    return out


def tests_ok(tests, loops, pidx, dims, plaqs, z=0):
    """Private links distinct, no plaquette with two of them, each loop reads exactly its own private link."""
    priv, paths = {}, []
    for base, t in tests:
        for i, lp in enumerate(loops):
            links = walk(base, lp, dims, z, t)
            own = links[pidx[i]]
            if own in priv or own[1] != 0:
                return False
            priv[own] = (base, t, i)
            paths.append((links, own))
    for pl in plaqs:
        if sum(l in priv for l in pl) >= 2:
            return False
    return all([l for l in links if l in priv] == [own] for links, own in paths)


def sec_d_geometry():
    two, four = (q.LOOPS2, (2, 2)), (q.LOOPS4, (2, 1, 2, 1))
    dims = (12, 12, 2, 2)
    plaqs = lattice_plaquettes(dims)
    v0 = (6, 6)
    conf = {}
    for name, (loops, pidx) in (("two", two), ("four", four)):
        cs = set()
        for dx in range(-5, 6):
            for dy in range(-5, 6):
                if (dx, dy) != (0, 0) and not tests_ok([(v0, 0), ((v0[0] + dx, v0[1] + dy), 0)], loops, pidx, dims, plaqs):
                    cs.add((dx, dy))
        conf[name] = cs
    INFO["D3_conflict_displacements"] = {k: sorted(v) for k, v in conf.items()}
    expect = {(0, 1), (0, -1), (1, 1), (1, 2), (1, 3), (-1, -1), (-1, -2), (-1, -3)}
    check("D3 single tests are legal: private links (v+e2,1), (v-e1-e2,1) [two loops] and (v+e2,1), (v-e1+e2,1), "
          "(v-e1-e2,1), (v-e2,1) [four loops] share no plaquette of the 4D lattice and each loop reads only its own",
          tests_ok([(v0, 0)], *two, dims, plaqs) and tests_ok([(v0, 0)], *four, dims, plaqs))
    check("D3 conflicting displacements of two two-loop tests are exactly (0,+-1), +-(1,1), +-(1,2), +-(1,3)",
          conf["two"] == expect, "%d displacements" % len(conf["two"]))
    check("D3 four-loop conflicts all have |dx| <= 1 and |dy| <= 3 and include (+-1, 0)",
          all(abs(a) <= 1 and abs(b) <= 3 for a, b in conf["four"]) and (1, 0) in conf["four"] and (-1, 0) in conf["four"],
          "%d displacements" % len(conf["four"]))
    clique = [(0, 0), (0, 1), (1, 2), (1, 3)]
    check("D3 the two-loop conflict graph contains a 4-clique, so four spatial colours are necessary",
          all((b[0] - a[0], b[1] - a[1]) in conf["two"] for a, b in itertools.combinations(clique, 2)))

    def classes(dims, loops, pidx, colour, ncol, parity=True):
        plq = lattice_plaquettes(dims)
        res = True
        for col in range(ncol):
            for par in ((0, 1) if parity else (None,)):
                tests = [((x, y), t) for t in range(dims[3]) if par is None or t % 2 == par
                         for x in range(dims[0]) for y in range(dims[1]) if colour(x, y) == col]
                res &= tests_ok(tests, loops, pidx, dims, plq)
        return res

    ok2 = all(classes(d, *two, lambda x, y: y % 4, 4) for d in ((4, 4, 3, 4), (6, 8, 3, 4), (5, 8, 3, 4), (8, 12, 2, 2)))
    ok4 = all(classes(d, *four, lambda x, y: (x % 2) * 4 + y % 4, 8) for d in ((4, 4, 3, 4), (6, 8, 3, 4), (8, 12, 2, 2)))
    okp = all(classes(d, *two, lambda x, y: (x % 4) * 4 + y % 4, 16) for d in ((4, 4, 3, 4), (8, 8, 2, 4)))
    check("D3 colouring y mod 4 (4 spatial colours x time parity) makes every class of two-loop tests conflict-free "
          "on 4D tori (L2 divisible by 4)", ok2)
    check("D3 colouring (x mod 2, y mod 4) (8 spatial colours x time parity) does the same for four-loop tests", ok4)
    check("D3 the packet's rule (same colour only at L-infinity distance >= 4) is conflict-free as claimed", okp)
    neg = [classes((6, 12, 2, 4), *two, lambda x, y: y % 3, 3), classes((6, 12, 2, 4), *two, lambda x, y: y % 2, 2),
           classes((6, 8, 2, 4), *four, lambda x, y: y % 4, 4), classes((6, 8, 2, 4), *two, lambda x, y: y % 4, 4, parity=False)]
    check("D3 negative controls fail as they should: y mod 3, y mod 2, four loops with y mod 4 only, no time parity",
          not any(neg))


def lam_min_gram(us):
    """lambda_min of sum_j (I - Ad H_j)^T (I - Ad H_j) for unit quaternions us of shape (S, k, 4)."""
    h = us[..., 1:]
    g = np.einsum("ski,skj->sij", h, h)
    return 4 * (np.trace(g, axis1=1, axis2=2) - np.linalg.eigvalsh(g)[:, -1])


def sec_d_tails():
    n = 1_000_000
    rows, ok = [], True
    for k in (2, 3, 4):
        for kappa in (6.0, 24.0, 96.0):
            for scen in ("identity", "aligned", "tilted", "random"):
                us = np.empty((n, k, 4))
                for j in range(k):
                    if scen == "identity":
                        mean = E0
                    elif scen == "aligned":
                        mean = np.array([0.0, 1.0, 0.0, 0.0])
                    elif scen == "tilted":
                        v = rng.standard_normal(3)
                        mean = np.concatenate([[math.cos(0.3)], math.sin(0.3) * v / np.linalg.norm(v)])
                    else:
                        mean = q.qunit(rng)
                    us[:, j] = q.vmf_s3(rng, kappa, mean, n)
                lam = lam_min_gram(us)
                for cc in ((0.02, 0.1, 0.5) if k == 2 else (0.5, 1.0, 2.0)):
                    u = cc / kappa
                    bound = k * (m2(kappa) * u / 2) ** (k - 1) / math.factorial(k - 1)
                    ph = (lam <= u).mean()
                    ok &= ph - 4 * math.sqrt(max(ph, 1e-9) / n) <= bound
                    rows.append({"k": k, "kappa": kappa, "scenario": scen, "u": u, "prob": ph, "bound": bound,
                                 "ratio": ph / bound})
    INFO["D4_tail_ratios"] = {"%d loops" % k: {s: max(t["ratio"] for t in rows if t["k"] == k and t["scenario"] == s)
                                               for s in ("identity", "aligned", "tilted", "random")} for k in (2, 3, 4)}
    INFO["D4_tail_rows"] = rows
    check("D4/D5 Monte Carlo, k independent tilted-Haar holonomies: Pr(lambda_min L <= u) <= k (m_2 u/2)^(k-1)/(k-1)! "
          "for k = 2, 3, 4 (108 cases, 10^6 samples each)", ok,
          "largest empirical/bound: " + ", ".join("k=%d %.3f" % (k, max(t["ratio"] for t in rows if t["k"] == k))
                                                  for k in (2, 3, 4)))
    k2 = [t for t in rows if t["k"] == 2 and t["kappa"] == 96.0 and t["scenario"] == "identity" and t["u"] < 0.002]
    check("D4 two loops, fields at the identity: Pr = 1 - exp(-kappa u/4) to leading order (Wishart), i.e. half the bound",
          abs(k2[0]["prob"] / (1 - math.exp(-96.0 * k2[0]["u"] / 4)) - 1) < 0.08, "ratio to bound %.3f" % k2[0]["ratio"])
    worst = 0.0
    for beta in (1.0, 2.5, 10.0, 100.0):
        for eps in (1 / 8, 0.01, 1e-5):
            u = 4 * eps * eps / beta
            worst = max(worst, m2(6 * beta) * u / (16 * eps * eps), 5600 * eps * eps and m2(6 * beta) * u / (5600 * eps * eps))
    check("D4 (84.2): Pr(lambda_min L_v <= 4 eps^2/beta | exterior) <= m_2(6 beta) 4 eps^2/beta <= 16 eps^2 <= 5600 eps^2 "
          "for beta >= 1", worst <= 1 + 1e-12)


def sec_d_union():
    q98 = 98
    ok = math.log(6000) + 2 * (-196 - math.log(100)) <= -392 and math.log(2) + (-4 * q98) / (2 * q98) <= -1
    check("D6 packet arithmetic: 6000 eps^2 <= e^-392 for eps = e^-196/100 and 2^n p0^(n/2q) <= e^-n for p0 = e^-4q", ok)
    eps2 = math.exp(-4) / 8
    eps4 = (3 * math.exp(-16) / 4096) ** (1 / 6)
    ok = abs(16 * eps2 ** 2 - math.exp(-8) / 4) < 1e-18 and abs((1024 / 3) * eps4 ** 6 - math.exp(-16) / 4) < 1e-20
    ok &= all(abs((4 * p0) ** (b * b / (2 * qs)) - math.exp(-b * b)) < 1e-12 * math.exp(-b * b)
              for p0, qs in ((math.exp(-8) / 4, 4), (math.exp(-16) / 4, 8)) for b in (4, 8, 12))
    check("D6 sharpened budget: p0 <= e^(-2 q_sp)/4 suffices (pigeonhole per colour, 2^(n_c) subsets); two loops with "
          "4 colours give eps = e^-4/8, four loops with 8 colours give eps = (3 e^-16/4096)^(1/6)", ok,
          "eps = %.3e and %.4f against the packet's %.1e" % (eps2, eps4, math.exp(-196) / 100))
    rows = []
    for beta in (1.0, 2.5, 10.0):
        for name, eps, fac in (("packet", None, 16), ("two loops", eps2, 16), ("four loops", eps4, 32)):
            if eps is None:
                lmu = -math.log10(16 * beta) + 2 * (-196 - math.log(100)) / math.log(10)
            else:
                lmu = math.log10(1 / (5 * 64 / 4 + fac * beta / eps ** 2))
            rows.append({"beta": beta, "variant": name, "log10_mu": lmu, "log10_lag_s": math.log10(4) - lmu / 2})
    INFO["D6_mu_and_lag"] = rows
    gain = rows[0]["log10_mu"] - rows[2]["log10_mu"]
    check("D6 resulting mu = [5B^2/4 + c beta/eps^2]^-1 at B = 8: the four-loop variant is about 170 orders of magnitude larger",
          gain < -165, "log10 mu: packet %.1f, two loops %.2f, four loops %.2f (beta = 1)"
          % (rows[0]["log10_mu"], rows[1]["log10_mu"], rows[2]["log10_mu"]))

    # COL-89 (read after these tests were first run) keeps 98 colours and takes eps = 1/16 with an exponential moment:
    # delta_B = M_B 2^(-B^2/98), mu = [5B^2/4 + 4096 beta]^-1. The same argument with the 4 spatial colours of test D3
    # (y mod 4; classes may be unbalanced or empty) gives the block exponent B^2/4 at the same eps.
    def binom_tail(n, p, k):
        return sum(Fr(math.comb(n, j)) * p ** j * (1 - p) ** (n - j) for j in range(k, n + 1))

    ok = True
    for b in range(2, 13):
        n = b * b
        sizes = [sum(1 for x in range(b) for y in range(b) if y % 4 == c) for c in range(4)]
        thr = [Fr(nc, 4) + Fr(n, 16) for nc in sizes]
        ok &= sum(thr) == Fr(n, 2)                         # a bad block reaches its threshold in some colour
        for nc, t in zip(sizes, thr):
            if nc:
                ok &= float(binom_tail(nc, Fr(1, 16), math.ceil(t))) <= 2.0 ** (-n / 4) * (1 + 1e-12)
    for nc in (4, 16, 36, 64):                             # balanced classes: Chernoff (4p(1-p))^(n_c/2)
        for p in (Fr(1, 16), Fr(1, 100), Fr(1, 12), Fr(1, 1000)):
            ok &= float(binom_tail(nc, p, nc // 2)) <= float(4 * p * (1 - p)) ** (nc / 2) * (1 + 1e-12)
    p4 = (1 - math.sqrt(1 - 1 / 16)) / 2                   # four loops, 8 colours, same exponent: 4p(1-p) = 2^-4
    e4sq = (12 * p4) ** (1 / 3) / 16                        # from (16 eps^2)^3/12 = p
    ok &= abs((16 * e4sq) ** 3 / 12 - p4) < 1e-15 and abs((4 * p4 * (1 - p4)) ** (64 / 16) - 2.0 ** (-64 / 4)) < 1e-18
    nat = []
    for beta in (1.0, 2.5, 10.0):
        for name, fac, expo in (("COL-89: two loops, 98 colours, eps = 1/16", 4096.0, 1 / 98),
                                ("two loops, 4 colours, eps = 1/16", 4096.0, 1 / 4),
                                ("four loops, 8 colours, same block exponent", 32 / e4sq, 1 / 4)):
            mu = 1 / (5 * 64 / 4 + fac * beta)
            nat.append({"beta": beta, "variant": name, "mu": mu, "beta_mu": beta * mu, "lag_s": math.ceil(4 / math.sqrt(mu)),
                        "log2_delta_B_per_B^2": -expo})
    INFO["D6_natural_scale_variants"] = nat
    check("D6 with the colourings of D3 the block exponent of (89.3) improves from B^2/98 to B^2/4 at the same eps = 1/16 "
          "(mu = [5B^2/4 + 4096 beta]^-1, source bound 16 delta_B + 32(I - P)); four loops at the same exponent give "
          "[5B^2/4 + 890 beta]^-1", ok and abs(32 / e4sq - 890) < 1,
          "beta mu at B = 8, beta = 2.5: %.2e (two loops), %.2e (four loops); lag %d and %d"
          % (nat[4]["beta_mu"], nat[5]["beta_mu"], nat[4]["lag_s"], nat[5]["lag_s"]))


def sec_d_source():
    ok = True
    for seed in range(12):
        rg = np.random.default_rng(1000 + seed)
        n, qn, delta = 12, 3, 0.2
        vec = rg.standard_normal((n, 3))
        vec /= np.linalg.norm(vec, axis=1, keepdims=True)
        kern = np.exp(rg.uniform(0.5, 3.0) * vec @ vec.T)
        d = kern.sum(1)
        p, pi = kern / d[:, None], d / d.sum()
        back = (pi[:, None] * p) / pi[None, :]            # back[x, y] = Pr(X_t = x | X_(t+1) = y)
        bad = np.zeros((n, n), bool)
        for _ in range(qn):
            for y in range(n):
                tot = 0.0
                for x in rg.permutation(n):
                    if tot + back[x, y] <= delta:
                        tot += back[x, y]
                        bad[x, y] = True
        weight = ((pi[:, None] * p) * bad).sum(1)
        big = np.diag(pi)
        ok &= np.linalg.eigvalsh(2 * qn * delta * big + 4 * qn * (big - big @ p) - np.diag(weight))[0] >= -1e-12
    check("D7 (84.3) pattern on 12 finite reversible chains: J*1_A J <= 2 q delta I + 4 q (I - P) when A is covered by q "
          "events of conditional probability <= delta given a sigma-field containing the adjacent slice", ok)


def sec_d_block():
    rows, ok = [], True
    for trial in range(10):
        length, b = (8, 4) if trial % 2 == 0 else (12, 4)
        kappa = (0.0, 4.0, 20.0, 100.0, 400.0)[trial % 5]
        if kappa == 0:
            u1, u2 = q.qunit(rng, length * length), q.qunit(rng, length * length)
        else:
            u1, u2 = q.vmf_s3(rng, kappa, E0, length * length), q.vmf_s3(rng, kappa, E0, length * length)
        u1, u2 = u1.reshape(length, length, 4), u2.reshape(length, length, 4)
        lap = q.cov_laplacian(q.adjoint_field(u1), q.adjoint_field(u2))
        for name, loops, fac in (("two", q.LOOPS2, 64.0), ("four", q.LOOPS4, 128.0)):
            lam = np.linalg.eigvalsh(q.plane_grams(u1, u2, loops))[..., 0]
            tau = np.quantile(lam, 0.35)
            anchors = lam > tau
            keep = []
            for bx in range(length // b):
                for by in range(length // b):
                    blk = anchors[bx * b:(bx + 1) * b, by * b:(by + 1) * b]
                    if (~blk).sum() < math.ceil(b * b / 2):
                        keep += [(bx * b + i) * length + (by * b + j) for i in range(b) for j in range(b)]
            if not keep:
                continue
            dof = np.concatenate([[3 * v, 3 * v + 1, 3 * v + 2] for v in keep])
            floor = np.linalg.eigvalsh(lap[np.ix_(dof, dof)])[0]
            mu = 1 / (5 * b * b / 4 + fac / tau)
            ok &= floor >= mu
            rows.append({"L": length, "kappa": kappa, "loops": name, "good_blocks": len(keep) // (b * b),
                         "floor": floor, "mu": mu, "floor_over_mu": floor / mu})
    INFO["D8_block_floor"] = rows
    check("D8 (84.4) on random SU(2) planes (Haar to kappa = 400), anchors at threshold tau, vectors supported on good "
          "blocks: E_cov >= [5B^2/4 + 64/tau]^-1 |xi|^2, and [5B^2/4 + 128/tau]^-1 with four-loop anchors", ok and len(rows) > 10,
          "true floor / mu between %.0f and %.0f" % (min(t["floor_over_mu"] for t in rows), max(t["floor_over_mu"] for t in rows)))


# ================================================================ E. COL-85

def exp_poly(x, v, order=5, terms=70):
    """Taylor coefficients in t of exp(x + t v) (imaginary quaternions x, v), shape (order, 4)."""
    base = np.zeros((order, 4))
    base[0, 1:], base[1, 1:] = x, v
    term = np.zeros((order, 4))
    term[0, 0] = 1.0
    total = term.copy()
    for n in range(1, terms):
        new = np.zeros((order, 4))
        for i in range(order):
            for j in range(order - i):
                new[i + j] += q.qmul(term[i], base[j])
        term = new / n
        total += term
    return total


def haar_pot_hess(x):
    rho = np.linalg.norm(x)
    rad = 2 * (1 / math.sin(rho) ** 2 - 1 / rho ** 2)
    tan = 2 * (1 / rho - 1 / math.tan(rho)) / rho
    return tan * np.eye(3) + (rad - tan) * np.outer(x, x) / rho ** 2


def sec_e_chart():
    worst_j, worst_h, mineig = 0.0, 0.0, 9.0
    for _ in range(150):
        rho = rng.uniform(0.05, 3.0)
        x = q.rand_ball(rng, rho, boundary=True)
        jac = np.column_stack([(q.qexp(x + 1e-6 * e) - q.qexp(x - 1e-6 * e)) / 2e-6 for e in np.eye(3)])
        worst_j = max(worst_j, abs(math.sqrt(np.linalg.det(jac.T @ jac)) - (math.sin(rho) / rho) ** 2))
        fd = q.num_hess(lambda z: -2 * math.log(math.sin(np.linalg.norm(z)) / np.linalg.norm(z)), x, 2e-4)
        worst_h = max(worst_h, np.abs(fd - haar_pot_hess(x)).max() / (1 + np.abs(haar_pot_hess(x)).max()))
        mineig = min(mineig, np.linalg.eigvalsh(haar_pot_hess(x))[0])
    lim = haar_pot_hess(np.array([1e-3, 0, 0]))
    check("E1 exponential chart: Haar density (sin|x|/|x|)^2; potential -2 log(sin|x|/|x|) has radial Hessian "
          "2(csc^2 - rho^-2), tangential 2(1/rho - cot rho)/rho, both >= 0 with limit 2/3 at 0",
          worst_j < 1e-7 and worst_h < 1e-5 and mineig >= 0 and np.abs(lim - (2 / 3) * np.eye(3)).max() < 1e-5,
          "Jacobian diff %.1e, Hessian rel diff %.1e, min eig %.4f" % (worst_j, worst_h, mineig))
    dmax, viol = [0.0] * 5, 0.0
    for _ in range(400):
        rho = rng.choice([0.01, 0.3, 1.0, 2.5, 3.1])
        x = q.rand_ball(rng, rho, boundary=rng.uniform() < 0.7)
        v = rng.standard_normal(3)
        v /= np.linalg.norm(v)
        co = exp_poly(x, v)
        for k in range(1, 5):
            dmax[k] = max(dmax[k], math.factorial(k) * np.linalg.norm(co[k]))
        nx = np.linalg.norm(x)
        d2 = 2 * co[2]
        jac = np.column_stack([exp_poly(x, e, order=2)[1] for e in np.eye(3)])
        j0 = np.vstack([np.zeros(3), np.eye(3)])
        viol = max(viol, np.linalg.norm(jac - j0, 2) - nx, np.linalg.norm(co[0] - E0) - nx,
                   np.linalg.norm(d2 + E0) - nx, abs(d2[0] + 1) - nx * nx / 2, np.linalg.norm(jac, 2) - 1)
    check("E2 exact Taylor arithmetic of exp: |D^k Q(x)[v^k]| <= 1 for k = 1..4 and |x| up to 3.1",
          max(dmax[1:]) <= 1 + 1e-10, "max norms %.6f %.6f %.6f %.6f" % tuple(dmax[1:]))
    check("E2 ||J_x - J_0|| <= |x|, |Q(x) - e0| <= |x|, |D^2Q(x)[v,v] + e0| <= |x|, real part within |x|^2/2, ||J_x|| <= 1",
          viol <= 1e-10, "max violation %.1e" % viol)


def e3_min(p, r, delta, temporal=False):
    x, y = p[0:3] * (r / max(np.linalg.norm(p[0:3]), 1.0)), p[3:6] * (r / max(np.linalg.norm(p[3:6]), 1.0))
    vq = p[6:10] / np.linalg.norm(p[6:10])
    ax = p[10:13] / np.linalg.norm(p[10:13])
    half = math.asin(delta / 2)
    g = np.concatenate([[math.cos(half)], math.sin(half) * ax])
    if temporal:
        rm, o = q.lmat(g), np.eye(3)
    else:
        rm, o = q.lmat(q.qmul(vq, g)) @ q.rmat(q.qconj(vq)), q.ad3(vq)
    hess = q.num_hess(lambda z: -q.qexp(z[:3]) @ rm @ q.qexp(z[3:]), np.concatenate([x, y]), 2e-4)
    if temporal:
        return hess
    return np.linalg.eigvalsh(hess - 0.5 * lap6(o))[0]


def sec_e_edge():
    table, ok = [], True
    for r, delta in ((0.01, 0.01), (0.05, 0.0), (0.02, 0.1), (0.1, 0.02), (0.3, 0.3), (0.5, 0.0), (0.004, 0.004)):
        worst = 0.0
        for _ in range(400):
            p = rng.standard_normal(13) * 1.5
            worst = min(worst, e3_min(p, r, delta))
        for _ in range(3):
            res = optimize.minimize(e3_min, rng.standard_normal(13) * 1.5, args=(r, delta), method="Nelder-Mead",
                                    options={"maxiter": 500, "xatol": 1e-7, "fatol": 1e-12})
            worst = min(worst, res.fun)
        used = -worst / (r + delta) ** 2
        ok &= used <= 5 + 1e-3
        table.append({"r": r, "delta": delta, "worst_min_eig": worst, "constant_used": used})
    INFO["E3_edge_bound"] = table
    check("E3 (85.1): Hess(edge)/beta - (1/2)[[I,-O],[-O^T,I]] >= -5 (r+delta)^2 I for 7 (r, delta), random + Nelder-Mead",
          ok, "largest constant actually needed: " + ", ".join("%.2f" % t["constant_used"] for t in table))
    cmin, bmax = 9.0, 0.0
    for r, delta in ((0.01, 0.01), (0.05, 0.1), (0.2, 0.1), (0.3, 0.0)):
        for _ in range(150):
            h = e3_min(rng.standard_normal(13) * 1.5, r, delta, temporal=True)
            cmin = min(cmin, (np.linalg.eigvalsh(h[:3, :3])[0] - 1) / (r + delta) ** 2,
                       (np.linalg.eigvalsh(h[3:, 3:])[0] - 1) / (r + delta) ** 2)
            bmax = max(bmax, np.linalg.norm(h[:3, 3:], 2))
    check("E4 temporal edge in the exponential chart: diagonal blocks >= 1 - 2(r+delta)^2, mixed block norm <= 1",
          cmin >= -2 - 1e-3 and bmax <= 1 + 1e-6, "worst (diag - 1)/(r+delta)^2 = %.3f, max ||B|| = %.6f" % (cmin, bmax))
    ok = True
    for sq in (Fr(1), Fr(1, 2), Fr(1, 10), Fr(1, 1000), Fr(1, 10 ** 40)):
        mu = sq * sq
        r = sq / 32
        m, c, ell = mu / 4, 1 - 2 * (2 * r) ** 2, sq / 4
        ok &= mu / 2 - 20 * (2 * r) ** 2 >= m and c == 1 - mu / 128 and c - ell >= Fr(1, 2)
        ok &= (c - ell) * (m + c + ell) >= 1 + 3 * mu / 64 and m + c >= 1
        s = -(-4 // sq)
        ok &= 1 + s * sq / 4 >= 2
    check("E5 85b arithmetic (exact, sqrt(mu) from 1 to 1e-40): mu/2 - 20(r+delta)^2 >= mu/4, c = 1 - mu/128, "
          "(c-ell)(m+c+ell) >= 1 + 3mu/64, Bernoulli at s = ceil(4/sqrt(mu))", ok)


def gauss_chain(nsite, nt, masks, m, c, rg, homogeneous):
    idx = {}
    for t in range(nt):
        for i in masks[t]:
            idx[(t, i)] = len(idx)
    lam = np.zeros((len(idx), len(idx)))
    for t in range(nt):
        free = sorted(masks[t])
        if free:
            a = np.zeros((nsite, 2)) if homogeneous else rg.standard_normal((nsite, 2))
            s = m * np.eye(nsite) + a @ a.T
            ii = [idx[(t, i)] for i in free]
            lam[np.ix_(ii, ii)] += s[np.ix_(free, free)]
        for i in range(nsite):
            ca, cb = (c, c) if homogeneous else (c + rg.uniform(0, 0.3), c + rg.uniform(0, 0.3))
            bb = 1.0 if homogeneous else rg.uniform(-1, 1)
            here = (t, i) in idx
            if t == 0 and here:
                lam[idx[(t, i)], idx[(t, i)]] += ca
            if t == nt - 1:
                if here:
                    lam[idx[(t, i)], idx[(t, i)]] += cb
                continue
            nxt = (t + 1, i) in idx
            if here:
                lam[idx[(t, i)], idx[(t, i)]] += ca
            if nxt:
                lam[idx[(t + 1, i)], idx[(t + 1, i)]] += cb
            if here and nxt:
                lam[idx[(t, i)], idx[(t + 1, i)]] -= bb
                lam[idx[(t + 1, i)], idx[(t, i)]] -= bb
    return lam, idx


def canon(cov, ia, ib):
    if not ia or not ib:
        return 0.0
    saa, sbb, sab = cov[np.ix_(ia, ia)], cov[np.ix_(ib, ib)], cov[np.ix_(ia, ib)]
    ev = np.linalg.eigvals(np.linalg.solve(saa, sab) @ np.linalg.solve(sbb, sab.T)).real
    return math.sqrt(max(ev.max(), 0.0))


def sec_e_masks():
    ok, tight = True, 0.0
    for trial in range(60):
        rg = np.random.default_rng(5000 + trial)
        nsite, nt = 5, 12
        m, c = ((0.25, 0.99), (0.01, 0.9995), (1e-4, 0.999995))[trial % 3]
        rho = 1 / (m + c + q.best_ell(m, c, 1.0))
        masks = [set(i for i in range(nsite) if rg.uniform() < (0.75 if trial % 4 else 1.0)) for _ in range(nt)]
        if trial % 7 == 3:
            masks[5] = set()
        lam, idx = gauss_chain(nsite, nt, masks, m, c, rg, homogeneous=False)
        cov = np.linalg.inv(lam)
        for t in range(nt - 1):
            for lag in (1, 2, 4):
                if t + lag < nt:
                    ia = [idx[(t, i)] for i in sorted(masks[t])]
                    ib = [idx[(t + lag, i)] for i in sorted(masks[t + lag])]
                    ok &= canon(cov, ia, ib) <= rho ** lag + 1e-9
    for m, c in ((0.25, 0.99), (0.01, 0.9995), (1e-4, 0.999995)):
        nt = 400 if m > 1e-3 else 4000
        lam, idx = gauss_chain(1, nt, [{0}] * nt, m, c, None, homogeneous=True)
        cov = np.linalg.inv(lam)
        val = canon(cov, [idx[(nt // 2, 0)]], [idx[(nt // 2 + 1, 0)]])
        rho = 1 / (m + c + q.best_ell(m, c, 1.0))
        ok &= val <= rho + 1e-9
        tight = max(tight, rho - val)
    check("E6 Gaussian chains with random time-varying free masks (including empty slices) and the homogeneous chain: "
          "adjacent canonical correlation <= 1/(m + c + ell_best), lag s <= its s-th power", ok)
    check("E6 the Riccati/LC bound with the optimal ell is attained by the homogeneous Gaussian chain", tight < 1e-6,
          "max gap %.1e" % tight)


# ================================================================ F. COL-86

_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)


def _dyadic_gl(f, cuts):
    """Gauss-Legendre (64 nodes) on each piece of a dyadic subdivision; f takes numpy arrays."""
    total = 0.0
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        mid, half = (lo + hi) / 2, (hi - lo) / 2
        total += half * float(np.sum(_GL_W * f(mid + half * _GL_X)))
    return total


def cap_tail(kappa, gam, psi):
    """Pr(angle to the cap centre > psi) under exp(kappa <m, U>); gam = angle between m and the cap centre."""

    def f(phi):
        if gam < 1e-12:
            return np.sin(phi) ** 2 * np.exp(kappa * (np.cos(phi) - 1))
        d = kappa * np.sin(phi) * math.sin(gam)
        small = d < 1e-7
        two = (np.exp(kappa * (np.cos(phi - gam) - 1)) - np.exp(kappa * (np.cos(phi + gam) - 1))) / (2 * np.where(small, 1.0, d))
        return np.sin(phi) ** 2 * np.where(small, np.exp(kappa * (np.cos(phi) * math.cos(gam) - 1)), two)

    # the integrand can be sharply peaked at psi or at gam: integrate over dyadic pieces around both
    cuts = {psi, math.pi}
    for j in range(1, 46):
        cuts.add(psi + (math.pi - psi) * 2.0 ** (-j))
        for c in (gam - math.pi * 2.0 ** (-j), gam + math.pi * 2.0 ** (-j)):
            if psi < c < math.pi:
                cuts.add(c)
    if psi < gam < math.pi:
        cuts.add(gam)
    return (2 / math.pi) * _dyadic_gl(f, sorted(cuts)) / zs(kappa)


def cap_tail_log(kappa, psi):
    """log Pr(angle to the mode > psi), computed without underflow."""
    cuts = sorted({psi, math.pi} | {psi + (math.pi - psi) * 2.0 ** (-j) for j in range(1, 46)})
    total = _dyadic_gl(lambda p: np.sin(p) ** 2 * np.exp(kappa * (np.cos(p) - math.cos(psi))), cuts)
    return kappa * (math.cos(psi) - 1) + math.log(2 / math.pi * total) - math.log(zs(kappa))


def cap_mass(kappa, psi):
    """Pr(angle to the mode <= psi)."""
    val = integrate.quad(lambda p: math.sin(p) ** 2 * math.exp(kappa * (math.cos(p) - 1)), 0, psi, epsabs=0, epsrel=1e-11)[0]
    return (2 / math.pi) * val / zs(kappa)


def sec_f():
    norm = max(abs(cap_tail(k, g, 0.0) - 1) for k in (0.0, 3.0, 40.0, 400.0) for g in (0.0, 0.4, 2.0, math.pi))
    rows, worst = [], float("inf")
    for beta in (0.25, 1.0, 4.0, 16.0, 64.0, 256.0):
        for rad in (1 / 8, 1 / 16, 1 / 32):
            psi = 2 * math.asin(rad / 2)
            pr = rad ** 3 * math.exp(-16 * beta * rad * rad) / 1536
            for kappa in (0.0, 1.5 * beta, 6.0 * beta):
                for gam in (0.0, 0.5 * psi, psi, 0.3, 1.5, math.pi):
                    worst = min(worst, cap_tail(kappa, gam, psi) / pr)
            rows.append({"beta": beta, "R": rad, "p_R": pr, "true_min_complement": cap_tail(6 * beta, 0.0, psi)})
    INFO["F1_cap_complement"] = rows
    check("F1 cap formula normalised; every chord cap of radius R <= 1/8 has complement probability >= "
          "p_R = R^3 exp(-16 beta R^2)/1536 for |H| <= 6 beta (324 cases)", norm < 1e-8 and worst >= 1,
          "min of complement/p_R = %.1f" % worst)
    psi8 = 2 * math.asin(1 / 16)
    same = abs(cap_tail_log(384.0, psi8) - math.log(cap_tail(384.0, 0.0, psi8)))
    expo = [-cap_tail_log(6 * b, psi8) / (b / 64) for b in (1024.0, 16384.0, 262144.0)]
    INFO["F1_true_exponent_over_beta_R2"] = expo
    check("F1 the smallest complement probability (cap at the mode, |H| = 6 beta) decays like exp(-3 beta R^2) up to a "
          "power of beta, not exp(-16 beta R^2)", same < 1e-8 and abs(expo[-1] - 3) < 0.01 and expo[0] < expo[1] < expo[2] < 3,
          "-log(p)/(beta R^2) at R = 1/8, beta = 1024, 16384, 262144: %.4f %.4f %.4f" % tuple(expo))
    ok, thr = True, {}
    const = math.log(5 * 786432)
    for cc in (0.37, 0.5, 4.0, 7.9, 9.0):
        # log(M p_(1/8)) with M = a^-2/5, beta = cc log(1/a), la = log(1/a)
        vals = [2 * la - cc * la / 4 - const for la in (10.0, 100.0, 1000.0, 10000.0)]
        grows = all(b > a for a, b in zip(vals, vals[1:]))
        ok &= grows == (cc < 8) and (vals[-1] > 0) == (cc < 8)
        if cc < 8:
            thr[cc] = const / (2 - cc / 4)
    INFO["F2_log_inverse_spacing_where_M_p_exceeds_1"] = thr
    check("F2 (86.1) arithmetic: log(M p_(1/8)) = (2 - c/4) log(1/a) - log(5 x 786432) for beta = c log(1/a); it tends "
          "to +infinity exactly when c < 8", ok and abs(math.exp(-1.0) / 786432 - (1 / 8) ** 3 * math.exp(-16 * 4 / 64) / 1536) < 1e-18,
          "M p > 1 once log(1/a) exceeds " + ", ".join("%.1f (c=%g)" % (v, k) for k, v in thr.items()))
    rows = []
    eps4 = (3 * math.exp(-16) / 4096) ** (1 / 6)
    for beta in (1.0, 2.5, 10.0):
        for name, leps, fac in (("packet", -196 - math.log(100), 16), ("four loops", math.log(eps4), 32)):
            lmu = -math.log(5 * 16 / 4 + fac * beta * math.exp(-2 * leps)) if leps > -50 else 2 * leps - math.log(fac * beta)
            lr = lmu / 2 - math.log(32)
            small = math.log(2 / (3 * math.pi)) + 3 * lr - math.log(zs(6 * beta))
            exact = math.log(cap_mass(6 * beta, math.exp(lr))) if lr > -200 else small
            rows.append({"beta": beta, "variant": name, "log10_cap_radius": lr / math.log(10),
                         "log10_max_free_fraction": exact / math.log(10), "small_radius_formula_log10": small / math.log(10)})
    INFO["F3_deleted_fraction_ceiling"] = rows
    # the same ceiling when mu is replaced by the covariant floor seen at Wilson equilibrium (wilson_plane.py: beta x
    # floor between 0.38 and 1.15), with the packet's cap rule r = sqrt(mu)/32; radius in units of (6 beta)^(-1/2)
    scen = []
    for bmu in (0.38, 0.59, 0.82, 1.15):
        xsd = math.sqrt(6 * bmu) / 32
        scen.append({"beta_mu": bmu, "cap_radius_in_sd": xsd,
                     "ceiling_beta_2.5_and_10": [cap_mass(6 * b, xsd / math.sqrt(6 * b)) for b in (2.5, 10.0)]})
    INFO["F3_ceiling_with_measured_floor"] = scen
    # COL-89 constants (mu <= 1/(4096 beta)): the packet's (89.5) uses the cap constant 404 of COL-78
    x89 = math.sqrt(6 / 4096) / 32
    c89 = max(cap_mass(6 * b, x89 / math.sqrt(6 * b)) for b in (1.0, 2.5, 10.0))
    INFO["F3_ceiling_with_col89_mu"] = {"cap_radius_in_sd": x89, "single_site_ceiling": c89, "five_sites": c89 ** 5,
                                        "packet_single_site_bound": 404 / 2048 ** 3, "packet_five_sites": (404 / 2048 ** 3) ** 5}
    check("F3 COL-89 (89.5): with mu <= 1/(4096 beta) and r = sqrt(mu)/32 the single-site cap probability is at most "
          "404/2048^3 (packet) and in fact below 5e-10; five sites give E f_free <= 3.2e-37 (packet) and below 3e-47",
          c89 < 5e-10 < 404 / 2048 ** 3 and c89 ** 5 < 3e-47 and (404 / 2048 ** 3) ** 5 < 3.2e-37,
          "single site %.2e (packet %.2e), five sites %.1e (packet %.1e)" % (c89, 404 / 2048 ** 3, c89 ** 5, (404 / 2048 ** 3) ** 5))
    # what 85b would need for a cap of x natural standard deviations (delta = 0): slice bound m = mu/2 - 4 C r^2 and
    # (81.3) with c = 1 - 2 r^2, kappa = 1, i.e. c (m + c) > 1; C = 5 is (85.1), C = 0.67 the smallest value seen in E3
    need, ok_need = [], True
    for cc in (5.0, 0.67):
        for xsd in (1.0, 1.5, 2.0):
            row = {"C": cc, "cap_radius_in_sd": xsd, "beta_mu_needed_large_beta": 8 * (cc + 1) * xsd ** 2 / 6,
                   "cap_mass_beta_10": cap_mass(60.0, xsd / math.sqrt(60.0))}
            for b in (10.0, 1000.0):
                rr = xsd / math.sqrt(6 * b)
                cq = 1 - 2 * rr * rr
                mu_need = 2 * (4 * cc * rr * rr + (1 - cq * cq) / cq)
                row["beta_mu_needed_beta_%g" % b] = b * mu_need
                for fac, want in ((1.02, True), (0.98, False)):
                    mq = fac * mu_need / 2 - 4 * cc * rr * rr
                    ok_need &= (q.best_ell(mq, cq, 1.0) is not None) == want
            ok_need &= abs(row["beta_mu_needed_beta_1000"] / row["beta_mu_needed_large_beta"] - 1) < 0.01
            need.append(row)
    INFO["F3_budget_needed_for_natural_caps"] = need
    check("F3 budget: with r = sqrt(mu)/32 and beta mu <= 1.15 the ceiling stays below 2e-4; a cap of x natural "
          "standard deviations needs beta mu > 8 (C + 1) x^2/6 (large beta), i.e. 32 for x = 2 with C = 5",
          ok_need and all(max(t["ceiling_beta_2.5_and_10"]) < 2e-4 for t in scen)
          and abs(need[2]["beta_mu_needed_large_beta"] - 32) < 1e-12,
          "ceiling %.1e to %.1e; beta mu needed for x = 1, 1.5, 2: %s (C = 5), %s (C = 0.67)"
          % (min(min(t["ceiling_beta_2.5_and_10"]) for t in scen), max(max(t["ceiling_beta_2.5_and_10"]) for t in scen),
             ", ".join("%.1f" % t["beta_mu_needed_large_beta"] for t in need[:3]),
             ", ".join("%.1f" % t["beta_mu_needed_large_beta"] for t in need[3:])))
    mono = all(cap_mass(k, 0.05) <= cap_mass(60.0, 0.05) + 1e-15 for k in (0.0, 5.0, 20.0, 59.0))
    off = all(1 - cap_tail(60.0, g, 0.05) <= cap_mass(60.0, 0.05) + 1e-12 for g in (0.02, 0.05, 0.2, 1.0, 3.0))
    check("F3 deleted-fraction ceiling: Pr(active link in its cap) <= cap mass at the mode with |H| = 6 beta; with "
          "r = sqrt(mu)/32 this is below 1e-10 (four-loop constants) and below 1e-260 (packet constants)",
          mono and off and all(t["log10_max_free_fraction"] < (-10 if t["variant"] == "four loops" else -260) for t in rows),
          "log10 ceiling at beta = 2.5: packet %.0f, four loops %.1f" % (rows[2]["log10_max_free_fraction"],
                                                                        rows[3]["log10_max_free_fraction"]))

    # guard rule: exhaustive fibre structure on a 3 x 2 space-time strip with 4 values per site, cap = {0, 1}
    sites = [(i, t) for t in range(2) for i in range(3)]
    nbrs = {s: [u for u in sites if abs(u[0] - s[0]) + abs(u[1] - s[1]) == 1] for s in sites}
    forced = {(2, 0)}                                             # a site retained by an exterior flag (bad block)
    fibres = {}
    for cfg in itertools.product(range(4), repeat=len(sites)):
        val = dict(zip(sites, cfg))
        fail = {s for s in sites if val[s] >= 2}
        kept = fail | {u for s in fail for u in nbrs[s]} | forced
        label = (tuple(val[s] < 2 for s in sites), tuple(val[s] if s in kept else None for s in sites))
        fibres.setdefault(label, []).append(cfg)
    ok = True
    for label, cfgs in fibres.items():
        free = [k for k, v in enumerate(label[1]) if v is None]
        ok &= len(cfgs) == 2 ** len(free) and all(label[0][k] for k in free)
        ok &= {tuple(c[k] for k in free) for c in cfgs} == set(itertools.product(range(2), repeat=len(free)))
    refl = {(i, t): (i, 1 - t) for (i, t) in sites}
    forced_sym = {refl[s] for s in forced} | forced
    sym = True
    for cfg in itertools.product(range(4), repeat=len(sites)):
        val = dict(zip(sites, cfg))
        rval = {refl[s]: v for s, v in val.items()}
        kept = lambda vv: ({s for s in sites if vv[s] >= 2} | {u for s in sites if vv[s] >= 2 for u in nbrs[s]} | forced_sym)
        sym &= {refl[s] for s in kept(val)} == kept(rval)
    check("F4 guard rule (retain cap failures, their neighbours and flagged sites; record cap bits and retained values): "
          "every label fibre is exactly the product of the free sites' caps (4096 configurations), and a "
          "reflection-symmetric flag set gives a reflection-symmetric mask", ok and sym, "%d labels" % len(fibres))

    ok = True
    for seed in range(10):
        rg = np.random.default_rng(7000 + seed)
        n = 12
        vec = rg.standard_normal((n, 4))
        vec /= np.linalg.norm(vec, axis=1, keepdims=True)
        kern = np.exp(rg.uniform(0.5, 4.0) * vec @ vec.T)
        d = kern.sum(1)
        pi = d / d.sum()
        sym = np.diag(1 / np.sqrt(d)) @ kern @ np.diag(1 / np.sqrt(d))       # P in an orthonormal basis of L^2(pi)
        zc = sla.null_space(np.sqrt(pi)[None, :])                            # centred subspace
        pc = zc.T @ sym @ zc
        ev = np.sort(np.linalg.eigvalsh(pc))[::-1]
        for rank in (1, 3, 6):
            for s, ell in ((1, 0), (3, 1), (8, 2)):
                qop = rg.standard_normal((rank, n - 1)) @ np.linalg.matrix_power(pc, ell)
                ker = sla.null_space(qop)
                top = np.linalg.eigvalsh(ker.T @ np.linalg.matrix_power(pc, s) @ ker)[-1]
                ok &= top >= ev[rank] ** s - 1e-12
    check("F5 rank floor: for every observation of rank n on the centred space, some unit w with Q P^l w = 0 has "
          "<w, P^s w> >= lambda_(n+1)(P)^s (min-max; 10 chains x 9 cases)", ok)


def sec_g():
    # Lemma S': if the observation contains the cell of the adjacent slice and the log transition density oscillates
    # by at most D inside a cell, then I - Q*Q <= [1 + (e^D - 1)^2/2] (I - P^2); no convexity or contraction input.
    ok, worst, dvals = True, 0.0, []
    for seed in range(12):
        rg = np.random.default_rng(8100 + seed)
        ncell, per = 6, 3
        centres = rg.standard_normal((ncell, 4))
        centres /= np.linalg.norm(centres, axis=1, keepdims=True)
        spread = (0.02, 0.1, 0.3)[seed % 3]
        vec = np.repeat(centres, per, axis=0) + spread * rg.standard_normal((ncell * per, 4))
        vec /= np.linalg.norm(vec, axis=1, keepdims=True)
        n = len(vec)
        kern = np.exp(rg.uniform(1.0, 6.0) * vec @ vec.T) * np.outer(w := rg.uniform(0.5, 2.0, n), w)
        d = kern.sum(1)
        pi = d / d.sum()
        dens = kern / np.outer(d, d) * d.sum()                              # transition density with respect to pi
        sym = np.diag(1 / np.sqrt(d)) @ kern @ np.diag(1 / np.sqrt(d))      # P on an orthonormal basis of L^2(pi)
        ok &= np.allclose(dens * pi[None, :], kern / d[:, None]) and np.linalg.eigvalsh(sym)[0] > -1e-12
        cells = [list(range(c * per, (c + 1) * per)) for c in range(ncell)]
        dosc = max(np.max(np.abs(np.log(dens[a]) - np.log(dens[b]))) for cell in cells for a in cell for b in cell)
        proj = np.zeros((n, n))
        for cell in cells:
            u = np.zeros(n)
            u[cell] = np.sqrt(pi[cell])
            proj += np.outer(u, u) / pi[cell].sum()
        loss = np.eye(n) - sym @ proj @ sym                                  # I - Q*Q for Q w = E[w(X_1) | cell(X_0)]
        ref = np.eye(n) - sym @ sym
        const = 1 + (math.exp(dosc) - 1) ** 2 / 2
        ok &= np.linalg.eigvalsh(const * ref - loss)[0] > -1e-10 and np.linalg.eigvalsh(loss - ref)[0] > -1e-10
        zc = sla.null_space(np.sqrt(pi)[None, :])
        ratio = sla.eigh(zc.T @ loss @ zc, zc.T @ ref @ zc, eigvals_only=True)[-1]
        worst = max(worst, (ratio - 1) / (const - 1))
        dvals.append(dosc)
    check("F6 rounded slice: I - P^2 <= I - Q*Q <= [1 + (e^D - 1)^2/2] (I - P^2) when the observation is the cell of the "
          "adjacent slice and D bounds the oscillation of the log transition density inside a cell (12 finite "
          "reversible chains)", ok, "D between %.2f and %.2f; largest (measured excess)/(allowed excess) = %.3f"
          % (min(dvals), max(dvals), worst))

    # COL-87b: at precision t = beta and observation z = 0 the posterior of the Wilson pair is phi(X) phi(Y) x Haar,
    # so Cov(S_e | z = 0) = I/2 for every beta. One-link model (phi = 1): exp(beta x.y - t |x+y|^2/2 + z.(x+y)).
    rg = np.random.default_rng(8200)
    x, y = q.qunit(rg, 4000), q.qunit(rg, 4000)
    const_dev = np.max(np.abs(7.5 * np.sum(x * y, axis=1) - 7.5 * np.sum((x + y) ** 2, axis=1) / 2 + 7.5))
    big = q.qunit(rg, 400000) + q.qunit(rg, 400000)
    cov = big.T @ big / len(big)
    check("G1 erratum to AUDIT-COL63-64 section 5.5 (COL-87b): beta x.y - beta |x+y|^2/2 is constant on unit quaternions, "
          "so at t = beta, z = 0 the posterior is a product and Cov(S_e | z = 0) = I/2 for every beta; the pointwise "
          "conjecture Cov(S | z) <= C/t is false", const_dev < 1e-12 and np.max(np.abs(cov - np.eye(4) / 2)) < 0.005,
          "max deviation of the Haar-pair covariance from I/2: %.4f" % np.max(np.abs(cov - np.eye(4) / 2)))

    # By-product of the axis lemma (D2): the observed three-loop frame of COL-63 (Lemma B of AUDIT-COL63-64) obeys
    # Pr(lambda_v <= u | S) <= (3/2) u^2, in place of (27/8) u^2. Edges q_e ~ N(mu_e, I_4), twelve edges, three loops.
    rg = np.random.default_rng(8300)
    worst, n = 0.0, 500000
    e0 = np.array([1.0, 0, 0, 0])
    cases = [np.zeros((12, 4))] + [m * np.tile(e0, (12, 1)) for m in (1.0, 3.0, 10.0, 30.0)]
    cases += [3.0 * q.qunit(rg, 12), 8.0 * q.qunit(rg, 12), np.concatenate([20.0 * np.tile(e0, (8, 1)), np.zeros((4, 4))])]
    for mus in cases:
        qs = mus[None, :, :] + rg.standard_normal((n, 12, 4))
        rad = np.linalg.norm(qs, axis=2)
        us = qs / rad[:, :, None]
        wmat = np.zeros((n, 3, 3))
        for i in range(3):
            a, b, c, d = (us[:, 4 * i + j] for j in range(4))
            hol = q.qmul(q.qmul(a, b), q.qmul(q.qconj(c), q.qconj(d)))
            g = 1.0 / np.sum(rad[:, 4 * i:4 * i + 4] ** -2.0, axis=1)
            w = np.sqrt(g)[:, None] * hol[:, 1:]
            wmat += w[:, :, None] * w[:, None, :]
        lam = 4 * (np.trace(wmat, axis1=1, axis2=2) - np.linalg.eigvalsh(wmat)[:, -1])
        for u in (0.02, 0.05, 0.1, 0.2, 0.4):
            emp = float(np.mean(lam <= u))
            worst = max(worst, (emp - 3 * math.sqrt(emp / n)) / (1.5 * u * u))
    check("G2 by-product for the observed frame of COL-63: Pr(lambda_v <= u | S) <= (3/2) u^2 (axis lemma with the "
          "constant 2 in place of 3), 8 sets of means, 5 x 10^5 samples each", worst <= 1.0,
          "largest (empirical - 3 sigma)/bound = %.3f" % worst)

    # Pointer to COL-97 (a first reading, not an audit). Stationary path X_-m..X_m, f >= 0 with ||f|| = 1, tilted law
    # nu_bd = f(X_-m) f(X_m) mu / c, c = <f, P^(2m) f>. By the Markov property nu_bd has density
    # (P^(m-1) f)(X_-1) (P^(m-T) f)(X_T) / c on the segment X_-1..X_T. With second eigenvalue x and eps = x^(m-T) the
    # total variation on the segment is at most (2 E f eps ||g|| + 2 eps^2 ||g||^2)/(2c), g = f - E f.
    def rev_chain(rg, n):
        a = np.exp(rg.standard_normal((n, n)))
        kern = a @ a.T                                       # symmetric, entrywise positive, positive semidefinite
        d = kern.sum(1)
        return kern / d[:, None], d / d.sum()

    rg = np.random.default_rng(8400)
    n, m, tt = 3, 3, 1
    pm, pi = rev_chain(rg, n)
    f = np.abs(rg.standard_normal(n)) + 0.1
    f /= math.sqrt(pi @ f ** 2)
    mu_seg, nu_seg, cc = {}, {}, 0.0
    for path in itertools.product(range(n), repeat=2 * m + 1):
        w = pi[path[0]] * math.prod(pm[path[i], path[i + 1]] for i in range(2 * m))
        key = path[m - 1:m + tt + 1]
        mu_seg[key] = mu_seg.get(key, 0.0) + w
        nu_seg[key] = nu_seg.get(key, 0.0) + w * f[path[0]] * f[path[-1]]
        cc += w * f[path[0]] * f[path[-1]]
    pw = np.linalg.matrix_power
    a, b = pw(pm, m - 1) @ f, pw(pm, m - tt) @ f
    dev = max(abs(nu_seg[k] / cc / mu_seg[k] - a[k[0]] * b[k[-1]] / cc) for k in mu_seg)
    ok = dev < 1e-12 and abs(cc - pi @ (f * (pw(pm, 2 * m) @ f))) < 1e-13
    worst, cases = 0.0, 0
    for seed in range(40):
        rg = np.random.default_rng(8410 + seed)
        n = 12
        pm, pi = rev_chain(rg, n)
        sym = np.diag(np.sqrt(pi)) @ pm @ np.diag(1 / np.sqrt(pi))
        x2 = np.linalg.eigvalsh((sym + sym.T) / 2)[-2]
        f = np.abs(rg.standard_normal(n)) ** rg.choice([1.0, 3.0]) + 1e-3
        f /= math.sqrt(pi @ f ** 2)
        e = pi @ f
        gn = math.sqrt(max(0.0, 1 - e * e))
        for m, tt in ((4, 2), (6, 2), (9, 3), (12, 9), (20, 3)):
            a, b = pw(pm, m - 1) @ f, pw(pm, m - tt) @ f
            c = pi @ (f * (pw(pm, 2 * m) @ f))
            joint = pi[:, None] * pw(pm, tt + 1)
            tv = 0.5 * np.sum(joint * np.abs(np.outer(a, b) / c - 1))
            eps = x2 ** (m - tt)
            bound = (2 * e * eps * gn + 2 * eps * eps * gn * gn) / (2 * c)
            ok &= tv <= bound * (1 + 1e-9) + 1e-14
            worst = max(worst, tv / max(bound, 1e-300))
            cases += 1
    check("G3 pointer to (97.2): on the segment X_-1..X_T the boundary-tilted law f(X_-m) f(X_m) mu / c has density "
          "(P^(m-1) f)(X_-1) (P^(m-T) f)(X_T) / c (all 2187 paths of a 3-state chain), and its total variation from mu "
          "on the segment is at most (2 E f eps ||g|| + 2 eps^2 ||g||^2)/(2c), eps = x^(m-T), x the second eigenvalue "
          "(%d cases)" % cases, ok, "density deviation %.1e; largest TV/bound = %.3f" % (dev, worst))

    # Two-well chain: P = S x R with S = [[1-p, p], [p, 1-p]], w = +-1 the well, P w = x w, x = 1 - 2p, f = sqrt 2 1_(w>0).
    rg = np.random.default_rng(8500)
    pr, pir = rev_chain(rg, 4)
    ok, worst, lowest = True, 0.0, 1.0
    for p in (0.002, 0.01, 0.05, 0.2):
        x = 1 - 2 * p
        pm = np.kron(np.array([[1 - p, p], [p, 1 - p]]), pr)
        pi = np.kron([0.5, 0.5], pir)
        f = np.kron([math.sqrt(2.0), 0.0], np.ones(4))
        for m, tt in ((4, 3), (8, 3), (20, 9), (40, 9), (200, 9), (800, 9)):
            c = pi @ (f * (pw(pm, 2 * m) @ f))
            dens_t = (pw(pm, m + tt) @ f) * (pw(pm, m - tt) @ f) / c       # density of X_T under the tilted law
            tv_t = 0.5 * pi @ np.abs(dens_t - 1)
            formula = (x ** (m + tt) + x ** (m - tt)) / (2 * (1 + x ** (2 * m)))
            dens_1 = (pw(pm, m - 1) @ f) * (pw(pm, m + 1) @ f) / c         # density of X_-1
            tv_1 = 0.5 * pi @ np.abs(dens_1 - 1)
            formula_1 = (x ** (m - 1) + x ** (m + 1)) / (2 * (1 + x ** (2 * m)))
            ok &= abs(tv_t - formula) < 1e-12 and abs(tv_1 - formula_1) < 1e-12
            # f is in the class of COL-97: E f = 1/sqrt 2 and c = (1 + x^(2m))/2 >= 1/2
            ok &= abs(pi @ f - 1 / math.sqrt(2)) < 1e-14 and abs(c - 0.5 * (1 + x ** (2 * m))) < 1e-12
            if x ** (m - tt) >= 0.5:
                ok &= tv_t >= 0.125
                lowest = min(lowest, tv_t)
            worst = max(worst, abs(tv_t - formula))
    y0 = 4 - math.sqrt(15.0)
    ok &= abs(2 * y0 / (1 + y0 * y0) - 0.25) < 1e-14
    check("G4 pointer to (97.2), two-well chain with P w = x w and f = sqrt 2 1_(w>0): the total variation on the slice "
          "X_T is (x^(m+T) + x^(m-T))/(2(1 + x^(2m))), at least 1/8 whenever x^(m-T) >= 1/2; on the slice X_-1 it is "
          "(x^(m-1) + x^(m+1))/(2(1 + x^(2m))), which is 1/8 at x^m = 4 - sqrt 15 = 0.127 as x -> 1", ok,
          "smallest TV with x^(m-T) >= 1/2: %.4f; formula error %.1e" % (lowest, worst))


def main():
    sec_d_tube()
    sec_d_axes()
    sec_d_geometry()
    sec_d_tails()
    sec_d_union()
    sec_d_source()
    sec_d_block()
    sec_e_chart()
    sec_e_edge()
    sec_e_masks()
    sec_f()
    sec_g()
    return q.finish("check_col84_86.py", "Finite checks of COL-84-86 statements and of the sharpened tube, k-loop, "
                    "colouring and ceiling lemmas; quadrature, Monte Carlo, optimisation and enumeration. "
                    "Not a proof of any mass gap.")


if __name__ == "__main__":
    sys.exit(main())
