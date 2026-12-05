#!/usr/bin/env python3
"""knabe_trapezoid.py -- the trapezoid weight of MATH.md FWA-7 in the exact small-model harness.

Runs the claims (A) H^2 >= gamma H, (B) detectability and (C) Chebyshev covariance bound of
check_knabe_chain.py, with every intermediate operator identity, for the weights

    w_{b,l}(u) = min(min(u, b+1-u), l) / l          (l = 1 flat, l = floor((b+1)/2) the tent up to scale)

on non-Gaussian models (Ising and 3-state Potts rings, all exteriors).  It reports the certified
fraction gamma/gap(H) for each ramp length.  Nothing here is specific to four dimensions or to Wilson.

Run:  python3 -B knabe_trapezoid.py        (about half a minute; exit status 1 on any failed claim check)
"""
import sys
from fractions import Fraction

import numpy as np

import check_knabe_chain as ck


def trapezoid(b, l):
    return ck.Weight(b, 1, lambda u: Fraction(min(min(u[0], b + 1 - u[0]), l), l), "trapezoid b=%d l=%d" % (b, l))


def ramp_lambda(l):
    """Lambda(l) = min sum_{k=1}^{l-1} (g_k - g_{k-1})^2 / sum_{k=1}^{l-1} g_k^2 (l-k)/k,  g_0 = 0   (MATH.md FWA-7.1)."""
    if l <= 1:
        return float("inf")
    k = np.arange(1, l, dtype=float)
    pot = (l - k) / k
    A = 2.0 * np.eye(l - 1) - np.eye(l - 1, k=1) - np.eye(l - 1, k=-1)
    A[-1, -1] = 1.0
    s = 1.0 / np.sqrt(pot)
    return float(np.linalg.eigvalsh(s[:, None] * A * s[None, :])[0])


def main():
    rng = np.random.default_rng(20261205)
    rows = []
    cases = [(ck.ising_ring(10, J), 8, (1, 2, 3, 4)) for J in (0.1, 0.3, 0.6)]
    cases += [(ck.ising_ring(10, J), 6, (1, 2, 3)) for J in (0.1, 0.3)]
    cases += [(ck.potts_ring(7, beta), 5, (1, 2, 3)) for beta in (0.2, 0.5)]
    for model, b, ramps in cases:
        print("\n--- %s, window b=%d ---" % (model.name, b))
        glob, mout = ck.model_level(model, rng)
        for l in ramps:
            ck.analyse_instance(model, glob, mout, trapezoid(b, l), rng, rows)
        ck.analyse_instance(model, glob, mout, ck.Weight(b, 1), rng, rows)          # the packet's tent, for reference

    print("\n%-34s %-22s %9s %9s %9s %9s %9s" % ("model", "weight", "lambda", "gamma", "gap(H)", "gamma/gap", "status"))
    for r in rows:
        frac = "%9.4f" % r["gamma_over_gap"] if r["gamma_over_gap"] is not None else "      n/a"
        print("%-34s %-22s %9.5f %+9.5f %9.5f %s %s"
              % (r["model"][:34], r["weight"], r["lam"], r["gamma"], r["gap"], frac,
                 "ok" if not r["violations"] else "VIOLATION"))

    # consistency: l = floor((b+1)/2) is the tent up to a scale factor, so gamma must agree
    by = {(r["model"], r["weight"]): r for r in rows}
    scale_ok = True
    for model, b, ramps in cases:
        l = (b + 1) // 2
        a = by.get((model.name, "trapezoid b=%d l=%d" % (b, l)))
        t = by.get((model.name, "tent b=%d" % b))
        if a is not None and t is not None:
            scale_ok = scale_ok and abs(a["gamma"] - t["gamma"]) < 1e-9
    print("\ntrapezoid with l = floor((b+1)/2) reproduces the tent margin: %s" % scale_ok)

    best = {}
    for r in rows:
        if r["gamma_over_gap"] is not None:
            key = (r["model"], r["b"])
            kind = "tent" if r["weight"].startswith("tent") else "ramp"
            best.setdefault(key, {}).setdefault(kind, 0.0)
            best[key][kind] = max(best[key][kind], r["gamma_over_gap"])
    print("best certified fraction per (model, b):")
    for key, v in best.items():
        print("   %-34s b=%d   tent %.4f   best trapezoid %.4f" % (key[0][:34], key[1], v.get("tent", float("nan")),
                                                                 v.get("ramp", float("nan"))))

    # Lemma FWA-7.1 in a non-Gaussian model.  On the Ising ring the window operator restricted to one-spin
    # functions is  W^(1/2) (t/2)(mu^2 + Delta_1) W^(1/2),  t = tanh 2J,  mu^2 = 2/t - 2,  and its lowest eigenvalue is
    # the window gap for every exterior.  The lemma then says:  mu^2 <= Lambda(l)  =>  1 - t <= lambda <= 1 - t + (t/2) sigma_b,
    # i.e. the weighted window gap is the full Glauber gap up to the finite-size term.
    lemma_ok, lemma_n = True, 0
    print("\nLemma FWA-7.1 on the Ising ring (brute-force lambda over all exteriors):")
    for model, b, ramps in cases:
        if model.family != "ising_ring":
            continue
        t = np.tanh(2.0 * model.params["J"])
        mu2 = 2.0 / t - 2.0
        sig = 2.0 - 2.0 * np.cos(np.pi / (b + 1))
        for l in ramps:
            Lam = ramp_lambda(l)
            r = by[(model.name, "trapezoid b=%d l=%d" % (b, l))]
            if mu2 <= Lam:
                lemma_n += 1
                ok = (1.0 - t) - 1e-9 <= r["lam"] <= (1.0 - t) + 0.5 * t * sig + 1e-9
                lemma_ok = lemma_ok and ok
                print("   %-24s b=%d l=%d  mu^2=%.4f <= Lambda(l)=%s :  %.6f <= lambda=%.6f <= %.6f   %s"
                      % (model.name, b, l, mu2, "inf" if np.isinf(Lam) else "%.4f" % Lam, 1.0 - t, r["lam"],
                         1.0 - t + 0.5 * t * sig, "ok" if ok else "VIOLATION"))
    print("lemma instances: %d, all inside the bracket: %s" % (lemma_n, lemma_ok))

    fails = ck.REG.failures(ck.CLAIM_KINDS)
    n_claims = ck.REG.count(ck.CLAIM_KINDS)
    print("\nclaim checks: %d, failed: %d" % (n_claims, len(fails)))
    scale_ok = scale_ok and lemma_ok and lemma_n > 0
    if fails or not scale_ok:
        for it in fails[:8]:
            print("   FAILED [%s] %s :: %s" % (it["kind"], it["instance"], it["name"]))
        print("VIOLATION FOUND")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
