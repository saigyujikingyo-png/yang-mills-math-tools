#!/usr/bin/env python3
"""Cold audit, numerical falsification attempt of  I - Q*Q <= C (I - P)  on explicit-matrix toy models.

For each configuration we compute
  C_up(R)  = best constant when Q conditions on the labels of the slab [-R, R+1]   (exact enumeration),
  C_low(k) = best constant when the conditioning sigma-field is ENLARGED to the exact states
             X_{-k}, X_{k} plus the labels strictly in between.
Monotonicity of conditional variance + Markov property give, for every R' >= max(R, k):
             C_low(k) <= C_best(R') <= C_up(R),
so the pair brackets the best constant for the packet's slab length R' = 421 (and R' = infinity).
"""
import json
import math
import sys
import time
from multiprocessing import Pool

import numpy as np

from toy import Model

C_PACKET = 3789 / 2


def toy_constant(g, K):
    """Constant produced by the packet's own proof with the toy's graph constants."""
    # need Chebyshev degree mdeg with T_mdeg(1 + 2(1-alpha)/g^2) >= 2 at alpha = 1/2 -> T_mdeg(1+1/g^2) >= 2
    x = 1 + 1 / g ** 2
    mdeg = 1
    while math.cosh(mdeg * math.acosh(x)) < 2:
        mdeg += 1
    s = 2 * K * mdeg + 1
    return 4.5 * s, s, mdeg


def run(cfg):
    t0 = time.time()
    n, N, beta, m = cfg["n"], cfg["N"], cfg["beta"], cfg["m"]
    h = cfg.get("h", 0.0)
    J = cfg.get("J", 1.0)
    mod = Model(n=n, N=N, beta=beta, m=m, J=J, h=h)
    sym = (h == 0.0)
    tol = cfg.get("tol", 0.0)
    out = dict(cfg=cfg, eta=mod.eta, beta_eta2=beta * mod.eta ** 2, alpha_toy=mod.alpha(), alpha_packet=mod.alpha(14),
               rho=float(mod.rho), inv_gap=float(1 / (1 - mod.rho)), positive=bool(mod.positive), g=mod.g,
               cells_per_link=mod.L, ns=mod.ns)
    K = 2  # chains / ladders are bipartite
    out["C_toyproof"], out["s_toy"], out["cheb_deg"] = toy_constant(mod.g, K)
    out["C_up"] = {}
    out["C_low"] = {}
    out["lost"] = {}
    for R in cfg.get("Rs", [0, 1, 2]):
        G = mod.gamma(R, R + 1, tol=tol, sym=sym)
        out["C_up"][R] = float(mod.best_constant(G))
        out["lost"][f"R{R}"] = mod.last_info["lost"]
        if R == cfg.get("Rs", [0, 1, 2])[-1]:
            # sandwich check with the true best constant and with the packet constant
            sand = []
            for s in (1, 2, 5, 20, 100):
                r, rho = mod.r_s(G, s)
                Cb = out["C_up"][R]
                sand.append(dict(s=s, r_s=float(r), rho_s=float(rho ** s),
                                 lower_Cbest=float(rho ** s * max(0, 1 - Cb * (1 - rho))),
                                 lower_Cpacket=float(rho ** s * max(0, 1 - C_PACKET * (1 - rho)))))
            out["sandwich"] = sand
            if N == 2:
                # "gauge"-invariant sector: functions of theta_1 - theta_2 (global rotation = time-independent symmetry)
                d = (mod.idx[:, 0] - mod.idx[:, 1]) % n
                B = np.zeros((mod.ns, n))
                B[np.arange(mod.ns), d] = 1.0
                B = B * mod.Om[:, None]                     # v = Omega * w, w a function of the difference
                # remove the constant (v = Omega)
                q, _ = np.linalg.qr(np.column_stack([mod.Om, B]))
                rank = np.linalg.matrix_rank(np.column_stack([mod.Om, B]))
                U = q[:, 1:rank]
                out["C_up_invariant_sector"] = float(mod.best_constant(G, subspace=U))
    for k in cfg.get("ks", [1, 2]):
        G = mod.gamma(k, k, start="exact", tol=tol, sym=sym)
        out["C_low"][k] = float(mod.best_constant(G))
        out["lost"][f"k{k}"] = mod.last_info["lost"]
    out["time"] = time.time() - t0
    return out


CONFIGS = [
    # --- A: packet hypothesis alpha = 14 beta eta^2/4 <= 1/2 literally satisfied (N=1 rotor) -------------
    dict(tag="A1 packet-hyp", n=24, N=1, beta=2.0, m=2, Rs=[0, 1, 2, 3], ks=[1, 2, 3]),
    dict(tag="A2 packet-hyp", n=48, N=1, beta=8.0, m=2, Rs=[0, 1, 2], ks=[1, 2]),
    dict(tag="A3 packet-hyp", n=96, N=1, beta=32.0, m=2, Rs=[0, 1, 2], ks=[1, 2], tol=1e-11),
    dict(tag="A4 packet-hyp +potential", n=24, N=1, beta=2.0, m=2, h=1.5, Rs=[0, 1, 2], ks=[1, 2]),
    # --- A': toy-specific hypothesis g beta eta^2/4 <= 1/2 with g=2 (same proof, toy constants) ---------
    dict(tag="A5 toy-hyp", n=24, N=1, beta=14.6, m=2, Rs=[0, 1, 2, 3], ks=[1, 2, 3]),
    dict(tag="A6 toy-hyp", n=48, N=1, beta=6.5, m=4, Rs=[0, 1, 2, 3], ks=[1, 2]),
    dict(tag="A7 toy-hyp", n=96, N=1, beta=26.0, m=4, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="A8 toy-hyp +potential", n=48, N=1, beta=6.5, m=4, h=2.0, Rs=[0, 1, 2], ks=[1, 2]),
    # --- B: two coupled links (ladder), spatial coupling J=1 ---------------------------------------------
    dict(tag="B1 packet-hyp N=2", n=12, N=2, beta=0.5, m=2, Rs=[0, 1, 2], ks=[1, 2]),
    dict(tag="B2 toy-hyp N=2", n=12, N=2, beta=2.4, m=2, Rs=[0, 1, 2], ks=[1, 2]),
    dict(tag="B3 toy-hyp N=2", n=16, N=2, beta=4.3, m=2, Rs=[0, 1], ks=[1]),
    dict(tag="B4 toy-hyp N=2 +potential", n=12, N=2, beta=2.4, m=2, h=0.7, Rs=[0, 1], ks=[1]),
    # --- C: hypothesis violated - coarse labels (beta=32, 1/(1-rho) ~ 64) ----------------------------------
    dict(tag="C m=3", n=96, N=1, beta=32.0, m=3, Rs=[0, 1, 2], ks=[1, 2], tol=1e-11),
    dict(tag="C m=4", n=96, N=1, beta=32.0, m=4, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="C m=6", n=96, N=1, beta=32.0, m=6, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="C m=8", n=96, N=1, beta=32.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="C m=12", n=96, N=1, beta=32.0, m=12, Rs=[0, 1, 2, 3, 4], ks=[1, 2, 3], tol=1e-11),
    dict(tag="C m=16", n=96, N=1, beta=32.0, m=16, Rs=[0, 1, 2, 3, 4, 5], ks=[1, 2, 3], tol=1e-11),
    dict(tag="C m=24", n=96, N=1, beta=32.0, m=24, Rs=[0, 1, 2, 3, 4, 5, 6], ks=[1, 2, 3]),
    dict(tag="C m=32", n=96, N=1, beta=32.0, m=32, Rs=[0, 1, 2, 4, 6, 8], ks=[1, 2, 3]),
    dict(tag="C m=48", n=96, N=1, beta=32.0, m=48, Rs=[0, 1, 2, 4, 8, 12], ks=[1, 2, 3, 4]),
    dict(tag="C m=96 (trivial labels)", n=96, N=1, beta=32.0, m=96, Rs=[0, 1], ks=[1, 2, 4, 8]),
    # --- C': beta-scaling at FIXED mesh (cells/link fixed = 12): is C independent of beta? ---------------
    dict(tag="Cb beta=2", n=96, N=1, beta=2.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2]),
    dict(tag="Cb beta=4", n=96, N=1, beta=4.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2]),
    dict(tag="Cb beta=8", n=96, N=1, beta=8.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2]),
    dict(tag="Cb beta=16", n=96, N=1, beta=16.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="Cb beta=64", n=96, N=1, beta=64.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
    dict(tag="Cb beta=128", n=96, N=1, beta=128.0, m=8, Rs=[0, 1, 2, 3], ks=[1, 2], tol=1e-11),
]


def main():
    sel = sys.argv[1] if len(sys.argv) > 1 else ""
    cfgs = [c for c in CONFIGS if c["tag"].startswith(sel)]
    with Pool(min(12, len(cfgs))) as pool:
        res = pool.map(run, cfgs, chunksize=1)
    json.dump(res, open(f"toy_results_{sel or 'all'}.json", "w"), indent=1)
    for r in res:
        c = r["cfg"]
        print(f"\n[{c['tag']}] n={c['n']} N={c['N']} beta={c['beta']} m={c['m']} h={c.get('h',0)}  cells/link={r['cells_per_link']}"
              f"  eta={r['eta']:.4f}  beta*eta^2={r['beta_eta2']:.3f}  alpha_packet(g=14)={r['alpha_packet']:.3f}"
              f"  alpha_toy(g={r['g']})={r['alpha_toy']:.3f}")
        print(f"   rho={r['rho']:.6f}  1/(1-rho)={r['inv_gap']:.3f}  P>=0:{r['positive']}  toy-proof constant={r['C_toyproof']} (s*={r['s_toy']})"
              f"  packet constant={C_PACKET}   time={r['time']:.1f}s  max pruned mass={max(r['lost'].values()):.2e}")
        print("   C_up(R)  [labels on slab -R..R+1] : " + "  ".join(f"R={R}: {v:.5f}" for R, v in r["C_up"].items()))
        print("   C_low(k) [exact X_-k,X_k + labels]: " + "  ".join(f"k={k}: {v:.5f}" for k, v in r["C_low"].items()))
        if "C_up_invariant_sector" in r:
            print(f"   C_up on invariant (theta1-theta2) centred sector, largest R: {r['C_up_invariant_sector']:.5f}")
        for srow in r["sandwich"]:
            ok = srow["lower_Cbest"] - 1e-10 <= srow["r_s"] <= srow["rho_s"] + 1e-10
            print(f"   sandwich s={srow['s']:3d}: lower(Cbest)={srow['lower_Cbest']:.6f} <= r_s={srow['r_s']:.6f} <= rho^s={srow['rho_s']:.6f}"
                  f"   lower(C=3789/2)={srow['lower_Cpacket']:.3g}  {'ok' if ok else 'VIOLATION'}")


if __name__ == "__main__":
    main()
