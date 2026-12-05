#!/usr/bin/env python3
"""Cold audit: adversarial search over arbitrary single-link potentials.

The packet's Dobrushin constant alpha does not see single-site terms, so (by the same proof) the toy
inequality must hold with the SAME constant for the kernel
      K(x,y) = exp[ beta cos(theta_x - theta_y) + (V(x)+V(y))/2 ]
for EVERY potential V, as soon as  g beta eta^2/4 <= 1/2  (g=2 here; toy-proof constant 40.5, packet 1894.5).
We try to break it: random / hill-climbed potentials with deep wells and barriers at the lattice scale.
C_up(R) (exact, labels on the slab [-R,R+1]) is an upper bound for all longer slabs, so finding
C_up(R) > 40.5 would be a candidate counterexample (to be confirmed at longer R); never exceeding a small
number is confirmation.
"""
import numpy as np
from toy import Model

rng = np.random.default_rng(777)


def C_of(V, n, m, beta, R=1):
    V = np.clip(V - V.max(), -14.0, 0.0)          # keep the Perron vector away from underflow
    mod = Model(n=n, N=1, beta=beta, m=m, Vsite=V)
    if mod.Om.min() < 1e-9 or 1 - mod.rho < 1e-9:
        return -np.inf, mod
    G = mod.gamma(R, R + 1)
    return mod.best_constant(G), mod


def search(n, m, alpha_toy, scale, iters, R=1):
    eta = 2 * np.sin(np.pi * (m - 1) / n)
    beta = 4 * alpha_toy / (2 * eta ** 2)
    best_V = rng.normal(size=n) * min(scale, 1.0)     # mild start; mutations use the full scale
    best, mod = C_of(best_V, n, m, beta, R)
    for it in range(iters):
        V = best_V.copy()
        k = rng.integers(1, 4)
        idx = rng.integers(0, n, size=k)
        V[idx] += rng.normal(size=k) * scale * rng.choice([0.2, 1.0, 3.0])
        c, md = C_of(V, n, m, beta, R)
        if c > best:
            best, best_V, mod = c, V, md
    return beta, eta, best, best_V, mod


if __name__ == "__main__":
    import sys
    rows = [(24, 2, 0.5, 3.0, 1500, 1), (24, 3, 0.5, 5.0, 1500, 1), (32, 4, 0.5, 5.0, 1000, 1),
            (24, 2, 0.5, 10.0, 1500, 1), (36, 6, 0.5, 8.0, 600, 1), (24, 3, 0.5, 5.0, 300, 2)]
    if len(sys.argv) > 1:
        rows = [rows[int(i)] for i in sys.argv[1].split(",")]
    for (n, m, alpha, scale, iters, R) in rows:
        beta, eta, best, V, mod = search(n, m, alpha, scale, iters, R)
        # re-evaluate the best potential at longer slabs
        cs = []
        for R2 in (0, 1, 2, 3):
            if (n // m) ** (2 * R2 + 1) > 3e7:
                break
            cs.append((R2, mod.best_constant(mod.gamma(R2, R2 + 1))))
        Vc = np.clip(V - V.max(), -14.0, 0.0)
        print(f"n={n} m={m} beta={beta:.3f} eta={eta:.3f} alpha_toy={alpha} potential scale={scale}: hill-climbed max C_up(R={R}) = {best:.4f};"
              f"  at that V: 1/(1-rho)={1/(1-mod.rho):.3g}, range(V, clipped)={Vc.max()-Vc.min():.1f}, "
              + ", ".join(f"C_up(R={r})={c:.4f}" for r, c in cs), flush=True)
