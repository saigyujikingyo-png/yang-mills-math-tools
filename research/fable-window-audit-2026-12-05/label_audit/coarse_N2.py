#!/usr/bin/env python3
"""Coarse labels / short slab for the two-link coupled toy (hypothesis violated)."""
import numpy as np
from toy import Model
for (n, beta, m, Rs) in [(12, 2.4, 3, [0, 1, 2]), (12, 2.4, 4, [0, 1, 2, 3]), (12, 2.4, 6, [0, 1, 2, 4]), (12, 2.4, 12, [0]),
                         (12, 6.0, 2, [0, 1]), (12, 6.0, 3, [0, 1, 2]), (12, 6.0, 4, [0, 1, 2, 3]), (12, 6.0, 6, [0, 1, 2, 4]),
                         (12, 6.0, 12, [0])]:
    mod = Model(n=n, N=2, beta=beta, m=m)
    row = []
    for R in Rs:
        G = mod.gamma(R, R + 1, sym=True, tol=1e-12)
        row.append(f"R={R}: {mod.best_constant(G):.4f}")
    G = mod.gamma(1, 1, start="exact", sym=True)
    low = mod.best_constant(G)
    print(f"N=2 n={n} beta={beta} m={m} cells/link={mod.L} beta*eta^2={beta*mod.eta**2:.2f} alpha_toy(g=3)={mod.alpha():.2f} "
          f"1/(1-rho)={1/(1-mod.rho):.3f} | C_up: " + "  ".join(row) + f" | C_low(k=1)={low:.4f}", flush=True)
