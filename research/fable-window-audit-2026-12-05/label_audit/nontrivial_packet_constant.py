#!/usr/bin/env python3
"""A toy instance in which the packet's inequality with C = 3789/2 is NOT implied by ||Q|| <= 1 alone:
single Z_n rotor with beta = 2000, n = 750, cells of 2 points (eta = 2 sin(pi/750) = 0.00838),
alpha_packet = 14 beta eta^2/4 = 0.49 <= 1/2,  1/(1-rho) ~ 4000 > 1894.5."""
import time
import numpy as np
from toy import Model, describe
C_PACKET = 3789 / 2
t = time.time()
mod = Model(n=750, N=1, beta=2000.0, m=2)
print(describe(mod))
print(f"xi(R=421,g=14) = {mod.xi(421, 14):.3e};  C_packet*(1-rho) = {C_PACKET*(1-mod.rho):.4f}  (<1 => inequality not implied by contraction)")
for R in (0, 1, 2):
    G = mod.gamma(R, R + 1, tol=1e-11, sym=True)
    c = mod.best_constant(G)
    print(f"  C_up(R={R}) = {c:.6f}   pruned mass <= {mod.last_info['lost']:.2e}   pairs={mod.last_info['npairs']:.2e}   [{time.time()-t:.0f}s]", flush=True)
for s in (1, 100, 2000):
    r, rho = mod.r_s(G, s)
    print(f"  sandwich s={s}: rho^s[1-C_packet(1-rho)] = {rho**s*max(0,1-C_PACKET*(1-rho)):.6f} <= r_s = {r:.6f} <= rho^s = {rho**s:.6f}")
for k in (1, 2):
    G = mod.gamma(k, k, start="exact", tol=1e-11, sym=True)
    print(f"  C_low(k={k}) = {mod.best_constant(G):.6f}   [{time.time()-t:.0f}s]", flush=True)
