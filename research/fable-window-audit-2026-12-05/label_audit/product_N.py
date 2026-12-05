#!/usr/bin/env python3
"""Cold audit: is the best constant uniform in the number of links N?
Exactly solvable case: N independent links (no spatial coupling).  Then, with labels on every link,
   P_N = P_1 (x) ... (x) P_1 ,   Q*Q_N = Gam_1 (x) ... (x) Gam_1      (uncentred operators),
and the best constant is the top generalised eigenvalue of (I - Gam_1^{(x)N}, I - Ks_1^{(x)N}) on the
orthogonal complement of Omega^{(x)N}.  (Gam_1 and Ks_1 do not commute, so this is not automatic.)"""
import numpy as np
from functools import reduce
from scipy.linalg import eigh
from toy import Model

def kronN(A, N):
    return reduce(np.kron, [A] * N)

def best_const(G, K, Om):
    ns = len(Om)
    q, _ = np.linalg.qr(np.column_stack([Om, np.eye(ns)[:, : ns - 1]]))
    U = q[:, 1:]
    A = U.T @ (np.eye(ns) - G) @ U
    B = U.T @ (np.eye(ns) - K) @ U
    return eigh((A + A.T) / 2, (B + B.T) / 2, eigvals_only=True)[-1]

for (n, m, beta, R, Nmax) in [(12, 2, 0.5, 2, 3), (12, 2, 3.7, 2, 3), (8, 2, 1.7, 3, 4), (6, 2, 0.99, 3, 5),
                               (12, 4, 3.7, 3, 3), (12, 6, 3.7, 3, 3), (8, 4, 6.0, 4, 4), (6, 3, 8.0, 4, 5)]:
    mod = Model(n=n, N=1, beta=beta, m=m)
    G1 = mod.gamma(R, R + 1, sym=True)
    out = []
    for N in range(1, Nmax + 1):
        out.append(best_const(kronN(G1, N), kronN(mod.Ks, N), kronN(mod.Om[:, None], N)[:, 0]))
    print(f"n={n} m={m} beta={beta} R={R}: beta*eta^2={beta*mod.eta**2:.3f} alpha_toy={mod.alpha():.3f} alpha14={mod.alpha(14):.3f} "
          f"1/(1-rho)={1/(1-mod.rho):.3f} | C_best for N=1..{Nmax}: " + "  ".join(f"{c:.5f}" for c in out), flush=True)
