#!/usr/bin/env python3
"""Cold audit: root sandwich  rho^s [1 - C(1-rho)]_+ <= r_s <= rho^s.

Hypotheses tested: 0 <= P <= I self-adjoint, Q a contraction with
I - Q*Q <= C (I - P)   (non-commuting in general).
r_s = || Q P^s Q* ||,  rho = ||P||.

We generate adversarial random instances in which Q*Q does NOT commute with P
and in which the hypothesis is saturated in as many directions as possible.
Also: a control showing what happens if P is not positive.
"""
import numpy as np
from numpy.linalg import eigh, norm, svd

rng = np.random.default_rng(20261205)


def rand_orth(n):
    q, r = np.linalg.qr(rng.normal(size=(n, n)))
    return q * np.sign(np.diag(r))


def psd_sqrt(a):
    w, v = eigh((a + a.T) / 2)
    w = np.clip(w, 0, None)
    return (v * np.sqrt(w)) @ v.T


def instance(n, k, C, saturate):
    """Return P (n x n, 0<=P<=I), Q (k x n contraction) with I-Q*Q <= C(I-P)."""
    # spectrum of P: mix of values near 1 and elsewhere
    ev = np.sort(rng.uniform(0, 1, size=n))
    if rng.uniform() < 0.5:
        ev[-1] = 1 - 10 ** rng.uniform(-6, -0.3)   # top close to 1
    U = rand_orth(n)
    P = (U * ev) @ U.T
    D = np.eye(n) - P
    Dh = psd_sqrt(D)
    # B = I - Q*Q must satisfy 0 <= B <= C D  and  B <= I.
    W = rand_orth(n)
    w = rng.uniform(0, 1, size=n) ** (0.2 if saturate else 1.0)   # close to 1 => saturated
    Wm = (W * w) @ W.T
    B = C * Dh @ Wm @ Dh
    lam = eigh((B + B.T) / 2)[0][-1]
    if lam > 1:                       # rescale to keep Q*Q >= 0
        B = B / lam
    G = np.eye(n) - B                 # G = Q*Q, 0 <= G <= I, generally not commuting with P
    Gh = psd_sqrt(G)
    # Q = V Gh with V a partial isometry R^n -> R^k (k>=n) : Q*Q = G
    V = rand_orth(max(k, n))[:, :n]
    Q = V @ Gh
    return P, Q, ev


def check(P, Q, C, s):
    n = P.shape[0]
    ev, U = eigh((P + P.T) / 2)
    rho = max(abs(ev[0]), abs(ev[-1]))
    Ps = (U * ev ** s) @ U.T
    K = Q @ Ps @ Q.T
    r = norm(K, 2)
    hyp = eigh(C * (np.eye(n) - P) - (np.eye(n) - Q.T @ Q))[0][0]
    comm = norm(P @ (Q.T @ Q) - (Q.T @ Q) @ P)
    lower = rho ** s * max(0.0, 1 - C * (1 - rho))
    upper = rho ** s
    return r, lower, upper, hyp, comm, rho


def main():
    worst_lo = np.inf
    worst_hi = np.inf
    tight = np.inf
    ntest = 0
    maxcomm = 0
    for trial in range(40000):
        n = int(rng.integers(1, 9))
        k = n + int(rng.integers(0, 3))
        C = float(10 ** rng.uniform(-0.5, 3.5))
        s = int(rng.integers(1, 40))
        P, Q, ev = instance(n, k, C, saturate=bool(trial % 2))
        r, lo, hi, hyp, comm, rho = check(P, Q, C, s)
        assert hyp > -1e-8 * max(1, C), ("hypothesis not met", hyp)
        ntest += 1
        maxcomm = max(maxcomm, comm)
        worst_lo = min(worst_lo, r - lo)
        worst_hi = min(worst_hi, hi - r)
        if lo > 0:
            tight = min(tight, (r - lo) / lo)
    print(f"instances: {ntest}, max ||[P,Q*Q]||_F = {maxcomm:.3f}")
    print(f"min (r_s - lower) = {worst_lo:.3e}   (>= -roundoff means lower bound never violated)")
    print(f"min (upper - r_s) = {worst_hi:.3e}")
    print(f"min relative slack (r_s-lower)/lower over instances with positive lower = {tight:.3e}")

    # gap consequence (3): 1 - rho >= (1 - r_s)/(s + C)
    bad = 0
    for trial in range(20000):
        n = int(rng.integers(1, 8)); C = float(10 ** rng.uniform(0, 3)); s = int(rng.integers(1, 60))
        P, Q, ev = instance(n, n, C, saturate=True)
        r, lo, hi, hyp, comm, rho = check(P, Q, C, s)
        if 1 - rho < (1 - r) / (s + C) - 1e-10:
            bad += 1
    print(f"violations of 1-rho >= (1-r_s)/(s+C): {bad} / 20000")

    # sharpness: 1-dim example
    rho, C, s = 0.999, 400.0, 7
    q2 = 1 - C * (1 - rho)
    print("1-dim sharp example r_s =", q2 * rho ** s, " lower =", rho ** s * (1 - C * (1 - rho)))

    # control: P self-adjoint contraction but NOT positive -> the sandwich (with rho=||P||) can fail
    P = np.diag([-0.9, 0.5]); C = 1.0
    # I - G <= C (I-P) = diag(1.9, 0.5): take G = diag(0, 1) i.e. Q kills the -0.9 direction
    Q = np.array([[0.0, 1.0]])
    for s in (2, 3):
        r = norm(Q @ np.linalg.matrix_power(P, s) @ Q.T, 2)
        rho = 0.9
        print(f"non-positive P control, s={s}: r_s={r:.4f}  claimed lower rho^s[1-C(1-rho)]={rho**s*(1-C*(1-rho)):.4f}"
              f"  -> {'VIOLATED' if r < rho**s*(1-C*(1-rho)) - 1e-12 else 'ok'}")


if __name__ == "__main__":
    main()
