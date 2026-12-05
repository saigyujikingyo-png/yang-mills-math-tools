#!/usr/bin/env python3
"""Cold audit: numerical checks of the INTERMEDIATE claims of signed/PROOF.md sections 1-3 on a toy
(Z_n rotors, N links per slice, cells = arcs of m points, Wilson-type weights), with exact matrices.

 (S1) Dobrushin influence   a_ij <= beta n_ij eta^2 / 4
 (S2) heat-bath (Glauber) gap of every fixed-label/fixed-exterior law >= 1 - alpha          [eq. (2)]
 (S3) colour sweep:  ||Q_hb||^2 on centred functions <= (1 + gap/g^2)^(-1)                  [detectability]
 (S4) maximal correlation of slices at time distance s in fixed-label/fixed-exterior laws
      <= 1/T_k(1 + 2(1-alpha)/g^2), k = floor(s/(2K))   (packet: <= 1/2 at s* = 2Kg+1)      [eq. (3)]
 (S5) central marginal density ratio between two exteriors within [e^-xi, e^xi],
      xi = 4 beta eta N alpha^(R-1)/(1-alpha)                                                 [eq. (4)]
"""
import itertools
import math
import numpy as np
from numpy.linalg import eigvalsh, svd

rng = np.random.default_rng(12052026)


def chord_diam(n, m):
    return 2 * math.sin(math.pi * (m - 1) / n)


# ----------------------------------------------------------------------------------------------
# small slab: explicit joint law
# ----------------------------------------------------------------------------------------------
def slab_law(n, N, T, m, beta, J, h, cells, extL, extR):
    """cells[t][e] = first point index of the arc of site (t,e); returns (mu tensor, angles list)."""
    S = T * N
    ang = [[2 * np.pi * ((cells[t][e] + np.arange(m)) % n) / n for e in range(N)] for t in range(T)]
    shape = (m,) * S

    def ax(t, e):
        return t * N + e

    def view(vec, a):
        sh = [1] * S
        sh[a] = m
        return vec.reshape(sh)

    logw = np.zeros(shape)
    pairs = [] if N == 1 else ([(0, 1)] if N == 2 else [(e, (e + 1) % N) for e in range(N)])
    for t in range(T):
        for e in range(N):
            logw = logw + beta * h * view(np.cos(ang[t][e]), ax(t, e))
        for e, f in pairs:
            d = ang[t][e][:, None] - ang[t][f][None, :]
            sh = [1] * S
            sh[ax(t, e)] = m
            sh[ax(t, f)] = m
            M = np.cos(d) if ax(t, e) < ax(t, f) else np.cos(d).T
            logw = logw + beta * J * M.reshape(sh)
        if t + 1 < T:
            for e in range(N):
                d = ang[t][e][:, None] - ang[t + 1][e][None, :]
                sh = [1] * S
                sh[ax(t, e)] = m
                sh[ax(t + 1, e)] = m
                logw = logw + beta * np.cos(d).reshape(sh)
    for e in range(N):
        logw = logw + beta * view(np.cos(ang[0][e] - extL[e]), ax(0, e))
        logw = logw + beta * view(np.cos(ang[T - 1][e] - extR[e]), ax(T - 1, e))
    mu = np.exp(logw - logw.max())
    return mu / mu.sum()


def site_projection(mu, a):
    """matrix of E_a (conditional expectation resampling site a) in the orthonormal basis of L^2(mu)."""
    S = mu.ndim
    m = mu.shape[0]
    size = mu.size
    cond = mu / mu.sum(axis=a, keepdims=True)
    idx = np.arange(size).reshape(mu.shape)
    E = np.zeros((size, size))
    for k in range(m):
        # column index: same configuration but site a set to k
        tgt = np.take(idx, [k], axis=a)
        tgt = np.broadcast_to(tgt, mu.shape)
        pk = np.broadcast_to(np.take(cond, [k], axis=a), mu.shape)
        E[idx.ravel(), tgt.ravel()] += pk.ravel()
    r = np.sqrt(mu.ravel())
    return (r[:, None] * E) / r[None, :]


def dobrushin(mu):
    S = mu.ndim
    m = mu.shape[0]
    A = np.zeros((S, S))
    for i in range(S):
        cond = mu / mu.sum(axis=i, keepdims=True)
        for j in range(S):
            if i == j:
                continue
            best = 0.0
            for k in range(m):
                for k2 in range(k + 1, m):
                    d = np.abs(np.take(cond, [k], axis=j) - np.take(cond, [k2], axis=j)).sum(axis=i) / 2
                    best = max(best, float(d.max()))
            A[i, j] = best
    return A


def small_slab_checks():
    print("== (S1)-(S3): explicit fixed-label/fixed-exterior laws on small slabs ==")
    worst = dict(a_ratio=0.0, gap_margin=np.inf, sweep_margin=np.inf, gap_margin_formula=np.inf)
    rows = []
    for trial in range(60):
        N = int(rng.integers(1, 3))
        m = int(rng.integers(2, 4))
        T = {1: (5 if m == 3 else 7), 2: (3 if m == 3 else 4)}[N]
        n = int(rng.choice([24, 36, 48]))
        g = 2 if N == 1 else 3
        eta = chord_diam(n, m)
        # choose beta so that alpha = g beta eta^2/4 is in (0.05, 0.5]  (hypothesis met) or beyond (violated)
        alpha = float(rng.choice([0.1, 0.3, 0.5, 0.5, 0.9, 2.0]))
        beta = 4 * alpha / (g * eta ** 2)
        J = 1.0
        h = float(rng.choice([0.0, 0.5, 3.0]))
        cells = [[int(rng.integers(0, n)) for _ in range(N)] for _ in range(T)]   # arbitrary (even atypical) labels
        extL = rng.uniform(0, 2 * np.pi, size=N)
        extR = rng.uniform(0, 2 * np.pi, size=N)
        mu = slab_law(n, N, T, m, beta, J, h, cells, extL, extR)
        S = mu.ndim
        A = dobrushin(mu)
        # formula: a_ij <= beta n_ij eta^2/4 with n_ij = 1 for interacting pairs
        a_formula = beta * eta ** 2 / 4
        worst["a_ratio"] = max(worst["a_ratio"], A.max() / a_formula)
        alpha_act = max(A.sum(1).max(), A.sum(0).max())
        Es = [site_projection(mu, a) for a in range(S)]
        H = sum(np.eye(mu.size) - E for E in Es)
        ev = eigvalsh((H + H.T) / 2)
        gap = ev[1]
        if alpha <= 0.5:
            worst["gap_margin"] = min(worst["gap_margin"], gap - (1 - alpha_act))
            worst["gap_margin_formula"] = min(worst["gap_margin_formula"], gap - (1 - alpha))
        # colour sweep (parity of t+e) ; g = max number of non-commuting neighbours
        even = [t * N + e for t in range(T) for e in range(N) if (t + e) % 2 == 0]
        odd = [t * N + e for t in range(T) for e in range(N) if (t + e) % 2 == 1]
        Q = np.eye(mu.size)
        for a in even:
            Q = Es[a] @ Q
        for a in odd:
            Q = Es[a] @ Q
        r = np.sqrt(mu.ravel())
        Qc = Q - np.outer(r, r)
        nrm2 = svd(Qc, compute_uv=False)[0] ** 2
        bound = 1 / (1 + gap / g ** 2)
        worst["sweep_margin"] = min(worst["sweep_margin"], bound - nrm2)
        rows.append((N, T, m, n, round(beta, 2), h, alpha, alpha_act, gap, nrm2, bound))
    print("  max over trials of  a_ij(actual)/(beta eta^2/4)          = %.4f   (claim: <= 1)" % worst["a_ratio"])
    print("  min over hypothesis-trials of gap - (1 - alpha_actual)     = %.4f   (Wu/coupling claim: >= 0)" % worst["gap_margin"])
    print("  min over hypothesis-trials of gap - (1 - alpha_formula)    = %.4f   (eq. (2): >= 0)" % worst["gap_margin_formula"])
    print("  min over all trials of  (1+gap/g^2)^-1 - ||Q_hb||^2_centred = %.4f   (detectability lemma: >= 0)" % worst["sweep_margin"])
    print("  sample rows (N,T,m,n,beta,h,alpha_formula,alpha_actual,gap,||Q_hb||^2,bound):")
    for row in rows[:6]:
        print("   ", tuple(round(x, 4) if isinstance(x, float) else x for x in row))


# ----------------------------------------------------------------------------------------------
# long slabs through transfer matrices
# ----------------------------------------------------------------------------------------------
def slice_states(n, N, m, cell):
    """angles (m^N, N) of the slice configurations compatible with the cell tuple."""
    pts = [((cell[e] + np.arange(m)) % n) for e in range(N)]
    idx = np.array(list(itertools.product(*pts)))
    return 2 * np.pi * idx / n


def S_mag(th, J, h, N):
    s = h * np.cos(th).sum(1)
    if N == 2:
        s = s + J * np.cos(th[:, 0] - th[:, 1])
    return s


def step_matrix(tha, thb, beta, J, h, N):
    E = sum(np.cos(tha[:, None, e] - thb[None, :, e]) for e in range(N))
    return np.exp(beta * (E + 0.5 * (S_mag(tha, J, h, N)[:, None] + S_mag(thb, J, h, N)[None, :]) - N))


def ext_vector(th, ext, beta, J, h, N):
    E = sum(np.cos(th[:, e] - ext[e]) for e in range(N))
    return np.exp(beta * (E + 0.5 * S_mag(th, J, h, N) - N))


def maxcorr(joint):
    joint = joint / joint.sum()
    p = joint.sum(1)
    q = joint.sum(0)
    Mx = joint / np.sqrt(np.outer(p, q))
    sv = svd(Mx, compute_uv=False)
    return sv[1] if len(sv) > 1 else 0.0


def cheb_bound(s, K, g, alpha):
    k = s // (2 * K)
    x = 1 + 2 * (1 - alpha) / g ** 2
    return 1.0 / math.cosh(k * math.acosh(x))


def long_slab_checks():
    print("\n== (S4): maximal slice-slice correlation in fixed-label/fixed-exterior laws (transfer matrices) ==")
    for (N, n, m, alpha) in [(1, 96, 4, 0.5), (1, 48, 6, 0.5), (2, 24, 3, 0.5), (2, 36, 3, 0.5), (1, 96, 4, 0.25),
                             (1, 96, 12, 4.0), (2, 24, 3, 3.0)]:
        g = 2 if N == 1 else 3
        K = 2
        eta = chord_diam(n, m)
        beta = 4 * alpha / (g * eta ** 2)
        J = 1.0
        smax = 14
        sup = np.zeros(smax + 1)
        Rr = 4          # buffer slices on each side carrying random labels + random exterior
        for trial in range(400):
            h = float(rng.choice([0.0, 1.0]))
            mode = trial % 4
            Ttot = smax + 1 + 2 * Rr
            if mode == 0:      # typical: slowly drifting cells
                c = np.cumsum(rng.integers(-1, 2, size=(Ttot, N)), axis=0) % n
            elif mode == 1:    # arbitrary (atypical) labels
                c = rng.integers(0, n, size=(Ttot, N))
            elif mode == 2:    # constant label
                c = np.tile(rng.integers(0, n, size=(1, N)), (Ttot, 1))
            else:              # alternating antipodal labels
                base = rng.integers(0, n, size=(1, N))
                c = (base + (np.arange(Ttot)[:, None] % 2) * (n // 2)) % n
            ths = [slice_states(n, N, m, c[t]) for t in range(Ttot)]
            W = [step_matrix(ths[t], ths[t + 1], beta, J, h, N) for t in range(Ttot - 1)]
            left = ext_vector(ths[0], rng.uniform(0, 2 * np.pi, N), beta, J, h, N)
            for t in range(Rr):
                left = left @ W[t]
                left /= left.max()
            right_all = {}
            for s in range(1, smax + 1):
                right = ext_vector(ths[-1], rng.uniform(0, 2 * np.pi, N), beta, J, h, N)
                for t in range(Ttot - 2, Rr + s - 1, -1):
                    right = W[t] @ right
                    right /= right.max()
                right_all[s] = right
            mid = np.eye(len(left))
            for s in range(1, smax + 1):
                mid = mid @ W[Rr + s - 1]
                mid /= mid.max()
                joint = left[:, None] * mid * right_all[s][None, :]
                sup[s] = max(sup[s], maxcorr(joint))
        sstar = 2 * K * g + 1
        print(f"  N={N} n={n} m={m} beta={beta:.3f} eta={eta:.3f} alpha_toy={alpha}  (toy proof: K=2,g={g}, s*={sstar})")
        print("     s      : " + " ".join(f"{s:9d}" for s in (1, 2, 3, 4, 8, 12, 13)))
        print("     sup rho: " + " ".join(f"{sup[s]:9.2e}" for s in (1, 2, 3, 4, 8, 12, 13)))
        if alpha <= 0.5:
            print("     bound  : " + " ".join(f"{cheb_bound(s, K, g, alpha):9.2e}" for s in (1, 2, 3, 4, 8, 12, 13)))
            assert all(sup[s] <= cheb_bound(s, K, g, alpha) + 1e-12 for s in range(1, smax + 1))


def density_ratio_checks():
    print("\n== (S5): relative bound on the central marginal under a change of exterior ==")
    for (N, n, m, alpha) in [(1, 96, 4, 0.5), (2, 24, 3, 0.5), (1, 96, 4, 0.25), (1, 96, 8, 0.9)]:
        g = 2 if N == 1 else 3
        eta = chord_diam(n, m)
        beta = 4 * alpha / (g * eta ** 2)
        J = 1.0
        print(f"  N={N} n={n} m={m} beta={beta:.3f} eta={eta:.3f} alpha_toy={alpha}")
        for R in (2, 3, 4, 6, 8):
            worst = 0.0
            for trial in range(300):
                h = float(rng.choice([0.0, 1.0]))
                # slices -R..-1 on the left of the central block (J=[-1,2]); by symmetry the right side is analogous
                if trial % 2:
                    c = rng.integers(0, n, size=(R, N))
                else:
                    c = np.tile(rng.integers(0, n, size=(1, N)), (R, 1))
                ths = [slice_states(n, N, m, c[t]) for t in range(R)]
                W = [step_matrix(ths[t], ths[t + 1], beta, J, h, N) for t in range(R - 1)]
                logs = []
                for _ in range(2):
                    v = ext_vector(ths[0], rng.uniform(0, 2 * np.pi, N), beta, J, h, N)
                    for t in range(R - 1):
                        v = v @ W[t]
                        v /= v.max()
                    logs.append(np.log(v))
                d = logs[0] - logs[1]
                worst = max(worst, 2 * (d.max() - d.min()))    # two ends (left and right) can add up
            xi = 4 * beta * eta * N * alpha ** (R - 1) / (1 - alpha)
            print(f"     R={R}: sup oscillation of log density ratio of X_[-1,2] over exteriors = {worst:.3e}   packet xi = {xi:.3e}"
                  f"   {'ok' if worst <= xi else 'EXCEEDS'}")


if __name__ == "__main__":
    small_slab_checks()
    long_slab_checks()
    density_ratio_checks()
