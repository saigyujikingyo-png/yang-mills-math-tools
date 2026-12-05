#!/usr/bin/env python3
"""Cold audit: the packet's ACTUAL slab length R = 421 (844 slices of labels) on the toy chain.

Exact enumeration of label sequences is impossible for R = 421, but
    I - Q*Q  =  E_c [ Cov( . | C_I = c) ]            (average posterior covariance of X_0)
so an unbiased, low-variance estimate is a sample mean, over stationary paths, of the exact posterior
covariance of X_0 given the 844 labels (exact HMM forward-backward smoothing for every sampled path).
In the symmetric picture v = Omega*w:   A_hat = mean_c [ diag(post_c/pi) - (post_c/Omega)(post_c/Omega)^T ].
Then C_hat = lambda_max(A_hat, I - Ks) on Omega^perp.  To avoid selection bias we also report the
Rayleigh quotient of the top eigenvector of the first half of the samples evaluated on the second half
(an unbiased estimate of a LOWER bound for the best constant) with its standard error.
"""
import sys
import time
import numpy as np
from scipy.linalg import eigh
from toy import Model


def transition(mod):
    P = mod.Ks * mod.Om[None, :] / mod.Om[:, None]
    return P / P.sum(1, keepdims=True)


def sample_paths(mod, x0, R, rng, P=None):
    """Stationary two-sided path conditioned on X_0 = x0 (array).  Reversibility: the backward chain has
    the same kernel P and, given X_0, past and future are independent.  Returns labels of slices -R..R+1."""
    P = transition(mod) if P is None else P
    cdf = np.cumsum(P, axis=1)
    M = len(x0)
    labs = np.empty((M, 2 * R + 2), dtype=np.int32)
    labs[:, R] = mod.lab[x0]
    x = x0.copy()
    for t in range(1, R + 2):            # future slices 1..R+1
        u = rng.random(M)
        x = np.minimum((cdf[x] < u[:, None]).sum(1), mod.ns - 1)
        labs[:, R + t] = mod.lab[x]
    x = x0.copy()
    for t in range(1, R + 1):            # past slices -1..-R
        u = rng.random(M)
        x = np.minimum((cdf[x] < u[:, None]).sum(1), mod.ns - 1)
        labs[:, R - t] = mod.lab[x]
    return labs, P


def posterior(mod, labs, P, R):
    """labs[:, j] is the label of slice t = j - R, j = 0..2R+1 ; returns P(X_0 = . | labels)."""
    M, T = labs.shape
    mask = np.zeros((mod.nlab, mod.ns))
    mask[mod.lab, np.arange(mod.ns)] = 1.0
    pi = mod.Om ** 2
    a = pi[None, :] * mask[labs[:, 0]]
    a /= a.sum(1, keepdims=True)
    for j in range(1, R + 1):
        a = (a @ P) * mask[labs[:, j]]
        a /= a.sum(1, keepdims=True)
    b = np.ones((M, mod.ns))
    for j in range(T - 1, R, -1):
        b = (b * mask[labs[:, j]]) @ P.T
        b /= b.max(1, keepdims=True)
    post = a * b
    post /= post.sum(1, keepdims=True)
    return post


def estimate(mod, R, M, seed, batch=4000):
    """Stratified-by-design estimate of  I - Q*Q = sum_{c0} pi(cell c0) E[ Cov_post | c_0 ] :
    for every cell c0 the same number of paths is drawn with X_0 ~ pi(. | cell c0), and for every path the
    exact posterior of X_0 given the 2R+2 slab labels is computed (HMM smoothing).
    Per-sample matrix (symmetric picture): diag(post/pi) - q q^T,  q = post/Omega  (a PSD covariance)."""
    rng = np.random.default_rng(seed)
    U = mod.centred_basis()
    B = U.T @ (np.eye(mod.ns) - mod.Ks) @ U
    B = (B + B.T) / 2
    pi = mod.Om ** 2
    P = transition(mod)
    per_cell = max(4, M // mod.nlab)
    per_cell += per_cell % 2
    A = [np.zeros((mod.ns, mod.ns)), np.zeros((mod.ns, mod.ns))]
    keep = []
    for c, I in enumerate(mod.cells):
        pc = pi[I].sum()
        x0 = rng.choice(I, size=per_cell, p=pi[I] / pc)
        posts = []
        for b0 in range(0, per_cell, batch):
            labs, _ = sample_paths(mod, x0[b0:b0 + batch], R, rng, P)
            posts.append(posterior(mod, labs, P, R)[:, I])
        post = np.vstack(posts)
        q = post / mod.Om[I]
        half = per_cell // 2
        for h, sl in enumerate((slice(0, half), slice(half, per_cell))):
            blk = np.diag(post[sl].mean(0) / pi[I]) - q[sl].T @ q[sl] / half
            A[h][np.ix_(I, I)] = pc * blk
        keep.append((pc, I, post[half:]))
    A_all = (A[0] + A[1]) / 2
    Ar = U.T @ A_all @ U
    C_hat = eigh((Ar + Ar.T) / 2, B)[0][-1]
    A1r = U.T @ A[0] @ U
    w1, v1 = eigh((A1r + A1r.T) / 2, B)
    v = U @ v1[:, -1]
    v = v / np.linalg.norm(v)
    est = 0.0
    var = 0.0
    for pc, I, post in keep:
        z = (post * (v[I] ** 2 / pi[I])[None, :]).sum(1) - ((post / mod.Om[I]) @ v[I]) ** 2
        est += pc * z.mean()
        var += pc ** 2 * z.var(ddof=1) / len(z)
    den = v @ (np.eye(mod.ns) - mod.Ks) @ v
    return dict(C_hat=float(C_hat), C_half1=float(w1[-1]), C_test=float(est / den),
                C_test_se=float(np.sqrt(var) / den), M=per_cell * mod.nlab)


CONFIGS = {
    # tag: (n, N, beta, m, h)
    "A3 packet-hyp (alpha14=0.48)": (96, 1, 32.0, 2, 0.0),
    "A7 toy-hyp   (alpha2=0.50)": (96, 1, 26.0, 4, 0.0),
    "A2 packet-hyp (alpha14=0.48)": (48, 1, 8.0, 2, 0.0),
    "B2 N=2 toy-hyp (alpha3=0.48)": (12, 2, 2.4, 2, 0.0),
    "C coarse m=8  (beta*eta^2=6.6)": (96, 1, 32.0, 8, 0.0),
    "C coarse m=16 (beta*eta^2=28)": (96, 1, 32.0, 16, 0.0),
    "C coarse m=24 (beta*eta^2=60)": (96, 1, 32.0, 24, 0.0),
    "C coarse m=32 (beta*eta^2=92)": (96, 1, 32.0, 32, 0.0),
    "Cb fixed mesh 12 cells, beta=16": (96, 1, 16.0, 8, 0.0),
    "Cb fixed mesh 12 cells, beta=64": (96, 1, 64.0, 8, 0.0),
    "Cb fixed mesh 12 cells, beta=128": (96, 1, 128.0, 8, 0.0),
    "Cb fixed mesh 12 cells, beta=256": (192, 1, 256.0, 16, 0.0),
    "Cb fixed mesh 12 cells, beta=512": (192, 1, 512.0, 16, 0.0),
}


def main():
    Rs = [int(a) for a in sys.argv[1].split(",")] if len(sys.argv) > 1 else [421]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 16000
    sel = sys.argv[3] if len(sys.argv) > 3 else ""
    for tag, (n, N, beta, m, h) in CONFIGS.items():
        if not tag.startswith(sel):
            continue
        mod = Model(n=n, N=N, beta=beta, m=m, h=h)
        print(f"\n[{tag}] n={n} N={N} beta={beta} m={m} cells/link={mod.L} eta={mod.eta:.4f} beta*eta^2={beta*mod.eta**2:.3f} "
              f"alpha14={mod.alpha(14):.3f} alpha_toy={mod.alpha():.3f} 1/(1-rho)={1/(1-mod.rho):.2f}  "
              f"xi(R=421, g=14)={mod.xi(421, 14):.2e}", flush=True)
        for R in Rs:
            t = time.time()
            e = estimate(mod, R, M, seed=1000 + R)
            print(f"   R={R:4d} (slab of {2*R+2} label slices): C_hat={e['C_hat']:.4f}  half-sample C={e['C_half1']:.4f}  "
                  f"out-of-sample Rayleigh quotient (lower bound)={e['C_test']:.4f} +- {e['C_test_se']:.4f}   "
                  f"[M={M}, {time.time()-t:.0f}s]", flush=True)


if __name__ == "__main__":
    main()
