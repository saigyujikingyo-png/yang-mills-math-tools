#!/usr/bin/env python3
"""Cold-audit toy model: everything is an explicit matrix.

Slice configuration x = (theta_1..theta_N), theta_e in Z_n  (unit vectors on a discretised circle).
Transfer kernel (temporal-gauge Wilson form)
    K(x,y) = exp[ beta/2 (S(x)+S(y)) + beta * sum_e x_e . y_e ],
    S(x)   = J * sum_<e,f> x_e . x_f  +  h * sum_e cos(theta_e)        ("magnetic" part)
Perron transform -> stationary reversible Markov chain with transition operator P on L^2(pi), pi = Omega^2.
Labels: Z_n is cut into arcs of m consecutive points (same partition on every link);
C_I = labels of all links on the slab I = [-kp, kf]  (packet: kp = R, kf = R+1).
Q w = E[ w(X_0) | C_I ].

We work in the unitarily equivalent symmetric picture v = Omega * w :
    ||w||^2 = |v|^2,  <w,Pw> = v^T Ks v  (Ks = K/lambda_0),  centred <=> v _|_ Omega,
    <w,Q*Q w> = v^T Gam v,   Gam = sum_c q_c q_c^T / p(c),   q_c(x) = P(X_0=x, C_I=c)/Omega(x).
Best constant in  I - Q*Q <= C (I - P)  on centred functions = top generalised eigenvalue.
"""
import itertools
import math
import numpy as np
from scipy.linalg import eigh


class Model:
    def __init__(self, n, N, beta, m, J=1.0, h=0.0, Vsite=None):
        assert n % m == 0
        self.n, self.N, self.beta, self.m, self.J, self.h = n, N, beta, m, J, h
        idx = np.array(list(itertools.product(range(n), repeat=N)))
        self.idx = idx
        self.ns = len(idx)
        th = 2 * np.pi * idx / n
        self.th = th
        S = h * np.cos(th).sum(1)
        if N == 2:
            pairs = [(0, 1)]
        elif N > 2:
            pairs = [(e, (e + 1) % N) for e in range(N)]
        else:
            pairs = []
        self.pairs = pairs
        for e, f in pairs:
            S = S + J * np.cos(th[:, e] - th[:, f])
        if Vsite is not None:            # arbitrary single-link potential V(theta): weight exp(sum_e V(theta_e))
            S = S + np.asarray(Vsite)[idx].sum(1) / beta
        self.S = S
        E = sum(np.cos(th[:, None, e] - th[None, :, e]) for e in range(N))
        expo = beta * (0.5 * (S[:, None] + S[None, :]) + E)
        K = np.exp(expo - expo.max())
        lam, vec = eigh(K)
        self.Ks = K / lam[-1]
        Om = np.abs(vec[:, -1])
        self.Om = Om / np.linalg.norm(Om)
        self.spec = lam / lam[-1]            # spectrum of P (all of L^2(pi), incl. the constant =1)
        self.rho = self.spec[-2]             # top of the centred spectrum
        self.positive = lam[0] > -1e-12 * lam[-1]
        L = n // m
        self.L = L
        cell = idx // m
        lab = np.zeros(self.ns, dtype=np.int64)
        for e in range(N):
            lab = lab * L + cell[:, e]
        self.lab = lab
        self.nlab = L ** N
        self.cells = [np.nonzero(lab == c)[0] for c in range(self.nlab)]
        # chord diameter of one cell (m consecutive points of Z_n)
        self.eta = 2 * math.sin(math.pi * (m - 1) / n) if 2 * (m - 1) <= n else 2.0
        # interaction degree g (row sum of n_ij) : 2 time neighbours + spatial neighbours
        self.g = 2 + (0 if N == 1 else (1 if N == 2 else 2))

    # ---- hypotheses of the packet -------------------------------------------------
    def alpha(self, g=None):
        g = self.g if g is None else g
        return g * self.beta * self.eta ** 2 / 4

    def xi(self, R, g=None):
        a = self.alpha(g)
        if a >= 1:
            return math.inf
        return 4 * self.beta * self.eta * self.N * a ** (R - 1) / (1 - a)

    # ---- label-path vectors ---------------------------------------------------------
    def _vectors(self, start, k, tol):
        """rows u(x):  u(x)/Omega(x) = P(start data, k-1 intermediate labels | X_0 = x)."""
        if start == "perron":
            U = self.Om[None, :].copy()
        elif start == "exact":
            U = np.diag(self.Om)
        else:
            raise ValueError
        for _ in range(k):
            new = []
            for c in range(self.nlab):
                I = self.cells[c]
                Uc = U[:, I]
                keep = Uc.max(1) > 0
                if keep.any():
                    new.append(Uc[keep] @ self.Ks[I, :])
            U = np.vstack(new)
            if tol > 0:
                keep = (U / self.Om[None, :]).max(1) > tol
                U = U[keep]
        return U

    def gamma(self, kp, kf, start="perron", tol=0.0, chunk=4_000_000, sym=False):
        """Gam for conditioning on labels of slices -kp..kf (start='perron'),
        or on the exact states X_{-kp}, X_{kf} plus the labels strictly in between (start='exact').
        sym=True (only legitimate when h == 0): use invariance under the simultaneous rotation of all
        links by one cell, i.e. compute only cells whose first link-cell index is 0 and copy."""
        Up = self._vectors(start, kp, tol)
        Uf = self._vectors(start, kf, tol)
        Gam = np.zeros((self.ns, self.ns))
        lost = 0.0
        npairs = 0
        if sym:
            assert self.h == 0.0
        for c in range(self.nlab):
            if sym and c // (self.L ** (self.N - 1)) != 0:
                continue
            I = self.cells[c]
            om = self.Om[I]
            A = Up[:, I]
            B = Uf[:, I]
            if tol > 0:
                A = A[(A / om).max(1) > tol]
                B = B[(B / om).max(1) > tol]
            A = A[A.max(1) > 0]
            B = B[B.max(1) > 0]
            ret = (A.sum(0) / om) * (B.sum(0) / om)       # retained conditional mass given X_0=x
            lost = max(lost, float((1 - ret).sum()))
            M = len(I)
            G = np.zeros((M, M))
            step = max(1, chunk // max(1, B.shape[0] * M))
            for a0 in range(0, A.shape[0], step):
                W = A[a0:a0 + step, None, :] * B[None, :, :]
                W = W.reshape(-1, M)
                s = W.sum(1)
                ok = s > 0
                W = W[ok]
                G += (W / s[ok, None]).T @ W
            npairs += A.shape[0] * B.shape[0]
            if not sym:
                Gam[np.ix_(I, I)] = G / np.outer(om, om)
            else:
                digits = [(c // (self.L ** (self.N - 1 - e))) % self.L for e in range(self.N)]
                for k in range(self.L):
                    c2 = 0
                    for e in range(self.N):
                        c2 = c2 * self.L + (digits[e] + k) % self.L
                    I2 = self.cells[c2]
                    Gam[np.ix_(I2, I2)] = G / np.outer(self.Om[I2], self.Om[I2])
        self.last_info = dict(lost=lost, npairs=npairs, npast=Up.shape[0], nfut=Uf.shape[0])
        return Gam

    # ---- best constant ----------------------------------------------------------------
    def centred_basis(self):
        # orthonormal basis of Omega^perp
        q, _ = np.linalg.qr(np.column_stack([self.Om, np.eye(self.ns)[:, : self.ns - 1]]))
        return q[:, 1:]

    def best_constant(self, Gam, subspace=None, return_vec=False):
        U = self.centred_basis() if subspace is None else subspace
        A = U.T @ (np.eye(self.ns) - Gam) @ U
        B = U.T @ (np.eye(self.ns) - self.Ks) @ U
        A = (A + A.T) / 2
        B = (B + B.T) / 2
        w, v = eigh(A, B)
        if return_vec:
            return w[-1], U @ v[:, -1]
        return w[-1]

    def r_s(self, Gam, s, subspace=None):
        U = self.centred_basis() if subspace is None else subspace
        Pc = U.T @ self.Ks @ U
        Pc = (Pc + Pc.T) / 2
        ev, V = eigh(Pc)
        ev = np.clip(ev, 0, None)
        Ph = (V * ev ** (s / 2)) @ V.T
        G = U.T @ Gam @ U
        M = Ph @ G @ Ph
        return eigh((M + M.T) / 2)[0][-1], ev[-1]


def describe(mod, R=None):
    s = (f"n={mod.n} N={mod.N} beta={mod.beta:g} m={mod.m} (cells/link={mod.L}) eta={mod.eta:.4f} "
         f"beta*eta^2={mod.beta*mod.eta**2:.3f} alpha_toy(g={mod.g})={mod.alpha():.3f} "
         f"alpha_packet(g=14)={mod.alpha(14):.3f} rho={mod.rho:.6f} 1/(1-rho)={1/(1-mod.rho):.3f} P>=0:{mod.positive}")
    return s
