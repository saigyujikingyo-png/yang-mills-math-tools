#!/usr/bin/env python3
"""Finite-matrix tests for the Gaussian band statement in MODES (16).

Run from the repository root with python3 -B .../check.py. No file writes.
Integer/rational arithmetic for the face incidence, wall identities and
wall difference rank. Floating point for large inverses, canonical
correlations and asymptotic diagnostics.
"""

from fractions import Fraction
from math import prod
import os

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla


EYE = np.eye(6, dtype=np.int64)
PAIRS = ((0, 1), (0, 2), (1, 2), (3, 0), (3, 1), (3, 2))


def stencil():
    # M = (7 I + F*F)/8.  F(0)=I.  Axis 3 is time.
    # Shifted face blocks mix B and E and mix their components.
    terms = {}
    for shift, entries in [
        ((0, 0, 0, 1), [(0, 4, 1), (4, 5, -1), (2, 0, 1)]),
        ((0, 0, 0, 2), [(3, 1, -1), (5, 3, 1), (2, 4, -1)]),
        ((1, 0, 0, 0), [(1, 3, 1), (2, 1, 1), (4, 2, -1)]),
        ((0, 1, -1, 1), [(5, 2, 1), (0, 5, -1), (3, 4, -1)]),
    ]:
        q = np.zeros_like(EYE)
        for i, j, value in entries:
            q[i, j] = value
        terms[shift] = q
    terms[(0, 0, 0, 0)] = EYE - sum(terms.values())
    assert np.array_equal(sum(terms.values()), EYE)
    return terms


F = stencil()


def coordinates(h, T, periodic, root_fixed=True):
    # A fixed rooted spatial tree per slice.  Open-wall trees stop one
    # edge before reaching x_1=h_1.  Tangential wall coordinates are frozen.
    out = []
    for t in range(T):
        for x in np.ndindex(*h):
            if periodic:
                if x != (0, 0, 0) or not root_fixed:
                    out.append((*x, t, 3))
            elif min(x) > 0:
                out.append((*x, t, 3))
            if not t:
                continue
            for i in range(3):
                if periodic:
                    tree = all(a == 0 for a in x[:i]) and x[i] < h[i] - 1
                else:
                    if any(a == 0 for k, a in enumerate(x) if k != i):
                        continue
                    tree = i == 0 and x[0] < h[0] - 1
                if not tree:
                    out.append((*x, t, i))
    return out


def curl(h, T, edges, periodic):
    # Directly sum links around each oriented square.  A tangent square
    # based on a far spatial face or top cap has zero variation.
    columns = {e: j for j, e in enumerate(edges)}
    rows, cols, data = [], [], []
    for point in np.ndindex(*h, T):
        base = 6 * np.ravel_multi_index(point, (*h, T))
        for f, (i, j) in enumerate(PAIRS):
            for axis, other, sign in [(i, j, 1), (j, i, -1)]:
                for step in (0, 1):
                    q = list(point)
                    q[other] += step
                    if periodic and other < 3:
                        q[other] %= h[other]
                    c = columns.get((*q, axis))
                    if c is not None:
                        rows.append(base + f)
                        cols.append(c)
                        data.append(sign * (1 - 2 * step))
    return sp.csr_matrix((data, (rows, cols)),
                         shape=(6 * prod(h) * T, len(edges)), dtype=np.int64)


def real_gram(h, T, d, periodic):
    # Apply F on the entire extended lattice, *then* take its Gram.
    # This is independent of the Fourier implementation below.
    lo = (0, 0, 0, -2) if periodic else (-1, -1, 0, -2)
    dims = (*h, T + 2) if periodic else (*(n + 1 for n in h), T + 2)
    x = np.indices((*h, T)).reshape(4, -1)
    out = 0
    for shift, Q in F.items():
        dest = x - np.asarray(shift)[:, None] - np.asarray(lo)[:, None]
        if periodic:
            dest[:3] %= np.asarray(h)[:, None]
        ii = np.ravel_multi_index(dest, dims)
        S = sp.csr_matrix((np.ones(len(ii), dtype=np.int64), (ii, np.arange(len(ii)))),
                          shape=(prod(dims), prod(h) * T))
        out = out + sp.kron(S, Q, format="csr") @ d
    return (7 * (d.T @ d) + out.T @ out).tocsr()


def mode_matrices(T, p, free=False):
    # Each time block has 6 faces.  B_0 = 0 and all E_0,...,E_{T-1}
    # are retained.  The cap u_T vanishes.  Build M by autocorrelation.
    I = sp.eye(T, format="csr")
    a = np.expm1(1j * np.array(p))
    rho = la.norm(a)
    U = la.null_space(a.conj()[None, :]) if rho else np.eye(3)
    n = U.shape[1]
    W = np.stack([a[i] * U[j] - a[j] * U[i] for i, j in PAIRS[:3]])
    D = sp.diags([np.ones(T - 1), -np.ones(T - 1)], [0, -1], shape=(T, T - 1))
    L = sp.kron(I[:, 1:], np.vstack((W, np.zeros_like(U)))) + sp.kron(
        D, np.vstack((np.zeros_like(U), U)))
    if rho:
        V = np.r_[np.zeros(3), a / rho][:, None]
        L = sp.hstack([L, sp.kron(I, V)])
    L = L.tocsr().astype(complex)
    M = sp.eye(6 * T, dtype=complex, format="csr")
    if not free:
        M = M * (7 / 8)
        for x, q in F.items():
            for z, r in F.items():
                delta = np.subtract(z, x)
                phase = np.exp(1j * np.dot(delta[:3], p))
                S = sp.eye(T, k=delta[3], format="csr")
                M = M + sp.kron(S, (phase / 8) * (q.T @ r), format="csr")
    H = (L.getH() @ M @ L).tocsc()
    return n, rho, M, L, H


def observed(precision, selection):
    # Solve only the requested columns. Return both the observable
    # covariance and the whole response to each source.
    Y = selection.getH().toarray().astype(complex)
    X = sla.splu(precision.astype(complex).tocsc()).solve(Y)
    residual = np.max(np.abs(precision @ X - Y))
    assert residual < 2e-10, residual
    return selection @ X, X


def correlations(cov, split):
    assert np.max(np.abs(cov - cov.conj().T)) < 2e-10
    C = la.cholesky(cov[:split, :split], lower=True)
    D = la.cholesky(cov[split:, split:], lower=True)
    a = la.solve_triangular(C, cov[:split, split:], lower=True)
    b = la.solve_triangular(D, a.conj().T, lower=True)
    return la.svdvals(b)


def real_band_cov(Q, edges, bands):
    choices = [[j for j, (*x, t, d) in enumerate(edges)
                if left <= t <= right - int(d == 3)] for left, right in bands]
    obs = sp.eye(len(edges), format="csr")[choices[0] + choices[1]]
    return observed(Q / 8, obs)[0], len(choices[0])


def mode_band(T, p, bands, free=False):
    n, rho, M, L, H = mode_matrices(T, p, free)
    A = rho + 1 / T
    select, erows, uidx, eidx = [], [], [], []
    for j, (left, right) in enumerate(bands):
        mid = (left + right) // 2
        m = np.arange((mid - 1) * n, mid * n)
        u = sp.eye(H.shape[0], format="csr")[m] * np.sqrt(A)
        e = [6 * t + i for t in range(left, right) for i in (3, 4, 5)]
        start = sum(x.shape[0] for x in select)
        uidx.extend(range(start, start + n))
        eidx.extend(range(start + n, start + n + len(e)))
        erows.extend(e)
        select.extend([u, L[e]])
        if j == 0:
            split = n + len(e)
    cov, responses = observed(H, sp.vstack(select, format="csr"))
    return (correlations(cov, split), cov, responses, A, erows, uidx, eidx, M, L)


def dirichlet(T, rho, i, j):
    # Stable even when T*rho is large.
    i, j = sorted((i, j))
    if rho == 0:
        return i * (T - j) / T
    w = 2 * np.arcsinh(rho / 2)
    s = lambda x: -np.expm1(-2 * w * x)
    return np.exp(-w * (j - i)) * s(i) * s(T - j) / (2 * np.sinh(w) * s(T))


def free_r(T, rho, i, j):
    return dirichlet(T, rho, i, j) / np.sqrt(
        dirichlet(T, rho, i, i) * dirichlet(T, rho, j, j))


def rational_rank(matrix):
    # Sparse row elimination over Q. Store the normalized pivot rows.
    rows = matrix.tocsr()
    echelon = {}
    for i in np.argsort(np.diff(rows.indptr)):
        r = rows.getrow(i)
        v = {int(j): Fraction(int(c)) for j, c in zip(r.indices, r.data) if c}
        while v:
            j = min(v)
            coef = v[j]
            if j not in echelon:
                echelon[j] = {k: x / coef for k, x in v.items()}
                break
            for k, x in echelon[j].items():
                val = v.get(k, 0) - coef * x
                if val:
                    v[k] = val
                else:
                    v.pop(k, None)
    return len(echelon)


def small_obstructions():
    # M_EE=I+Delta_t has diagonal 3 and off-diagonal -1.
    # The middle entry of its 3-edge inverse differs from 1/3.
    matrix = np.array([[3, -1, 0], [-1, 3, -1], [0, -1, 3]], dtype=int)
    assert np.array_equal(matrix @ [1, 3, 1], [0, 7, 0])
    delta = Fraction(3, 7) - Fraction(1, 3)
    assert delta == Fraction(2, 21)
    # At p=0 and M=I the exact electric correction is -11*/T.
    T = 17
    D = np.eye(T, dtype=int)[:, 1:] - np.eye(T, dtype=int)[:, :-1]
    ones = np.ones(T, dtype=int)
    assert not np.any(ones @ D) and rational_rank(sp.csr_matrix(D)) == T - 1
    assert Fraction(int(ones @ ones), T*T) == Fraction(1, T)
    print("3-edge inverse minus inverse compression", delta,
          "free zero-mode squared column error", Fraction(1, T))


def wall_and_modes():
    h, T, bands = (5, 4, 3), 8, [(2, 3), (5, 6)]
    V = prod(h)
    interior = prod(n - 1 for n in h)
    surface = sum(interior // (n - 1) for n in h)
    pe = coordinates(h, T, True)
    oe = coordinates(h, T, False)
    assert len(pe) == (2 * V + 1) * (T - 1) + (V - 1) * T
    assert len(oe) == (2 * interior + surface) * (T - 1) + interior * T
    assert len([1 for *_, d in oe if d == 0]) == (h[1] - 1) * (h[2] - 1) * (T - 1)
    mapping = {e: j for j, e in enumerate(pe)}
    cols = [mapping[e] for e in oe]
    dp, do = curl(h, T, pe, True), curl(h, T, oe, False)
    assert (dp[:, cols] - do).nnz == 0
    qp, qo = real_gram(h, T, dp, True), real_gram(h, T, do, False)
    # Certify the T missing temporal gauges by exact integer cancellation.
    all_edges = coordinates(h, T, True, root_fixed=False)
    dp_full = curl(h, T, all_edges, True)
    pure = np.array([[int(d == 3 and t == s) for s in range(T)]
                     for *_, t, d in all_edges], dtype=np.int64)
    assert len(all_edges) == len(pe) + T and not np.any(dp_full @ pure)
    diff = (qp[cols][:, cols] - qo).tocsr()
    diff.eliminate_zeros()
    rows = np.unique(diff.nonzero()[0])
    assert diff.nnz > 0
    for i in rows:
        *x, t, d = oe[i]
        assert any(min(x[j], h[j] - x[j] - int(d == j)) <= 1 for j in range(3))
    rank = rational_rank(diff)
    assert rank == 584
    print("wall", h, T, "periodic/open", len(pe), len(oe), "delta rows/rank",
          len(rows), rank, "unfixed temporal gauges", T)
    cp, sp1 = real_band_cov(qp, pe, bands)
    co, so1 = real_band_cov(qo, oe, bands)
    rp, ro = correlations(cp, sp1), correlations(co, so1)
    direct = []
    free_err = 0.
    for z in np.ndindex(*h):
        p = 2 * np.pi * np.divide(z, h)
        r = mode_band(T, p, bands)[0]
        direct.extend(r)
        if not any(z):
            print("  zero frequency", np.array2string(r, precision=7))
        r0 = mode_band(T, p, bands, free=True)[0]
        n = 2 if any(z) else 3
        # Scalar free chains are Markov. Only the nearest two layers
        # contribute to the canonical correlations of the full bands.
        ref = np.zeros_like(r0)
        ref[:n] = free_r(T, la.norm(np.expm1(1j * p)), bands[0][1], bands[1][0])
        free_err = max(free_err, np.max(np.abs(r0 - ref)))
    spectrum_err = np.max(np.abs(np.sort(direct)[::-1] - rp))
    assert max(free_err, spectrum_err) < 1e-10
    print("  all Fourier vs real CCA roots", len(rp), "max abs %.3g" % spectrum_err,
          "free nearest-layer max abs %.3g" % free_err)
    print("  open/periodic first root %.8f %.8f" % (ro[0], rp[0]))


def larger_collar():
    # More interior edges than the small full-spectrum example.
    h, T = (10, 9, 8), 4
    edges = coordinates(h, T, False)
    d = curl(h, T, edges, False)
    diff = real_gram(h, T, d, True) - real_gram(h, T, d, False)
    diff.eliminate_zeros()
    support = set(diff.nonzero()[0])
    collar = {i for i, (*x, t, d) in enumerate(edges)
              if any(min(x[j], h[j] - x[j] - int(d == j)) <= 1 for j in range(3))}
    assert 0 < len(support) < len(collar) < len(edges) and support.issubset(collar)
    print("larger collar", h, T, "touched / collar / all", len(support), len(collar), len(edges))


def comparison():
    print("low p   t T  rho*t  max|uu-G|/A  max|uE|/sqrtA  max|EE-K|/A",
          "  |column|/sqrtA  |wrong K|  roots-gap")
    max_identity_error = 0.
    for t, T in [(16, 96), (32, 256), (64, 768), (128, 2048)]:
        for k in (0., 1., 3.):
            p = np.array([2., -1., 3.]) / np.sqrt(14) * k / t
            i, j = (T - t) // 2, (T + t) // 2
            bands = [(i - 1, i + 1), (j - 1, j + 1)]
            r, cov, response, A, erows, u, e, M, L = mode_band(T, p, bands)
            rho = la.norm(np.expm1(1j * p))
            pos = [i, j]
            G = np.array([[dirichlet(T, rho, x, z) for z in pos] for x in pos])
            n = len(u) // 2
            uu = np.max(abs(cov[np.ix_(u, u)] - A * np.kron(G, np.eye(n)))) / A
            ue = np.max(abs(cov[np.ix_(u, e)])) / np.sqrt(A)
            ef = [6 * s + d for s in range(T) for d in (3, 4, 5)]
            me = M[ef][:, ef]
            er = [3 * (v // 6) + (v % 6) - 3 for v in erows]
            K, E0 = observed(me, sp.eye(3 * T, format="csr")[er])
            ee = np.max(abs(cov[np.ix_(e, e)] - K)) / A
            Z = L @ response[:, e]
            delta = Z.copy()
            delta[ef] -= E0
            # Check the mixed B,E identity before (A7), including its signs.
            bf = [6 * s + d for s in range(T) for d in range(3)]
            C = M[bf][:, ef] @ E0
            cross = Z[bf].conj().T @ C
            remainder = cov[np.ix_(e, e)] - K + cross + cross.conj().T
            remainder += delta.conj().T @ (M @ delta)
            max_identity_error = max(max_identity_error, np.max(abs(remainder)))
            col = np.max(la.norm(delta, axis=0)) / np.sqrt(A)
            wrong = np.max(abs(K - la.inv(me[er][:, er].toarray())))
            target = np.zeros_like(r)
            target[:n] = free_r(T, rho, i, j)
            gap = np.max(abs(r - target))
            # These thresholds are diagnostics for this stencil only.
            assert max(uu, ue, ee, col) < 8 and wrong > 1e-3
            print("%6d %4d %5.2f" % (t, T, rho * t),
                  " ".join("%.6g" % x for x in (uu, ue, ee, col, wrong, gap)))
    assert max_identity_error < 1e-10
    print("mixed bilinear identity max abs %.3g" % max_identity_error)


def widths():
    # Include a one-slice marginal and a width large enough to make the
    # cross-cut rank bound nonvacuous. R_t=2 for the chosen F.
    T = 36
    free_err = tail = 0.
    for p in (np.zeros(3), np.array([.04, -.09, .07])):
        for bands in [[(9, 9), (24, 24)], [(9, 9), (20, 25)], [(6, 13), (19, 27)]]:
            r = mode_band(T, p, bands)[0]
            if len(r) > 9:
                tail = max(tail, r[9])
            r0 = mode_band(T, p, bands, free=True)[0]
            ref = np.zeros_like(r0)
            n = 2 if p.any() else 3
            ref[:n] = free_r(T, la.norm(np.expm1(1j * p)), bands[0][1], bands[1][0])
            free_err = max(free_err, np.max(np.abs(r0 - ref)))
    assert max(free_err, tail) < 1e-10
    print("unequal/zero widths free max abs %.3g, mixed tenth root %.3g" % (free_err, tail))


if __name__ == "__main__":
    small_obstructions()
    wall_and_modes()
    larger_collar()
    widths()
    comparison()
