"""DG219. Deterministic, self-contained finite checks. No field sampling chain."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
from collections import Counter
from fractions import Fraction as Fr
from itertools import product, combinations
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

BASE = Path(__file__).resolve().parent
rng = np.random.default_rng(2191226)
counts = Counter()


def audit():
    core = BASE.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    pkgs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in pkgs)
    src = BASE / "Audit.lean"
    code = src.read_text()
    assert not re.search(r"\b(?:admit|sorry|axiom|unsafe|partial)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    reports = re.findall(r"^#print axioms (\w+)", code, re.M)
    assert names and len(names) == len(set(names))
    assert sorted(names) == sorted(reports)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, pkgs)))
    run = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                          "-DwarningAsError=true", str(src)], env=env,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    listed = re.findall(r"'Channels219\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Channels219\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(x for x, _ in listed) == sorted(names)
    for name, ax in listed:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, ax)
    print(toolchain, len(listed), "theorems individually checked")


def close(x, y, tol=3.e-9):
    if not np.allclose(x, y, atol=tol, rtol=tol):
        raise AssertionError((np.max(np.abs(np.asarray(x) - y)), tol))


def le(x, y, tol=3.e-9):
    if not np.all(np.asarray(x) <= np.asarray(y) + tol*(1+np.abs(y))):
        raise AssertionError((np.max(np.asarray(x)-y), tol))


def pos(*shape):
    return np.exp(rng.uniform(-2.3, 2.3, size=shape))


def norm(x):
    return x / np.sum(x)


def chain(seq):
    a = seq[0]
    for x in seq[1:]:
        a = a @ x
    return a


def sv(x):
    return np.linalg.svd(x, compute_uv=False)


def joint(kernels):
    # No transition normalizations are imposed on input.
    left = [np.ones(kernels[0].shape[0])]
    right = [None]*len(kernels) + [np.ones(kernels[-1].shape[1])]
    for k in kernels:
        left.append(left[-1] @ k)
    for i in reversed(range(len(kernels))):
        right[i] = kernels[i] @ right[i+1]
    z = left[-1].sum()
    p = [u*v/z for u, v in zip(left, right)]
    a = [k*np.outer(left[i], right[i+1])/z for i, k in enumerate(kernels)]
    t = [k/np.sqrt(np.outer(p[i], p[i+1])) for i, k in enumerate(a)]
    for i, x in enumerate(a):
        close(x.sum(1), p[i])
        close(x.sum(0), p[i+1])
    close(chain(t)*np.sqrt(np.outer(p[0], p[-1])), chain(kernels)/z)
    return p, a, t


def folded(left, right):
    # Two arcs ordered from the same first endpoint to the same last.
    assert len(left) == len(right) >= 2
    return [np.einsum("ij,ik->ijk", left[0], right[0]).reshape(len(left[0]), -1),
            *(np.kron(u, v) for u, v in zip(left[1:-1], right[1:-1])),
            np.einsum("ij,kj->ikj", left[-1], right[-1]).reshape(-1, left[-1].shape[1])]


def dense_enumeration(kernels):
    shape = [len(x) for x in kernels] + [kernels[-1].shape[1]]
    a = np.zeros((shape[0], shape[-1]))
    for v in product(*map(range, shape)):
        a[v[0], v[-1]] += math.prod(x[j, k] for j, k, x in zip(v, v[1:], kernels))
    counts["enumerated_paths"] += math.prod(shape)
    return a


def bounded_optimum(p, q, budget):
    """DG4 objective p, with positive product reference q, both in mass coordinates."""
    assert 0 < budget < 1 and p.shape == q.shape and np.min(p)>0 and np.min(q)>0
    ratio = p/q
    # The unknown log multiplier is bracketed on the log scale for unequal cells.
    a = math.log(budget)-math.log(ratio.max())
    b = -math.log(ratio.min())
    r = np.log(ratio)
    for _ in range(85):
        m = (a+b)/2
        h = np.exp(np.minimum(0., m+r))
        if np.sum(q*h*h) < budget**2:
            a = m
        else:
            b = m
    return np.exp(np.minimum(0., b+r)), b


def finite_trial(kernels, budget, thermal_price=None):
    """DG4, DG21 and DG25-26 for any ordered sequence of positive finite kernels.

    Inputs include any base weights. The optional descending array consists of
    ordinary heat roots gamma, not their square roots. No independent resampling.
    """
    p, a, t = joint(kernels)
    prod = np.outer(p[0], p[-1])
    T = chain(t)
    P = T*np.sqrt(prod)
    table, log_factor = bounded_optimum(P, prod, budget)
    H = table*np.sqrt(prod)
    U, s, Vt = np.linalg.svd(T, full_matrices=False)
    h = np.diag(U.T @ H @ Vt.T)
    price = np.zeros_like(s)
    if thermal_price is not None:
        x = np.asarray(thermal_price)[:len(price)]
        assert np.all(x >= 0) and np.all(np.diff(x) <= 0)
        price[:len(x)] = x
    L = max(1, math.ceil(math.log2(len(s))))
    ss = np.minimum(s*s, 1.)
    active = {}
    for j in range(1, L+1):
        m = ((ss > 2.**(-j)) & (ss <= 2.**(1-j))
             & (s*s > 2*price) & (h > 0))
        # Tight boundaries require certified arithmetic on a physical input.
        active[j] = (int(np.sum(m)), float(s[m] @ h[m]))
    return dict(score=float(np.sum(P*table)), clip_score=float(np.sum(
                P*np.minimum(1., budget**2*P/prod))),
                log_factor=log_factor, table=table, singular=s,
                coefficients=h, active=active)


def readout(p, budget, base=None):
    q = np.outer(p.sum(1), p.sum(0)) if base is None else base
    ratio = p/q
    lo = 0.
    hi = 1./ratio[ratio > 0].min()
    for _ in range(75):
        z = .5*(lo+hi)
        if (q*np.minimum(1., z*ratio)**2).sum() < budget**2:
            lo = z
        else:
            hi = z
    h = np.minimum(1., hi*ratio)
    le(budget**2, hi)
    close(np.sum(q*h*h), budget**2)
    for _ in range(2):
        g = rng.random(p.shape)
        g *= min(1., budget/math.sqrt(np.sum(q*g*g)))
        le(np.sum(p*(g-h)), 0.)
    econ = np.minimum(1., budget**2*ratio)
    le(np.sum(q*econ**2), budget**2)
    le(econ, h)
    for b in (.2, .7, 1.1, 5., 19.):
        if base is None:
            le(p[ratio >= 1/budget**2].sum(), np.sum(p*econ))
            le(np.sum(p[ratio <= b]*h[ratio <= b]), budget*math.sqrt(b))
    counts["bounded_tests"] += 1
    return h


def saddle(a, p, theta):
    # Running coordinates g_0,...,g_m and one multiplier per preceding row.
    dims = list(map(len, p))
    off = np.cumsum([0]+dims+dims[:-1])
    sl = [slice(int(i), int(j)) for i, j in zip(off, off[1:])]
    mat = np.zeros((off[-1],)*2)
    m = len(a)
    mat[sl[0], sl[0]] = -np.diag(p[0])
    mat[sl[m], sl[m]] = theta**2*np.diag(p[m])
    for i in range(m):
        k = sl[m+1+i]
        mat[k, sl[i]] = mat[sl[i], k] = np.diag(p[i])
        mat[k, sl[i+1]] = -a[i]
        mat[sl[i+1], k] = -a[i].T
    counts["sparse_inertias"] += 1
    return (np.linalg.eigvalsh(mat) < -1.e-11).sum() - sum(dims[:-1])


def channels(kernels, budget=.18):
    p, a, t = joint(kernels)
    pred = finite_trial(kernels, budget, [1., .07, .01])
    le(pred['clip_score'], pred['score'])
    close(pred['coefficients'] @ pred['singular'], pred['score'])
    le(pred['score'], budget*math.sqrt(1+2*1.08) + sum(
        v for n, v in pred['active'].values()))
    m = len(t)
    full = chain(t)
    left, s, vt = np.linalg.svd(full, full_matrices=False)
    q = np.outer(p[0], p[-1])
    h = readout(full*np.sqrt(q), budget)*np.sqrt(q)
    close(pred['table'], h/np.sqrt(q))
    rank = int((s > 2.e-7).sum())
    U = [None]*m + [vt[:rank, :].T]
    B = [None]*m
    for i in reversed(range(m)):
        u, b = np.linalg.qr(t[i] @ U[i+1])
        sign = np.sign(b.diagonal())
        U[i] = u*sign
        B[i] = b*sign[:, None]
        close(t[i] @ U[i+1], U[i] @ B[i])
        close(U[i].T @ U[i], np.eye(rank))
        counts["qr_steps"] += 1
    close(U[0], left[:, :rank], 2.e-7)
    close(chain(B), np.diag(s[:rank]))
    coef = np.diag(U[0].T @ h @ U[m])
    le(coef @ coef, budget**2)
    le(abs(np.sum(h*full)-coef @ s[:rank]), budget*np.linalg.norm(s[rank:]))
    energy = -2*np.log2(np.array([x.diagonal() for x in B]))
    le(0., energy)
    close(energy.sum(0), -2*np.log2(s[:rank]), 1.e-7)
    for i in range(m):
        l = U[i]/np.sqrt(p[i])[:, None]
        r = U[i+1]/np.sqrt(p[i+1])[:, None]
        v = np.einsum("xy,xya->a", a[i], (l[:, None, :]-r[None, :, :])**2)
        close(v, 2*(1.-B[i].diagonal()))
        le(v, math.log(2.)*energy[i])
    lefts = [np.eye(len(p[0]))]
    for b in t:
        lefts.append(lefts[-1] @ b)
    rights = [None]*m + [np.eye(len(p[m]))]
    for i in reversed(range(m)):
        rights[i] = t[i] @ rights[i+1]
    for start, stop in combinations(range(m+1), 2):
        u = chain(t[start:stop])
        w = lefts[start].T @ h @ rights[stop].T
        close(np.sum(u*w), np.sum(full*h))
        le(np.sum(w*w), budget**2)
        le(w, np.sqrt(np.outer(p[start], p[stop])))
        g = sv(u)
        for theta in (.007, .087, .271, .69):
            assert saddle(a[start:stop], p[start:stop+1], theta) == (g > theta).sum()
        for selected in (np.arange(rank), np.arange(rank)[::2], np.arange(1, rank, 2)):
            if not len(selected):
                continue
            block = U[start][:, selected].T @ u @ U[stop][:, selected]
            logcost = energy[start:stop, selected].sum()
            close(-2*np.linalg.slogdet(block)[1]/math.log(2), logcost, 1.e-7)
            le(-2*np.log2(g[:len(selected)]).sum(), logcost, 1.e-7)
            cut = 2**(-.5*(1.5*logcost/len(selected)+.1))
            assert (g > cut).sum() > len(selected)/3
            counts["interval_volumes"] += 1
    for idx in (np.arange(rank), np.arange(0, rank, 2)):
        inv = (U[m][:, idx]/s[idx]) @ U[0][:, idx].T
        value = s[idx] @ coef[idx]
        prev = None
        for i in range(m+1):
            l, r = lefts[i], rights[i]
            e = r @ inv @ l
            close(e @ e, e, 2.e-6)
            close(np.trace(e @ r @ h.T @ l), value, 5.e-7)
            le(sv(e)[0], 1/s[idx].min(), 5.e-7)
            if prev is not None:
                close(prev @ t[i-1], t[i-1] @ e, 5.e-7)
            prev = e
            counts["resolved_cuts"] += 1
    counts["ordered_chains"] += 1


def rings():
    for m, d in product((2, 3, 4), (2, 3)):
        n = m
        a = max(1, n//2)
        z0 = pos(d, d+1)
        ordinary = z0 @ z0.T + 3*np.eye(d)
        ordinary /= np.linalg.eigvalsh(ordinary)[-1]
        root, vec = np.linalg.eigh(ordinary)
        c = np.sqrt(np.linalg.matrix_power(ordinary, a).diagonal())
        heat = vec*root**(a/2)/c[:, None]
        close(np.sum(heat*heat, axis=1), 1.)
        report = rng.uniform(.1, .9, (d, d))
        pieces = [ordinary*report, ordinary*(1-report)]
        M = c @ np.linalg.matrix_power(ordinary, n) @ c
        for b in (n, n+1, 2*n+1):
            ret = np.linalg.matrix_power(ordinary, b)
            z = ret/np.outer(c, c)
            close(z, (heat*(root**(b-a))) @ heat.T)
            Z = sum(root**(n+b))
            Gamma = M/Z
            le(1., Gamma)
            le(Gamma, np.sum(root**a))
            qsum = psum = signed = low = open_score = 0.
            for word in product(range(2), repeat=m):
                f = [pieces[x] for x in word]
                rev = [ordinary]*(m-1) + [np.linalg.matrix_power(ordinary, b-m+1)]
                K = chain(f)
                full = K*ret
                closed = folded(f, rev)
                close(chain(closed), full)
                if m <= 3:
                    close(dense_enumeration(closed), full)
                p, q = norm(full), norm(K*np.outer(c, c))
                qf = np.sum(K*np.outer(c, c))/M
                pf = full.sum()/Z
                kappa = np.sum(q*z)
                close(pf, Gamma*qf*kappa)
                qsum += qf
                psum += pf
                close(p, q*z/kappa)
                for tol in (.02, .1, .7):
                    keep = root**(b-a) > tol
                    zshort = (heat[:, keep]*(root[keep]**(b-a))) @ heat[:, keep].T
                    le(abs(zshort-z), tol)
                    le(keep.sum()*tol, sum(root**a))
                    ht = readout(q*z, .27, np.outer(q.sum(1), q.sum(0)))
                    le(abs(np.sum(q*(zshort-z)*ht)), tol)
                    counts["thermal_truncations"] += 1
                h = np.minimum(1., .09*q*z/np.outer(q.sum(1), q.sum(0)))
                L = p/np.outer(p.sum(1), p.sum(0))
                threshold = .7
                low += pf*np.sum(p*h*(L <= threshold))
                signed += pf*np.sum(p*h)
                open_score += qf*np.sum(q*z*h)
                counts["ring_reports"] += 1
                if b == n+1:
                    channels(closed)
            close(psum, 1.)
            close(qsum, 1.)
            close(signed, Gamma*open_score)
            le(low, Gamma*.3*math.sqrt(threshold))
    for m in (2, 3, 4, 5):
        for j in range(10):
            # Boundaries differ. There is no replacement by a square.
            u, v = [], []
            for arm in (u, v):
                dims = [3] + [2+(j+len(arm)) % 2]*(m-1) + [4]
                arm.extend(pos(a, b) for a, b in zip(dims, dims[1:]))
            v[0] *= pos(3, 1)
            f = folded(u, v)
            close(chain(f), chain(u)*chain(v))
            if m <= 4:
                close(dense_enumeration(f), chain(u)*chain(v))
            channels(f)
            counts["distinct_double_arcs"] += 1


def cut_maximum(plus, minus, rank):
    """DG35e. Return maximal cost and a maximizing chain of strict paired cuts.

    Each input arc is an ordered list of unnormalized positive matrices, read
    in the same direction (common first and last state spaces).  Interior
    dimensions may differ.  Uses dense singular values; saddle is independent.
    """
    m, n = len(plus), len(minus)
    assert min(m, n) >= 2 and rank >= 1
    assert plus[0].shape[0] == minus[0].shape[0]
    assert plus[-1].shape[1] == minus[-1].shape[1]
    cuts = [(0, 0)] + list(product(range(1, m), range(1, n))) + [(m, n)]
    first, last = cuts[0], cuts[-1]
    def block(i, j):
        x = chain(plus[i[0]:j[0]])
        y = chain(minus[i[1]:j[1]])
        if i == first and j == last:
            return x*y
        if i == first:
            return np.einsum('ai,aj->aij', x, y).reshape(len(x), -1)
        if j == last:
            return np.einsum('ia,ja->ija', x, y).reshape(-1, x.shape[1])
        return np.kron(x, y)
    left = {p: block(first, p).sum(0) for p in cuts[1:]}
    right = {p: block(p, last).sum(1) for p in cuts[:-1]}
    left[first] = np.ones(plus[0].shape[0])
    right[last] = np.ones(plus[-1].shape[1])
    dp = {first: (0., [first])}
    for j in cuts[1:]:
        best = (-1., None)
        for i in dp:
            if i[0] >= j[0] or i[1] >= j[1]:
                continue
            q = block(i, j)*np.outer(left[i], right[j])
            d = np.sqrt(np.outer(q.sum(1), q.sum(0)))
            a = sv(q/d)
            cost = (math.inf if rank > len(a) or a[rank-1]==0
                    else -2*math.log2(min(1., a[rank-1])))
            val = dp[i][0]+cost
            if val > best[0]:
                best = val, dp[i][1]+[j]
        dp[j] = best
    return dp[last]


def cut_grid():
    # A single joint law, with differently sized arms and all comparable pairs.
    for m, n in ((3, 4), (4, 5), (5, 5)):
        for trial in range(4):
            A = [pos(3, 3) for _ in range(m)]
            B = [pos(3, 3) for _ in range(n)]
            cuts = [(0, 0)] + list(product(range(1, m), range(1, n))) + [(m, n)]
            end = len(cuts)-1
            def dim(i):
                return 3 if i in (0, end) else 9
            def comparable(i, j):
                return all(x <= y for x, y in zip(cuts[i], cuts[j]))
            diag = [0, 4, 8]
            def link(i, j):
                l, r = cuts[i]
                u, v = cuts[j]
                x = np.kron(chain([np.eye(3)] + A[l:u]), chain([np.eye(3)] + B[r:v]))
                if i in (0, end):
                    x = x[diag]
                if j in (0, end):
                    x = x[:, diag]
                return x
            left = [link(0, i).sum(0) for i in range(end+1)]
            right = [link(i, end).sum(1) for i in range(end+1)]
            Z = link(0, end).sum()
            p = [x*y/Z for x, y in zip(left, right)]
            def op(i, j):
                q = link(i, j)*np.outer(left[i], right[j])/Z
                return q/np.sqrt(np.outer(p[i], p[j]))
            top, s, Vt = np.linalg.svd(op(0, end))
            selected = np.flatnonzero(s > 1.e-6)
            assert len(selected) >= 2
            r = len(selected)
            u, w, D, pot = [], [], [], []
            for i in range(end+1):
                x = op(i, end) @ Vt[selected].T
                y, h = np.linalg.qr(x)
                b = np.sign(np.diag(h))
                u.append(y*b)
                D.append(h*b[:, None])
                pot.append(-2*np.log2(np.diag(D[-1])))
                w.append(x)
            close(D[0], np.diag(s[selected]))
            close(D[end], np.eye(r))
            predicted = {(i, j): op(i, j) for i in range(end+1)
                         for j in range(i, end+1) if comparable(i, j)}
            longest = np.zeros(end+1)
            strict = np.zeros(end+1)
            for (i, j), T in predicted.items():
                close(T.shape, (dim(i), dim(j)))
                close(T @ w[j], w[i])
                C = D[i] @ np.linalg.inv(D[j])
                close(T @ u[j], u[i] @ C)
                close(C, np.triu(C))
                close(pot[i]-pot[j], -2*np.log2(np.diag(C)), 1.e-6)
                le(pot[j], pot[i], 1.e-6)
                G = w[j].T @ w[j]-w[i].T @ w[i]
                le(0., np.linalg.eigvalsh(G))
                J = T*np.sqrt(np.outer(p[i], p[j]))
                x = w[i]/np.sqrt(p[i])[:, None]
                y = w[j]/np.sqrt(p[j])[:, None]
                diff = y[None, :, :]-x[:, None, :]
                close(G, np.einsum("xy,xya,xyb->ab", J, diff, diff))
                if i < j:
                    longest[j] = max(longest[j], longest[i]-2*math.log2(sv(T)[r-1]))
                if all(x < y for x, y in zip(cuts[i], cuts[j])):
                    strict[j] = max(strict[j], strict[i]-2*math.log2(sv(T)[r-1]))
                for h in range(i+1, j):
                    if comparable(i, h) and comparable(h, j):
                        close(predicted[i, h] @ predicted[h, j], T)
                        counts["grid_triples"] += 1
                counts["grid_pairs"] += 1
            le(longest[-1], np.sum(pot[0]), 1.e-6)
            cost, witness = cut_maximum(A, B, r)
            close(cost, strict[-1], 2.e-6)
            assert witness[0] == (0, 0) and witness[-1] == (m, n)
            counts["grid_optimizations"] += 1


def quat(*shape):
    z = rng.normal(size=(*shape, 4))
    return z / np.linalg.norm(z, axis=-1, keepdims=True)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def mul(a, b):
    return np.concatenate((
        a[..., :1]*b[..., :1] - (a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True),
        a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] +
        np.cross(a[..., 1:], b[..., 1:])), axis=-1)


def change(U, g):
    return np.stack([mul(mul(g, U[..., j, :]), inv(np.roll(g, -1, axis=j)))
                     for j in range(4)], axis=-2)


def faces(U):
    return np.stack([np.sum(mul(U[..., i, :], np.roll(U[..., j, :], -1, axis=i)) *
                             mul(U[..., j, :], np.roll(U[..., i, :], -1, axis=j)), axis=-1)
                     for i, j in combinations(range(4), 2)], axis=-1)


def reduce_tree(U, axis, n):
    g = np.zeros(U.shape[:-2]+(4,))
    g[..., 0] = 1.
    h = np.moveaxis(g, axis, 0)
    X = np.moveaxis(U, axis, 0)
    for i in range(1, n):
        h[i] = mul(h[i-1], X[i-1, ..., axis, :])
    reduced = change(U, g)
    close(change(reduced, inv(g)), U)
    close(np.moveaxis(reduced, axis, 0)[:n-1, ..., axis, :], [1., 0., 0., 0.])
    close(faces(reduced), faces(U))
    counts["gauge_plaquettes"] += 6*math.prod(U.shape[:4])
    return reduced


def geometry():
    for dims in ((4, 4, 3, 4), (6, 6, 4, 3), (8, 8, 4, 5)):
        T, X, Y, Z = dims
        U = quat(*dims, 4)
        reduced = reduce_tree(U, 0, T)
        close(reduced[0, ..., 1:, :], U[0, ..., 1:, :])
        for n in range(2, X//2+1):
            strip = reduce_tree(U, 1, n)
            close(strip[:, [0,n]][..., [0,2,3], :], U[:, [0,n]][..., [0,2,3], :])
            for w in (True, False):
                axis = 1 if w else 0
                endpoint = n if w else T//2
                active = set()
                for pt in product(*map(range, dims)):
                    for dr in range(4):
                        t, x = pt[:2]
                        if w:
                            skip = ((dr == 0 and t < T-1) or
                                    (t == 0 and ((dr == 1 and x < n) or
                                     (dr >= 2 and 0 < x < n))))
                        else:
                            skip = (x >= n or (x == 0 and dr != 1)
                                    or (dr == 1 and x < n-1))
                        if not skip:
                            active.add((pt, dr))
                expect = ((2*T+1) if w else (2*n-1))*Y*Z
                for h in (0, endpoint):
                    assert sum(pt[axis] == h and dr != axis for pt, dr in active) == expect
                counts["tree_boundaries"] += 2

                def moved(x, j):
                    y = list(x)
                    y[j] = (x[j]+1) % dims[j]
                    return tuple(y)

                for pt in product(*map(range, dims)):
                    for dr, ds in combinations(range(4), 2):
                        changed = {(pt, dr), (pt, ds), (moved(pt, dr), ds),
                                   (moved(pt, ds), dr)} & active
                        walls = {a[axis] for a, d in changed if d != axis}
                        gaps = {a[axis] for a, d in changed if d == axis}
                        assert len(gaps) <= 1
                        anchor = (next(iter(gaps)) if gaps else pt[axis])
                        assert walls.issubset({anchor, (anchor+1) % dims[axis]})
                        if len(walls) == 2 and any(x in walls for x in (0, endpoint)):
                            assert sum(a[axis] in (0, endpoint) and d != axis
                                       for a, d in changed) == 1
                        counts["face_support"] += 1
        # One deterministic small perturbation of every remaining angle.
        d = 1.e-4
        V = U + d*quat(*dims, 4)
        V /= np.linalg.norm(V, axis=-1, keepdims=True)
        r = np.linalg.norm(V-U, axis=-1).max()
        le(abs(faces(U)-faces(V)), 4*r)
        le(abs(faces(V).sum()-faces(U).sum()), 6*4*math.prod(dims)*r)


def polynomials():
    # A spin at the common endpoint meets two independent outgoing electric factors.
    # Six unknown gauges are integrated against positive, non-uniform weights.
    for d in (1, 2, 4):
        x = quat(96, d)
        y = quat(2, 69, d)
        alpha = quat(6, 2, d)
        gamma = quat(6, 2, d)
        v = mul(mul(alpha[:, :, None], y[None]), inv(gamma[:, :, None]))
        dot = np.einsum("idc,abjdc->aij", x, v)
        weight = norm(pos(6))
        for beta in (.03, .42, 1.3, 2.7):
            g = 2*d*beta
            a = np.maximum(beta*dot+g, 0.)
            target = np.einsum("a,aij->ij", weight, np.exp(beta*dot))
            env = np.outer(pos(96), pos(69))
            law = norm(env*target)
            productlaw = np.outer(law.sum(1), law.sum(0))
            le(law/productlaw, math.exp(4*g))
            term = np.full(a.shape, math.exp(-g))
            trunc = np.zeros_like(a)
            J = max(1, math.ceil(4*g/math.log(2.)))
            for j in range(J+1):
                if j:
                    term *= a/j
                trunc += term
                approx = np.einsum("a,aij->ij", weight, trunc)
                tail = math.exp(2*g-(j+1)*math.log(2.))
                le(approx/target, 1.)
                le(1.-approx/target, tail)
                if j in (0, 1, 2, 3, J):
                    rank = 2**d*math.comb(3*d+j, 3*d)
                    if rank < min(approx.shape):
                        le(sv(approx/np.max(approx))[rank], 2.e-9)
                        counts["polynomial_rank"] += 1
                    counts["relative_taylor"] += target.size
            # Use a resolvable range before floating-point cancellation.
            if g < 5.:
                le(np.sum((law*(1.-approx/target))**2/productlaw), 1.)
    # Explicit Hopf cell diameter and count.
    for n in (5, 9, 21, 64):
        a = rng.random((2048, 3))
        b = (np.floor(n*a)+.5)/n
        def hopf(u):
            return np.column_stack([np.sqrt(u[:, 0])*np.exp(2j*np.pi*u[:, 1]),
                                    np.sqrt(1-u[:, 0])*np.exp(2j*np.pi*u[:, 2])])
        gap = np.linalg.norm(hopf(a)-hopf(b), axis=1)
        le(gap, math.sqrt(2/n)+2*math.pi/n)
        counts["hopf_cells"] += len(a)


def rational():
    for d, t0 in product(range(2, 15), (2, 3, 7, 20)):
        q = [Fr((j+1)*(j+2), 2) for j in range(d)]
        p = [x/sum(q) for x in q]
        u = [Fr(2*j+1, d*d) for j in range(d)]
        w = [Fr(j % 4, 3) for j in range(d)]
        t = Fr(1, t0)
        clip = [min(Fr(1), t*t*v/r) for v, r in zip(p, u)]
        score = sum(x*y*z for x, y, z in zip(p, w, clip))
        assert sum(x*y*y for x, y in zip(u, clip)) <= t*t
        assert score >= sum(x*y for x, y, v in zip(p, w, u) if x*t*t >= v)
        for b in range(12):
            assert score <= t*t*b + sum(x*y for x, y, v in zip(p, w, u) if x > b*v)
            counts["exact_marked"] += 1
    for m in range(1, 81):
        assert sum(Fr(1, j*(j+1)) for j in range(1, m+1)) == 1-Fr(1, m+1)
        counts["exact_fee"] += 1
    # An actual active band in the rank test, using grouped multiplicities.
    for j, b in product(range(1, 23), range(5, 11)):
        t2 = Fr(1, 4**b)
        d = Fr(1, 2)
        z = Fr(3, 2**(j+1))  # squared singular value in band j
        r = (1/(z*t2)).__ceil__()
        assert 2**(j-1)*d*d <= 16*t2*j*(j+1)*r
        assert 1 <= r*z*t2 < 2
        counts["exact_bands"] += 1


def exact_stops():
    # Weighted lower envelope on every ordered subinterval, including i=j.
    for m in (2, 3, 4, 5):
        for case in range(7):
            rows = list(product(range(2), repeat=m+1))
            weights = [math.prod(1+(7*i+case+4*a+5*b+3*a*b) % 11
                                 for i, (a, b) in enumerate(zip(x, x[1:]))) for x in rows]
            p = [Fr(k, sum(weights)) for k in weights]
            h = [Fr((1+case+2*x[0]+4*x[-1]+5*x[0]*x[-1]) % 9, 8) for x in rows]
            preds = []
            for i in range(m+1):
                for j in range(i, m+1):
                    u, v = Counter(), Counter()
                    for x, y, z in zip(rows, p, h):
                        u[x[i], x[j]] += y*z
                        v[x[i], x[j]] += y
                    f = [u[x[i], x[j]]/v[x[i], x[j]] for x in rows]
                    preds.append(f)
                    assert sum(y*z for y, z in zip(p, f)) == sum(y*z for y, z in zip(p, h))
                    counts["exact_cut_predictions"] += 1
            for a in sorted(set(map(min, zip(*preds)))):
                bad = sum(y*z for y, z, val in zip(p, h, zip(*preds)) if min(val) <= a)
                assert bad*bad <= 2*a
                counts["exact_double_stops"] += 1


def rational_inertia():
    # Exact diagonal pivots and pure off-diagonal 2 by 2 pivots. Zero roots do not count.
    def negative(M):
        nneg = 0
        while M:
            n = len(M)
            d = next((i for i in range(n) if M[i][i]), None)
            if d is not None:
                x = M[d][d]
                nneg += int(x < 0)
                ids = [i for i in range(n) if i != d]
                M = [[M[i][j]-M[i][d]*M[d][j]/x for j in ids] for i in ids]
                continue
            pair = next(((i, j) for i, j in combinations(range(n), 2) if M[i][j]), None)
            if pair is None:
                break
            a, b = pair
            nneg += 1
            ids = [i for i in range(n) if i not in pair]
            M = [[M[i][j]-(M[i][a]*M[b][j]+M[i][b]*M[a][j])/M[a][b]
                  for j in ids] for i in ids]
        return nneg
    for m in range(1, 6):
        for v in (Fr(1, 3), Fr(1, 2), Fr(3, 4)):
            for t in (Fr(0), v**m/2, v**m, (1+v**m)/2, Fr(1), Fr(2)):
                d = 2*(2*m+1)
                M = [[Fr(0) for j in range(d)] for i in range(d)]
                for b in range(2):
                    M[b][b] = -Fr(1, 2)
                    M[2*m+b][2*m+b] = t*t/2
                for i in range(m):
                    for b in range(2):
                        j = 2*(m+1+i)+b
                        M[2*i+b][j] = M[j][2*i+b] = Fr(1, 2)
                        for c in range(2):
                            k = 2*(i+1)+c
                            M[k][j] = M[j][k] = -((1-v)/4+(v/2 if b == c else 0))
                assert negative(M) == 2*m + (1 > t) + (v**m > t)
                counts["exact_saddle_ties"] += int(t in (Fr(1), v**m))
                counts["exact_saddles"] += 1


def contrasts():
    for N in (3, 5, 8, 11):
        M = N*N
        Pi = np.full((M, M), 1./M)
        def inter(groups, power):
            table = (groups[:, None] == groups[None, :]).astype(float)
            g = table/table.sum(1, keepdims=True)
            a = (1-1/N)**power
            b = M**(-2*power)
            return Pi*(1-a) + (a-b)*g + b*np.eye(M)
        equal = np.arange(M) % N
        rare = np.minimum(np.arange(M), N-1)
        for m in (2, 4, 7):
            A = inter(equal, 1./m)
            B = inter(rare, 1./m)
            for j in range(1, m+1):
                x, y = (np.linalg.matrix_power(z, j) for z in (A, B))
                close(sv(x), sv(y))
                counts["same_spectra"] += 1
            for C in (x, y):
                close(C.sum(0), 1.)
                close(C.sum(1), 1.)
            le(x[x*M >= N-1].sum()/M, 1.)
            le(1-1/N, x[x*M >= N-1-1.e-10].sum()/M)
            le(y[y*M > 2].sum()/M, 1/N)
    for d in (2, 3, 4):
        for q in (3, 4, 5):
            hidden = np.array(list(product(range(q), repeat=d)))
            det = np.eye(q)[hidden].reshape(len(hidden), -1)
            noise = 1./(2*d)
            arm = ((1-noise)*det+noise/q)/d
            pair = arm.T @ arm/len(hidden)
            score = pair*(q*d)**2
            close(pair[score > 1+1.e-8].sum(), ((1-noise)**2+(2*noise-noise**2)/q)/d)
            for _ in range(8):
                l, r = [rng.uniform(.93, 1., size=arm.shape) for _ in range(2)]
                cost = np.sum(arm*(2-l-r))/len(hidden)
                kept = (l*arm).T @ (r*arm)/len(hidden)
                le(((1-noise)**2-cost)/d, np.trace(kept))
                le(q*d*np.trace(kept)**2, np.sum(kept**2)*(q*d)**2)
                counts["local_deletions"] += 1
    for n in (10, 50, 100, 1000, 4000):
        rho = n**(-.25)
        for m in (3, 5, 10):
            one = np.array([[1+rho**(1/m), 1-rho**(1/m)],
                            [1-rho**(1/m), 1+rho**(1/m)]])/2
            close(sv(np.linalg.matrix_power(one, m)), [1., rho])
            value = np.log([1+rho, 1-rho])
            prob = np.array([1+rho, 1-rho])/2
            mean = prob @ value
            le(.5*rho*rho, mean)
            le(prob @ (value-mean)**2, 4*rho*rho)
            counts["weak_modes"] += 1


def laplace_energy(x):
    # 2 log cosh(x), including the small-x limit.
    return 2*(np.logaddexp(x, -x)-math.log(2.))


def canonical_from_precision(A, ia, ib):
    # Direct inversion of the full quadratic action, then whitening the covariance.
    V = np.linalg.inv(A)
    L = np.linalg.cholesky(V[np.ix_(ia, ia)])
    R = np.linalg.cholesky(V[np.ix_(ib, ib)])
    G = np.linalg.solve(L, V[np.ix_(ia, ib)]) @ np.linalg.inv(R.T)
    return sv(G)


def gauss():
    for k in (2, 3, 4, 6):
        n, period = 2*k, 4*k
        time = np.roll(np.eye(period), -1, axis=0)-np.eye(period)
        X = np.diff(np.eye(n+1), axis=0)[:, 1:-1]
        for py, pz in ((0, 0), (0, 1), (1, 0), (2, 3), (k, k)):
            mu2 = 4*(np.sin(np.pi*py/(8*k))**2 + np.sin(np.pi*pz/(32*k))**2)
            for pol in ((0, 1) if mu2 else (0,)):
                # Real action on all times with the two walls prescribed.
                if pol == 0:
                    m = n-1
                    A = np.kron(time.T @ time, np.eye(m)) + np.kron(
                        np.eye(period), mu2*np.eye(m)+X.T @ X)
                else:
                    m = n
                    curl = np.hstack((np.kron(time, np.eye(m)), -np.kron(np.eye(period), X)))
                    A = np.eye(curl.shape[1])+curl.T @ curl/mu2
                s = canonical_from_precision(A, np.arange(m), n*m+np.arange(m))
                j = np.arange(1-pol, n)
                theta = 2*np.arcsinh(.5*np.sqrt(mu2+4*np.sin(np.pi*j/(2*n))**2))
                close(s, 1/np.cosh(n*theta), 2.e-8)
                close(laplace_energy(n*theta), -2*np.log(s), 2.e-6)
                counts["double_wall_gaussian_modes"] += m
            if mu2 > 0:
                # Antisymmetric t modes of the one-row test do not meet the pin.
                n1 = 2*k
                length = 4*k
                space = np.roll(np.eye(length), -1, axis=0)-np.eye(length)
                M = np.kron(space.T @ space, np.eye(period))+np.kron(
                    np.eye(length), mu2*np.eye(period)+time.T @ time)
                free = np.ones(length*period, dtype=bool)
                free[np.arange(1, n1)*period] = False
                cov = np.linalg.inv(M[np.ix_(free, free)])
                for j in range(1, period//2):
                    basis = np.sin(2*np.pi*np.arange(period)*j/period)
                    l = np.zeros(length*period)
                    r = np.zeros(length*period)
                    l[:period] = basis
                    r[n1*period:(n1+1)*period] = basis
                    U = np.stack((l[free], r[free]))
                    C = U @ cov @ U.T
                    psi = 2*math.asinh(.5*math.sqrt(mu2+4*math.sin(math.pi*j/period)**2))
                    close(C[0, 1]/math.sqrt(C[0, 0]*C[1, 1]), 1/math.cosh(n1*psi))
                    counts["one_row_sines"] += 1
        G = time.T @ time
        fixed = np.delete(np.arange(period), k)
        bridge = np.linalg.inv(G[np.ix_(fixed, fixed)])
        close(bridge[0, n-1]/math.sqrt(bridge[0, 0]*bridge[n-1, n-1]), 1./3)
        counts["bridge_anchors"] += 1


def spectrum_density():
    # Actual finite-lattice sum, grouping the transverse real slots by integer distance.
    coeff = 8*math.pi**2/15
    out = []
    for k, alpha in ((5, .6), (9, .42), (16, .28), (26, .2), (44, .14)):
        def modes(length):
            m = np.arange(length//2+1)
            return 4*np.sin(np.pi*m/length)**2, np.where((m == 0) | (2*m == length), 1, 2)
        y, wy = modes(8*k)
        z, wz = modes(32*k)
        a = y[:, None]+z[None, :]
        w = wy[:, None]*wz[None, :]
        total = 0.
        for j in range(2*k):
            norm2 = a+4*np.sin(np.pi*j/(4*k))**2
            weight = w*(6 if j else 3)
            if not j:
                weight[0, 0] = 0
                norm2[0, 0] = 1
            xi = 4*k*np.arcsinh(.5*np.sqrt(norm2))
            b = laplace_energy(xi)
            assert b.min() > 0.
            total -= (weight*np.log(-np.expm1(-alpha*b))).sum()
            counts["finite_real_modes"] += int(weight.sum())
        out.append(alpha**3*total)
    assert all(x > y for x, y in zip(out, out[1:]))
    # Independent continuum shell sum. Only integer convolution is used to count
    # multiplicities. The transformed frequencies are rounded and verified.
    cont = []
    for a in (.5, .25, .125, .0625):
        radius = math.ceil(26*4/(a*np.pi))
        n = 1 << (3*radius*radius).bit_length()
        def spectrum(step, include_zero):
            vals = np.arange(0 if include_zero else step, radius+1, step)
            coef0 = (1+(vals > 0)) if include_zero else np.ones_like(vals)
            return np.fft.rfft(np.bincount(vals**2, coef0, minlength=n))
        y, z = spectrum(4, True), spectrum(1, True)
        J = 6*spectrum(8, False) + 3
        a0 = np.fft.irfft(y*z*J)
        close(a0, np.rint(a0), 1.e-7)
        r2 = np.arange(1, radius**2+1)
        energy = laplace_energy(np.pi*np.sqrt(r2)/8)
        w = np.rint(a0[r2])
        cont.append(-a**3 * np.dot(w, np.log(-np.expm1(-a*energy))))
    assert all(x > y for x, y in zip(cont, cont[1:]))
    assert coeff < cont[-1] < 1.15*coeff and coeff < out[-1] < 1.5*coeff
    print("Gaussian scaled log partitions (lattice)", [round(x, 6) for x in out])
    print("Gaussian scaled log partitions (continuum, truncated)",
          [round(x, 6) for x in cont], "limit", round(coeff, 6))


def controls():
    for j in range(8, 61):
        # Compact heat rotor with N inverse images, on the small-increment event.
        N, k = j, j**4
        for d in (-.25, -.13, 0., .18, .25):
            modes = np.arange(-3*N, 3*N+1)
            z = norm(np.exp(-N*N*((modes+d)**2-d*d)/4.))
            rem = z[modes != 0].sum()
            rho = math.exp(-N*N/8)
            le(rem, 2*rho/(1-rho))
            h = np.bincount(modes % N, z, minlength=N)
            le(1-2*rem, np.min(abs(np.fft.fft(h))))
            if j >= 12:
                le(.9, 1-2*(2*k)*rem)
            counts["compact_slots"] += 1
    for k in (20, 50, 100, 250, 500):
        d = 1/k
        def photon(x):
            return 2*math.asinh(math.sin(math.pi*d/x))/d
        le(abs(photon(1.)-2*math.pi), 25*d*d)
        le(photon(k), 2*math.pi/k)
        le(4*math.sin(math.pi/k)**2, 1/math.log(k))
        close(8*math.sin(math.pi/4)**2, 4.)
        for u in (2., 5., 10.):
            a, b = rng.random(2)
            close(math.exp(-u*(b/u)), math.exp(-b))
            close((a+b)*(u*u*a+b)-(a*u+b)**2, a*b*(u-1)**2)
            le(1./(2*u), 1./u)
            counts["physical_scales"] += 1


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    if not __debug__:
        raise SystemExit("checks require standard Python assertions")
    rings()
    cut_grid()
    geometry()
    polynomials()
    rational()
    exact_stops()
    rational_inertia()
    contrasts()
    gauss()
    spectrum_density()
    controls()
    for name, val in sorted(counts.items()):
        print(name, val)
    if sys.argv[1:]:
        audit()
