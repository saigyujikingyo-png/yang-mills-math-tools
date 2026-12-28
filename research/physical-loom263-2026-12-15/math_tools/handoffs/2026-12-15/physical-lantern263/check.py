"""Offline finite checks for LTN. No Wilson data are sampled."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Lantern263\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Lantern263\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(results) == 45 and sorted(x for x, _ in results) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in results)
    return len(results)


def close(a, b, tol=1e-10):
    x, y = np.asarray(a), np.asarray(b)
    assert np.max(np.abs(x - y)) <= tol * max(1., np.max(np.abs(x)), np.max(np.abs(y)))


def binnings():
    rng = np.random.default_rng(1743263)
    checks = nontrivial = 0
    for n in (16, 50, 67):
        for m in range(1, 7):
            for delta in (0.02, 0.5, 1.2, 2.0):
                for _ in range(5):
                    a = rng.normal(size=(n, 2, m))
                    a[0] = 0
                    a[2::3] = 2.5 * a[1:-1:3][:len(a[2::3])]
                    a = a[:, 0] + 1j * a[:, 1]
                    a /= np.linalg.norm(a, axis=0)
                    w = np.linalg.norm(a, axis=1)
                    t = a[1:] / w[1:, None]
                    cells = np.floor(np.column_stack([t.real, t.imag])
                                     * math.sqrt(2*m) / delta).astype(int)
                    _, bins = np.unique(cells, axis=0, return_inverse=True)
                    u = np.zeros((n, 1+max(bins)))
                    u[np.arange(1, n), bins] = w[1:]
                    u /= np.linalg.norm(u, axis=0)
                    h = u @ u.T
                    assert np.min(h) >= 0
                    close(h, h.T)
                    close(h@h, h)
                    assert np.linalg.norm(a - h @ a)**2 <= m*delta**2 + 1e-11
                    nontrivial += u.shape[1] < n-1
                    checks += 1
    return checks, nontrivial


def graph_classes(W):
    n = len(W)
    # Positive diagonal precisely on the active rows.
    active = [i for i in range(n) if W[i, i]]
    assert all(W[i, i] or not W[i].any() for i in range(n))
    todo = set(active)
    relation = np.zeros_like(W, dtype=bool)
    while todo:
        start = todo.pop()
        group = {start}
        boundary = [start]
        while boundary:
            i = boundary.pop()
            for j in list(todo):
                if W[i, j] > 0:
                    group.add(j)
                    todo.remove(j)
                    boundary.append(j)
        relation[np.ix_(sorted(group), sorted(group))] = True
    return relation


def graph_trials():
    cases = free = tests = indirect = 0
    for n in range(2, 7):
        for r in range(n//2+1):
            # One permutation for each involution cycle type.
            tau = tuple(i^1 if i < 2*r else i for i in range(n))
            for a in range(1, 1 << n):
                I = [i for i in range(n) if a >> i & 1]
                if sorted(tau[i] for i in I) != I:
                    continue
                edges = [(i, j) for i, j in combinations(I, 2)
                         if (i, j) <= tuple(sorted((tau[i], tau[j])))]
                for mask in range(1 << len(edges)):
                    W = np.zeros((n, n), dtype=np.int64)
                    W[I, I] = n
                    for t, (i, j) in enumerate(edges):
                        if mask >> t & 1:
                            W[i, j] = W[j, i] = W[tau[i], tau[j]] = W[tau[j], tau[i]] = 1
                    # Strict diagonal dominance on active rows, so PSD.
                    rel = graph_classes(W)
                    D = np.linalg.matrix_power(W, n)
                    assert np.array_equal(D > 0, rel)
                    u = (np.arange(n), tau)
                    condition = D[u].sum() == 0
                    assert condition == (not rel[u].any())
                    indirect += W[u].sum() == 0 and not condition
                    free += condition
                    cases += 1
                    # A only needs to be zero on each active component square.
                    # Matrix words supported on rel may be asymmetric or signed.
                    z = np.arange(n*n, dtype=np.int64).reshape(n, n)
                    A = (~rel)*(1+z%5)
                    assert np.trace(A@D) == 0
                    P = W.copy()
                    for B in [rel*((z % 7)-2), rel*((z.T % 4)+1), W]:
                        P = B @ P
                        assert not P[~rel].any() and np.trace(A@P) == 0
                        tests += 1
    assert indirect
    return cases, int(free), tests, int(indirect)


def parts(n):
    if n == 1:
        yield (0,)
    else:
        for t in parts(n-1):
            for x in range(max(t)+2):
                yield t+(x,)


def cut(A):
    return tuple(i for i in range(len(A)) if A[i] != A[i-1])


def span(bits):
    S = {0}
    for x in bits:
        S |= {i ^ x for i in S}
    return sorted(S)


def dot(x, y):
    return (int(x) & int(y)).bit_count() & 1


def partition_trials():
    # Positive projections are averages over subgroups of a Boolean group.
    # The auxiliary coordinate w chooses the subgroup before compression.
    rng = np.random.default_rng(204263)
    masks = packets = checks = pairings = 0
    for rank in (2, 3):
        d = 1 << rank
        H = np.array([[1-2*dot(i, j) for j in range(d)]
                      for i in range(d)], dtype=np.int64)
        assert np.array_equal(H@H, d*np.eye(d))
        x = np.arange(d)
        move = x[:, None]^x[None, :]
        for n in range(2, 6):
            sets = sorted({cut(A) for A in parts(n) if max(A)})
            for rep in range(10):
                E = rng.integers(0, d//2 if rep%2 else d, size=(3, n))
                families = {}
                t = {}
                for j in sets:
                    projections, active = [], []
                    for line in E:
                        G = span(line[list(j)])
                        P = np.isin(move, G).astype(float)/len(G)
                        a = np.array([int(all(dot(i, y) == 0 for y in G)) for i in x])
                        close(P, (H * a) @ H / d)
                        projections.append(P)
                        active.append(a)
                    families[j] = np.array(projections)
                    t[j] = np.array(active)
                for j in sets:
                    for l in sets:
                        # Pointwise bound works for any mask, without invariance
                        # of the mask. Only scalar-in-x masks are needed below.
                        common = tuple(sorted(set(j) | set(l)))
                        r = np.array(families[j])
                        s = np.array(families[l])
                        close(r@s, families[common])
                        f = rng.random((3, d))
                        F0 = (r * f[:, None]) @ s
                        assert np.min(F0) >= 0 and np.max(F0 - families[common]) < 1e-12
                        masks += len(E)
                w = np.concatenate([t[j] for j in sets])
                total = w.sum(axis=0)
                M = (H * total) @ H
                assert np.min(M) >= 0
                D = np.linalg.matrix_power(M.astype(object), d)
                assert np.array_equal(D > 0, graph_classes(M))
                for h in range(1, d):
                    sign = H[h]
                    bias = sum(int(D[i, i^h]) for i in range(d))
                    assert bias == sum(int(s) * (d*int(v))**d for s, v in zip(sign, total))
                    coarse = defaultdict(int)
                    fine = defaultdict(int)
                    for i in x:
                        if total[i]:
                            coarse[tuple(t[j][:, i].sum() for j in sets)] += int(sign[i])
                            fine[tuple(w[:, i])] += int(sign[i])
                    assert (bias == 0) == (not any(coarse.values()))
                    assert (bias == 0) == (not any(fine.values()))
                    packets += len(fine)
                    checks += 1
                    if bias:
                        continue
                    # One common sign field acting on every visible vector.
                    u = next(i for i in range(d)
                             if dot(i, h) and not any(dot(i, y) for y in E.ravel()))
                    for i in x[total > 0]:
                        j = int(i)^u
                        assert sign[j] == -sign[i] and np.array_equal(w[:, i], w[:, j])
                        assert np.array_equal(H[u]*H[i], H[j])
                        pairings += 1
    return masks, checks, packets, pairings


def projective(p):
    # Projective matrices with the first nonzero coefficient normalized to one.
    D = p*(p*p-1)
    g = next(t for t in range(2, p)
             if len({pow(t, b, p) for b in range(p-1)}) == p-1)
    logr = {pow(g, b, p): b for b in range(p-1)}
    perm, ratios = [], []
    for t in range(4):
        for suffix in product(range(p), repeat=3-t):
            a, b, c, d = (0,)*t + (1,) + suffix
            det = (a*d - b*c) % p
            if not det:
                continue
            img, fixed = [], []
            for x in range(p+1):
                y, z = (a*x+b, c*x+d) if x < p else (a, c)
                val = y*pow(z, -1, p) % p if z % p else p
                img.append(val)
                if val == x:
                    lam = z if x < p else y
                    fixed.append(logr[lam*lam*pow(det, -1, p) % p])
            assert sorted(img) == list(range(p+1))
            perm.append(img)
            ratios.append(fixed)
    assert len(perm) == D and len({tuple(q[:3]) for q in perm}) == D
    return np.array(perm), ratios


def characters():
    groups = matrices = torsion = op_count = words = 0
    for p in (3, 5, 7, 11, 13, 17, 19):
        P, ratios = projective(p)
        D = len(P)
        groups += 1
        matrices += D
        chi = np.array([len(j)-1 for j in ratios], dtype=np.int64)
        assert np.array_equal(chi, (P == np.arange(p+1)).sum(axis=1)-1)
        assert np.count_nonzero(chi == p) == 1
        assert np.count_nonzero(chi == 0) == p*p-1
        assert not set(chi) - {-1, 0, 1, p}
        assert int(chi@chi) == D and int(chi.sum()) == 0
        f = np.where(chi > 0, 1, -1)
        assert F(int(chi@f), D) == F(p, p+1)
        assert F(int((chi-f)@(chi-f)), D) == F(2, p+1)
        # Exact Fourier coefficients of f-chi. The only nonzero frequency
        # count is at eigenvalue ratio one.
        cnt = np.zeros(p-1, dtype=np.int64)
        for u, row in enumerate(ratios):
            for l in row:
                cnt[l] += f[u]-chi[u]
        assert not cnt[1:].any() and F(int(cnt[0]), D) == F(-2, p)
        m = (p-3)//2
        if m:
            C = np.zeros((D, p-1), dtype=int)
            for i, row in enumerate(ratios):
                for a in row:
                    C[i, a] += 1
            angles = 2j*np.pi*np.outer(np.arange(p-1), np.arange(1, m+1))/(p-1)
            psi = C@np.exp(angles)
            close(psi.conj().T@psi/D, np.eye(m))
            close(psi.conj().T@chi/D, 0)
            close(psi.conj().T@f/D, -2/p)
            torsion += m
        if p <= 7:
            K = (P[:, None, :] == P[None, :, :]).sum(axis=2)-1
            assert np.array_equal(K@K, (D//p)*K)
            assert int(np.trace(K)) == p*p*(D//p)
            op_count += K.size
        if p <= 5:
            lookup = {tuple(row): i for i, row in enumerate(P)}
            M = np.array([[lookup[tuple(q[r])] for r in P] for q in P])
            V = M[M[:, :, None], np.arange(D)]
            assert np.array_equal(V, M[np.arange(D)[:, None, None], M[None, :, :]])
            # Exact three-arm test on the group variables. The independent
            # local centre bits cancel in these scalar products.
            N = f[V]
            assert np.all(N*N == 1)
            if m:
                close(np.vdot(psi[V, 0], N)/(D**3), -2/p)
            words += V.size
    return groups, matrices, torsion, op_count, words


def signed_affine(m):
    n = 1 << (2*m)
    q = 1 << m
    x = np.arange(n, dtype=np.int64)
    low = q-1

    def symp(i, j):
        return dot(i >> m, j & low) ^ dot(i & low, j >> m)

    J = np.array([[1 - 2*symp(i, j) for j in range(n)] for i in range(n)],
                 dtype=np.int64)
    assert np.array_equal(J@J, n*np.eye(n)) and np.trace(J) == n
    # Generate the linear subgroup by elementary symplectic transvections.
    trans = np.array([[i ^ (v if symp(i, v) else 0) for i in range(n)]
                      for v in range(1, n)])
    seen = {tuple(x)}
    pending = [x]
    while pending:
        h = pending.pop()
        for w in trans[:, h]:
            a = tuple(w)
            if a not in seen:
                pending.append(w)
                seen.add(a)
    assert len(seen) == {1: 6, 2: 720}[m]
    assert {h[1] for h in seen} == set(range(1, n))
    A = np.array(sorted(seen), dtype=np.int64)
    assert np.all(J[A[:, :, None], A[:, None, :]] == J)
    g = (A[:, None, :] ^ x[None, :, None]).reshape(-1, n)
    sign = J[x[None, :, None], A[:, None, :]].reshape(-1, n)
    S = sign[:, :, None]*sign[:, None, :]
    assert np.array_equal(J[g[:, :, None], g[:, None, :]], S*J)
    g = np.concatenate([g, g])
    sign = np.concatenate([sign, -sign])
    fixed = g == x
    f = fixed.sum(axis=1)
    h = (fixed*sign).sum(axis=1)
    assert np.array_equal(np.abs(h), f)
    d = len(f)
    v = (J[x, g]*sign).sum(axis=1)
    assert not np.any(v % q)
    v //= q
    assert not np.any((h+v) % 2)
    chars = np.column_stack([np.ones(d, dtype=np.int64), f-1, (h+v)//2, (h-v)//2])
    assert np.array_equal(chars.T@chars, d*np.eye(4))
    id_row = int(np.where((f == n) & (h == n))[0][0])
    assert tuple(chars[id_row]) == (1, n-1, (n+q)//2, (n-q)//2)
    Y = np.column_stack([(f+h)//2, (f-h)//2])
    assert np.min(Y) == 0 and np.array_equal(Y.T@Y, d*np.eye(2))
    assert np.array_equal(Y.sum(axis=0)*2, [d, d])
    # Orthogonal character summands give the exact contractions, including
    # the one-dimensional summand that survives a fixed rank cutoff.
    assert np.array_equal(Y.T@chars[:, 0]*2, np.array([d, d]))
    return g, sign, f, h, chars


def paired_step(g, sign, i, j):
    n = g.shape[1]
    left = g[i]
    right = g[j]
    v = ((left[:, None]*n+right[None, :])*2).ravel()
    parity = ((1-sign[i, :, None]*sign[j, None, :])//2).ravel()
    return np.column_stack([v+parity, v+1-parity]).ravel()


def affine_trials():
    total = pairs = frame = orbits = 0
    rng = np.random.default_rng(2026263)
    for m in (1, 2):
        g, sign, f, h, chars = signed_affine(m)
        D, n = g.shape
        total += D
        R = 2*n*n
        if m == 1:
            Q = np.zeros((R*R, R*R), dtype=np.int64)
            columns = np.arange(R*R)
            inputs = product(range(D), repeat=2)
        else:
            inputs = rng.integers(0, D, (1800, 2))
        for i, j in inputs:
            w = paired_step(g, sign, i, j)
            assert np.array_equal(np.sort(w), np.arange(R))
            expected = f[i]*f[j] + h[i]*h[j]
            assert np.count_nonzero(w == np.arange(R)) == expected
            row = np.concatenate([np.outer(chars[i, a:a+2], chars[j, a:a+2]).ravel()
                                  for a in (0, 2)])
            assert row.sum() == expected
            pairs += 1
            if m == 1:
                # Unscaled ordinary time step E(L tensor L).
                rows = (w[:, None]*R + w[None, :]).ravel()
                Q[rows, columns] += 1
        if m == 1:
            assert np.array_equal(Q, Q.T)
            assert np.trace(Q) == 8*D*D
            # Every orbit block has one constant column. Check all columns
            # to avoid relying on a floating-point eigensolver.
            todo = set(range(R*R))
            while todo:
                i = min(todo)
                C = np.flatnonzero(Q[:, i])
                assert set(C) <= todo and i in C
                assert np.all(Q[:, C] == Q[:, i:i+1])
                assert np.all(len(C)*Q[C, i] == D*D)
                todo -= set(C)
                orbits += 1
            assert orbits == 8
            # Build the structures of four matrix-coefficient spaces using
            # the two projections on each representation. Counting-measure
            # convolution is (D / dim) times the orthogonal projector.
            J = np.array([[1-2*(dot(i >> m, j & 1) ^ dot(i & 1, j >> m))
                           for j in range(n)] for i in range(n)], dtype=int)
            E = np.eye(n)
            reps = E[g]
            for U, mask, dim in ((reps, np.ones_like(E)/n, 1),
                                 (reps, E-np.ones_like(E)/n, n-1),
                                 (reps*sign[..., None], (E+J/2)/2, 3),
                                 (reps*sign[..., None], (E-J/2)/2, 1)):
                coeff = (U@mask).reshape(D, -1)
                kern = coeff @ coeff.T
                close(kern@kern, (D/dim)*kern)
                close(np.trace(kern), D*dim)
                frame += kern.size
        # Four channels per wall give eight orthogonal channels on two walls.
        assert F(1, 2)*F(1, 2)**2 == F(1, 8)
    return total, pairs, frame, orbits


def separated():
    full = total = sharp = 0
    for sizes in ((2, 2), (2, 3), (3, 3), (2, 2, 2), (2, 2, 3)):
        cells = list(product(*(range(i) for i in sizes)))
        eq = np.array([[int(j == x[i]) for i, n in enumerate(sizes) for j in range(n)]
                       for x in cells])
        for bits in range(1, 1 << len(cells)):
            V = eq[[i for i in range(len(cells)) if bits >> i & 1]]
            if not V.sum(axis=0).all():
                continue
            A = len(V)*V - V.sum(axis=0)
            rank = np.linalg.matrix_rank(A.T@A)
            need = sum(i-1 for i in sizes)
            total += 1
            full += rank == need
            sharp += rank == need and len(V) == rank+1
            assert rank <= min(len(V)-1, need)
            if len(sizes) == 2:
                G = graph_classes(V.T@V)
                assert (rank == need) == G.all()
    # The first derivative of every real off-diagonal covariance vanishes
    # by construction. This tests the finite estimate, not the analytic bridge.
    rng = np.random.default_rng(15263)
    estimates = 0
    for n in range(2, 13):
        for _ in range(5):
            energy = rng.uniform(.5, 7., size=n+2)
            Z = np.linalg.qr(rng.normal(size=(n+2, n)))[0]
            v = Z/np.sqrt(energy[:, None])
            G = v.T@v
            for t in (0.0001, 0.001, .01, .1):
                L = v.T@((-np.expm1(-t*energy))[:, None]*v)
                err = .5*energy.max()*t*t
                assert np.max(np.abs(L-np.diag(np.diag(L)))) <= err+1e-13
                R = -math.expm1(-energy.min()*t)*np.diag(np.diag(G))
                assert np.linalg.eigvalsh(G-L).min() >= -1e-12
                assert np.linalg.eigvalsh(L-R).min() >= -(n-1)*err-1e-12
                estimates += 1
    return total, int(full), int(sharp), estimates


def angular():
    windows = bounds = 0
    for M in range(1, 31):
        n = 2*M
        for ell in (.2, .5, 1., 1.8, 2.):
            nodes = np.exp(.5j*np.pi*np.linspace(2-ell/2, 2+ell/2, n+1))
            chords = np.abs(nodes[:, None]-nodes[None, :])
            assert np.min(chords - np.abs(np.subtract.outer(np.arange(n+1), np.arange(n+1)))
                          *ell/n) >= -1e-13
            # Product form of the Lagrange extrapolation weights at one.
            w = np.abs(1-nodes)
            coeff = np.prod(w)/w/np.prod(chords+np.eye(n+1), axis=1)
            assert coeff.sum() <= (4*math.e/ell)**n
            windows += 1
        for m in [F(i, 11) for i in range(1, 12)]:
            C = F(5, 4)
            eta = F(1, 10)
            c2 = F(1, 2)
            T = F(9)**(2*M)
            t = eta*m/T
            # At equality in the pre-optimization estimate the required
            # tail is smallest. All terms are rational.
            b = (c2*t*m - T*C*t*t)/(T+c2*t)
            assert b >= eta*c2*m*m/(4*T*T)
            bounds += 1
    return windows, bounds

def collective_dependence():
    all_tables = dependent = pairwise_only = cs = 0
    for flat in product(range(3), repeat=8):
        n = sum(flat)
        if not n:
            continue
        table = np.array(flat, dtype=np.int64).reshape(2, 2, 2)
        rates = [table.sum(axis=tuple(i for i in range(3) if i != j)) for j in range(3)]
        prod = np.einsum('i,j,k->ijk', *rates)
        joint = np.array_equal(prod, n*n*table)
        all_tables += 1
        local, paired = True, True
        for j in range(3):
            A = np.moveaxis(table, j, 0).reshape(2, -1)
            B = A.sum(axis=0)
            cov = n*A - np.outer(rates[j], B)
            # One band can be long. Testing the other two against their
            # full complements must suffice, including pairwise-only cases.
            if j < 2:
                local = local and not cov.any()
            assert np.all(cov**2 <= np.outer(rates[j]*(n-rates[j]), B*(n-B)))
            cs += cov.size
            u, v = [i for i in range(3) if i != j]
            paired = paired and np.array_equal(n*table.sum(axis=j), np.outer(rates[u], rates[v]))
        assert joint == local
        dependent += not joint
        pairwise_only += paired and not joint
    assert pairwise_only
    return all_tables, dependent, pairwise_only, cs

def reduced_visibility():
    rng = np.random.default_rng(319263)
    count = 0
    for n, m in product(range(2, 9), range(2, 8)):
        for _ in range(6):
            H = rng.normal(size=(n, m)) + 1j*rng.normal(size=(n, m))
            H /= np.linalg.norm(H)
            U = np.linalg.qr(rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))[0]
            V = U[:, :rng.integers(1, n)]
            PH = V @ (V.conj().T @ H)
            a = np.linalg.norm(PH)**2
            diff = PH.conj().T@PH - a*H.conj().T@H
            d, R = np.linalg.eigh(diff)
            K = (R*np.sign(d))@R.conj().T
            delta = np.abs(d).sum()
            close(np.vdot(PH-a*H, H@K), delta)
            assert delta**2 <= a*(1-a)+1e-11
            assert np.abs(np.diag(diff)).sum() <= delta+1e-11
            count += 1
    return count

def mixed_difference():
    trials = 0
    for s, t in combinations(map(F, range(1, 12)), 2):
        for x, y in combinations(map(F, range(1, 12)), 2):
            # Difference of independent logarithmic rates has zero mixed
            # difference. The log(4) coefficient on the other side cannot.
            v = 1/(s*x) - 1/(s*y) - 1/(t*x) + 1/(t*y)
            assert v == (1/s - 1/t)*(1/x - 1/y) and v
            trials += 1
    return trials

def two_columns():
    # All rational nonnegative circulant compressions on a grid, with and
    # without support filtering. Here both analytic germs are constant.
    grid = [(F(i, 8), F(j, 8)) for i in range(9) for j in range(9-i)]
    nonempty = zero = 0
    for (s, t), (a, b) in product(grid[1:], grid):
        mask = (0, 1) if abs(s+t) == abs(s-t) else (0,)
        z = (a+b, a-b)
        val = sum(z[j] for j in mask)
        assert val == (2*a if mask == (0, 1) else a+b)
        nonempty += 1
        zero += val == 0
    H = np.array([[1, 1], [1, -1]], dtype=int)
    M = H@np.diag([1, 0])@H.T
    assert np.array_equal(M, np.ones((2, 2))) and int((M@M)[0, 1]) == 2
    # Exact product lower bound for every integral p in range, primality
    # is needed only in the group construction.
    for p in range(6, 2001):
        assert F((p-3)**3, 2*p*p) >= F(p, 16)
    return nonempty, zero, 1995


if __name__ == "__main__":
    for fun in (binnings, graph_trials, partition_trials, characters, two_columns, affine_trials, mixed_difference, separated, angular, collective_dependence, reduced_visibility):
        print("LTN", fun.__name__, fun(), flush=True)
    if "--lean" in sys.argv:
        print("LTN lean", lean(), flush=True)
