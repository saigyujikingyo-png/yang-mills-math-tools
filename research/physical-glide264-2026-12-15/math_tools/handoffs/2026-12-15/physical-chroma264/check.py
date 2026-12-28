"""Offline finite tests for CHM. No Wilson samples or network calls."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import os
from math import comb, factorial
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
    results = re.findall(r"'Chroma264\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Chroma264\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(results) == 65 and sorted(x for x, _ in results) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in results)
    return len(results)


def close(a, b, tol=3.e-10):
    x, y = np.asarray(a), np.asarray(b)
    assert np.max(np.abs(x-y)) <= tol * max(1., np.max(np.abs(x)), np.max(np.abs(y)))


def gram_laws():
    rng = np.random.default_rng(26403)
    total = fibres = vanished = real_fibres = 0
    for n, k, rep in product(range(2, 7), range(1, 5), range(8)):
        # Three values of the shared boundary lines. The two arms use
        # counting measure. Covariance features can be complex.
        s = 3
        L = rng.uniform(size=(k, s*n, n+1))
        if rep % 4 == 0:
            L[0, :n] = 0
        K = (L @ L.transpose(0, 2, 1)).reshape(k, s, n, s, n)
        S = np.einsum("rsatc,rsbtd->sabtcd", K, K).reshape(s*n*n, s*n*n)
        close(S, S.T)
        eig = np.linalg.eigvalsh(S)
        assert eig.min() > -1.e-8
        K /= np.sqrt(eig.max())
        S /= eig.max()
        Z = rng.normal(size=(s, n, k)).astype(complex)
        if rep % 2:
            Z += 1j*rng.normal(size=Z.shape)
        if rep % 4 == 1:
            Z[0, 0] = 0
        if rep % 4 == 2:
            Z[0] = 0
        V = Z @ Z.conj().transpose(0, 2, 1)
        Z /= np.sqrt(np.linalg.norm(V))
        V /= np.linalg.norm(V)
        w = np.linalg.norm(V, axis=(1, 2))
        r = np.sqrt(np.divide(np.sum(abs(V)**2, axis=2), w[:, None],
                              out=np.zeros((s, n)), where=w[:, None] > 0))
        G = r[:, :, None]*r[:, None, :]
        H = np.divide(abs(V)**2, G, out=np.zeros_like(G), where=G > 0)
        B = np.divide(Z.conj().transpose(0, 2, 1)@Z, w[:, None, None],
                      out=np.zeros((s, k, k), complex), where=w[:, None, None] > 0)
        eta = np.linalg.eigvalsh(B)[:, -1]
        U = np.divide(Z, r[:, :, None], out=np.zeros_like(Z), where=r[:, :, None] > 0)
        close(np.vdot(G, G), 1.)
        close(np.vdot(G, H), 1.)
        close(np.linalg.norm(H-G)**2, np.vdot(H, H)-1)
        close(np.linalg.norm(B, axis=(1, 2)), (w > 0).astype(float))
        close(np.sum((U @ B)*U.conj(), axis=2), (r>0).astype(float))
        local = np.zeros(4)
        stronger = np.zeros(4)
        for z, i, j in product(range(k), range(s), range(s)):
            f = K[z, i, :, j, :] * np.outer(r[i], r[j])
            q = f.sum()
            if q == 0:
                vanished += 1
                continue
            p = f.flatten()/q
            A = np.kron(U[i], U[j].conj())
            M = np.kron(B[i], B[j].conj())
            m = p @ A
            N = A.conj().T @ (p[:, None]*A)
            close(np.vdot(N, M), 1.)
            close(np.linalg.norm(N-M)**2, np.linalg.norm(N)**2 - 1)
            assert np.linalg.eigvalsh(N - np.outer(m.conj(), m)).min() >= -1.e-8
            y, b = np.vdot(m, m).real, eta[i]*eta[j]
            t = np.linalg.norm(N)**2
            assert max(0., y-b)**2 <= t-1+1.e-8
            local += q*q*np.array([1., y, b, t])
            fibres += 1
            if rep % 2 == 0:
                # Test each margin and the real partial transpose.
                pp = p.reshape(n, n)
                Ui, Uj = U[i].real, U[j].real
                Bi, Bj = B[i].real, B[j].real
                Ni = Ui.T @ (pp.sum(axis=1)[:, None]*Ui)
                Nj = Uj.T @ (pp.sum(axis=0)[:, None]*Uj)
                Lz = N.real - np.kron(Ni, Bj) - np.kron(Bi, Nj) + np.kron(Bi, Bj)
                close(Lz.reshape(k, k, k, k).transpose(0, 3, 2, 1).reshape(k*k, k*k), Lz)
                Mi = Ui.T @ pp @ Uj
                ez = np.linalg.norm(Mi, 2)**2
                bz = eta[i]*np.linalg.norm(Nj, 2)+eta[j]*np.linalg.norm(Ni, 2)
                assert y <= bz+ez/2+np.linalg.norm(Lz)/np.sqrt(2)+1.e-9
                if y > 1.e-16:
                    P = np.outer(m.real, m.real)/y
                    PT = P.reshape(k, k, k, k).transpose(0, 3, 2, 1).reshape(k*k, k*k)
                    close(np.vdot(P, PT), np.linalg.norm(Mi@Mi.T)**2/y**2)
                    assert np.vdot(P, PT)*y <= ez+1.e-8
                stronger += q*q*np.array([np.linalg.norm(Ni-Bi)**2, np.linalg.norm(Nj-Bj)**2,
                                         ez, np.linalg.norm(Lz)**2])
                real_fibres += 1

        def value(A):
            return np.vdot(A.flatten(), S@A.flatten()).real
        W, c, g, A = [value(v) for v in (G, V, eta[:, None, None]*G, H)]
        close([W, c, g, A], local)
        assert max(c-g, 0.)**2 <= W*(A-W) + 1.e-8
        assert 2*(c-g) <= A + 1.e-8
        assert g <= np.sum(np.linalg.eigvalsh(V)[:, -1]**2) + 1.e-8
        if rep % 2 == 0:
            J, J2, E, D0 = stronger
            R = np.vdot(H, H).real
            delta = np.sum(np.linalg.eigvalsh(V)[:, -1]**2)
            eps = delta**.25*(2*np.sqrt(W+J)+np.sqrt(J)) + np.sqrt(delta)/2
            close(J, J2)
            close(J, np.vdot((H-G).flatten(), S@G.flatten()).real)
            close(D0, value(H-G))
            assert E <= (np.sqrt(J)+delta**.25)**2+1.e-8
            assert J**2 <= (1-W)*(R-1-D0)+1.e-8
            assert c <= J/2+np.sqrt(W*D0/2)+eps+1.e-8
            assert 2*(c-eps) <= np.sqrt((1+W)*max(0., R-1))+1.e-8
            assert 2*(c-eps) <= (1+np.sqrt(2))*np.sqrt(W*D0)+1.e-8
        total += 1
    return total, fibres, vanished, real_fibres


def field(m):
    # Polynomial basis over F2. Nonzero row permutations verify the field.
    mod = {2: 0x7, 3: 0xb, 4: 0x13, 5: 0x25, 6: 0x43, 8: 0x11b}[m]
    q = 1 << m
    xs = np.arange(q, dtype=np.int64)
    table = np.zeros((q, q), dtype=np.int64)
    x = xs.copy()
    for i in range(m):
        table ^= x[:, None]*((xs >> i) & 1)[None, :]
        x *= 2
        x ^= (x >= q)*mod
    assert np.array_equal(table, table.T)
    assert np.all(np.sort(table[1:], axis=1) == xs)
    assert np.all(table[0] == 0)
    assert np.array_equal(table[1], xs)
    return table


def polys(m):
    x = np.arange(1 << m, dtype=np.int64)
    b = [(x >> i) & 1 for i in range(m)]
    for i, j in combinations(range(m), 2):
        yield 1-2*b[i]*b[j]


def quadratic_signs(m):
    cols = np.ones((1, 1 << m), dtype=np.int64)
    for factor in polys(m):
        cols = np.concatenate([cols, cols*factor[None, :]], axis=0)
    return cols


def hadamard(values):
    f = values.copy()
    h = 1
    while h < f.shape[-1]:
        g = f.reshape(-1, 2, h)
        u, v = g[:, 0].copy(), g[:, 1].copy()
        g[:, 0], g[:, 1] = u+v, u-v
        h *= 2
    return f


def walsh_moments():
    words = ncoeff = blocked = 0
    for m in range(2, 7):
        table = field(m)
        q = len(table)
        p = quadratic_signs(m)
        coeff = hadamard(p)
        assert np.all((coeff == 0) | (coeff**2 >= q))
        count = coeff.size
        assert count == 1 << (m + m*(m-1)//2)
        assert int((coeff**2).sum()) == count*q
        assert int((coeff**4).sum()) == count*(3*q*q-2*q)
        # For a != 1 each affine map has one fixed point.
        t = np.arange(q)
        fixed = ((table[1:, None, :] ^ t[None, :, None]) == t).sum(axis=2)
        assert np.all(fixed[1:] == 1) and fixed[0, 0] == q and not fixed[0, 1:].any()
        assert F(q-2, q-1) + F(3*q*q-2*q, q*(q-1)) == 4
        if m % 2 == 0:
            d = F(1, 1 << (m//2))
            assert all(1+d*(int(x)**2-1) >= abs(x) for x in np.unique(coeff))
            if (1+3*d)**2 < 1 + (1-F(1, q*q))**2:
                assert q == 64
                blocked += 1
        ncoeff += count
        words += count*2*q*(q-1)
    assert blocked == 1
    return ncoeff, words, blocked


def words_quadratic(m):
    table = field(m)
    q = len(table)
    t = np.arange(q)
    perms = (table[1:, None, :] ^ t[None, :, None]).reshape(-1, q)
    signs = quadratic_signs(m)
    for i in range(m):
        signs = np.concatenate([signs, signs*(1-2*((t >> i) & 1))], axis=0)
    signs = np.concatenate([signs, -signs], axis=0)
    assert len(set(map(tuple, signs))) == len(signs)
    return np.repeat(perms, len(signs), axis=0), np.tile(signs, (len(perms), 1))


def monomial_checks():
    rng = np.random.default_rng(353264)
    nwords = matrices = closure = 0
    for m in (2, 3):
        p, s = words_quadratic(m)
        n, q = p.shape
        rows = np.arange(n)[:, None]
        cols = np.arange(q)[None, :]
        inv = np.argsort(p, axis=1)
        index = {tuple(x): i for i, x in enumerate(np.column_stack([p, s]))}
        assert len(index) == n
        assert all(tuple(x) in index for x in np.column_stack(
            [inv, np.take_along_axis(s, inv, axis=1)]))
        if m == 2:
            u, v = np.indices((n, n)).reshape(2, -1)
        else:
            u, v = rng.integers(n, size=(2, 12000))
        comp = np.column_stack([p[u[:, None], p[v]], s[u[:, None], p[v]]*s[v]])
        assert all(tuple(x) in index for x in comp)
        closure += len(u)
        U = np.zeros((n, q, q), dtype=np.int64)
        U[rows, p, cols] = s
        X = U.reshape(n, -1)
        assert np.array_equal(X.T @ X, (n//q)*np.eye(q*q, dtype=int))
        D = np.trace(U, axis1=1, axis2=2)
        P = (p == cols).sum(axis=1)
        tr2 = np.einsum('nij,nji->n', U, U)
        chars = np.column_stack((np.ones(n, dtype=int), P-1, (D**2+tr2)//2-P,
                                 (D**2-tr2)//2, D))
        dims = np.array([1, q-1, q*(q-1)//2, q*(q-1)//2, q])
        assert np.array_equal(chars.T @ chars, n*np.eye(5, dtype=int))
        assert np.array_equal(chars[:,:4].sum(axis=1), D**2)
        assert np.array_equal(chars[0], dims)
        assert np.all(P >= abs(D))
        assert int(np.sum(D**4)) == 4*n
        assert np.dot(P, D**2) == 2*n
        assert np.dot(P, P) == 2*n
        if m == 2:
            # Reference open kernel on signed pairs, with both wall letters.
            a, b = np.indices((n, n)).reshape(2, -1)
            x, y, e = np.indices((q, q, 2)).reshape(3, -1)
            L = 2*(p[a[:, None], x]*q+p[b[:, None], y]) + (
                e ^ (s[a[:, None], x]*s[b[:, None], y] < 0))
            assert np.all(np.sort(L, axis=1) == np.arange(2*q*q))
            fix = (L == np.arange(2*q*q)).sum(axis=1)
            assert np.array_equal(fix, P[a]*P[b] + D[a]*D[b])
            assert int(fix @ fix) == 5*n*n
            # Convolution by a character has only one nonzero singular value,
            # repeated dim^2 times. Build the full two-arm kernels.
            mult = np.array([index[tuple(x)] for x in comp]).reshape(n, n)
            iv = np.array([index[tuple(x)] for x in np.column_stack(
                [inv, np.take_along_axis(s, inv, axis=1)])])
            for f, d in zip(chars.T, dims):
                kernel = f[mult[:, iv]]
                assert np.array_equal(kernel, kernel.T)
                assert np.array_equal(d * (kernel @ kernel), n * kernel)
                assert np.trace(kernel)*d == n*d*d
            sel = rng.integers(n*n, size=(2, 500))
            i, j = sel
            expected = mult[a[i], a[j]]*n + mult[b[i], b[j]]
            assert np.array_equal(L[i[:, None], L[j]], L[expected])
        nwords += n
        matrices += n*q*q
    return nwords, matrices, closure, len(L)


def rational_tests():
    rng = np.random.default_rng(177264)
    count = masks = 0
    # Stable distance threshold; the target is |1><1| + |D><D|.
    for q in range(2, 2049):
        gap = F(q*q-2, 6*q*q+2)
        assert 1 + 4*gap == 2*(1-gap-(1+gap)/(q*q))
        assert F(1, 13) <= gap < F(1, 6)
        count += 1
    # Independent weighted four-arm tests. Square roots are avoided by
    # taking the one-arm masses to be normalized fourth powers.
    for t in range(1, 20):
        for _ in range(30):
            x = rng.integers(1, 9, size=(4, t))
            norm = [int(sum(r**4)) for r in x]
            z = [int(v) for v in x.prod(axis=0)]
            assert sum(z)**4 <= int(np.prod(norm, dtype=object))
            assert sum(v*v for v in z) <= max(z)*sum(z)
            masks += 1
    return count, masks


def singer_checks():
    total_orbits = nonzero_pairs = group_words = products = 0
    rng = np.random.default_rng(911264)
    for r in (1, 2, 3, 4):
        q, d = 1 << r, 1 << (2*r)
        T = field(2*r)
        x = np.arange(d)
        z = x.copy()
        tr = np.zeros(d, dtype=np.int64)
        for _ in range(2*r):
            tr ^= z
            z = T[z, z]
        assert np.array_equal(z, x) and np.all(tr <= 1)
        U = 1-2*tr[T]
        assert np.array_equal(U@U.T, d*np.eye(d, dtype=int))
        frob = x.copy()
        for _ in range(r):
            frob = T[frob, frob]
        A = np.flatnonzero(T[x, frob] == 1)
        m = len(A)
        assert m == q+1
        inv = frob[A]
        assert np.all(T[A, inv] == 1)
        # For every norm-one coset the ordered pairs with a given nonzero
        # sum have exactly two preimages. Both coordinate projections of a
        # nonzero dual orbit have this form whenever they are nonzero.
        aa = T[1:][:, A]
        for row in aa:
            sums = np.bincount((row[:, None] ^ row).ravel(), minlength=d)
            assert sums[0] == m and set(sums[1:]) <= {0, 2}
            assert sums @ sums == 3*m*m - 2*m
        seen = np.zeros((d, d), dtype=bool)
        seen[0, 0] = True
        nchars = 0
        if d <= 64:
            charsum = np.zeros((d, d), dtype=np.int64)
        for u, v in product(range(d), repeat=2):
            if seen[u, v]:
                continue
            up, vp = T[A, u], T[inv, v]
            assert len(set(zip(up, vp))) == m and not seen[up, vp].any()
            seen[up, vp] = True
            nchars += 1
            if d <= 64:
                chi = U[up].T @ U[vp]
                assert chi.sum() == 0
                assert int((chi**2).sum()) == m*d*d
                assert int((chi**4).sum()) == (3*m-2)*m*d*d
                charsum += chi
        assert seen.all() and nchars*m == d*d-1
        if d <= 64:
            assert charsum[0, 0] == d*d-1
            assert np.all(charsum.ravel()[1:] == -1)
        total_orbits += nchars
        nonzero_pairs += d*d-1

        if d <= 16:
            w = np.array(list(product(range(m), range(d), range(d), (1, -1))))
            h, e, f, b = w.T
            seq = T[A[h], :]
            pm = seq ^ e[:, None]
            sign = b[:, None]*U[f[:, None], seq]
            D = np.sum(sign*(pm == x), axis=1)
            assert np.all(np.abs(D[A[h] != 1]) == 1)
            select = (A[h] == 1)
            assert np.array_equal(D[select], (d*b*((e == 0) & (f == 0)))[select])
            assert int(D@D) == len(w)
            assert int((D**4).sum()) == len(w)*(1+nchars)
            index = {tuple(a): i for i, a in enumerate(w)}
            alog = {int(x): k for k, x in enumerate(A)}
            u, v = rng.integers(len(w), size=(2, 5000))
            out = []
            for i, j in zip(u, v):
                aa, cc, yy, bb = int(A[h[i]]), int(e[i]), int(f[i]), int(b[i])
                col = T[aa, e[j]]
                key = (alog[T[aa, A[h[j]]]], cc ^ col, yy ^ T[inv[h[i]], f[j]],
                       bb*b[j]*U[yy, col])
                out.append(index[key])
            assert np.array_equal(pm[u[:, None], pm[v]], pm[out])
            assert np.array_equal(sign[u[:, None], pm[v]]*sign[v], sign[out])
            group_words += len(w)
            products += len(out)
    return total_orbits, nonzero_pairs, group_words, products


def walsh_residual():
    frequencies = suborbits = transforms = 0
    residual = []
    for m in range(4, 7):
        d = 1 << m
        pairs = list(combinations(range(m), 2))
        coeff = hadamard(quadratic_signs(m))
        Y = (coeff**2)//d
        R = Y.max(axis=1)
        assert np.all((Y == 0) | (Y == R[:, None]))
        assert np.all(Y.sum(axis=1) == d)
        h = (Y == 0).astype(np.int64)
        N = h.size
        fourier = hadamard(hadamard(h).T.copy()).T.copy()
        assert int(np.sum(fourier**2)) == N * int(h.sum())
        frequencies += N
        points = np.arange(d)
        code = points.copy()
        for t, (i, j) in enumerate(pairs):
            code |= (((points >> i) & (points >> j)) & 1) << (m+t)
        pair = np.unique((code[:, None] ^ code).ravel())[1:]
        assert len(pair) == d*(d-1)//2
        flat = fourier.ravel()
        assert np.all(flat[pair] == flat[pair[0]])
        rem = np.ones(N, dtype=bool)
        rem[::d] = False
        rem[pair] = False
        mass = F(int(np.sum(flat[rem]**2)), N*N)
        assert mass >= F(3, 32768)
        assert int(np.max(np.abs(flat[rem]))) * d*d <= 8*N
        residual.append(str(mass))
        vals, counts = np.unique(R, return_counts=True)
        total = len(R)
        avg = [sum(F(int(n)*(int(r)-1), total*int(r)**k)
                   for r, n in zip(vals, counts)) for k in (0, 1, 2)]
        assert mass == avg[2] - avg[1]**2/avg[0]
        for r, n in zip(vals, counts):
            j = int(r).bit_length()-1
            assert r == 1 << j and (m-j) % 2 == 0
            assert n * 3 * 2**(j*(j-1)//2) >= total

        if m == 4:
            # All orbits of the small affine quotient on these frequencies.
            t = field(m)
            P = (t[1:, None, :] ^ points[None, :, None]).reshape(-1, d)
            v = code[P]
            onbasis = [v[:, 1 << j] ^ v[:, 0] for j in range(m)]
            onbasis += [v[:, 1 << i] ^ v[:, 1 << j] ^ v[:, (1<<i)+(1<<j)] ^ v[:, 0]
                        for i, j in pairs]
            lookup = np.zeros((len(P), 1), dtype=np.int64)
            for u in onbasis:
                lookup = np.column_stack((lookup, lookup ^ u[:, None]))
            assert np.all(flat[lookup] == flat[None, :])
            assert np.all(rem[lookup] == rem[None, :])
            seen = ~rem.copy()
            for i in np.nonzero(rem)[0]:
                if seen[i]:
                    continue
                o = np.unique(lookup[:, i])
                assert not seen[o].any() and len(o) <= d*(d-1)
                seen[o] = True
                block = F(d, d-1) * F(int(np.sum(flat[o]**2)), N*N)
                assert block <= F(64, d**2)
                suborbits += 1
            assert seen.all()
            transforms += lookup.size
    return frequencies, residual, transforms, suborbits


def paired_moments():
    rng = np.random.default_rng(977264)
    # F4, X^* identified by the trace pairing.
    d = 4
    T = field(2)
    x = np.arange(d)
    tr = T[x, x] ^ x
    phase = 1-2*tr[T]
    pauli = {}
    for a, y in product(x, repeat=2):
        P = np.zeros((d, d), dtype=np.int64)
        P[x ^ a, x] = phase[y]
        pauli[a, y] = P
    A = np.arange(1, d)
    inv = T[A, A]
    rows, labels = [], []
    for a, (i, j), b in product(A, pauli, (1, -1)):
        rows.append(b*pauli[i, j][:, T[a]])
        labels.append((a, i, j))
    U = np.array(rows)
    n = len(U)
    u = U.reshape(n, -1)
    Y = np.einsum("ni,nj->nij", u, u).reshape(n, -1)
    v = d*d
    gram = u@u.T
    orbits = []
    seen = set()
    for i, j in pauli:
        if (i, j) in seen:
            continue
        o = set(zip(T[A, i], T[inv, j]))
        orbits.append(sorted(o))
        seen |= o
    assert len(seen) == d*d
    label = np.array(labels)
    aa, xx, yy = label.T
    grams, bases, iso = [], [], []
    for o in orbits:
        basis = np.array([np.kron(pauli[i], pauli[j]).reshape(-1)/d
                          for i in o for j in o])
        close(basis@basis.T, np.eye(len(o)**2))
        cols = Y@basis.T
        h = cols@cols.T
        H = sum(phase[b, xx[:, None]^xx] * phase[a, yy[:, None]^yy] for a, b in o)
        if len(o) > 1:
            H *= aa[:, None] == aa
        close(h, H)
        ok = all(phase[a, e]*phase[b, c] == 1
                 for (a, b), (c, e) in product(o, repeat=2))
        if ok:
            assert all(np.array_equal(pauli[i], pauli[i].T) for i in o)
        else:
            assert int(np.sum(H[0]**4)) == (3*len(o)-2)*len(H)
        grams.append(h)
        bases.append(basis)
        iso.append(ok)
    close(sum(grams), gram**2)
    assert sum(iso) == 4 and len(iso) == 6
    # Both types of orbit occur. Verify the projection sums using the
    # original joint law, then again in reshuffled coordinates.
    diag = np.arange(v)*(v+1)
    bad = np.ones(v*v, dtype=bool)
    bad[diag] = False
    Pgram = (u**2)@(u**2).T
    off = gram**2-Pgram
    tests = projections = 0
    for _ in range(40):
        P = rng.random((n, n))**rng.integers(1, 8)
        P *= rng.random(P.shape) < rng.uniform(.025, .9)
        P /= P.sum()
        C = u.T@P@u
        ez = np.linalg.norm(C, 2)**2
        s = np.linalg.norm(C)**2
        assert s > 1.e-12
        Q = np.outer(C.ravel(), C.ravel())/s
        N = Y.T@P@Y
        Qr = Q.reshape(v, v, v, v).transpose(0, 2, 1, 3).reshape(v*v, v*v)
        assert np.vdot(Qr, N) >= s-1.e-9
        close(np.linalg.norm(N[bad][:, bad])**2, np.vdot(P.T@off@P, off))
        bound = (np.sqrt((1+ez/s)/2)*np.linalg.norm(N[bad][:, bad])
                 + np.sqrt(2*ez/s)*np.linalg.norm(N))
        assert s <= bound+1.e-8
        allpairs = 0.
        for h, proj, ok in zip(grams, bases, iso):
            z = proj@N
            if ok:
                assert np.linalg.norm(proj@Qr)**2 <= ez/s+1.e-9
            for l, item in zip(grams, bases):
                form = np.linalg.norm(z@item.T)**2
                close(form, np.vdot(P.T@h@P, l))
                allpairs += form
                projections += 1
        close(allpairs, np.linalg.norm(N)**2)
        tests += 1
    return n, len(iso), sum(iso), tests, projections


def independent_signs():
    def nonnegative(a, b):
        # Sign of a + b sqrt(6), with exact integer arithmetic.
        if b >= 0:
            return a >= 0 or 6*b*b >= a*a
        return a >= 0 and a*a >= 6*b*b

    weights = 0
    for d in range(3, 131):
        moments = [0]*7
        square = fourth_square = 0
        for k in range(d+1):
            # k negative coordinates. Each E_j is a Krawtchouk value.
            t = d-2*k
            u = t*t
            p = u**3 - 8*u*u*d + 3*u*d*d + 6*d**3
            def elem(j):
                return sum((-1)**r * comb(k, r)*comb(d-k, j-r) for r in range(j+1))
            assert p == (-14*d*d+16*d + (-172*d+272)*elem(2)
                         + (168*d-960)*elem(4) + 720*elem(6))
            # CHM56-57. q is d^2 q(Y), and 6d(h-L) = b - u sqrt(6).
            q = u*u-6*d*u+3*d*d
            assert q == -2*d-16*elem(2)+24*elem(4)
            b = 6*max(d-u, 0)-3*d+3*u
            assert nonnegative(2*(d+u)*q*b-q*q, -2*(d+u)*q*u)
            assert nonnegative(200*d*d*q*b-(19*d-u)*q*q, -200*d*d*q*u)
            if u <= d:
                assert p >= d**3
            w = comb(d, k)
            for j in range(7):
                moments[j] += w*u**j
            square += w*p*p
            fourth_square += w*q*q
            weights += 1
        assert sum(a*b*d**(6-i) for i, (a,b) in enumerate(
            zip(moments,(36,36,-87,-36,70,-16,1)))) == square
        assert square == (2**d)*sum(c*c*comb(d,j) for j, c in
            ((0,-14*d*d+16*d), (2,-172*d+272), (4,168*d-960), (6,720)))
        assert fourth_square == (2**d)*(4*d*d+256*comb(d, 2)+576*comb(d, 4))
    limits = [factorial(2*i)//(2**i*factorial(i)) for i in range(7)]
    assert limits == [1,1,3,15,105,945,10395]
    coeffs = (6, 3, -8, 1)
    assert sum(a*b*limits[i+j] for i,a in enumerate(coeffs)
               for j,b in enumerate(coeffs)) == 1896
    assert sum(comb(4,k)*(-1)**k*limits[k] for k in range(5)) == 60
    assert F(2**3, 4*60*1896) == F(1,56880)
    qcoeff = (3, -6, 1)
    for j, target in enumerate((24, 216)):
        assert sum(c*limits[i+j] for i, c in enumerate(qcoeff)) == 0
        assert sum(a*b*limits[i+k+j] for i, a in enumerate(qcoeff)
                   for k, b in enumerate(qcoeff)) == target
    assert F(19*24-216, 1200)**2/24 == F(1, 600)
    return weights, limits


def ten_point_example():
    # On F32, take the constant bit and the five coordinates of x^j for
    # j = 1,3,5,7. Pack each truth table into a single unsigned 32-bit word.
    table = field(5)
    xs = np.arange(32)
    power = xs.copy()
    words = np.array([0, 2**32-1], dtype=np.uint32)
    for j in range(1, 8):
        if j % 2:
            for bit in range(5):
                mask = np.uint32(sum(((int(v) >> bit) & 1) << i
                                     for i, v in enumerate(power)))
                words = np.concatenate((words, words ^ mask))
        power = table[power, xs]
    pop = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)
    counts = pop[words.view(np.uint8).reshape(-1, 4)].sum(axis=1, dtype=np.int64)
    masses = [int(n) for n in np.bincount(counts, minlength=33)]
    assert len(words) == 2**21 and masses[0] == 1
    # In a binary linear family all subset-product expectations are 0 or 1.
    # Exact equality through order ten and strict excess at order twelve
    # therefore distinguish the two hypotheses.
    gaps = [sum((F(n, len(words))-F(comb(32, k), 2**32))*(32-2*k)**j
                for k, n in enumerate(masses)) for j in range(2, 13, 2)]
    assert gaps == [0]*5+[496*factorial(12)]
    ys = [F((32-2*k)**2, 32) for k in range(33)]
    pairing = sum(n*max(1-y, 0)*(y*y-6*y+3)
                  for n, y in zip(masses, ys))/len(words)
    assert pairing == F(961713, 1048576)
    return len(words), int(gaps[-1]), str(pairing)


def unbiased_bases():
    groups = pairs = labels = 0
    for d in (3, 4, 5, 7, 11):
        x = np.arange(d)
        if d == 4:
            W = hadamard(np.eye(4))/2
            bases = [np.eye(d), W, np.diag([1, 1, 1, -1])@W]
        else:
            bases = [np.eye(d)] + [
                np.exp(2j*np.pi*(a*x[:, None]**2 + np.outer(x,x))/d)/np.sqrt(d)
                for a in range(d)]
        l = len(bases)
        D = np.column_stack(bases)
        V = np.sqrt(d) * D.conj().T @ D
        close(D@D.conj().T, l*np.eye(d))
        close(V@V, (l*np.sqrt(d))*V)
        H = np.abs(V)**2
        z = np.arange(l*d)
        da = z[:,None]//d-z[None,:]//d
        dx = z[:,None]%d-z[None,:]%d
        close(H, 1+(da == 0)*(d*(dx == 0)-1))
        close(np.mean(H*H), 1+(d-1)/l)
        E = sum(np.exp(2j*np.pi*r*da/l) for r in range(l))/l
        F0 = sum(np.exp(2j*np.pi*r*dx/d) for r in range(1,d))
        close(H-1, E*F0)
        groups += l
        pairs += len(z)**2
        labels += l*(d-1)
    return groups, pairs, labels


def adjacent_layers():
    # CHM59 is coordinatewise over F3. Enumerate entire rings, then count
    # output words and the two half sums together with their endpoints.
    samples = words = 0
    for n in (2, 3, 4):
        rows = np.array(list(product(range(3), repeat=2*n+2)), dtype=np.int64)
        y, plus, minus = rows[:, :-2], rows[:, -2], rows[:, -1]
        g = np.roll(y, -1, axis=1)-y
        g[:, 0] += plus
        g[:, -1] -= minus
        g %= 3
        ids = g @ (3**np.arange(2*n))
        assert np.all(np.bincount(ids, minlength=3**(2*n)) == 9)
        up = g[:, :n].sum(axis=1) % 3
        um = -g[:, n:].sum(axis=1) % 3
        assert np.array_equal(up, (y[:, n]-y[:, 0]+plus) % 3)
        assert np.array_equal(um, (y[:, n]-y[:, 0]+minus) % 3)
        assert np.array_equal((up-um) % 3, (plus-minus) % 3)
        joint = y[:, 0]+3*y[:, n]+9*up+27*um
        assert np.all(np.bincount(joint, minlength=81) == len(rows)//81)
        assert np.array_equal(g[:, 1:-1].sum(axis=1) % 3, (y[:, -1]-y[:, 1]) % 3)
        samples += len(rows)
        words += 3**(2*n)
    return samples, words


def label_orbits():
    # CHM60-61 over F3 and F9 = F3[i], i^2 = -1. Store a+b i as a+3b.
    results = []
    for d in (3, 9):
        t = np.arange(d)
        x, y = t[:, None], t[None, :]
        add = (x+y) % 3+3*((x//3+y//3) % 3)
        mul = ((x % 3)*(y % 3)-(x//3)*(y//3)) % 3 + 3*(
            ((x % 3)*(y//3)+(x//3)*(y % 3)) % 3)
        neg = np.argmin(add, axis=1)
        assert np.all(np.sort(mul[1:]) == t)
        tr = t if d == 3 else add[t, mul[mul[t, t], t]]
        assert np.all(tr < 3) and set(tr) == {0, 1, 2}
        label = np.array(list(product(t, t, range(3))))
        size = len(label)
        a, x, b = label.T

        def index(a, x, b):
            return (a*d+x)*3+b % 3

        def difference(i, j):
            return index(add[a[i], neg[a[j]]], add[x[i], neg[x[j]]], b[i]-b[j])

        phases = (tr[add[mul[a[:, None], mul[t, t]], mul[x[:, None], t]]] + b[:, None]) % 3
        # Exact squared modulus of sum_j n_j exp(2 pi i j/3).
        counts = np.array([(phases == j).sum(axis=1) for j in range(3)])
        amplitude = (counts**2-counts*np.roll(counts, 1, axis=0)).sum(axis=0)
        assert np.array_equal(amplitude, np.where(a != 0, d, (x == 0)*d*d))
        assert amplitude.sum() == size*d
        moves = []
        for r, s in product(t[1:], t):
            ap = mul[a, mul[r, r]]
            xp = mul[r, add[mul[2, mul[a, s]], x]]
            bp = b+tr[add[mul[a, mul[s, s]], mul[x, s]]]
            perm = index(ap, xp, bp)
            assert np.array_equal(np.sort(perm), np.arange(size))
            assert np.array_equal(phases[perm], phases[:, add[mul[r, t], s]])
            moves.append(perm)
        moves = np.array(moves)
        orbits = moves.min(axis=0)
        reps = np.unique(orbits)
        assert len(reps) == 10 and np.all(counts == counts[:, orbits])
        # Check all affine orbits individually, including their multiplicities.
        for rep in reps:
            members = np.flatnonzero(orbits == rep)
            assert np.all(np.sort(moves[:, members], axis=0) ==
                          np.repeat(members, len(moves)//len(members))[:, None])

        if d == 3:
            # Average all simultaneous label permutations on the two private
            # variables. Compare every matrix entry with the orbit projection.
            i, j = np.indices((size, size)).reshape(2, -1)
            diff = difference(i, j)
            pair_class = orbits[diff]
            group_size = len(moves)*size
            total = np.zeros((size**2, size**2), dtype=np.int64)
            for perm, (da, dx, db) in product(moves, label):
                p = index(add[a[perm], da], add[x[perm], dx], b[perm]+db)
                assert np.array_equal(np.sort(p), np.arange(size))
                total[i*size+j, p[i]*size+p[j]] += 1
            mass = np.bincount(pair_class)[pair_class]
            assert np.array_equal(total*mass[:, None],
                                  group_size*(pair_class[:, None] == pair_class))
            assert np.trace(total) == 10*group_size
            assert np.array_equal(total@counts[:, diff].T, group_size*counts[:, diff].T)
        results.append((d, size, len(moves), len(reps)))
    return results


def checks():
    for fn in (gram_laws, walsh_moments, monomial_checks, rational_tests, singer_checks,
               walsh_residual, paired_moments, independent_signs, ten_point_example, unbiased_bases,
               adjacent_layers, label_orbits):
        print("CHM", fn.__name__, fn(), flush=True)


if __name__ == "__main__":
    checks()
    if "--lean" in sys.argv:
        print("CHM lean", lean(), flush=True)
