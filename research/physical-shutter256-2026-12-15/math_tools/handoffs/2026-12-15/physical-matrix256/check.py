"""Deterministic finite checks for MTX. No simulation of Wilson fields."""
from fractions import Fraction as F
from itertools import product, permutations
import os
from pathlib import Path
import re
import subprocess
import sys

THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
for key in THREADS:
    os.environ[key] = "1"

import numpy as np


def close(x, y, atol=4e-11):
    np.testing.assert_allclose(x, y, rtol=atol, atol=atol)


def adj(a):
    return np.asarray(a).swapaxes(-1, -2).conj()


def singular(a):
    return np.linalg.svd(a, compute_uv=False)


def nuc(a):
    return singular(a).sum()


def polar(a):
    x, d, y = np.linalg.svd(a, full_matrices=False)
    return (x*d) @ adj(x), (adj(y)*d) @ y, x @ y


def random_array(rng, shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)


def polar_and_nested(rng):
    count = nested = 0
    for n, m in product(range(1, 9), repeat=2):
        for r in (1, min(n, m), min(n, m)+2):
            arrays = [random_array(rng, (n, r)) @ random_array(rng, (r, m))
                      for _ in range(2)]
            A, B = arrays
            P, Q, V = polar(A)
            R, T, _ = polar(B)
            close(P @ V, A)
            close(V @ Q, A)
            close(nuc(A @ adj(B)), nuc(Q @ T))
            close(nuc(adj(B) @ A), nuc(R @ P))
            law = abs(singular(A)**2 - singular(B)**2).sum()
            assert law <= (np.linalg.norm(A)+np.linalg.norm(B))*np.linalg.norm(A-B) + 1e-8
            count += 1

    # Outer shared z, inner shared s, inner private i, collar r, outer complement y.
    for z, s, i, r, y in product((1, 2, 3), repeat=5):
        a, b = [random_array(rng, (z, s, i, r, y)) for _ in range(2)]
        ja, jb = (u.reshape(z, s*i*r, y) for u in (a, b))
        ia, ib = (u.transpose(1, 2, 0, 3, 4).reshape(s, i, z*r*y) for u in (a, b))
        big, small = ja @ adj(jb), ia @ adj(ib)
        close(np.einsum("zsirsjr->sij", big.reshape(z, s, i, r, s, i, r)), small)
        assert nuc(small) <= nuc(big) + 1e-8
        ops = random_array(rng, (s, i, i))
        lifted = np.einsum("sij,st,ru->sirtju", ops, np.eye(s), np.eye(r)).reshape(s*i*r, s*i*r)
        close(np.einsum("sij,sji", ops, small), np.einsum("ij,zji->", lifted, big))
        nested += 1
    return count, nested


def complementary(rng):
    count = 0
    for r, hidden in product(range(2, 8), (1, 2, 4, 9)):
        d = r * hidden
        V, W, U = [np.linalg.qr(random_array(rng, sz))[0]
                   for sz in ((d+1, d), (d+3, d), (r, r))]
        weights = rng.uniform(0.03, 1, (r, hidden))
        weights /= np.linalg.norm(weights, axis=1)[:, None]

        def kernel(a):
            return (V * (((U @ a)[:, None]*weights).ravel())) @ adj(W)

        for _ in range(7):
            x, y = random_array(rng, (2, r))
            X, Y = kernel(x), kernel(y)
            cost = (abs(U @ x)*abs(U @ y)).sum()
            close(nuc(X @ adj(Y)), cost)
            close(nuc(adj(Y) @ X), cost)
            cap = ((U @ x)*(U @ y).conj())[:, None]*(weights**2)
            close(X @ adj(Y), (V*cap.ravel()) @ adj(V))
            close(adj(Y) @ X, (W*cap.ravel()) @ adj(W))
            count += 1

    # If only the left arm is classical, there is a rank-two effect on it.
    X = np.array([[1., 0.], [0., 0.]])
    Y = np.array([[0., 1.], [0., 0.]])
    close(X @ adj(X), Y @ adj(Y))
    close(nuc(X @ adj(Y)), 0)
    close(nuc(adj(Y) @ X), 1)
    assert np.linalg.norm((adj(X) @ Y) @ (adj(Y) @ X)
                          - (adj(Y) @ X) @ (adj(X) @ Y)) > 1
    return count


def fourier(n):
    return np.exp((2j*np.pi/n)*np.outer(np.arange(n), np.arange(n))) / np.sqrt(n)


def path_arm(n, p):
    totals = np.array([sum(path) % n for path in product(range(n), repeat=p)])
    return np.eye(n)[totals] / np.sqrt(n**(p-1))


def character_rectangles(rng):
    cnt = edges = 0
    for n in range(2, 6):
        U = fourier(n)
        shift = np.array([np.roll(np.eye(n), j, axis=0) for j in range(n)])
        for p, q in ((1, 2), (2, 1), (2, 2), (1, 3), (3, 1)):
            a, b = path_arm(n, p), path_arm(n, q)
            left, right = a @ U, b @ U
            X = (a @ shift @ adj(b)) / np.sqrt(n)
            mixed = np.einsum("ia,ixy->axy", U, X)
            close(mixed, np.einsum("xa,ya->axy", left, right.conj()))
            M, N = a @ shift @ adj(a), b @ shift @ adj(b)
            for i in range(n):
                close((M @ X[i] @ adj(N)).mean(axis=0), X[i])
                P, Q, V = polar(mixed[i])
                close(P, np.outer(left[:, i], left[:, i].conj()))
                close(Q, np.outer(right[:, i], right[:, i].conj()))
                close(P @ M @ P, V @ Q @ N @ Q @ adj(V))
                close(singular(P @ M @ P)[:, 0], singular(Q @ N @ Q)[:, 0])
                cnt += 1

            def words(k):
                f = random_array(rng, k.shape+(3,))
                f /= np.maximum(1, np.linalg.norm(f, axis=-1, keepdims=True))
                return f

            def inserted(k, f, basis):
                return np.einsum("xa,cxyj,yb->cjab", basis.conj(),
                                 f.conj()*k[..., None], basis, optimize=True)

            f, g = words(M), words(N)
            Fp = inserted(M, f, left)
            Gq = inserted(N, g, right)
            R = (Fp * Gq.conj()).sum(axis=(0, 1))/n
            pp = (abs(Fp)**2).sum(axis=(0, 1))/n
            qq = (abs(Gq)**2).sum(axis=(0, 1))/n
            assert np.all(abs(R)**2 <= pp*qq + 1e-12)
            d = np.zeros(n, complex)
            for c, j, i in product(range(n), range(3), range(n)):
                A = M[c]*f[c, :, :, j].conj()
                B = N[c]*g[c, :, :, j].conj()
                d[i] += np.vdot(X[i], A @ X[i] @ adj(B))/n
            close(R, adj(U) @ np.diag(d) @ U)
            ones = np.zeros_like(g)
            ones[..., 0] = 1
            const = inserted(N, ones, right)
            rf = (Fp*const.conj()).sum(axis=(0, 1))/n
            close(rf, np.diag(np.diag(rf)))
            same = np.zeros_like(f)
            same[..., 0] = 1
            close(rf, (Fp*inserted(M, same, left).conj()).sum(axis=(0, 1))/n)
            edges += n*n
    return cnt, edges


def gaussian_and_links():
    count = 0
    # Exact rational points on S^3 and the exponent in the Gaussian moment.
    def unit(t):
        d = 1+sum(x*x for x in t)
        return tuple(F(2*x, d) for x in t) + (F(2-d, d),)

    grid = [unit(t) for t in product((-2, 0, 1), repeat=3)]
    for a, b, beta in product(grid, grid, (F(0), F(3, 7), F(8))):
        dot = sum(x*y for x, y in zip(a, b))
        assert -2*beta + beta*sum((x+y)**2 for x, y in zip(a, b))/2 == -beta+beta*dot
        count += 1

    branches = 0
    # Haar splitting check on a finite additive group. A gauge character at
    # either site or link cuts gives a rank-one Gram on aligned private arms.
    for n, h in product((2, 3, 4), (2, 3)):
        for cut in (0, 1):
            length = h + cut
            sums = np.array([sum(t) % n for t in product(range(n), repeat=length)])
            for j in range(n):
                phase = np.exp(2j*np.pi*j*sums/n)
                gram = np.outer(phase, phase.conj())/len(phase)
                close(gram @ gram, gram)
                close(np.linalg.norm(gram), 1)
                branches += 1
        for g in range(n):
            assert sum((x-y) % n == g for x, y in product(range(n), repeat=2)) == n
    return count, branches


def paired_graph():
    paired = center = 0
    for n in range(1, 10):
        U = np.kron(fourier(n), np.array([[1+1j, 1-1j], [1-1j, 1+1j]])/2)
        zeta = [2*((-i) % n)+(1-s) for i in range(n) for s in (0, 1)]
        close(adj(U) @ U, np.eye(2*n))
        close(U[:, zeta], U.conj())
        close(U[zeta, :], U.conj())
        for mod in range(1, n+1):
            vals = np.repeat(np.arange(n) % mod, 2)
            mat = adj(U) @ np.diag(vals) @ U
            close(mat[np.ix_(zeta, zeta)], mat.conj())
            close(mat[0::2, 1::2], 0)
            for typ in set(vals):
                ids = vals == typ
                pr = adj(U) @ np.diag(ids.astype(float)) @ U
                close(pr.trace(), 2*pr[0::2, 0::2].trace())
                paired += 1
    for sigma, tau in product(permutations(range(4)), repeat=2):
        if not all(sigma[sigma[i]] == tau[tau[i]] == i and
                   sigma[tau[i]] == tau[sigma[i]] and sigma[i] != i and
                   sigma[tau[i]] != i for i in range(4)):
            continue
        if tau != tuple(range(4)):
            assert all(tau[i] != i for i in range(4))
            center += 1
    return paired, center


def longer_arm(rng):
    count = exact = 0
    for r, width in product(range(2, 7), (1, 2, 4)):
        a = r*width
        m = 3*width
        x = np.zeros((r, a, m), complex)
        y = np.zeros((r, a, a), complex)
        z = np.zeros((r, m, m), complex)
        for i in range(r):
            X = random_array(rng, (width, m))
            x[i, i*width:(i+1)*width] = X/np.linalg.norm(X)
            y[i], z[i], _ = polar(x[i])
        gram = y.reshape(r, -1).conj() @ y.reshape(r, -1).T
        close(gram, np.eye(r))
        for j in range(1, r):
            close(nuc(adj(x[j]) @ x[0]), 0)
            P, _, _ = polar((x[0]+x[j])/np.sqrt(2))
            coeff = np.einsum('aij,ij->a', y.conj(), P)
            close(coeff.imag, 0)
            Y = np.einsum('a,aij->ij', coeff.real, y)
            E = np.diag(np.arange(a) < width)
            close(E @ P @ P @ (np.eye(a)-E), x[0] @ adj(x[j])/2)
            close(E @ Y @ Y @ (np.eye(a)-E), 0)
            overlap = nuc(z[0] @ z[j])
            close(overlap, nuc(x[0] @ adj(x[j])))
            assert overlap <= 4*np.linalg.norm(P-Y) + 1e-9
            count += 1

    for d, l, eta in product(range(1, 35), range(1, 12), range(1, 8)):
        cost = F(d, 2711)
        c = F(eta, 7)
        number = int(c / ((l+1)*cost))
        if number >= 2:
            assert F(16, number) <= 32*(l+1)*cost/c
        else:
            assert 1 <= 32*(l+1)*cost/c
        exact += 1
    return count, exact


def odd_periods(rng):
    diagonal = congruences = doubles = hybrid = 0
    for m, a in product(range(7, 32, 2), range(1, 5)):
        length = m+a
        even = 2*np.arange(length)
        odd = even+1
        offset = (odd[:, None]-even[None, :]) % (2*length)
        table = rng.uniform(.1, 1, length+1)
        K = table[np.minimum(offset, 2*length-offset)]
        K /= singular(K)[0]
        D = adj(K) @ K
        vals, U = np.linalg.eigh(D)

        def seam(b):
            return (offset == b % (2*length)).astype(float)

        c = np.diag(adj(U) @ adj(seam(m)) @ K @ U)
        assert np.all(abs(c) <= np.sqrt(np.maximum(0, vals))+2e-9)
        for b in (m, m+2*a):
            layers = K @ np.linalg.matrix_power(D, (b-1)//2)
            value = (adj(seam(b)) @ layers).trace()
            close(value, (adj(seam(-b)) @ layers).trace())
            close(value, c @ (vals**((b-1)//2)))
            diagonal += 1

    for j, s, n in product(range(9), range(5, 50, 2),
                           (10**25+1, 10**25+3, 10**25+23, 10**25+123)):
        B, L = 2**j, 2**(j+1)
        mod = L*s*(s+L)
        residues = [(n*pow(s, -1, L), L), (n*pow(L, -1, s), s),
                    (B*L-n*pow(L, -1, s+L), s+L)]
        w = sum(v*(mod//q)*pow(mod//q, -1, q) for v, q in residues) % mod
        w += ((n//(s+L)-w)//mod)*mod
        N, M = (s+L)*w, s*(w-B*L)
        d, e, h = B*s, B*(s+L), w+B*s
        assert w % 2 == 1 and M % 2 == 1 and N % 2 == 1
        assert h == w-B*L+e and N-M == L*h
        assert (N-n) % (2*d) == (M-n) % (2*e) == 0
        assert 0 <= n-N < mod*(s+L)
        if s >= 2*L:
            assert n <= 2*M and 4*h <= M
        congruences += 1

    # An odd-order phase can evade j levels by spreading its mass among
    # 2^j equally weighted rotations. The next level detects this example.
    for q, depth in product((3, 5, 7, 9), range(7)):
        den = q*(2**depth)
        x = (2**depth + np.arange(2**depth)*q) % den
        for j in range(depth+1):
            b = 2**j
            hits = lambda t: np.count_nonzero((t*(x-2**depth)) % den == 0)
            before, after = hits(b), hits(2*b)
            if j < depth:
                assert after == 2*before
            else:
                assert before == after
            theta = np.exp(2j*np.pi*(x*b % den)/den)
            average = (theta*(1-theta**(2*b))).mean()
            assert (abs(average) < 1e-10) == (j < depth)
            doubles += 1

    for n, h in product((2, 3, 4, 5), (1, 2)):
        sums = np.array([sum(t) % n for t in product(range(n), repeat=h)])
        u = np.repeat(sums, n)
        v = np.tile(np.arange(n), len(sums))
        split = (v[:, None]-v[None, :]) % n
        whole = (u[:, None]+split-u[None, :]) % n
        for j in range(n):
            character = np.exp(2j*np.pi*j*whole/n)/len(u)
            alpha = np.exp(2j*np.pi*j*(u+v)/n)/np.sqrt(len(u))
            close(character, np.outer(alpha, alpha.conj()))
            phase = np.exp(1j*rng.uniform(-np.pi, np.pi))
            P, _, _ = polar(phase*character)
            close(P, character)
            close(P @ P, character @ adj(character))
            hybrid += 1
    return diagonal, congruences, doubles, hybrid


def all_ends(rng):
    count = 0
    for n, first, last, u, v in product((2, 3, 4), range(2), range(2), (1, 2), (1, 2)):
        extra = first+last
        p, q = F(2*u+extra, 2), F(2*v+extra, 2)
        assert (p+q).denominator == 1
        a, b = u+extra, v+extra
        row = np.array(list(product(range(n), repeat=a)))
        col = np.array(list(product(range(n), repeat=b)))
        total = row[:, :u].sum(axis=1)[:, None]-col[:, :v].sum(axis=1)[None, :]
        for j in range(extra):
            total += (row[:, u+j][:, None]-col[:, v+j][None, :]) % n
        for i in range(n):
            r = np.exp(2j*np.pi*i*row.sum(axis=1)/n)/np.sqrt(len(row))
            s = np.exp(2j*np.pi*i*col.sum(axis=1)/n)/np.sqrt(len(col))
            X = np.exp(2j*np.pi*i*total/n)/np.sqrt(len(row)*len(col))
            P, Q, _ = polar(np.exp(1j*rng.uniform(-np.pi, np.pi))*X)
            close(P, np.outer(r, r.conj()))
            close(Q, np.outer(s, s.conj()))
            count += 1
    return count


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache missing")
    src = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j1",
                           "-DwarningAsError=true", str(src)], env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Matrix256\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results += [(name, "") for name in re.findall(
        r"'Matrix256\.(\w+)' does not depend on any axioms", proc.stdout)]
    declared = re.findall(r"^theorem (\w+)", src.read_text(), re.MULTILINE)
    assert len(results) == len(declared) == 33
    assert sorted(name for name, _ in results) == sorted(declared)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print("Lean finite lemmas", len(declared))


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    rng = np.random.default_rng(256011)
    print("MTX4,7,9,13 rectangular and nested", polar_and_nested(rng))
    print("MTX6-8 complementary pairs, plus one failure of a one-sided test", complementary(rng))
    print("MTX11-14,19-21 character atoms and mixed entries", character_rectangles(rng))
    print("MTX15-18 rational exponents and finite-group split", gaussian_and_links())
    print("MTX22 paired dimensions and center actions", paired_graph())
    print("MTX26-30 longer-arm overlaps and floor budgets", longer_arm(rng))
    print("MTX31-37 odd layers, congruences, dyadic tests and hybrid atoms", odd_periods(rng))
    print("MTX38 pairs of end types and group characters", all_ends(rng))
    if "--lean" in sys.argv:
        lean()
