"""PCH checks on finite deterministic tables. No field sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def near(a, b, tol=8e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def dagger(a):
    return a.conj().swapaxes(-1, -2)


def wall_filter():
    total = 0
    for n in (2, 3, 4):
        for shift in range(35):
            x, y = np.indices((n, n))
            X = ((x+1)*(y+3+shift)+x+2*shift+y*y) % 11
            X = X / max(1, np.linalg.norm(X))
            p, s, qt = np.linalg.svd(X)
            if not s[0]:
                continue
            a, b = abs(p[:, 0]), abs(qt[0])
            near(a @ X @ b, s[0])
            B = (p*s) @ p.T
            T = (qt.T*s) @ qt
            h = (a+b)/2
            psi = s[0] * np.outer(h, h)
            assert np.linalg.eigvalsh((B+T)/2-psi).min() >= -1e-12
            assert np.sum(X*psi) >= s[0]**2/4-1e-12
            threshold = 16/s[0]**2
            assert (X**2)[X <= threshold*psi].sum() >= s[0]**4/256
            total += 1
    return total


def arm_event():
    """Exact joint distributions for independent repeats, with a varying common base."""
    count = 0
    words = ((F(-1), F(0)), (F(0), F(1)), (F(-1, 2), F(1)),
             (F(1), F(1)), (F(1), F(-1)))
    # The base letters are equally likely. The two arms have the same conditional law.
    for (f, g), p0, p1, n in product(product(words, repeat=2),
                                      (F(1, 4), F(1, 2)), (F(1, 3), F(3, 4)), (1, 2, 3)):
        probs = ((1-p0, p0), (1-p1, p1))
        mean = lambda r, x: sum(probs[r][j]*x[j] for j in range(2))
        mu = [mean(r, f) for r in range(2)]
        c = sum(z*z for z in mu)/2
        m = sum(mu[r]*mean(r, g) for r in range(2))/2
        t = F(1, 4)
        sums = [F(0)]*6
        for base in product(range(2), repeat=n):
            avg0 = sum(mu[r]**2 for r in base)/n
            pa, ea, eb = F(0), F(0), F(0)
            for sample in product(range(2), repeat=n):
                weight = F(1)
                va = vb = F(0)
                for r, j in zip(base, sample):
                    weight *= probs[r][j]
                    va += mu[r]*f[j]/n
                    vb += mu[r]*g[j]/n
                ea += weight * (va-c)**2
                eb += weight * (vb-m)**2
                if max(abs(avg0-c), abs(va-c), abs(vb-m)) <= t:
                    pa += weight
            sums[0] += (avg0-c)**2 / 2**n
            sums[1] += ea / 2**n
            sums[2] += eb / 2**n
            sums[3] += pa / 2**n
            sums[4] += pa**2 / 2**n
            sums[5] += (1-pa) / 2**n
        assert max(sums[:3]) <= F(1, n)
        assert sums[4] >= sums[3]**2
        assert t**2*sums[5] <= sum(sums[:3])
        count += 1
    return count


def centered():
    """PCH13 for a positive mixture with conditioning on a common finite base."""
    count = 0
    for a, b, x, y, t in product(range(1, 6), range(1, 6), (-1, 0, 1),
                                 (-1, 0, 1), (F(1, 8), F(1, 2), F(1))):
        p, q = F(a, a+b), F(b, a+b)
        law = [[(p if i == j else q)/2 for j in range(2)] for i in range(2)]
        # Add enough identity to ensure a positive quadratic form.
        law = [[(law[i][j]+F(int(i == j), 2))/2 for j in range(2)] for i in range(2)]
        f, g, mu = (F(x), F(y)), (F(1), F(-1)), F(1, 3)
        c, m, target = F(1, 9), F(1, 3), F(-1, 4)
        A = [int(abs(mu*f[i]-c) <= t and abs(mu*g[i]-m) <= t) for i in range(2)]
        W = [(i, j, law[i][j]*A[i]*A[j]) for i, j in product(range(2), repeat=2)]
        Q = sum(w for i, j, w in W)
        assert Q >= (F(sum(A), 2))**2
        hh = sum(w*(f[i]-mu)*(f[j]-mu) for i, j, w in W)
        hg = sum(w*(f[i]-mu)*g[j] for i, j, w in W)
        gg = sum(w*g[i]*g[j] for i, j, w in W)
        ef = sum(w*abs(f[i]*f[j]-c) for i, j, w in W)
        eg = sum(w*abs(f[i]*g[j]-target) for i, j, w in W)
        assert 0 <= hh <= ef+3*t*Q
        assert 0 <= gg <= Q and hg**2 <= hh*gg
        assert abs(hg-(target-m)*Q) <= eg+t*Q
        count += 1
    return count


def affinity():
    """Contractive sum of positive rectangular Kraus terms. Test the two different ends."""
    count = 0
    for n, r, shift in product((2, 3, 4), (1, 2, 3), range(30)):
        x, y = np.indices((n, n))
        A = (2*x+3*y+shift+1) % 7
        B = (4*x*y+2*y+x+shift) % 9
        A = A/np.linalg.norm(A)
        B = B/np.linalg.norm(B)
        u = 1 + (np.arange(n)+shift) % 5
        v = 1 + (np.arange(n)+shift*2) % 7
        u, v = u/np.linalg.norm(u), v/np.linalg.norm(v)
        raw = [(x*(y+1)+x+y+shift+j) % 9 for j in range(r)]
        norm = np.linalg.norm(sum(np.kron(x, x) for x in raw), ord=2)
        if not norm:
            continue
        mats = [x/np.sqrt(norm) for x in raw]
        H = 1.25
        # Left and right cut events can be selected independently.
        X = np.roll(A.T, 1, axis=1)
        Y = np.roll(B.T, 1, axis=0)
        left = X*(X <= H*np.outer(u, u))
        right = Y*(Y <= H*np.outer(v, v))
        aff = bound = cost = 0
        for M in mats:
            first, second = M*(left @ M @ B.T), M*(A @ M @ right.T)
            upper1 = H*M*np.outer(u, B@M.T@u)
            upper2 = H*M*np.outer(A@M@v, v)
            near(upper1, H*M*(np.outer(u, u) @ M @ B.T))
            near(upper2, H*M*(A @ M @ np.outer(v, v)))
            assert np.all(first <= upper1+1e-12) and np.all(second <= upper2+1e-12)
            a = np.sqrt(first*second).sum()
            w = u @ M @ v
            z = (A@M@v) @ M @ (B@M.T@u)
            assert a*a <= H*H*w*z+1e-12
            aff += a
            bound += H*np.sqrt(w*z)
            cost += w*w
        assert aff <= bound+1e-11 and bound**4 <= H**4*cost+1e-10
        count += 1
    return count


def shift(n, i):
    return np.roll(np.eye(n), i, axis=0)


def contour():
    """Explicit product of a shift and a permutation action, with two rows per phase."""
    cases = entries = 0
    for n, q in product((1, 2, 3, 4, 5), (3, 4, 6)):
        size = n*q
        r = 2*n
        mix = np.array([[1, np.sqrt(q-1)], [np.sqrt(q-1), -1]])/np.sqrt(q)
        basis = (np.eye(q)/np.sqrt(q), (np.ones((q, q))-np.eye(q))/np.sqrt(q*(q-1)))
        X = np.array([np.kron(shift(n, i)/np.sqrt(n), b)
                      for i in range(n) for b in basis])
        U = np.kron(np.exp(2j*np.pi*np.outer(np.arange(n), np.arange(n))/n)
                    /np.sqrt(n), mix)
        near(U.conj().T @ U, np.eye(r))
        Z = np.einsum("ia,ixy->axy", U, X, optimize=True)
        near(dagger(Z), Z)
        assert np.linalg.eigvalsh(Z).min() > -1e-12
        near(np.einsum("aij,bji->ab", Z, Z), np.eye(r))
        atom = np.array([(z@z@z).trace().real for z in Z])/np.sqrt(r)
        near(atom, np.tile([1, 1/np.sqrt(q-1)], n)/np.sqrt(r))
        pairs = (dagger(X[:, None]) @ dagger(X[None, :])).reshape(r*r, size, size)
        N = np.einsum("aij,bji->ab", pairs, X)/np.sqrt(r)
        W = np.einsum("ia,ja->ija", U, U).reshape(r*r, r)
        near(N, (W*atom) @ dagger(U))
        assert N.min() >= -1e-13
        H = N @ N.T
        near(H, (W*(atom**2)) @ dagger(W))
        P = W[:, ::2] @ dagger(W[:, ::2])
        near(P @ P, P)
        near(P @ H, P/r)
        assert P.real.min() >= -1e-12
        Q = np.einsum("ijkj->ik", P.reshape((r,)*4))
        Ntop = N @ Q
        d = U[:, 0].real
        g = np.arange(r)//2
        law = (g[:, None, None]+g[None, :, None]-g[None, None, :]) % n == 0
        near(Ntop.reshape((r,)*3),
             (n/np.sqrt(r))*np.einsum("i,j,k->ijk", d, d, d)*law)
        merge = np.sqrt(n)*d[:, None]*(g[:, None] == np.arange(n))
        near(merge.T @ merge, np.eye(n))
        compressed = np.kron(merge, merge).T @ Ntop @ merge
        near(compressed.reshape((n,)*3), law[::2, ::2, ::2]/np.sqrt(n*r))
        for t0 in range(n):
            if 2*t0 % n:
                continue
            index = (np.arange(r)+2*t0) % r
            eps = np.exp(2j*np.pi*t0*g/n)
            near(U[index], U*eps)
            near(eps**2, np.ones_like(eps))
        # A nontrivial, generally nonsymmetric half-kernel, with the exact adjoint orientation.
        perm = np.eye(q)[np.roll(np.arange(q)[::-1], 1)]
        M = np.kron(shift(n, 1), perm)
        R = []
        for a in range(r):
            rank = 1 if a % 2 == 0 else q-1
            T = Z[a] * (rank**0.25)
            near(T @ T, Z[a])
            R.append(T @ M @ T)
        z = sum(np.linalg.norm(t)**2 for t in R)
        near(z, r)
        v = np.array([np.trace((t@t.conj().T)@(t@t.conj().T)).real/z for t in R])
        near(v, atom**2)
        right = (X[:, None] @ M @ X[None, :] @ M.T).reshape((r*r, size, size))
        left = (dagger(X[:, None]) @ M @ dagger(X[None, :]) @ M.T).reshape(
            (r*r, size, size))
        path = np.einsum("aij,bji->ab", left, right)/z
        near(path, H)
        cases += 1
        entries += r**4
    return cases, entries


def signs():
    """Only a fourth-order projection has been imposed on this deliberate sign test."""
    n = 4
    U = np.exp(2j*np.pi*np.outer(np.arange(n), np.arange(n))/n)/np.sqrt(n)
    U *= np.array([1, 1, -1, 1])
    Z = np.einsum("ia,ja->ija", U, U).reshape(n*n, n)
    P, N = Z @ dagger(Z), Z @ dagger(U)
    assert P.real.min() >= -1e-12
    assert N.real.min() < -0.2
    near(P @ P, P)
    near(U[(-np.arange(n)) % n], U.conj())
    near(U[:, (-np.arange(n)) % n], U.conj())
    return 1


def crossed_words():
    """Mixed singular-vector words PCH27-28, including rank > 1 and complex phases."""
    total = 0
    for n, q in product((2, 3, 4), (3, 4)):
        m = n*q
        chars = np.exp(2j*np.pi*np.outer(np.arange(n), np.arange(n))/n)/np.sqrt(n)
        M = np.kron(shift(n, 1), np.eye(q)[::-1, :])
        Z, roots = [], []
        for h in chars.T:
            A = np.outer(h, h.conj())
            for B, rank in ((np.ones((q,q))/q, 1), (np.eye(q)-np.ones((q,q))/q, q-1)):
                Z.append(np.kron(A, B)/np.sqrt(rank))
                roots.append(Z[-1]*rank**0.25)
        R = [T @ M @ T for T in roots]
        z = sum(np.linalg.norm(x)**2 for x in R)
        rows, cols, densities = [], [], []
        for a, T in enumerate(roots):
            x, s, yt = np.linalg.svd(R[a])
            sub = s > 1e-9
            x, s, y = x[:, sub], s[sub], yt[sub].conj().T
            u, v = T @ x, T @ y
            rows.append((x, u*s/np.sqrt(z), s))
            cols.append((y, v*s/np.sqrt(z), s))
            eta = M*((u.conj()*(s**3)) @ v.T)/z
            densities.append(eta)
            near(eta.sum(), np.sum(s**4)/z)
            test = np.fromfunction(lambda i, j: (i+2*j+1) % 3, (m, m))/2
            near((test*eta).sum(),
                 np.trace(T @ (M*test) @ T @ dagger(R[a]) @ R[a] @ dagger(R[a]))/z)
        for a, b in product(range(2*n), range(0, 2*n, 2)):
            x, u, s = rows[a]
            y, v, t = cols[b]
            A, B = np.linalg.norm(u, axis=1), np.linalg.norm(v, axis=1)
            C = (M*np.outer(A, B)).sum()
            F0 = np.einsum("ir,js->rsij", u/A[:, None], v.conj()/B[:, None])
            near((abs(F0)**2).sum(axis=(0,1)), np.ones_like(M))
            RF = roots[a] @ (M*F0) @ roots[b]
            val = sum(s[j]*t[k]*(x[:,j].conj() @ RF[j,k] @ y[:,k])/z
                      for j, k in product(range(len(s)), range(len(t))))
            near(val, C)
            assert C**2 <= np.linalg.norm(RF)**2 + 1e-12
            if a % 2 == 0:
                near(densities[a], densities[b])
                assert np.linalg.norm(RF)**2 + 1e-12 >= (1/z)**2/(2*n)
            total += 1
    return total


def finite_orbits():
    count = 0
    for p in (3, 7, 11, 19, 23, 31, 43):
        m = (p-1)//2
        H = sorted({x*x % p for x in range(1, p)})
        labels = np.array([0]+[1 if x in H else -1 for x in range(1, p)])
        D = labels[(np.arange(p)[:, None]-np.arange(p)[None, :]) % p]
        I, J = np.eye(p), np.ones((p, p))
        assert (D.T == -D).all()
        near(D @ D.T, p*I-J)
        X = np.stack([I/np.sqrt(p), (D == 1)/np.sqrt(p*m), (D == -1)/np.sqrt(p*m)])
        Z = np.stack([J/p]+[(I-J/p+sign*1j*D/np.sqrt(p))/(2*np.sqrt(m))
                             for sign in (1, -1)])
        near(np.einsum("aij,bji->ab", Z, Z), np.eye(3))
        assert np.linalg.eigvalsh(Z).min() >= -1e-12
        U = np.einsum("aij,bij->ab", X, Z)
        near(dagger(U) @ U, np.eye(3))
        near(U[0], [1/np.sqrt(p), np.sqrt(m/p), np.sqrt(m/p)])
        near(U[1], [np.sqrt(m/p), -0.5/np.sqrt(p)+0.5j, -0.5/np.sqrt(p)-0.5j])
        near(U[2], U[1].conj())
        near(np.linalg.norm(X, axis=(1, 2), ord=2)**2, [1/p, m/p, m/p])
        for a, b in product(H, range(p)):
            perm = (a*np.arange(p)+b) % p
            assert np.array_equal(D[np.ix_(perm, perm)], D)
            count += 1
    return count


def plaquette_transfers():
    """Enumerate PCH33 directly along both axes. All weights are integer before division."""
    totals = [0, 0]
    for p, N in ((3, 2), (3, 3), (3, 4), (7, 2)):
        H = sorted({x*x % p for x in range(1, p)})
        m = len(H)
        E = p*m
        h = np.array(list(product(product(H, range(p)), repeat=N)))
        a, b = h[:, :, 0], h[:, :, 1]
        z = np.array(list(product(range(p), repeat=N)))
        nh, nz = len(a), len(z)
        # epsilon=1/3, so the scaled face weights are 1 and 1+2*p*m.
        X = np.zeros((nz, nz), dtype=np.int64)
        ea = a == np.roll(a, -1, axis=1)
        db = np.roll(b, -1, axis=1)-b
        for i, zi in enumerate(z):
            need = (a*zi+db) % p
            good = ea[:, None, :] & (need[:, None, :] == z[None, :, :])
            X[i] = np.prod(1+2*E*good, axis=2).sum(axis=0)
        marker = np.array([0]+[1 if x in H else -1 for x in range(1, p)])
        label = marker[z.sum(axis=1) % p]
        orb = (label[:, None] == label)
        orb = orb / orb.sum(axis=1)[:, None]
        r = (2/3)**N
        near(X/(nz*nh*3**N), m*r*orb+(1-r)/nz)
        totals[0] += nz**2
        T = np.zeros((nh, nh), dtype=np.int64)
        for i in range(nh):
            need = (a[i]*z-np.roll(z, -1, axis=1)-b[i]) % p
            good = ((a == a[i])[:, None, :] &
                    ((need[None, :, :]+b[:, None, :]) % p == 0))
            T[i] = np.prod(1+2*E*good, axis=2).sum(axis=1)
        full = np.all(a[:, None, :] == a[None, :, :], axis=2)
        A = np.prod(a, axis=1) % p
        B = sum(b[:, j]*np.prod(a[:, j+1:], axis=1, dtype=int) for j in range(N)) % p
        P = full*m**N*np.where(A[:, None] == 1, p*(B[:, None] == B), 1)/nh
        near(P @ P, P)
        near(np.trace(P), 3*m**N)
        actual = T/(nz*nh*3**N)
        expected = r*P
        for mask in product((0,1), repeat=N):
            if sum(mask) == N:
                continue
            sub = a[:, np.array(mask, dtype=bool)]
            agree = np.all(sub[:, None, :] == sub[None, :, :], axis=2)
            expected += (2*m)**sum(mask)/3**N*agree/nh
        near(actual, expected)
        assert np.linalg.eigvalsh(actual-r*P).min() > -1e-10
        near(actual.sum(axis=1), 1)
        totals[1] += nh**2
    return tuple(totals)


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
    found = re.findall(r"'Pinch255\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    found.extend((name, "") for name in re.findall(
        r"'Pinch255\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert sorted(name for name, _ in found) == sorted(names) and len(names) == len(set(names))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)
    print("PCH Lean", len(names))


if __name__ == "__main__":
    for test in (wall_filter, arm_event, centered, affinity, contour, signs, crossed_words,
                 finite_orbits, plaquette_transfers):
        print("PCH", test.__name__, test())
    if "--lean" in sys.argv:
        lean()

