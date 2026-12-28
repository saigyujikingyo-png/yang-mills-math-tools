"""GRD. Independent finite matrix checks, no Wilson limits or sampling."""
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Grading259\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Grading259\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(expected) == len(set(expected)) == 45
    assert sorted(name for name, _ in results) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('GRD Lean declarations', len(expected))


def close(x, y, atol=2.e-12):
    np.testing.assert_allclose(x, y, atol=atol, rtol=1.e-11)


def adj(M):
    return np.swapaxes(M.conj(), -1, -2)


def fourier(n):
    i = np.arange(n)
    return np.exp(2j*np.pi*np.outer(i, i)/n)/np.sqrt(n)


def coefficient(x, z, m):
    return z*np.sum(x**(m/2), axis=-1)


def square_or_rectangle():
    """Direct raw wall calculations with several controls, complex columns and masks."""
    rng = np.random.default_rng(259001)
    counts = [0, 0, 0, 0]
    for n in range(2, 7):
        U = fourier(n)
        ids = np.arange(n)
        close(U.conj(), U[-ids])
        close(U.conj(), U[:, -ids])
        if n % 2 == 0:
            close(U[(ids+n//2) % n], U*((-1)**ids))
        # Unnormalised Lebesgue integrals over c become sums over these three cells.
        controls = [(0.13, 0.25, 0.17), (0.35, 0.46, 0.49), (0.52, 0.53, 0.85)]
        for rectangular in (False, True):
            L = np.zeros(n)
            moments = np.zeros((12, n))
            for p, t, angle in controls:
                W = np.array([[1., t], [t, 0.65]])
                W /= np.linalg.norm(W)
                if rectangular:
                    # Real coisometry, keeps the squared singular values.
                    W = W @ np.kron(np.eye(2), [[np.cos(angle), np.sin(angle)]])
                Z = np.stack([np.sqrt(p)*np.kron(np.outer(u, u.conj()), W) for u in U.T])
                raw_c = np.einsum('ia,ars->irs', U.conj(), Z)
                close(raw_c.imag, 0.)
                raw = np.maximum(0., raw_c.real)
                raw[raw < 1.e-15] = 0.
                close(np.einsum('ia,irs->ars', U, raw), Z)
                flat = raw.reshape(n, -1)
                close(flat @ flat.T, p*np.eye(n))
                for a, b in product(ids, repeat=2):
                    if a != b:
                        close(adj(Z[a]) @ Z[b], 0.)
                        close(Z[a] @ adj(Z[b]), 0.)
                z = np.sum(raw**2)
                close(z, n*p)
                x = np.linalg.svd(Z, compute_uv=False)**2/z
                L += z*x[:, 0]
                for m in range(3, 12):
                    moments[m] += coefficient(x, z, m)
                K = raw[:, None] @ adj(raw[None, :])/z
                indices = list(product(ids, repeat=2))
                D = np.array([(j-i) % n for i, j in indices])
                families = [(K.reshape((n*n, 2*n, 2*n)), D,
                             np.stack([U[i].conj()*U[j] for i, j in indices]), 2)]
                if not rectangular:
                    assert np.min(np.linalg.eigvalsh(Z)) > -1.e-12
                    families.append((adj(raw)/np.sqrt(z), ids, U, 1))
                for ops, deg, rows, length in families:
                    assert np.min(ops) >= 0.
                    assert np.max(np.linalg.svd(ops, compute_uv=False)) <= 1.+1.e-13
                    R = np.einsum('krt,brs,lst->bkl', raw, ops, raw, optimize=True)
                    coeff = coefficient(x, z, 2+length)
                    close(R, (U[None, :, :]*(rows*coeff)[:, None, :]) @ adj(U))
                    for op, d, rr in zip(ops, deg, R):
                        close(rr[(ids[None, :]-ids[:, None]) % n != d], 0.)
                        counts[0] += 1
                    # Products on ONE wall, without a leading projection.
                    for q in range(2, 5):
                        for _ in range(6):
                            labels = rng.integers(0, len(ops), q)
                            op = np.eye(len(ops[0]))
                            for label in labels:
                                op = op @ ops[label]
                            direct = np.einsum('krt,rs,lst->kl', raw, op, raw, optimize=True)
                            diag = coefficient(x, z, 2+q*length)*np.prod(rows[labels], axis=0)
                            close(direct, (U*diag) @ adj(U))
                            counts[1] += 1
                    # Matrix elements with two independent multipliers of the raw states.
                    shape = Z[0].shape
                    f = rng.uniform(size=shape)*np.exp(2j*np.pi*rng.uniform(size=shape))
                    g = rng.uniform(size=shape)*np.exp(2j*np.pi*rng.uniform(size=shape))
                    left, right = Z*f, Z*g
                    M = right @ adj(left)
                    masks = ops*rng.uniform(size=ops.shape)
                    vals = np.einsum('art,brs,ast->ba', left.conj(), masks, right,
                                     optimize=True)
                    close(vals, np.einsum('brs,asr->ba', masks, M))
                    for k in ids:
                        pi = (ids+k) % n
                        phase = np.exp(2j*np.pi*k*deg/n)
                        close(vals[:, pi], phase[:, None]*vals)
                        weighted = ops[:, None]*np.abs(
                            M[pi] - phase[:, None, None, None]*M)
                        # M has indices (b,a), whereas the masks have (a,b).
                        close(adj(ops)[:, None]*np.abs(
                            M[pi] - phase[:, None, None, None]*M), 0.)
                        if n >= 3 and k == 1:
                            assert np.max(weighted) > 1.e-9  # Catch a transposition error.
                        counts[2] += len(ops)
                Wdeg = np.stack([sum(K[i, (i+d) % n] for i in ids) for d in ids])
                Wtotal = Wdeg.sum(axis=0)
                close(Wtotal, Wdeg.max(axis=0))
                dmax = Wdeg.argmax(axis=0)
                rho = Z @ adj(Z)
                for k in ids:
                    close(rho[(ids+k) % n], np.exp(-2j*np.pi*k*dmax/n)*rho)
                R = np.einsum('krt,ijrs,lst->ijkl', raw, K, raw, optimize=True)
                KK = z*np.einsum('ijrs,klrs->ijkl', K, K, optimize=True)
                close(KK, R.transpose(1, 0, 3, 2))
                counts[3] += n**4
            for m in range(3, 12):
                assert np.all(moments[m] >= n**(1-m/2)*L**(m/2)-1.e-13)
                assert np.all(moments[m] <= np.sqrt(L)+1.e-13)
            assert np.all(moments[4] <= L+1.e-13)
    return tuple(counts)


def lower_table(n, both_cosets, signed):
    """Fourier highest layer and smaller orbits on half of the row classes."""
    N = n//2
    assert n == 2*N and (N % 2 == 1 if both_cosets else N % 2 == 0)
    copies = np.array([2 if both_cosets or g % 2 == 0 else 1 for g in range(n)])
    rows = [(g, t) for g in range(n) for t in range(copies[g])]
    G = np.array([g for g, t in rows])
    T = np.array([t for g, t in rows])
    t0 = 0 if both_cosets else N
    sigma = [rows.index(((-g) % n, t)) for g, t in rows]
    tau = [rows.index(((g+t0) % n, 1-t if both_cosets else t)) for g, t in rows]
    Utop = fourier(n)[G]/np.sqrt(copies[G, None])
    if signed:
        Utop[:, [1, -1]] *= -1
    pieces = [Utop]
    for c in ([0, N] if both_cosets else [0]):
        ids = (G-c) % 2 == 0
        H = ((G[ids]-c)//2) % N
        low = np.zeros((len(rows), N), complex)
        low[ids] = (-1)**T[ids, None]*fourier(N)[H]/np.sqrt(2)
        pieces.append(low)
    U = np.column_stack(pieces)
    assert U.shape == (len(rows), len(rows))
    labels = np.concatenate([np.arange(w.shape[1]) for w in pieces])
    orbits, start = [], 0
    for piece in pieces:
        orbits.append(np.arange(piece.shape[1])+start)
        start += piece.shape[1]
    pi = [np.concatenate([np.roll(ids, -k) for ids in orbits]) for k in range(n)]
    zeta = np.concatenate([ids[-np.arange(len(ids))] for ids in orbits])
    signs = ((-1)**labels if t0 else
             np.concatenate([np.ones(n), -np.ones(len(rows)-n)]))
    close(adj(U) @ U, np.eye(len(rows)))
    close(U[sigma], U.conj())
    close(U[:, zeta], U.conj())
    close(U[tau], U*signs)
    return U, G, pi, orbits, zeta, signs, t0


def stabilizers():
    """Algebraic tests only. Both signs occur in the two-column construction."""
    rng = np.random.default_rng(259002)
    counts = [0, 0, 0, 0, 0]
    for n in (4, 6, 8, 10, 12):
        both = n % 4 == 2
        for single in ((False,) if both else (False, True)):
            U, G, pi, orbits, zeta, eps, t0 = lower_table(n, both, not single)
            r = len(U)
            w = np.r_[np.ones(n), np.full(r-n, .24)]
            QT = U[:, :n] @ adj(U[:, :n])
            d0 = np.abs(U[:, 0])
            close(QT, n*np.outer(d0, d0)*(G[:, None] == G[None, :]))
            if single:
                rows = U
                degree = G
            else:
                rows = (U[:, None].conj()*U[None, :]).reshape(r*r, r)
                degree = ((G[None, :]-G[:, None]) % n).ravel()
            coords = rows*w
            close(adj(coords) @ coords, np.diag(w**2))
            R = (U[None, :, :]*coords[:, None, :]) @ adj(U)
            close(R.imag, 0.)
            assert np.min(R.real) > -1.e-12
            mask = (G[None, None, :]-G[None, :, None]-degree[:, None, None]) % n != 0
            close((R @ QT)[mask], 0.)
            close(R[mask], 0.)
            assert np.min((R @ QT).real[~mask]) > .0001
            counts[0] += R.size
            for k in range(n):
                P = pi[k]
                phase = np.exp(2j*np.pi*k*G/n)
                close(zeta[P], pi[-k][zeta])
                close(eps[P], np.exp(2j*np.pi*k*t0/n)*eps)
                close(coords[:, P], np.exp(2j*np.pi*k*degree/n)[:, None]*coords)
                bound = np.sum((phase[:, None]*U).conj()*U[:, P], axis=0)
                close(bound**2, 1.)
                close(phase[:, None]*U*bound, U[:, P])
                if single:
                    close(bound, 1.)
                else:
                    counts[1] += np.sum(bound.real < 0)
                for j in range(n):
                    close(pi[j][P], pi[(j+k) % n])
                counts[2] += 1
            for O in orbits:
                if t0:
                    close(np.sum(eps[O]), 0.)
                for a in O:
                    g = G[np.abs(U[:, a]) > 1.e-9]
                    mass = np.bincount(G, weights=np.abs(U[:, a])**2, minlength=n)
                    base = 0 if single else g[0]
                    annihilator = [k for k in range(n) if np.all(k*(g-base) % n == 0)]
                    assert annihilator == [k for k in range(n) if pi[k][a] == a]
                    assert sorted({p[a] for p in pi}) == O.tolist()
                    assert len(annihilator)*len(O) == n
                    close(mass, np.array([all(k*(u-base) % n == 0 for k in annihilator)
                                          for u in range(n)])/len(O))
                    counts[3] += 1
            # Polynomial germs in t=s-4, identical multipliers only within an orbit.
            for O in orbits:
                poly = rng.normal(size=(len(coords), 2))+1j*rng.normal(size=(len(coords), 2))
                for _ in range(65):
                    ids = rng.integers(0, len(coords), rng.integers(1, 6))
                    multidegree = degree[ids].sum() % n
                    z = coords[np.ix_(ids, O)]
                    for t in (0., -.37, .23):
                        vals = z*(1.+poly[ids] @ np.array([t, t*t]))[:, None]
                        if multidegree:
                            close(np.prod(vals, axis=0).sum(), 0.)
                        for k in (1, n-1):
                            twist = np.exp(2j*np.pi*k*degree[ids]/n)
                            close(np.prod(vals*twist[:, None], axis=0).sum(),
                                  np.prod(vals, axis=0).sum())
                        counts[4] += 1
    assert counts[1] > 0
    return tuple(map(int, counts))


def support_phases():
    """Solve all cyclic phase equations over n-th roots, n up to six."""
    counts = [0, 0, 0]
    for n in range(2, 7):
        U = fourier(n)
        ids = np.arange(n)
        for single in (False, True):
            phases = np.array(list(product(range(n), repeat=n)))
            if not single:
                phases = phases[phases[:, 0] == 0]
            counts[0] += len(phases)
            if single:
                R = np.einsum('ia,ja,ka->ijk', U, U, U.conj())
                for i, j, k in zip(*np.where(R.real > .0001)):
                    phases = phases[(phases[:, i]+phases[:, j]-phases[:, k]) % n == 0]
            else:
                R = np.einsum('ia,ja,ka,la->ijkl', U.conj(), U, U, U.conj())
                for i, j, k, l in zip(*np.where(R.real > .0001)):
                    phases = phases[(phases[:, j]+phases[:, k]-phases[:, i]-phases[:, l]) % n == 0]
            close(phases, np.outer(ids, ids) % n)
            counts[1+int(single)] += len(phases)
    return tuple(counts)


def labelled_towers():
    """Degeneracy, positive-root projections and an unreachable spectator."""
    rng = np.random.default_rng(259003)
    counts = [0, 0]
    for n in (2, 3, 5):
        roots = np.array([1., .77, .77, .77, .61, .61])
        p = np.array([0, -1, -1, 1, 0, 1])
        d = len(roots)
        # This spectator has the same labels as two reachable states in each tower.
        joint = np.r_[(np.tile(roots, n) == .77) & (np.tile(p, n) == -1), True]
        V = np.linalg.qr(rng.normal(size=(n*d+1, n*d+1))+
                         1j*rng.normal(size=(n*d+1, n*d+1)))[0]

        def lift(M, degree=0, spectator=0.):
            block = np.diag(np.exp(2j*np.pi*np.arange(n)*degree/n))
            full = np.zeros((n*d+1, n*d+1), complex)
            full[:-1, :-1] = np.kron(block, M)
            full[-1, -1] = spectator
            return V @ full @ adj(V)

        H = lift(np.diag(roots), spectator=.77)
        tr = lift(np.diag(np.exp(.71j*p)), spectator=np.exp(-.71j))
        # Exact interpolation on whole joint clusters, with no constant heat term.
        I = np.eye(n*d+1)
        R = H/.77 @ ((H-I)/(.77-1.)) @ ((H-.61*I)/(.77-.61))
        q = np.exp(-.71j)
        R = R @ ((tr-I)/(q-1.)) @ ((tr-np.conj(q)*I)/(q-np.conj(q)))
        close(R, (V*joint) @ adj(V))
        assert np.linalg.matrix_rank(R, tol=1.e-9) == 2*n+1
        words = [lift(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d))) for _ in range(4)]
        F = lift(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)), degree=1)
        bases = V[:, 0:n*d:d]
        A = np.stack([R @ W @ bases for W in words], axis=2).transpose(1, 0, 2)
        for a, b in product(range(n), repeat=2):
            direct = adj(A[a]) @ A[b]
            close(direct, adj(A[0]) @ A[0] if a == b else 0.)
            assert np.linalg.matrix_rank(direct, tol=1.e-9) == 2*(a == b)
            close(adj(A[a]) @ F @ A[a],
                  np.exp(2j*np.pi*a/n)*(adj(A[0]) @ F @ A[0]))
            counts[0] += 1
        assert np.linalg.matrix_rank(np.column_stack(list(A)), tol=1.e-9) == 2*n
        counts[1] += 1
    return tuple(counts)


def fixed_insertion():
    """Independent shifts of four words on either side of one fixed operator."""
    rng = np.random.default_rng(259004)
    counts = [0, 0]
    p = np.array([0, -1, 1, 0, -1])
    d = len(p)
    freq = np.arange(-2, 3)
    nodes = .071 + np.arange(5)/9
    phases = np.exp(2j*np.pi*np.outer(nodes, p))
    Vand = np.exp(2j*np.pi*np.outer(nodes, freq))
    inv = np.linalg.inv(Vand)
    for _ in range(7):
        W = (rng.normal(size=(5, d, d))+1j*rng.normal(size=(5, d, d)))/d
        rotated = [phases[:, :, None]*M*phases.conj()[:, None, :] for M in W]
        vals = np.einsum('ti,uij,jk,vkl,wl->tuvw',
                         rotated[0][:, 0, :], rotated[1], W[2],
                         rotated[3], rotated[4][:, :, 0], optimize=True)
        byfreq = np.einsum('at,bu,cv,dw,tuvw->abcd', inv, inv, inv, inv, vals,
                           optimize=True)
        target = np.zeros_like(byfreq)
        for i, j, k, l in product(range(d), repeat=4):
            a, b, c, e = -p[i], p[i]-p[j], p[k]-p[l], p[l]
            assert (-a, -a-b, c+e, e) == (p[i], p[j], p[k], p[l])
            target[a+2, b+2, c+2, e+2] += W[0, 0, i]*W[1, i, j]*W[2, j, k]*W[3, k, l]*W[4, l, 0]
            counts[0] += 1
        close(byfreq, target, atol=5.e-11)
        counts[1] += byfreq.size
    return tuple(counts)


def positive_kernels():
    """Finite analogues of the neighbourhood and coordinate arguments in GRD31."""
    rng = np.random.default_rng(259005)
    counts = [0, 0, 0, 0]
    for d in (3, 6, 9, 15):
        for gauge in (False, True):
            mu = rng.random(d)
            mu /= mu.sum()
            P = rng.uniform(size=(d, d))
            P = P+P.T
            np.fill_diagonal(P, 0.)
            P += np.diag(P.sum(axis=1)+.1)
            P /= np.linalg.norm(P)
            theta = rng.uniform(size=(d, d))
            if gauge:
                theta = np.broadcast_to(theta[0], theta.shape)
            Q = P*np.exp(2j*np.pi*(theta-theta.T))
            close(np.abs(Q), P)
            # P,Q are matrices in an orthonormal basis. The kernel on mu has
            # (a,b) entry P[a,b]/sqrt(mu[a]*mu[b]).
            nu = (mu+np.diag(P@P)+np.diag(Q@Q).real)/3
            close(nu.sum(), 1.)
            for M in (P, Q):
                vals, V = np.linalg.eigh(M)
                vals, V = vals[::-1], V[:, ::-1]
                assert np.min(vals) > 0.
                coord = V*vals/np.sqrt(nu[:, None])
                assert np.max(np.abs(coord)) <= np.sqrt(3)+1.e-13
                X = coord/vals
                close(adj(X) @ (nu[:, None]*X), np.eye(d))
                moved = (X*vals) @ adj(X)
                old = M/np.sqrt(np.outer(mu, mu))
                close(moved, old*np.sqrt(np.outer(mu/nu, mu/nu)))
                tests = np.tanh(coord @ rng.normal(size=d)).real
                refs = np.cos(coord[:, 0].real)
                direct = (tests*nu) @ moved @ (refs*nu)
                for rank in range(1, d):
                    partial = (X[:, :rank]*vals[:rank]) @ adj(X[:, :rank])
                    err = direct-(tests*nu) @ partial @ (refs*nu)
                    allowed = np.max(np.abs(tests))*np.max(np.abs(refs))/np.sqrt(rank+1)
                    assert abs(err) <= allowed+1.e-11
                    for power in range(2, 8):
                        tail = (vals[rank:]**power).sum()
                        if power == 2:
                            assert tail <= vals[rank]*vals.sum()+1.e-13
                        else:
                            assert tail <= (rank+1)**(-(power-2)/2)+1.e-13
                        counts[0] += 1
                    counts[1] += 1
            for m in range(3, 9):
                P1 = np.linalg.matrix_power(P, m-1)
                Q1 = np.linalg.matrix_power(Q, m-1)
                defect = P*P1.T-Q*Q1.T
                assert defect.real.min() > -1.e-12
                close(defect.sum(), np.trace(P @ P1)-np.trace(Q @ Q1))
                if gauge:
                    close(defect, 0.)
                    close(np.trace(P1), np.trace(Q1))
                U, V = P/np.sqrt(mu), Q/np.sqrt(mu)
                for x in range(d):
                    dP, dQ = P1[x, x]/mu[x], Q1[x, x].real/mu[x]
                    assert dP >= dQ-1.e-12
                    dist = np.maximum(np.linalg.norm(U-U[:, [x]], axis=0),
                                      np.linalg.norm(V-V[:, [x]], axis=0))
                    for size in (1, 2, min(4, d)):
                        E = np.argsort(dist)[:size]
                        eps = dist[E].max()
                        one = np.sqrt(mu)*(dist <= eps)
                        B = one @ P @ one
                        C = one @ Q @ one
                        assert B > 0. and abs(C.imag) < 1.e-12 and 0. <= C.real <= B+1.e-12
                        local = defect[np.ix_(dist <= eps, dist <= eps)].real.sum()
                        c = 2*eps*(np.linalg.norm(U[:, x])+np.linalg.norm(V[:, x])+eps)
                        assert dP <= dQ+c+local/B+1.e-10
                        counts[2] += 1
                counts[3] += 1
    return tuple(counts)


def two_atoms(A, B):
    close(np.abs(B), A)
    assert min(np.linalg.eigvalsh(A).min(), np.linalg.eigvalsh(B).min()) > 0.
    plus = np.ones((2, 2))/2.
    minus = np.eye(2)-plus
    Z0 = np.kron(A, plus)/np.linalg.norm(A)
    Z1 = np.kron(B, minus)/np.linalg.norm(B)
    close(Z0 @ Z1, 0.)
    X, Y = (Z0+Z1)/np.sqrt(2.), (Z0-Z1)/np.sqrt(2.)
    assert min(np.min(X), np.min(Y)) > -1.e-13
    close(X*Y, 0.)
    close([np.linalg.norm(X), np.linalg.norm(Y)], 1.)
    return Z0, Z1


def delayed_drop():
    """Integer cycle walk counts and two independent delayed drops."""
    counts = [0, 0, 0]
    moments = {}
    for n in range(4, 21):
        I = np.eye(n, dtype=object)
        A = 3*I+np.roll(I, 1, axis=1)+np.roll(I, -1, axis=1)
        B = A.copy()
        B[0, -1] = B[-1, 0] = -1
        two_atoms(A.astype(float), B.astype(float))
        a, b = I, I
        for m in range(1, 23):
            a, b = a @ A, b @ B
            diff = a.trace()-b.trace()
            if m < n:
                assert diff == 0
            elif m == n:
                assert diff == 4*n
            else:
                assert diff > 0
            moments[n, m] = (a.trace(), b.trace())
            counts[0] += 1
        counts[1] += 1
    for k, l in ((4, 5), (6, 9), (11, 17), (18, 20)):
        old = set(product(range(2), repeat=2))
        sizes = []
        for m in range(3, 23):
            vals = {(a, b): moments[k, m][a]*moments[l, m][b]
                    for a, b in product(range(2), repeat=2)}
            top = {u for u in vals if vals[u] == max(vals.values())}
            assert top <= old
            assert all((a ^ c, b ^ d) in top for (a, b), (c, d) in product(top, repeat=2))
            sizes.append(len(top))
            old = top
            counts[2] += 1
        assert sizes == [4]*(k-3)+[2]*(l-k)+[1]*(23-l)
    return tuple(counts)


def diffuse_tails():
    """Two endpoint failures. GRD31 at m=3 and the full single-wall GRD38."""
    counts = [0, 0, 0]
    t = .25
    C = 4.+6*t*t
    I = np.eye(3)
    L = np.ones((3, 3))-I
    A, B = I+t*L, I-t*L
    for n in (3, 4, 8, 13, 21, 32):
        p = np.eye(n)/np.sqrt(n)
        close(np.trace(p @ p), 1.)
        close(np.trace(p @ p @ p), 1./np.sqrt(n))

        def repeat(M):
            block = np.eye(1+3*n)
            block[1:, 1:] = np.kron(np.eye(n)/np.sqrt(n), M)
            close(np.sum(block**2), C)
            return block

        Z = two_atoms(repeat(A), repeat(B))
        x = np.linalg.svd(Z, compute_uv=False)**2/2.
        close(x[:, 0], 1./(2.*C))
        delta = np.abs(x[0]-x[1])
        close(2.*delta.sum(), 16./35.)
        for q in (1.25, 1.5, 2., 3.5):
            assert np.sum(delta**q) <= 2.*delta.max()**(q-1)+1.e-13
            counts[0] += 1
        for m in range(3, 15):
            formula = np.array([2.*(1.+n**(1-m/2)*np.trace(np.linalg.matrix_power(M, m)))/
                                (2.*C)**(m/2) for M in (A, B)])
            close(coefficient(x, 2., m), formula)
            counts[1] += 1
        counts[2] += 1
    return tuple(counts)


if __name__ == '__main__':
    for test in (square_or_rectangle, stabilizers, support_phases, labelled_towers,
                 fixed_insertion, positive_kernels, delayed_drop, diffuse_tails):
        print('GRD', test.__name__, test(), flush=True)
    if '--lean' in sys.argv:
        lean()
