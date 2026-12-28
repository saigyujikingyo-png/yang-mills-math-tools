"""ROT. Independent finite checks. No cache, network, sampling of a Wilson history or writes."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt, prod
from pathlib import Path
import os
import random
import re
import subprocess
import sys

for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import numpy as np


def lean():
    path = Path(__file__).resolve().with_name('Audit.lean')
    command = ['elan', 'run', 'leanprover/lean4:v4.32.0', 'lean', '-j2',
               '-DwarningAsError=true', str(path)]
    run = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end='')
    run.check_returncode()
    expected = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    records = re.findall(r"'Rotor260\.(\w+)' depends on axioms: \[([^\]]*)\]", run.stdout)
    records.extend((e, '') for e in re.findall(
        r"'Rotor260\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(expected) == len(set(expected)) == 43
    assert sorted(e for e, _ in records) == sorted(expected)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in records)
    print('ROT Lean', len(records))


def checkclose(a, b, tol=2.e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def packing():
    """Nonsymmetric norm-one-or-less matrices and highly nonuniform private laws."""
    rng = random.Random(26001)
    counts = [0, 0, 0]
    for n in range(2, 9):
        for _ in range(60):
            root = [rng.randint(1, 80) for i in range(n)]
            norm = sum(x*x for x in root)
            m = [Q(x*x, norm) for x in root]
            ks = []
            for p in range(2):
                u, v = [[rng.randint(0, 7) for i in range(n)] for j in range(2)]
                k = sum(x*x for x in u)*sum(y*y for y in v)
                ceil = isqrt(max(k-1, 0))+1
                assert ceil**2 >= k
                ks.append([[Q(a*b, ceil) for b in v] for a in u])
            # Convex combination of two contractions. No assumption of a bounded row sum.
            pi = [[Q(x*y, norm)*(ks[0][i][j]+ks[1][i][j])/2
                   for j, y in enumerate(root)] for i, x in enumerate(root)]
            row = [sum(z)/m[i] for i, z in enumerate(pi)]
            col = [sum(z)/m[i] for i, z in enumerate(zip(*pi))]
            for r in (row, col):
                assert sum(z*z*w for z, w in zip(r, m)) <= 1
            if max(row+col) > 1:
                counts[2] += 1
            thin = [[z/(1+row[i]+col[j]) for j, z in enumerate(r)]
                    for i, r in enumerate(pi)]
            assert all(sum(r) <= z for z, r in zip(m, thin))
            assert all(sum(r) <= z for z, r in zip(m, zip(*thin)))
            for d in range(1, 6):
                f = [[Q(rng.randrange(3*d+1), 3) for j in range(n)] for i in range(n)]
                s, t = (sum(w*h for line, test in zip(law, f) for w, h in zip(line, test))
                        for law in (pi, thin))
                assert s*s <= 3*d*t and t <= s and (s == 0) == (t == 0)
                counts[1] += 1
            counts[0] += 1
    assert counts[2] > 50
    return tuple(counts)


def fibre_cuts():
    """Direct minimum cut computation; pooling two different controls can be wrong."""
    def cut(p, mask):
        n = len(p)
        ans = sum(p)
        for u in range(1 << n):
            target = 0
            sum_left = 0
            for i in range(n):
                if (u >> i) & 1:
                    target |= (mask >> (i*n)) & ((1 << n)-1)
                else:
                    sum_left += p[i]
            ans = min(ans, sum_left+sum(p[j] for j in range(n) if (target >> j) & 1))
        return ans
    cnt = 0
    for n in (2, 3):
        laws = [x for x in product(range(4), repeat=n) if sum(x) == 3]
        for mask in range(1 << (n*n)):
            values = {x: cut(x, mask) for x in laws}
            for x, y in product(laws, repeat=2):
                assert abs(values[x]-values[y]) <= 2*sum(abs(a-b) for a, b in zip(x, y))
                cnt += 1
    assert cut((1, 0), 6)+cut((0, 1), 6) == 0 < cut((1, 1), 6) == 2
    return cnt


def cycles():
    """Zero diagonal on a single cycle, at arbitrarily small fixed-rank mass."""
    counts = [0, 0, 0]
    for d in range(2, 10):
        t = np.arange(d)
        U = np.exp(2j*np.pi*np.outer(t, t)/d)/np.sqrt(d)
        for m in (1, 3, 7, 11):
            Y = np.stack([np.kron(np.roll(np.eye(d), i, axis=0), np.eye(m))
                          for i in range(d)])/np.sqrt(d*m)
            Z = np.einsum('ia,ixy->axy', U, Y)
            K = np.kron(np.roll(np.eye(d), 1, axis=0), np.eye(m))
            R = np.einsum('iab,jab->ij', Y, K @ Y)
            checkclose(R, np.roll(np.eye(d), 1, axis=0))
            D = U.conj().T @ R @ U
            checkclose(D, np.diag(np.diag(D)))
            for z in Z:
                checkclose(z, z.conj().T)
                checkclose(z @ z, z/np.sqrt(m))
                checkclose(np.trace(z @ z), 1.)
                checkclose(np.trace(z @ z @ z), m**(-.5))
                counts[0] += 1
            # No proper nonempty subset of the cycle has all the required zero moments.
            for mask in range(1 << d):
                vals = np.diag(D)[[(mask >> i) & 1 == 1 for i in range(d)]]
                vanishes = all(abs(sum(vals**j)) < 1.e-9 for j in range(1, d))
                assert vanishes == (mask in (0, (1 << d)-1))
                counts[1] += 1
            counts[2] += 1
    return tuple(counts)


def perms(n, p):
    for dom in combinations(range(n), p):
        for image in permutations(range(n), p):
            a = np.zeros((n, n), dtype=np.int64)
            a[dom, image] = 1
            yield a


def second_moment():
    """Exact, by counting the ordered partial permutation pairs, then taking powers."""
    counts = [0, 0]
    for n in range(2, 7):
        I = np.eye(n, dtype=np.int64)
        D, O = I.reshape(-1), (1-I).reshape(-1)
        DD, OO = np.outer(D, D), np.outer(O, O)
        for p in range(1, min(n, 4)+1):
            mats = list(perms(n, p))
            b = sum(np.kron(a, a) for a in mats)
            base = p*len(mats)
            assert np.array_equal(n*n*(n-1)**2*b,
                                  base*((n-1)**2*DD+(p-1)*OO))
            for m in range(1, 5):
                # (n b / base)^m versus the two orthogonal modes.
                a = np.linalg.matrix_power(b.astype(object)*n, m)
                l = a*n*(n-1)**(m+1)
                r = ((n-1)**(m+1)*DD.astype(object)+(p-1)**m*OO.astype(object))*base**m
                assert np.array_equal(l, r)
                counts[1] += 1
            counts[0] += len(mats)
    return tuple(counts)


def swap(n):
    return np.eye(n*n).reshape(n, n, n*n).swapaxes(0, 1).reshape(n*n, n*n)


def letters(n, p):
    ps = list(perms(n, p))
    both = np.stack([np.kron(a, b) for a in ps for b in ps])
    return (np.concatenate((both, both @ swap(n))), np.repeat([1., -1.], len(both)))


def leg_matrix(n, p, m, signed):
    D = np.eye(n)/np.sqrt(n)
    O = (1-np.eye(n))/np.sqrt(n*(n-1))
    ell = ((p-1)/(n-1))**m
    DD, OO = [np.kron(z, z).ravel() for z in (D, O)]
    DO, OD = [np.kron(a, b).ravel() for a, b in ((D, O), (O, D))]
    if signed:
        return ell*np.outer(DO-OD, DO-OD)/2
    return (np.outer(DD, DD)+ell*np.outer(DO+OD, DO+OD)/2+
            ell**2*np.outer(OO, OO))


def virtual():
    """Full two-replica step on the physical letters. Check the signed and unsigned sectors."""
    counts = [0, 0, 0]
    for n, p in ((2, 1), (3, 2), (4, 2)):
        T, sign = letters(n, p)
        T *= n/p
        for signed in (False, True):
            wt = sign if signed else np.ones_like(sign)
            f = T.reshape(len(T), -1)
            b = ((f.T * wt) @ f / len(T)).reshape((n*n,)*4).swapaxes(1, 2)
            M = b.reshape(n**4, n**4)
            for m in (1, 2, 3, 4, 7):
                x = np.linalg.matrix_power(M, m)
                checkclose(x, leg_matrix(n, p, m, signed))
                e = ((p-1)/(n-1))**m
                checkclose(np.trace(x), e if signed else 1+e+e**2)
                counts[0] += 1
            counts[1] += len(T)
        # Actual isolated single-letter density and optimum signed overlap.
        v = T.reshape(len(T), -1)/n/np.sqrt(len(T))
        checkclose(np.linalg.norm(v)**2, 1.)
        cross = (v.T*sign) @ v
        assert sum(np.linalg.svd(cross, compute_uv=False)) <= (p-1)/(n-1)+1.e-12
        counts[2] += 1
    return tuple(counts)


def crossed_counts():
    """Full support intersection plus all three error types, with integer checks."""
    rng = np.random.default_rng(26005)
    counts = [0, 0, 0]
    for n in range(2, 8):
        # Include empty, rank-one and full permutations as well as products of them.
        def matrix():
            m = np.zeros((n, n), dtype=int)
            p = rng.integers(n+1)
            m[rng.permutation(n)[:p], rng.permutation(n)[:p]] = 1
            return m
        for _ in range(220):
            a, b, c, d = [matrix() for j in range(4)]
            X = np.kron(a, b)
            Y = np.kron(c, d) @ swap(n)
            z = int(np.sum(X*Y))
            assert z <= min(np.sum(a), np.sum(b), np.sum(c), np.sum(d))
            counts[0] += 1
            if z:
                counts[1] += 1
            for f in (False, True):
                U = swap(n) @ X if f else X
                V = swap(n) @ Y if f else Y
                i, j, k, l = np.nonzero(U.reshape((n,)*4))
                a0, a1, b0, b1 = np.nonzero(V.reshape((n,)*4))
                e0, e1 = i[:, None] == a0, j[:, None] == a1
                f0, f1 = k[:, None] == b0, l[:, None] == b1
                coeff = [int(np.sum(a*b)) for a in (e0 & f0, ~e0 & ~f0)
                         for b in (e1 & f1, ~e1 & ~f1)]
                assert coeff[0] == z
                for count, power in zip(coeff[1:], (1, 1, 2)):
                    assert count*count <= n**(2*power)*len(i)*len(a0)
                    counts[2] += 1
    assert counts[1] > 40
    return tuple(counts)


def reduced():
    """Entire two-letter walls, independently construct both sides of the density estimate."""
    counts = [0, 0, 0]
    for n, p in ((2, 1), (3, 1), (3, 2)):
        T, parity = letters(n, p)
        q, ell = n/p, (p-1)/(n-1)
        m = len(T)
        # Product traces, acting on counting-normalized orthogonal coordinates.
        H = np.einsum('iab,jba->ij', T, T)*q*q/m
        Hm = H*np.outer(parity, parity)
        checkclose(np.sum(H*H), 1+ell**2+ell**4)
        checkclose(np.sum(H*Hm), ell**2)
        D0 = (H+Hm)/np.sqrt(2.)
        D1 = (H-Hm)/np.sqrt(2.)
        checkclose(D0*D1, 0.)
        checkclose([np.sum(D0*D0), np.sum(D1*D1)],
                   [(1+ell**2)**2, 1+ell**4])
        b = T.reshape(m, -1)*q/n/np.sqrt(m)
        core = b @ b.T
        scalar = np.sqrt(np.diag(core))
        err = 8*ell*np.outer(scalar, scalar)
        # Equal-index leading term, opposite entries in the conditional sign.
        same = np.outer(parity, parity) > 0
        for i, j in product(range(2), repeat=2):
            r = (D0, D1)[i] @ (D0, D1)[j].T
            main = core*(same if i == j else ~same)
            assert np.min(r-main) >= -2.e-13
            assert np.max(r-main-err) <= 2.e-13
            if i != j:
                assert np.max(main) <= q*q/(n*m)+2.e-13
            counts[0] += r.size
        for h in (H, Hm):
            # The reflected cut uses transposed letters, not the bare matrix.
            M = {(x.tobytes(), s): i for i, (x, s) in enumerate(zip(T, parity))}
            reverse = [M[x.T.copy().tobytes(), s] for x, s in zip(T, parity)]
            w = h[:, reverse]
            checkclose(w, w.T)
            assert np.linalg.eigvalsh(w).min() > -1.e-10
            counts[1] += 1
        counts[2] += m
    return tuple(counts)


def gap_tests():
    """A four-arc wall with independent letters. Matrix units include off-diagonal entries."""
    rng = np.random.default_rng(26007)
    counts = [0, 0, 0]
    for n, p in ((2, 1), (3, 2), (4, 2)):
        raw, sign = letters(n, p)
        q, ell = n/p, (p-1)/(n-1)
        raw *= q
        size = len(sign)
        D, O = np.eye(n)/np.sqrt(n), (1-np.eye(n))/np.sqrt(n*(n-1))
        modes = (np.kron(D, D), (np.kron(D, O)+np.kron(O, D))/np.sqrt(2.), np.kron(O, O))
        ws = [1., ell, ell**2]

        def modulus(A):
            w, u = np.linalg.eigh(A)
            return (u*np.abs(w)) @ u.T

        for gap in (1, 2, 3):
            # Exact one-step averaging over the full gap alphabet, repeated gap times.
            W = raw.reshape(size, -1)
            G = (W.T @ W/size).reshape((n*n,)*4).swapaxes(1, 2).reshape(n**4, n**4)
            G = np.linalg.matrix_power(G, gap)
            # Take general compressions in a non-coordinate basis on each arm.
            proj = np.linalg.qr(rng.normal(size=(size, 7)))[0]
            R = (proj.T @ W/np.sqrt(size)).reshape(7, n*n, n*n)
            RS = (proj.T @ (W*sign[:, None])/np.sqrt(size)).reshape(7, n*n, n*n)
            for B in (R, RS):
                def F(A, C):
                    return np.einsum('ij,xik,kl,yjl->xy', A, B, C, B, optimize=True)
                K = {}
                ref = np.zeros((7, 7))
                for i, j in product(range(3), repeat=2):
                    a, b = modes[i], modes[j]
                    M = F(a, b)
                    L = F(modulus(a), modulus(b))
                    assert np.trace(L) <= 1+1.e-12
                    assert min(np.linalg.eigvalsh(L+M).min(), np.linalg.eigvalsh(L-M).min()) >= -1.e-12
                    ref += L
                    K[i, j] = M
                    counts[0] += 1
                rho = sum((ws[i]*ws[j])**gap*np.kron(K[i, j], K[j, i])
                          for i, j in product(range(3), repeat=2))
                assert np.linalg.eigvalsh(rho).min() > -1.e-12
                assert np.linalg.eigvalsh(np.kron(ref, ref)-rho).min() > -1.e-12
                diff = rho-np.kron(K[0, 0], K[0, 0])
                assert np.linalg.norm(diff, ord='nuc') <= 8*ell**gap+1.e-12
                counts[1] += 1
                # Independent direct ring trace with the two unobserved arcs closed.
                T = np.array([np.kron(x, y) @ G for x, y in product(B, repeat=2)])
                actual = np.einsum('xij,yji->xy', T, T).reshape((7,)*4)
                checkclose(actual.swapaxes(1, 2).reshape(49, 49), rho, 1.e-13)
                counts[2] += rho.size
    return tuple(counts)


def qmul(a, b):
    return np.r_[a[0]*b[0]-a[1:] @ b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qinv(a):
    return a*np.array([1., -1., -1., -1.])


def unit(x):
    return x/np.linalg.norm(x)


def frame(x, y):
    # Spectral projector for the quaternion double cover of the Gram-Schmidt frame.
    a = unit(x[1:])
    b = unit(y[1:]-a*(a @ y[1:]))
    mat = np.column_stack((a, b, np.cross(a, b)))
    z = np.array([mat[2, 1]-mat[1, 2], mat[0, 2]-mat[2, 0], mat[1, 0]-mat[0, 1]])
    proj = np.zeros((4, 4))
    proj[0] = np.r_[1+mat.trace(), z]
    proj[1:, 0] = z
    proj[1:, 1:] = mat+mat.T+(1-mat.trace())*np.eye(3)
    checkclose(proj @ proj, 4*proj)
    lift = unit(proj[np.argmax(np.diag(proj))])
    return lift


def gauge():
    """Actual SU(2) products. Tangent frames, inverse reflection, and a central layer."""
    rng = np.random.default_rng(26008)
    letters0, parity0 = letters(3, 2)
    counts = [0, 0, 0]
    for n in range(3, 13):
        for _ in range(6):
            F = [unit(x) for x in rng.normal(size=(n, 4))]
            H = [unit(x) for x in rng.normal(size=(n, 4))]
            W = [unit(x) for x in rng.normal(size=(n, 4))]
            g = [unit(x) for x in rng.normal(size=(n, 4))]
            A = [unit(x) for x in rng.normal(size=(n, 4))]
            B = [unit(x) for x in rng.normal(size=(n, 4))]
            C = [unit(x) for x in rng.normal(size=(n, 4))]
            l = [unit(x) for x in rng.normal(size=(n, 4))]
            r = [unit(x) for x in rng.normal(size=(n, 4))]

            def edge(u, v, t, y):
                return qmul(qmul(u[t], y[t]), qinv(v[(t+1) % n]))

            def zeta(x, y, links):
                frames = [frame(a, b) for a, b in zip(x, y)]
                return int(prod(np.sign(qmul(qmul(qinv(frames[t]), links[t]),
                                              frames[(t+1) % n])[0]) for t in range(n)))

            def raw(a, b, c, f):
                values = []
                for i in range(n):
                    j = (i+1) % n
                    u = qmul(qmul(qmul(a[i], c[j]), qinv(b[i])), qinv(c[i]))[0]
                    angle = np.arccos(np.clip(u, -1., 1.))
                    slot = int(len(letters0)*(angle-np.sin(2*angle)/2)/np.pi)
                    mat = letters0[slot]
                    values.append((mat if f[i][0] < f[j][0] else mat.T, parity0[slot]))
                return values

            conj = lambda x: [qmul(qmul(v, a), qinv(v)) for a, v in zip(x, g)]
            Fg, Hg = conj(F), conj(H)
            Ag = [edge(l, l, t, A) for t in range(n)]
            Bg = [edge(r, r, t, B) for t in range(n)]
            Cg = [qmul(qmul(u, a), qinv(v)) for a, u, v in zip(C, l, r)]
            Wg = [edge(g, g, t, W) for t in range(n)]
            z = zeta(F, H, W)
            assert zeta(Fg, Hg, Wg) == z
            lab = raw(A, B, C, F)
            for (a, b), (c, d) in zip(lab, raw(Ag, Bg, Cg, Fg)):
                assert np.array_equal(a, c) and b == d
                counts[0] += 1
            hp = lambda x: [x[-t] for t in range(n)]
            ht = lambda x: [qinv(x[-t-1]) for t in range(n)]
            assert zeta(hp(F), hp(H), ht(W)) == z
            rev = raw(ht(A), ht(B), hp(C), hp(F))
            for (a, b), (c, d) in zip(lab[::-1], rev):
                assert np.array_equal(a.T, c) and b == d
                counts[1] += 1
            flip = lambda x: [-x[0]]+x[1:]
            assert zeta(F, H, flip(W)) == -z
            for (a, b), (c, d) in zip(lab, raw(flip(A), flip(B), C, F)):
                assert np.array_equal(a, c) and b == d
                counts[2] += 1
    return tuple(counts)


def faces():
    """Check the Wilson face deficit by two independent radial integrations."""
    rng = np.random.default_rng(26009)
    th = np.pi*np.arange(1, 81)/81
    wt, u = (2/81)*np.sin(th)**2, np.cos(th)

    def quad(x):
        return np.sum(wt*np.exp(x*u))

    def series(x):
        ans = term = 1.
        for i in range(1, 81):
            term *= x*x/(4*i*(i+1))
            ans += term
        return ans

    scale = np.sum(wt*np.exp(u)*u)/quad(1.)/16
    assert scale > 0
    checks = [0, 0]
    for beta in (1., 1.25, 3., 5., 9.):
        for n in (1, 2, 4, 9, 30):
            for eps in (0., 1.e-3, 1.e-2, .2, 1.):
                err = 0.
                L = 0.
                for _ in range(n):
                    V, a, b = [unit(x) for x in rng.normal(size=(3, 4))]
                    g, h = [unit(np.r_[1., 0., 0., 0.]+eps*x)
                            for x in rng.normal(size=(2, 4))]
                    R = qmul(qmul(qinv(a), V), b)
                    Q0 = qmul(qmul(qinv(qmul(g, a)), V), qmul(h, b))
                    d = 2*np.linalg.norm(Q0-R)**2
                    checkclose(d, 2*np.linalg.norm(qmul(V, h)-qmul(g, V))**2)
                    c = np.linalg.norm(Q0+R)/2
                    checkclose(c*c, 1-d/8)
                    val = quad(2*beta*c)/quad(2*beta)
                    checkclose(val, series(2*beta*c)/series(2*beta))
                    err += beta*d
                    L += np.log(val)
                    checks[0] += 1
                assert scale*err-2.e-12 <= -L <= err/4+2.e-12
                checks[1] += 1
    return tuple(checks)


def center_distance():
    """Exhaustive rectangular sign cuts and a coarea inequality on unrounded coordinates."""
    rng = np.random.default_rng(26010)
    counts = [0, 0, 0]
    for n, m in ((3, 4), (3, 5)):
        M = n*m
        x = ((np.arange(1 << M)[:, None] >> np.arange(M)) & 1).reshape(-1, n, m)
        size = x.sum(axis=(1, 2))
        bd = sum((x != np.roll(x, 1, axis=a)).sum(axis=(1, 2)) for a in (1, 2))
        assert np.all(np.minimum(size, M-size) <= 2*bd**2)
        counts[0] += len(size)
    for n, m in ((3, 4), (4, 8), (5, 20)):
        for _ in range(120):
            x = rng.integers(-8, 9, size=(n, m))
            # Integer units with s = x/8. All eight half-integer thresholds.
            H = int(np.sum(64-x*x))
            E = 2*int(sum(np.sum((x-np.roll(x, 1, axis=a))**2) for a in (0, 1)))
            cuts = []
            for j in range(-4, 4):
                y = x > j
                bd = sum(int((y != np.roll(y, 1, axis=a)).sum()) for a in (0, 1))
                cuts.append((bd, min(int(y.sum()), n*m-int(y.sum()))))
            bd, small = min(cuts)
            assert small <= 2*bd*bd
            assert 2*64**2*bd**2 <= E*(6*H+E)
            cost = 4*8*(8*n*m-abs(int(np.sum(x))))
            assert cost <= 8*H+8*64*small
            counts[1] += 1
    for _ in range(300):
        x, y = sorted(rng.normal(size=(2, 3)), key=np.linalg.norm, reverse=True)
        plane = np.linalg.norm(np.cross(x, y))**2/(x@x)
        Q0 = (x@x+y@y)*np.eye(3)-np.outer(x, x)-np.outer(y, y)
        assert 4*np.linalg.eigvalsh(Q0)[0]+1.e-12 >= 2*plane
        counts[2] += 1
    return tuple(counts)


def conditional():
    """Finite two-colour densities with the actual normalized conditionals in each fibre."""
    rng = np.random.default_rng(26011)
    def logsum(x):
        shift = np.max(x)
        return shift + np.log(np.sum(np.exp(x-shift)))
    counts = [0, 0, 0]
    for shape in ((3, 4), (5, 7), (8, 13)):
        for _ in range(90):
            z = rng.normal(size=shape)*3
            logs = [z+rng.normal(size=(shape[0], 1))+rng.normal(size=(1, shape[1]))
                    for _ in range(2)]
            p, q = [np.exp(a-logsum(a)) for a in logs]
            om = np.sqrt(p*q)
            T = np.zeros_like(p)
            for axis in (0, 1):
                left = om.sum(axis=axis, keepdims=True)
                right = np.sqrt(p.sum(axis=axis, keepdims=True)*q.sum(axis=axis, keepdims=True))
                assert (left <= right+1.e-13).all()
                r = np.log(right/left)
                checkclose(np.sum(om*np.exp(r)), right.sum())
                T += r/2
                counts[0] += right.size
            h = om.sum()
            assert np.sum(om*np.exp(T)) <= 1.+1.e-12
            assert h*h <= np.sum(om*np.exp(-T))+1.e-12
            assert h**4 <= np.sum(p*np.exp(-2*T))+1.e-12
            counts[1] += 1
    th = np.pi*np.arange(1, 257)/257
    w, z = np.sin(th)**2, np.cos(th)
    for h in np.linspace(0., 100., 401):
        weights = w*np.exp(h*(z-1))
        weights /= sum(weights)
        radial = sum(weights*(z-sum(weights*z))**2)
        tangent = sum(weights*(1-z*z))/3
        assert (1+h)**2*radial > .15 and (1+h)*tangent > .15
        counts[2] += 1
    return tuple(counts)


def center():
    """Rank of every possible zero-trace row for the spectator extension."""
    H = np.array([[1., 1.], [1., -1.]])/np.sqrt(2.)
    U = np.kron(H, H)
    rows = []
    nmenus = 0
    for a, b, c, d in product(range(6), repeat=4):
        if c+d == 0:
            continue
        r = np.kron(np.eye(2), np.array([[a, b], [b, a]]))
        diag = np.array([a+b, a-b]*2)
        checkclose(U.T @ r @ U, np.diag(diag))
        j = np.array([c+d, c-d]*2)
        row = diag*(j*j == (c+d)**2)
        if row.sum() == 0:
            assert row[0]+row[1] == 0 and row[2]+row[3] == 0
            rows.append(row)
        nmenus += 1
    assert np.linalg.matrix_rank(np.array(rows)) == 1
    return nmenus, len(rows), 1


def scaling():
    cases = 0
    for k in range(2, 9):
        q = k*k
        n = 4*k
        N = q**(k*k+10*k)
        ell = Q(N//q-1, N-1)
        assert 0 <= ell < Q(1, q)
        for m in range(1, n):
            g = n-m
            r = Q(N, N-1)*ell**g
            assert 2*r+r*r <= 8*ell**g
            assert Q(q**(2*m), N)+8*ell**g <= Q(9, q)
            cases += 1
    return cases


if __name__ == '__main__':
    for test in (packing, fibre_cuts, cycles, second_moment, virtual, crossed_counts, reduced,
                 gap_tests, gauge, faces, center_distance, conditional, center, scaling):
        print('ROT', test.__name__, test(), flush=True)
    if '--lean' in sys.argv:
        lean()
