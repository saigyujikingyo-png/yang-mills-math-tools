"""SKT finite identities. No downloads, writes, simulations or production data."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, isqrt, prod
from pathlib import Path
import os
import random
import re
import subprocess
import sys

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np


def lean():
    path = Path(__file__).resolve().with_name('Audit.lean')
    run = subprocess.run(['elan', 'run', 'leanprover/lean4:v4.32.0', 'lean',
                          '-j2', '-DwarningAsError=true', str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end='')
    run.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    out = re.findall(r"'Socket261\.(\w+)' depends on axioms: \[([^\]]*)\]", run.stdout)
    out.extend((item, '') for item in re.findall(
        r"'Socket261\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(names) == len(set(names)) == 36
    assert sorted(names) == sorted(e for e, _ in out)
    assert all(not x or set(x.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, x in out)
    print('SKT Lean', len(names))


def close(x, y, tol=3.e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def distinct():
    """SKT4. Exact clipped ordered sums from all subsets, including repeated entries."""
    rng = random.Random(26100)
    count = [0, 0, 0]
    for n in range(1, 10):
        for _ in range(48):
            x = [Q(rng.randint(0, 14), rng.randint(1, 6)) for i in range(n)]
            t = Q(rng.randint(1, 35), rng.randint(1, 16))
            y = [min(v, t*n)/n for v in x]
            s = sum(y)
            loss = sum(x)/n-s
            fee = sum(v*v for v in x)/(n*n*t)
            assert 0 <= loss <= fee
            for m in range(1, n+1):
                z = list(combinations(y, m))
                p = sum(prod(w) for w in z)*factorial(m)
                assert p >= max(0, s-m*t)**m
                assert max(0, s-1) <= m*t+p/m
                assert max(0, sum(x)/n-1) <= fee+m*t+p/m
                count[0] += 1
                count[1] += len(z)
                count[2] += int(s > 1)
    assert count[2] > 500
    return tuple(count)


def windows():
    """SKT3–5,27. Sum each actual path, retaining the shared endpoints and both l values."""
    rng = np.random.default_rng(26101)
    count = [0, 0, 0]
    for d, n in ((2, 2), (2, 5), (3, 3), (3, 4)):
        states = np.array(list(product(range(d), repeat=n+1))).T
        steps = np.array(list(product(range(2), repeat=n))).T
        a = np.repeat(states[:-1], steps.shape[1], axis=1)
        v = np.repeat(states[1:], steps.shape[1], axis=1)
        e = np.tile(steps, (1, states.shape[1]))
        for _ in range(18):
            b = rng.uniform(.12, 1., (2, d, d))
            b = b @ b.transpose(0, 2, 1)
            b /= np.linalg.norm(b.sum(axis=0), 2)
            B = b.sum(axis=0)
            x = rng.uniform(.01, 1., (d, d))
            x /= np.linalg.norm(x, 2)
            mask = rng.uniform(size=(d, d))
            L = np.stack((mask*x, (1-mask)*x))
            fields = np.einsum('aij,ejk->aeik', L, b)/b
            F = fields.sum(axis=0)
            D = np.linalg.norm((b*F**2).sum(axis=0), 2)
            onpath = fields[:, e, a, v]
            mass = b[e, a, v].prod(axis=0)
            avg = onpath.mean(axis=1)
            S = avg.sum(axis=0)
            G = avg/np.maximum(1., S)
            assert np.all(G >= 0) and G.sum(axis=0).max() <= 1.+1.e-14

            def kernel(y):
                return np.bincount(a[0]*d+v[-1], weights=mass*y, minlength=d*d).reshape(d, d)

            close(kernel(1.), np.linalg.matrix_power(B, n))
            loss = np.linalg.norm(kernel(S-G.sum(axis=0)), 2)
            assert np.linalg.norm(kernel(S*S), 2) <= (n-1+D)/n+1.e-11
            for f, g, op in zip(avg, G, L):
                result = sum(np.linalg.matrix_power(B, i) @ op @
                             np.linalg.matrix_power(B, n-i) for i in range(n))/n
                close(kernel(f), result)
                assert np.linalg.norm(kernel(f-g), 2) <= loss+1.e-11
            for m in range(1, n+1):
                eta = 1./(m*m)
                y = np.minimum(onpath.sum(axis=0)/n, eta)
                distinct_m = sum(y[list(w)].prod(axis=0) for w in combinations(range(n), m))
                V_distinct = kernel(factorial(m)*distinct_m)
                assert np.linalg.norm(V_distinct, 2) <= 1.+1.e-11
                assert loss <= D/(n*eta)+m*eta+1./m+1.e-11
                count[2] += 1
            count[0] += 1
            count[1] += S.size
    return tuple(count)


def group():
    """Signed basis of quaternions. Multiplication constructed by exact coordinate rules."""
    signs = (1, -1)
    def mul(i, j):
        s, a, b = signs[i//4]*signs[j//4], i % 4, j % 4
        if a == 0 or b == 0:
            c = a+b
        elif a == b:
            s, c = -s, 0
        else:
            c = 6-a-b
            if (a, b) not in ((1, 2), (2, 3), (3, 1)):
                s = -s
        return c if s > 0 else c+4
    t = np.array([[mul(i, j) for j in range(8)] for i in range(8)])
    inv = np.array([np.flatnonzero(row == 0)[0] for row in t])
    assert not np.array_equal(t, t.T)
    assert np.array_equal(t[t[:, :, None], np.arange(8)], t[np.arange(8)[:, None, None], t])
    return t, inv


def gauss():
    """SKT6. Exact Haar gauge averaging for the noncommutative quaternion group."""
    rng = np.random.default_rng(26102)
    t, inv = group()
    a, d = np.arange(8)[:, None], np.arange(8)[None, :]
    count = [0, 0, 0]
    for _ in range(150):
        K = rng.integers(0, 20, size=(8, 8))
        # Normalization by a common integer is implicit in all numerators.
        den = isqrt(int((K*K).sum())-1)+1
        assert (K*K).sum() <= den**2
        mask = rng.integers(0, 2, size=(8, 8))
        f, g = rng.integers(-30, 30, size=(2, 8))
        for matrix in (K, K*mask):
            # Matrix[a,d] includes the target Haar weight. g_rel=d a^{-1}.
            rel = t[d, inv[a]]
            weights = np.array([matrix[rel == x].sum() for x in range(8)])
            v = np.einsum('ij,ih,jh->', matrix, f[t], g[t])
            shifted = np.einsum('x,ah,xah->', weights, f[t],
                                g[t[np.arange(8)[:, None, None], t]])
            assert shifted == 8*v and weights.sum() <= 8*den
            count[0] += 1
            count[1] += int(matrix.sum(axis=1).max() > den)
            count[2] += int(not np.array_equal(matrix, matrix.T))
    assert count[1] > 15
    return tuple(count)


def mul(a, b, *rest):
    # Last index is the quaternion coordinate.
    a, b = np.broadcast_arrays(a, b)
    x, y = a[..., 1:], b[..., 1:]
    r, s = a[..., :1], b[..., :1]
    c = np.concatenate((r*s-(x*y).sum(axis=-1, keepdims=True),
                        r*y+s*x+np.cross(x, y)), axis=-1)
    return mul(c, *rest) if rest else c


def inv(a):
    return a * np.array([1., -1., -1., -1.])


def quat(rng, shape):
    x = rng.normal(size=(*shape, 4))
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def face(u, v, i, j):
    return mul(u, np.roll(v, -1, axis=i), inv(np.roll(u, -1, axis=j)), inv(v))


def loss(q):
    return (1.-q[..., 0]).sum()


def action(q):
    return sum(loss(face(q[..., i, :], q[..., j, :], i, j))
               for i, j in combinations(range(q.shape[-2]), 2))


def edge(q, x, v):
    s = (action(q)+action(v))*.5
    for i in range(3):
        s += loss(mul(x, v[..., i, :], inv(np.roll(x, -1, axis=i)), inv(q[..., i, :])))
    return s


def socket(x, w, u, v):
    # Transverse staples at the changed wall. x,u are the incoming/outgoing x-links.
    left = mul(inv(x), w[..., 0, :], np.roll(x, -1, axis=0))
    right = mul(u, v[..., 0, :], inv(np.roll(u, -1, axis=0)))
    return left+right


def sideways(q, j):
    a = q[..., 0, :]
    return mul(inv(a), q[..., j, :], np.roll(a, -1, axis=j))


def wilson():
    """SKT2,7,8,10,17. Direct action on every oriented positive face of a periodic box."""
    rng = np.random.default_rng(26103)
    counts = [0]*5
    shape = (3, 6, 3, 4)
    size = int(np.prod(shape))
    for it in range(42):
        beta = float(rng.uniform(.5, 9.))
        full = quat(rng, (*shape, 4))
        p, q, v = full[..., 1:, :]
        x, y, z = full[..., 0, :]
        l0, l1, l2 = edge(p, x, q), edge(q, y, v), edge(v, z, p)
        close(action(full), l0+l1+l2)
        counts[0] += size*6
        # Full vertex gauges, with the same time frames on q and q'.
        gauge = quat(rng, shape)
        moved = np.stack([mul(gauge, full[..., i, :], inv(np.roll(gauge, -1, axis=i)))
                          for i in range(4)], axis=-2)
        close(action(moved), action(full))
        off = np.array(([0], [1, 4], [0, 1, 3], [0, 2, 4])[it % 4])
        g = np.zeros((*shape[1:], 4))
        g[..., 0] = 1.
        angles = np.zeros(shape[1:])
        angles[off] = rng.uniform(-.38, .38, size=angles[off].shape)
        axis = rng.normal(size=(*shape[1:], 3))
        axis /= np.linalg.norm(axis, axis=-1, keepdims=True)
        g[..., 0] = np.cos(angles)
        g[..., 1:] = np.sin(angles)[..., None]*axis
        D = beta * (angles*angles).sum()
        q1, q2 = q.copy(), q.copy()
        q1[..., 0, :] = mul(g, q[..., 0, :])
        q2[..., 0, :] = mul(g, q1[..., 0, :])
        # Both halves independently pay at most five D for their second difference.
        r, r2 = edge(q1, y, v), edge(q2, y, v)
        s, s2 = edge(p, x, q1), edge(p, x, q2)
        assert beta*(l1+r2-2*r) <= 5*D+1.e-9
        assert beta*(l0+s2-2*s) <= 5*D+1.e-9
        counts[1] += 2
        # Compare a flip in both walls while leaving the actual x-links unchanged.
        for h in (q, q1, q2):
            a, b = h.copy(), v.copy()
            a[off, ..., 0, :] *= -1
            b[off, ..., 0, :] *= -1
            close(edge(a, y, b), edge(h, y, v))
            counts[2] += 1
        du = 0.
        for j in (1, 2):
            old = sideways(q, j)
            new = sideways(q1, j)
            lhs = 2*((old-new)**2).sum(axis=-1)
            rhs = mul(q[..., j, :], np.roll(g, -1, axis=j))-mul(g, q[..., j, :])
            close(lhs, 2*(rhs*rhs).sum(axis=-1))
            w = np.roll(q[..., j, :], -1, axis=0)
            du += ((new-old)*w).sum()
            counts[3] += len(off)*shape[2]*shape[3]
        # All other faces, including those of the unaltered arc, cancel.
        transverse = socket(x, p, y, v)
        dx = ((q1[..., 0, :]-q[..., 0, :])*transverse).sum()
        close(l0+l1-s-r, du+dx)
        changed = full.copy()
        changed[1, ..., 1:, :] = q1
        close(action(full)-action(changed), du+dx)
        defect = q.copy()
        defect[0, 0, 0, 0] *= -1
        for j in (1, 2):
            base = face(q[..., 0, :], q[..., j, :], 0, j)
            after = face(defect[..., 0, :], defect[..., j, :], 0, j)
            close(after[0, 0, 0], -base[0, 0, 0])
        counts[4] += 1
    return tuple(counts)


def sobolev():
    """SKT14. Relative perimeter on nonperiodic rectangles and two groups of edges."""
    counts = [0, 0]
    for rows, cols in ((2, 2), (2, 3), (3, 3), (3, 4), (4, 4)):
        n = rows*cols
        masks = np.arange(1 << n)[:, None] >> np.arange(n) & 1
        m = masks.reshape((-1, rows, cols))
        cut = abs(np.diff(m, axis=1)).sum(axis=(1, 2))+abs(np.diff(m, axis=2)).sum(axis=(1, 2))
        assert np.all(np.minimum(masks.sum(axis=1), n-masks.sum(axis=1)) <= 4*cut*cut)
        counts[0] += len(masks)
    rng = np.random.default_rng(26104)
    for n in range(2, 19):
        for _ in range(60):
            f = rng.integers(0, 2048, size=(n, int(rng.integers(n, 2*n+1))))
            med = int(sorted(f.ravel())[f.size//2])
            edges = np.concatenate([abs(np.diff(f, axis=j)).ravel() for j in (0, 1)])
            bad = rng.random(len(edges)) < rng.uniform(.01, .65)
            bound = sum(int(len(g))*int(g@g) for g in (edges[bad], edges[~bad]))
            assert ((f-med)**2).sum() <= 4*edges.sum()**2 <= 8*bound
            counts[1] += 1
    return tuple(counts)


def marginal():
    """SKT17,18. Positive common-density tables retain the hidden-score correction."""
    rng = np.random.default_rng(26105)
    count = [0, 0, 0]
    for _ in range(200):
        # Slices indexed by (a,d,r,w). d carries the other staples, r is hidden.
        field = rng.normal(size=(3, 5, 7))
        energy = (rng.normal(size=(2, 1, 1, 7))+
                  rng.normal(size=(2, 3, 1, 1))+field[None, ...])
        p = np.exp(energy)
        p /= p.sum(axis=(1, 2, 3), keepdims=True)
        for q in np.moveaxis(p, 1, 0):
            q = q/q.sum(axis=(1, 2), keepdims=True)
            h_joint = np.sqrt(q[0]*q[1]).sum()
            pw = q.sum(axis=1)
            h_w = np.sqrt(pw[0]*pw[1]).sum()
            close(h_joint, h_w)
            pr = q.sum(axis=2)
            post = q/pr[..., None]
            h_r = np.sqrt(post[0]*post[1]).sum(axis=-1)
            close(h_joint, np.sqrt(pr[0]*pr[1]) @ h_r)
            assert (pr @ (1-h_r) <= 2*(1-h_w)+2.e-12).all()
            count[0] += 1
        pw = p.sum(axis=(1, 2))
        hidden = p/pw[:, None, None, :]
        gamma = np.sqrt(pw[0]*pw[1])
        h_rest = np.sqrt(hidden[0]*hidden[1]).sum(axis=(0, 1))
        close(np.sqrt(p[0]*p[1]).sum(), gamma @ h_rest)
        close(1.-np.sqrt(p[0]*p[1]).sum(), 1.-sum(gamma)+gamma @ (1.-h_rest))
        count[1] += 1
        count[2] += int(gamma @ (1.-h_rest) > .05)
    return tuple(count)


def opposite():
    """SKT19–22. Finite group wall (a,omega); heat rows are center-equivariant."""
    rng = np.random.default_rng(26106)
    count = [0, 0, 0, 0, 0]
    t, _ = group()
    n = len(t)
    z = t[4]
    flip = (z[:, None]*n+np.arange(n)).ravel()
    row = t.ravel()
    for _ in range(65):
        # All identities up to the division by Z below are in int64 with ample headroom.
        a = rng.integers(1, 5, size=(n, 4))
        P = a @ a.T
        P += P[z][:, z]
        H = P[row][:, row]  # simultaneous upper gauge action leaves a*omega intact
        assert np.array_equal(H[flip][:, flip], H)
        H2 = H @ H
        Z = np.trace(H2)
        assert np.array_equal(np.diag(H2).reshape(n, n).sum(axis=1), np.full(n, Z//n))
        assert Z % n == 0
        K = rng.integers(0, 10, size=(n, n))
        j = rng.integers(0, 2, size=(n, n))
        scale = isqrt(int((K*K).sum())-1)+1
        operator = np.kron(K*(1-j)+(K*j)[:, z], np.eye(n, dtype=np.int64))
        trace = np.trace(operator @ H2)
        overlap = loss_sum = 0
        roots = H.reshape(n, n, n*n)
        for b, d in product(range(n), repeat=2):
            v1 = roots[b]
            v2 = roots[d][:, flip] if j[b, d] else roots[d]
            overlap += int(K[b, d])*int((v1*v2).sum())
            loss_sum += int(K[b, d])*int(((v1-v2)**2).sum())
            assert (v1*v2).sum()*n <= Z
            count[0] += 1
        # The operator acting on a is K/scale, the Haar law of the source is 1/n.
        assert overlap == trace and loss_sum*n == 2*(K.sum()*Z-n*trace)
        assert trace <= scale*Z
        count[1] += 1
        # SKT29 with no output energy projection. P_G = eq/n.
        eq = (row[:, None] == row[None, :]).astype(np.int64)
        full_K = np.kron(K, np.eye(n, dtype=np.int64))
        m0 = (K*(1-j)).sum()
        m1 = (K*j).sum()
        error = eq @ full_K @ H - m0*H - m1*H[flip]
        assert (error*error).sum() <= n*n*scale*loss_sum
        count[4] += 1
        # Boxes first read a center-stable coarse partition, then the exact group label.
        for boxes in (1, 2, 4, 8):
            packed = np.stack([np.linalg.norm(roots[:, :, row % boxes == i], axis=-1)
                               for i in range(boxes)], axis=-1)
            op = packed.reshape(n*n, boxes)
            packedtrace = np.sum(op*(operator @ op))
            close_trace = (packedtrace-trace)/(scale*Z)
            assert close_trace >= -2.e-13
            if boxes == n:
                close(close_trace, 0.)
            count[2] += 1
            count[3] += int(close_trace > 1.e-5)
    return tuple(count)


def seams():
    """SKT24–26. Nonsymmetric K, independent direct test of the two seam orientations."""
    rng = np.random.default_rng(26107)
    count = [0, 0, 0, 0]
    for n in (4, 6):
        d = 4
        flip = np.arange(n) ^ 1
        reverse = np.arange(d) ^ 1
        center = np.eye(n)[flip]
        for _ in range(18):
            x = rng.uniform(.01, 1., (n, d, n))
            x += x[flip][:, :, flip]
            x += x.transpose(2, 1, 0)[:, reverse, :]
            # Set a common scale and preserve strict positive definiteness of sum_m b.
            x += n*np.eye(n)[:, None, :]
            x /= np.linalg.norm(x.sum(axis=1), 2)
            B = x.sum(axis=1)
            assert np.linalg.eigvalsh(B)[0] > 0.
            close(x[flip][:, :, flip], x)
            close(x.transpose(2, 1, 0)[:, reverse, :], x)
            K = rng.uniform(size=(n, n))
            K /= np.linalg.norm(K, 2)
            p, v = rng.uniform(size=(2, n))
            p /= np.linalg.norm(p)
            v /= np.linalg.norm(v)
            mu = np.einsum('p,peq,qr,rmv,v->peqrmv', p, x, K, x, v)
            close(mu.sum(), p @ B @ K @ B @ v)
            count[0] += 1
            count[1] += mu.size
            for marginalize in (False, True):
                den = x.sum(axis=1, keepdims=True) if marginalize else x
                events = []
                for j in (0, 1):
                    I = flip if j else np.arange(n)
                    Z = center if j else np.eye(n)
                    for left in (False, True):
                        QK = K.T if left else K
                        ratio = np.einsum('qr,rmv->qmv', QK, den[I])/den
                        ratio = np.broadcast_to(ratio, x.shape)
                        close((ratio*x).sum(axis=1), QK @ Z @ B)
                        if left:
                            on_mu = ratio[:, reverse, :][:, :, I].transpose(2, 1, 0)
                            on_mu = on_mu[:, :, None, :, None, None]
                            source, target = v, p
                        else:
                            on_mu = ratio[:, :, I][None, None, :, None, :, :]
                            source, target = p, v
                        cutoff = np.quantile(ratio, .55)
                        clipped = ratio*(ratio <= cutoff)
                        raw = (x*clipped).sum(axis=1)
                        expected = source @ B @ raw @ Z @ target
                        close(np.sum(mu*(on_mu <= cutoff)), expected)
                        assert np.linalg.norm((x*clipped**2).sum(axis=1), 2) <= cutoff+1.e-11
                        events.append(on_mu <= cutoff)
                        count[2] += 1
                combined = np.logical_or.reduce([np.broadcast_to(e, mu.shape) for e in events])
                assert np.sum(mu*combined) <= sum(np.sum(mu*e) for e in events)+2.e-12
                count[3] += 1
    return tuple(count)


def first_report():
    """First bounded report in an increasing filtration. Exact integer mass accounting."""
    rng = np.random.default_rng(26108)
    count = [0]*4
    for p in range(2, 10):
        for _ in range(32):
            base = rng.integers(1, 16, size=2**p)
            mass = rng.integers(1, 55, size=2**p)
            cap = int(rng.integers(1, 6))
            hit = np.zeros(2**p, dtype=bool)
            accepted = 0
            second = Q(0)
            for step in range(p+1):
                size = 2**(p-step)
                b = base.reshape(-1, size).sum(axis=1)
                m = mass.reshape(-1, size).sum(axis=1)
                assert np.all(hit.reshape(-1, size) == hit[::size, None])
                first = (m <= cap*b) & ~hit[::size]
                accepted += int(m[first].sum())
                second += sum(Q(int(x)**2, int(y)) for x, y in zip(m[first], b[first]))
                hit |= np.repeat(first, size)
                count[1] += len(first)
                count[2] += int(first.sum())
                count[3] += int(first.sum()) if step > 0 else 0
            assert accepted == mass[hit].sum() and second <= cap*accepted
            count[0] += 1
    assert count[3] > 200
    return tuple(count)


def slab():
    """SKT33–34. Full q_j, l_j. Compare transported factors and independently rebuilt faces."""
    rng = np.random.default_rng(26109)
    count = [0]*5
    shape = (5, 3, 4)
    size = int(np.prod(shape))

    def mag(x):
        return np.linalg.norm(x, axis=-1)

    def rotate(x, t):
        a = t*mag(x)
        return np.concatenate([np.cos(a)[..., None],
                               x[..., 1:]*(t*np.sinc(a/np.pi))[..., None]], axis=-1)

    def conjugate(x, y):
        return mul(x, y, inv(x))

    def xt(x, a, b):
        return mul(x, b, inv(np.roll(x, -1, axis=0)), inv(a))

    for d in (1, 2, 3, 5, 8):
        for it in range(7):
            q = quat(rng, (d+1, *shape, 3))
            l = quat(rng, (d, *shape))
            u = q[..., 0, :]
            z = np.zeros((*shape, 4))
            z[..., 1:] = rng.normal(size=(*shape, 3))
            z /= mag(z)[..., None]
            z *= rng.uniform(.05, np.pi, size=(*shape, 1))
            z[([0, 3], [2, 3, 4], [1, 4])[it % 3]] = 0
            A = [z]
            P = np.zeros(z.shape)
            P[..., 0] = 1.
            v = np.zeros((2, *shape))
            tangent = 0.
            for j in range(d):
                A.append(conjugate(inv(l[j]), A[j]))
                for a, axis in enumerate((1, 2)):
                    V, V1 = q[j:j+2, ..., axis, :]
                    V0 = q[0, ..., axis, :]
                    carried = mul(P, V, inv(np.roll(P, -1, axis=axis)))
                    close(conjugate(P, A[j]), z)
                    Vdelta = mag(carried-V0)
                    assert np.all(Vdelta**2 <= 2*d*v[a]+1.e-11)
                    B = conjugate(V, np.roll(A[j], -1, axis=axis))
                    B0 = conjugate(V0, np.roll(z, -1, axis=axis))
                    N = mag(A[j]-B)
                    assert np.all(N <= mag(z-B0)+2*mag(z)*Vdelta+1.e-11)
                    factor = (1.-j/d)**2*(.5 if j == 0 else 1.)
                    tangent += factor*((mag(A[j])+mag(B))*N).sum()
                    v[a] += 1.-mul(l[j], V1, inv(np.roll(l[j], -1, axis=axis)), inv(V))[..., 0]
                    count[1] += size
                P = mul(P, l[j])
            curves = []
            for r in (0., 1., 2.):
                h = q.copy()
                for j in range(d):
                    h[j, ..., 0, :] = mul(rotate(A[j], r*(1.-j/d)), u[j])
                curves.append(sum(edge(h[j], l[j], h[j+1]) for j in range(d)))
                for j in range(d):
                    before = xt(l[j], u[j], u[j+1])
                    after = xt(l[j], h[j, ..., 0, :], h[j+1, ..., 0, :])
                    close(after[..., 0], mul(rotate(A[j], -r/d), before)[..., 0])
                    count[2] += size
                    for axis in (1, 2):
                        V = q[j, ..., axis, :]
                        B = conjugate(V, np.roll(A[j], -1, axis=axis))
                        before = face(V, u[j], axis, 0)
                        after = face(V, h[j, ..., 0, :], axis, 0)
                        t = r*(1.-j/d)
                        reduced = mul(rotate(A[j], -t), rotate(B, t), before)
                        close(after[..., 0], reduced[..., 0])
                        count[3] += size
            cost = (z*z).sum()/d+tangent
            assert abs(curves[0]+curves[2]-2*curves[1]) <= cost+1.e-9
            count[0] += 1
            count[4] += int(d > 1)
    return tuple(count)


def reversals():
    """Three counterchecks in section 7. Exact group and hidden-bit checks."""
    counts = [0]*3
    z = np.arange(4) ^ 1
    p = np.eye(4, dtype=np.int64)[z]
    H = np.array([[1, 1], [1, -1]])
    U = np.kron(H, H)
    other = np.eye(4, dtype=np.int64)[np.arange(4) ^ 2]
    test = np.diag(U.T @ p @ U)//4
    chosen = np.diag(U.T @ (np.eye(4, dtype=np.int64)+other) @ U)//8
    assert np.array_equal(test, [1, -1, 1, -1])
    assert np.array_equal(chosen*test, [1, -1, 0, 0])
    for x, y in product(range(11), repeat=2):
        R = x*np.eye(4, dtype=np.int64)+y*p
        assert np.array_equal(U.T @ R @ U, 4*np.diag([x+y, x-y]*2))
        assert (R[:2, 2:] == 0).all()
        counts[0] += 1
    for k in (2**j for j in range(6, 31, 2)):
        p = k**(-1.5)
        t = np.log1p(-2*p)
        pair = p*(-np.expm1((k-1)*t))/(1+np.exp(k*t))
        second = pair*((1-p)/p)**2+(1-pair)*(p/(1-p))**2
        norm = (1-p)**2/p+p*p/(1-p)
        assert abs(second/k-1) < 4./np.sqrt(k)
        assert abs(norm*p-1) < 3.*p and norm > 4*k
        counts[1] += 1
    Y = (-1, 1)
    def val(a, w, r):
        return (1+Q(w*r, 2))*(1+Q(a*w, 4))*(1-Q(a*r, 2))
    for a, w in product(Y, repeat=2):
        assert sum(val(a, w, r) for r in Y) == Q(15, 8)
        assert val(a, w, 1)*val(-a, -w, 1) != val(-a, w, 1)*val(a, -w, 1)
        counts[2] += 1
    return tuple(counts)


if __name__ == '__main__':
    for test in (distinct, windows, gauss, wilson, sobolev, marginal, opposite, seams,
                 first_report, slab, reversals):
        print('SKT', test.__name__, test(), flush=True)
    if '--lean' in sys.argv:
        lean()
