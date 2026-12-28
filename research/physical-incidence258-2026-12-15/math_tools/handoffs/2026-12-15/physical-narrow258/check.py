"""Deterministic finite checks for NRW. No production fields or project writes."""

from itertools import combinations, product
from math import log, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


HERE = Path(__file__).resolve().parent


def close(x, y, tol=2e-9):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def entropy(p):
    a = p[p > 0]
    return -float(a @ np.log(a))


def divergence(p, q):
    a = p > 0
    return float(p[a] @ np.log(p[a]/q[a]))


def probabilities(a):
    return a / a.sum()


def finite_entropy(p):
    cache = {frozenset(): 0.}
    dims = set(range(p.ndim))

    def H(a):
        key = frozenset(a)
        if key not in cache:
            cache[key] = entropy(p.sum(axis=tuple(dims-key)))
        return cache[key]

    def info(x, y, w=()):
        a, b, c = set(x), set(y), set(w)
        return H(a|c)+H(b|c)-H(a|b|c)-H(c)
    return H, info


def split():
    rng = np.random.default_rng(820258)
    count = exact = strict = 0
    for _ in range(360):
        p = probabilities(rng.integers(1, 19, (2, 3, 2, 2, 2, 3)))
        _, I = finite_entropy(p)
        left = I([0, 1], [2, 3], [4])
        right = I([0], [2], [4])+I([1], [2], [4, 0])+I([3], [0, 1], [4, 2])
        close(left, right)
        assert I([0], [2], [4]) <= I([0], [2])+I([4, 5], [0, 2])+1e-11
        count += 1
    # A positive ring density splits at any two complete columns.
    words = np.indices((3,)*8).reshape(8, -1)
    for _ in range(20):
        Q = rng.integers(1, 8, (3, 3))
        density = probabilities(Q[words, np.roll(words, 1, axis=0)].prod(axis=0))
        for k in (1, 2, 3):
            h = (k+4) % 8
            mask = [words[0], words[4], words[k], words[h]]
            observed = [np.sum(words[1:k], axis=0) % 2,
                        np.sum(words[k+1:4], axis=0) % 2]
            shape = (3, 3, 3, 3, 2, 2)
            flat = np.ravel_multi_index(tuple(mask+observed), shape)
            p = np.bincount(flat, density, minlength=np.prod(shape)).reshape(shape)
            _, I = finite_entropy(p)
            close(I([0, 4], [1, 5], [2, 3]), 0.)
            L = I([0, 1], [4, 5], [2, 3])
            R = I([0], [4], [2, 3])+I([1], [5], [2, 3])
            close(L, R)
            assert I([0, 1], [4, 5]) <= R+I([0, 1], [2, 3])+1e-10
            exact += 1
            shape = (3, 3, 2, 2)
            flat = np.ravel_multi_index((words[0], words[k],
                   words[1:k].sum(axis=0) % 2, words[k+1:].sum(axis=0) % 2), shape)
            p = np.bincount(flat, density, minlength=np.prod(shape)).reshape(shape)
            _, I = finite_entropy(p)
            close(I([2], [3], [0, 1]), 0.)
            close(I([0], [2, 3], [1]), I([0], [2], [1])+I([0], [3], [1])-I([2], [3], [1]))
            strict += int(I([2], [3], [1]) > 1e-10)
    assert strict
    print("NRW3,30  chain tables, two-wall cuts, strict one-wall savings", count, exact, strict)


def cartan():
    rng = np.random.default_rng(840258)
    entries = energy = zeros = 0
    for n in range(3, 10):
        shape = (n,)*4
        t, x, _, z = np.indices(shape)
        for centre in (0, n//2):
            field = rng.integers(-9, 10, (4,)+shape, dtype=np.int64)
            fixed = np.zeros_like(field, dtype=bool)
            for i in range(4):
                fixed[i] = ((t == centre) & (i != 0)) | ((x == 0) & (i != 1))
            field[fixed] = 0

            def diff(f, axis):
                return np.roll(f, -1, axis=axis)-f

            def curl(a):
                return np.array([[diff(a[j], i)-diff(a[i], j)
                                  for j in range(4)] for i in range(4)])
            g = curl(field)
            A = g[3]
            assert not A[fixed].any()
            zeros += int(fixed.sum())
            delta = np.roll(g, -1, axis=5)-g
            assert np.array_equal(curl(A), delta)
            entries += 6*n**4
            chi = rng.integers(0, 12, shape)
            placed = curl(A*chi)
            for i, j in combinations(range(4), 2):
                lhs = placed[i, j]-chi*delta[i, j]
                rhs = diff(chi, i)*np.roll(A[j], -1, axis=i)-diff(chi, j)*np.roll(A[i], -1, axis=j)
                assert np.array_equal(lhs, rhs)
                xx = g[i, j]
                yy = delta[i, j]
                left = np.sum(chi*(yy**2+2*xx*yy))
                right = np.sum((np.roll(chi, 1, axis=3)-chi)*xx**2)
                assert left == right
                energy += 1
    print("NRW4–5  integer curl entries, pinned components, weighted energies",
          entries, zeros, energy)


def step(v, i):
    return tuple(q+(j == i) for j, q in enumerate(v))


def image_basis(A):
    if A.shape[1] == 0:
        return np.zeros((len(A), 0))
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    return U[:, s > 1e-9]


def project(Q, X):
    return Q @ (Q.T @ X)


def corner():
    cases = count = rank = 0
    for n in (3, 4):
        vertices = list(product(range(n), repeat=4))
        edges = [(p, i) for p in vertices for i in range(4) if p[i]+1 < n]
        faces = [(p, i, j) for p in vertices for i, j in combinations(range(4), 2)
                 if p[i]+1 < n and p[j]+1 < n]
        edge_id = {e: k for k, e in enumerate(edges)}
        d = np.zeros((len(faces), len(edges)))
        for row, (p, i, j) in enumerate(faces):
            for a, b, s in ((p, i, 1), (step(p, i), j, 1),
                            (step(p, j), i, -1), (p, j, -1)):
                d[row, edge_id[a, b]] = s
        U, s, Vt = np.linalg.svd(d, full_matrices=False)
        good = s > 1e-9
        assert good.sum() == len(edges)-len(vertices)+1
        U = U[:, good]
        inv = U @ (Vt[good]/s[good, None])
        rank += int(good.sum())
        norm_d = s[0]
        for level in (0, 1):
            fixed = np.array([(i != 1 and p[1] == 0) or (i != 0 and p[0] == level)
                              for p, i in edges])
            target = np.array([(p[0] == level and p[1] == 1 and
                                 (i in (2, 3) or (i == 1 and (p[2] % 2 or p[3] % 2))))
                               for p, i in edges], dtype=bool)
            known = fixed & ~target
            assert (fixed | ~target).all()
            zfaces = np.array([j == 3 for _, _, j in faces]) & ~np.any(d[:, ~fixed], axis=1)
            L = U @ U[zfaces].T
            little = np.array([p[3] <= 1 for p, _ in edges]) & ~fixed
            D = d[:, target]
            inner = image_basis(d[:, little])
            outer = image_basis(d[:, ~fixed])
            close(inner.T @ L, 0.)
            coeff = np.linalg.lstsq(L, D, rcond=1e-10)[0]
            E = L @ coeff
            residual = D-project(inner, D)-E
            B = D-project(outer, D)
            J = B.T @ B
            close(J, B.T @ D)
            close(E.T @ D, coeff.T @ D[zfaces])
            close(inner.T @ residual, 0.)
            close(residual[zfaces], 0.)
            assert np.all(np.linalg.norm(B-E, axis=0) <= np.linalg.norm(residual, axis=0)+1e-9)
            assert np.all(np.linalg.norm(coeff, axis=0) <= n*norm_d*np.linalg.norm(E, axis=0)+1e-9)
            assert np.all(np.linalg.norm(J-E.T @ D, axis=1) <= norm_d*np.linalg.norm(B-E, axis=0)+1e-9)

            # Find actual return paths for the observed K and fill their cycles.
            ids = np.flatnonzero(target)
            adj = {p: [] for p in vertices}
            for f in np.flatnonzero(known):
                p, u = edges[f]
                q = step(p, u)
                adj[p].append((q, f, 1))
                adj[q].append((p, f, -1))
            cycles = np.zeros((len(edges), len(ids)))
            for j, e in enumerate(ids):
                p, u = edges[e]
                q = step(p, u)
                prev, queue = {q: None}, [q]
                for a in queue:
                    if a == p:
                        break
                    for b, f, sign in adj[a]:
                        if b not in prev:
                            prev[b] = (a, f, sign)
                            queue.append(b)
                cycles[e, j] = 1.
                while p != q:
                    p, f, sign = prev[p]
                    cycles[f, j] = sign
            C = inv @ cycles
            close(d.T @ C, cycles)
            close(C.T @ B, np.eye(len(ids)))
            assert np.linalg.eigvalsh(J)[0] >= 1/np.linalg.norm(C, 2)**2-1e-10
            assert np.linalg.eigvalsh(J)[-1] <= norm_d**2+1e-10
            count += len(ids)
            cases += 1
    print("NRW6–11  corner graphs, Schur rows, curl ranks", cases, count, rank)


def quaternion():
    rng = np.random.default_rng(842258)

    def mul(a, b):
        x, y = a[..., 1:], b[..., 1:]
        z = a[..., :1]*b[..., :1]-(x*y).sum(axis=-1, keepdims=True)
        return np.concatenate((z, x*b[..., :1]+y*a[..., :1]+np.cross(x, y)), axis=-1)

    def inv(a):
        return a*np.array([1, -1, -1, -1])

    def unit(v):
        return v/np.linalg.norm(v, axis=-1, keepdims=True)

    def chart(y, beta):
        z = y/(2*sqrt(beta))
        r2 = (z*z).sum(axis=-1, keepdims=True)
        return np.concatenate((1-r2, 2*z), axis=-1)/(1+r2)

    def exp(t):
        a = np.linalg.norm(t, axis=-1, keepdims=True)
        return np.concatenate((np.cos(a), np.sinc(a/np.pi)*t), axis=-1)

    def plane(q):
        x = mul(mul(q[:, 0], q[:, 1]), inv(q[:, 2]))
        return mul(x, inv(q[:, 3]))

    count = jac = 0
    for b in (4, 17, 193):
        y = rng.normal(size=(512, 3))*4
        q = chart(y, b)
        close(2*sqrt(b)*q[:, 1:]/(1+q[:, :1]), y)
        t = 1.e-5
        A = np.stack([(chart(y+t*u, b)-chart(y-t*u, b))/(2*t)
                      for u in np.eye(3)], axis=-1)
        gr = A.transpose(0, 2, 1) @ A
        r = np.sum(y*y, axis=1)/(4*b)
        close(np.sqrt(np.linalg.det(gr))*b**1.5, (1+r)**-3, 1.e-8)
        jac += len(y)
        roots = unit(rng.normal(size=(len(y), 4)))
        links = unit(rng.normal(size=(len(y), 4, 4)))
        g = np.broadcast_to(roots[:, None, :], links.shape)
        close(plane(mul(mul(g, links), inv(g))), mul(mul(roots, plane(links)), inv(roots)))
    for b in (1.e4, 1.e6, 1.e8):
        a = rng.uniform(-1, 1, (1000, 4, 3))
        v = rng.normal(size=a.shape)
        z = exp(a/sqrt(b))
        f = plane(z)
        d = np.array([1, 1, -1, -1])
        df = (d[None, :, None]*a).sum(axis=1)
        close(f[:, 0]**2+(f[:, 1:]**2).sum(axis=1), 1.)
        # Differentiate the real part at arbitrary infinitesimal left rotations.
        w = np.concatenate((np.zeros_like(v[..., :1]), v), axis=-1)
        motion = mul(w, z)
        derivative = np.zeros(len(z))
        for i in range(4):
            q = z.copy()
            q[:, i] = motion[:, i]
            derivative -= sqrt(b)*plane(q)[:, 0]
        source = (d[None, :, None]*v).sum(axis=1)
        err = np.linalg.norm(sqrt(b)*f[:, 1:]-df, axis=1)
        assert err.max() < 100/sqrt(b)
        assert np.abs(derivative-sqrt(b)*np.sum(f[:, 1:]*source, axis=1)).max() < 500/sqrt(b)
        count += len(z)
    print("NRW12–16  stereographic Jacobians, face variations", jac, count)


def gaussians():
    rng = np.random.default_rng(858258)
    number = rates = 0
    for m in range(1, 10):
        for _ in range(60):
            A, B = rng.normal(size=(2, m, m))
            V = np.eye(m)+A @ A.T
            J = np.eye(m)+B @ B.T
            delta = rng.normal(size=m)
            kl2 = np.trace(J @ V) + delta @ J @ delta-m-np.linalg.slogdet(J @ V)[1]
            L = J-np.linalg.inv(V)
            fisher = np.trace(L @ V @ L.T)+np.linalg.norm(J @ delta)**2
            assert -1.e-8 <= kl2 <= fisher/np.linalg.eigvalsh(J)[0]+1.e-8
            number += 1
    for n in range(4, 21):
        for width in (1, 2, 3):
            for _ in range(8):
                i = np.arange(n)
                A = rng.uniform(-1, 1, size=(n, n))
                A[np.abs(i[:, None]-i[None, :]) > width] = 0.
                K = A @ A.T + np.eye(n)
                row = np.abs(K).sum(axis=1).max()
                L = 6*width*sqrt(row)
                w = np.exp(i/L)
                v = rng.normal(size=n)
                assert (w*w*v) @ K @ v >= .5*((w*v) @ (w*v))-1.e-11
                assert abs(np.linalg.inv(K)[0, -1]) <= 2*np.exp(-(n-1)/L)+1.e-10
                rates += 1
    print("NRW18,26  Fisher inequalities, weighted Hessians", number, rates)


def shell_comparison():
    rng = np.random.default_rng(902258)
    trials = 0
    for _ in range(350):
        # E = (public X, hidden D). Omega = (centre, other, good/bad flag).
        n = rng.integers(2, 6)
        joint = probabilities(rng.random((2, n, 3, 3, 2))+.01)
        ref = rng.random(joint.shape)+.01
        ref /= ref.sum(axis=(2, 3, 4), keepdims=True)
        h, I = finite_entropy(joint)
        marginal = joint.sum(axis=(2, 3, 4), keepdims=True)
        d = divergence(joint, ref*marginal)
        flag = joint.sum(axis=(0, 1, 2, 3))
        centre = ref[..., 1].sum(axis=3)
        centre /= centre.sum(axis=2, keepdims=True)
        delta = np.ptp(np.log(centre), axis=1).max()
        amp = np.abs(np.log(ref*18)).max()
        lhs = I([2], [1], [0])
        assert lhs <= 2*d+2*entropy(flag)+amp*flag[0]+delta+1e-10
        # Compare to q^E, with and without conditioning at the good event.
        both = joint.sum(axis=(2, 3), keepdims=True)
        left = divergence(joint, ref*both)
        right = d+h([0, 1, 4])-h([0, 1])
        close(left, right)
        goodpart = joint[..., 1]
        p1 = goodpart/goodpart.sum()
        projected = p1.sum(axis=3)
        avg_ref = (p1.sum(axis=(2, 3))[:, :, None]*centre).sum(axis=1)
        avg_ref /= avg_ref.sum(axis=1, keepdims=True)
        cost = divergence(projected, projected.sum(axis=2, keepdims=True)*avg_ref[:, None, :])
        assert cost <= divergence(projected, projected.sum(axis=2, keepdims=True)*centre)+delta+1e-11
        trials += 1
    rec = 0
    for count in range(1, 17):
        for c in (1, 2, 4, 10):
            s = [3**(count-1-i) for i in range(count)]
            e = [0]*count
            for i in reversed(range(count)):
                e[i] = 1+c*sum((s[i]//s[j])**3*e[j] for j in range(i+1, count))
                assert e[i] <= (s[i]//s[-1])**3*(1+c)**(count-1-i)
                rec += 1
    print("NRW22–28  reference/flag tables, shell recurrences", trials, rec)


def mask_geometry():
    # At each step keep a potential endpoint in the spatial projection.
    # Distances use exact integers in units of one 1/10^6 resolution step.
    boxes = moves = 0
    for stages in range(1, 13):
        r0 = 10**7
        r1 = r0*2**(stages-1)
        colours = []
        choices = []
        for r in (r0*2**s for s in range(stages)):
            a = r//100
            for p in range(r, 2*r, a//4):
                for colour, last in enumerate(colours):
                    if p-last[0] > 6*(last[1]+a):
                        break
                else:
                    colour = len(colours)
                    colours.append(None)
                colours[colour] = (p, a)
                choices.append((colour, p, a))
                boxes += 1
        assert len(colours) <= 110
        for colour in range(len(colours)):
            row = [(p, a) for h, p, a in choices if h == colour]
            for (p, a), (q, b) in zip(row, row[1:]):
                assert q-4*b-(p+4*a) > a+b
        # Propagate a conservative influence interval for every initial point.
        x = np.array([p for _, p, _ in choices]+[2*r1+r1//50], dtype=np.int64)
        lo = x.copy()
        hi = x.copy()
        alive = np.ones(len(x), dtype=bool)
        for colour in range(len(colours)):
            delta = np.zeros_like(x)
            for h, p, a in choices:
                if h != colour:
                    continue
                alive[(lo > p-a) & (hi < p+a)] = False
                affected = (hi >= p-5*a) & (lo <= p+5*a)
                delta[affected] = np.maximum(delta[affected], a//100000)
            lo -= delta
            hi += delta
            assert np.all(2000*delta <= x)
            moves += len(x)
        assert not alive[:-1].any()
        assert alive[-1] and lo[-1] >= r1
        assert np.all(2000*(hi-x) < x)
    print("NRW29,33  coloured intervals, propagated positions", boxes, moves)


def gf2_rank(rows):
    pivots = {}
    for word in rows:
        value = int(word)
        while value:
            col = value.bit_length()-1
            if col not in pivots:
                pivots[col] = value
                break
            value ^= pivots[col]
    return len(pivots)


def translated():
    # Translation invariant binary fields made of independent uniform latent bits.
    # All entropy values are exact integers in bits.
    count = savings = shifts = 0
    for N in (12, 16, 24):
        for slopes in ((0, 1), (1, 2, 3), (0, 2, 4), (1, -1), (0, 1, -1, 3)):
            def read(t, x):
                return sum(1 << (N*i+(x+j*t) % N) for i, j in enumerate(slopes))

            def H(reg):
                return gf2_rank(read(t, x) for t, x in reg)

            def I(B, C, A):
                return H(A|B)+H(A|C)-H(A)-H(A|B|C)

            def TC(P, A):
                return sum(H(A|y)-H(A) for y in P)-H(A.union(*P))+H(A)

            X = {(i, 0) for i in range(N)}
            for r in range(1, N//8+1):
                cuts = range(N//2+1, N//2+4)
                q = max(2, N//(4*r))

                def reports(g, w):
                    return [{((2*r*i+u) % N, x)
                             for u in (0, N//2) for x in range(g, w)}
                            for i in range(q)]

                def aux(w):
                    return {(i, x % N) for i in range(N) for x in (w, w-N//2-4)}
                T = {}
                differences = 0
                for w in range(cuts.start-r, cuts.stop):
                    P, P2, A = reports(r, w), reports(2*r, w), aux(w)
                    T[w] = TC(P, A)
                    assert T[w] <= TC(P, set())+I(A, set().union(*P), set())
                    d1 = sum(I(X, y, A) for y in P)
                    d2 = sum(I(X, y, A) for y in P2)
                    assert d1 == q*I(X, P[0], A)
                    assert d1 == I(X, set().union(*P), A)+T[w]-TC(P, A|X)
                    if w in cuts:
                        assert TC(P2, A) == T[w-r]
                        assert TC(P, A|X) >= TC(P2, A|X)
                        assert d1-d2 <= I(X, set().union(*P), A)+T[w]-T[w-r]
                        differences += T[w]-T[w-r]
                        count += 1
                        savings += int(T[w] != T[w-r])
                    shifts += q
                expected = sum(T[j]-T[j-len(cuts)] for j in range(cuts.stop-r, cuts.stop))
                assert differences == expected and differences <= r*max(T.values())
    assert savings
    print("NRW31–32  paired widths, shifted reports, nonzero differences", count, shifts, savings)


def reflected_segments():
    rng = np.random.default_rng(510258)
    count = 0
    for n in range(2, 10):
        a = rng.random((n, n))
        T = a.T @ a
        T /= np.linalg.eigvalsh(T)[-1]
        for extra in range(1, 12, 2):
            cap = np.linalg.matrix_power(T, extra)
            A = rng.normal(size=(5, n, n, 3))
            gram = np.einsum("muvc,vw,nuwc->mn", A, cap, A)
            assert np.linalg.eigvalsh(gram)[0] > -1e-9
            for _ in range(4):
                v = rng.normal(size=5)
                B = np.einsum("i,iuvc->uvc", v, A)
                close(v @ gram @ v, np.einsum("uvc,vw,uwc", B, cap, B))
                count += 1
    print("NRW13  odd closing lengths and reflected insertions", count)


def selection():
    rng = np.random.default_rng(511258)
    cases = pairs = 0
    for _ in range(240):
        # Each side has two binary subreports and a common binary wall.
        shape = (2,)*5
        p = probabilities(np.exp(rng.normal(size=shape)*2))
        alpha = probabilities(np.exp(rng.normal(size=shape)*2))
        wall = p.sum(axis=(1, 2, 3, 4), keepdims=True)
        Q = p.sum(axis=(1, 2), keepdims=True)*p.sum(axis=(3, 4), keepdims=True)/wall
        close(Q.sum(), 1.)
        parent = np.log(p/Q)
        thresholds = [.5, 2., 4., 12.]
        ratios = []
        for l, r in product(((), (1,), (2,)), ((), (3,), (4,))):
            axes = l+r
            marginal = p.sum(axis=axes, keepdims=True)
            child = np.log(marginal/Q.sum(axis=axes, keepdims=True))
            dlaw = np.log(alpha.sum(axis=axes, keepdims=True)/marginal)
            close(np.sum(Q*np.exp(child)), 1.)
            close(np.sum(alpha*np.exp(-dlaw)), 1.)
            close(np.sum(alpha*np.exp(dlaw-np.log(alpha/p))), 1.)
            ratios.append(np.broadcast_to(child, p.shape))
            cases += 1
        maximum = np.max(np.abs(ratios), axis=0)
        for m in thresholds:
            assert p[maximum > m].sum() <= (p[parent > m/2].sum()
                     +len(ratios)*(np.exp(-m/2)+np.exp(-m))+1e-12)
        # Exact ties with a score unrelated to the conditional likelihood.
        u = probabilities(rng.integers(1, 21, size=(3, 4)))
        score = rng.integers(1, 8, size=u.shape)
        base = np.outer(u.sum(axis=1), u.sum(axis=0))
        lik = u/base
        paid = total = 0.
        for a, b, c, d in product(range(3), range(4), range(3), range(4)):
            paid += (u[a, b]*u[c, d])*(score[a, b]*score[c, d] <= score[a, d]*score[c, b])
            total += min(u[a, b]*u[c, d], u[a, d]*u[c, b])
            pairs += 1
        assert 2*paid+1e-12 >= total
        for m in thresholds:
            assert total+1e-12 >= np.exp(-2*m)*u[np.log(lik) <= m].sum()**4
    print("NRW37–39  projected likelihoods, four-label swaps", cases, pairs)


def manuscript():
    data = (HERE / "README.md").read_text()
    numbers = re.findall(r"\\tag\{NRW(\d+)\}", data)
    assert list(map(int, numbers)) == list(range(1, 41))
    references = re.findall(r"\]\(([^)]+)\)", data)
    for link in references:
        assert (HERE / link.split("#")[0]).is_file(), link
    print("NRW  labels, local references", len(numbers), len(references))


LEAN_NAMES = """
chainTrim addWall cartanFace cutoffProduct weightedShift energyEstimate
lineMeanSq linePin lineBalance orthogonalSum largerSupport normalEquations
rowError frameLower unitSphere stereographicInverse varianceError threeErrors
stripeCost gaussianWeight entropySplit restrictedPenalty averageKernel goodBad
weightMargin shellChain recurse disjointMove conditionalJoin shrinkRows
tcConditional widthTranslate widthBound averagedCost twoPowers thickCost
anchorEvent projectedRatio fourTerm swapBound privateBudget
""".split()


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = HERE / "Audit.lean"
    source = path.read_text()
    assert len(set(LEAN_NAMES)) == len(LEAN_NAMES) == 41
    assert re.findall(r"^theorem (\w+)", source, re.MULTILINE) == LEAN_NAMES
    assert re.findall(r"^#print axioms Narrow258\.(\w+)$", source, re.MULTILINE) == LEAN_NAMES
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Narrow258\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Narrow258\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(LEAN_NAMES)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print("NRW  checked Lean declarations and axiom lists", len(results))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]) or not __debug__:
        sys.exit("Use python3 -IB check.py [--lean] with assertions enabled")
    manuscript()
    split()
    cartan()
    corner()
    quaternion()
    reflected_segments()
    gaussians()
    shell_comparison()
    mask_geometry()
    translated()
    selection()
    if "--lean" in sys.argv:
        lean()
    print("NRW258 checks passed")
