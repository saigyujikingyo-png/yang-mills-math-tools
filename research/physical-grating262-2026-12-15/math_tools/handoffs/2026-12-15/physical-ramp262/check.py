"""Finite checks for RMP. No Wilson samples, downloaded files or fitted limits."""
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def lean():
    path = Path(__file__).resolve().with_name("Audit.lean")
    run = subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean",
                          "-j2", "-DwarningAsError=true", str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    names = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    verified = re.findall(r"'Ramp262\.(\w+)' depends on axioms: \[([^\]]*)\]", run.stdout)
    verified.extend((n, "") for n in re.findall(
        r"'Ramp262\.(\w+)' does not depend on any axioms", run.stdout))
    assert sorted(names) == sorted(n for n, _ in verified)
    assert len(names) == len(set(names)) == 25
    assert all(not axs or set(axs.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, axs in verified)
    print("RMP Lean", len(names))


def same(a, b, tol=4.e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def norm2(a):
    return np.sum(a*a, axis=-1)


def size(a):
    return np.sqrt(norm2(a))


def normalize(a):
    return a/size(a)[..., None]


def inverse(a):
    return a*np.array([1., -1., -1., -1.])


def mul(a, b, *factors):
    x, y, z, w = np.moveaxis(a, -1, 0)
    s, t, u, v = np.moveaxis(b, -1, 0)
    c = np.stack((x*s-y*t-z*u-w*v, x*t+y*s+z*v-w*u,
                  x*u-y*v+z*s+w*t, x*v+y*u-z*t+w*s), axis=-1)
    for f in factors:
        c = mul(c, f)
    return c


def adjoint(u, a):
    return mul(u, a, inverse(u))


def expq(a, r=1.):
    t = r*size(a)
    val = (r*np.sinc(t/np.pi))[..., None]*a
    val[..., 0] = np.cos(t)
    return val


def joint_tilt():
    """RMP3-4. A Q8 wall with two parallel links. All 64 axial gauges retained."""
    rng = np.random.default_rng(26200)
    basis = np.vstack((np.eye(4), -np.eye(4)))
    q = basis[np.array(list(product(range(8), repeat=2)))]
    perms = []
    for h, g in q:
        translated = mul(h, q, inverse(g))
        ids = np.argmax(translated @ basis.T, axis=-1)
        perm = ids[:, 0]*8 + ids[:, 1]
        same(q[perm], translated)
        perms.append(perm)
    perms = np.stack(perms)
    P = np.eye(64)[perms].mean(0)
    same(P @ P, P)
    base = q.reshape((64, 8))
    diff = base[None, :, :] - base[:, None, :]
    counts = [0]*4
    for beta in (.35, .75, 1.5, 3.):
        m = np.exp(rng.uniform(.1, .6)*np.sum(q[:, 0]*q[:, 1], axis=-1))
        C = np.outer(m, m)*np.exp(-beta*norm2(diff)/2)
        C /= np.linalg.norm(C, 2)
        B = C @ P
        same(C @ P, P @ C)
        same(B, C[:, perms].mean(1))
        same(np.linalg.norm(B, 2), 1.)
        lam, U = np.linalg.eigh(C)
        assert lam.min() > 1.e-6
        inv_sqrt = (U / np.sqrt(lam)) @ U.T
        N = 18
        Z = np.trace(np.linalg.matrix_power(B, N))
        for j in (1, 2, 3, 5, 8):
            axial = np.linalg.matrix_power(C, j)
            tail = np.linalg.matrix_power(B, N-j)
            rho = np.trace(tail)/Z
            same(np.trace(axial @ tail), Z)
            for _ in range(10):
                path, perm = np.eye(64), np.arange(64)
                for s in rng.integers(0, len(perms), j):
                    path = path @ C[:, perms[s]]
                    perm = perm[perms[s]]
                same(path, axial[:, perm])
                counts[0] += 1
            for nb in (1, 2):
                sq = norm2(diff[..., :4*nb])
                for _ in range(5):
                    theta = rng.normal(0., .18, 4*nb)
                    theta2 = float(theta @ theta)
                    gain = np.exp(diff[..., :4*nb] @ theta)
                    Ct = C*gain
                    op = np.linalg.norm(inv_sqrt @ Ct @ inv_sqrt, 2)
                    assert op <= np.exp(theta2/(2*beta))+1.e-9
                    left = np.trace(np.linalg.matrix_power(Ct, j) @ tail)/Z
                    direct = (((axial*gain)[:, perms]).mean(1)*tail.T).sum()/Z
                    same(left, direct)
                    assert left <= rho*np.exp(j*theta2/(2*beta))+1.e-11
                    counts[1] += 1
                for t in (.02, .1, .25, .5):
                    y = axial*np.exp((beta*t/(2*j))*sq)
                    assert (y*tail.T).sum()/Z <= rho*(1.-t)**(-2*nb)+1.e-11
                    counts[2] += 1
                counts[3] += 64**2
    return tuple(counts)


def scalar_taper():
    """RMP8, including the first jump. The first inequality also has a Lean proof."""
    rng = np.random.default_rng(26201)
    counts = [0]*3
    for d in (*range(1, 28), 48, 96, 257):
        a = rng.uniform(.01, np.pi, 80)
        u = a*np.exp(rng.uniform(-4., 2., len(a)))
        u[:4] = a[:4]/np.sqrt(d)
        a[4:7] = 0.
        u[4:7] = 0.
        t = np.arange(1, d+1)[:, None]/d
        z = np.vstack((a, np.minimum(a, u/np.sqrt(t))))
        k = np.vstack((np.ones((1, 1)), 1.-t))
        f = k*z
        rhs = z[:-1]**4-z[1:]**4
        assert np.all(d*u*u*np.diff(z, axis=0)**2 <= rhs+1.e-10)
        cost = (np.diff(f, axis=0)**2).sum(0)*d
        quad = np.divide(a**4, u*u, out=np.zeros_like(a), where=(u > 0))
        assert np.all(cost <= 2*a*a+.25*quad+1.e-10)
        counts[0] += len(a)
        counts[1] += d*len(a)
        counts[2] += int((z[1] < a).sum())
    return tuple(counts)


def walls():
    """RMP18. Exhaust two true arms of a positive kernel on Dic4 with central flip."""
    rng = np.random.default_rng(26202)
    g = np.arange(16)
    x, y = g[:, None], g[None, :]
    # x^a y^b = index a+8b, x^8=1, y^2=x^4 and y x y^-1=x^-1.
    mulg = (x % 8+(1-2*(x//8))*(y % 8)+4*(x//8)*(y//8)) % 8 + 8*((x//8) ^ (y//8))
    invg = np.argmin(mulg, axis=1)
    assert np.all(mulg[g, invg] == 0)
    assert np.array_equal(mulg[mulg[..., None], g], mulg[g[:, None, None], mulg])
    z = mulg[4]
    assert np.array_equal(z, mulg[:, 4])
    assert not np.array_equal(mulg, mulg.T)
    counts = [0]*4
    for _ in range(5):
        V = rng.uniform(.001, 1., (16, 10))
        K = V @ V.T
        B = K + K[z][:, z]
        B /= np.linalg.norm(B, 2)
        H = B @ B
        Z = np.trace(H @ H)
        rep = mulg[:, invg]
        same((H[rep]**2).sum((1, 2)), np.full(16, Z))
        # Distinct permutations of the interior states on the two arms.
        left = [rng.permutation(16) for _ in range(2)]
        right = [rng.permutation(16) for _ in range(2)]

        def full(a, j):
            start = rep[a]
            A = B[start, :][:, left[j]][:, :, None]*B[left[j], :][None, :, :]
            C = B[start, :][:, right[j]][:, :, None]*B[right[j], :][None, :, :]
            return A[:, :, None, :]*C[:, None, :, :]/Z

        for u in (0, 1, 2, 3, 5, 7):
            h = mulg[u, u]
            for mid in (0, 2, 9, 15):
                a, b = mulg[invg[u], mid], mulg[u, mid]
                assert mulg[b, invg[a]] == h
                p, q = full(a, 0), full(b, 1)
                same(p.sum((1, 2)), H[rep[a]]**2/Z)
                same(q.sum((1, 2)), H[rep[b]]**2/Z)
                affinity = (H[rep[a]]*H[rep[b]]).sum()/Z
                raw = np.sqrt(p*q).sum()
                assert raw <= affinity+1.e-11
                counts[0] += 1
                counts[1] += p.size
                counts[2] += int(raw+1.e-10 < affinity)
                for j in (0, 1):
                    end = mulg[z[h] if j else h, g]
                    kernel = H[rep[end]]
                    reported = kernel[..., z] if j else kernel
                    vals = (H[rep]*reported).sum((1, 2))/Z
                    same(vals, np.full(16, affinity))
                    counts[3] += len(vals)
    assert counts[2] > 0
    return tuple(counts)

def slab_face(V, a, axis):
    return mul(V, np.roll(a, -1, axis=axis),
               inverse(np.roll(V, -1, axis=0)), inverse(a))


def horizontal_face(l, a, b):
    return mul(l, b, inverse(np.roll(l, -1, axis=0)), inverse(a))


def all_faces(q):
    vals = []
    for i in range(4):
        for j in range(i+1, 4):
            a, b = q[..., i, :], q[..., j, :]
            vals.append(mul(a, np.roll(b, -1, axis=i),
                            inverse(np.roll(a, -1, axis=j)), inverse(b))[..., 0].sum())
    return np.sum(vals)


def block_caps(q, A, n=2, L=16.):
    """Block envelopes on a periodically identified slice at fixed times."""
    a2 = norm2(A)
    g = expq(A)
    energy = []
    for axis in (1, 2):
        V = q[..., axis+1, :]
        energy.append(2*norm2(mul(V, np.roll(g, -1, axis=axis))-mul(g, V)))
    u = np.zeros_like(a2)
    flat = np.zeros_like(a2)
    cap_sum = 0.
    _, h, w = a2.shape
    for j in range(0, h, n):
        for k in range(0, w, n):
            s = np.s_[:, j:j+n, k:k+n]
            m = a2[s].sum((1, 2))
            E = (energy[0][:, j:j+n-1, k:k+n].sum((1, 2))
                 + energy[1][:, j:j+n, k:k+n-1].sum((1, 2)))
            u2 = m/L+E
            flat[s] = np.sqrt(u2)[:, None, None]
            cap_sum += u2.sum()
    for i in range(-n, n+1):
        for j in range(-n, n+1):
            gain = max(1.-(abs(i)+abs(j))/n, 0.)
            u = np.maximum(u, gain*np.roll(flat, (i, j), axis=(1, 2)))
    loss = sum(((u-np.roll(u, -1, axis=i))**2).sum() for i in (1, 2))
    assert loss <= 36*cap_sum+1.e-10
    assert np.all(u >= flat)
    return u


def ramps():
    """Both orientations. Sum the entire 4D action separately from the changed faces."""
    rng = np.random.default_rng(26203)
    counts = [0]*7
    for d, scale in product((1, 2, 3, 5, 8, 13), (0., .015, .09, .5, 2.)):
        N = 2*(d+1)
        grid = (4, 6, 6)
        nt = np.prod(grid).item()
        q = rng.normal(size=(N, *grid, 4, 4))*scale
        q[..., 0] += 1.
        q = normalize(q)
        A = rng.normal(size=(*grid, 4))
        A[..., 0] = 0.
        A = normalize(A)*rng.uniform(0., np.pi, (*grid, 1))
        A[1::2] = 0.
        # Piecewise constant test including the logarithm pole and zero sites.
        A[0] = np.array([0., np.pi, 0., 0.])
        A[2, 0, 0] = 0.
        a = size(A)
        u = block_caps(q[0], A)
        profile = [A]
        for j in range(1, d+1):
            radius = u*np.sqrt(d/j)
            cut = np.divide(radius, a, out=np.ones_like(a), where=(a > 0))
            profile.append(A*((1.-j/d)*np.minimum(1., cut))[..., None])
            counts[1] += int(((a > radius) & (j < d)).sum())
        cost = (np.diff(np.stack(profile), axis=0)**2).sum()
        quad = np.divide(a**4, u*u, out=np.zeros_like(a), where=(u > 0))
        assert cost*d <= (2*a*a+.25*quad).sum()+1.e-9
        shifts, paths = {}, []
        for direction in (1, -1):
            P = np.zeros_like(A)
            P[..., 0] = 1.
            for j in range(d):
                i, k = (direction*j) % N, (direction*(j+1)) % N
                l = q[i, ..., 0, :] if direction == 1 else inverse(q[k, ..., 0, :])
                shift = adjoint(inverse(P), profile[j])
                if i in shifts:
                    same(shifts[i], shift)
                    assert i == j == 0
                shifts[i] = shift
                delta = adjoint(inverse(P), profile[j+1]-profile[j])
                paths.append((i, k, j, l, delta))
                for axis in (1, 2):
                    V, V0 = q[i, ..., axis+1, :], q[0, ..., axis+1, :]
                    transported = mul(P, V, inverse(np.roll(P, -1, axis=axis)))
                    N0 = size(A-adjoint(V0, np.roll(A, -1, axis=axis)))
                    nj = size(shift-adjoint(V, np.roll(shift, -1, axis=axis)))
                    if j:
                        du = abs(u-np.roll(u, -1, axis=axis))
                        bound = N0+np.sqrt(d/j)*(du+2*u*size(transported-V0))
                        assert np.all(nj <= bound+1.e-10)
                        counts[2] += nt
                    else:
                        same(nj, N0)
                P = mul(P, l)
        assert len(shifts) == 2*d-1 and d+1 not in shifts

        def action(r):
            field = q.copy()
            for i, X in shifts.items():
                field[i, ..., 1, :] = mul(expq(X, r), q[i, ..., 1, :])
            # Includes all six orientations and the unaltered wall opposite the start.
            direct = all_faces(field)
            crossing, tangent = 0., 0.
            for i, k, j, l, delta in paths:
                e0 = horizontal_face(l, q[i, ..., 1, :], q[k, ..., 1, :])
                e1 = horizontal_face(l, field[i, ..., 1, :], field[k, ..., 1, :])
                same(e1[..., 0], mul(expq(delta, r), e0)[..., 0])
                crossing += (e1-e0)[..., 0].sum()
                counts[3] += nt
                X = shifts[i]
                for axis in (1, 2):
                    V = q[i, ..., axis+1, :]
                    e0 = slab_face(V, q[i, ..., 1, :], axis)
                    e1 = slab_face(V, field[i, ..., 1, :], axis)
                    Y = adjoint(V, np.roll(X, -1, axis=axis))
                    same(e1, mul(expq(Y, r), e0, expq(X, -r)))
                    tangent += (.5 if j == 0 else 1.)*(e1-e0)[..., 0].sum()
                    D = Y-X
                    second = mul(Y, Y, e1)-2*mul(Y, e1, X)+mul(e1, X, X)
                    reduced = -norm2(D)*e1[..., 0]+mul(mul(D, X)-mul(X, D), e1)[..., 0]
                    same(second[..., 0], reduced)
                    counts[4] += nt
            return direct, crossing+tangent, field

        results = {r: action(r) for r in (-.5, 0., .5, 1., 2.)}
        for r, (val, pred, _) in results.items():
            same(val-results[0.][0], pred, 3.e-9)
        for r0, half in ((0., .5), (1., 1.)):
            limit = 2*cost
            ref = results[r0][2]
            for i, k, j, l, delta in paths:
                X = shifts[i]
                for axis in (1, 2):
                    V = q[i, ..., axis+1, :]
                    Y = adjoint(V, np.roll(X, -1, axis=axis))
                    v = 1.-slab_face(V, ref[i, ..., 1, :], axis)[..., 0]
                    bound = (2.+2.*np.pi)*norm2(Y-X)+2*norm2(X)*v
                    limit += (.5 if j == 0 else 1.)*bound.sum()
                    for r in (r0-half, r0, r0+half):
                        E = slab_face(V, results[r][2][i, ..., 1, :], axis)
                        val = (mul(Y, Y, E)-2*mul(Y, E, X)+mul(E, X, X))[..., 0]
                        assert np.all(abs(val) <= bound+1.e-9)
                        counts[5] += nt
            diff = results[r0-half][0]+results[r0+half][0]-2*results[r0][0]
            assert abs(diff) <= half*half*limit+1.e-8
            counts[6] += 1
        counts[0] += 1
    assert counts[1] > 0
    return tuple(counts)

def hidden():
    """RMP20-26. Exact finite sums over visible signs and hidden reports."""
    rng = np.random.default_rng(26204)
    rho = .0005
    counts = [0]*5
    for n, h in product((1, 2, 4, 6), (2, 4, 9)):
        W = np.array(list(product((-1., 1.), repeat=n)))
        for _ in range(32):
            beta = rng.uniform(3., 14.)
            d = rng.uniform(.08, .95, n)
            D = d*d/beta
            E = D.sum()
            bad = rng.uniform(size=(h, n)) < .16
            large = rng.uniform(size=n) < .12
            z = (2*rng.integers(0, 2, (h, n))-1)*bad*3.
            U = E+beta*((~(bad | large)) @ D)
            J0 = (bad | large) @ D
            ref = []
            for sign in (-1., 1.):
                weights = np.exp(W @ (z+sign*d).T)
                den = weights.sum(0)
                prior = np.exp(rng.uniform(-3., 3., h))
                prior /= prior.sum()
                ref.append((weights/den*prior, prior/den))
            (p, base), (q, alt) = ref
            same(p.sum(), 1.)
            same(q.sum(), 1.)
            report = np.log(alt/base)
            same(np.log(q/p), report[None, :]+(W @ (2*d))[:, None])
            vw, vx = p.sum(1), q.sum(1)
            g = np.sqrt(vw*vx)
            s, t = p/vw[:, None], q/vx[:, None]
            hh = np.sqrt(s*t).sum(1)
            nu = np.sqrt(s*t)/hh[:, None]
            same(nu.sum(1), np.ones(len(W)))
            chi = .5*np.log(s @ np.exp(report))-np.log(s @ np.exp(report/2))
            same(np.exp(-chi), hh)
            same(np.sqrt(p*q), (g*hh)[:, None]*nu)
            assert (np.sqrt(p*q) @ np.exp(rho*U)).sum() <= 1.+1.e-11
            # Each large chord is assigned exactly once, by visible record.
            A = ((~large)[None, :]*bad)[None, :, :] | ((W > 0)*large)[:, None, :]
            B = ((W < 0)*large)[:, None, :]
            Fa = ((A @ D)*s).sum(1)
            Fb = ((B @ D)*t).sum(1)
            bound = np.sqrt(E*(Fa+Fb))/hh
            assert np.all(nu @ J0 <= bound+1.e-11)
            val = rho*(E+beta*np.maximum(0., E-bound))-chi
            assert np.sum(g*np.exp(val)) <= 1.+1.e-11
            for C in (.01, .1, .5, 2.):
                hits = (chi <= C) & (Fa+Fb <= np.exp(-2*C)*E/4)
                assert g[hits].sum() <= np.exp(C-rho*beta*E/2)+1.e-11
                for fee, law in ((Fa, vw), (Fb, vx)):
                    threshold = np.exp(-2*C)*E/8
                    mass = g[fee > threshold].sum()
                    assert threshold*mass*mass <= fee @ law+1.e-11
                    counts[3] += 1
                counts[4] += int(hits.sum())
            counts[0] += 1
            counts[1] += len(W)*h
            counts[2] += len(W)
    assert counts[4] > 0
    return tuple(counts)


def projected_hidden():
    """RMP 7.2. Discard an independent-of-W nuisance after fixing its cell."""
    rng = np.random.default_rng(26207)
    counts = [0]*3
    for nw, cells, hidden_count in product((3, 8, 11), (2, 4), (2, 5)):
        for _ in range(20):
            W = np.exp(rng.uniform(-2., 2., (nw, cells)))
            coeff = np.exp(rng.uniform(-1., 1., (2, nw)))
            pole = np.exp(rng.uniform(-2., 2., (2, cells, hidden_count)))
            table = W[None, :, :, None]*coeff[:, :, None, None]*pole[:, None, :, :]
            table /= table.sum((1, 2, 3))[:, None, None, None]
            cond = table/table.sum((2, 3))[:, :, None, None]
            prior, target = cond
            h_full = np.sqrt(prior*target).sum((1, 2))
            h_cell = np.sqrt(prior.sum(2)*target.sum(2)).sum(1)
            ratio = pole[1]/pole[0]
            cell_ratio = (prior*ratio).sum(2)/prior.sum(2)
            pred = (prior.sum(2)*np.sqrt(cell_ratio)).sum(1)/np.sqrt((prior*ratio).sum((1, 2)))
            same(h_cell, pred)
            assert np.all(h_full <= h_cell+1.e-11)
            coarse = table.sum(3)
            W_full = table/table.sum(1, keepdims=True)
            W_cell = coarse/coarse.sum(1, keepdims=True)
            same(W_full, np.broadcast_to(W_cell[..., None], W_full.shape))
            counts[0] += 1
            counts[1] += nw
            counts[2] += int((h_full+1.e-7 < h_cell).sum())
    assert counts[2] > 0
    return tuple(counts)


def hidden_counterexample():
    """RMP20. Exact visible cancellation need not leave hidden overlap."""
    w = np.array([1., -1.])[:, None]
    r = w.T
    prev = 1.
    for n in range(1, 40):
        c = 1.-2.**(-n)
        def law(a):
            table = (1.+.5*w*r)*(1.+.5*c*a*w)*(1.-c*a*r)
            return table/table.sum()
        p, q = law(1), law(-1)
        same(p.sum(1), [.5, .5])
        same(q.sum(1), [.5, .5])
        h = np.sqrt(p*q).sum()
        assert h < prev
        prev = h
    assert prev < 3.e-6
    return n


def matrix_test():
    """RMP27-29. Q8 triples with two vertices and three common endpoint pairs."""
    rng = np.random.default_rng(26205)
    vertices = np.vstack((np.eye(4), -np.eye(4)))
    ids = np.array(list(product(range(8), repeat=3)))
    W = vertices[ids]
    base = W.reshape((len(W), 12))
    pairs = list(product(vertices, repeat=2))
    shifts = []
    for x, y in pairs:
        perm = np.argmax(mul(inverse(x), vertices, y) @ vertices.T, axis=1)
        shifts.append(perm[ids] @ np.array([64, 8, 1]))

    def derivative(v):
        lift = np.eye(8).reshape(8, 2, 4)
        return (mul(v, lift[:, 1:2])-mul(lift[:, 0:1], v)).reshape(8, 12).T

    counts = [0]*5
    for beta in (.25, .8, 1.5, 3., 6.):
        for _ in range(8):
            V = normalize(rng.normal(size=(3, 4)))
            p = np.exp(beta*(base @ V.ravel())+rng.uniform(-1., 1., len(W)))
            p /= p.sum()
            m = (p @ base).reshape(3, 4)
            z = base-m.ravel()
            cov = z.T @ (p[:, None]*z)
            w0 = np.linalg.eigvalsh(cov)[-1]

            # Equivariant remaining staples on the same finite wall.
            rest = np.roll(W, 1, axis=1) + np.roll(W, -1, axis=1)

            def wall_read(b):
                L = rest+b
                return 3*W/beta-L+W*np.sum(W*L, axis=-1, keepdims=True)

            obs = wall_read(V).reshape(len(W), 12)
            mw = p @ obs
            centered = obs-mw
            w1 = np.linalg.eigvalsh(centered.T @ (p[:, None]*centered))[-1]
            dV, dm = derivative(V), derivative(m)
            ev, U = np.linalg.eigh(dV.T @ dV)
            assert ev[0] < 1.e-10 and ev[1] > 1.e-7
            same(dm @ U[:, 0], np.zeros(12))
            T = U[:, 1:]/np.sqrt(ev[1:])
            same(T.T @ dV.T @ dV @ T, np.eye(7))
            signed = dV.T @ derivative(V+mw.reshape(3, 4))
            mixed = dm.T @ dm+(signed+signed.T)*.5
            alpha = np.linalg.eigvalsh(T.T @ mixed @ T)[0]
            for w in (np.full(3, w0), abs(cov).sum(1).reshape(3, 4).max(1)):
                assert np.linalg.eigvalsh(np.diag(np.repeat(w, 4))-cov)[0] >= -1.e-10
                residual = (dm @ T)/np.sqrt(np.repeat(w, 4))[:, None]
                kappa = np.linalg.eigvalsh(residual.T @ residual)[0]
                assert kappa >= -1.e-10
                counts[0] += 1
                for (x, y), perm in zip(pairs, shifts):
                    q = np.zeros_like(p)
                    q[perm] = p
                    h = np.sqrt(p*q).sum()
                    change = m-mul(inverse(x), m, y)
                    delta = np.sum(norm2(change)/w)
                    E = 2*norm2(mul(V, y)-mul(x, V)).sum()
                    f = base @ (change/w[:, None]).ravel()
                    same((p-q) @ f, delta)
                    for measure in (p, q):
                        assert measure @ ((f-measure @ f)**2) <= delta+1.e-10
                    assert (1.+.25*delta)*h*h <= 1.+1.e-10
                    assert kappa*E/2 <= delta+1.e-10
                    if E > 1.e-7 and w[0] == w0:
                        target = mul(inverse(x), V, y)
                        gap = target-V
                        target_obs = wall_read(target).reshape(len(W), 12)
                        same(q @ target_obs, mul(inverse(x), mw.reshape(3, 4), y).ravel())
                        radial = ((gap*W).sum(-1)**2).sum(-1)
                        same((obs-target_obs) @ gap.ravel(), E/2-radial)
                        k0 = norm2(change).sum()/(E/2)
                        vec = np.r_[x, y]
                        a0 = vec @ signed @ vec/(E/2)
                        same((p @ obs - q @ target_obs) @ gap.ravel(), E*(1.-a0)/2)
                        assert h*h*k0 <= 8*w0/E+1.e-10
                        assert h*abs(a0) <= k0+w0+2*np.sqrt(2*w1/E)+1.e-10
                        assert alpha <= a0+k0+1.e-10
                        assert alpha*h**3 <= 16*w0/E+w0+2*np.sqrt(2*w1/E)+1.e-10
                        counts[4] += 1
                    counts[1] += 1
                    counts[2] += int(E > 1.e-7)
                    counts[3] += int(h < .2)
    assert counts[3] > 0
    return tuple(counts)


def score_flow():
    """RMP30. Polar quadrature for S^3, an axial flow and three hidden staples."""
    rng = np.random.default_rng(26206)
    n = 384
    theta = np.arange(1, n+1)*np.pi/(n+1)
    u = np.cos(theta)
    mass = 2*np.sin(theta)**2/(n+1)
    staple = np.array([-2., 0., 2.])
    delta = 2.
    E = 2*delta**2
    counts = [0]*4
    for beta in (1., 1.5, 3., 6., 12.):
        for _ in range(13):
            rows = []
            for b in (-1., 1.):
                c = rng.uniform(-1., 1., len(staple))
                y = beta*(b+staple)
                raw = np.exp(c+np.outer(u, y))
                joint = mass[:, None]*raw
                Z = joint.sum()
                joint /= Z
                G = delta*(np.outer(1.-u*u, y)-3*u[:, None])
                marginal = joint.sum(1)
                score = (joint*G).sum(1)/marginal
                conditional_staple = (joint @ staple)/marginal
                same((joint*G).sum(), 0.)
                for t in (-.5, -.19, -.05, .05, .19, .5):
                    a = delta*t
                    v = (u+np.tanh(a))/(1.+u*np.tanh(a))
                    jac = (np.cosh(a)+u*np.sinh(a))**(-3)
                    after = np.exp(c+np.outer(v, y))
                    same((mass*jac) @ after.sum(1), Z, 2.e-10)
                    upper = np.exp(5*beta*E*t*t)
                    assert marginal @ np.exp(t*score) <= upper+1.e-10
                    counts[0] += 1
                rows.append((marginal, score, conditional_staple))
            (p, g0, s0), (q, g1, s1) = rows
            R = delta*(1.-u*u)*(delta-s0+s1)
            same(g1-g0, beta*R)
            gamma = np.sqrt(p*q)
            for t in (-.17, -.05, -.01, .01, .05, .17):
                assert gamma @ np.exp(t*beta*R) <= np.exp(20*beta*E*t*t)+1.e-10
                counts[1] += 1
            counts[2] += n
    for _ in range(100):
        V, W, a, b, x, y, m = normalize(rng.normal(size=(7, 19, 4)))
        src, tar = mul(inverse(a), V, b), mul(inverse(x), V, y)
        D = tar-src
        g, h = mul(x, inverse(a)), mul(y, inverse(b))
        plus = mul(inverse(g), V, h)-V
        minus = mul(g, V, inverse(h))-V
        same(mul(a, D, inverse(b)), plus)
        same(-mul(x, D, inverse(y)), minus)
        same(((plus+minus)*m).sum(), -(plus*(mul(inverse(g), m, h)-m)).sum())
        v = 2.-((src+tar)*W).sum(1)
        assert np.all((D*W).sum(1)**2 <= norm2(D)*v+1.e-10)
        counts[3] += len(v)
    return tuple(counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    for test in (joint_tilt, scalar_taper, walls, ramps, hidden, projected_hidden, hidden_counterexample,
                 matrix_test, score_flow):
        print("RMP", test.__name__, test(), flush=True)
    if "--lean" in sys.argv:
        lean()

