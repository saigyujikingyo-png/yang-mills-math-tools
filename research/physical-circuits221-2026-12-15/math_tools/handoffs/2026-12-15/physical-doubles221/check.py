"""DM221. Finite tests of two-replica exchanges, path reconstruction, and action derivatives."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
from pathlib import Path
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
import math
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2211227)
counts = Counter()


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((lib / "Mathlib").is_dir() for lib in libs)
    path = HERE / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    prints = re.findall(r"^#print axioms (\w+)", src, re.M)
    assert names and len(set(names)) == len(names) and sorted(prints) == sorted(names)
    r = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(path)],
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout, end="")
    r.check_returncode()
    results = re.findall(r"'Doubles221\.(\w+)' depends on axioms: \[([^\]]+)\]", r.stdout)
    results.extend((s, "") for s in
                   re.findall(r"'Doubles221\.(\w+)' does not depend on any axioms", r.stdout))
    assert sorted(s for s, _ in results) == sorted(names)
    for name, ax in results:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, ax)
    print(version, len(results), "theorems checked")


def close(x, y, atol=4.e-9):
    if not np.allclose(x, y, rtol=atol, atol=atol):
        raise AssertionError((np.max(np.abs(np.asarray(x)-y)), atol))


def le(x, y, atol=4.e-9):
    if not np.all(np.asarray(x) <= np.asarray(y) + atol*(1+np.abs(y))):
        raise AssertionError((np.max(np.asarray(x)-y), atol))


def rational_tables():
    """Independent enumeration over the two ordered pairs; exact arithmetic."""
    one = Fr(1)
    for data in product((1, 2, 9), repeat=4):
        p = {(i, j): Fr(data[2*i+j], sum(data)) for i, j in product(range(2), repeat=2)}
        mu = [p[i, 0] + p[i, 1] for i in range(2)]
        nu = [p[0, i] + p[1, i] for i in range(2)]
        f = {(i, j): p[i, j]/(mu[i]*nu[j]) for i, j in p}
        acceptance, err, overlap = {}, Fr(0), Fr(0)
        for i, j in p:
            a, b, s = Fr(0), Fr(0), Fr(0)
            for u, v in p:
                r = f[i, v]*f[u, j]/(f[i, j]*f[u, v])
                t = min(one, r)
                direct = p[i, j]*p[u, v]
                cross = p[i, v]*p[u, j]
                assert direct*r == cross
                assert direct*t == cross*min(one, 1/r)
                a += p[u, v]*t
                b += p[i, v]*p[u, j]/(mu[i]*nu[j])*min(one, 1/r)
                s += p[u, v]*r
                overlap += min(direct, cross)
                err += direct*int((i-u)*(j-v) <= 0)
                counts["rational_ordered_pairs"] += 1
            assert b == a*f[i, j] and s == 1/f[i, j] and a <= s
            acceptance[i, j] = a
        assert overlap <= 2*err
        for cap, floor in product((1, 2, 7), (Fr(1, 20), Fr(1, 3), Fr(4, 5))):
            bad = sum(p[i, j] for i, j in p if f[i, j] <= cap and acceptance[i, j] <= floor)
            assert bad**3 <= cap**2*floor
            counts["exact_small_acceptance"] += 1


def folded(plus, minus):
    """Keep both faces at every internal cut, identify both true endpoints."""
    assert len(plus) == len(minus) >= 2
    first = np.einsum("ia,ib->iab", plus[0], minus[0])
    last = np.einsum("ai,bi->abi", plus[-1], minus[-1])
    return [first.reshape(first.shape[0], -1),
            *(np.kron(a, b) for a, b in zip(plus[1:-1], minus[1:-1])),
            last.reshape(-1, last.shape[-1])]


def product_ordered(mats):
    x = mats[0]
    for m in mats[1:]:
        x = x @ m
    return x


def marginals(steps):
    left = [np.ones(steps[0].shape[0])]
    for step in steps:
        left.append(left[-1]@step)
    right = [None]*len(steps) + [np.ones(steps[-1].shape[1])]
    for j in reversed(range(len(steps))):
        right[j] = steps[j]@right[j+1]
    z = left[-1].sum()
    mu = [x*y/z for x, y in zip(left, right)]
    p = [np.outer(left[i], right[i+1])*s/z for i, s in enumerate(steps)]
    f = [m/np.outer(mu[i], mu[i+1]) for i, m in enumerate(p)]
    exact = product_ordered(steps)/z
    close(product_ordered([s*nu for s, nu in zip(f, mu[1:])])*mu[0][:, None], exact)
    for a, b, q in zip(mu, mu[1:], p):
        close(a, q.sum(axis=1))
        close(b, q.sum(axis=0))
    return mu, p, f, exact/np.outer(mu[0], mu[-1])


def tagged_pair(mu, nu, f, raw):
    """K[x,y,z] holds x fixed. z is a proposed replacement for y."""
    joint = mu[:, None]*f*nu
    true_y = f*nu
    true_x = f.T*mu
    direct = np.einsum("xy,uz->xyuz", f, f)
    cross = direct.transpose(0, 3, 2, 1)
    odds = cross/direct
    k0 = np.einsum("xy,uz->xyuz", raw, raw)
    close(odds, k0.transpose(0, 3, 2, 1)/k0)
    q = np.minimum(1., odds)
    reverse = q.transpose(0, 3, 2, 1)
    moved = (q*joint).sum(axis=2)
    a = moved.sum(axis=2)
    b = np.einsum("xyuz,xz,yu->xy", reverse, true_y, true_x, optimize=True)
    close(b, a*f)
    close((odds*joint).sum(axis=(2, 3)), 1/f)
    le(a*f, 1.)
    kap = moved/true_y[:, None, :]
    close(kap, kap.transpose(0, 2, 1))
    den = f[:, None, None, :]
    test = np.minimum(f[None, None, :, :]/den,
                      f.T[None, :, :, None]/f[:, :, None, None])
    close(kap, (test*mu[None, None, :, None]).sum(axis=2))
    eye = np.eye(len(nu))
    K = moved + (1-a[:, :, None])*eye
    close(K.sum(axis=2), 1.)
    close(np.einsum("xy,xyz->xz", true_y, K), true_y)
    weight = joint[:, :, None]*true_y[:, None, :]
    counts["ordered_swaps"] += q.size
    for R in (.8, 1., 1.5, 2., 8.):
        low = np.where(f <= R, f, 0.)
        g = low.T@(mu[:, None]*low)
        good = (f[:, :, None] <= R) & (f[:, None, :] <= R)
        le((g[None, :, :]*good)/R**2, kap)
        delta = joint[f > R].sum()
        for eta in (.002, .1, .5):
            r = eta/R**2
            bad = weight[kap < r].sum()
            le(bad, 2*delta + eta)
            defect = np.maximum(r*true_y[:, None, :]-K, 0.).sum(axis=2)
            le(np.sum(defect*joint), r*bad)
            diff = np.broadcast_to(eye, K.shape) - true_y[:, None, :]
            tv = .5*np.sum(abs(diff)*joint[:, :, None])
            for t in range(1, 6):
                diff = diff@K
                tv_new = .5*np.sum(abs(diff)*joint[:, :, None])
                le(tv_new, (1-r)*tv+2*r*bad)
                le(tv_new, (1-r)**t+4*delta+2*eta)
                le(np.sum(joint*((1-a)**t-true_y)), tv_new)
                tv = tv_new
                counts["tv_recursions"] += 1
    for lam in (.0001, .01, .2, .7):
        proxy = b/np.maximum(lam, a)
        le(proxy, f)
        le(proxy, 1/lam)
        le(np.sum((f-proxy)*mu[:, None]*nu), np.sum(joint[a < lam]))
        counts["clipped_entries"] += f.size
    return a, b, K


def density_product(kernels, mu):
    if len(kernels) == 1:
        return kernels[0]
    return product_ordered([u*v for u, v in zip(kernels[:-1], mu[1:-1])] + [kernels[-1]])


def empirical(steps, mu, entries, exact):
    """One iid path array reused at every wall. Check the realized sup recurrence."""
    m = len(steps)
    n = 27
    paths = [RNG.choice(len(mu[0]), n, p=mu[0])]
    for s, law in zip(steps, mu[1:]):
        probs = s[paths[-1]]*law
        paths.append((RNG.random((n, 1)) > np.cumsum(probs, axis=1)).sum(axis=1))
    cmat = [s[np.ix_(u, v)] for s, u, v in zip(entries, paths, paths[1:])]
    noise = [RNG.uniform(-.0004, .0004, size=s.shape) for s in cmat]
    est = [np.maximum(1.e-20, s+z) for s, z in zip(cmat, noise)]
    hat = est[-1]
    error = np.max(abs(hat-cmat[-1]))
    for i in reversed(range(m-1)):
        next_ref = density_product(entries[i+1:], mu[i+1:])[np.ix_(paths[i+1], paths[-1])]
        ref = density_product(entries[i:], mu[i:])[np.ix_(paths[i], paths[-1])]
        eps = np.max(abs(cmat[i]@next_ref/n-ref))
        scale = est[i].sum(axis=1).max()/n
        hat = est[i]@hat/n
        updated = np.max(abs(hat-ref))
        le(updated, scale*error+eps+.0004*next_ref.max())
        error = updated
        counts["sampled_intermediate_terms"] += n**3
    close(hat, product_ordered([s/n for s in est])*n)
    cap = density_product(entries, mu)
    le(cap, exact)
    close(np.sum((1-cap/exact)*(mu[0][:, None]*exact*mu[-1])),
          1-mu[0]@cap@mu[-1])


def path_examples():
    for r in range(60):
        m = RNG.integers(2, 8)
        labels = list(RNG.integers(2, 6, m+1))
        steps = [np.exp(RNG.uniform(-3., 3., size=(i, j))) for i, j in zip(labels, labels[1:])]
        if r % 3 == 1:
            b = [labels[0], *RNG.integers(2, 4, m-1), labels[-1]]
            other = [np.exp(RNG.uniform(-2., 2., size=(i, j))) for i, j in zip(b, b[1:])]
            both = folded(steps, other)
            close(product_ordered(both), product_ordered(steps)*product_ordered(other))
            steps = both
            counts["folded_paths"] += 1
        mu, p, f, exact = marginals(steps)
        clipped = []
        budget = 0.
        for i, kernel in enumerate(f):
            a, b, K = tagged_pair(mu[i], mu[i+1], kernel, steps[i])
            lam = RNG.uniform(.15, .96)
            clipped.append(b/np.maximum(lam, a))
            budget += np.sum(p[i][a < lam])
            if r < 6:
                ar, br, rev = tagged_pair(mu[i+1], mu[i], kernel.T, steps[i].T)
                close(a, ar.T)
                close(b, br.T)
                for x, z in np.ndindex(kernel.shape):
                    ratios = np.minimum(1., kernel[x, z]*kernel /
                                        np.outer(kernel[:, z], kernel[x, :]))
                    for t in (1, 3, 12):
                        fy = np.linalg.matrix_power(K[x], t)
                        fx = np.linalg.matrix_power(rev[z], t)
                        oracle = fy@ratios.T@fx.T
                        tv1 = np.sum(abs(fy-kernel[x]*mu[i+1]), axis=1)/2
                        tv2 = np.sum(abs(fx-kernel[:, z]*mu[i]), axis=1)/2
                        le(abs(oracle-b[x, z]), tv1[:, None]+tv2[None, :])
                        counts["two_sided_revisits"] += oracle.size
        cap = density_product(clipped, mu)
        le(1-mu[0]@cap@mu[-1], budget)
        empirical(f, mu, clipped, exact)
        counts["ordered_paths"] += 1

def qmul(a, b):
    t = a[..., :1]*b[..., :1] - np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    u = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((t, u), axis=-1)


def qinv(a):
    return a*np.array([1., -1., -1., -1.])


def qexp(x):
    t = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), x*np.sinc(t/np.pi)), axis=-1)


def imag(x):
    return np.concatenate((np.zeros_like(x[..., :1]), x), axis=-1)


def adj(g, x):
    return qmul(qmul(g, x), qinv(g))


def edge_plus(x, d):
    return tuple(v+int(i == d) for i, v in enumerate(x))


def spatial_box(r):
    """Relative 0- and 1-forms, full plaquettes and a corner tree."""
    from scipy import sparse
    vs = list(product(range(r+1), repeat=4))
    vi = {v: i for i, v in enumerate(vs)}
    es = [(v, d) for v in vs for d in range(4) if v[d] < r]
    ei = {e: i for i, e in enumerate(es)}
    ii = np.asarray([vi[v] for v, d in es])
    jj = np.asarray([vi[edge_plus(v, d)] for v, d in es])
    active = np.asarray([all(0 < v[s] < r for s in range(4) if s != d)
                         for v, d in es])
    internal = np.asarray([all(0 < x < r for x in v) for v in vs])
    faces = [(v, a, b) for v in vs for a in range(4) for b in range(a+1, 4)
             if v[a] < r and v[b] < r]
    fi = {f: i for i, f in enumerate(faces)}
    corners = np.asarray([[ei[v, a], ei[edge_plus(v, a), b], ei[edge_plus(v, b), a], ei[v, b]]
                          for v, a, b in faces])
    c0 = np.asarray([vi[v] for v, a, b in faces])
    D = sparse.coo_matrix((np.tile([1., 1., -1., -1.], len(faces)),
                           (np.repeat(np.arange(len(faces)), 4), corners.ravel())),
                          shape=(len(faces), len(es))).tocsr()
    B = sparse.coo_matrix((np.tile([-1., 1.], len(es)),
                           (np.repeat(np.arange(len(es)), 2), np.stack([ii, jj], axis=1).ravel())),
                          shape=(len(es), len(vs))).tocsr()
    close(np.sum(abs(D@B)), 0.)
    Dr = D[:, active]
    Br = B[active][:, internal]
    H = (Dr.T@Dr + Br@Br.T).tocsc()
    parents = np.zeros(len(vs), dtype=int)
    pred = np.zeros(len(vs), dtype=int)
    depth = np.asarray([sum(v) for v in vs])
    for i, v in enumerate(vs[1:], 1):
        d = max(b for b in range(4) if v[b])
        p = tuple(x-int(b == d) for b, x in enumerate(v))
        parents[i] = vi[p]
        pred[i] = ei[p, d]
    layers = [np.flatnonzero(depth == j) for j in range(1, 4*r+1)]
    return vs, vi, es, ei, ii, jj, active, faces, fi, corners, c0, D, Dr, Br, H, parents, pred, layers


def ordered_gauges(U, dot, parents, pred, layers):
    z = np.zeros((len(parents), 4))
    dz = np.zeros_like(z)
    z[0, 0] = 1.
    for ids in layers:
        p, e = parents[ids], pred[ids]
        z[ids] = qmul(z[p], U[e])
        dz[ids] = qmul(dz[p], U[e])+qmul(z[p], dot[e])
    return z, dz


def loops(U, dU, corners, c0, g, dg):
    x, dx = g[c0], dg[c0]
    for j in range(4):
        y, dy = U[corners[:, j]], dU[corners[:, j]]
        if j >= 2:
            y, dy = qinv(y), qinv(dy)
        x, dx = qmul(x, y), qmul(dx, y)+qmul(x, dy)
    y, dy = qinv(g[c0]), qinv(dg[c0])
    return qmul(x, y), qmul(dx, y)+qmul(x, dy)


def test_boxes():
    from scipy.sparse.linalg import eigsh, splu
    for r in (3, 4, 6):
        (vs, vi, es, ei, ii, jj, active, faces, fi, corners, c0, D, Dr, Br, H, par, pre,
         layers) = spatial_box(r)
        # Test every lower and upper tangential face restriction.
        interior = np.asarray([all(0 < v[j] < r for j in range(4) if j not in (a, b))
                              for v, a, b in faces])
        close(abs(Dr[~interior]).sum(), 0.)
        close(abs(Dr@Br).sum(), 0.)
        eig = eigsh(H, k=1, which="SA", v0=np.ones(H.shape[0]), return_eigenvectors=False)
        close(eig[0], 12*math.sin(math.pi/(2*r))**2)
        lu = splu(H)
        x = RNG.normal(size=(len(es), 3))
        sol = lu.solve(Dr.T@(D@x))
        rem = D@x-Dr@sol
        close(Dr.T@rem, 0.)
        close(Br.T@sol, 0.)
        for idx, (v, a, b) in enumerate(faces):
            if all(1 <= v[j] <= r-1-int(j in (a, b)) for j in range(4)):
                neigh = []
                for d, t in product(range(4), (-1, 1)):
                    z = tuple(w + t*int(i == d) for i, w in enumerate(v))
                    neigh.append(fi[z, a, b])
                close(8*rem[idx], rem[neigh].sum(axis=0))
                counts["harmonic_checks"] += 1
        P = np.zeros((len(faces), 2))
        for i in range(2):
            t = (r-1)//2+i
            pos = (t, r//2, r//2-1, r//2-1)
            P[fi[pos, 2, 3], i] = 1.
            P[fi[edge_plus(pos, 2), 2, 3], i] = -1.
        directions = lu.solve(Dr.T@P)
        Q = P.T@(Dr@directions)
        close(Q, (Dr@directions).T@(Dr@directions))
        assert Q[0, 1] > 0.
        le(np.linalg.norm(directions, 2), r*np.linalg.norm(Dr@directions, 2))
        u = RNG.normal(size=(len(es), 3))
        tests = np.zeros((len(es), 3))
        tests[active] = directions@RNG.normal(size=(2, 3))
        random_g = qexp(RNG.normal(size=(len(vs), 3)))
        xi = random_g[0]
        old = None
        for root_beta in (50., 500., 5000.):
            U = qexp(u/root_beta)
            U = qmul(qmul(random_g[ii], U), qinv(random_g[jj]))
            inert = np.zeros_like(U)
            g, _ = ordered_gauges(U, inert, par, pre, layers)
            tang = adj(qinv(g[ii]), imag(tests))
            dU = qmul(tang, U)/root_beta
            g, dg = ordered_gauges(U, dU, par, pre, layers)
            W, dW = loops(U, dU, corners, c0, g, dg)
            close(np.linalg.norm(W, axis=1), 1.)
            close(np.sum(W*dW, axis=1), 0.)
            J = root_beta*W[:, 1:]
            dJ = root_beta*dW[:, 1:]
            force = root_beta**2*dW[:, 0].sum()
            eps = .0007
            shift = []
            for sign in (-1, 1):
                curves = qmul(qexp(tang[:, 1:]*(sign*eps/root_beta)), U)
                fr, _ = ordered_gauges(curves, inert, par, pre, layers)
                v = loops(curves, inert, corners, c0, fr, np.zeros_like(fr))[0]
                shift.append(v)
            fd = (shift[1]-shift[0])/(2*eps)
            close(fd[:, 1:]*root_beta, dJ, atol=1.e-7)
            close(root_beta**2*fd[:, 0].sum(), force, atol=1.e-3)
            # Do not finite-difference the moving directions themselves.
            g0, _ = ordered_gauges(qexp(u/root_beta), inert, par, pre, layers)
            w0, _ = loops(qexp(u/root_beta), inert, corners, c0, g0, np.zeros_like(g0))
            close(W, adj(xi, w0))
            lin = D@(root_beta*qmul(qmul(g[ii], U), qinv(g[jj]))[:, 1:])
            err = np.array([np.linalg.norm(J-lin), np.linalg.norm(dJ-D@tests),
                            abs(force+np.sum(J*(D@tests)))])
            if old is not None:
                le(err, .22*old, atol=.00002)
            old = err
            counts["gauge_plaquettes"] += len(faces)
            counts["force_derivatives"] += 1
            # An edge never occurs in the frame at its own initial vertex.
            for e in np.flatnonzero(active):
                v = ii[e]
                while v:
                    assert pre[v] != e
                    v = par[v]
                counts["divergence_free_edges"] += 1
        counts["relative_free_edges"] += np.count_nonzero(active)


def spectrum_tests():
    # Infinite-time transform checked against the finite-period image sum
    # at each of a finite set of tangential frequencies.
    for h in (1, 2, 4, 8):
        n = 16*h
        q = np.arange(n)*2*math.pi/n
        d = 4*np.sin(q/2)**2
        z = np.minimum(np.arange(n), n-np.arange(n))/h
        phi = np.where(z < .49, (1-(z/.49)**2)**4, 0.)
        ft = np.abs(np.fft.fft(phi))**2
        val = 0.
        diag = 0.
        masses = []
        for a in range(n):
            delta = d[a]+d[:, None]+d[None, :]
            theta = 2*np.arcsinh(.5*np.sqrt(delta))
            omit = (delta == 0.)
            theta[omit] = 1.
            w = (ft[a]*ft[:, None]*ft[None, :]/h**2
                 * (4*np.sin(q[:, None]*h/2)**2)**2)
            weight = w*(d[:, None]+d[None, :])/(2*np.sinh(theta)*n**3)
            val += np.sum(weight*np.exp(-h*theta))
            diag += weight.sum()
            masses.append(delta[::max(1, h), ::max(1, h)].ravel())
            counts["fourier_sites"] += n*n-omit.sum()
        assert 0. < val < diag
        masses = np.concatenate(masses)
        masses = masses[masses > 0.]
        rng = np.unique(masses)[::max(1, len(np.unique(masses))//600)]
        angle = 2*np.arcsinh(.5*np.sqrt(rng))
        period = 6*h+3
        tq = np.arange(period)*2*math.pi/period
        direct = np.mean(np.cos(tq*h)/(rng[:, None]+4*np.sin(tq/2)**2), axis=1)
        mirror = ((np.exp(-h*angle)+np.exp(-(period-h)*angle))
                  /((1-np.exp(-period*angle))*2*np.sinh(angle)))
        close(direct, mirror)
        S = np.array([[diag, val], [val, diag]])
        exact = np.linalg.det(np.eye(6)+2*np.kron(S, np.eye(3)))**(-.5)
        formula = ((1+2*diag)**2-4*val**2)**(-1.5)
        close(formula, exact)
        gain = 2*(formula-(1+2*diag)**(-3))
        assert gain > 0.
        counts["time_image_roots"] += len(angle)
        print(f"finite probes h={h}: variance {diag:.7g}, paired covariance {val:.7g}, gain {gain:.7g}")

def open_circular_budgets():
    """Two different free arcs of a single PSD transfer with observable masks."""
    for n in (2, 3, 4):
        for rep in range(6):
            G = np.exp(RNG.uniform(-1., 1., size=(n, n)))
            S = G@G.T
            S /= np.linalg.eigvalsh(S)[-1]
            split = RNG.uniform(.04, .96, size=(n, n))
            ins = [S*split, S*(1-split)]
            osc = max(float(np.max(v)/np.min(v)) for v in (split, 1-split))
            for h in (1, 2, 3):
                H = np.linalg.matrix_power(S, h)
                v = np.sqrt(np.diag(H))
                left, right = S@S, S@S
                Z = np.trace(left@H@right@H)
                cap = np.trace(H)**2/Z
                q1 = np.outer(v, v)*left
                q1 /= q1.sum()
                q2 = np.outer(v, v)*right
                q2 /= q2.sum()
                free = np.kron(H, H) * np.outer(left.ravel(), right.ravel())/Z
                close(free.sum(), 1.)
                le(free, cap*np.outer(q1.ravel(), q2.ravel()))
                restored = np.zeros_like(free)
                mean_root = 0.
                for word in product((0, 1), repeat=2*h):
                    h1 = product_ordered([ins[t] for t in word[:h]])
                    h2 = product_ordered([ins[t] for t in word[h:]])
                    p = np.kron(h1, h2)*np.outer(left.ravel(), right.ravel())/Z
                    restored += p
                    joint = p/p.sum()
                    le(joint, free*osc**(2*h))
                    f = joint/np.outer(joint.sum(axis=1), joint.sum(axis=0))
                    mean_root += np.sum(p*np.sqrt(f))
                    counts["free_gap_reports"] += 1
                close(restored, free)
                le(mean_root, math.sqrt(cap)*osc**h)
                counts["two_gap_bounds"] += 1


def reflected_shapes():
    """Integrate direct, crossed, and complementary arc weights separately."""
    for n in (2, 3, 6, 9):
        for _ in range(8):
            # W and V are segment integrals in a single arm. Their
            # pointwise product supplies the true pair, both arms kept.
            W, V = [np.exp(RNG.uniform(-3., 3., size=(n, n))) for j in range(2)]
            joint = W*V
            joint /= joint.sum()
            p2 = np.einsum("xy,uz->xyuz", joint, joint)
            aa = np.einsum("xy,uz->xyuz", W, W)
            bb = np.einsum("xy,uz->xyuz", V, V)
            r = aa.transpose(0, 3, 2, 1)/aa
            s = bb.transpose(0, 3, 2, 1)/bb
            close(np.sum(r*p2), np.sum(s*p2))
            close(p2*r*s, p2.transpose(0, 3, 2, 1))
            ai = np.sum(joint*np.minimum(1., r), axis=(2, 3))
            aij = np.sum(joint*np.minimum(1., r*s), axis=(2, 3))
            bj = np.sum(joint*s, axis=(2, 3))
            le(aij**2, ai*(1+bj))
            le(np.minimum(1., r*s)**2, np.minimum(1., r)*np.maximum(1., s))
            counts["one_arm_pairs"] += n**4
            # Symmetric reflection on full paired states. It commutes with
            # this half kernel, and acts on only one end of the return.
            K = np.kron(W, W)
            h = np.arange(n*n).reshape((n, n)).T.ravel()
            ret = K[:, h]
            P = K*K/(K*K).sum()
            close(np.sum(P*(ret/K)**2), 1.)
            le(np.sum(P*(ret/K)), 1.)
            counts["reflection_second_moments"] += 1


def forest_sums():
    """The eight unit quaternions form an exact discrete Haar control.
    Verify the normalizing power and all off-tree weights by enumeration."""
    group = np.vstack((np.eye(4), -np.eye(4)))
    for pin in ((), (0,), (0, 3)):
        edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
        free = [i for i in range(4) if i not in pin]
        tree = (0, 1, 2) if len(pin) < 2 else (0, 2)
        assert len(tree) == len(free)-int(not pin)
        configs = np.empty((8**len(free), 4, 4))
        configs[:, free] = group[np.array(list(product(range(8), repeat=len(free))))]
        if pin:
            configs[:, pin] = group[RNG.integers(0, 8, len(pin))]
        for _ in range(7):
            A = group[RNG.integers(0, 8, len(edges))]
            B = group[RNG.integers(0, 8, len(edges))]
            base = RNG.uniform(1.1, 4.)
            z = np.mean(base**(group[:, 0]-1))
            weight = []
            for i, (a, b) in enumerate(edges):
                p = qmul(qmul(qmul(A[i], configs[:, b]), qinv(B[i])), qinv(configs[:, a]))
                weight.append(base**(p[:, 0]-1))
            w = np.array(weight)
            prop = np.prod(w[list(tree)], axis=0)/z**len(tree)
            close(prop.mean(), 1.)
            rest = np.prod(w[[e for e in range(len(edges)) if e not in tree]], axis=0)
            K = np.mean(prop*rest)
            le(K, 1.)
            close(K, np.prod(w, axis=0).mean()/z**len(tree))
            counts["tree_weight_terms"] += configs.shape[0]*len(edges)
            counts["normal_forests"] += 1


def hidden_endpoint():
    """A two-layer collar with 4 times, two pinned inward normals,
    and a partially observed wall. Uniform Z/2 Haar by enumeration."""
    cfg = np.asarray(list(product((-1, 1), repeat=8)), dtype=int)
    for trial in range(29):
        a, b = RNG.choice([-1, 1], size=(2, 4))
        truth = RNG.choice([-1, 1], size=(2, 2))
        v = np.broadcast_to(truth[0], (len(cfg), 2))
        v = np.concatenate([v, cfg[:, 2:4]], axis=1)
        gp = np.zeros_like(v)
        gp[:, ::2] = truth[1]
        gp[:, 1::2] = cfg[:, :2]
        gm = cfg[:, 4:]
        def face(n, m, wall):
            return wall*n*np.roll(n, -1, axis=1)*m
        f = np.column_stack((face(gp, a, v), face(gm, b, v)))
        base = 1.3+trial/13
        z = (1+base**-2)/2
        w = base**(f-1)
        T = [0, 2, 3, 4, 5, 6]
        D = [1, 7]
        proposal = np.prod(w[:, T], axis=1)/z**len(T)
        close(proposal.mean(), 1.)
        close(np.mean(proposal*np.prod(w[:, D], axis=1)), np.prod(w, axis=1).mean()/z**len(T))
        # At the hidden vertex t=3 a gauge flip acts on both normals and both
        # incident unknown wall links. The pinned values stay fixed.
        change = np.array([1, 1, 1, -1])
        other = v*change*np.roll(change, -1)
        after = np.column_stack((face(gp*change, a, other), face(gm*change, b, other)))
        assert np.array_equal(f, after)
        close(proposal[cfg[:, 1] == 1].mean(), 1.)
        counts["hidden_end_states"] += len(cfg)


def recursive_glue():
    """Exact two-level cuts on the open cube with sign-valued links.
    The conditional density uses all original fixed-edge weights."""
    vertex = list(product(range(2), repeat=3))
    edges = [(v, d) for v in vertex for d in range(3) if v[d] == 0]
    def step(v, d):
        return tuple(a+int(i == d) for i, a in enumerate(v))
    faces = [(v, a, b) for v in vertex for a in range(3) for b in range(a+1, 3)
             if v[a] == v[b] == 0]
    signs = np.array(list(product((-1, 1), repeat=len(edges))))
    box = np.column_stack([
        np.prod(signs[:, [edges.index(pair) for pair in (
            (v, a), (v, b), (step(v, a), b), (step(v, b), a))]], axis=1)
        for v, a, b in faces])
    seam = [i for i, (v, a, b) in enumerate(faces) if a == 0]
    layers = [i for i, (v, a, b) in enumerate(faces) if a != 0]
    assert len(seam) == 4 and len(layers) == 2
    for beta in (.05, .25, .95, 1.85, 4.0):
        w = np.exp(beta*(box-1))
        full = w.prod(axis=1)
        z = (1+math.exp(-2*beta))/2
        # All pinned edges live in the bottom layer. The seam has a three-edge
        # spanning tree. The later cut in that layer leaves isolated vertices.
        for mask in ([], [1], [1, 2], [1, 2, 4]):
            assert all(edges[t][0][0] == 0 and edges[t][1] != 0 for t in mask)
            total = 0.
            for code in product((-1, 1), repeat=len(mask)):
                keep = np.all(signs[:, mask] == np.asarray(code), axis=1)
                x = full[keep]
                a, b = w[keep][:, layers].T
                Z = x.mean()
                rho_root = Z/(z**3*a.mean()*b.mean())
                rho_child = a.mean()
                le(rho_root, 1.)
                le(rho_child, 1.)
                # At the root, regenerate both children on rejection.
                proposal = a*b*w[keep][:, seam[:-1]].prod(axis=1)/(a.mean()*b.mean()*z**3)
                close(proposal.mean(), 1.)
                close(proposal*w[keep, seam[-1]]/rho_root, x/Z)
                ratios = 1/(w[keep, seam[-1]]*a)
                close(1/(rho_root*rho_child), (x*ratios).mean()/Z)
                total += x.sum()/full.sum()/(rho_root*rho_child)
                counts["conditional_cut_cases"] += 1
            close(total, np.sum(full/w[:, seam[-1]]/w[:, layers[0]])/full.sum())


def dyadic_fill():
    """Kruskal in increasing order of smallest common dyadic cube.
    Explicit plaquette fillings on both sides of each fundamental tour."""
    from collections import deque
    for shape in ((2, 4, 7), (5, 5, 5), (6, 7, 8), (8, 3, 12), (13, 16, 11)):
        nodes = list(product(*(range(x) for x in shape)))
        edges = []
        for v in nodes:
            for j in range(3):
                if v[j]+1 < shape[j]:
                    w = tuple(c+int(j == a) for a, c in enumerate(v))
                    L = 1 << (v[j] ^ w[j]).bit_length()
                    edges.append((L, v, w))
        father = {v: v for v in nodes}
        graph = {v: [] for v in nodes}
        def root(v):
            while v != father[v]:
                v = father[v]
            return v
        rest = []
        for L, v, w in sorted(edges):
            a, b = root(v), root(w)
            if a != b:
                father[b] = a
                graph[v].append(w)
                graph[w].append(v)
            else:
                rest.append((L, v, w))
        assert len(rest) == len(edges)-len(nodes)+1
        charge = Counter()
        sizes = Counter()
        for L, v, w in rest:
            sizes[L] += 1
            left = tuple(x//L*L for x in v)
            todo, prev = deque([v]), {v: None}
            while w not in prev:
                u = todo.popleft()
                for z in graph[u]:
                    if z not in prev:
                        prev[z] = u
                        todo.append(z)
            loop = [v, w]
            while loop[-1] != v:
                loop.append(prev[loop[-1]])
            assert len(loop) <= L**3+1
            assert all(all(0 <= t-l < L for t, l in zip(p, left)) for p in loop)
            # Commute each edge with later coordinates on the path from
            # the corner. Its strip gives one grid face per transposition.
            strips = []
            edge_boundary = Counter()
            for i, (a, b) in enumerate(zip(loop, loop[1:])):
                x, y = sorted((a, b))
                d = next(j for j in range(3) if x[j] != y[j])
                if i:
                    charge[("cross", x, d)] += 1/L**9
                edge_boundary[(x, d)] += 1 if a == x else -1
                p = list(x[:d+1])+list(left[d+1:])
                for j in range(d+1, 3):
                    for k in range(left[j], x[j]):
                        strips.append((tuple(p), d, j, 1 if a == x else -1))
                        p[j] += 1
            assert len(strips) <= 3*L*(len(loop)-1)
            for x, d, j, s in strips:
                # Track both side fillings by the same boundary word.
                y = list(x)
                y[d] += 1
                z = list(x)
                z[j] += 1
                edge_boundary[x, d] += s
                edge_boundary[tuple(y), j] += s
                edge_boundary[tuple(z), d] -= s
                edge_boundary[x, j] -= s
                for side in ("left", "right"):
                    charge[side, x, d, j] += 1/L**9
            assert all(t == 0 for t in edge_boundary.values())
            counts["fundamental_tours"] += 1
            counts["filled_face_terms"] += 2*len(strips)+len(loop)-2
        for L, n in sizes.items():
            le(n, 6*max(shape)**3/L)
        le(max(charge.values()), 1.)
        counts["charged_faces"] += len(charge)


def gaussian_stein():
    """Finite-dimensional check of the Gaussian resolvent used in DM48.
    For B(v)=exp(-|v|^2), integrate its Mehler transform and derivatives
    by 96-point Gauss-Legendre on the variable t=exp(-s)."""
    t, wt = np.polynomial.legendre.leggauss(96)
    t, wt = (1+t)/2, wt/2
    for n in (2, 3, 6, 12):
        for trial in range(9):
            x = RNG.normal(size=n)
            zz = RNG.normal(size=(n, n-int(trial % 2)))
            Q = zz@zz.T/n
            H = np.eye(n)[None, :, :] + 2*(1-t[:, None, None]**2)*Q
            R = np.linalg.inv(H)
            RX = R@x
            val = np.exp(-t**2*(RX@x))/np.sqrt(np.linalg.det(H))
            du = 2*t[:, None]**2 * RX
            hess = np.einsum("ti,tj->tij", du, du) - 2*t[:, None, None]**2*R
            hess_u = -np.einsum("t,tij->ij", wt*val/t, hess)
            grad_u = np.einsum("t,ti->i", wt*val/t, du)
            goal = math.exp(-x@x)-1/math.sqrt(np.linalg.det(np.eye(n)+2*Q))
            close(np.trace(Q@hess_u)-x@grad_u, goal, atol=1.e-10)
            counts["stein_blocks"] += 1


def overlapping_and_reset():
    """Large one-block information need not reach the other end."""
    for n in (2, 3, 4, 5, 6, 7, 10, 12):
        noise = 1/n**3
        P = (1-noise)*np.eye(n)+noise/n
        a = np.repeat(P, n, axis=1)/n
        b = np.tile(P, (n, 1))
        mu, pairs, f, exact = marginals([a, b])
        close(exact, np.ones((n, n)))
        for step, law in zip(f, pairs):
            mass = law[step >= n*.75].sum()
            le(1-noise, mass)
        counts["short_transfer_controls"] += 1


def orders_and_controls():
    for alpha, delta, degree in ((.05, .25, 10), (.1, .2, 11), (.12, .03, 68)):
        assert alpha*(1+delta) < 1/8 and degree*delta > 2 and 2*delta < 1
        for v in (1., 2., 5., 10., 30., 100.):
            # Logs of loss scales, omitting fixed multipliers from L_0.
            r = (1+delta)*alpha*v
            cost = 4*r-.5*v
            bcost = alpha*(2+degree)*v-degree*r
            assert cost < 0 and bcost < 0
            assert 3*alpha*delta*v-r < 0
            counts["window_checks"] += 1
    for k in (128, 4096, 2**18):
        square = 2*k*math.asinh(math.sin(math.pi/k))
        tube = 2*k*math.asinh(math.sin(math.pi/k**2))
        le(2*math.pi-square, 22/k**2)
        le(tube, 2*math.pi/k)
        close(8*math.sin(math.pi/4)**2, 4.)
        le(4*math.sin(math.pi/k)**2*math.log(k), .02)
        counts["dispersion_cases"] += 4


if __name__ == "__main__":
    assert len(sys.argv) == 1 or sys.argv[1:] == ["--lean"]
    rational_tables()
    path_examples()
    open_circular_budgets()
    reflected_shapes()
    forest_sums()
    test_boxes()
    spectrum_tests()
    gaussian_stein()
    overlapping_and_reset()
    orders_and_controls()
    hidden_endpoint()
    recursive_glue()
    dyadic_fill()
    for k, v in sorted(counts.items()):
        print(f"{k:30s} {v}")
    if "--lean" in sys.argv:
        lean()
