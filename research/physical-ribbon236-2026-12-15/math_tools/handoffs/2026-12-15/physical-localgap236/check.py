"""DLGAP236. Deterministic finite checks only. No external input or output files."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SEED = 23620261227
RNG = np.random.default_rng(SEED)
COUNTS = Counter()


def lean():
    release = "leanprover/lean4:v4.32.0"
    paths = [Path(p).resolve() for p in os.getenv("LEAN_PATH", "").split(os.pathsep) if p]
    roots = [Path(os.getenv("VERIFIED_CORE", ".")).resolve()]
    roots.extend(p / "VerifiedCore" for root in (HERE, Path.cwd()) for p in (root, *root.parents))
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == release:
            built = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in built):
                paths = built + paths
                break
    if not any((p / "Mathlib").is_dir() for p in paths):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH to compiled Lean 4.32.0 Mathlib.")
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|admit|sorry|partial|native_decide|opaque)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names and len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms DLGAP236\.(\w+)", src, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           "Audit.lean"], cwd=HERE, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT,
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths))))
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    reports = re.findall(r"'DLGAP236\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    reports.extend((n, "") for n in re.findall(
        r"'DLGAP236\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(n for n, _ in reports) == sorted(names), proc.stdout
    assert all(not x or set(x.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, x in reports)
    print(release, "kernel checked", len(names), "theorems")


def close(x, y, tol=2.e-10):
    assert np.allclose(x, y, atol=tol, rtol=tol), np.max(np.abs(np.asarray(x)-y))


def weights():
    for w in range(1, 9):
        h = {j: Q(w-abs(j), w) for j in range(1-w, w)}
        h2 = sum(v*v for v in h.values())
        assert h2 == Q(2*w*w+1, 3*w)
        assert sum((h.get(j, 0)-h.get(j-1, 0))**2 for j in range(1-w, w+1)) == Q(2, w)
        for d in (1, 2, 4, 9, 17):
            ys = {4*w*i+j: (-1)**i*math.comb(d, i)*v for i in range(d+1)
                  for j, v in h.items()}
            norm = math.comb(2*d, d)
            assert sum(v*v for v in ys.values()) == norm*h2
            assert sum((ys.get(j, 0)-ys.get(j-1, 0))**2
                       for j in range(1-w, 4*w*d+w+1)) == Q(2*norm, w)
            assert (h2**3 / w**2 <= w and 3*Q(2, w)*h2**2/w**2 <= Q(6, w))
            assert all(sum(v*j**a for j, v in ys.items()) == 0 for a in range(d))
            # Discrete orthogonality over one complete y-period of the difference.
            phase = np.exp(2j*np.pi*np.arange(2*d+1)/(2*d+1))
            close(np.mean(abs(1-phase)**(2*d))/norm, 1.)
            COUNTS["有理帐篷与消矩"] += 1
            # Use full path bounding boxes including the last y,z plaquette edges.
            lower = np.array([-w, -w, -w])
            upper = np.array([w, (4*d+1)*w, w])
            offset = 32*(d+1)*w
            for delta in product((-1, 0, 1), repeat=3):
                for side in (-1, 0, 1):
                    shift = np.array(delta)*offset+np.array([side*6*w, 0, 0])
                    if np.any(shift):
                        assert np.max(np.abs(shift) - (upper-lower)) >= 4*w
                        COUNTS["两栏与邻包净距"] += 1


def angles(n):
    return 2*math.pi*np.fft.fftfreq(n)


def tent_fourier(p, w):
    j = np.arange(1-w, w)
    h = 1-np.abs(j)/w
    a = np.sum(h*np.exp(-1j*p[..., None]*j), axis=-1)
    close(a.imag, 0.)
    close(a, w*(np.sinc(w*p/(2*math.pi))/np.sinc(p/(2*math.pi)))**2)
    return a.real


def finite_fourier():
    # A finite torus. Compute the x sum by a DFT and by the two periodic tails.
    for w, d in ((1, 1), (2, 2), (3, 4), (4, 3), (5, 1)):
        nx = 24*w
        p = angles(nx)
        j = np.arange(1-w, w)
        h = 1-np.abs(j)/w
        xp = tent_fourier(p, w)**2
        py, pz, pt = (a.flatten() for a in np.meshgrid(
            angles(4*w*(d+2)), angles(13), angles(12), indexing="ij"))
        yz = 4*np.sin(py/2)**2+4*np.sin(pz/2)**2
        s = yz+4*np.sin(pt/2)**2
        keep = s > 0
        n = len(s)
        s = s[keep]
        root = 2/(2+s+np.sqrt(s*(s+4)))
        close(root + 1/root, 2+s)
        cross = (tent_fourier(py, w)*tent_fourier(pz, w))**2
        cross *= abs(1-np.exp(4j*w*py))**(2*d)/math.comb(2*d, d)
        cross = (cross*yz)[keep]/(n*w*w)
        results = []
        for gap in (0, 6*w):
            direct = np.zeros_like(s)
            for x, value in zip(p, xp):
                direct += value*np.cos(gap*x)/(s+4*np.sin(x/2)**2)/nx
            transfer = np.zeros_like(s)
            for a, u in zip(j, h):
                for b, v in zip(j, h):
                    m = abs(gap+a-b)
                    transfer += u*v*(root**m+root**(nx-m))
            transfer /= np.sqrt(s*(s+4))*(1-root**nx)
            close(direct, transfer, 2.e-9)
            # Compare only the finite torus with its own periodic formula.
            results.append(np.dot(transfer, cross))
            COUNTS["周期核逐频对算"] += len(s)
        var, cov = results
        assert 0 < cov < var
        COUNTS["三维有限频表正协方差"] += 1


def shift(v, i):
    u = list(v)
    u[i] += 1
    return tuple(u)


def interior(v, R):
    return min(v) > 0 and max(v) < R


def geometry(R):
    verts = sorted(product(range(R+1), repeat=4), key=sum)
    edges = [(v, i) for v in verts for i in range(4) if v[i] < R]
    edge = {e: i for i, e in enumerate(edges)}
    faces = [(v, i, j) for v in verts for i, j in combinations(range(4), 2)
             if v[i] < R and v[j] < R]
    loops = np.array([[edge[v, i], edge[shift(v, i), j], edge[shift(v, j), i], edge[v, j]]
                      for v, i, j in faces])
    active = [e for e, (v, i) in enumerate(edges) if interior(v, R) or interior(shift(v, i), R)]
    assert len(active) == 4*R*(R-1)**3
    vid = {v: i for i, v in enumerate(v for v in verts if interior(v, R))}
    d0 = np.zeros((len(active), len(vid)))
    for k, e in enumerate(active):
        v, i = edges[e]
        u = shift(v, i)
        if v in vid:
            d0[k, vid[v]] = -1
        if u in vid:
            d0[k, vid[u]] = 1
    select = np.full(len(edges), -1)
    select[active] = np.arange(len(active))
    d1 = np.zeros((len(faces), len(active)))
    for j, sign in enumerate((1, 1, -1, -1)):
        f = select[loops[:, j]]
        nz = np.nonzero(f >= 0)[0]
        d1[nz, f[nz]] = sign
    return verts, edges, faces, loops, active, d0, d1


def open_boxes():
    for R in (2, 3, 4):
        verts, edges, faces, loops, active, d0, d1 = geometry(R)
        assert not np.any(d1@d0)
        lap = d1.T@d1 + d0@d0.T
        axis = np.array([edges[e][1] for e in active])
        assert not np.any(lap[axis[:, None] != axis[None, :]])
        assert np.linalg.eigvalsh(lap)[0] >= 12/R**2-1.e-11
        fidx = {f: i for i, f in enumerate(faces)}
        a = RNG.normal(size=(len(edges), 5))
        fields = np.einsum("fkc,k->fc", a[loops], [1, 1, -1, -1])
        b = np.linalg.solve(lap, d1.T@fields)
        projected = d1@b
        assert np.all(np.linalg.norm(b, axis=0) <= R*np.linalg.norm(projected, axis=0))
        close(d0.T@b, 0.)
        res = fields-projected
        close(d1.T@res, 0.)
        close(res.T@projected, 0.)
        COUNTS["开盒投影与最小提升"] += fields.shape[1]
        dz = []
        for v in verts:
            for i, j, k in combinations(range(4), 3):
                if max(v[i], v[j], v[k]) < R:
                    dz.append(res[fidx[shift(v, i), j, k]]-res[fidx[v, j, k]]
                              -res[fidx[shift(v, j), i, k]]+res[fidx[v, i, k]]
                              +res[fidx[shift(v, k), i, j]]-res[fidx[v, i, j]])
        close(dz, 0.)
        COUNTS["余项闭合三胞"] += len(dz)*res.shape[1]
        for i, j in combinations(range(4), 2):
            shape = tuple(R if d in (i, j) else R+1 for d in range(4))
            z = np.array([res[fidx[v, i, j]] for v in np.ndindex(shape)]).reshape(shape+(-1,))
            interior_idx = (slice(1, -1),)*4
            Lz = sum(2*z-np.roll(z, 1, axis=d)-np.roll(z, -1, axis=d) for d in range(4))
            close(Lz[interior_idx], 0.)
            COUNTS["余项内部调和"] += Lz[interior_idx].size
            psi = np.zeros_like(z)
            psi[interior_idx] = RNG.normal(size=psi[interior_idx].shape)
            lhs = sum(np.sum(np.diff(psi*z, axis=d)**2) for d in range(4))
            rhs = 0.
            for d in range(4):
                u = np.take(z, np.arange(shape[d]-1), axis=d)
                v = np.take(z, 1+np.arange(shape[d]-1), axis=d)
                rhs += np.sum(u*v*np.diff(psi, axis=d)**2)
            close(lhs, rhs)
            COUNTS["截断分部"] += 1


IDENTITY = np.array([1., 0., 0., 0.])


def mul(u, v):
    x, y = u[..., :1], v[..., :1]
    a, b = u[..., 1:], v[..., 1:]
    return np.concatenate([x*y-np.sum(a*b, axis=-1, keepdims=True),
                           x*b+y*a+np.cross(a, b)], axis=-1)


def inv(u):
    return np.array([1., -1., -1., -1.])*u


def expq(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), np.sinc(t/math.pi)*v], axis=-1)


def random_unit(*shape):
    q = RNG.normal(size=(*shape, 4))
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def plaquettes(u, loops):
    a, b, c, d = (u[loops[:, i]] for i in range(4))
    return mul(mul(a, b), inv(mul(d, c)))


def group_transport():
    # Full local paths, including backward edges, independent of the box tree.
    for w, d in ((1, 3), (2, 2), (3, 1)):
        gauges, us = {}, {}

        def gauge(v):
            if v not in gauges:
                gauges[v] = random_unit()
            return gauges[v]

        def read(base, transformed):
            used = set()

            def edge(v, i):
                k = (v, i)
                if k not in us:
                    us[k] = random_unit()
                used.add(v)
                used.add(shift(v, i))
                if transformed:
                    return mul(mul(inv(gauge(v)), us[k]), gauge(shift(v, i)))
                return us[k]

            amp = np.zeros(3)
            for b in range(d+1):
                for delta in product(range(1-w, w), repeat=3):
                    dest = np.array(base)+delta+np.array([0, 4*w*b, 0])
                    c = ((-1)**b*math.comb(d, b)*math.prod(w-abs(x) for x in delta)
                         / (w**4*math.sqrt(math.comb(2*d, d))))
                    v = list(base)
                    path = IDENTITY
                    for i in range(3):
                        while v[i] < dest[i]:
                            path = mul(path, edge(tuple(v), i))
                            v[i] += 1
                        while v[i] > dest[i]:
                            v[i] -= 1
                            path = mul(path, inv(edge(tuple(v), i)))
                    p = tuple(v)
                    yz = mul(edge(p, 1), edge(shift(p, 1), 2))
                    zy = mul(edge(p, 2), edge(shift(p, 2), 1))
                    amp += c*mul(mul(path, mul(yz, inv(zy))), inv(path))[1:]
            return amp, used

        supports = []
        for base in ((0, 0, 0), (6*w, 0, 0)):
            amp, used = read(base, False)
            new, changed = read(base, True)
            close(new, mul(mul(inv(gauge(base)), np.r_[0., amp]), gauge(base))[1:])
            assert used == changed
            supports.append(used)
            COUNTS["原磁面路径点规"] += 1
        assert min(v[0] for v in supports[1])-max(v[0] for v in supports[0]) >= 4*w


def box_shifts():
    discrepancy = 0.
    for R in (2, 3):
        verts, edges, faces, loops, active, d0, d1 = geometry(R)
        vid = {v: j for j, v in enumerate(verts)}
        ix = {e: j for j, e in enumerate(edges)}
        left = np.array([vid[v] for v, i in edges])
        right = np.array([vid[shift(v, i)] for v, i in edges])
        origin = np.array([vid[v] for v, i, j in faces])
        tree = []
        for v in verts[1:]:
            i = max(i for i in range(4) if v[i])
            u = list(v)
            u[i] -= 1
            tree.append((vid[v], vid[tuple(u)], ix[tuple(u), i]))

        def frames(U):
            path = np.empty((len(verts), 4))
            path[0] = IDENTITY
            for v, u, i in tree:
                path[v] = mul(path[u], U[i])
            return path

        def recover(V, kick):
            path = np.empty((len(verts), 4))
            path[0] = IDENTITY
            for v, u, i in tree:
                path[v] = mul(inv(kick[i]), mul(path[u], V[i]))
            return mul(mul(inv(path[left]), inv(kick)), mul(path[left], V))

        # Six orthonormal exact two-forms with their linear active-edge lifts.
        n = 6
        base = d1.T@RNG.normal(size=(len(faces), 3*n))
        H, upper = np.linalg.qr((d1@base).reshape(-1, n))
        lift = base.reshape(-1, n)@np.linalg.inv(upper)
        close(d0.T@lift.reshape(len(active), -1), 0.)
        close((d1@lift.reshape(len(active), -1)).reshape(-1, n), H)
        assert np.linalg.norm(lift, 2) <= R

        def evaluate(U, root):
            path = frames(U)
            raw = plaquettes(U, loops)
            rotated = mul(mul(path[origin], raw), inv(path[origin]))
            coord = H.T@(root*rotated[:, 1:]).ravel()
            return path, coord, .5*np.sum((root*(raw-IDENTITY))**2)

        for _ in range(4):
            gauge = random_unit(len(verts))
            a = RNG.normal(size=(len(edges), 3))/3
            z = RNG.normal(size=n)/2
            b = np.zeros_like(a)
            b[active] = (lift@z).reshape(-1, 3)
            for root in (32., 320., 3200.):
                U = mul(mul(inv(gauge[left]), expq(a/root)), gauge[right])
                path, coord, S = evaluate(U, root)
                kick = expq(b/root)
                V = mul(mul(inv(path[left]), kick), mul(path[left], U))
                close(np.linalg.norm(V, axis=1), 1.)
                inactive = np.setdiff1d(np.arange(len(edges)), active)
                close(V[inactive], U[inactive])
                close(recover(V, kick), U)
                newpath, newcoord, T = evaluate(V, root)
                naive = mul(mul(inv(newpath[left]), inv(kick)), mul(newpath[left], V))
                discrepancy = max(discrepancy, np.linalg.norm(naive-U))
                assert abs(T-S-coord@z-z@z/2)*root <= 50
                assert np.linalg.norm(newcoord-coord-z)*root <= 50
                assert abs(T-S+((newcoord-z)@(newcoord-z)-(coord+z)@(coord+z))/2)*root <= 70
                COUNTS["四维盒三角换元和作用"] += 1
    assert discrepancy > 1.e-5  # Negating z in the new frame need not give the inverse.


def radial_cut():
    t, wt = np.polynomial.legendre.leggauss(64)
    u = (1+t)/2
    wt /= 2
    coeff = math.sqrt(2/math.pi)
    p = math.erf(1/math.sqrt(2))-coeff*math.exp(-.5)
    measure = coeff*wt*u**2*np.exp(-.5*u*u)
    close(measure.sum(), p)
    for rho in (.01, .05, .1, .25, .5, .75, .9, .95, .99):
        s = math.sqrt(1-rho**2)
        a = rho*u[:, None]*u[None, :]/s**2
        kernel = np.exp(-.5*((rho*u[:, None])**2+u[None, :]**2)/s**2)
        g = coeff/s**3*(kernel*(np.sinh(a)/a))@(wt*u**2)
        cov = measure@g-p*p
        assert 2*(rho*p)**2/3 < cov < p*(1-p)
        COUNTS["三色径向积分"] += 1
    for eps in (.001, .01, .05):
        x = RNG.uniform(.5, 1.5, size=(4, 4096))
        bits = (x <= 1).astype(float)
        value = np.clip((1+eps-x)/(2*eps), 0., 1.)
        pen = np.clip(2-np.abs(x-1)/eps, 0., 1.)

        def statistic(a):
            return (a[0]-a[2])*(a[1]-a[3])

        assert np.all(statistic(value)-pen.sum(axis=0) <= statistic(bits)+1.e-12)
        COUNTS["阈值下包络"] += x.shape[1]


def swap_tables():
    # Discrete contexts, arbitrary two-column laws (with zeros), genuine conditionals.
    for n in (1, 2, 3):
        m = 2**n
        bits = np.array(list(product((0, 1), repeat=n)))
        diff = bits[:, None, :]-bits[None, :, :]
        stat = np.einsum("ikd,jld->ijkl", diff, diff)
        assert np.array_equal(stat, -np.swapaxes(stat, 1, 3))
        for _ in range(16):
            raw = RNG.integers(0, 13, size=(3, m, m))
            raw[:, 0, 0] += 1
            prior = raw.sum(axis=(1, 2))/raw.sum()
            prob = raw/raw.sum(axis=(1, 2), keepdims=True)
            for M in (1, 2, 5):
                means = []
                for p in prob:
                    orig = np.einsum("ij,kl->ijkl", p, p)
                    swapped = orig.transpose(0, 3, 2, 1)
                    error = orig[stat <= 0].sum()
                    close(error, swapped[stat >= 0].sum())
                    f = np.sqrt(p)
                    purity = np.sum((f.T@f)**2)
                    close(purity, np.sqrt(orig*swapped).sum())
                    assert purity**2 <= 4*error+1.e-12
                    u, sv, vt = np.linalg.svd(f, full_matrices=False)
                    close(np.sum(sv**4), purity)
                    assert sv[0]**4 <= purity+1.e-12
                    # Extremal product, using nonnegative top singular vectors.
                    close(np.abs(u[:, 0])@f@np.abs(vt[0]), sv[0])
                    law = RNG.dirichlet(np.ones(M))
                    left = RNG.dirichlet(np.ones(m), size=M)
                    right = RNG.dirichlet(np.ones(m), size=M)
                    if M > 1:
                        left[0] = np.eye(m)[0]
                    q = (left.T*law)@right
                    overlap = np.sqrt(p*q).sum()
                    assert overlap <= np.sqrt(law).sum()*purity**.25+1.e-12
                    for h in (-3., 0., 1.5):
                        assert p[p <= math.exp(h)*q].sum() <= math.exp(h/2)*overlap+1.e-11
                        COUNTS["真实对数分数尾"] += 1
                    # Simultaneously coarsen both labels by discarding their last bits.
                    coarse_p = p.reshape(m//2, 2, m//2, 2).sum(axis=(1, 3))
                    coarse_q = q.reshape(m//2, 2, m//2, 2).sum(axis=(1, 3))
                    assert overlap <= np.sqrt(coarse_p*coarse_q).sum()+1.e-12
                    means.append([error, purity, overlap])
                    COUNTS["条件四次迹与公有标签"] += 1
                err, pur, aff = prior@np.array(means)
                assert pur**2 <= 4*err+1.e-12
                assert aff**4 <= M**2*pur+1.e-12
                COUNTS["真外部均值"] += 1


def exact_models():
    # iid correlated binary pairs. Compute the law of the swap statistic by convolution.
    eps = Q(1, 10)
    step = {-1: eps**2/2, 1: (1-eps)**2/2}
    step[0] = 1-step[-1]-step[1]
    one = step[0]+eps*(1-eps)
    assert one == Q(17, 25)
    mass = {0: Q(1)}
    for n in range(1, 65):
        mass = {j: sum(v*mass.get(j-i, 0) for i, v in step.items())
                for j in range(-n, n+1)}
        err = sum(v for j, v in mass.items() if j <= 0)
        assert one**(2*n) <= 4*err
        assert sum(v*Q(1, 9)**j for j, v in mass.items()) == one**n
        assert err <= one**n
        COUNTS["有理独立对卷积"] += 1
    # Rare public branch, with 1/n chance of exact sampling of the n common bits.
    for n in range(2, 65):
        r = Q(1, n)
        u = Q(1, 2**n)
        q0, q1 = 1-r+r*u, r*u
        assert q0+(2**n-1)*q1 == 1
        assert q0 >= q1 and u/q1 == n
        entropy = -float(r)*math.log(float(q1))-float(1-r)*math.log(float(1-r))
        assert entropy <= 2*math.log(2)+1.e-12
        assert (2**n-1)**2*u*q1 >= r/4
        COUNTS["低香农熵反查"] += 1
    # A shared exterior bit makes unconditional pairs correlated yet conditionally deterministic.
    P = np.array([[[.5, 0.], [0., 0.]], [[0., 0.], [0., .5]]])

    def purity(p):
        a = np.sqrt(p)
        return np.sum((a.T@a)**2)

    close(purity(P.sum(axis=0)), .5)
    close(sum(p.sum()*purity(p/p.sum()) for p in P), 1.)
    COUNTS["遗漏条件反查"] += 1


def kernel_order():
    # Finite subgroup and two parallel links. Average both endpoint gauges.
    q = np.vstack((np.eye(4), -np.eye(4)))
    eye = np.eye(len(q)**2)
    projection = np.zeros_like(eye)
    for g in q:
        for h in q:
            gh = mul(mul(g, q), inv(h))
            perm = np.argmax(gh@q.T, axis=1)
            assert np.array_equal(q[perm], gh)
            pair = (8*perm[:, None]+perm[None, :]).ravel()
            projection += eye[pair]/64
    close(projection@projection, projection)
    close(projection.T, projection)
    for beta in (.2, .5, 1., 2., 3., 5., 8., 12.):
        action = beta*(1-q@q.T)
        edge = [np.exp(-action/2**t)/8 for t in range(2)]
        assert np.linalg.eigvalsh(4*edge[0]-edge[1])[0] > -1.e-12
        K = {}
        for i, j in product(range(2), repeat=2):
            kernels = np.kron(edge[i], edge[j])
            K[i, j] = kernels@projection
            close(projection@kernels, K[i, j])
            assert np.linalg.eigvalsh(K[i, j])[0] > -1.e-12
            assert np.linalg.eigvalsh(4**(i+j)*K[0, 0]-K[i, j])[0] > -1.e-12
            COUNTS["有限群跨片正序"] += 1
        for length in range(2, 7):
            for _ in range(4):
                transfer = eye
                bound = 1.
                for _ in range(length):
                    i, j, m = RNG.integers(0, 2, size=3)
                    mag = np.exp(-action.ravel()/2**m)[:, None]
                    transfer = transfer@(mag*K[i, j])
                    rolled = np.linalg.matrix_power(mag*K[0, 0], length).trace()
                    assert rolled > 0.
                    bound *= 4**(i+j)*rolled**(1/length)
                assert 0. < transfer.trace() <= bound*(1+1.e-11)
                COUNTS["有限群逐层迹比较"] += 1


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("python3 -IB check.py [--lean]")
    print("DLGAP236 seed", SEED)
    for test in (weights, finite_fourier, open_boxes, group_transport, box_shifts,
                 radial_cut, swap_tables, exact_models, kernel_order):
        test()
        print(test.__name__, "ok")
    print(dict(COUNTS), flush=True)
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
