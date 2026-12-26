"""EG215. Offline exact identities and deterministic finite Gaussian tests."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import log, pi, sqrt
import os
import re
import subprocess
import warnings

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
warnings.simplefilter("error")
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu, spsolve


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    cache = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert cache
    src = (here / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(names)) == len(names) == 109
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
         str(here / "Audit.lean")], text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))))
    print(proc.stdout, end="")
    proc.check_returncode()
    report = re.findall(r"'EdgeFree215\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    report += [(a, "") for a in re.findall(
        r"'EdgeFree215\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(a for a, _ in report) == sorted(names)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, s in report)
    print("Lean theorems checked by name and axiom set", len(names))


def close(x, y, tol=3.e-10):
    delta = float(np.max(np.abs(np.asarray(x)-y), initial=0.))
    assert np.allclose(x, y, rtol=tol, atol=tol), delta
    return delta


def scalar_identities():
    cnt = 0
    for i, j, h in product(range(6, 37, 3), range(6, 37, 3), range(-6, 7)):
        v, w, c = Q(i, 36), Q(j, 36), Q(h, 36)
        if (v-Q(1, 6))*(w-Q(1, 6)) < c*c or (1-v)*(1-w) < c*c:
            continue
        a, b, d = 49*v-8, 49*w-8, 49*c
        assert 1 <= (v*w-c*c)*36 and a*b >= d*d
        for t, s in product((Q(0), Q(1, 7), Q(3, 4), Q(1)), repeat=2):
            det = (1+t*a)*(1+s*b)-t*s*d*d
            c1, b1 = d/(1+t*a), b-t*d*d/(1+t*a)
            assert 1 <= det <= 42**2 and c1/(1+s*b1) == d/det
            vp = v-c*c/w
            ap = 49*vp-8
            assert a/(1+t*a)-ap/(1+t*ap) == 49*(v-vp)/((1+t*a)*(1+t*ap))
            assert v-(7*v-1)**2/(1+a) == Q(1, 7)
            cnt += 1
    print("exact Gaussian scalar points", cnt)


class Grid:
    """Oriented sites, edges and plaquettes. Half-open indices for periodic cells."""
    def __init__(self, sizes, periodic=False):
        self.sizes = sizes
        self.axes = range(len(sizes))
        self.periodic = periodic
        self.vertices = list(product(*(range(n) for n in sizes)))
        self.vi = {p: i for i, p in enumerate(self.vertices)}
        self.edges = [(p, a) for p in self.vertices for a in self.axes if self.ok(p, a)]
        self.ei = {e: i for i, e in enumerate(self.edges)}
        self.faces = [(p, a, b) for p in self.vertices for a, b in combinations(self.axes, 2)
                      if self.ok(p, a) and self.ok(p, b)]
        self.fi = {f: i for i, f in enumerate(self.faces)}
        d0 = [(self.vi[p], self.vi[self.go(p, a)]) for p, a in self.edges]
        d1 = [(self.ei[p, a], self.ei[self.go(p, a), b],
               self.ei[self.go(p, b), a], self.ei[p, b]) for p, a, b in self.faces]
        self.grad = self.inc(d0, [-1., 1.], len(self.vi))
        self.curl = self.inc(d1, [1., 1., -1., -1.], len(self.ei))
        assert (self.curl @ self.grad).nnz == 0

    def ok(self, p, a):
        return self.periodic or p[a]+1 < self.sizes[a]

    def go(self, p, a):
        return p[:a]+((p[a]+1) % self.sizes[a],)+p[a+1:]

    def tangent(self, p, a):
        assert not self.periodic
        return any(p[j] in (0, self.sizes[j]-1) for j in self.axes if j != a)

    @staticmethod
    def inc(cells, val, width):
        ii = np.repeat(np.arange(len(cells)), len(val))
        return sp.csr_matrix((np.tile(val, len(cells)), (ii, np.ravel(cells))),
                             shape=(len(cells), width))

    def conditional(self, fixed, target, periods=()):
        """Direct 4D precision. The fixed edge graph is connected in these cases."""
        keep = [i for i in range(len(self.edges)) if i not in fixed]
        pos = {v: j for j, v in enumerate(keep)}
        inds = [pos[i] for i in target]
        incident = set(self.grad[sorted(fixed)].indices)
        free_vertices = [i for i in range(len(self.vi)) if i not in incident]
        u = self.grad[keep][:, free_vertices]
        d = self.curl[:, keep]
        # The added divergence integrates along the free interior gauge orbits.
        mat = d.T @ d + u @ u.T
        for period in periods:
            v = [pos[i] for i in period]
            h = sp.csr_matrix((np.ones(len(v)), ([0]*len(v), v)), shape=(1, len(keep)))
            mat = mat + h.T @ h
        rhs = np.zeros((len(keep), len(target)))
        rhs[inds, np.arange(len(inds))] = 1.
        return splu(mat.tocsc()).solve(rhs)[inds]


def sub(a, ind):
    return a[np.ix_(ind, ind)]


def logdet(a):
    s, val = np.linalg.slogdet(a)
    assert s == 1
    return val


def info(a, n):
    return .5*(logdet(a[:n, :n])+logdet(a[n:, n:])-logdet(a))


def step(a, j):
    return a-np.outer(a[:, j], a[j, :])/a[j, j]


def all_prefixes(a, n, rng):
    x, total, cost, cnt = a.copy(), 0., 0., 0
    for i in range(n):
        y = x.copy()
        for j in range(n, len(a)):
            v, c, _, w = sub(y, [i, j]).ravel()
            assert (v-1/6)*(w-1/6) >= c*c-1e-10
            total -= .5*np.log1p(-c*c/(v*w))
            cost += c*c
            t, s = rng.random(2)
            k = 49*sub(y, [i, j])-8*np.eye(2)
            post = np.linalg.solve(np.eye(2)+k@np.diag([t, s]), k)
            det = (1+t*k[0, 0])*(1+s*k[1, 1])-t*s*k[0, 1]**2
            close(post[0, 1], 49*c/det)
            cnt += 1
            y = step(y, j)
        x = step(x, i)
    close(total, info(a, n))
    assert .5*cost <= total <= 18*cost
    return cnt


def along(grid, path):
    ans = []
    for a, b in zip(path, path[1:]):
        diff = np.subtract(b, a)
        assert np.abs(diff).sum() == 1
        j = np.flatnonzero(diff)[0]
        ans.append((grid.ei[min(a, b), j], int(diff[j])))
    return ans


def planar_torus(q, b, c, paths, known_vertices, known_edges, yz):
    # Recover the actual transverse-edge law by inverse Fourier transform.
    private = [p for path in paths for p in path[1:-1]]
    free = [i for p, i in b.vi.items() if p not in known_vertices]
    pos = {u: j for j, u in enumerate(free)}
    pin = [pos[b.vi[p]] for p in private]
    lap = (b.grad.T@b.grad).toarray()
    val = sub(lap, free)
    freq = np.exp(2j*pi*np.divide(q, yz))-1
    mass = np.sum(np.abs(freq)**2)
    te = sub(np.linalg.inv(val+mass*np.eye(len(free))), pin)
    if mass:
        keep = [i for i in b.ei.values() if i not in known_edges]
        edge = {i: j for j, i in enumerate(keep)}
        d = b.curl[:, keep].toarray()
        h = mass*np.eye(len(d))+d@d.T
        p = np.eye(len(keep))-d.T@np.linalg.solve(h, d)
        close(p, np.linalg.inv(np.eye(len(keep))+d.T@d/mass))
        summ, partial, blocks = [], [], []
        for path in paths:
            row = np.zeros(len(keep))
            block = []
            for i, sg in along(b, path):
                block.append(edge[i])
                row[edge[i]] = sg
                partial.append(row.copy())
            summ.append(partial.pop())
            blocks.append(block)
        s, r = np.stack(summ), np.stack(partial)
        cond = p-p@s.T@np.linalg.solve(s@p@s.T, s@p)
        close(cond@s.T, np.zeros_like(s.T))
        tm = r@cond@r.T
        proj = np.outer(freq, np.conj(freq))/mass
        abs_p = sub(p, sum(blocks, []))
        raw = info(abs_p, len(blocks[0]))
        assert info(tm, len(blocks[0])-1) <= raw+1.e-12
        z = np.eye(len(d))*mass
        base = [i for i in range(len(keep)) if i not in sum(blocks, [])]
        def det(indices):
            j = d[:, base+indices]
            return logdet(z+j@j.T)
        dual = .5*(det(blocks[0])+det(sum(blocks[1:], []))-det([])-det(sum(blocks, [])))
        close(raw, dual)
    else:
        tm, proj = te, np.zeros((2, 2))
    phase = np.exp(2j*pi*np.asarray(c) @ np.divide(q, yz))
    pair = np.outer(phase, np.conj(phase))/len(c)
    return np.kron(te, np.kron(pair, np.eye(2)-proj))+np.kron(tm, np.kron(pair, proj))


def torus():
    rng = np.random.default_rng(215)
    err = 0.
    cnt = 0
    for yz in [(3, 3), (3, 4)]:
        base = (6, 8)
        g, b = Grid(base+yz, True), Grid(base, True)
        cross = list(product(*(range(n) for n in yz)))
        bot = [(1, x) for x in range(1, 7)]
        left = [(t, 1) for t in range(1, 5)]
        top = [(4, x) for x in range(1, 7)]
        right = [(t, 6) for t in range(4, 0, -1)]
        fold = left+top[1:]+right[1:]
        paths0 = [bot[1:-1], fold]
        paths1 = [bot[1:-1], left, right]
        for paths in [paths0, paths1]:
            corners = set(bot+fold)
            private = [p for a in paths for p in a[1:-1]]
            known = corners-set(private)
            line = {i for a in (bot, fold) for i, _ in along(b, a)}
            known_edges = line-{i for a in paths for i, _ in along(b, a)}
            fixed = {g.ei[p+v, j] for p in known for v in cross for j in (2, 3)}
            fixed |= {g.ei[p+v, j] for i in line for p, j in [b.edges[i]] for v in cross}
            target = [g.ei[p+v, j] for p in private for v in cross for j in (2, 3)]
            periods = [[g.ei[(i, 0, 0, 0), 0] for i in range(6)],
                       [g.ei[(0, j, 0, 0), 1] for j in range(8)]]
            exact = g.conditional(fixed, target, periods)
            via_modes = sum(planar_torus(q, b, cross, paths, known, known_edges, yz)
                            for q in cross)
            err = max(err, close(exact, via_modes))
            n = 2*len(cross)*(len(paths[0])-2)
            cnt += all_prefixes(exact, n, rng)
            # Both whole-strip tests. The gauge-fixed exterior periods are outside these edges.
            j = g.curl[:, target]
            j = (j.T@j).toarray()
            close(j[:n, n:], 0.)
            for s, t in product((1., 4., 50.), repeat=2):
                noise = np.diag(np.r_[np.full(n, s), np.full(len(exact)-n, t)])
                via = exact-np.linalg.inv(j+noise)
                raw = info(exact, n)
                assert raw-1.e-11 <= info(via, n) <= (1+16/s)*(1+16/t)*raw+1.e-11
            road = [g.ei[p+v, 1] for p in paths[0][:-1] for v in cross]
            interior = [g.vi[p+v] for p in paths[0][1:-1] for v in cross]
            all_target = road+target
            enlarged = g.conditional(fixed-set(road), all_target, periods)
            m = n+len(road)
            gauge = g.grad[all_target[:m]][:, interior].toarray()
            q, rmat = np.linalg.qr(gauge, mode="complete")
            assert np.min(np.abs(rmat.diagonal())) > 1.e-6
            proj = sp.block_diag([q[:, len(interior):], np.eye(len(target)-n)]).toarray()
            cur = g.curl[:, all_target]
            j = (cur.T@cur).toarray()
            close(j[:m, :m]@gauge, 2*gauge)
            j = proj.T@j@proj
            enlarged = proj.T@enlarged@proj
            m -= len(interior)
            base_info = info(enlarged, m)
            assert base_info >= raw-1.e-11
            for beta in (1., 2., 32.):
                y = enlarged-np.linalg.inv(j+beta*np.eye(len(j)))
                assert base_info-1.e-11 <= info(y, m) <= (1+16/beta)**2*base_info+1.e-11
            print("4D torus", yz, "paths", len(paths), "edges", len(target),
                  "MI", format(info(exact, n), ".10g"))
    print("true prefix pairs", cnt, "max 4D vs. mode error", format(err, ".2e"))


def signed_rank(d):
    x, v = np.linalg.eigh(d)
    assert x.min() >= -1.e-10
    return x[x > 1.e-9], v[:, x > 1.e-9]


def planar_box(g, r, wall):
    """Return the two spectra and the Schur correction on the future road."""
    fixed = {i for i, (p, a) in enumerate(g.edges) if wall and g.tangent(p, a)}
    fixed |= {g.ei[(r, x), 1] for x in range(r)}
    free = [i for i in g.ei.values() if i not in fixed]
    target = [free.index(g.ei[(r, x), 1]) for x in range(r, 2*r)]
    choose = [i for p, i in g.vi.items() if not ((p[0] == r and p[1] <= r) or
              (wall and (min(p) == 0 or max(p) == 2*r)))]
    bt = sub((g.grad.T@g.grad).toarray(), choose)
    point = choose.index(g.vi[r, r+1])
    d = g.curl[:, free].toarray()
    # Fold the dual vertical crossing about the time-zero slice.
    length = 2*r
    odd = np.kron(np.vstack((-np.eye(r)[::-1], np.eye(r))), np.eye(length))/sqrt(2)
    bl = odd.T@d@d.T@odd
    source = -odd.T@d[:, target]
    assert np.linalg.eigvalsh(bt)[0] > 0 and np.linalg.eigvalsh(bl)[0] > 0
    close(np.linalg.inv(bt)[point, point], 1-source[:, 0]@np.linalg.solve(bl, source[:, 0]))
    if wall:
        close(bl@np.ones(len(bl)), sqrt(2)*source.sum(axis=1))
    def eval_mass(mass):
        vt = np.linalg.inv(bt+mass*np.eye(len(bt)))[point, point]
        inv = np.linalg.inv(bl+mass*np.eye(len(bl)))
        p = np.eye(r)-source.T@inv@source
        if wall:
            close(p[0].sum(), mass*inv[r].sum())
        assert p[0].sum() >= mass/(mass+2)-1.e-11
        assert np.linalg.eigvalsh(p)[0] > 0
        reduction = p[0].sum()**2/p.sum() if wall else 0.
        return vt, p[0, 0], reduction
    return eval_mass


def box_modes(r, wall):
    g = Grid((2*r+1,)*2)
    kept = [i for i, e in enumerate(g.edges) if not wall or not g.tangent(*e)]
    vp = [i for p, i in g.vi.items() if not wall or (min(p) > 0 and max(p) < 2*r)]
    dd = g.curl[:, kept].toarray()
    gg = g.grad[kept][:, vp].toarray()
    close(dd@gg, 0.)
    el, et = gg@gg.T, dd.T@dd
    close(el@et, 0.)
    assert np.linalg.eigvalsh(el+et).min() > 0
    def subset(a):
        return sub(a, [i for i, p in enumerate(kept) if not g.tangent(*g.edges[p])])
    calc = planar_box(g, r, wall)
    m = np.zeros_like(el)
    loss = np.zeros_like(el)
    for i, mat in enumerate([et, el]):
        lam, vec = signed_rank(mat)
        eig = np.array([calc(x) for x in lam])
        m += (vec*eig[:, i])@vec.T
        if i:
            loss += (vec*eig[:, 2])@vec.T
    return subset(m), subset(m-loss)


def boxes():
    err, cnt = 0., 0
    for r in (2, 3):
        g = Grid((2*r+1,)*4)
        cur = [i for i, (p, a) in enumerate(g.edges)
               if a >= 2 and p[:2] == (r, r+1) and not g.tangent(p, a)]
        mats = {}
        for wall, future in product((False, True), repeat=2):
            fixed = {i for i, (p, a) in enumerate(g.edges)
                     if (wall and g.tangent(p, a)) or (p[0] == r and
                     ((a == 1 and (p[1] <= r or future)) or (a >= 2 and p[1] <= r)))}
            mats[wall, future] = g.conditional(fixed, cur)
            mode = box_modes(r, wall)[future]
            err = max(err, close(mode, mats[wall, future]))
            assert np.linalg.eigvalsh(mode)[0] >= 1/16 and np.linalg.eigvalsh(mode)[-1] <= 1
        n, nsum = mats[False, False], mats[False, True]
        d, dsum = mats[True, False], mats[True, True]
        close(n, nsum)
        assert np.linalg.eigvalsh(n-d).min() >= -2.e-11
        assert np.linalg.eigvalsh(d-dsum).min() >= -2.e-11
        center = cur.index(g.ei[(r, r+1, r, r), 2])
        rng = np.random.default_rng(215+r)
        for _ in range(32):
            inds = [i for i in rng.permutation(len(cur))[:rng.integers(len(cur))]
                    if i != center]
            def residual(m):
                w = np.eye(len(m))[center]
                w[inds] = -np.linalg.solve(sub(m, inds), m[inds, center])
                return w
            a, b, c = map(residual, (n, d, dsum))
            vn, vd, vs = a@n@a, b@d@b, c@dsum@c
            assert vn+1.e-11 >= vd >= vs-1.e-11
            assert vn-vd <= b@(n-d)@b+1.e-11
            assert vd-vs <= c@(d-dsum)@c+1.e-11
            assert max(a@a, b@b, c@c) <= 16
            cnt += 1
        print("box", r, "transverse edges", len(cur), "central losses",
              format((n-d)[center, center], ".8g"), format((d-dsum)[center, center], ".8g"))
    print("box prefixes", cnt, "max 4D vs. dual box error", format(err, ".2e"))


def raw_gauge():
    """Raw, unprojected tangential observations with all three directions active."""
    r = 2
    h = 2*r+1
    g = Grid((h,)*4)
    in_edge = [i for i, e in enumerate(g.edges) if not g.tangent(*e)]
    t_edges = [(p, a) for p, a in g.edges if p[0] == r and a != 0]
    # Each W row is A plus the two oriented temporal detours.
    w = np.zeros((len(t_edges), len(g.edges)))
    for j, (p, a) in enumerate(t_edges):
        w[j, g.ei[p, a]] = 3.
        prior = (p[0]-1,)+p[1:]
        w[j] += g.curl.getrow(g.fi[p, 0, a]).toarray()[0]
        w[j] -= g.curl.getrow(g.fi[prior, 0, a]).toarray()[0]
    obs = [g.ei[e] for e in t_edges]
    grad = (w@g.grad)/3
    close(grad, g.grad[obs].toarray())
    j = t_edges.index(((r,)*4, 1))
    inner = [i for p, i in g.vi.items() if p[0] == r and min(p) > 0 and max(p) < 2*r]
    def projector(x):
        return x@np.linalg.pinv(x, rcond=1.e-11)
    pg, pi_ = projector(grad), projector(grad[:, inner])
    const = np.array([float(a == 1) for _, a in t_edges])
    close(pg@const, const)
    close(pi_@const, 0.)
    gap = (pg-pi_)[j, j]
    assert gap >= 1/(const@const)
    # Repeat EG10 on a contractible box; the only closed forms are exact.
    d0 = g.grad[:, 1:]
    p0 = d0.toarray()@np.linalg.solve((d0.T@d0).toarray(), d0.T.toarray())
    close(g.curl@p0, 0.)
    close(p0@g.grad, g.grad.toarray())
    eps = 1.e-7
    full = (g.curl.T@g.curl).toarray()+eps*p0
    wl = w[:, in_edge]
    def variance(joint, readout):
        root = np.linalg.solve(np.linalg.cholesky(joint), readout.T).T
        v, sigma, _ = np.linalg.svd(root, full_matrices=False)
        x = sigma**2
        return lambda t: np.dot(v[j]**2, x/(1+t*x))
    a, b = variance(full, w), variance(sub(full, in_edge), wl)
    vals = [t*(a(t)-b(t)) for t in (1.e-4, 3.e-4, 1.e-3)]
    assert min(vals) >= .9*gap
    print("gauge projection", format(gap, ".7g"), "raw t times squared prediction",
          *(format(v, ".7g") for v in vals))


def walks():
    # Direct finite wedge survival with Dirichlet grid rays.
    tests = [
        (1/2, lambda x, y: not (y == 0 and x <= 0), (1, 0)),
        (1., lambda x, y: y > 0, (0, 1)),
        (2/3, lambda x, y: x < 0 or y > 0, (-1, 1)),
        (2., lambda x, y: x > 0 and y > 0, (1, 1)),
    ]
    for expo, alive, start in tests:
        values = []
        for r in (8, 16, 32, 64):
            pts = [(x, y) for x, y in product(range(1-r, r), repeat=2) if alive(x, y)]
            ix = {p: j for j, p in enumerate(pts)}
            a, b, rhs = [], [], np.zeros(len(ix))
            for (x, y), j in ix.items():
                for p in [(x-1, y), (x+1, y), (x, y-1), (x, y+1)]:
                    if p in ix:
                        a.append(j)
                        b.append(ix[p])
                    elif alive(*p):
                        rhs[j] += 1
            t = sp.csr_matrix((np.ones(len(a)), (a, b)), shape=(len(ix),)*2)
            prob = spsolve(4*sp.eye(len(ix), format="csr")-t, rhs)
            assert prob.min() > 0 and prob.max() < 1
            values.append(r**expo*prob[ix[start]])
        assert max(values) < 1.3*min(values)
        print("wedge alpha", format(expo, ".6g"), "scaled probabilities",
              *(format(z, ".7g") for z in values))


def moments():
    g = Grid((15, 19), True)
    g0, d = g.grad.astype(np.int64), g.curl.astype(np.int64)
    a, b = [(3, j) for j in range(4, 14)], [(9, j) for j in range(4, 14)]
    for dual in (False, True):
        if dual:
            a1 = {j for j, _ in along(g, a)}
            b1 = {j for j, _ in along(g, b)}
            common = set(g.ei.values())-a1-b1
            def matrix(s):
                ds = d[:, sorted(s)]
                return ds@ds.T
        else:
            a1 = {g.vi[x] for x in a}
            b1 = {g.vi[x] for x in b}
            common = set(g.vi.values())-a1-b1
            def matrix(s):
                grad = g0[:, sorted(s)]
                return grad.T@grad
        coeff = np.zeros(15, np.int64)
        for ia, ib in product([0, 1], repeat=2):
            q = matrix(common | (a1 if ia else set()) | (b1 if ib else set())).tocsr()
            r = sp.eye(q.shape[0], dtype=np.int64, format="csr")
            for n in range(len(coeff)):
                coeff[n] += (1 if ia != ib else -1)*r.diagonal().sum()
                r = r@q
        assert not np.any(coeff[:10]) and np.any(coeff[10:])
        print("local moments", "dual" if dual else "vertex",
              "first nonzero degree", np.flatnonzero(coeff)[0], "last", coeff[-1])


def source_and_bands():
    """Sources in EG39, the isolated dual vertices, and the raw zero-mode test."""
    diffs = []
    for r in (1, 2):
        g = Grid((14*r, 20*r), True)
        t0, t1, x0, x1 = 3*r, 9*r, 3*r, 17*r
        lo, hi = 8*r, 12*r
        d = g.curl
        frame = {g.fi[(i, j), 0, 1] for i in range(t0, t1) for j in range(x0, x1)}
        a = {g.fi[(i, j), 0, 1] for i in range(t0-r, t0+r)
             for j in range(lo-r, hi+r)}
        b = {g.fi[(i, j), 0, 1] for i in range(t0-r, t1+r) for j in range(x0-r, x1+r)
             if i >= t1-r or j < x0+r or j >= x1-r}
        assert not (a & b)
        ae = set(d[sorted(a)].indices)
        be = set(d[sorted(b)].indices)
        assert ae.isdisjoint(be)
        bottom = {g.ei[(t0, j), 1] for j in range(x0, x1)}
        entry = {g.ei[(t0, j), 1] for j in range(lo, hi)}
        fixed = bottom-entry
        eye = np.eye(len(g.edges))
        p_rows, q_rows, q_faces = [], [], []
        for j in range(lo, hi):
            p = g.fi[(t0, j), 0, 1]
            p_rows.append(2*eye[g.ei[(t0, j), 1]]+d.getrow(p).toarray()[0])
        for i in range(t0, t1):
            for j in range(x0, x1):
                if i < t1-1 and x0 < j < x1-1:
                    continue
                p = g.fi[(i, j), 0, 1]
                u = np.zeros(len(g.edges))
                if j == x0:
                    u[g.ei[(i, j), 0]] += 1
                if i == t1-1:
                    u[g.ei[(i+1, j), 1]] += 1
                if j == x1-1:
                    u[g.ei[(i, j+1), 0]] -= 1
                q_faces.append(p)
                q_rows.append(2*u-d.getrow(p).toarray()[0])
        assert len(q_rows) == 2*(t1-t0)+x1-x0-2
        weights = np.zeros(len(g.faces))
        weights[sorted(frame)] -= 2
        weights[[g.fi[(t0, j), 0, 1] for j in range(lo, hi)]] += 1
        weights[q_faces] += 1
        contrast = sum(p_rows)-sum(q_rows)+2*eye[sorted(fixed)].sum(axis=0)
        close(contrast, weights@d)
        close(contrast@g.grad, 0.)
        var = np.array([min(1., max(0., (p[1]-lo)/(hi-lo))) for p in g.vertices])
        close((g.grad@var)[sorted(fixed)], 0.)
        close(sum(p_rows)@g.grad@var, 2.)
        close(sum(q_rows)@g.grad@var, 2.)
        active = [i for i in range(len(g.edges)) if i not in fixed]
        reads = np.stack(p_rows+q_rows)[:, active]
        du = d[:, active].tocsc()
        lu = du@du.T
        # Preserve the exact kernel and expand the positive singular sector separately.
        vals, vec = np.linalg.eigh(lu.toarray())
        pos = vals > 1.e-9
        lam = vals[pos]
        basis = (vec[:, pos].T@du)/np.sqrt(lam[:, None])
        coeff = reads@basis.T
        null = reads-coeff@basis
        raw = []
        for eps in (1.e-6, 1.e-10):
            y = np.eye(len(reads))+(null@null.T)/eps+(coeff/(lam+eps))@coeff.T
            raw.append(info(y, len(p_rows)))
        close(raw[1]-raw[0], .5*log(1.e4), 5.e-4)
        # Verify source substitution for several real masses without relying on smoothness.
        src = np.stack([(du.T@weights), reads[0], reads[-1]], axis=1)
        bump = np.zeros((len(g.faces), 3))
        bump[sorted(frame), 0] = 1.
        bump[sorted(a), 1] = .5
        bump[sorted(b), 2] = .5
        v = src-du.T@bump
        for mass in (.125, .75, 2.5, 6.):
            resolv = splu((lu+mass*sp.eye(lu.shape[0])).tocsc())
            f = du@v-mass*bump
            ps = src-du.T@resolv.solve(du@src)
            diffs.append(close(ps, v-du.T@resolv.solve(f)))
            diffs.append(close(src.T@ps, v.T@v+mass*bump.T@bump-f.T@resolv.solve(f)))
        for common in (bottom, fixed):
            graph = []
            det = []
            for ia, ib in product((0, 1), repeat=2):
                cut = common | (ae if ia else set()) | (be if ib else set())
                retain = [i for i in range(d.shape[1]) if i not in cut]
                left = sorted(set(range(d.shape[0]))-(a if ia else set())-(b if ib else set()))
                h = d[left][:, retain]
                lap = h@h.T
                ncomp = sp.csgraph.connected_components(lap, directed=False, return_labels=False)
                graph.append(ncomp)
                eig = np.linalg.eigvalsh(lap.toarray())
                assert np.max(np.abs(eig[:ncomp])) < 2.e-12 and eig[ncomp] > 1.e-5
                eig[:ncomp] = 0.
                det.append(np.array([np.log(eig+eps).sum() for eps in (1.e-6, 1.e-10)]))
            cost = .5*(det[1]+det[2]-det[0]-det[3])
            if common is bottom:
                assert graph == [1, 2, 1, 2]
                close(cost[1]-cost[0], 0., 5.e-4)
            else:
                assert graph == [1, 1, 1, 2]
                close(cost[1]-cost[0], .5*log(1.e4), 5.e-4)
                assert min(cost-raw) >= -1.e-6
            print("band scale", r, "components [none,A,B,both]",
                  [graph[i] for i in (0, 2, 1, 3)], "MI increase", format(cost[1]-cost[0], ".7g"))
        print("zero-mode raw noise increase", format(raw[1]-raw[0], ".7g"))
    print("source identity residual", format(max(diffs), ".2e"))


def threshold_test():
    # One common latent coordinate per color. Integrate the pushforward of mixed
    # information using its exact cdf and deterministic Gamma quadrature.
    from scipy.special import gamma, roots_genlaguerre, roots_legendre
    u, du = roots_legendre(256)
    u, du = (1+u)/2, du/2
    def w(z):
        return (4+3*z)/((4+z)*np.sqrt(1+z))
    def f(logz):
        x = np.sqrt(1+np.exp(logz))
        return 2*np.log1p(x)-logz+2/(1+x)
    checks, mass_err, excess = 0, 0., 0.
    for d in (1, 3):
        g, weights = roots_genlaguerre(36, d/2-1)
        weights = weights/gamma(d/2)
        gdiff = (g[:, None]-g).ravel()
        ww = (weights[:, None]*weights).ravel()
        for end in (1., 5., 8., 12.):
            # x(t)y(s)=z, x(1)y(1)=final.
            info_x = end*u**2
            z = -np.expm1(-2*info_x/d)
            final = -np.expm1(-2*end/d)
            left = np.exp(-2*info_x/d)
            q = np.log1p((left-np.exp(-2*end/d))/z)/left
            cdf = info_x+.5*d*z*q
            assert np.min(cdf-info_x) >= -1.e-10
            assert np.max(cdf-info_x) <= d/2+1.e-8
            nu = 2*end*u*du*q
            mass_err = max(mass_err, close(nu.sum(), end, 3.e-8))
            joint = info_x[:, None]+np.sqrt(z[:, None])*gdiff
            for sign in (-1, 1):
                close(np.exp(sign*(joint-info_x[:, None])/2)@ww, (1-z/4)**(-d/2))
            for cutoff in (.25, 1., 3., 6., 9., 12., 16., 22.):
                budget = nu@(w(np.exp(joint-cutoff))@ww)
                value = f(-cutoff)-f(end+sqrt(final)*gdiff-cutoff)@ww
                assert -2.e-7 <= value <= budget+2.e-7 <= end+3.e-7
                assert abs(budget-min(end, cutoff)) <= 3*(2+d/2)*(4/3)**(d/2)
                excess = max(excess, budget-value)
                checks += 1
    print("common-coordinate weights", checks, "mass error", format(mass_err, ".2e"),
          "max weighted excess", format(excess, ".6g"))


def main():
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    scalar_identities()
    torus()
    boxes()
    raw_gauge()
    walks()
    moments()
    source_and_bands()
    threshold_test()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
