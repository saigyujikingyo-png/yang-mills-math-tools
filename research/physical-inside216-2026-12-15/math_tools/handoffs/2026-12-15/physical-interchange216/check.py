"""NI216 deterministic checks. No simulation of a physical limit."""
import math
from itertools import combinations, product
from collections import defaultdict, deque
from fractions import Fraction
import os
from pathlib import Path
import re
import subprocess
import sys
import warnings

warnings.simplefilter('error')

# Keep the deterministic small matrix checks from oversubscribing a shared host.
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Required local Mathlib cache is absent')
    path = here / 'Audit.lean'
    source = path.read_text()
    names = re.findall(r'^theorem (\w+)', source, flags=re.M)
    requested = re.findall(r'^#print axioms (\w+)', source, flags=re.M)
    assert len(set(names)) == len(names) == 96 and requested == names
    assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b', source)
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2', '-DwarningAsError=true',
                           str(path)], env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Interchange216\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Interchange216\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(names)
    for name, description in results:
        assert not description or set(description.split(', ')) <= {
            'propext', 'Classical.choice', 'Quot.sound'}, (name, description)
    print('Lean names and standard axiom sets checked', len(names))


def close(x, y, tol=5.e-11):
    if not np.allclose(x, y, atol=tol, rtol=tol):
        raise AssertionError((np.max(np.abs(np.array(x)-np.array(y))), x, y))


def xor_all(items):
    value = 0
    for item in items:
        value ^= item
    return value


def gf_rank(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def solve_rows(n, rows):
    """Binary elimination with free variables set to zero."""
    pivots = {}
    for x, rhs in rows:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = (x, rhs)
                break
            y, b = pivots[j]
            x ^= y
            rhs ^= b
        if not x:
            assert not rhs, 'inconsistent compact extension'
    u = 0
    for i in range(n):
        if i in pivots:
            x, rhs = pivots[i]
            if ((x & u).bit_count() % 2) ^ rhs:
                u |= 1 << i
    return u


def plus(x, j, shape, shift=1):
    y = list(x)
    y[j] += shift
    if j >= 2:
        y[j] %= shape[j]
    return tuple(y)


def corners(x, axes, shape):
    out = [x]
    for j in axes:
        out += [plus(y, j, shape) for y in out]
    return out


def boundary(cell, shape):
    x, axes = cell
    for j in axes:
        rest = tuple(i for i in axes if i != j)
        yield (x, rest)
        yield (plus(x, j, shape), rest)


class Collar:
    """Actual four-dimensional cubical product with two periodic transverse axes."""
    def __init__(self, bend, width, height, left, right, pad, y, z, full=False):
        self.shape = (0, 0, y, z)
        assert min(left, width-right, height) > pad and width > 2*pad+1
        if bend:
            path = ([(t, 0) for t in range(height+1)]
                    + [(height, x) for x in range(1, width+1)]
                    + [(t, width) for t in range(height-1, -1, -1)])
        else:
            path = [(0, x) for x in range(left, right+1)]
        self.path = path
        region = {(t+i, x+j) for t, x in path
                  for i, j in product(range(-pad, pad+1), repeat=2)}
        public = {(0, j) for j in range(width+1) if not left < j < right}
        xy = set(product(range(y), range(z)))
        self.vertices = {v+u for v in region for u in xy}
        self.exposed = {v for v in self.vertices if v[:2] in public}
        side = set(path)
        self.core = {v for v in self.vertices if v[:2] in side}
        self.cells = [[] for _ in range(4)]
        self.core_edges = set()
        self.core_faces = set()
        self.fixed = [set() for _ in range(4)]
        self.free = [set() for _ in range(4)]
        for h in range(4 if full else 3):
            for x in sorted(self.vertices):
                for axes in combinations(range(4), h):
                    pts = corners(x, axes, self.shape)
                    if all(t in self.vertices for t in pts):
                        a = (x, axes)
                        self.cells[h].append(a)
                        if all(t in self.exposed for t in pts):
                            self.fixed[h].add(a)
                        else:
                            self.free[h].add(a)
                        if h in (1, 2) and all(t in self.core for t in pts):
                            (self.core_edges if h == 1 else self.core_faces).add(a)
        self.wire = []
        for x, t in zip(path[:-1], path[1:]):
            j = int(x[1] != t[1])
            self.wire.append((min(x, t)+(0, 0), (j,)))
        assert set(self.wire) <= self.core_edges
        self.co = defaultdict(list)
        for p in self.cells[2]:
            for e in boundary(p, self.shape):
                self.co[e].append(p)
        self.edge_at = defaultdict(list)
        for e in self.cells[1]:
            for x, _ in boundary(e, self.shape):
                self.edge_at[x].append(e)
        self.indices = {e: i for i, e in enumerate(self.cells[1])}
        self.face_index = {f: i for i, f in enumerate(self.cells[2])}

    def relative_dimensions(self):
        ranks = []
        dims = [len(free) for free in self.free]
        for i in range(3):
            tab = {c: 1 << j for j, c in enumerate(sorted(self.free[i]))}
            rank = gf_rank(xor_all(tab.get(y, 0) for y in boundary(x, self.shape))
                           for x in sorted(self.free[i+1]))
            ranks.append(rank)
        assert dims[0] == ranks[0]
        return dims[1]-ranks[0]-ranks[1], dims[2]-ranks[1]-ranks[2]

    def diff(self, a):
        out = set()
        for e in a:
            out.symmetric_difference_update(self.co[e])
        return out

    def gauge(self, points):
        out = set()
        for u in points:
            out.symmetric_difference_update(self.edge_at[u])
        return out

    def cube_neighbors(self, p):
        x, axes = p
        nbr = set()
        for j in set(range(4))-set(axes):
            for base in [x, plus(x, j, self.shape, -1)]:
                cell = (base, tuple(sorted(axes+(j,))))
                if all(v in self.vertices for v in corners(*cell, self.shape)):
                    nbr.update(boundary(cell, self.shape))
        nbr.discard(p)
        assert len(nbr) <= 20
        return nbr

    def pieces(self, s):
        s = set(s)
        while s:
            seed = min(s)
            todo = [seed]
            here = set()
            while todo:
                p = todo.pop()
                if p in s:
                    here.add(p)
                    s.remove(p)
                    todo.extend(self.cube_neighbors(p) & s)
            yield here

    def local_primitive(self, faces):
        # Solve in the tight support box with one layer of latitude.
        vertices = set()
        for p in faces:
            vertices.update(corners(*p, self.shape))
        cand = sorted({e for v in vertices for e in self.edge_at[v]
                       if e in self.free[1] and len(self.co[e]) == 6})
        tab = {e: 1 << i for i, e in enumerate(cand)}
        seen = {p for e in cand for p in self.co[e]}
        assert faces <= seen
        sol = solve_rows(len(cand),
                         ((xor_all(tab.get(e, 0) for e in boundary(p, self.shape)),
                           int(p in faces)) for p in sorted(seen)))
        edges = {e for j, e in enumerate(cand) if (sol >> j) & 1}
        assert self.diff(edges) == faces and not (edges & self.fixed[1])
        if not faces & self.core_faces:
            assert not self.parity(edges)
        return edges

    def parity(self, s):
        return len(s.intersection(self.wire)) % 2

    def decoded(self, s):
        t = self.parity(s)
        for p in self.pieces(self.diff(s)):
            if p & self.core_faces:
                t ^= self.parity(self.local_primitive(p))
        return t

    def patch(self, a, b):
        f, g = self.diff(a), self.diff(b)
        active = set()
        m = set()
        for c in self.pieces(f | g):
            if c & self.core_faces:
                active |= c
                for k in (f, g):
                    for piece in self.pieces(c & k):
                        m ^= self.local_primitive(piece)
        assert self.diff(m) == (f ^ g) & active
        residual = (a ^ b ^ m) & self.core_edges
        assert not self.parity(residual) and not self.diff(residual) & self.core_faces
        roots = self.core & self.exposed
        signs = {v: 0 for v in roots}
        todo = deque(roots)
        while todo:
            u = todo.popleft()
            for e in self.edge_at[u]:
                if e in self.core_edges:
                    v = next(t for t, _ in boundary(e, self.shape) if t != u)
                    new = signs[u] ^ int(e in residual)
                    if v not in signs:
                        signs[v] = new
                        todo.append(v)
                    assert signs[v] == new
        assert set(signs) == self.core
        m ^= self.gauge({v for v, z in signs.items() if z})
        assert not m & self.fixed[1] and not (a ^ b ^ m) & self.core_edges
        assert all(len(self.co[e]) == 6 for e in m)
        assert self.diff(m) == (f ^ g) & active
        return m

    def relative_flip(self):
        q = self.path[len(self.path)//2][1]
        return self.gauge({v for v in self.vertices if v[1] >= q})

    def plaquettes(self, links):
        ids = np.array([[self.indices[e] for e in boundary(p, self.shape)]
                        for p in self.cells[2]])
        # Boundary order j,j+i,i,i+j.  Follow the oriented i,j square.
        q = links[ids].transpose(1, 0, 2)
        vals = mul(mul(q[2], q[1]), inv(mul(q[0], q[3])))
        return vals[:, 0]


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def mul(a, b):
    r = a[..., :1]*b[..., :1]-(a[..., 1:]*b[..., 1:]).sum(axis=-1, keepdims=True)
    v = a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((r, v), axis=-1)


def gf_geometry():
    size = 0
    count = 0
    for bend in [True, False]:
        for w, h, l, r, y, z in [(8, 4, 2, 6, 3, 3), (9, 5, 3, 7, 3, 4),
                                   (10, 4, 3, 6, 4, 3), (12, 6, 3, 9, 3, 3)]:
            c = Collar(bend, w, h, l, r, 1, y, z, full=True)
            assert c.relative_dimensions() == (1, 2)
            assert c.core_faces <= c.free[2] | c.fixed[2]
            for p in c.cells[2][::31]:
                assert len(c.cube_neighbors(p)) <= 20
            x = c.relative_flip()
            assert x <= c.free[1] and not c.diff(x) and c.parity(x)
            size += len(c.cells[3])
            count += 1
    print('relative cohomology (1,2), four-dimensional collars / cubes', count, size)


def masks():
    rng = np.random.default_rng(21602)
    trials = supports = touched = incidental = 0
    error = 0.
    for bend in [False, True]:
        c = Collar(bend, 16, 10, 5, 11, 3, 4, 4)
        flip = c.relative_flip()
        assert not c.diff(flip) and not (flip & c.fixed[1]) and c.parity(flip)
        raw = unit(rng.normal(size=(len(c.cells[1]), 4)))
        base = c.plaquettes(raw)

        def acted(s):
            temp = raw.copy()
            temp[[c.indices[e] for e in s]] *= -1.
            return c.plaquettes(temp)

        pool = sorted(c.core_edges-c.fixed[1])
        for i in range(24):
            e = c.wire[len(c.wire)//2] if i % 4 == 0 else pool[int(rng.integers(len(pool)))]
            x, (axis,) = e
            n = 0 if x[0] == c.path[len(c.path)//2][0] or not bend else 1
            candidates = sorted({edge for v, _ in boundary(e, c.shape)
                                 for edge in c.edge_at[v] if edge in c.free[1]})
            a = {e}
            b = {candidates[int(rng.integers(len(candidates)))]}
            if i % 3 == 0:
                b.add(e)
            if i % 4 == 0:
                b.add((plus(x, n, c.shape), (axis,)))
            middle = c.path[len(c.path)//2]
            distant = ((middle[0]+3, middle[1], 2, 2), (3,))
            assert distant in c.free[1]
            a.add(distant)
            # Vertex signs leave the face differences unchanged.
            pts = sorted(c.core-c.exposed)
            for s in (a, b):
                s ^= c.gauge({pts[j] for j in rng.integers(len(pts), size=9)})
            if c.decoded(a) != c.decoded(b):
                b ^= flip
            assert c.decoded(a) == c.decoded(b)
            assert not c.fixed[1] & (a | b)
            m = c.patch(a, b)
            assert c.patch(a ^ m, b ^ m) == m
            assert c.decoded(a ^ m) == c.decoded(a) and c.decoded(b ^ m) == c.decoded(b)
            assert c.diff(m) <= (c.diff(a) ^ c.diff(b))
            if i % 3 == 0:
                u, v = acted(a), acted(b)
                u1, v1 = acted(a ^ m), acted(b ^ m)
                err = np.abs(u1+v1-u-v).max()
                assert err < 2.e-12
                error = max(error, err)
                changed = [c.face_index[p] for p in c.diff(m)]
                close(u1[changed], v[changed])
                assert np.isfinite(base).all()
                touched += len(u)
            incidental += int(bool((c.diff(a) | c.diff(b))-c.diff(m)))
            trials += 1
            supports += len(m)
    print('center involutions / signs / face pairs / residual / untouched defects',
          trials, supports, touched, f'{error:.3g}', incidental)


def components(bits, n=5):
    start = None
    for i in range(n+1):
        if (bits >> i) & 1:
            if start is None:
                start = i
        elif start is not None:
            yield ((1 << (i-start))-1) << start
            start = None


def chain_t(x):
    # A nonlinear local repair, not an additive rule on arbitrary unions.
    patch = next((c for c in components(x >> 1) if c & 1), 0)
    return (x ^ patch.bit_count()) & 1


def finite_involution():
    """One-dimensional sign model.  Check the full auxiliary conditional law."""
    states = range(64)
    energy = (2, 3, 1, 2, 1)
    w = [1 << sum(v for j, v in enumerate(energy) if not (x >> (j+1)) & 1)
         for x in states]
    z = sum(w)
    assert all(sum(w[x] for x in states if chain_t(x) == b)*2 == z for b in range(2))
    assert any(chain_t(x ^ y) != (chain_t(x) ^ chain_t(y)) for x in states for y in states)
    # A common weight couples the last site to an external label.  A move
    # respects that label on the entire good event.
    def ext(x):
        return 4+int(bool(x & 32))+8*chain_t(x)
    seen = set()
    bad = mass = moved = 0
    for x, y in product(states, repeat=2):
        if chain_t(x) != chain_t(y):
            continue
        link = (x | y) >> 1
        c = next((j for j in components(link) if j & 1), 0)
        cost = w[x]*w[y]*ext(x)
        mass += cost
        reject = bool(c & 16)
        if reject:
            bad += cost
        s = 0 if reject else (x ^ y) & ((c << 1) | 1)
        a, b = x ^ s, y ^ s
        if not reject:
            assert (a & 3, b & 3) == (y & 3, x & 3)
        assert (a | b) >> 1 == link and a ^ b == x ^ y
        assert (chain_t(a), chain_t(b)) == (chain_t(x), chain_t(y))
        assert cost == w[a]*w[b]*ext(a)
        assert (a, b) not in seen
        seen.add((a, b))
        moved += int(a != x)
    assert len(seen) == 2048 and 0 < bad < mass
    print('exact local sign model / active / rejected mass', len(seen), moved,
          Fraction(bad, mass))


def sign_pair_sampler():
    """Exhaust both headers before and after restoring the single parity."""
    states = np.arange(64)
    label = np.array([chain_t(int(x)) for x in states])
    tail = states//32
    projected = states % 4
    ring = np.eye(4, dtype=np.int64)[projected]
    free_weight = np.array([1 << sum(1+(j % 2) for j in range(5)
                                     if not (x >> (j+1)) & 1) for x in states])
    total = free_weight.sum()
    conditional = np.stack([free_weight*(label == t) for t in (0, 1)])
    assert np.all(conditional.sum(axis=1)*2 == total)
    pair = free_weight[:, None]*free_weight[None, :]
    pair *= (7+31*(label[:, None] == label[None, :]))
    pair *= (5+4*(tail[:, None] == tail[None, :]))
    num = int(pair.sum())
    p = ring.T @ pair @ ring / num
    pi = np.bincount(label[:, None].__xor__(label).ravel(),
                     weights=pair.ravel(), minlength=2)/num
    cond = 2*(conditional @ ring)/total
    locked = sum(pi[i ^ j]*np.outer(cond[i], cond[j])/2 for i, j in product((0, 1), repeat=2))
    marginal = free_weight @ ring / total
    free = np.outer(marginal, marginal)
    flip = np.arange(4) ^ 1
    close((locked+locked[:, flip])/2, free)
    sym = (p+p[:, flip])/2
    tv = lambda a, b: np.sum(abs(a-b))/2
    err, err0, mismatch = tv(p, locked), tv(sym, free), tv(p, free)
    assert err0 <= err+1.e-13 and mismatch > 0.15
    assert np.allclose(p, p[flip][:, flip])

    def paired(x, burn):
        # The first binary coordinate plays the role of the common header.
        z = np.arange(4) % 2
        blocks = [x[z == b] for b in range(2)]
        return np.stack([np.outer(u, u)*t/(u.sum()**2) for u, t in zip(blocks, burn)])

    zp = p.reshape(2, 2, 4).sum(axis=(0, 2))
    zl = locked.reshape(2, 2, 4).sum(axis=(0, 2))
    assert tv(paired(p, zp), paired(locked, zl)) <= 3*err+1.e-13
    assert tv(paired(p, zp), paired(locked, zp)) <= 4*err+1.e-13
    print('two-ribbon sign table / variation for one bit, symmetrized, dropped',
          64*64, *(f'{x:.5g}' for x in (err, err0, mismatch)))


def peierls_check():
    rng = np.random.default_rng(21605)
    count = 0
    for n in range(1, 19):
        beta = rng.uniform(1., 12., 600)
        u = rng.uniform(-n, n, len(beta))
        lhs = np.minimum(1., np.exp(-2*beta*u))
        rhs = np.exp(-beta*n/2)*np.exp(beta*(n-u)/2)
        assert np.all(lhs <= rhs*(1+1.e-11))
        assert np.all(rhs[u < 0] >= 1)
        count += len(beta)
    tested = 0
    for n in [3, 4, 6, 7, 10]:
        a = np.arange(1 << n)
        for l in range(1, n+1):
            wt = .033
            direct = sum(wt**int(s).bit_count() for s in a[1:]
                         if min(k.bit_count() for k in components(int(s), n)) >= l)
            singles = sum((n-m+1)*wt**m for m in range(l, n+1))
            assert direct <= np.expm1(singles) + 1.e-15
            tested += 1
    for power in [200., 300., 500., 1000., 10000.]:
        for beta in [np.sqrt(power)*12, .5*power, power, 2.*power]:
            logq = math.log(800)+.75*math.log(2)-beta/4
            assert logq <= -beta/8
            r = max(2, math.ceil(8*16*power/beta))
            assert r*logq <= -16*power+1.e-9
    print('energy inequalities / polymer families / asymptotic scales', count, tested, 20)


def positive_table():
    """Actual DH20 sampling, no change to the matching law after averaging A."""
    rng = np.random.default_rng(21601)
    rows = cells = 0
    err = peak = loss = maxrow = 0.
    kernel_count = 0
    for ng, nv, ne in product((2, 3, 5, 7), (2, 4, 6, 8), (2, 6)):
        v, e = np.arange(nv) ^ 1, np.arange(ne) ^ 1
        for _ in range(16):
            a = np.exp(rng.uniform(-6., 6., (ng, nv)))
            b = np.exp(rng.uniform(-6., 6., (nv, ne)))
            b = (b+b[v][:, e])/2
            a /= np.linalg.norm(a @ b)
            h = b @ b.T
            close(h, h[v][:, v])
            p = a*(a @ h)
            pg, pv = p.sum(axis=1), p.sum(axis=0)
            q = p/pg[:, None]
            c = a/np.sqrt(pg[:, None])
            cp = (c+c[:, v])/2
            d, dp = c @ b, cp @ b
            close((d*d).sum(axis=1), 1.)
            close(dp, (d+d[:, e])/2)
            assert (dp*dp).sum(axis=1).max() <= 1+1.e-11
            r, s = d @ b.T, dp @ b.T
            qm = .5*(q+q[:, v])
            merged_a = cp*np.sqrt(pg[:, None])
            vm = pg @ qm
            jm = qm/vm
            for row in range(ng):
                score = qm[row]/(cp[row]*np.sqrt(vm))
                op = (merged_a*score) @ (merged_a*score).T
                eig = np.linalg.eigvalsh(op)[-1]
                maxrow = max(maxrow, eig)
                assert eig <= 4+1.e-11
            for cutoff in (.5, 1., 2., 4.):
                chosen = jm > cutoff
                tb = (pg[:, None]*qm*chosen/merged_a) @ merged_a.T
                assert np.sum(tb*tb) <= 4*np.sum(pg[:, None]*qm*chosen/jm)+1.e-11
                assert np.sum(tb*tb) <= 4/cutoff+1.e-11
                for length in (2, 3, 4):
                    assert np.trace(np.linalg.matrix_power(tb, length)) <= (2/np.sqrt(cutoff))**length+1.e-10
                kernel_count += 1
            h0 = np.sqrt(qm) @ np.sqrt(qm).T
            h1 = np.sqrt(q) @ np.sqrt(q).T
            rho = (qm/np.sqrt(cp)) @ np.sqrt(cp).T
            close(rho, (q/np.sqrt(cp)) @ np.sqrt(cp).T)
            assert np.max((s**2) @ (cp**2/qm).T) <= 1+1.e-11
            assert np.max(rho**2/h0) <= 2+1.e-11
            assert np.max(h0-h1-np.sqrt(q) @ np.sqrt(q[:, v]).T) <= 1.e-11
            ratio = (q/cp) @ cp.T
            assert ratio.max() < 2+1.e-12
            assert (((r*r) @ (cp/s).T) <= 1.+1.e-12).all()
            close((q*cp/c).sum(axis=1), np.sum(d*dp, axis=1))
            j = q/pv
            alpha = (cp*s)/pv
            factor = q[:, None, :]*np.sqrt(j[:, None, :])*cp[None, :, :]/cp[:, None, :]
            lhs = factor**2
            rhs = (q[:, None, :]*alpha[None, :, :])*(4*cp/s)[None, :, :]*r[:, None, :]**2
            assert np.max(lhs/rhs) <= 1+1.e-11
            assert np.sum(np.outer(pg, pg)*factor.sum(axis=-1)) <= 2+1.e-10
            real = p[:, :, None, None]*p[None, None, :, :]

            def swapped(m):
                return (m[:, None, None, :]*m.T[None, :, :, None]
                        /(m[:, :, None, None]*m[None, None, :, :]))

            cross, cen = swapped(c), swapped(cp)
            close(cen, cen[:, v, :, :][:, :, :, v])
            power = np.sqrt(j)[:, :, None, None]
            assert np.sum(real*power*cross) <= 1+1.e-11
            upper = np.sum(real*power*cen)
            peak = max(peak, upper)
            assert upper <= 4+1.e-11 and np.sum(real*cen) <= 4+1.e-11
            affinity = np.sum(p/np.sqrt(j))
            first = np.sum(real*np.minimum(1, np.sqrt(cross)))
            accept = np.sum(real*np.minimum(1, cross))
            merged = np.sum(real*np.minimum(1, np.sqrt(cen)))
            phi2 = pg @ h1 @ pg
            close(pg @ (rho*rho.T) @ pg, np.sum(real*np.sqrt(cen)))
            assert merged <= 4*phi2+1.e-11
            assert merged**4/512 <= phi2**4/2+1.e-11
            assert phi2**4/2 <= accept+1.e-11
            assert phi2 <= affinity+1.e-11
            assert merged**2 <= 4*affinity+1.e-11
            assert merged**16/2**17 <= affinity**8/2+1.e-11
            assert affinity**8/2 <= accept+1.e-11 and first**2 <= 4*merged+1.e-11
            hidden = (p+p[:, v])/2
            lifted = hidden[:, :, None, None]*hidden[None, None, :, :]
            err = max(err, abs(np.sum((real-lifted)*np.minimum(1, np.sqrt(cen)))))
            # Posterior reweighting of simultaneous flips on the two arms.
            joint = a[:, :, None]*a[:, None, :]*h[None, :, :]
            alt = joint[:, v][:, :, v]
            orient = a[:, :, None]*a[:, None, :]
            frac = orient/(orient+orient[:, v][:, :, v])
            close((joint+alt)*frac, joint)
            share = p/hidden
            ent = np.sum(p*np.log(share))
            assert -1.e-11 <= ent <= math.log(2)+1.e-11
            loss = max(loss, ent)
            rows += 1
            cells += real.size
    assert err < 1.e-11
    print('all-row projected operator maximum / marked tables', f'{maxrow:.5g}', kernel_count)
    print('reflected tables / ordered pairs / orbit residual / maximum moment and bit cost',
          rows, cells, f'{err:.3g}', f'{peak:.5f}', f'{loss:.5f}')


def failure():
    """An exact positive reflected table where the return fails to commute."""
    for n in [9, 16, 64, 1024, 10**6]:
        eta = Fraction(1, n**4)
        good, other, neg, rest = 1, eta, 1, 2-eta
        # B has one column per index.  Its plus rows equal delta+eta,
        # all minus rows equal eta.
        a_sum = 2*n
        col0, col1 = good+eta*a_sum, other+eta*a_sum
        z = col0**2+(n-1)*col1**2
        r = eta*(col0+(n-1)*col1)
        q = good*(col0+r)/z
        w = other*(col1+r)/z
        assert q+(n-1)*w+(neg+(n-1)*rest)*r/z == 1
        h = n*q/(q+(n-1)*w)
        assert h > n-1 and q > Fraction(99, 100)
        assert (neg+good) == (rest+other)
        if n >= 64:
            assert q*q*h > 16
    print('noncommuting positive return: exact growing families', 5)


def six_signs():
    """Every prescription of five face signs is attained in one cube."""
    base = (0, 0, 0)
    shape = (0, 0, 4)
    pts = sorted(product(range(2), repeat=3))
    edges = [(x, (j,)) for x in pts for j in range(3) if x[j] == 0]
    idx = {x: 1 << i for i, x in enumerate(edges)}
    faces = [(x, pair) for pair in combinations(range(3), 2) for x in pts
             if all(x[j] == 0 for j in pair)]
    incidence = [xor_all(idx[e] for e in boundary(p, shape)) for p in faces]
    assert xor_all(incidence) == 0
    for j in range(6):
        assert gf_rank(incidence[:j]+incidence[j+1:]) == 5
    bends = [incidence[i] ^ incidence[j] for i, j in combinations(range(6), 2)
             if incidence[i] & incidence[j]]
    assert len(bends) == 12 and all(x.bit_count() == 6 for x in bends)
    flips = 0
    for sigma in range(4096):
        flip = [(x & sigma).bit_count() % 2 for x in incidence]
        assert sum(flip) % 2 == 0
        for i, j in combinations(range(6), 2):
            if incidence[i] & incidence[j]:
                assert (flip[i] ^ flip[j]) == ((incidence[i] ^ incidence[j]) & sigma).bit_count() % 2
                flips += 1
    stars = [tuple(sorted((i, j))) for i, j in combinations((-3, -2, -1, 1, 2, 3), 2)
             if abs(i) != abs(j)]
    pairs = [(i, j) for i, j in combinations(range(12), 2)
             if set(stars[i]) & set(stars[j])
             and len({abs(x) for x in stars[i] + stars[j]}) == 3]
    assert len(pairs) == 24
    graph = []
    for i, j in pairs:
        row = []
        for mask in range(4096):
            row.append(1-2*(((mask >> i) ^ (mask >> j)) & 1))
        graph.append(row)
    graph = np.asarray(graph)
    assert np.array_equal(graph @ graph.T, 4096*np.eye(24))
    assert len({i for i, j in pairs} | {j for i, j in pairs}) == 12
    assert base == pts[0]
    print('absolute six-loop sign corrections / independent star characters', flips, len(graph))


def concentrated_sign(a):
    return a*np.sign(a[..., :1])


def xyz_frame(q):
    f = unit(q[:, 0, 1:])
    g = q[:, 1, 1:]
    g = unit(g-(f*g).sum(axis=1, keepdims=True)*f)
    return np.stack([f, g, np.cross(f, g)], axis=2)


def rotation(x):
    axes = np.eye(4)[1:]
    r = mul(mul(x[..., None, :], axes), inv(x)[..., None, :])[..., 1:]
    return np.swapaxes(r, -1, -2)


def triangular(q):
    # Derive all entries from absolute fundamental traces.
    a, b = q[:, 0, 0], q[:, 1, 0]
    p = mul(q[:, 0], q[:, 1])[:, 0]
    m = mul(q[:, 0], inv(q[:, 1]))[:, 0]
    dot = (m*m-p*p)/(4*a*b)
    u = np.sqrt(1-a*a)
    v = dot/u
    w = np.sqrt(1-b*b-v*v)
    out = np.zeros((len(u), 3, 3))
    out[:, 0, 0] = u
    out[:, 1, 0], out[:, 1, 1] = v, w
    out[:, 2, 0], out[:, 2, 1], out[:, 2, 2] = a*v+b*u, a*w, u*w
    return out, np.stack([a, b, a*b-dot], axis=1)


def nearest(x):
    f, _, g = np.linalg.svd(x)
    r = f @ g
    assert np.all(np.linalg.det(r) > 0)
    return r


def chart_test():
    rng = np.random.default_rng(21606)
    n = 3072
    x, y = concentrated_sign(unit(rng.normal(size=(2, n, 2, 4))))
    a = unit(rng.normal(size=(n, 4)))
    target = np.swapaxes(xyz_frame(x), 1, 2) @ rotation(a) @ xyz_frame(y)
    u, z = triangular(x)
    v, w = triangular(y)
    x3 = np.concatenate((x, mul(x[:, 0], x[:, 1])[:, None, :]), axis=1)
    y2 = mul(mul(a[:, None], y), inv(a)[:, None])
    p = mul(x3[:, :, None], y2[:, None])[:, :, :, 0]
    m = mul(x3[:, :, None], inv(y2[:, None]))[:, :, :, 0]
    dots = (m**2-p**2)/(4*z[:, :, None]*w[:, None, :2])
    rot = np.linalg.solve(u, dots) @ np.linalg.inv(np.swapaxes(v[:, :2, :2], 1, 2))
    r = np.stack([rot[:, :, 0], rot[:, :, 1],
                  np.cross(rot[:, :, 0], rot[:, :, 1])], axis=-1)
    err = np.max(abs(target-r))
    assert err < 2.e-8, err
    g, h = unit(rng.normal(size=(2, n, 4)))
    x1 = mul(mul(g[:, None], x), inv(g)[:, None])
    y1 = mul(mul(h[:, None], y), inv(h)[:, None])
    a1 = mul(mul(g, a), inv(h))
    for u in (x1, y1, a1):
        u *= rng.choice([-1., 1.], size=u.shape[:-1]+(1,))
    x1, y1 = map(concentrated_sign, (x1, y1))
    tx = np.swapaxes(xyz_frame(x1), 1, 2) @ rotation(a1) @ xyz_frame(y1)
    close(target, tx)
    trials = 0
    for n in [4, 16, 32, 64, 100]:
        base = rotation(unit(rng.normal(size=(n, 4))))
        frames = rotation(unit(rng.normal(size=(n+1, 4))))
        chart = np.swapaxes(frames[:-1], 1, 2) @ base @ frames[1:]
        for eta in [2.e-3, 2.e-5, 2.e-7]:
            report = nearest(np.round(chart/eta)*eta)
            now = frames[0]
            for j, e in enumerate(base):
                now = e.T @ now @ report[j]
                assert np.linalg.norm(now-frames[j+1]) <= 4*(j+1)*eta
                trials += 1
    print('local projective charts / absolute error / propagated rotations', len(a),
          f'{err:.3g}', trials)


def force_test():
    """Mixed derivative from a single conditional source, including the hidden sign."""
    rng = np.random.default_rng(21609)
    count = 0
    error = 0.
    spread = 0.
    for _ in range(160):
        size = 12
        data = unit(rng.normal(size=(3, size, 4)))
        g1, v1, v2 = data
        g, v = unit(rng.normal(size=(2, 4)))
        e1, e2 = unit(rng.normal(size=(2, 3)))
        dg = mul(np.r_[0., e1], g)
        dv = mul(np.r_[0., e2], v)
        w = rng.uniform(-2., 2., size)
        b = rng.uniform(.3, 4.)
        sig = np.array([-1., 1.])[:, None]
        vx = v1[None]+sig[:, :, None]*v2[None]

        def score(t, s):
            a = g*np.cos(t) + dg*np.sin(t)
            u = v*np.cos(s) + dv*np.sin(s)
            return w + b*(g1 @ a + vx @ u)

        def cov(p, x, y):
            return np.sum(p*x*y) - np.sum(p*x)*np.sum(p*y)

        q = np.exp(score(0., 0.))
        q /= q.sum()
        f, ff = b*(g1 @ dg), b*(vx @ dv)
        raw = cov(q, f, ff)
        marg = q.sum(axis=0)
        act = b*(v1 @ dv + np.tanh(b*(v2 @ v))*(v2 @ dv))
        close(raw, cov(marg, f, act))
        arm = q.sum(axis=1)
        conditional = q/arm[:, None]
        inner = sum(arm[i]*cov(conditional[i], f, ff[i]) for i in (0, 1))
        adjustment = cov(arm, conditional @ f, (conditional*ff).sum(axis=1))
        spread = max(spread, abs(adjustment))
        close(raw, inner+adjustment)
        # Tensor quadrature on a pair of complex circles.
        eps = .016
        roots = np.exp(2j*np.pi*np.arange(12)/12)
        t, s = np.meshgrid(eps*roots, eps*roots)
        gt = np.cos(t[..., None])*g+np.sin(t[..., None])*dg
        vs = np.cos(s[..., None])*v+np.sin(s[..., None])*dv
        un = np.exp(w+b*((gt @ g1.T)[..., None, :]
                         + np.einsum('ijk,abk->abij', vx, vs)))
        mixed = np.mean(np.log(un.sum(axis=(-1, -2)))/(t*s))
        error = max(error, abs(mixed-raw))
        assert abs(mixed-raw) < 1.e-9
        count += t.size
    assert spread > .1
    print('mixed force quadrature / discrepancy / nonzero hidden-bit contribution',
          count, f'{error:.3g}', f'{spread:.4g}')


def projections():
    rng = np.random.default_rng(21612)
    err = 0.
    for _ in range(96):
        x, y = (rng.normal(size=(6, k)) for k in (4, 7))
        u, v = (rng.normal(size=(6, k)) for k in (4, 7))
        source = rng.uniform(size=(6, 1, 1))
        a = rng.uniform(size=(6, 4, 1))
        b = rng.uniform(size=(6, 1, 7))
        mass = a*b*source
        mass /= mass.sum()
        xx, yy = x[:, :, None], y[:, None, :]
        ux = u[:, :, None]
        vy = v[:, None, :]

        def residual(f, axis):
            return f-(mass*f).sum(axis=axis, keepdims=True)/mass.sum(axis=axis, keepdims=True)

        def cov(f, g):
            return (mass*f*g).sum()-(mass*f).sum()*(mass*g).sum()

        c = cov(xx, yy)
        d = cov(xx+residual(ux, 1), yy+residual(vy, 2))
        left = xx-residual(xx, 1)
        right = yy-residual(yy, 2)
        e = cov(left, right)
        err = max(err, abs(c-d), abs(c-e))
        assert c*c <= cov(left, left)*cov(right, right)+1.e-12
    assert err < 1.e-12
    print('disjoint conditional projections / discrepancy', 96, f'{err:.3g}')



def axial_patch():
    """Independent NI18 construction on compactly supported four-dimensional forms."""
    rng = np.random.default_rng(21618)
    shape = (9,)*4
    def diff(u, j):
        nxt = np.roll(u, -1, axis=j)
        edge = [slice(None)]*u.ndim
        edge[j] = -1
        nxt[tuple(edge)] = 0
        return nxt ^ u

    def primitive(u):
        out = np.zeros_like(u)
        out[1:] = np.bitwise_xor.accumulate(u[:-1], axis=0)
        return out

    def faces(e):
        return {(i, j): diff(e[j], i) ^ diff(e[i], j)
                for i, j in combinations(range(4), 2)}

    def boundary_zero(u):
        for j in range(4):
            assert not np.take(u, [0, 8], axis=j).any()

    total = tail = public = 0
    for _ in range(96):
        x = np.zeros((4,)+shape, dtype=np.int64)
        x[:, 2:7, 2:7, 2:7, 2:7] = rng.integers(2, size=(4,)+(5,)*4)
        x[1:, 4, :3] = 0
        x[1:, 4, 6:] = 0
        f = faces(x)
        m = np.zeros_like(x)
        for j in range(1, 4):
            m[j] = primitive(f[0, j])
        tail += int(m[1:, -1].sum())
        phi = primitive(m[1, -1])
        for j in range(1, 4):
            assert np.array_equal(diff(phi, j-1), m[j, -1])
        correction = np.zeros(shape, dtype=np.int64)
        correction[-1] = phi
        for j in range(4):
            m[j] ^= diff(correction, j)
        # At the last row only, finite forward differences used a zero ghost value.
        m[0, -1] ^= phi
        initial = faces(m)
        assert all(np.array_equal(a, initial[p]) for p, a in f.items())
        # The x edge leaving x=2 does not belong to the public strip.
        public += int(m[1, 4, :2].sum()+m[2:, 4, :3].sum()+m[1:, 4, 6:].sum())
        g = np.zeros(shape, dtype=np.int64)
        g[4, :3] = primitive(m[1, 4])[:3]
        g[4, 6:] = np.bitwise_xor.accumulate(m[1, 4, ::-1], axis=0)[::-1][6:]
        for j in range(4):
            m[j] ^= diff(g, j)
            boundary_zero(m[j])
        assert not m[1, 4, :2].any() and not m[2:, 4, :3].any()
        assert not m[1:, 4, 6:].any()
        df = faces(m)
        assert all(np.array_equal(a, df[p]) for p, a in f.items())
        total += sum(int(a.sum()) for a in f.values())
    print('compact axial fills / occupied faces / initial tails / public errors repaired',
          96, total, tail, public)


def odd_layer():
    """Count every affected face on a full box and integrate the single flip."""
    rng = np.random.default_rng(21636)
    trials = affected = total = 0
    worst = 0.
    for h, w, ny, nz in [(3, 6, 3, 3), (5, 8, 3, 4), (9, 13, 5, 4)]:
        shape = (h+1, w+1, ny, nz)
        links = unit(rng.normal(size=shape+(4, 4)))
        def terms(u):
            out = {}
            for i, j in combinations(range(4), 2):
                choices = [slice(None)]*4
                for a in (i, j):
                    if a < 2:
                        choices[a] = slice(None, -1)
                x, y = u[..., i, :], u[..., j, :]
                p = mul(mul(x, np.roll(y, -1, axis=i)),
                        inv(mul(y, np.roll(x, -1, axis=j))))
                out[i, j] = p[tuple(choices)][..., 0]
            return out

        base = terms(links)
        for j in range(1, w-1):
            flipped = links.copy()
            flipped[h, j, :, :, 1] *= -1.
            reverse = terms(flipped)
            for key, p in base.items():
                mask = np.zeros_like(p, dtype=bool)
                if key == (0, 1):
                    mask[h-1, j] = True
                assert np.array_equal(reverse[key], np.where(mask, -p, p))
                total += p.size
            y = base[0, 1][h-1, j].sum()
            f, g = (sum(v.sum() for v in data.values()) for data in (base, reverse))
            for beta in [.3, 1., 12.]:
                merged = np.logaddexp(beta*f, beta*g)-math.log(2)
                actual = beta*(f-y)+np.log(np.cosh(beta*y))
                worst = max(worst, abs(actual-merged))
            trials += 1
            affected += ny*nz
    assert worst < 1.e-10
    print('single center layer, boxes with step varied / odd faces / all faces / residual',
          trials, affected, total, f'{worst:.3g}')


def nested_projection():
    rng = np.random.default_rng(21645)
    err = 0.
    count = 0
    for _ in range(96):
        ng = int(rng.integers(2, 6))
        a, b = np.eye(ng), np.eye(ng)
        for j in range(12):
            m = 2*int(rng.integers(1, 6))
            k = rng.uniform(.1, 1., size=(ng, m))/m
            if j:
                k = .5*(k+k[np.arange(ng) ^ 1][:, np.arange(m) ^ 1])
            projected = .5*(k+k[:, np.arange(m) ^ 1])
            a, b = a @ k, b @ projected
            expected = .5*(a+a[:, np.arange(m) ^ 1])
            err = max(err, np.max(abs(expected-b)))
            close(b, expected)
            ng = m
            count += 1
    print('projected refinements / discrepancy', count, f'{err:.3g}')


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    gf_geometry()
    axial_patch()
    masks()
    finite_involution()
    sign_pair_sampler()
    peierls_check()
    positive_table()
    failure()
    six_signs()
    chart_test()
    odd_layer()
    force_test()
    projections()
    nested_projection()
    if sys.argv[1:]:
        lean()


if __name__ == '__main__':
    main()
