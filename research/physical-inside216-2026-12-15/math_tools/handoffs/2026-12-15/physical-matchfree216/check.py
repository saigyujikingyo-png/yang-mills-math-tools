"""EM216. Independent finite Gaussian checks. Local matrices only, no cache writes."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, product
from math import log, pi, sqrt
from pathlib import Path
import os
import re
import subprocess
import warnings

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
warnings.simplefilter("error")
import numpy as np
import scipy.sparse as sp
from scipy.linalg import null_space
from scipy.sparse.linalg import splu
from scipy.special import roots_legendre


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
    assert len(set(names)) == len(names) == 132
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
         str(here / "Audit.lean")], text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))))
    print(proc.stdout, end="")
    proc.check_returncode()
    report = re.findall(r"'MatchFree216\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    report += [(a, "") for a in re.findall(
        r"'MatchFree216\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(a for a, _ in report) == sorted(names)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, s in report)
    print("Lean theorems checked by name and axiom set", len(names))


def close(a, b, tol=3.e-9):
    err = np.max(np.abs(np.asarray(a)-b), initial=0.)
    assert np.allclose(a, b, rtol=tol, atol=tol), (np.shape(a), err, tol)
    return float(err)


def exact():
    count = 0
    for i in range(1, 42):
        for j in range(i+1):
            u = F(i, i+j)
            assert F(1, 2) <= u <= 1
            assert F(3, 4) <= 2*u-u*u <= 1
            assert F(8, 9) <= F(8, 3)*u*(1-F(2, 3)*u) <= 1
            assert (1+2*u)**2/(3*(1+2*u*u)) >= F(8, 9)
            count += 1
    # Lattice resolvents in the exact parameter z=exp(alpha).
    for n, i, j in product(range(3, 16), range(1, 11), range(1, 7)):
        z = 1+F(i, j)
        mass = z+1/z-2
        def sine(k):
            return z**k-z**(-k)
        d = [sine(n-s)/sine(n) for s in range(n+1)]
        assert d[0] == 1 and d[n] == 0
        a = [z**(n+1-s)+z**(s-n) for s in range(n+2)]
        q = [x/(a[0]-a[1]) for x in a]
        assert q[n] == q[n+1] and q[0]-q[1] == 1
        for arr in (d, q):
            for s in range(1, len(arr)-1):
                assert (2+mass)*arr[s] == arr[s-1]+arr[s+1]
                count += 1
    # Strictly positive reflection tables in EM36; use logs in units log(n).
    for n in range(2, 11):
        den = n*(n*n+n-1)
        total = loss = signed = match = F(0)
        for g, v, h, w in product(range(n), repeat=4):
            p = F(n**(2*((g == v)+(h == w))), den**2)
            delta = 2*((g == v)+(h == w)-(g == w)-(h == v))
            total += p
            loss += p*abs(delta)
            signed += p*delta
            match += p*min(F(1), F(n)**(-delta//2))
            count += 1
        assert total == 1 and signed == 4*(F(n*n, n*n+n-1)-F(1, n))
        assert signed <= loss <= 4*F(n-1, n) and 0 < match <= 1
    print("exact scalar, chain and reflection checks", count)


def half_logdet(a):
    s, d = np.linalg.slogdet(a)
    assert s > 0
    return .5*d


def symmetric(a):
    return (a+a.T)/2


def transform_spectrum(cov, kernel):
    """Delta = sum lambda_j Z_j^2 for two independent copies."""
    g, v = kernel.shape
    assert cov.shape == (g+v, g+v)
    ev, rot = np.linalg.eigh(symmetric(cov))
    assert ev[0] >= -1.e-8
    root = rot*np.sqrt(np.maximum(ev, 0))
    q = root[:g].T@kernel@root[g:]
    return np.linalg.eigvalsh(q+q.T)


def capped(eig, s=.5, colors=1, order=320):
    # exp(-a*x-a*abs(x)), Fourier inversion of exp(-a*abs(x)).
    a = s/2
    assert np.min(1+2*a*eig) > 0
    pts, wt = roots_legendre(order)
    z = a*(1.+1j*np.tan(pi*(1.+pts)/4))
    cols = np.log(1.+2*z[:, None]*eig)
    return .5*(wt@np.exp(-colors*.5*cols.sum(axis=1)).real)


def verify_pair(cov, real_kernel):
    """Identify the true two-arm regression, independently invert the full law."""
    g, v = real_kernel.shape
    assert cov.shape == (g+2*v, g+2*v)
    cov = symmetric(cov)
    gv, vv = cov[:g, g:g+v], cov[g:g+v, g:g+v]
    err = [close(gv, cov[:g, g+v:]), close(vv, cov[g+v:, g+v:])]
    err.append(close(-np.linalg.inv(cov)[:g, g:g+v], real_kernel, 2.e-8))
    root_g = np.linalg.cholesky(cov[:g, :g])
    aa = np.linalg.solve(root_g, gv).T
    root_v = np.linalg.cholesky(symmetric(vv-aa@aa.T))
    H = np.linalg.solve(root_v, aa)
    cc = cov[g:g+v, g+v:]-aa@aa.T
    C = np.linalg.solve(root_v, np.linalg.solve(root_v, cc).T)
    err.append(close(C, C.T))
    cs = np.linalg.eigvalsh(C)
    assert cs.min() > -2.e-8 and cs.max() < 1.
    U = np.linalg.inv(np.eye(v)+C)
    err.append(close(H.T@U, root_g.T@real_kernel@root_v, 2.e-8))
    info = half_logdet(np.eye(g)+H.T@H)
    pair = cov[:g+v, :g+v]
    err.append(close(info, half_logdet(cov[:g, :g])+half_logdet(vv)-half_logdet(pair)))
    eig = transform_spectrum(pair, real_kernel)
    err.append(close(eig.sum(), 2*np.trace(H.T@U@H)))
    for s in (.25, .5, 2/3, 1.):
        d = 1+2*s*eig
        assert d.min() > 0.
        v1 = .5*np.log(d).sum()
        v2 = half_logdet(np.eye(g)+4*s*H.T@U@(np.eye(v)-s*U)@H)
        err.append(close(v1, v2, 1e-8))
        assert v1 <= info+1.e-8 and v1 >= min(2*s*(1-s/2), 4*s*(1-s))*info-1.e-8
    return max(err), info, eig


def gaussian():
    rng = np.random.default_rng(216)
    err = []
    for g, v in product(range(1, 8), range(1, 11)):
        H = rng.normal(size=(v, g))/sqrt(v)
        Q, _ = np.linalg.qr(rng.normal(size=(v, v)))
        C = Q@np.diag(rng.uniform(.01, .99, size=v))@Q.T
        U = np.linalg.inv(np.eye(v)+C)
        a = H@H.T
        cov = np.block([[np.eye(g), H.T, H.T],
                        [H, a+np.eye(v), a+C], [H, a+C, a+np.eye(v)]])
        e, info, eig = verify_pair(cov, H.T@U)
        err.append(e)
        half, one = capped(eig), capped(eig, 1.)
        assert .5*np.exp(-info) <= half <= np.exp(-.75*info)
        assert .08*np.exp(-info)/(1+sqrt(2*info)) <= one <= np.exp(-8*info/9)
        assert one <= half
    # U=1, one scalar, E min(1,e^{-Delta}) = 2 atan(1/H)/pi.
    check = []
    for signal in (.02, .1, .25, 1., 2., 10., 100.):
        eig = np.linalg.eigvalsh([[2*signal**2, signal], [signal, 0.]])
        check.append(close(capped(eig, 1.), 2*np.arctan(1./signal)/pi, 3e-11))
    print("Gaussian pairs", len(err), "max matrix error %.3g, cap integral %.3g" %
          (max(err), max(check)))


def kernels(n, h, ell, r, mass, cutoff=None, pole=False):
    """Columns top, left up, right down (increasing height index on both walls).
    P has no corner columns. Q uses both upper corner faces twice.
    This constructs the separated expansion with matching at the corners.
    """
    if cutoff is None:
        cutoff = max(n, h)
    a = np.arange(ell+1, r)
    b = np.arange(ell+1, r+1)
    P = np.zeros((len(a), n-1+2*(h-1)))
    Q = np.zeros((len(b), n+2*h))
    if mass == 0:
        assert not pole
    for length in [n, h] if n != h else [n]:
        for s in range(min(length, cutoff+1)):
            th = s*pi/length
            alpha = 2*np.arcsinh(.5*sqrt(mass+4*np.sin(.5*th)**2))
            sn = np.sin(th*np.arange(1, length))
            cs = np.cos(th*(np.arange(1, length+1)-.5))
            def rq(L, i):
                return np.cosh((L+.5-i)*alpha)/(2*np.sinh(.5*alpha)*np.sinh(L*alpha))
            if length == n:
                if s:
                    P[:, :n-1] += (2/n*np.sinh(alpha)/np.sinh(h*alpha) *
                                   np.outer(sn[a-1], sn))
                if mass:
                    scale = (2-(s == 0))/n*rq(h, h)
                    if s == 0 and pole:
                        scale = sum(2/n/h*np.cos(j*pi/(2*h))**2*(-1)**j/
                                    (mass+4*np.sin(j*pi/(2*h))**2) for j in range(1, h))
                    vec = np.r_[cs, np.full(h, cs[0]), np.full(h, cs[-1])]
                    Q += scale*np.outer(cs[b-1], vec)
            if length == h and s:
                for side, (i, j) in enumerate(((a, b), (n-a, n+1-b))):
                    off = n-1+side*(h-1)
                    P[:, off:off+h-1] += np.outer(np.sinh((n-i)*alpha), sn)*(
                        2/h*np.sin(th)/np.sinh(n*alpha))
                    if mass:
                        off = n+side*h
                        Q[:, off:off+h] += (2/h*cs[0]*np.outer(rq(n, j), cs-cs[-1]))
    close(Q[:, 0], Q[:, n+h-1])
    close(Q[:, n-1], Q[:, -1])
    return P, Q


def direct_rect(n, h, ell, r, mass):
    def chain(L, neu):
        a = 2*np.eye(L)-np.eye(L, k=1)-np.eye(L, k=-1)
        if neu:
            a[0, 0] -= 1
            a[-1, -1] -= 1
        return a
    matrices = []
    for neu in (False, True):
        x, y = n-1+int(neu), h-1+int(neu)
        lap = np.kron(np.eye(y), chain(x, neu))+np.kron(chain(y, neu), np.eye(x))
        q = np.linalg.inv(lap+mass*np.eye(x*y))
        ids = np.arange(x*y).reshape(y, x)
        b = np.r_[ids[-1], ids[:, 0], ids[:, -1]]
        matrices.append(q[np.ix_(ids[0, ell:r-1+int(neu)], b)])
    return matrices


def rectangle():
    err = []
    for n, h in [(4, 3), (6, 6), (9, 5), (11, 7), (14, 12)]:
        ell, r = n//4, n-n//4
        for m in (.0003, .015, .1, .7, 1., 7.):
            p, q = direct_rect(n, h, ell, r, m)
            a, b = kernels(n, h, ell, r, m)
            x, y = kernels(n, h, ell, r, m, pole=True)
            err.extend([close(p, a), close(q, b), close(p, x),
                        close(b-1/(m*n*h), y)])
            for s in range(max(n, h)+1):
                kernels(n, h, ell, r, m, s)
    print("rectangles incl. retained corner values", len(err)//4, "max error %.3g" % max(err))


class Lattice:
    """Full periodic four-complex. Every plaquette and every time edge is present."""
    def __init__(self, dims, n, h, ell, r):
        self.dims = dims
        self.n, self.h, self.ell, self.r = n, h, ell, r
        nt, nx, ly, lz = dims
        self.np = ly*lz
        cells = np.arange(np.prod(dims)).reshape(dims)
        self.size = cells.size*4
        self.edges = np.arange(self.size).reshape(dims+(4,))
        # Derive cochains by rolling the actual periodic site indices.
        def inc(parts, weights, width):
            x = np.stack(parts, axis=-1).reshape(-1, len(parts))
            return sp.csr_matrix((np.tile(np.array(weights, float), len(x)),
                                  (np.repeat(np.arange(len(x)), len(parts)), x.ravel())),
                                 shape=(len(x), width))
        ee = self.edges
        end = np.stack([np.roll(cells, -1, j) for j in range(4)], axis=-1)
        self.grad = inc([np.repeat(cells[..., None], 4, axis=-1), end], [-1, 1], cells.size)
        faces = []
        for i, j in combinations(range(4), 2):
            faces.append(inc([ee[..., i], np.roll(ee[..., j], -1, i),
                              np.roll(ee[..., i], -1, j), ee[..., j]],
                             [1, 1, -1, -1], self.size))
        self.curl = sp.vstack(faces, format="csr")
        assert (self.curl@self.grad).nnz == 0

        self.at = [(0, i) for i in range(ell+1, r)]
        self.bt = ([(h, i) for i in range(1, n)]+
                   [(j, x) for x in [0, n] for j in range(1, h)])
        self.ae = [(0, i, 1) for i in range(ell, r)]
        self.be = [(h, i, 1) for i in range(n)]+[(j, x, 0) for x in [0, n] for j in range(h)]
        def trans(points):
            return [(t, x, axis) for t, x in points for axis in (2, 3)]
        self.G = trans(self.at)
        self.Gplus = self.G+self.ae
        self.V = trans(self.bt+[(h, 0), (h, n)])+self.be
        self.W = [(-t-(axis == 0), x, axis) for t, x, axis in self.V]
        self.flip = np.repeat([1.-2*(axis == 0) for _, _, axis in self.V], self.np)
        self.Zminus = trans([(0, x) for x in range(n+1) if not ell < x < r])
        self.Zminus += [(0, x, 1) for x in range(n) if not ell <= x < r]
        self.Z = self.Zminus+self.ae
        self.outer = [(t, x, axis) for t in range(nt) for x in [-1, n+1]
                      for axis in (0, 2, 3)]
        box = [(j, i, axis) for j in range(h+1) for i in range(n+1)
               for axis in range(4) if j+(axis == 0) <= h and i+(axis == 1) <= n]
        private = sorted(set(box)-set(self.Gplus+self.Zminus+self.V))
        inner = self.ids(private)
        inside = self.curl.getnnz(axis=1) == self.curl[:, self.ids(box)].getnnz(axis=1)
        d = self.curl[inside]
        assert d.shape[0] == self.np*(n*h+2*(h*(n+1)+n*(h+1))+(n+1)*(h+1))
        intcol = d[:, inner].toarray()
        aa, bb = d[:, self.ids(self.Gplus)].toarray(), d[:, self.ids(self.V)].toarray()
        self.jab = aa.T@bb
        self.jia, self.jib = intcol.T@aa, intcol.T@bb
        self.val, self.rot = np.linalg.eigh(intcol.T@intcol)
        assert self.val[0] > -1.e-10 and (self.val < 1.e-9).sum() == (h-1)*(n-1)*self.np
        assert (self.curl[~inside][:, inner]).nnz == 0

    def ids(self, keys):
        return np.concatenate([self.edges[t, x+2, :, :, axis].ravel() for t, x, axis in keys])

    def direct_open(self, eps):
        idx = self.val > (1.e-9 if eps == 0 else -1.e-9)
        mat = self.rot[:, idx]
        return ((self.jia.T@mat)/(self.val[idx]+eps))@(mat.T@self.jib)-self.jab

    def mode_open(self, eps):
        """Build the bilinear form on all original active edges without gauge fixing."""
        n, h, size = self.n, self.h, self.np
        result = np.zeros_like(self.jab, dtype=complex)
        yz = self.dims[2:]
        address = np.indices(yz).reshape(2, -1).T
        for p in product(*(range(l) for l in yz)):
            freq = np.asarray(p)/np.array(yz)
            sym = np.exp(2j*pi*freq)-1
            phase = np.exp(-2j*pi*(address@freq))/sqrt(size)
            m = np.linalg.norm(sym)
            mu = sqrt(m*m+eps)
            pp, qq = kernels(n, h, self.ell, self.r, mu*mu)
            def block(keys, sites, edges):
                eye = np.eye(len(keys)*size, dtype=complex)
                rows = {key: phase@eye[i*size:(i+1)*size] for i, key in enumerate(keys)}
                zero = np.zeros(eye.shape[0], complex)
                def ay(t, x, axis):
                    return rows.get((t, x, axis), zero)
                def along(t, x):
                    return sum(np.conj(sym[j])*ay(t, x, 2+j) for j in range(2))/m
                if m:
                    slots = [np.stack([(sym[0]*ay(t, x, 3)-sym[1]*ay(t, x, 2))/m
                                       for t, x in sites])]
                    if eps:
                        slots.append(np.stack([sqrt(eps)/mu*along(t, x) for t, x in sites]))
                else:
                    slots = [np.stack([ay(t, x, j) for t, x in sites]) for j in (2, 3)]
                edge = []
                for t, x, j in edges:
                    val = (mu if mu else 1.)*ay(t, x, j)
                    if m:
                        val = val-m/mu*(along(t+(j == 0), x+(j == 1))-along(t, x))
                    edge.append(-val if j == 0 and x == n else val)
                return slots, np.stack(edge)
            aa, ax = block(self.Gplus, self.at, self.ae)
            bb, bx = block(self.V, self.bt, self.be)
            if not mu:
                qq = np.ones_like(qq)/(n*h)
            result += ax.conj().T@qq@bx
            for a, b in zip(aa, bb):
                result += a.conj().T@pp@b
        close(result.imag, 0.)
        return result.real

    def true_circle(self, eps, plus, outer):
        """Direct original-edge law. At zero mass kill only gauge orbits and two periods."""
        assert not (plus and eps == 0)
        g = self.Gplus if plus else self.G
        z = self.Zminus if plus else self.Z
        fix = self.ids(z+(self.outer if outer else []))
        full = self.ids(g+self.V+self.W)
        assert not set(fix) & set(full)
        free = np.setdiff1d(np.arange(self.size), fix)
        ask = np.searchsorted(free, full)
        assert np.all(free[ask] == full)
        d = self.curl[:, free]
        prec = d.T@d+eps*sp.eye(len(free))
        if not eps:
            assert not outer
            incident = np.unique(self.grad[fix].indices)
            undet = np.setdiff1d(np.arange(self.grad.shape[1]), incident)
            gr = self.grad[free][:, undet]
            close((d@gr).nnz, 0.)
            prec += gr@gr.T
            for axis in (0, 1):
                seams = (self.edges[-1, :, :, :, 0] if axis == 0 else self.edges[:, -1, :, :, 1])
                pos = np.searchsorted(free, seams.ravel())
                row = sp.csr_matrix((np.ones(len(pos)), (np.zeros(len(pos)), pos)),
                                    shape=(1, len(free)))
                assert (d@row.T).nnz == 0
                prec += row.T@row
        fac = splu(prec.tocsc())
        pair = []
        for todo in np.array_split(ask, 6):
            rhs = np.zeros((len(free), len(todo)))
            rhs[todo, np.arange(len(todo))] = 1.
            pair.append(fac.solve(rhs)[ask])
        signs = np.r_[np.ones(len(ask)-len(self.flip)), self.flip]
        cov = np.hstack(pair)*np.outer(signs, signs)
        close(cov, cov.T, 3.e-8)
        return symmetric(cov)

    def projected_v(self):
        # With fixed Z all vertices of G are already anchored via the road.
        known = np.unique(self.grad[self.ids(self.Z)].indices)
        g = self.grad[self.ids(self.V)]
        interior = np.setdiff1d(np.unique(g.indices), known)
        assert len(interior) == (self.n+2*self.h-1)*self.np
        return null_space(g[:, interior].toarray().T)


def four_dimensional():
    model = Lattice((10, 12, 3, 3), 5, 2, 1, 4)
    errs, ids, vals = [], [], []
    for eps in (0., .009):
        actual, via = model.direct_open(eps), model.mode_open(eps)
        errs.append(close(actual, via, 3.e-10))
        for plus, outer in ([(False, False)] if not eps else product((False, True), repeat=2)):
            n = len(model.ids(model.Gplus if plus else model.G))
            cov = model.true_circle(eps, plus, outer)
            ker = actual[:n]
            if not eps:
                proj = model.projected_v()
                change = sp.block_diag([np.eye(n), proj, proj]).toarray()
                cov = change.T@cov@change
                close(ker, ker@proj@proj.T)
                ker = ker@proj
            for neutral in ([False, True] if plus else [False]):
                a, b = cov, ker
                if neutral:
                    eta = np.zeros(n)
                    eta[-len(model.ids(model.ae)):] = 1/model.np
                    h = np.r_[eta, np.zeros(len(cov)-n)]
                    d = cov@h
                    a = cov-np.outer(d, d)/(d@h)
                    z = null_space(eta[None])
                    change = sp.block_diag([z, np.eye(len(cov)-n)]).toarray()
                    a, b = change.T@a@change, z.T@ker
                err, info, eig = verify_pair(a, b)
                ids.append(err)
                rate = capped(eig)
                assert .5*np.exp(-info) <= rate <= np.exp(-.75*info)
                vals.append(rate)
                print("4D", "quotient" if not eps else "local", "plus", int(plus),
                      "slices", int(outer), "fix eta", int(neutral),
                      "I %.7g mean %.7g rate %.7g" % (info, eig.sum(), rate))
    assert vals[4] > vals[3] and vals[6] > vals[5]
    print("4D independent open and full-law errors %.3g %.3g" % (max(errs), max(ids)))


def planar_cov(k, mass):
    """EM18 from the actual periodic complement, only K fixed."""
    n, h, ell = 3*k//2, 3*k//4, k//4
    r = n-ell
    side = 4*k
    vol = side*side
    addr = np.arange(vol).reshape(side, side)
    src = np.arange(vol)
    def diff(axis):
        dst = np.roll(addr, -1, axis).ravel()
        return sp.csr_matrix((np.ones(vol), (src, dst)), shape=(vol, vol))-sp.eye(vol)
    curl = sp.hstack([diff(0), -diff(1)], format="csr")
    rows = np.r_[addr[0, ell:r], addr[h, :n], vol+addr[:h, 0], vol+addr[:h, n]]
    directions = np.ones(len(rows))
    directions[-h:] = -1.
    keep = np.setdiff1d(np.arange(2*vol), np.r_[addr[0, :ell], addr[0, r:n]])
    d = curl[:, keep]
    j = curl[:, rows]@sp.diags(directions)
    fac = splu((mass*sp.eye(vol)+d@d.T).tocsc())
    p = np.eye(len(rows))
    for block in np.array_split(np.arange(len(rows)), (len(rows)+11)//12):
        p[:, block] -= j.T@fac.solve(j[:, block].toarray())
    close(p, p.T)
    assert np.linalg.eigvalsh(p).min() > 0.
    return n, h, ell, r, symmetric(p)


def condition_sum(cov, a):
    x = cov[:, :a].sum(axis=1)
    y = x[:a].sum()
    assert y > 0.
    out = cov-np.outer(x, x)/y
    close(out[:, :a].sum(axis=1), 0.)
    return out


def stats(cov, kernel):
    a = len(kernel)
    b = kernel@cov[a:, :a]
    mean, variance = 2*np.trace(b), 4*np.trace(b@b+cov[:a, :a]@kernel@cov[a:, a:]@kernel.T)
    assert variance > 0.
    return mean, sqrt(variance)


def endpoint_profile(m):
    i = np.arange(1, 2*m)
    eigen = 4*np.sin(pi*i/(4*m))**2
    sine = np.sin(pi*i/2)
    inv = 1./(eigen[:, None]+eigen[None, :])
    # Covariance of the center with a horizontal line to the right.
    x = np.arange(m, 2*m+1)
    green = np.sin((pi/(2*m))*np.outer(x, i)) @ (sine*(inv@(sine*sine))) / m**2
    assert green[0] > 0
    close(green[-1], 0.)
    return green


def corners():
    records = []
    for k in (8, 16, 32, 48):
        mass = 4*np.sin(pi/(8*k))**2
        n, h, ell, r, base = planar_cov(k, mass)
        a = r-ell
        _, q = kernels(n, h, ell, r, mass)
        top = q.copy()
        top[:, n:] = 0.
        phi = endpoint_profile(k//2)
        dphi = np.diff(phi)
        link = np.zeros((len(base), 2))
        link[a:a+len(dphi), 0] = dphi
        link[a+n-len(dphi):a+n, 1] = -dphi[::-1]
        # A true corner potential also changes the adjacent wall, with
        # its orientation determined by the single folded path.
        link[a+n+h-len(dphi):a+n+h, 0] = -dphi[::-1]
        link[-len(dphi):, 1] = dphi[::-1]
        for fixed in [False, True]:
            cov = condition_sum(base, a) if fixed else base
            mean, sd = stats(cov, q)
            mtop, st = stats(cov, top)
            j = np.block([[cov, link], [link.T, phi[0]*np.eye(2)]])
            assert np.linalg.eigvalsh(j).min() > -1.e-12
            rem = np.column_stack((top, q[:, 0], -q[:, n-1]))
            mt, sr = stats(j, rem)
            close(mt, mtop)
            _, lead = stats(j, np.column_stack((np.zeros_like(q), -q[:, 0], q[:, n-1])))
            amp = 2*q[:, 0]@cov[:a, :a]@q[:, 0]
            close(lead**2, 4*phi[0]*amp)
            assert abs(st-lead) <= sr+1.e-12 and amp > 0
            area = np.sum(cov[a:a+n, a:a+n])
            # Compare cutoffs after matching both upper corners.
            errors = []
            for t in [1, 3, 6]:
                _, qt = kernels(n, h, ell, r, mass, t)
                diff = q-qt
                errors.append(np.linalg.norm(diff))
            assert errors[-1] < errors[0]
            records.append((fixed, area, amp, st, sd, sr))
            print("corner k %2d sum %d Var(top sum) %.7f  Var(bL) %.7g  "
                  "sd(top/all/rem) %.7g %.7g %.7g" %
                  (k, int(fixed), area, amp, st, sd, sr))
    for f in [0, 1]:
        assert records[-2+f][1] > records[f][1]+.3


def raw_location():
    errors = []
    ratios = []
    for zeta in (1.e-2, 1.e-3, 1.e-4, 1.e-5):
        k = 4
        mass = zeta/k**2
        n, h, ell, r, cov = planar_cov(k, mass)
        a = r-ell
        _, q = kernels(n, h, ell, r, mass, pole=True)
        total = q+1./(mass*n*h)
        pole = 2*cov[:a, :a].sum()/(mass*n*h)
        eig = transform_spectrum(cov, total)
        resid = transform_spectrum(cov, q)
        matched = transform_spectrum(condition_sum(cov, a), q)
        assert abs(eig.sum()/pole-1) <= .02 and abs(resid.sum()) < 5.
        rates = []
        for colors in (1, 3):
            value = capped(eig, .5, colors, 384)
            errors.append(close(value, capped(eig, .5, colors, 768), 2.e-9))
            rates.append(value/(zeta**(colors/2)))
        ratios.append(rates)
        print("epsilon*k^2 %.1e  max/pole %.8g  rate divided by power (1/3) %.7g %.7g  "
              "matched rate %.7g" % (zeta, eig[-1]/pole, *rates, capped(matched)))
    close(np.array(ratios[-2])/ratios[-1], 1., .005)
    print("rate quadrature error %.3g" % max(errors))


def layers():
    """A complete scalar mode in the physical periodic environment. No independent walls."""
    errors, pairs = [], 0
    for k in (16, 32, 48):
        side = 4*k
        src = np.arange(side**2)
        cells = src.reshape(side, side)
        n = 3*k//2
        ell, r = k//4, n-k//4
        xs = slice(ell+1, r)
        known = np.r_[cells[0, :ell+1], cells[0, r:n+1]]
        idx = np.setdiff1d(src, known)
        edges = sum(sp.csr_matrix((np.ones(len(src)), (src, np.roll(cells, -1, j).ravel())),
                                 shape=(len(src), len(src))) for j in range(2))
        def walls(y, left, right):
            return np.r_[cells[y, left:right+1], cells[1:y, left], cells[1:y, right]]
        def inside(y, left, right):
            return cells[1:y, left+1:right].ravel()
        def between(top, bottom):
            y, left, right = bottom
            return np.setdiff1d(inside(*top), cells[:y+1, left:right+1].ravel())
        for w in (1, 2, 4):
            if w > k//8:
                continue
            mass = (.8/w)**2
            prec = ((4+mass)*sp.eye(len(src))-edges-edges.T).tocsr()
            full = splu(prec[idx][:, idx].tocsc())
            def paired(aa, bb, uu):
                ker = -prec[aa][:, bb].toarray()
                if len(uu):
                    fac = splu(prec[uu][:, uu].tocsc())
                    ker += prec[aa][:, uu]@fac.solve(prec[uu][:, bb].toarray())
                rows = np.searchsorted(idx, np.r_[aa, bb])
                cols = []
                for sub in np.array_split(rows, (len(rows)+11)//12):
                    h = np.zeros((len(idx), len(sub)))
                    h[sub, np.arange(len(sub))] = 1.
                    cols.append(full.solve(h)[rows])
                S = np.column_stack(cols)
                eig = transform_spectrum(S, ker)
                assert eig.min() > -.5
                return ker, eig
            big = (3*k//4, 0, n)
            _, whole = paired(cells[0, xs], walls(*big), inside(*big))
            m0 = .5*np.sum(np.log1p(2*whole))
            assert m0 > -1.e-10
            inner = (k//4, ell-k//8, r+k//8)
            outer = (inner[0]+w, inner[1]-w, inner[2]+w)
            aa, bb = walls(*inner), walls(*outer)
            ker, eig = paired(aa, bb, between(outer, inner))
            moment = .5*np.sum(np.log1p(2*eig))
            half = .5*np.sum(np.log1p(eig))
            errors.extend((close(moment, m0), close(half, .5*moment+
                           .25*np.sum(np.log1p(eig**2/(1+2*eig))))))
            def sineWindows(t):
                loc = range(ell, r-2*w+1, 2*w)
                col = np.zeros((len(src), len(loc)))
                for a, left in enumerate(loc):
                    for y in range(t-w+1, t+w):
                        pos = cells[y, left+1:left+2*w]
                        col[pos, a] = (1-abs(y-t)/w)*np.sin(pi*np.arange(1, 2*w)/(2*w))
                close(col[known], 0.)
                mat = col.T@(prec@col)
                energy = mat[0, 0]
                close(mat, energy*np.eye(len(loc)))
                return col/sqrt(energy), energy
            left, expense = sineWindows(inner[0])
            right, other = sineWindows(outer[0])
            close(left[bb], 0.)
            close(right[aa], 0.)
            close(expense, other)
            L = left[aa].T@ker@right[bb]
            vals = np.linalg.svd(L, compute_uv=False)
            alpha = 2*np.arcsinh(.5*sqrt(mass+4*np.sin(pi/(4*w))**2))
            lower = w*np.sinh(alpha)/(np.sinh(w*alpha)*expense)
            assert L.diagonal().min() >= lower-1.e-11 and vals.max() <= 1+1.e-12
            assert np.all(vals <= np.sort(np.abs(eig))[::-1][:len(vals)]+1.e-11)
            assert (vals >= lower/2).sum() >= .75*len(vals)*lower**2
            print("layer k %2d w %d windows %2d lower %.5f min diag %.5f "
                  "max sv %.5f -log half %.7g" %
                  (k, w, len(vals), lower, L.diagonal().min(), vals.max(), half))
            pairs += 1
    print("nested scalar tests", pairs, "max true bridge identity error %.3g" % max(errors))


def area_law():
    from scipy.integrate import quad
    from scipy.special import i0e, i1e
    def integrate(fun):
        value, err = quad(fun, 0., np.inf, epsabs=1.e-13, epsrel=1.e-13)
        assert err < 1.e-12
        return value
    # Laplace transform followed by four angular integrals.
    g4 = integrate(lambda s: i0e(2*s)**3*i1e(2*s))
    close(g4, integrate(lambda s: i0e(2*s)**4)-1/8, 1.e-12)
    print("4D nearest-neighbor Green %.12g  4g %.12g  6g %.12g" %
          (g4, 4*g4, 6*g4))
    m2 = .8**2
    true = integrate(lambda s: i0e(2*s)*i1e(2*s)*np.exp(-m2*s))
    errors, table = [], []
    for k in (8, 16, 32, 48, 64):
        n, h, side = 7*k//4, k//2, 4*k
        ell, r = h, n-h
        mode = 4*np.sin(pi*np.arange(side)/side)**2
        g = np.fft.ifft2(1./(m2+mode[:, None]+mode)).real
        close(g[1, 0], true, 3.e-9)
        # Adjacent parallel rows of actual C edges on the torus.
        def scalar(p, q):
            d = p[:, None, :]-q[None, :, :]
            return g[d[..., 0] % side, d[..., 1] % side]
        def edge_cov(edge):
            # t,x,axis,folded orientation. Both faces are kept on either side.
            p, i, sg = edge[:, :2], edge[:, 2], edge[:, 3]
            q = p-np.stack((i, 1-i), axis=1)
            c = sg*(1-2*i)
            diff = scalar(p, p)-scalar(p, q)-scalar(q, p)+scalar(q, q)
            return np.eye(len(edge))-np.outer(c, c)*diff
        direct = edge_cov(np.array([(y, x, 1, 1) for y in (0, 1) for x in range(side)]))
        cv = direct[0, side:]
        errors.append(close(cv, g[0]+g[2]-2*g[1]))
        errors.append(close(np.fft.ifft(np.fft.fft(cv)/(m2+mode)).real, g[1]))

        def wall(i):
            left, right = ell-i, r+i
            route = ([(t, left, 0, 1) for t in range(i)]+
                     [(i, z, 1, 1) for z in range(left, right)]+
                     [(t, right, 0, -1) for t in reversed(range(i))])
            pts = ([(t, left) for t in range(1, i+1)] +
                   [(i, z) for z in range(left+1, right)] +
                   [(t, right) for t in reversed(range(1, i+1))])
            return np.array(route), np.array(pts)
        def given(a, count):
            return a[:count,:count]-a[:count,count:]@np.linalg.solve(
                a[count:,count:], a[count:,:count])
        money = []
        for i in [0, k//4]:
            low, lp = wall(i)
            high, hp = wall(i+1)
            count = len(low)
            assert count == r-ell+4*i
            # Exact complement conditional laws, first on K and then on the road sum.
            segment = [(0, x, 1, 1) for x in range(n) if not ell <= x < r]
            road = [(0, x, 1, 1) for x in range(ell, r)]
            both = list(map(tuple, np.vstack((low, high))))
            all_edges = both+([] if not i else road)+segment
            pos = [all_edges.index(x) for x in road]
            e = given(edge_cov(np.array(all_edges)), len(all_edges)-len(segment))
            u = e[:, pos].sum(axis=1)
            e -= np.outer(u, u)/u[pos].sum()
            e = e[:len(both), :len(both)]
            known = [(0, x) for x in range(n+1) if not ell < x < r]
            pts = np.vstack((lp, hp, known))
            t = given(scalar(pts, pts), len(lp)+len(hp))
            P = (np.abs(lp[:, None, :]-hp[None, :, :]).sum(axis=2) == 1).astype(float)
            # The two outer corner faces are each read twice. No inner corner duplication.
            size = count+2
            path = np.diff(np.eye(size), axis=0)
            res = np.linalg.inv(m2*np.eye(size)+path.T@path)
            j = count-i+1
            inner = np.delete(np.arange(size), [i, j])
            outer = np.sort(np.r_[np.arange(size), i, j])
            Q = res[np.ix_(inner, outer)]
            mt = stats(t, P)[0]/count
            mc = stats(e, Q)[0]/count
            money.extend((mt, mc))
        table.append(np.asarray(money))
        print("single ring k %2d  means/length (T,C) first %.8g %.8g  interior %.8g %.8g" %
              (k, *money))
    print("per polarization infinite-plane 2G %.10g, convolution error %.3g" %
          (2*true, max(errors)))
    assert np.max(np.abs(table[-1]-2*true)) < np.max(np.abs(table[0]-2*true))/4


def reference():
    """Positive transverse mode. Evaluate EM47 with actual conditional means."""
    history = []
    for k in [8, 16, 32, 64, 128, 256]:
        side, n, h, ell = 4*k, 3*k//2, 3*k//4, k//4
        r, mass = n-ell, 4*np.sin(pi/(8*k))**2
        eig = 4*np.sin(pi*np.arange(side)/side)**2
        green = np.fft.ifft2(1/(mass+eig[:, None]+eig[None, :])).real
        def scalar(p, q):
            return green[(p[:, None, 0]-q[None, :, 0]) % side,
                         (p[:, None, 1]-q[None, :, 1]) % side]
        def horizontal(t, start, end):
            return [(t, x, 1, 1) for x in range(start, end)]
        A = horizontal(0, ell, r)
        K = horizontal(0, 0, ell)+horizontal(0, r, n)
        V = (horizontal(h, 0, n)+[(t, 0, 0, 1) for t in range(h)]
             +[(t, n, 0, -1) for t in range(h)])
        W = [(-t-(j == 0), x, j, sg*(1 if j else -1)) for t, x, j, sg in V]
        edges = np.array(A+V+W+K)
        a, b = len(A), len(V)
        p, axis, sg = edges[:, :2], edges[:, 2], edges[:, 3]
        q = p-np.stack((axis, 1-axis), axis=1)
        c = sg*(1-2*axis)
        diff = scalar(p, p)-scalar(p, q)-scalar(q, p)+scalar(q, q)
        S = np.eye(len(edges))-np.outer(c, c)*diff
        g = a+2*b
        cond = S[:g, :g]-S[:g, g:]@np.linalg.solve(S[g:, g:], S[g:, :g])
        cond = condition_sum(cond, a)
        post = cond[:a, :a]-cond[:a, a:]@np.linalg.solve(cond[a:, a:], cond[a:, :a])
        # Compute posterior via the open Neumann rectangle alone.
        s = np.arange(n)
        alpha = 2*np.arcsinh(.5*np.sqrt(mass+4*np.sin(pi*s/(2*n))**2))
        qh = np.cosh((h-.5)*alpha)/(2*np.sinh(.5*alpha)*np.sinh(h*alpha))
        mat = np.cos(pi*np.outer(np.arange(ell, r)+.5, s)/n)*np.sqrt((2-(s == 0))/n)
        local = np.linalg.inv(np.eye(a)+2*(mat*qh)@mat.T)
        err = close(post, condition_sum(local, a), 1.e-9)
        _, B = kernels(n, h, ell, r, mass)
        source = B.T@post@B
        scores = []
        for good in [False, True]:
            R = np.zeros((b, len(edges)))
            R[:, a:a+b] = np.eye(b)
            if good:
                R[n, g:g+ell] = -np.linspace(1., 0., ell)
                R[-h, g+ell:] = -np.linspace(0., 1., ell)
            residual = R@S@R.T-cond[a:a+b, a:a+b]
            assert np.linalg.eigvalsh(symmetric(residual)).min() > -1.e-9
            scores.append(np.sum(source*residual.T))
        history.append(scores)
        print("trial k %3d  E rho^2 (zero/ends) %.8g %.8g  posterior error %.3g" %
              (k, *scores, err))
    assert history[-1][0] > 1.8*history[0][0]
    assert 0 < history[-1][1] < history[-1][0]


def nested_table():
    """EM36a-c in units log(4). Both marginals computed from the reflected table."""
    err, bounds = [], []
    for depth in range(1, 10):
        n = 2**depth
        ii = np.arange(n)
        prefix = sum((ii[:, None]//j == ii//j).astype(int)
                     for j in (2**a for a in range(depth)))
        weight = 4**prefix
        rows = weight.sum(axis=1)
        assert np.all(rows == 4**depth+sum(2**(j-1)*4**(depth-j)
                                           for j in range(1, depth+1)))
        assert np.all(weight.sum(axis=0) == rows)
        law = weight/rows[:, None]/n
        close(law.sum(axis=0), 1./n)
        assert abs(np.sum(law*np.log(law*n*n))-depth*log(2)) < 3.
        K = (prefix-prefix.mean())/n
        actual = np.linalg.eigvalsh(K)[::-1]
        predicted = np.array([sum(2.**(-j) for j in range(b, depth+1))
                              for b in range(1, depth+1) for _ in range(2**(b-1))]+[0.])
        err.append(close(actual, predicted))
        tail = np.sqrt(np.cumsum(actual[::-1]**2)[::-1])
        budget = tail[0]+sum(sqrt(2**j)*tail[2**j] for j in range(depth))
        assert predicted.sum() <= budget+1.e-12 <= 8*predicted.sum()
        bounds.append(np.max(np.sqrt(ii)*tail))
    assert max(bounds) <= 2.
    print("dyadic tables", len(err), "max spectral error %.3g, max scaled residual %.7g" %
          (max(err), max(bounds)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions disabled")
    exact()
    gaussian()
    rectangle()
    four_dimensional()
    corners()
    raw_location()
    layers()
    area_law()
    reference()
    nested_table()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

