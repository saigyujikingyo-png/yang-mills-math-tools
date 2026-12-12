"""Grassmann slice, broken-colour trace, tilt and shape checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from fractions import Fraction as F
from math import factorial

import numpy as np


SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1299, 1350)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def adj(u):
    return np.swapaxes(u.conj(), -1, -2)


def exp_skew(a):
    t, v = np.linalg.eigh(-1j*a)
    return (v*np.exp(1j*t)[..., None, :])@adj(v)


def skew_basis(n, k):
    size = n+k
    block, broken = [], []
    for i in range(size):
        for j in range(i+1, size):
            dest = broken if i < n <= j else block
            x = np.zeros((size, size), complex)
            x[i, j] = np.sqrt(size/2)
            dest.extend((x-x.T, 1j*(x+x.T)))
        if i:
            x = np.zeros(size)
            x[:i], x[i] = 1., -i
            block.append(1j*np.diag(x)*np.sqrt(size/(i*(i+1))))
    return np.array(block), np.array(broken)


def vector(a, basis):
    return np.einsum("...ij,tij->...t", a, basis.conj()).real/a.shape[-1]


def matrix(x, basis):
    return np.einsum("...k,kij->...ij", x, basis)


def adjoint_action(x, basis):
    return vector(x[..., None, :, :]@basis@adj(x[..., None, :, :]), basis).swapaxes(-2, -1)


def polar_columns(b):
    eig, v = np.linalg.eigh(adj(b)@b)
    return b@(v/np.sqrt(eig))@adj(v)


def differential(p, u):
    t, v = np.linalg.eigh(-1j*p)
    diff = t[..., :, None]-t[..., None, :]
    factor = np.sinc(diff/(2*np.pi))*np.exp(1j*diff/2)
    return v@(factor*(adj(v)@u@v))@adj(v)


def jacobian_trial(n, k):
    # Local graph test: three independent loops at one vertex.  The
    # Jacobian identities themselves have no lower size restriction.
    rng = np.random.default_rng(1310+n+8*k)
    bh, bm = skew_basis(n, k)
    bg = np.concatenate([bh, bm])
    size, cdim, bdim = len(bg), len(bh), len(bm)
    e = 3
    a0 = exp_skew(matrix(rng.normal(size=(e, cdim))*.18, bh))
    def grad(a):
        return (np.eye(bdim)-adjoint_action(a, bm)).reshape(e*bdim, bdim)
    d = grad(a0)
    pbas = np.linalg.qr(d, mode="complete")[0][:, bdim:]
    base = pbas@rng.normal(size=pbas.shape[1])
    pvec = .05*base/np.linalg.norm(base)
    def jac(pvec, numerical):
        p = matrix(pvec.reshape(e, -1), bm)
        ep = exp_skew(p)
        field = ep@a0
        exact, fd = [], []
        for unit in np.eye(e*size):
            v = matrix(unit[:bdim], bm)
            a = matrix(unit[bdim:bdim+e*cdim].reshape(e, cdim), bh)
            z = pbas@unit[bdim+e*cdim:]
            transported = a0[:, None]@bm@adj(a0[:, None])
            dd = -vector(a[:, None]@transported - transported@a[:, None], bm)
            dd = dd.swapaxes(1, 2).reshape(e*bdim, bdim)
            pdot = z - d@np.linalg.solve(d.T@d, dd.T@pvec)
            out = (v-field@v@adj(field) + ep@a@adj(ep)
                   + differential(p, matrix(pdot.reshape(e, -1), bm)))
            exact.append(vector(out, bg).ravel())
            if not numerical:
                continue
            def sample(t):
                at = exp_skew(t*a)@a0
                dt = grad(at)
                proj = np.eye(len(dt))-dt@np.linalg.solve(dt.T@dt, dt.T)
                pt = primal + t*z
                pt = polar_columns(proj@pbas)@(pbas.T@pt)
                g = exp_skew(t*v)
                return g@exp_skew(matrix(pt.reshape(e, -1), bm))@at@adj(g)
            primal = pvec
            step = 1e-5
            diff = (sample(step)-sample(-step))/(2*step)
            fd.append(vector(diff@adj(field), bg).ravel())
        if numerical:
            assert np.max(np.abs(np.array(fd)-exact)) < 3e-8
        return np.linalg.slogdet(exact)[1]
    zero = jac(0*pvec, False)
    assert abs(zero-.5*np.linalg.slogdet(d.T@d)[1]) < 1e-11
    perturbed = jac(pvec, True)
    assert abs(perturbed-jac(-pvec, False)) < 1e-11
    half = jac(pvec/2, False)
    assert abs((perturbed-zero)/(half-zero)-4) < .05
    print("Grassmann differential", (n, k), "log-volume shift", perturbed-zero)


def covariant_trial(n, k):
    # Genuine non-flat H background on the 4^3 torus.  One complex
    # rectangular block is the realification of both broken colours.
    shape = (4, 4, 4)
    volume = np.prod(shape)
    dim = volume*n*k
    rng = np.random.default_rng(1327+10*n+k)
    bh, _ = skew_basis(n, k)
    perturbation = matrix(rng.normal(size=(3, volume, len(bh))), bh)
    j = 1j*np.diag([k]*n+[-n]*k)/(n+k)
    base = exp_skew(np.array([1.15, .3, -.5])[:, None, None]*j/4)
    eye = np.eye(dim, dtype=complex)
    def compare(t):
        a = exp_skew(t*perturbation)@base[:, None]
        ts = []
        for i in range(3):
            nxt = np.roll(np.arange(volume).reshape(shape), -1, axis=i).ravel()
            # A acts on the upper right complex n by k matrix by U x V*.
            w = np.stack([np.kron(b[:n, :n], b[n:, n:].conj()) for b in a[i]])
            shift = np.zeros((volume, n*k, volume, n*k), complex)
            shift[np.arange(volume), :, nxt, :] = w
            ts.append(shift.reshape(dim, dim))
        d = np.vstack([eye-ti for ti in ts])
        delta = adj(d)@d
        rows = []
        for i,jj in [(0,1), (0,2), (1,2)]:
            ti,tj = ts[i],ts[jj]
            face = ti@tj@adj(ti)@adj(tj)
            row = [np.zeros_like(eye) for _ in range(3)]
            row[i], row[jj] = eye-face@tj, ti-face
            rows.append(np.hstack(row))
            assert np.linalg.norm(rows[-1]@d-(eye-face)) < 1e-11
        curl = np.vstack(rows)
        full = adj(curl)@curl + d@adj(d)
        for i,ti in enumerate(ts):
            sl = slice(i*dim, (i+1)*dim)
            assert np.linalg.norm(full[sl,sl]-ti@delta@adj(ti)) < 1e-10
        trans = np.linalg.qr(d, mode="complete")[0][:, dim:]
        def trace_omega(mat):
            eig = np.linalg.eigvalsh(mat)
            assert eig.min() > 1e-3
            return 2*np.arcsinh(np.sqrt(eig)/2).sum()
        scalar = trace_omega(delta)
        total = trace_omega(full)
        transverse = trace_omega(adj(trans)@full@trans)
        assert total <= 3*scalar + 3e-11
        assert total >= transverse + scalar - 3e-11
        return transverse-2*scalar
    assert abs(compare(0)) < 1e-10
    v, half = compare(.002), compare(.001)
    assert abs(v/half-4) < .05, (v,half)
    print("broken frequency", (n, k), "shift", v, "ratio", v/half)


def slopes():
    rng = np.random.default_rng(1336)
    for n in range(1, 6):
        for k in range(1, 6):
            table = rng.normal(size=(n,k))
            energy = (np.linalg.norm(table.sum(axis=0))**2
                      + np.linalg.norm(table.sum(axis=1))**2)/(n+k)
            residue = (np.linalg.norm(table[:, :, None]-table[:, None, :])**2
                       + np.linalg.norm(table[:, None]-table[None, :])**2)/(2*(n+k))
            assert abs(energy+residue-np.linalg.norm(table)**2) < 1e-12
    for h in [.01, .1, 1]:
        x, y, g, v = rng.normal(size=(4, 21))
        y = x+h*y
        diff = y-x
        cross = np.linalg.norm(diff-h*(g+v)/2)**2
        left = (np.linalg.norm(diff)**2-cross)/(2*h*h)+(g@g+v@v)/4
        right = (g+v)@diff/(2*h)+np.linalg.norm(g-v)**2/8
        assert abs(left-right) < 1e-12
    assert F(3*99,100)-2-F(6,1000) == F(241,250)
    assert F(2*99,100)-1-F(3,2000) == F(1957,2000)
    assert 2*F(2,5)-F(3,1000) == F(797,1000)
    assert 2*F(99,100)-3*F(3,1000) == F(1971,1000)
    print("directed Gaussian factors and row/column identities")


def parabola():
    x, weight = np.polynomial.legendre.leggauss(200)
    t = np.pi*(x+1)/2
    ell = 4*np.sin(t/2)**2
    for y in [.01, .3, 1., 2., 2.8, 3.]:
        bound = (1/y-1/np.tan(y))/np.sin(y)
        for n in [4, 5, 8, 16]:
            last = bound
            for mass in [0., .01, .1, .2, 1., 5.]:
                w = 2*n*np.arcsinh(np.sqrt(mass+ell)/2)
                f = 1/(np.cosh(w)+np.cos(y))
                ratio = (weight@(f*f))/(weight@f)
                assert ratio < last, (y, n, mass, ratio, last)
                last = ratio
    assert sum(F(6**i, factorial(i)) for i in range(12)) > 384
    print("parabolic-coordinate convexity and rational tail bound")
def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    for n, k in [(2,1), (2,2)]:
        jacobian_trial(n, k)
        covariant_trial(n, k)
    slopes()
    parabola()
    print("small-shape78 checks passed")


if __name__ == "__main__":
    main()
