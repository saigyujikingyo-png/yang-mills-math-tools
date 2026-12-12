"""Finite quaternion and matrix checks for the 70th geometric estimates."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}


def quaternion_product(a, b):
    r, u = a[..., :1], a[..., 1:]
    t, v = b[..., :1], b[..., 1:]
    return np.concatenate((r*t - np.sum(u*v, axis=-1, keepdims=True),
                           r*v + t*u + np.cross(u, v)), axis=-1)


def exponential(u):
    r = np.linalg.norm(u, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/np.pi)*u), axis=-1)


def logarithm(a):
    v = a[..., 1:]
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return v * (np.arctan2(r, a[..., :1])/np.where(r == 0, 1, r))


def compose(*vectors):
    out = np.array([1., 0., 0., 0.])
    for v in vectors:
        out = quaternion_product(out, exponential(v))
    return logarithm(out)


def cross(x):
    out = np.zeros(x.shape[:-1]+(3, 3))
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        out[..., i, j] = -x[..., k]
        out[..., i, k] = x[..., j]
    return out


def adjoint(x):
    q = exponential(x)
    c = cross(q[..., 1:])
    return np.eye(3) + 2*q[..., :1, None]*c + 2*(c @ c)


def jac(x):
    r = np.linalg.norm(x, axis=-1)
    c = cross(x)
    s = np.sinc(r/np.pi)
    num = 1 - np.sinc(2*r/np.pi)
    z = num/np.where(r > 0, r*r, 1)
    return np.eye(3) + (s*s)[..., None, None]*c + z[..., None, None]*(c @ c)


def blockmul(block, mat):
    return (block @ mat.reshape(-1, 3, mat.shape[-1])).reshape(mat.shape)


def axis_test():
    rng = np.random.default_rng(70001)
    n = 137
    b = np.array([.14, -.17, .12])/n
    z = .002*rng.normal(size=(n, 3))
    w = np.einsum("nij,nj->ni", adjoint(np.arange(n)[:, None]*b), z)
    f = rng.normal(size=(n, 3, 3)).cumsum(axis=0)/np.sqrt(n)
    p = np.tile([1., 0., 0., 0.], (n, 1))
    ref = np.array([1., 0., 0., 0.])
    edge = quaternion_product(exponential(z), exponential(b))
    chord = error = young = func = az = 0.
    for s in range(1, n+1):
        p = quaternion_product(p[:n+1-s, :], edge[s-1:])
        relative = quaternion_product(p, exponential(-s*b))
        idx = np.arange(n+1-s)
        values = idx[:, None] + np.arange(s)
        integrated = np.einsum("nij,nj->ni", adjoint(-idx[:, None]*b),
                               w[values].sum(axis=1))
        dist = np.linalg.norm(relative-ref, axis=1)
        err = np.linalg.norm(relative-ref-np.c_[np.zeros(len(idx)), integrated],
                             axis=1)
        chord = max(chord, dist.max()*np.sqrt(n/s))
        error = max(error, err.max()*(n/s)/(1+np.ceil(np.log2(s))))
        if s != n:
            func = max(func, np.linalg.norm(f[s:]-f[:-s], axis=(1, 2)).max()
                       * np.sqrt(n/s))
        az = max(az, np.linalg.norm(z[values].sum(axis=1), axis=1).max()
                 * np.sqrt(n/s))
        rem = np.einsum("nsij,nsj->ni", f[values] - f[idx, None], z[values])
        young = max(young, np.linalg.norm(rem, axis=1).max()*(n/s)
                    / (1+np.ceil(np.log2(s))))
    assert error < 2*chord**2, (error, chord)
    assert young < func*az
    print("axis intervals", n*(n+1)//2, "Taylor ratio", f"{error/chord**2:.4g}",
          "Young ratio", f"{young/(func*az):.4g}")


def grid(shape, twist):
    n = int(np.prod(shape))
    start = np.zeros((12*n, 3*n))
    end = np.zeros_like(start)
    rot = adjoint(twist)
    for ix, p in enumerate(np.ndindex(*shape)):
        for i in range(4):
            q = list(p)
            q[i] = (q[i]+1) % shape[i]
            j = np.ravel_multi_index(tuple(q), shape)
            r = 12*ix + 3*i
            start[r:r+3, 3*ix:3*ix+3] = np.eye(3)
            end[r:r+3, 3*j:3*j+3] = np.eye(3) if q[i] else rot[i]
    return start, end


def graph_test(twisted):
    rng = np.random.default_rng(70010 + int(twisted))
    shape = (6, 2, 2, 2) if twisted else (2, 2, 2, 2)
    n = int(np.prod(shape))
    a = np.zeros((4, 3))
    b = .013 * rng.normal(size=(4, 3))
    if twisted:
        a[:, 2] = [.5, -.07, .13, .09]
        b[:, :2] = 0
    start, end = grid(shape, a)
    d = start-end
    spec, vec = np.linalg.eigh(d.T@d)
    mask = spec > 1e-10
    W = vec[:, mask]
    freq = np.sqrt(spec[mask])
    C = np.kron(vec[:3, ~mask], np.eye(1))
    k = C.shape[1]
    assert k == (1 if twisted else 3)
    C = np.tile(np.kron(np.eye(4), C), (n, 1))
    assert np.max(abs(C.T@C-np.eye(4*k))) < 1e-12
    E = np.linalg.qr(np.c_[d@W, C], mode="complete")[0][:, W.shape[1]+4*k:]
    y = E @ (.085*rng.normal(size=E.shape[1]))
    yv = y.reshape(-1, 3)
    bv = np.tile(b, (n, 1))
    BT = blockmul(adjoint(bv), end)
    G = start - BT
    inv = np.linalg.inv(W.T@d.T@G@W)
    H = W @ inv @ W.T @ d.T
    # Recover a prescribed on-slice configuration by the fixed-point equations.
    ktrue = W @ rng.normal(size=W.shape[1])*.004
    ctrue = C @ rng.normal(size=C.shape[1])*.008
    z = compose(-(start@ktrue).reshape(-1, 3), yv, bv+ctrue.reshape(-1, 3),
                (end@ktrue).reshape(-1, 3), -bv)
    Z = C @ np.linalg.solve(C.T @ blockmul(jac(bv), C), C.T)
    q = np.zeros(3*n)
    c = np.zeros(12*n)
    for iteration in range(80):
        recovered = compose((start@q).reshape(-1, 3), z, bv,
                            -(end@q).reshape(-1, 3), -bv-c.reshape(-1, 3))
        jbc = (jac(bv) @ c.reshape(-1, 3, 1)).ravel()
        zr = recovered.ravel() - G@q + jbc
        qnew, cnew = -H@zr, Z@zr
        if np.linalg.norm(qnew-q) + np.linalg.norm(cnew-c) < 1e-13:
            break
        q, c = qnew, cnew
    err = (np.linalg.norm(q-ktrue) + np.linalg.norm(c-ctrue)
           + np.linalg.norm(recovered.ravel()-y))
    assert err < 3e-11, (iteration, err)
    print("twisted" if twisted else "ordinary", "vertex dim", len(q),
          "fixed-point steps", iteration+1, "error", f"{err:.2g}")
    # Check the low-low cancellation by an independent real spectral projection.
    uw = W/freq
    def symmetric_part(v):
        return (d@uw).T @ (-blockmul(cross(v), start+end) @ uw)
    s = symmetric_part(yv)
    assert np.max(abs(s-s.T)) < 1e-12
    if twisted:
        high = W[:, freq >= 2.1]
        proj = high@high.T
        yh = np.stack([proj @ yv[j::4].ravel() for j in range(4)],
                      axis=0).reshape(4, n, 3).transpose(1, 0, 2).reshape(-1, 3)
        lo = freq < 1.05
        sub = np.ix_(lo, lo)
        s_high = symmetric_part(yh)
        assert np.max(abs(s_high-s_high.T)) < 1e-12
        assert np.max(abs(d.T@yh.ravel())) < 1e-12
        assert np.linalg.norm(s_high[sub]) < 1e-12
        assert np.linalg.norm(s[sub]) > 1e-6
        bad = symmetric_part(rng.normal(size=yv.shape))
        assert np.linalg.norm(bad-bad.T) > 1e-4
        print("low-low dim", lo.sum(), "unfiltered", f"{np.linalg.norm(s[sub]):.3g}",
              "filtered", f"{np.linalg.norm(s_high[sub]):.3g}")
    # Haar, gauge determinant and fourth-degree polynomial from first principles.
    M0 = np.c_[G@W, E, C]
    log0 = np.linalg.slogdet(M0)[1]
    def vertex_matrix(U):
        return (freq[:, None]*(W.T@H@U@uw))
    D = 2*cross(yv)
    D2 = D@D
    L1 = vertex_matrix(-.5*blockmul(D, start+BT))
    L2 = vertex_matrix(blockmul(D2, G)/12)
    L4 = vertex_matrix(-blockmul(D2@D2, G)/720)
    r2 = (yv*yv).sum(axis=1)
    assert abs(np.trace(L1)) < 1e-11
    J2 = np.trace(L2 - .5*L1@L1) - r2.sum()/3
    J3 = np.trace(L1@L1@L1/3 - L1@L2)
    J4 = (np.trace(L4 - .5*L2@L2 + L1@L1@L2 - .25*L1@L1@L1@L1)
          - (r2*r2).sum()/90)
    tails = []
    ratio = 0.
    for t in [.8, .4, .2]:
        v = t*yv
        rot, J = adjoint(v), jac(v)
        g = start-blockmul(rot, BT)
        M = np.c_[g@W, blockmul(J, E), blockmul(J, C)]
        full = np.c_[g@W, blockmul(J, E), blockmul(rot@jac(bv), C)]
        L = vertex_matrix(blockmul(np.linalg.inv(J), g)-G)
        j = np.linalg.slogdet(M)[1]-log0
        ref = (np.linalg.slogdet(J)[1].sum()
               + np.linalg.slogdet(np.eye(len(L))+L)[1])
        assert abs(j-ref) < 2e-10, j-ref
        tails.append(abs(ref - t*t*(J2+t*(J3+t*J4))))
        ratio = max(ratio, abs(np.expm1(np.linalg.slogdet(full)[1]
                                        - np.linalg.slogdet(M)[1])))
    assert tails[0] > 1e-11 and all(x > 10*y for x,y in zip(tails,tails[1:])), tails
    assert ratio < .1
    print("Jacobian through degree four", " ".join(f"{s:.3g}" for s in tails),
          "column correction", f"{ratio:.3g}")


def center_test():
    largest = 0.
    for n in (2, 3, 7, 16, 101, 1000, 10001):
        p = 2*np.pi*np.arange(1, n)/n
        ratio = np.max(abs(np.sin(p)) / abs(1-np.exp(1j*p))**2) * np.pi/n
        assert ratio <= .5 + 1e-12
        largest = max(largest, ratio)
    assert largest > .499
    print("central phase worst ratio", f"{largest:.10f}")


def check_text(standalone):
    nums, links = [], set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        nums += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            dest = ROOT / ref.split("#")[0]
            assert dest.is_file(), (name, dest)
            links.add(dest)
    assert sorted(nums) == list(range(956, 1002)), sorted(nums)
    print("equations", len(nums), "link targets", len(links))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name, expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual == expected, (name, actual)
        print("checked OpenAI-YM source files", len(SOURCE))
    axis_test()
    graph_test(False)
    graph_test(True)
    center_test()
    print("bulk-ten70 checks passed")


if __name__ == "__main__":
    main()
