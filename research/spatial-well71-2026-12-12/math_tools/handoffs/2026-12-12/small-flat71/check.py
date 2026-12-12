"""Finite spectral and transfer checks. Only Python and NumPy required."""
import argparse
from hashlib import sha256
from itertools import combinations, product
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


def omega(u):
    return 2*np.arcsinh(.5*np.sqrt(np.maximum(u, 0)))


def oscillator_check():
    x, step = np.linspace(-11, 11, 353, retstep=True)
    gaussian = step*np.exp(-.5*(x[:, None]-x[None, :])**2)/np.sqrt(2*np.pi)
    weights, ref = [], []
    for u, c in ((.37, 0.), (2.2, 0.), (.37, -.87), (2.2, 1.4)):
        w = np.exp(-.25*u*(x-c)**2)
        kernel = w[:, None]*gaussian*w[None, :]
        value = np.linalg.eigvalsh(kernel)[-1]
        target = np.exp(-.5*omega(u))
        assert abs(value-target) < 3e-11, (value, target)
        weights.append(w)
        ref.append(target)
    mixed = weights[-2][:, None]*gaussian*weights[-1][None, :]
    value = np.linalg.svd(mixed, compute_uv=False)[0]
    ratio = value / np.sqrt(ref[-2]*ref[-1])
    assert 0 < ratio < .9
    print("Gaussian centers Cauchy ratio", f"{ratio:.8f}")


def momenta(shape):
    return np.array(list(product(*(2*np.pi*np.arange(n)/n for n in shape))))


def scalar_trace(p):
    return omega(np.sum(4*np.sin(.5*p)**2, axis=1)).sum()


def transport(shape, holonomy, perturb=False):
    n = 3*int(np.prod(shape))
    shifts = [np.zeros((n, n)) for _ in range(3)]
    for x, loc in enumerate(np.ndindex(*shape)):
        for k, t in enumerate(shifts):
            nxt = list(loc)
            nxt[k] = (nxt[k]+1) % shape[k]
            y = np.ravel_multi_index(tuple(nxt), shape)
            t[3*x:3*x+3, 3*y:3*y+3] = (holonomy[k] if nxt[k] == 0
                                                        else np.eye(3))
    if perturb:
        t = shifts[0]
        c, s = np.cos(.08), np.sin(.08)
        t[:2] = np.array([[c, -s], [s, c]]) @ t[:2]
    # Vertex columns in right endpoint orthogonal coordinates.
    grad = [t.T - np.eye(n) for t in shifts]
    curl = np.zeros((3*n, 3*n))
    for a, (i, j) in enumerate(combinations(range(3), 2)):
        curl[a*n:(a+1)*n, i*n:(i+1)*n] = grad[j]
        curl[a*n:(a+1)*n, j*n:(j+1)*n] = -grad[i]
    return np.vstack(grad), curl


def spectral_check():
    shape = (4, 5, 4)
    p = momenta(shape)
    F0 = 3*scalar_trace(p)
    trivial = np.array([np.eye(3)]*3)
    # In SO(3), these commuting half turns do not have a common rotation axis.
    klein = np.array([np.diag(2*v-1) for v in np.eye(3)])
    assert np.allclose(klein.sum(axis=0), -np.eye(3))
    for label, hol, pert in (("central", trivial, False),
                             ("Klein", klein, False),
                             ("curved", klein, True)):
        A, C = transport(shape, hol, pert)
        gap = A.T@A
        d = np.linalg.eigvalsh(gap)
        assert d[0] >= -1e-12
        d[d < 1e-11] = 0.
        hodge = C.T@C+A@A.T
        err = np.linalg.norm(hodge-np.kron(np.eye(3), gap), ord=2)
        f = omega(d).sum()
        for k in (1, 2, 4, 8, 16, 32, 64, 120):
            scalar = 3*np.sum((1-np.sum(4*np.sin(p/2)**2, axis=1)/12)**k)
            assert scalar >= np.sum((1-d/12)**k)-1e-10
        singular = np.linalg.svd(C, compute_uv=False)
        assert omega(np.linalg.eigvalsh(hodge)).sum() <= (
            omega(singular**2).sum()+f+1e-6)
        if not pert:
            assert err < 5e-13, err
            assert abs(.5*omega(singular**2).sum()-f) < 1e-9
            shift = np.array([[0 if z == 1 else np.pi for z in np.diag(r)]
                              for r in hol])
            exact = sum(scalar_trace(p+s/np.array(shape)) for s in shift.T)
            assert abs(f-exact) < 1e-10, (f, exact)
        else:
            assert err > .01 and np.linalg.norm(C@A) > .01
        if label == "central":
            assert abs(f-F0) < 1e-10
        else:
            assert f > F0+.01
        print(label, "frequency excess", f"{f-F0:.9g}", "Hodge error", f"{err:.3g}")
    # SU(2) adjoint phases are twice the angle in the defining representation.
    slopes = []
    for angle in (1e-2, 1e-3, 1e-4):
        shift = np.array([2*angle/shape[0], 0, 0])
        slopes.append(shape[0]*(scalar_trace(p+shift)+scalar_trace(p-shift)
                               -2*scalar_trace(p))/angle)
    assert abs(slopes[-1]-4) < .001
    print("SU(2) one-axis slopes", " ".join(f"{s:.7f}" for s in slopes))


def mul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def exponential(x):
    t = np.linalg.norm(x)
    return np.r_[np.cos(t), np.sinc(t/np.pi)*x]


def plaquette(legs):
    u = np.array([1., 0., 0., 0.])
    for sign, y in zip((1, 1, -1, -1), legs):
        u = mul(u, exponential(sign*y))
    return u[1:]


def leg_derivatives(h):
    out = np.zeros((3, 4, 3, 3))
    for a, (i, j) in enumerate(combinations(range(3), 2)):
        legs = h[[i, j, i, j]]
        for k in range(4):
            for t in range(3):
                step = np.zeros_like(legs)
                step[k, t] = 2.e-6
                out[a, k, :, t] = (plaquette(legs+step)-plaquette(legs-step))/4.e-6
    return out


def symbol(legs, p):
    out = np.zeros((9, 9), dtype=complex)
    for a, (i, j) in enumerate(combinations(range(3), 2)):
        r = slice(3*a, 3*a+3)
        out[r, 3*i:3*i+3] = legs[a, 0] + np.exp(1j*p[j])*legs[a, 2]
        out[r, 3*j:3*j+3] = legs[a, 3] + np.exp(1j*p[i])*legs[a, 1]
    return out


def hard_check():
    p = momenta((4, 5, 6))[1:]
    plain = leg_derivatives(np.zeros((3, 3)))
    projectors = []
    for q in p:
        u, s, vh = np.linalg.svd(symbol(plain, q))
        assert s[5] > .9 and s[6] < 1.e-11
        projectors.append((u[:, :6], vh.conj().T[:, :6]))
    h = np.array([[1., 0, 0], [-.4, .57, .23], [.1, -.63, .43]])
    errors = []
    slopes = []
    for a in (.04, .02, .01):
        legs = leg_derivatives(a*h)
        energy = 0.
        for q, (u, v) in zip(p, projectors):
            block = u.conj().T @ symbol(legs, q) @ v
            s = np.linalg.svd(block, compute_uv=False)
            energy += np.arcsinh(s/2).sum()
        errors.append(energy-3*scalar_trace(p))
        # Homogeneous variation of the second edge in the 12 commutator.
        slopes.append((legs[0, 1, 2, 1]+legs[0, 3, 2, 1])/a)
    assert all(3.8 < x/y < 4.2 for x, y in zip(errors, errors[1:])), errors
    assert abs(slopes[-1]-2) < .02
    print("hard trace errors", " ".join(f"{e:.6g}" for e in errors),
          "soft slopes", " ".join(f"{s:.6g}" for s in slopes))


def endpoint_check():
    # Exact finite identities. This cycle is not used as a replacement Wilson model.
    rng = np.random.default_rng(711)
    n = 51
    t = 2*np.pi*np.arange(n)/n
    dist = 2-2*np.cos(t[:, None]-t)
    magnetic = 1 - np.cos(3*t)
    B = np.exp(-7.0*dist-1.1*(magnetic[:, None]+magnetic))
    B /= np.exp(-7.0*dist[0]).sum()
    val, vec = np.linalg.eigh(B)
    f = vec[:, -2]
    psi = np.abs(vec[:, -1])
    assert psi.min() > 1e-9
    w = np.exp(.7*magnetic**1.5)
    left = val[-2]*np.dot(f*w, f*w)-(w*f)@B@(w*f)
    right = .5*(f@(B*(w[:, None]-w)**2)@f)
    assert abs(left-right) < 5e-13
    # The extremal vector of the compressed weight need not be a B eigenstate.
    # Break the threefold symmetry of the weight to force a mixed vector.
    wt = w*np.exp(.37*np.sin(t))
    A = vec[:, -7:]
    M, y = np.linalg.eigh(A.T @ (wt[:, None]**2 * A))
    g = A @ y[:, -1]
    lhs = (g@B) @ (wt**2*g)
    rhs = M[-1]*(g@B@g)
    assert np.linalg.norm(B@g-(g@B@g)*g) > 1.e-4
    assert abs(lhs-rhs) < 5.e-13, (lhs, rhs)
    # Compress to three disjoint sets, and check the cut-space minmax bound
    # using each exact character, including its complex phases.
    indices = np.arange(n//3)
    groups = np.stack([(indices-n//6+k*(n//3)) % n for k in range(3)])
    keep = magnetic[groups[0]] < 1.3
    kept = groups[:, keep].ravel()
    q = np.zeros(n, dtype=bool)
    q[kept] = True
    block = B[np.ix_(groups[0, keep], groups[0, keep])]
    single = np.linalg.eigvalsh(block)[::-1]
    off_diag = B[np.ix_(kept, kept)] - np.kron(np.eye(3), block)
    eps = np.linalg.norm(off_diag, ord=2)
    assert 0 < eps < 1.e-3
    for k in range(3):
        U = np.zeros((n, n//3), dtype=complex)
        for j, group in enumerate(groups):
            U[group, indices] = np.exp(-2j*np.pi*k*j/3)/np.sqrt(3.)
        D = U.conj().T@B@U
        vals, basis = np.linalg.eigh(D)
        assert np.linalg.norm(B@U-U@D) < 1.e-12
        assert np.all(vals[::-1][:len(single)] >= single-eps-1.e-12)
        for j in range(1, 4):
            tail = np.linalg.norm((U@basis[:, -j:])[~q], ord=2)
            assert tail < 1
            assert vals[-j]-single[j-1] <= 2*val[-1]*tail**2 + eps + 1.e-12
    print("mixed projected weight residual", f"{abs(lhs-rhs):.2g}",
          "three cut wells off-diagonal norm", f"{eps:.3g}")
    u = f/psi
    residual = 0
    for k in (1, 2, 7, 19):
        P = np.linalg.matrix_power(B/val[-1], k)
        rhs = .5*psi@(P*(u[:, None]-u)**2)@psi
        residual = max(residual, abs(1-(val[-2]/val[-1])**k-rhs))
    assert residual < 5e-12
    p = rng.uniform(0., 1., size=(n, 4, 3))
    p /= np.linalg.norm(p, axis=-1, keepdims=True)
    for i in range(0, n, 3):
        a, b = p[i-1], p[i]
        prod = np.array([1.])
        prod2 = np.array([1.])
        for v, x in zip(a, b):
            prod = np.kron(prod, v)
            prod2 = np.kron(prod2, x)
        assert 1-prod@prod2 <= .5*np.sum((a-b)**2)+1e-14
    print("Agmon and vacuum power residual", f"{max(abs(left-right),residual):.2g}")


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
    assert sorted(nums) == list(range(1002, 1049)), sorted(nums)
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
    oscillator_check()
    spectral_check()
    hard_check()
    endpoint_check()
    print("small-flat71 checks passed")


if __name__ == "__main__":
    main()
