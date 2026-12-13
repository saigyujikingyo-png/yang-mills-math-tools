"""Finite checks for AUDIT.md. Python 3.11+, NumPy, SciPy. No output files."""
from itertools import combinations, product
from math import log, pi
import numpy as np
from scipy.special import roots_legendre


def entropy(a):
    a = a[a > 0]
    return -float(a @ np.log(a))


def kl(a, b):
    v = a > 0
    return float(a[v] @ np.log(a[v] / b[v]))


def margin(a, *dims):
    return np.sum(a, axis=tuple(i for i in range(a.ndim) if i not in dims))


def information(a):
    return entropy(a.sum(0)) + entropy(a.sum(1)) - entropy(a)


def sewing():
    """Exact summation, up to floating-point error, on small full-support laws."""
    rng = np.random.default_rng(9491)
    residual = 0.0
    minimum = float("inf")
    sentinel = 0.0
    for d, q, gap in product([2, 3], [2, 3], [1, 2, 5]):
        for _ in range(8):
            # Four variables on a short circle. Half-turn symmetry only.
            a = rng.lognormal(0, 1.7, (d,) * 4)
            a += a.transpose(2, 3, 0, 1).copy()
            a /= a.sum()
            joint = margin(a, 0, 2)
            i0 = information(joint)
            h0 = entropy(margin(a, 0, 1, 2))
            h1 = entropy(margin(a, 0, 2, 3))
            h2 = entropy(margin(a, 0))
            conditional = h0 + h1 - entropy(joint) - entropy(a)
            residual = max(residual, abs(i0+2*(h0-h2)-entropy(a)-conditional))
            # Each band has two endpoint sites. Keep a bridge of 'gap' steps.
            k = rng.lognormal(0, 1, (d, d))
            k = k @ k.T + np.eye(d)
            lam, u = np.linalg.eigh(k)
            k = k / lam[-1]
            phi = abs(u[:, -1])
            pg = np.linalg.matrix_power(k, gap)
            pt = pg * phi[np.newaxis, :] / phi[:, np.newaxis]
            z = float((pg**2).sum())
            p1 = k * phi[np.newaxis, :] / phi[:, np.newaxis]
            # Reference on q+1 consecutive bands, arbitrary jointly tilted law.
            p = np.zeros((d*d,)*(q+1))
            for labels in np.ndindex(*p.shape):
                x, y = divmod(labels[0], d)
                out = (phi[x]**2) * p1[x, y]
                for state in labels[1:]:
                    a0, b0 = divmod(state, d)
                    out *= pt[y, a0] * p1[a0, b0]
                    y = b0
                p[labels] = out
            residual = max(residual, abs(float(p.sum())-1))
            nu = p * rng.lognormal(0, 1, p.shape)
            nu /= nu.sum()
            budget = q*log(z) + 2*kl(nu, p)
            for i in range(q):
                joint = margin(nu, i, i+1)
                pair = joint.reshape((d,)*4).sum(axis=(0, 3))
                dx = kl(pair, pair.sum(1, keepdims=True) * pt)
                dy = kl(pair, pair.sum(0, keepdims=True) * pt.T)
                dxy = kl(pair, pg**2 / z)
                defect = dx + dy + log(z) - information(pair)
                residual = max(residual, abs(defect-dxy))
                budget -= 2*information(joint)-information(pair)+dxy
                # Incorrect matrix square, even after normalizing its entries.
                wrong = pg @ pg
                sentinel = max(sentinel, abs(defect-kl(pair, wrong / wrong.sum())))
            minimum = min(minimum, budget)
    assert residual < 1e-10 and minimum >= -1e-10 and sentinel > 0.01
    print(f"sew, 96 laws: max error {residual:.3g}, min extra slack {minimum:.6g}, "
          f"matrix-square error up to {sentinel:.5g}")


def incidence(lengths, twists):
    """Build the twisted cubical cochain differential on a partially open box."""
    k = len(twists)
    d = len(twists[0])
    one = np.eye(d, dtype=complex)
    origin = (0,)*4
    sites = list(product(*(range(n) for n in lengths)))
    xs = {z: i for i, z in enumerate(sites)}

    def step(z, axis):
        a = list(z)
        a[axis] += 1
        if a[axis] < lengths[axis]:
            return tuple(a), one
        if axis >= k:
            return None, None
        a[axis] = 0
        return tuple(a), twists[axis]

    def s(i):
        return slice(d*i, d*(i+1))

    edges = {}
    for z, axis in product(sites, range(4)):
        if step(z, axis)[0] is not None:
            edges[z, axis] = len(edges)
    tree = set()
    for z in sites[1:]:
        axis = max(i for i in range(4) if z[i] > 0)
        a = list(z)
        a[axis] -= 1
        tree.add(edges[tuple(a), axis])
    count = len(edges)
    p = np.zeros((count*d, len(sites)*d), dtype=complex)
    faces = []
    for (z, i), index in edges.items():
        x, a = step(z, i)
        p[s(index), s(xs[z])] -= one
        p[s(index), s(xs[x])] += a
        for j in range(i+1, 4):
            y, b = step(z, j)
            if y is None:
                continue
            f = np.zeros((d, count*d), dtype=complex)
            f[:, s(index)] += one
            f[:, s(edges[x, j])] += a
            f[:, s(edges[y, i])] -= b
            f[:, s(edges[z, j])] -= one
            faces.append(f)
    h = np.zeros((k*d, count*d), dtype=complex)
    wraps = []
    for axis in range(k):
        z = origin
        for _ in range(lengths[axis]):
            e = edges[z, axis]
            h[s(axis), s(e)] = one
            z, _ = step(z, axis)
        wraps.append(e)
    free = sorted(set(range(count)) - tree - set(wraps))
    jj = [d*i+b for i in free for b in range(d)]
    ll = [d*i+b for i in wraps for b in range(d)]
    return p[:, d:], np.vstack(faces), h, jj, ll


def determinant():
    rng = np.random.default_rng(9190)
    rngc = lambda a, b: rng.standard_normal((a,b)) + 1j*rng.standard_normal((a,b))
    error = 0.0
    penalty = {k: [] for k in range(1, 4)}
    minimum = float("inf")
    ld = lambda x: float(np.linalg.slogdet(x)[1])
    adj = lambda x: x.conj().T
    for k, d, n in product([1,2,3], [2,3], [2,3]):
        z = np.linalg.qr(rngc(d,d))[0]
        twists = [z @ np.diag(np.exp(1j*rng.uniform(-2,2,d))) @ adj(z)
                  for _ in range(k)]
        lengths = (n,)*k + (2,)*(4-k)
        p, d1, h, j, l = incidence(lengths, twists)
        u, v = d1[:,j], d1[:,l]
        # Arbitrary positive row terms in addition to direct faces.
        row = rngc(7, d1.shape[0])/np.sqrt(d1.shape[0])
        rows = lambda m: m + adj(row) @ (row @ m)
        b = adj(u) @ rows(u)
        mixed = adj(u) @ rows(v)
        schur = np.eye(k*d)+adj(v)@rows(v)-adj(mixed)@np.linalg.solve(b, mixed)
        m = adj(d1) @ rows(d1) + p @ adj(p) + adj(h) @ h
        err = ld(m) - 2*ld(adj(p)@p) - ld(b) - ld(schur)
        error = max(error, abs(err), np.linalg.norm(d1@p), np.linalg.norm(h@p))
        penalty[k].append(ld(schur))
        # Tree/free injectivity with genuinely noncommuting connection.
        twists = [np.linalg.qr(rngc(d,d))[0] for _ in range(k)]
        _, d2, _, j, _ = incidence(lengths, twists)
        minimum = min(minimum, float(np.linalg.svd(d2[:,j], compute_uv=False)[-1]))
    assert error < 3e-9 and minimum > 1e-6
    assert max(map(abs, penalty[1])) < 1e-10
    assert min(penalty[2]+penalty[3]) > 0.01
    print(f"turns, 12 cases: max error {error:.3g}, min singular {minimum:.5g}, "
          f"omitted Schur cost up to {max(penalty[3]):.6g}")


def fourier():
    # omega-integral along an axis, using the even octant with [0,pi] substitution.
    z, w = roots_legendre(112)
    p = (z+1)*pi/2
    mass = 4*np.sin(p/2)**2
    w = w/2
    om = 2*np.arcsinh(np.sqrt(mass[:,None,None]+mass[None,:,None]+mass[None,None,:])/2)
    out = []
    for n in [6,12,24,48]:
        x = (np.einsum("i,j,k,ijk", w, w, w, np.exp(-n*om))*pi**2*n**3)
        out.append(x)
    assert abs(out[-1]-1) < 0.01
    print("axis Fourier coefficient, scaled:", [round(y,7) for y in out])


if __name__ == "__main__":
    sewing()
    determinant()
    fourier()
