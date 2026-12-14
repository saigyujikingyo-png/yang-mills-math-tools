"""Read-only checks for audit 100. No external data or saved Wilson fields."""
import os
for env in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"

from fractions import Fraction as F
from itertools import product, combinations
from math import pi
import json

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, k1
import rate_checks


def close(x, y, tol=3e-10):
    err = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    if not err < tol:
        raise ArithmeticError((err, tol))


def step(x, i, dx=1):
    y = list(x)
    y[i] += dx
    return tuple(y)


def box(shape):
    return list(product(*(range(k) for k in shape)))


def internal_edges(points):
    support = set(points)
    return [(x, i) for x in points for i in range(4) if step(x, i) in support]


def boundary_faces(x, i):
    for j in range(4):
        if i != j:
            a, b = sorted((i, j))
            yield x, a, b
            yield step(x, j, -1), a, b


def curl_row(p):
    x, a, b = p
    return [((x, a), 1), ((step(x, a), b), 1),
            ((step(x, b), a), -1), ((x, b), -1)]


def gauss_inverse(matrix):
    """Exact rational inverse and determinant of an SPD integer matrix."""
    n = len(matrix)
    rows = [[F(int(a)) for a in row] + [F(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    det = F(1)
    for i in range(n):
        scale = rows[i][i]
        assert scale > 0
        det *= scale
        rows[i] = [x / scale for x in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                rows[j] = [x - rows[j][i] * y
                           for x, y in zip(rows[j], rows[i])]
    return np.array([r[n:] for r in rows], dtype=object), det


def gaussian_box(q):
    """Independent build of the zero-extended curl, forest gauge and transverse trace."""
    points = box([q] * 4)
    edges = internal_edges(points)
    v, r = len(points), len(edges)
    vertex = {x: i for i, x in enumerate(points)}
    edge = {e: i for i, e in enumerate(edges)}
    faces = sorted({p for e in edges for p in boundary_faces(*e)})
    d = np.zeros((r, v), dtype=np.int64)
    c = np.zeros((len(faces), r), dtype=np.int64)
    lap = 8 * np.eye(r, dtype=np.int64)
    for k, (x, i) in enumerate(edges):
        d[k, vertex[x]] = -1
        d[k, vertex[step(x, i)]] = 1
        for j in range(4):
            for direction in (1, -1):
                e = (step(x, j, direction), i)
                if e in edge:
                    lap[k, edge[e]] -= 1
    for j, face in enumerate(faces):
        for e, sign in curl_row(face):
            if e in edge:
                c[j, edge[e]] = sign
    sizes = np.sum(abs(c), axis=1)
    assert set(sizes) == {1, 4}
    assert np.array_equal(d @ d.T + c.T @ c, lap)
    assert not np.any(c[sizes == 4] @ d)
    assert np.any(c[sizes == 1] @ d)
    # The boundary gauge cannot simply be discarded in the conditional Hessian.
    interior = [x for x in points if all(0 < j < q - 1 for j in x)]
    ix = [vertex[x] for x in interior]
    assert not np.any(c @ d[:, ix])
    p = np.eye(r) - d[:, 1:] @ np.linalg.solve(d[:, 1:].T @ d[:, 1:], d[:, 1:].T)
    close(p @ p, p)
    close(p @ d, 0)
    close(p.trace(), r - v + 1)
    close(.75 * r - p.trace(), q**3 - 1)
    hessian = c.T @ c
    cov = None
    for axis in (0, 2):
        tree = {edge[step(x, axis, -1), axis] for x in interior}
        free = sorted(set(range(r)) - tree)
        block = hessian[np.ix_(free, free)]
        np.linalg.cholesky(block)
        candidate = p[:, free] @ np.linalg.solve(block, p[free, :])
        if cov is not None:
            close(candidate, cov)
        cov = candidate
    gap = cov - p @ np.linalg.solve(lap, p)
    assert np.linalg.eigvalsh(gap)[0] > -1e-9
    out = dict(q=q, vertices=v, edges=r, cycles=r-v+1, gauge_directions=len(interior),
               mixed=int(np.count_nonzero(sizes == 1)),
               trace_density=round(cov.trace() / v, 12),
               projection_trace_loss=q**3-1)
    out.update(rate_checks.check_spectrum(c, sizes, cov, q, close))
    if q == 2:
        # Recover both projectors on the smallest genuine 4D cube in exact arithmetic.
        c_inv, det = gauss_inverse(hessian)
        d_inv, _ = gauss_inverse(d[:, 1:].T @ d[:, 1:])
        proj = np.eye(r, dtype=int) - d[:, 1:] @ d_inv @ d[:, 1:].T
        assert np.array_equal(proj @ proj, proj)
        exact = (proj @ c_inv).trace() / v
        assert exact == F(1399, 11088)
        assert det == 96721982998614817282593
        close(cov.trace() / v, float(exact))
        out["exact_density"] = str(exact)
        out["conditional_determinant"] = str(det)
    return out


def pivot_test(shape):
    vertices = box(shape)
    edges = internal_edges(vertices)
    parent = {(step(y, i, -1), i) for y in vertices if any(y)
              for i in [max(j for j in range(4) if y[j])]}
    assert len(parent) == len(vertices) - 1
    pivots = set()
    for x, i in edges:
        if (x, i) in parent:
            continue
        j = max(k for k in range(4) if x[k])
        assert j > i
        low = step(x, j, -1)
        p = (low, i, j)
        assert p not in pivots
        pivots.add(p)
        assert (low, j) in parent and (step(low, i), j) in parent
        row = dict(curl_row(p))
        assert row[x, i] == -1 and row[low, i] == 1
        assert sum(low) < sum(x)
    assert len(pivots) == len(edges) - len(vertices) + 1
    return len(pivots)


def coarea_test():
    # A disconnected set and a thin set give high boundary-to-volume ratios.
    points = box((6, 6, 5, 4))
    sets = [{x for x in points if x[0] in (0, 1, 4, 5)},
            {x for x in points if sum(x) % 2},
            {x for x in points if x[1] + x[3] < 6 and x[0] > 0}]
    out = []
    for s in sets:
        es = internal_edges(sorted(s))
        bd = sum(step(x, i, u) not in s for x in s for i in range(4) for u in (1, -1))
        assert len(es) == 4*len(s) - bd//2
        left = set(s)
        components = 0
        while left:
            components += 1
            queue = [left.pop()]
            while queue:
                x = queue.pop()
                for i in range(4):
                    for direction in (1, -1):
                        y = step(x, i, direction)
                        if y in left:
                            left.remove(y)
                            queue.append(y)
        k = len(es) - len(s) + components
        assert k == 3 * len(s) - bd//2 + components
        assert components <= bd
        out.append([len(s), bd, components, k])
    return out


def frequency():
    # Unnormalised time generator, each of the eight oriented jumps has rate one.
    g, err = quad(lambda t: i0e(2*t)**4, 0, np.inf, epsabs=1e-13, epsrel=1e-13)
    assert err < 1e-12
    close(g, .1549333902310602, 1e-13)
    basis = np.eye(3)
    ad = np.array([np.cross(2*b, basis).T for b in basis])
    casimir = -sum(a@a for a in ad)
    close(casimir, 8*np.eye(3))
    assert np.linalg.matrix_rank(np.stack([a@basis[0] for a in ad])) == 2
    circle = [1j*np.diag(v) for v in basis]
    bracket = np.stack([x@y-y@x for x in circle for y in circle])
    assert not np.any(bracket)
    for phase in product((0., .41, 1.7), repeat=4):
        if not any(phase):
            continue
        h = np.exp(1j*np.array(phase))-1
        lam = np.vdot(h, h).real
        curl = np.array([h[i]*np.eye(4)[j]-h[j]*np.eye(4)[i]
                         for i, j in combinations(range(4), 2)])
        proj = curl@curl.conj().T/lam
        close(proj @ proj, proj)
        close(proj.trace(), 3)
        close(curl.conj().T @ curl+np.outer(h,h.conj()), lam*np.eye(4))
        for n in (1, 3, 17):
            gn = (1-(1-lam/16)**n)/lam
            close(np.eye(4)-gn*(np.outer(h,h.conj())+curl.conj().T@curl),
                  (1-lam/16)**n*np.eye(4))
    for mass in (0., 24*g):
        for t in (.2, 1.3, 5.):
            # Laplace transform of the cumulative measure in (L2).
            integral = quad(lambda x: t*x*x*np.exp(-t*(x+mass))/(32*pi**2),
                            0, np.inf, epsabs=1e-14)[0]
            close(integral, np.exp(-t*mass)/(4*pi*t)**2, 1e-12)
        for r in (.5, 2.):
            green = quad(lambda t: np.exp(-r*r/(4*t)-mass*t)/(4*pi*t)**2,
                         0, np.inf, epsabs=1e-14)[0]
            v = np.sqrt(mass)*r
            close(green, (v*k1(v) if v else 1)/(4*pi*pi*r*r), 1e-12)
    return dict(g4=round(g, 14), su2_adjoint_energy=round(24*g, 13),
                su2_min_orbit=2, zero_abelian_adjoint_energy=int(np.linalg.norm(bracket)))


def matrix_checks():
    rng = np.random.default_rng(190114)
    # (L4) also holds for non-self-adjoint blocks, with offset chosen adversarially.
    d, n = 3, 10
    a = rng.normal(size=(n*d, n*d))
    trace_norm = lambda b: np.linalg.svd(b, compute_uv=False).sum()
    ratios = []
    for off in range(n):
        value = sum(trace_norm(a[d*i:d*(i+1), d*j:d*(j+1)])
                    for i in range(n) for j in [(i+off) % n])
        ratios.append(value/trace_norm(a))
    assert max(ratios) < 1
    # Equality is possible on a block shift.
    shift = np.kron(np.roll(np.eye(n), 1, axis=1), np.eye(d))
    close(trace_norm(shift), n*d)
    # Modulus/angle energy, the IMS identity, and a counterexample to radial-only counting.
    for _ in range(80):
        x, y = rng.normal(size=(2, 3))
        u, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        r, s = np.linalg.norm(x), np.linalg.norm(y)
        energy = np.linalg.norm(x-u@y)**2
        close(energy, (r-s)**2+r*s*np.linalg.norm(x/r-u@y/s)**2)
        weights = rng.normal(size=(2, 7))
        weights /= np.linalg.norm(weights, axis=1)[:, None]
        f, g = weights
        joined = sum(np.linalg.norm(b*x-c*u@y)**2 for b,c in zip(f,g))
        close(joined, energy+np.linalg.norm(f-g)**2*x@(u@y))
    assert np.dot(np.array([1,1]),np.array([1,-1])) == 0
    assert np.dot(np.abs([1,1]),np.abs([1,-1])) == 2
    return round(float(max(ratios)), 10)


def main():
    if not __debug__:
        raise RuntimeError("assertions must remain enabled")
    tests = [gaussian_box(q) for q in (2,3,4)]
    densities = [x["trace_density"] for x in tests]
    normal = frequency()
    assert 0 < densities[0] < densities[1] < densities[2] < 3*normal["g4"]
    shapes = [(1,1,1,1), (1,3,2,5), (2,2,2,2), (5,4,3,7)]
    data = dict(conditional_boxes=tests, triangular_pivots=[pivot_test(s) for s in shapes],
                masks=coarea_test(), normalisation=normal,
                rate=rate_checks.run(close),
                largest_matched_trace_ratio=matrix_checks())
    print(json.dumps(data, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
