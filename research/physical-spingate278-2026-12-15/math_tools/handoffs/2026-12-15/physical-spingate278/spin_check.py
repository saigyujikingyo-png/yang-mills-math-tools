"""Small finite checks for WSP, WB, WG and EX. No production ensemble."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import Counter
from itertools import product
from math import comb, pi

import numpy as np

rng = np.random.default_rng(276)
checks = Counter()


def verify(group, condition):
    if not condition:
        raise AssertionError(group)
    checks[group] += 1


def qunit():
    q = rng.normal(size=4)
    return q / np.linalg.norm(q)


def su2(q):
    w, x, y, z = q
    return np.array([[w + 1j*x, y + 1j*z], [-y + 1j*z, w - 1j*x]])


def rotation(q):
    a, v = q[0], q[1:]
    x, y, z = v
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return (2*a*a - 1)*np.eye(3) + 2*np.outer(v, v) + 2*a*cross


def sym_power(g, n):
    # Basis vector r is the normalized sum of weight-r binary tensors.
    a = np.zeros((2**n, n + 1))
    for i in range(2**n):
        r = i.bit_count()
        a[i, r] = comb(n, r)**(-0.5)
    t = np.array([[1.0]])
    for _ in range(n):
        t = np.kron(t, g)
    return a.T @ t @ a


def spin_checks():
    for n in range(1, 7):
        for _ in range(10):
            q = qunit()
            g, h = su2(q), su2(qunit())
            p = sym_power(g, n)
            t = np.arccos(q[0])
            verify("symmetric powers", np.allclose(p @ sym_power(h, n), sym_power(g @ h, n)))
            verify("symmetric powers", np.allclose(p.conj().T @ p, np.eye(n + 1)))
            verify("symmetric powers", abs(p.trace() - np.sin((n+1)*t)/np.sin(t)) < 1e-11)
    nodes, weights = np.polynomial.legendre.leggauss(240)
    margins = []
    for kappa in (0.0, 0.1, 1.0, 6.0, 40.0, 500.0, 1.0e4):
        radius = (1+kappa)**(-0.5)
        angle = radius*(nodes+1)/2
        base = weights*np.sin(angle)**2
        for n in (1, 2, 3, 4, 6, 10, 20, 33, 64, 97, 160):
            char = np.sin((n+1)*angle)/((n+1)*np.sin(angle))
            f = base @ char / base.sum()
            margin = (1-abs(f))/min(1, n*(n+2)*radius**2/4)
            margins.append(margin)
            verify("cap lower bound", margin > 0.001)
        # Conditional derivative of translated density along a great circle.
        angle = (nodes+1)*pi/2
        prob = weights*np.sin(angle)**2*np.exp(kappa*(np.cos(angle)-1))
        mean = (prob @ np.cos(angle))/prob.sum()
        fisher = kappa**2*(prob @ (np.sin(angle)**2))/(3*prob.sum())
        verify("one-link Ward identity", abs(fisher-kappa*mean) < 1e-6*(1+kappa))
    print(f"Smallest tested normalized cap margin  {min(margins):.6g}")


def trace_checks():
    for size in (2, 4, 9, 16):
        for _ in range(25):
            h = rng.normal(size=(size, size)) + 1j*rng.normal(size=(size, size))
            h = (h+h.conj().T)/(2*size**0.5)
            x = rng.normal(size=(size, size)) + 1j*rng.normal(size=(size, size))
            x = x.conj().T @ x
            x /= np.linalg.eigvalsh(x)[-1]
            eigen, vectors = np.linalg.eigh(h)
            f0 = np.exp(eigen).sum()
            d0 = -np.real(np.diag(vectors.conj().T @ x @ vectors) @ np.exp(eigen))
            f1 = np.exp(np.linalg.eigvalsh(h-x)).sum()
            verify("trace recursion", f1 <= f0 + (1-np.exp(-1))*d0 + 1e-11)


def shift(point, axis, length):
    v = list(point)
    v[axis] += length
    return tuple(v)


def add(p, d, periods):
    return tuple((a+b) % n for a, b, n in zip(p, d, periods))


def translate(base, offset, periods):
    return add(base+(0,)*(4-len(base)), offset, periods)


def width(offsets, r, periods):
    return next(q for q in range(1, len(offsets)+1) if all(
        add(d, (0, q, 0, 0), periods) != offsets[r] for d in offsets))


def select_anchors(points, b, offsets, r, q, periods):
    forbidden = set()
    for d in offsets:
        for j in (0, q):
            diff = tuple((a-c) % m for a, c, m in zip(offsets[r], shift(d, 1, j), periods))
            forbidden.add(diff)
            forbidden.add(tuple(-c % m for c, m in zip(diff, periods)))
    for a in range(4):
        for h in (-1, 1):
            forbidden.add(tuple(c % m for c, m in zip(shift((0,)*4, a, h), periods)))
    for h in range(-2*b, 2*b+1):
        forbidden.add((0, h % periods[1], 0, 0))
    banned = set()
    anchors = []
    for y in points:
        v = y+(0,)*(4-len(y))
        if v not in banned:
            anchors.append(y)
            banned.update(add(v, diff, periods) for diff in forbidden)
    verify("greedy anchor count", len(anchors)*(8*b+10) >= len(set(points)))
    return anchors


def blocked_origins(private, offsets, periods, dim):
    blocked = set()
    for y, d in product(private, offsets):
        v = tuple((a-b) % m for a, b, m in zip(y, d, periods))
        if all(a == 0 for a in v[dim:]):
            blocked.add(v[:dim])
    return blocked


def loop(y, q):
    # Each step is (positive-edge origin, coordinate, orientation).
    yield (y, 0, 1)
    for j in range(q):
        yield (shift(shift(y, 0, 1), 1, j), 1, 1)
    yield (shift(y, 1, q), 0, -1)
    for j in reversed(range(q)):
        yield (shift(y, 1, j), 1, -1)


def route(x, y, side, b, blocked):
    p = x
    for axis in range(len(x)):
        step = 1 if y[axis] >= p[axis] else -1
        while p[axis] != y[axis]:
            target = shift(p, axis, step)
            positive = p if step > 0 else target
            if axis == 0 and positive in blocked:
                low = min(p[1], side-1-b)
                level = next(h for h in range(low, low+b+1)
                             if shift(positive, 1, h-p[1]) not in blocked)
                detour = 1 if level > p[1] else -1
                while p[1] != level:
                    v = shift(p, 1, detour)
                    yield (p if detour > 0 else v, 1, detour)
                    p = v
                v = shift(p, 0, step)
                yield (p if step > 0 else v, 0, step)
                p = v
                while p[1] != target[1]:
                    v = shift(p, 1, -detour)
                    yield (p if detour < 0 else v, 1, -detour)
                    p = v
            else:
                yield (positive, axis, step)
            p = target


def path_checks():
    detours = 0
    for dim, b in product((2, 3, 4), (1, 2, 3, 5)):
        side = 16*b
        periods = tuple(3*side+i for i in range(4))
        clustered = [(0, i, 0, 0) for i in range(b)]
        wrapped = [(0, (-i) % periods[1], 0, 0) for i in range(b)]
        scattered = [tuple(int(rng.integers(p)) for p in periods) for _ in range(b)]
        for offsets, r in ((clustered, b-1), (wrapped, 0), (scattered, 0)):
            q = width(offsets, r, periods)
            points = [tuple(int(v) for v in rng.integers(2*b, side-2*b, size=dim))
                      for _ in range(100)]
            anchors = select_anchors(points, b, offsets, r, q, periods)
            private = {translate(y, offsets[r], periods) for y in anchors}
            blocked = blocked_origins(private, offsets, periods, dim)
            for y in anchors:
                hits = [(i, p) for i, d in enumerate(offsets)
                        for p, a, orient in loop(y, q)
                        if a == 0 and translate(p, d, periods) in private]
                verify("unique private link", hits == [(r, y)])
            for i in range(12):
                x = anchors[i % len(anchors)] if i % 2 else tuple(
                    int(v) for v in rng.integers(0, side, size=dim))
                y = anchors[(i+1) % len(anchors)]
                path = list(route(x, y, side, b, blocked))
                detours += int(len(path) > sum(abs(a-c) for a, c in zip(x, y)))
                p = x
                for v, a, move in path:
                    u = shift(v, a, 1)
                    if p != (v if move > 0 else u):
                        raise AssertionError("disconnected route")
                    if a == 0 and any(translate(v, d, periods) in private for d in offsets):
                        raise AssertionError("route uses a private link")
                    p = u if move > 0 else v
                    if not all(0 <= h < side for h in p):
                        raise AssertionError("route exits box")
                verify("transport routes", p == y)
    verify("route with detour", detours > 0)
    print(f"Routes with nonempty detour            {detours}")


def laplacian_checks():
    # Two shifted spin-one copies reuse the same set of physical links.
    side = 7
    periods = (19, 19, 19, 19)
    offsets = [(0, 0, 0, 0), (0, 1, 0, 0)]
    anchors = [(0, 1), (2, 1), (4, 2), (5, 3)]
    q = width(offsets, 1, periods)
    private = {translate(y, offsets[1], periods) for y in anchors}
    blocked = blocked_origins(private, offsets, periods, 2)
    vertices = list(product(range(side), repeat=2))
    slices = {v: slice(9*i, 9*i+9) for i, v in enumerate(vertices)}
    links = {}
    edges = {}
    lap = np.zeros((9*side**2, 9*side**2))
    for v, a in product(vertices, range(2)):
        u = shift(v, a, 1)
        if u not in slices:
            continue
        matrices = []
        for d in offsets:
            key = (translate(v, d, periods), a)
            if key not in links:
                links[key] = rotation(qunit())
            matrices.append(links[key])
        w = np.kron(*matrices)
        edges[v, a] = w
        lap[slices[v], slices[v]] += np.eye(9)
        lap[slices[u], slices[u]] += np.eye(9)
        lap[slices[v], slices[u]] -= w
        lap[slices[u], slices[v]] -= w.T
        fixed = np.eye(3).ravel()
        verify("coincident-slot invariant", np.allclose(np.kron(matrices[0], matrices[0]) @ fixed, fixed))

    def matrix(path, loads):
        mat = np.eye(9)
        for v, a, orient in path:
            w = edges[v, a]
            mat = mat @ (w if orient > 0 else w.T)
            loads[v, a] += len(path)
        return mat

    squares = {}
    loop_load, path_load = Counter(), Counter()
    for y in anchors:
        diff = np.eye(9)-matrix(list(loop(y, q)), loop_load)
        squares[y] = diff.T @ diff
    lower = np.inf
    for x in vertices:
        local = np.zeros((9, 9))
        for y in anchors:
            transport = matrix(list(route(x, y, side, 2, blocked)), path_load).T
            local += transport.T @ squares[y] @ transport
        lower = min(lower, np.linalg.eigvalsh(local)[0])
    upper = max(np.linalg.eigvalsh(z)[-1] for z in squares.values())
    scalar = 2*(len(vertices)*max(loop_load.values())+upper*max(path_load.values()))
    root = np.linalg.eigvalsh(lap)[0]
    verify("WSP10 with counted loads", 0 < lower/scalar <= root+1e-11)
    print(f"Two-slot sample bound and eigenvalue   {lower/scalar:.7g}  {root:.7g}")


def probability_checks():
    def h2(p, q):
        return np.sum((np.sqrt(p)-np.sqrt(q))**2)

    for _ in range(32):
        pair = rng.random((2, 5, 7, 3))
        pair[0, 0] = 0
        pair[1, 2, 1] = 0
        pair /= pair.sum(axis=(1, 2, 3), keepdims=True)
        p, q = pair
        delta = np.divide(p-q, p+q, out=np.zeros_like(p), where=p+q > 0)
        opt = np.sum(delta**2*(p+q))
        verify("WB7 variational test", h2(p, q)-1e-12 <= opt <= 2*h2(p, q)+1e-12)
        verify("WB7 weighted numerator", abs(opt - np.sum(delta*(p-q))) < 1e-12)
        value = 0.0
        for i in range(3):
            ps = p.sum(axis=tuple(range(i+1, 3)))
            qs = q.sum(axis=tuple(range(i+1, 3)))
            a, b = ps.sum(axis=-1), qs.sum(axis=-1)
            for ix in np.ndindex(a.shape):
                if a[ix]*b[ix] > 0:
                    value += np.sqrt(a[ix]*b[ix])*h2(ps[ix]/a[ix], qs[ix]/b[ix])
        verify("WB13 conditional chain", abs(value-h2(p, q)) < 1e-12)
        probs = rng.random((5, 7, 17))
        probs /= probs.sum(axis=-1, keepdims=True)
        f = np.sqrt(probs)
        v = np.mean(np.sum((f-f.mean(axis=(0, 1)))**2, axis=-1))
        m = np.mean(np.sum((f-np.sqrt(probs.mean(axis=(0, 1))))**2, axis=-1))
        vi = sum(np.mean(np.sum((f-f.mean(axis=i, keepdims=True))**2, axis=-1)) for i in (0, 1))
        verify("WB6 mean and tensor variance", v <= m+1e-12 and m <= 2*v+1e-12 and v <= vi+1e-12)

        a = rng.random((8, 8))
        heat = a @ a.T
        heat /= np.linalg.eigvalsh(heat)[-1]
        g = rng.uniform(-1, 1, size=(8, 8, 8))
        mass = heat[:, :, None]*heat[None, :, :]
        v = np.sum(g*mass, axis=1)
        two = heat @ heat
        z = np.trace(two @ two)
        square = np.sum(g**2*mass*two[:, None, :])
        verify("WG3 reflected arm", np.linalg.norm(v, 2)**2 <= np.sum(v*v)+1e-10
               and np.sum(v*v) <= square+1e-10)
        verify("WG3 denominator", abs(np.sum(mass*two[:, None, :])-z) < 1e-10)


def counterexamples():
    t = -1+(np.arange(8192)+0.5)/4096
    for m in (2, 8, 32, 128):
        table = np.cos(np.pi*t[:, None]*np.arange(1, m+1))
        gram = table.T @ table / len(t)
        verify("EX2 orthogonal responses", np.max(np.abs(gram-0.5*np.eye(m))) < 1e-11)
        tv = np.mean(np.abs(table))/2
        verify("EX2 collective TV", abs(tv-1/pi) < 0.0001)
        print(f"EX2 m={m:3d}   scalar variance <= {0.5/m:.7f}   TV {tv:.7f}")
    pair = np.empty((len(t), 2, 2))
    for a, b in product(range(2), repeat=2):
        pair[:, a, b] = (1+(-1)**(a+b)*t)/4
    verify("EX3 fair marginals", np.allclose(pair.sum(axis=1), 0.5)
           and np.allclose(pair.sum(axis=2), 0.5))
    verify("EX3 joint TV", abs(np.abs(pair-0.25).sum()/(2*len(t))-0.25) < 1e-12)
    for ell in (4, 8, 16):
        rare = 2-2*t <= 1/ell**2
        verify("EX4 selected cap", rare.max() and abs(rare.mean()-1/(4*ell**2)) < 1e-12)


def variation_checks():
    # Two Cartesian coordinates of Haar on S^3 are uniform on the disk.
    nodes, weights = np.polynomial.legendre.leggauss(80)
    phi = (np.arange(256)+0.5)*(2*pi/256)
    r = np.sqrt((1+nodes)/2)[:, None]
    x, y = (r*np.cos(phi)).ravel(), (r*np.sin(phi)).ravel()
    base = np.repeat(weights/512, 256)
    label = (4*(x > 0) + 2*(y > 0) + (x*x+y*y > 0.5)).astype(int)
    for kappa in (0.7, 3., 12., 50.):
        z_norm = base @ np.exp(kappa*(x-1))
        previous = None
        for delta in (0.12, 0.06, 0.03):
            roots, slopes = [], []
            for t in (-0.5, 0., 0.5):
                c, s = np.cos(delta*t), np.sin(delta*t)
                u = c*x+s*y
                w = base*np.exp(kappa*(u-1))/z_norm
                z = kappa*delta*(c*y-s*x)
                zp = -kappa*delta**2*u
                zpp, zppp = -delta**2*z, -delta**2*zp
                fourth = w @ (z**4 + 6*z**2*zp + 3*zp**2 + 4*z*zpp + zppp)
                verify("WG7 fourth derivative", abs(fourth) < 1e-10)
                verify("WG5 normalization", abs(w.sum()-1) < 1e-11 and abs(w @ z) < 1e-11)
                prob = np.bincount(label, weights=w)
                deriv = np.bincount(label, weights=w*z)
                roots.append(np.sqrt(prob))
                slopes.append(deriv/(2*np.sqrt(prob)))
                energy = 0.
                last = np.zeros(len(x))
                for depth in (1, 2, 3):
                    group = label >> (3-depth)
                    score = (np.bincount(group, weights=w*z)/np.bincount(group, weights=w))[group]
                    energy += w @ ((score-last)**2)
                    last = score
                verify("WG11 conditional score", abs(energy - np.sum(deriv**2/prob)) < 1e-11)
            difference = roots[2]-roots[0]
            error = np.array([np.linalg.norm(difference-slopes[index]) for index in (0, 1)])
            if previous is not None:
                verify("WG10 endpoint and midpoint orders", np.all(error < previous*[0.35, 0.18]))
            previous = error


if __name__ == "__main__":
    spin_checks()
    trace_checks()
    path_checks()
    laplacian_checks()
    probability_checks()
    counterexamples()
    variation_checks()
    print(f"Passed {sum(checks.values())} finite checks across {len(checks)} groups.")
