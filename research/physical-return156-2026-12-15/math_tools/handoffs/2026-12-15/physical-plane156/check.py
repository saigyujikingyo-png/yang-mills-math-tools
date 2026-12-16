"""Deterministic finite controls for PL156. No external data or file writes."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, expm1, log, log1p, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import betainc, ive

power = np.linalg.matrix_power


def close(x, y, tol=4e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def ordered_faces(shape):
    """Check both first-edge support and periodic translation at every new line."""
    n1, n2, n3 = shape
    vertices = list(product(*(range(n) for n in shape)))
    edges = {(x, j) for x in vertices for j in range(3) if not any(x[:j])}

    def shift(x, j, delta=1):
        return x[:j]+((x[j]+delta) % shape[j],)+x[j+1:]

    def lines():
        for y in range(1, n2):
            yield 2, 1, (0, y, 0)
        for x in range(1, n1):
            for z in range(n3):
                yield 1, 0, (x, 0, z)
            for y in range(n2):
                yield 2, 0, (x, y, 0)

    volume = n1*n2*n3
    assert len(edges) == volume+n2*n3+n3
    count = 0
    for j, k, origin in lines():
        assert {(shift(x, j), i) for x, i in edges} == edges
        for l in range(shape[j]):
            x = shift(origin, j, l)
            y = shift(x, k, -1)
            assert {(y, j), (y, k), (shift(y, j), k)} <= edges
            assert (x, j) not in edges
            edges.add((x, j))
            count += 1
    assert count == 2*volume-n2*n3-n3
    assert len(edges) == 3*volume
    return count


def audit():
    kappa = exp(-1.5)/125
    assert kappa > 1/600
    close((1/25)**1.5*exp(-37.5/25), kappa)
    assert 2*Q(8, 3)*2048 == Q(2**15, 3)
    assert Q(45, 1024)*4 == Q(45, 512)*2 == Q(45, 256)
    nfaces = sum(ordered_faces(shape) for shape in ((4, 4, 4), (4, 6, 8), (8, 4, 6)))
    t = np.geomspace(1e-8, 1e7, 241)
    assert np.min(t*t/np.hypot(1, t)-np.arctan(t)**2) >= -1e-14
    # The two eigenbases need not commute. Both matrices have a null mode.
    b = np.array([[1, 2, 3], [3, 3, 3]], dtype=object)
    c = np.array([[2, 0, 1], [1, 2, 3]], dtype=object)
    b, c = b.T@b, c.T@c
    assert (b@c != c@b).any()
    for n in (4, 7, 21):
        z = [np.trace(power(c, i)@power(b, n-i)) for i in range(n+1)]
        assert all(v*v <= u*w for u, v, w in zip(z, z[1:], z[2:]))
    print("PL1-3   RX8-10/15-18/32", nfaces, "edges, kappa", kappa)


def scalar_checks():
    for beta in (.1, 1., 4., 8., 32., 100., 500., 2000.):
        c = 2*ive(1, beta)/beta
        norm = quad(lambda t: (2/pi)*np.sin(t)**2*exp(-beta*(1-np.cos(t))),
                    0., pi, epsabs=1e-14)[0]
        close(c, norm, 1.e-12)
        c6 = 2*ive(1, 6*beta)/(6*beta)
        c12 = 2*ive(1, 12*beta)/(12*beta)
        a6 = ive(2, 6*beta)/ive(1, 6*beta)
        cost = 3*(beta*(2-a6**4-a6**2)+log(c*c12/c6**2))
        assert cost <= 4.5*(1+log(6))
        ell = -log(c)
        if ell >= 1:
            haar = betainc(1.5, 1.5, min(1., ell/beta))
            assert haar <= exp(2)*ell**1.5*c
            half = 4*ive(1, beta/2)/beta
            assert half <= 2**1.5*c
        bound = 729/(2*pi*beta)*(-expm1(-beta/27))
        for d in (1, 2, 7):
            actual = quad(lambda t: 27/(4*pi)*abs(np.sin(d*t))*np.sin(t)*
                          exp(-beta*(1-np.cos(t))/54), 0., pi,
                          points=np.arange(1, d)*pi/d)[0]
            assert actual <= bound+1.e-11
    close(cost, 4.5*(1+log(3)), 2.e-4)
    # Extremely large parameters are handled on the logarithmic scale only.
    # This checks PL9-11 arithmetic, not continuum or thermal asymptotics.
    for log_beta in (240., 400., 600.):
        ell = 1.5*log_beta
        log_v = 3*exp(log_beta)
        for q in (1, 2):
            w = .5*ell-4*q*log(125*exp(1.5))
            assert w >= ell/4
            length = ceil(sqrt(60*(log(6)+log_v)/w))
            assert -w*length*length/6 + log_v <= -8.99*log_v
    print("PL9h/12 SU(2) Haar, character bounds and scaling constants")


def neighbor(point, axis, period):
    return point[:axis]+((point[axis]+1) % period,)+point[axis+1:]


def rank(num_vertices, edges):
    parent = list(range(num_vertices))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    count = 0
    for a, b in edges:
        u, v = root(a), root(b)
        if u != v:
            parent[v] = u
            count += 1
    return count


def motifs():
    """All colorings of a 3-cube. Verify whole lines and forest ranks on a torus."""
    sides = list(product((0, 1), repeat=3))
    faces = [(x, j) for x in sides for j in range(3) if not x[j]]
    incident = [sum(1 << i for i, (u, j) in enumerate(faces)
                    if x == u or x == neighbor(u, j, 2)) for x in sides]
    assert len(faces) == 12 and all(g.bit_count() == 3 for g in incident)
    n = 4
    vertices = {x: i for i, x in enumerate(product(range(n), repeat=3))}
    v = len(vertices)
    lines = [[] for _ in faces]
    for x, a in vertices.items():
        for j in range(3):
            pos = tuple(0 if i == j else t % 2 for i, t in enumerate(x))
            lines[faces.index((pos, j))].append((a, vertices[neighbor(x, j, n)]))
    for family in lines:
        assert len(family) == v//4
        assert {x for x, _ in family} == {y for _, y in family}
    tree_edges = []
    for corner in vertices:
        labels = []
        for pos, j in faces:
            cell_vertex = tuple((a+b) % n for a, b in zip(corner, pos))
            labels.append(3*vertices[cell_vertex]+j)
        tree_edges.extend(zip(labels, labels[1:]))
    assert len(tree_edges) == 11*v and rank(3*v, tree_edges) == 3*v-1
    least_overlap, least_rank_sum = 8, 2*v
    for mask in range(1 << 12):
        overlap = sum(0 < (mask & g) < g for g in incident)
        edges = [[], []]
        for i, e in enumerate(lines):
            edges[(mask >> i) & 1].extend(e)
        sets = [{x for x, _ in e} for e in edges]
        assert len(sets[0] & sets[1])*8 == v*overlap
        total = sum(rank(v, e) for e in edges)
        assert total*n*8 >= (n-1)*v*(8+overlap)
        if mask not in (0, (1 << 12)-1):
            least_overlap = min(least_overlap, overlap)
            least_rank_sum = min(least_rank_sum, total)
    assert least_overlap == 2
    print("PL7-9   4096 motifs, minimum mixed vertices", least_overlap,
          "minimum r(J)+r(Jc)", least_rank_sum, "on", v, "sites")
    print("PL11a-b edge comparison trees, rank", rank(3*v, tree_edges))


def block_counts():
    """Two intervals of lengths 2 and 4 in each direction. Both wrap faces count."""
    length, n = 2, 6
    vertices = list(product(range(n), repeat=3))

    def block(x):
        return sum((1 << j) for j, a in enumerate(x) if a >= length)

    bits = [1 << block(x) for x in vertices]
    at = {x: i for i, x in enumerate(vertices)}
    pairs = [(i, at[neighbor(x, j, n)]) for i, x in enumerate(vertices)
             for j in range(3) if x[j] in (length-1, n-1)
             and all(x[k] in (0, length) for k in range(3) if k != j)]
    assert len(pairs) == 24
    cubes = []
    for x in vertices:
        starts = {(x[0]+a[0], x[1]+a[1], x[2]+a[2])
                  for a in product((0, 1), repeat=3) if sum(a) < 3}
        cubes.append({at[tuple(t % n for t in y)] for y in starts})
    costs = []
    masks = {}
    for m in range(256):
        color = [bool(m & b) for b in bits]
        walls = sum(1 << j for j, (x, y) in enumerate(pairs) if color[x] != color[y])
        mixed = sum(1 << j for j, s in enumerate(cubes) if len({color[z] for z in s}) > 1)
        assert 3*mixed.bit_count() >= length*length*walls.bit_count()
        costs.append((walls.bit_count(), mixed))
        masks.setdefault(walls, []).append(m)
    assert all(len(p) == 2 and p[1] == 255-p[0] for p in masks.values())
    for d, mask in costs:
        for e, other in costs:
            assert 6*(mask | other).bit_count() >= length*length*(d+e)
    for w in (.2, 1., 6.):
        actual = sum(exp(-w*(a | b).bit_count()) for d, a in costs for e, b in costs if d+e)
        coarse = 4*expm1(48*log1p(exp(-w*length*length/6)))
        assert actual <= coarse
    print("PL10-11 65536 block pairs, unequal interval lengths and wrap faces")


def reflection():
    rng = np.random.default_rng(156)
    for n in (4, 6, 8):
        mats = [rng.uniform(.1, .8, (5, 5)) for _ in range(n)]
        assert max(np.linalg.norm(h-h.T) for h in mats) > .1
        original = np.trace(np.linalg.multi_dot(mats))
        disseminated = sum(log(np.trace(power(h.T@h, n//2))) for h in mats)/n
        assert log(original) < disseminated
        for h in mats:
            close(np.trace(power(h.T@h, n//2)), np.linalg.svd(h, compute_uv=False) @
                  np.linalg.svd(h, compute_uv=False)**(n-1))
    print("PL7     nonsymmetric transfer layers")


def twisted_cubes():
    """A single partial point rotation changes just one edge of the chosen square."""
    rng = np.random.default_rng(9156)
    def multiply(x, y):
        r, s = x[..., 1:], y[..., 1:]
        return np.concatenate([x[..., :1]*y[..., :1]-(r*s).sum(axis=-1, keepdims=True),
                               x[..., :1]*s+y[..., :1]*r+np.cross(r, s)], axis=-1)

    def loop(f):
        return multiply(multiply(f[0], f[1]), multiply(f[2], f[3]))

    vals = rng.standard_normal((9, 1024, 4))
    vals[..., 0] += np.linspace(0., 150., vals.shape[1])
    vals /= np.linalg.norm(vals, axis=2, keepdims=True)
    x, y, g = vals[:4], vals[4:8], vals[8]
    left = 2*(1-g[:, 0])
    for j, side in product(range(4), (0, 1)):
        changed = y.copy()
        changed[j] = multiply(y[j], g) if side else multiply(g, y[j])
        close(((loop(y)-loop(changed))**2).sum(1), left)
        right = (2*(1-loop(x)[:, 0])+2*(1-loop(y)[:, 0])+
                 ((x-changed)**2).sum(axis=(0, 2)))
        assert (left <= 6*right+1e-13).all()
    assert Q(1, 9)/6 == Q(1, 54) and (1-3*Q(1, 9))**-3 == Q(27, 8)
    print("PL9c/f  8192 SU(2) partial rotations, including both multiplication orders")


def quaternion_group():
    """Q8 as sign and basis. Units 0,1,2,3 are 1,i,j,k, then their negatives."""
    mul = np.empty((8, 8), dtype=int)
    for x, y in product(range(8), repeat=2):
        a, b = x % 4, y % 4
        negative = (x//4) ^ (y//4)
        if a and b and (a == b or (b-a) % 3 != 1):
            negative ^= 1
        mul[x, y] = (a ^ b)+4*negative
    assert set(mul[1, [2, 3]]) == {3, 6}
    g = np.arange(8)
    assert (mul[mul[:, :, None], g] == mul[g[:, None, None], mul]).all()
    inv = (mul == 0).argmax(axis=1)
    z = np.array([1, 0, 0, 0, -1, 0, 0, 0])
    return g, mul, inv, z


def trial_bound():
    """Full Q8 square, four spatial edges. Compute the Gauss restriction by holonomy."""
    g, mult, inv, z = quaternion_group()
    config = np.array(list(product(range(8), repeat=4)))
    hol = mult[mult[config[:, 0], config[:, 1]], mult[config[:, 2], config[:, 3]]]
    orbit = np.where(hol % 4 == 0, hol, hol % 4)
    basis = (orbit[:, None] == np.arange(5)[None, :]).astype(float)
    basis /= np.linalg.norm(basis, axis=0)
    chars = np.array([[1, 1, 1, 1]*2, [1, 1, -1, -1]*2, [1, -1, 1, -1]*2,
                      [1, -1, -1, 1]*2, list(2*z)])
    close(chars@chars.T, 8*np.eye(5))
    for beta in (.05, .4, .9, 1.7, 55., 120.):
        w = np.exp(-beta*(1-z))
        half = np.sqrt(w[hol])
        close(np.mean(half**2), w.mean())
        electric = w[mult[g[:, None], inv[g]]]/8

        def apply_transfer(f):
            y = (half[:, None]*f).reshape(8, 8, 8, 8, -1)
            for j in range(4):
                y = np.moveaxis(np.tensordot(electric, y, axes=(1, j)), 0, j)
            return half[:, None]*y.reshape(8**4, -1)

        out = apply_transfer(basis)
        restricted = basis.T@out
        close(out, basis@restricted)
        # At one vertex rotate only the outgoing edge. Average in the Gauss basis.
        moved = (mult[inv[:, None], config[:, 0]]*8**3 +
                 config[:, 1:]@np.array([64, 8, 1]))
        norm = np.trace(power(restricted, 4))
        outside = power(restricted, 3)
        raw = out/half[:, None]
        phi = np.array([np.trace(outside@((basis*half[:, None]).T@raw[row]))/norm
                        for row in moved])
        close(phi[0], 1.)
        assert np.min(phi) >= -1.e-13 and np.max(phi) <= 1+1.e-11
        assert np.max(phi-27/8*np.exp(-beta*(1-z)/54)) <= 1.e-11
        weights = (chars@phi)*chars[:, 0]/8
        close(sum(weights), 1.)
        assert min(weights) >= -1.e-11
        assert weights[0] <= 27/8*np.mean(np.exp(-beta*(1-z)/54))+1.e-11
        # Form a factor of rho for h=4 and trace out three edges and the right basis.
        roots, vectors = np.linalg.eigh(electric)
        khalf = (vectors*np.sqrt(roots.clip(0)))@vectors.T
        roots, vectors = np.linalg.eigh(restricted)
        t32 = (vectors*roots.clip(0)**1.5)@vectors.T
        a = (half[:, None]*(basis@t32)).reshape((8, 8, 8, 8, -1))
        for j in range(4):
            a = np.moveaxis(np.tensordot(khalf, a, axes=(1, j)), 0, j)
        factor = a.reshape(8**4, -1)
        close(factor.T@factor/norm, power(restricted, 4)/norm)
        edge = a.reshape(8, -1)
        reduced = edge@edge.T/norm
        degree = chars[:, 0]**2
        target = np.repeat(weights/degree, degree)
        close(np.linalg.eigvalsh(reduced), np.sort(target))
        assert np.trace(reduced@reduced) <= np.max(target)+1.e-10
        top = np.linalg.eigvalsh(restricted)[-1]
        trial = (w[config]**6).prod(axis=1, keepdims=True)
        trial /= np.linalg.norm(trial)
        rayleigh = (trial.T@apply_transfer(trial)).item()
        a = np.dot(z, w**6)/sum(w**6)
        lower = (np.mean(w**6)**2/np.mean(w**12))**4 * exp(-beta*(1-a**4+4*(1-a**2)))
        assert lower <= rayleigh+1.e-12 <= top+2.e-12
    print("PL3a-b, PL9f-i  magnetic square, Q8 Gauss subspace, reduced electric labels")


def forests():
    """Non-loop edges on a square. Exact integer sums over 8^4 assignments."""
    _, mult, inv, z = quaternion_group()
    weight = 2**(1+z)  # 4 W at beta = log(2)
    nodes = np.array(list(product(range(8), repeat=4)))
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    samples = []
    for a, b in product(range(2), repeat=2):
        pieces = []
        for j, (u, v) in enumerate(edges):
            x, y = (3*a+j+1) % 8, (5*b+2*j+3) % 8
            result = mult[mult[mult[x, nodes[:, v]], inv[y]], inv[nodes[:, u]]]
            pieces.append(weight[result])
        samples.append(np.asarray(pieces))
    c = Q(int(weight.sum()), 32)
    for mask in range(16):
        total, exponent = Q(1), 0
        for (i, j), parts in zip(product(range(2), repeat=2), samples):
            ids = [l for l in range(4) if ((mask >> l) & 1) == (i == j)]
            value = Q(int(parts[ids].prod(0).sum()), len(nodes)*4**len(ids))
            r = rank(4, [edges[k] for k in ids])
            if r == len(ids):
                assert value == c**r
            assert value <= c**r
            exponent += r
            total *= value
        assert total <= c**exponent
    print("PL4/8   16 Q8 edge colorings, 4 independent copies of 8^4 integrals")


def sewn_kernels():
    """Two loops and a magnetic commutator. Haar weights included in orbit bases."""
    g, mult, inv, z = quaternion_group()
    sites = np.array(list(product(range(8), repeat=2)))
    conjugates = mult[mult[g[:, None, None], sites], inv[:, None, None]]
    idx, sizes = np.unique((conjugates @ np.array([8, 1])).min(axis=0), return_counts=True)
    x = sites[idx]
    y = conjugates[:, idx]
    n = len(x)
    assert n == 28
    comm = mult[mult[x[:, 0], x[:, 1]], inv[mult[x[:, 1], x[:, 0]]]]
    assert set(z[comm]) == {1, -1}
    beta = 1.65
    half = np.sqrt(sizes/len(sites))*np.exp(-.5*beta*(1-z[comm]))
    val = z[mult[x[None, :, None, :], inv[y[:, None, :, :]]]]
    kernels = []
    for m in range(4):
        keep = np.array([m & 1, (m >> 1) & 1])
        kernels.append(np.exp(-beta*((1-val)@keep)).mean(axis=0))
    raw = np.outer(half, half)*kernels[3]
    norm = np.linalg.eigvalsh(raw)[-1]
    t = raw/norm
    assert np.linalg.eigvalsh(t)[0] >= -1.e-11
    swap = np.arange(n*n).reshape(n, n).T.ravel()
    half2 = np.kron(half, half)
    layers = []
    for m in range(4):
        # The two matched pairs both take m, the other two each take its complement.
        a, b = kernels[m], kernels[3-m]
        paired = np.kron(a, a)*np.kron(b, b)[:, swap]
        layers.append(np.outer(half2, half2)*paired/norm**2)
    close(layers[3], np.kron(t, t))
    close(layers[0], np.kron(t, t)[:, swap])
    for m in range(4):
        close(layers[m][swap], layers[3-m])
        close(layers[m][:, swap], layers[3-m])
        split = np.outer(half, half)*kernels[m]*kernels[3-m]/norm
        assert np.linalg.eigvalsh(split)[0] >= -1.e-11
        assert np.linalg.eigvalsh(t-split)[0] >= -1.e-11
        test = np.arange(0, n*n, 5)
        order = np.kron(split, split)[np.ix_(test, test)]
        for sign in (-1, 1):
            diff = order+sign*layers[m][np.ix_(test, test)]
            assert np.linalg.eigvalsh(diff)[0] >= -1.e-11
    return t, swap, layers


def sewing():
    t, swap, layers = sewn_kernels()
    full = sum(layers)
    signed = layers[3]+layers[1]-layers[0]-layers[2]
    close(full[swap], full)
    close(full[:, swap], full)
    close(signed[swap], -signed)
    close(signed[:, swap], -signed)

    def z(m):
        return np.trace(power(t, m))

    def strip(a, b):
        return np.kron(power(t, a), power(t, b))

    for h in (4, 6):
        ret = strip(h-1, h-1)
        plus = np.sum(layers[3]*ret)
        minus = np.sum(layers[0]*ret)
        close([plus, minus], [z(h)**2, z(2*h)])
        x = z(h)**2/z(2*h)
        close(plus/(plus+minus), x/(1+x))
        if h == 4:
            u = np.array([np.sum(entry*ret) for entry in layers])
            pair = u*u[::-1]
            close(pair[[0, 3]], z(4)**2*z(8))
            assert (pair > 0).all() and x > 1
    for a, b in ((4, 4), (5, 9), (4, 128)):
        p, q, r = z(2*a)*z(2*b), z(a+b)**2, z(2*a+2*b)
        # Kron factors have already been checked against both four-key integrals.
        arm = strip(a, b)
        halves = [arm, arm[:, swap]]
        joint = np.array([[np.sum(x*y.T) for y in halves] for x in halves])
        close(joint, [[p, r], [r, q]])
        mass = joint.sum()
        signal = (p-q)/mass
        j = .5*log(p/q)
        close(j, .5*log(joint[0, 0]/joint[1, 1]))
        assert np.arctanh(signal) <= j+4.e-12
        assert j <= .5*log((1+3*signal)/(1-signal))+4.e-12
        if a == b:
            close(2*r/mass, 1/(1+z(2*a)**2/z(4*a)))
        shell(t, swap, full, signed, a, b)
        print("PL5-6/13-22 Q8", (a, b), "J=%.9f  signal=%.9f" % (j, signal))
    return t


def shell(t, swap, c, dc, a, b):
    """Project onto a common set of orbits for this finite collar test only."""
    keep = np.array([0, 1, 2, 4, 6, 7, 8, 11, 12, 17, 21, 27])
    pair = (keep[:, None]*len(t)+keep).ravel()
    t = t[np.ix_(keep, keep)]
    c, dc = (h[np.ix_(pair, pair)] for h in (c, dc))
    assert (swap[pair] == pair.reshape(len(t), len(t)).T.ravel()).all()
    swap = np.arange(len(pair)).reshape(len(t), len(t)).T.ravel()

    def layer(h):
        return np.kron(power(t, h), power(t, h))

    d0, d1 = 1, 0 if a == 4 else 1
    l0, l1 = layer(d0), layer(d1)
    c0, c1, dc0 = l0@c@l0, l1@c@l1, l0@dc@l0
    off = 1+d0+d1
    d = np.kron(power(t, a-off), power(t, b-off))
    wings = d+d[:, swap]
    bias = (wings-wings[swap])/(wings+wings[swap])
    close(bias[:, swap], bias)
    close(bias[swap], -bias)
    marginal = d*(c0@d@c1)
    true = np.sum(dc0*(d@c1@d))/marginal.sum()
    weighted = d*bias
    cancelled = np.sum(dc0*(weighted@c1@weighted.T))/marginal.sum()
    predicted = np.sum(marginal*bias*bias)/marginal.sum()
    close(true, cancelled)
    assert abs(true) <= predicted+1.e-11
    if a == b:
        close(bias, 0.)
    else:
        assert np.max(np.abs(bias)) > 1.e-6
        assert true > 1.e-9


def ordinary(t):
    s = len(t)
    swap = np.arange(s*s).reshape(s, s).T.ravel()
    for a, b in ((1, 1), (1, 3), (2, 8), (4, 128)):
        ga, gb = power(t, a), power(t, b)
        f = np.kron(ga, gb)
        f11, f12 = f, f[:, swap]
        f21, f22 = f[swap], f[swap][:, swap]
        total = sum(e**2 for e in (f11, f12, f21, f22))
        mu = total/total.sum()
        p, q = (ga*ga).sum()*(gb*gb).sum(), (ga*gb).sum()**2
        r = ((ga@gb)**2).sum()
        close(total.sum(), 4*p)
        close((f11*f21).sum(), r)
        close((f11*f12).sum(), r)
        close((f11*f22).sum(), q)
        close(((f11-f22)*(f12-f21)).sum(), 0.)
        out = (f11+f12-f21-f22)/np.sqrt(total)
        assert np.abs(out).max() <= sqrt(2)+1e-12
        target = 1-q/p
        close((mu*out**2).sum(), target)
        x = (f11**2+f12**2-f21**2-f22**2)/total
        y = (f11**2+f21**2-f12**2-f22**2)/total
        tv = (mu*np.maximum(np.abs(x), np.abs(y))).sum()
        assert .5*(mu*x*x).sum() <= target+1e-12
        assert target <= tv+1e-12
        assert tv <= 2*(mu*np.abs(x)).sum()+1e-12
        if a == b:
            close(out, 0.)
            assert (mu*np.abs((f11**2+f22**2-f12**2-f21**2)/total)).sum() > .01
    print("PL23-26 ordinary circles and hidden pairing")


def packets():
    """Enumerate all hidden-order observations for up to four jointly shuffled copies."""
    assert .125*log(4) < 45/256
    assert (3*Q(5, 7)-1)/(1-Q(5, 7)) == 4
    assert 2/(1-Q(1, 2)) == 4
    count = 0
    for t in (np.array([[1., .03], [.03, .8]]), np.array([[1., .2], [.2, .97]])):
        t = t/np.linalg.eigvalsh(t)[-1]
        for a, b in ((2, 2), (1, 3), (4, 128)):
            ta, tb = power(t, a), power(t, b)
            p = np.trace(ta@ta)*np.trace(tb@tb)
            q = np.trace(ta@tb)**2
            r = np.trace(ta@tb@ta@tb)
            one = np.array([[ta[x[i], u[j]]*tb[x[1-i], u[1-j]]
                             for x in product(range(2), repeat=2)
                             for u in product(range(2), repeat=2)]
                            for i, j in product(range(2), repeat=2)])
            amp = np.ones((4, 1))
            for m in range(1, 5):
                amp = (amp[:, :, None]*one[:, None, :]).reshape(4, -1)
                mass = (amp*amp).sum(0)
                posterior = amp**2/mass
                mu = mass/(4*p**m)
                close(mu.sum(), 1.)
                bias = posterior[0]+posterior[1]-posterior[2]-posterior[3]
                v = (mu*bias**2).sum()
                loss = 1-(q/p)**m
                surplus = (r/p)**m
                close((mu*(np.sqrt(posterior)*np.array([[1], [1], [-1], [-1]])).sum(0)**2).sum(),
                      loss)
                close((mu*(np.sqrt(posterior[0])+np.sqrt(posterior[3]))*
                       (np.sqrt(posterior[1])+np.sqrt(posterior[2]))).sum(), surplus)
                assert .5*v <= loss+1.e-12
                assert loss <= min(2*sqrt(v), v+surplus)+1.e-12
                j = .5*log(p/q)
                assert j <= .5/m*log((1+(r/q)**m)/(1-v))+1.e-12
                prob = (p**m+r**m)/(p**m+q**m+2*r**m)
                assert j <= .5/m*log((3*prob-1)/(1-prob))+1.e-12
                count += len(mu)
    print("PL27-32 common shuffles and repeated sewing", count, "observations")


if __name__ == "__main__":
    audit()
    scalar_checks()
    twisted_cubes()
    trial_bound()
    reflection()
    motifs()
    block_counts()
    forests()
    ordinary(sewing())
    packets()
    print("PL156 OK")

