"""Independent finite lattice, projection and gauge tests for bulk-three63."""
from itertools import product
from fractions import Fraction
import numpy as np


def moved(x, i, step=1):
    y = list(x)
    y[i] += step
    return tuple(y)


def geometry(s=3):
    inside = range(1, s + 1)
    closed = range(s + 1)
    sites = {x: i for i, x in enumerate(product(inside, repeat=4))}
    edges = {}
    for i in range(4):
        for x in product(*(closed if j == i else inside for j in range(4))):
            edges[x, i] = len(edges)
    d0 = np.zeros((len(edges), len(sites)))
    for (x, i), e in edges.items():
        for v, sign in ((x, -1), (moved(x, i), 1)):
            if v in sites:
                d0[e, sites[v]] = sign
    faces = []
    for i in range(4):
        for j in range(i + 1, 4):
            ranges = [closed if k in (i, j) else inside for k in range(4)]
            for x in product(*ranges):
                edges_f = [(x, i, 1), (moved(x, i), j, 1),
                           (moved(x, j), i, -1), (x, j, -1)]
                row = np.zeros(len(edges))
                for base, axis, sign in edges_f:
                    if (base, axis) in edges:
                        row[edges[base, axis]] = sign
                faces.append(row)
    d = np.stack(faces)
    assert np.max(abs(d @ d0)) == 0
    lap = d.T @ d + d0 @ d0.T
    scalar = np.zeros_like(lap)
    for (x, i), e in edges.items():
        for j in range(4):
            for step in (-1, 1):
                other = moved(x, j, step), i
                if other in edges:
                    scalar[e, e] += 1
                    scalar[e, edges[other]] -= 1
                elif i != j:
                    scalar[e, e] += 1
    assert np.max(abs(lap - scalar)) == 0
    assert np.linalg.eigvalsh(lap)[0] >= 12*np.sin(np.pi/(2*(s+1)))**2-1.e-11
    gradient = d0 @ np.linalg.inv(d0.T @ d0)
    green = np.linalg.inv(lap)-gradient @ gradient.T
    flat = np.eye(len(edges))-gradient @ d0.T
    assert np.max(abs(green @ (d.T @ d)-flat)) < 3.e-12
    return sites, edges, d0, d, green


def reflected_column(s, edge, edges):
    n = 2*(s+1)
    source = np.zeros((n, n, n, n, 4))
    x, axis = edge
    for choices in product((False, True), repeat=4):
        loc = tuple((-v-int(i == axis)) % n if choices[i] else v
                    for i, v in enumerate(x))
        signs = sum(choices)-choices[axis]
        source[loc+(axis,)] += (-1)**signs
    axes = (0, 1, 2, 3)
    hat = np.fft.fftn(source, axes=axes)
    waves = 2*np.pi*np.arange(n)/n
    sym = np.stack(np.meshgrid(*([np.exp(1j*waves)-1]*4), indexing="ij"), axis=-1)
    den = (abs(sym)**2).sum(axis=-1, keepdims=True)
    den[(0,)*5] = 1.
    projected = hat-sym*(sym.conj()*hat).sum(axis=-1, keepdims=True)/den
    result = np.fft.ifftn(projected/den, axes=axes).real
    return np.array([result[base+(i,)] for base, i in edges])


def green_check():
    s = 3
    sites, edges, d0, d, k = geometry(s)
    selected = [((0, 1, 1, 1), 0), ((1, 3, 3, 3), 1),
                ((1, 1, 0, 3), 2), ((2, 2, 2, 2), 3)]
    worst = max(np.max(abs(reflected_column(s, key, edges)-k[:, edges[key]]))
                for key in selected)
    assert worst < 1.e-12
    # Restrict to the central time slice including spatial wall crossings.
    mid = (s+1)//2
    seam = [(x, i) for x, i in edges if x[-1] == mid and i < 3]
    l = np.eye(len(edges))[[edges[key] for key in seam]]
    harmonic = l @ k @ l.T
    metric = np.linalg.inv(harmonic)
    lift = k @ l.T @ metric
    reference = np.zeros_like(lift)
    for j, (x, i) in enumerate(seam):
        reference[edges[x, i], j] = 1.
        reference[edges[moved(x, 3), i], j] = -1.
        for v, sign in ((x, -1), (moved(x, i), 1)):
            if v in sites:
                reference[edges[v, 3], j] += sign
    for a in (reference, lift):
        assert np.max(abs(d0.T @ a)) < 1.e-12
        assert np.max(abs(l @ a-np.eye(len(seam)))) < 1.e-12
    assert np.max(abs((d @ lift).T @ (d @ lift)-metric)) < 1.e-12
    assert np.max(abs((d @ lift).T @ (d @ (reference-lift)))) < 1.e-12
    # A non-Euclidean projection with nontrivial low, high and trace-zero parts.
    basis = np.array([[float(i == a)*(x[b] if b < 3 else 1)
                       for a in range(3) for b in range(4)] for x, i in seam])
    proj = basis @ np.linalg.solve(basis.T @ metric @ basis, basis.T @ metric)
    assert np.max(abs(proj @ proj-proj)) < 1.e-12
    assert np.max(abs(proj.T @ metric-metric @ proj)) < 1.e-12
    assert np.max(abs(proj.T-proj)) > 1.e-4
    pieces = (lift @ proj @ l, lift @ (np.eye(len(seam))-proj) @ l,
              np.eye(len(edges))-lift @ l)
    assert np.max(abs(sum(pieces)-np.eye(len(edges)))) < 1.e-12
    cross = max(np.max(abs(a @ k @ b.T)) for i, a in enumerate(pieces)
                for b in pieces[i+1:])
    assert cross < 1.e-12
    diag = np.diag(k)
    for a in pieces:
        assert np.max(np.diag(a @ k @ a.T)-diag) < 1.e-12
    print("4D vertices/edges/plaquettes and seam dimension",
          len(sites), len(edges), len(d), len(seam))
    print("Green FFT and conditional Gaussian cross errors", worst, cross)
    print("seam metric extreme eigenvalues", np.linalg.eigvalsh(metric)[[0, -1]])


def biharmonic_check():
    rng = np.random.default_rng(6302)
    n = 13
    shape = (n,)*4
    axes = (0, 1, 2, 3)
    def plus(a, axis):
        return np.roll(a, -1, axis=axis)-a
    def star(a, axis):
        return np.roll(a, 1, axis=axis)-a
    def lap(a):
        return sum(star(plus(a, i), i) for i in axes)
    def d1(a):
        return np.stack([sum(star(plus(a[..., i], j)-plus(a[..., j], i), j)
                             for j in axes) for i in axes], axis=-1)
    field = rng.normal(size=shape+(4,))
    force = np.zeros_like(field)
    force[0] = field[0]
    force[:, 0] = field[:, 0]
    waves = 4*np.sin(np.pi*np.arange(n)/n)**2
    symbol = sum(np.meshgrid(*([waves]*4), indexing="ij"))
    symbol[(0,)*4] = 1.
    u = np.fft.ifftn(np.fft.fftn(d1(force), axes=axes)/symbol[..., None]**2,
                      axes=axes).real
    err = np.max(abs(lap(lap(u))-d1(force)))
    assert err < 2.e-12
    assert np.max(abs(lap(lap(u))[2:-2, 2:-2])) < 1.e-12
    assert np.max(abs(d1(u)-lap(u))) < 1.e-12
    print("biharmonic multiplier and boundary source defect", err)


def quaternion_product(a, b):
    return np.concatenate(((a[..., :1]*b[..., :1]
                           -(a[..., 1:]*b[..., 1:]).sum(axis=-1, keepdims=True)),
                           a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]
                           +np.cross(a[..., 1:], b[..., 1:])), axis=-1)


def quaternion_exp(x):
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/np.pi)*x), axis=-1)


def station_check():
    rng = np.random.default_rng(6390)
    count, routes = 9, 4
    def normalize(x):
        return x/np.linalg.norm(x, axis=-1, keepdims=True)
    def inv(x):
        return x*np.array([1., -1., -1., -1.])
    def station(paths):
        paths = normalize(paths+inv(np.swapaxes(paths, 0, 1)))
        weights = np.ones(count)/count
        h = quaternion_exp(np.zeros((count, 3)))
        for _ in range(40):
            # The h_x Euler equation holds for all points, including x=0.
            updates = normalize(quaternion_product(h[None, :, None], inv(paths))
                                .mean(axis=(1, 2)))
            h = quaternion_product(inv(updates[0]), updates)
        residual = quaternion_product(
            quaternion_product(h[:, None, None], paths), inv(h[None, :, None])
        ).mean(axis=(1, 2))[:, 1:]
        assert np.max(abs(residual)) < 1.e-12
        return h, normalize(weights @ h)
    left = rng.normal(size=(count, count, routes, 3))
    right = rng.normal(size=left.shape)
    base = rng.normal(size=(count, 3))
    noise = rng.normal(size=3)
    def calc(t, rot=np.eye(3)):
        h, p = station(quaternion_exp(t*(left @ rot.T)))
        k, q = station(quaternion_exp(t*(right @ rot.T)))
        pred = normalize(quaternion_product(quaternion_product(h,
                       quaternion_exp(t*(base @ rot.T))), inv(k)).mean(axis=0))
        val = quaternion_product(quaternion_product(quaternion_product(
                      quaternion_exp(t*(noise @ rot.T)), inv(p)), pred), q)
        v = val[1:]
        return v*np.arctan2(np.linalg.norm(v), val[0])/np.linalg.norm(v)
    steps = [0.04, 0.02, 0.01, 0.005]
    q2 = [(calc(t)+calc(-t))/(2*t*t) for t in steps]
    linear = noise+base.mean(axis=0)
    err = [np.linalg.norm(calc(t)-linear*t-w*t*t)
           for t, w in zip(steps, q2)]
    assert max(np.array(err[1:])/err[:-1]) < .14 and min(err) > 1.e-10
    rot = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    rot[:, 0] *= np.linalg.det(rot)
    assert np.linalg.norm(calc(steps[0], rot)-rot @ calc(steps[0])) < 1.e-13
    # Summing an equivariant quadratic over a scalar colour covariance gives zero.
    for pair in ((1., 0.5), (-1., 1.8)):
        coeff = sum(np.cross(pair[0]*x, pair[1]*x) for x in np.eye(3))
        assert np.linalg.norm(coeff) == 0.
    print("SU(2) projected-station odd remainders", np.array(err))


def exponents():
    f = Fraction
    # Powers of log beta after putting T=beta^(1/3) ell^-5, S=beta^(1/3) ell^-3.
    assert f(1, 3)+5*f(1, 3)-15+9 < 0
    assert f(1, 3)-5-6+9+1 < 0
    assert 1-2 < -2*f(1, 3)
    assert 5-8 < -2*f(1, 3)
    # The separate local report s=beta^(1/10) ell^-2.
    assert 4*f(1, 10)-f(1, 2) == -f(1, 10)
    assert 4*(-2)+9 == 1
    assert 5*f(1, 10) == f(1, 2)
    print("scale substitutions verified exactly")


if __name__ == "__main__":
    green_check()
    biharmonic_check()
    station_check()
    exponents()
