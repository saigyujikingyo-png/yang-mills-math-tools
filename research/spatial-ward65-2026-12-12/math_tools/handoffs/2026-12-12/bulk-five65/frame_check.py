"""Discrete Hodge trace, zero-time-sum lift, SU(2) frame and volume tests."""
import itertools
import numpy as np


def move(x, i, step=1):
    a = list(x)
    a[i] += step
    return tuple(a)


def geometry(side, dim, wall):
    sites = {x: j for j, x in enumerate(itertools.product(range(side), repeat=dim))}
    keys = []
    for x in sites:
        for i in range(dim):
            if wall or move(x, i) in sites:
                keys.append((x, i))
            if wall and x[i] == 0:
                keys.append((move(x, i, -1), i))
    edges = {k: j for j, k in enumerate(keys)}
    d0 = np.zeros((len(edges), len(sites)))
    for (x, i), j in edges.items():
        if x in sites:
            d0[j, sites[x]] = -1.
        if move(x, i) in sites:
            d0[j, sites[move(x, i)]] = 1.
    rows = []
    r = range(-1, side+1) if wall else range(side)
    for x in itertools.product(r, repeat=dim):
        for i, j in itertools.combinations(range(dim), 2):
            face = ((x, i), (move(x, i), j), (move(x, j), i), (x, j))
            if wall and not any(e in edges for e in face):
                continue
            if not wall and not all(e in edges for e in face):
                continue
            row = np.zeros(len(edges))
            for e, sign in zip(face, (1., 1., -1., -1.)):
                if e in edges:
                    row[edges[e]] = sign
            rows.append(row)
    d = np.stack(rows)
    assert np.max(abs(d @ d0)) == 0
    return sites, edges, d0, d


def hodge_trace(rng):
    s = 3
    sites, edges, d0, d = geometry(s, 4, True)
    vs, es, ds, _ = geometry(s, 3, True)
    seam = np.array([edges[(x + (1,), i)] for x, i in es])
    b = rng.normal(size=len(es))
    eta = np.array([-.5, 1., -.5])
    y = np.zeros(len(edges))
    for (x, i), j in es.items():
        for t in range(3):
            y[edges[(x + (t,), i)]] = b[j] * eta[t]
    for x, j in vs.items():
        for t in range(3):
            y[edges[(x + (t,), 3)]] = (ds.T @ b)[j] * eta[:t+1].sum()
    assert np.max(abs(d0.T @ y)) < 1e-13
    assert np.max(abs(y[seam]-b)) < 1e-13
    wrong = y.copy()
    for (x, i), j in edges.items():
        if i == 3:
            wrong[j] *= -1
    assert np.linalg.norm(d0.T @ wrong) > 1.
    t = d0.T @ d0
    z = np.linalg.solve(t, d0.T)
    green = np.linalg.inv(d.T @ d + d0 @ d0.T) - z.T @ z
    metric = np.linalg.inv(green[np.ix_(seam, seam)])
    lift = green[:, seam] @ metric
    assert np.max(abs(lift[seam, :]-np.eye(len(es)))) < 1e-12
    assert np.max(abs(d0.T @ lift)) < 1e-12
    assert np.linalg.norm(d @ lift @ b) <= np.linalg.norm(d @ y) + 1e-12
    assert np.max(abs((d@lift).T @ (d@lift)-metric)) < 1e-12
    low = rng.normal(size=(len(es), 21))
    pi = low @ np.linalg.solve(low.T @ metric @ low, low.T @ metric)
    a = rng.normal(size=len(edges))
    a -= d0 @ z @ a
    r = lift @ (a[seam]-pi@a[seam])
    u = a - lift @ a[seam]
    c = u + lift @ pi @ a[seam]
    assert np.linalg.norm(r+c-a) < 1e-12 and abs(np.dot(d@r, d@c)) < 1e-11
    print("Hodge lift, trace dimension and reversed-sign divergence", len(edges), len(es),
          np.linalg.norm(d0.T @ wrong))

    # The full vertex-to-edge Jacobian in SU(2) logarithmic coordinates.
    # The matrix J acts on left velocities, exp(X) has log-derivative J^{-1}.
    angles = .018 * rng.normal(size=(len(edges), 3))
    perturb = np.zeros((3*len(edges), 3*len(sites)))
    for (x, i), j in edges.items():
        v = angles[j]
        h = np.linalg.norm(v)
        cross = np.cross(v, np.eye(3)).T
        acoef = (1-h/np.tan(h))/(h*h)
        ident = np.eye(3)
        a0 = ident - cross + acoef * (cross@cross)
        a1 = ident + cross + acoef * (cross@cross)
        for sign, a2, end in ((-1., a0, x), (1., a1, move(x, i))):
            if end in sites:
                k = sites[end]
                perturb[3*j:3*j+3, 3*k:3*k+3] = sign*(a2-ident)
    f = np.kron(z, np.eye(3)) @ perturb
    ident = np.eye(len(f))
    sign, det = np.linalg.slogdet(ident + f)
    assert sign == 1
    total, mat = 0., ident
    for j in range(1, 11):
        mat = mat @ f
        total += (-1)**(j+1)*np.trace(mat)/j
    assert abs(det-total) < 2e-13
    assert abs(np.trace(f) - det) > 1e-6
    print("true Jacobian log determinant and ten-loop error", det, abs(det-total))


def product(a, b):
    real = a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    vec = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((real, vec), axis=-1)


def expq(x):
    radius = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(radius), np.sinc(radius/np.pi)*x), axis=-1)


def logq(q):
    v = q[..., 1:]
    radius = np.linalg.norm(v, axis=-1, keepdims=True)
    return v * np.arctan2(radius, q[..., :1])/np.maximum(radius, 1e-50)


def frame(rng):
    sites, edges, ds, d = geometry(4, 3, False)
    left = np.array([sites[x] for x, _ in edges])
    right = np.array([sites[move(x, i)] for x, i in edges])
    g = np.linalg.pinv(ds)
    wt = d.T @ rng.normal(size=(len(d), 3))
    ww, _ = np.linalg.qr(wt)
    w = ww[:, 0]
    assert np.max(abs(ds.T @ ww)) < 1e-12

    def twist(u, v):
        return product(product(expq(v[left]), u), expq(-v[right]))

    def solve(u):
        phi = np.zeros((len(sites), 3))
        for _ in range(40):
            f = logq(twist(u, phi))
            step = g @ f
            if np.max(abs(step)) < 1e-15:
                break
            phi += step
        assert np.max(abs(ds.T @ f)) < 1e-12
        return f

    a = .01*rng.normal(size=(len(edges), 3))
    v = .04*rng.normal(size=(len(sites), 3))
    b0 = solve(expq(a))
    b1 = solve(twist(expq(a), v))
    assert np.linalg.norm(w@b0 - w@b1) > 1e-6
    err = abs(np.linalg.norm(w@b0)-np.linalg.norm(w@b1))
    assert err < 1e-11
    ratios = []
    for level in (1., .5, .25, .125):
        c = level*a
        ratios.append(np.linalg.norm(w @ (solve(expq(c))-c)) / level**2)
    assert max(ratios) < 1.1*min(ratios)
    print("SU(2) slice orbit error and rescaled quadratic residuals", err, np.round(ratios, 9))


def verify():
    rng = np.random.default_rng(6502)
    hodge_trace(rng)
    frame(rng)


if __name__ == "__main__":
    verify()
