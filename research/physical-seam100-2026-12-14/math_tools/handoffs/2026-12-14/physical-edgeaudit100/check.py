"""Standalone finite tests of the Schur, Haar and counting identities."""
import itertools as it
import json
import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def shift(x, i, k=1):
    return x[:i] + (x[i]+k,) + x[i+1:]


def cube(shape):
    return list(it.product(*(range(q) for q in shape)))


def links(vertices):
    support = set(vertices)
    return [(x, i) for x in vertices for i in range(4) if shift(x, i) in support]


def schur(q):
    pts = cube((q,)*4)
    es = links(pts)
    edge = {e: k for k, e in enumerate(es)}
    vertex = {v: k for k, v in enumerate(pts)}
    d = np.zeros((len(es), len(pts)))
    rows, traces = [], []
    for k, (x, i) in enumerate(es):
        d[k, vertex[x]] = -1
        d[k, vertex[shift(x, i)]] = 1
        for j in range(4):
            if i == j:
                continue
            if x[j] in (0, q-1):
                traces.append(k)
            if i < j and x[j] < q-1:
                row = np.zeros(len(es))
                row[k] = row[edge[shift(x, i), j]] = 1
                row[edge[shift(x, j), i]] = row[edge[x, j]] = -1
                rows.append(row)
    c = np.array(rows)
    assert not np.any(c@d) and len(traces) == 24*(q-1)*q*q
    w = np.linalg.qr(d[:, 1:], mode="complete")[0][:, len(pts)-1:]
    a = (c@w).T@(c@w)
    f = np.linalg.inv(a)
    ell = w[traces]
    z = d[traces]
    r = ell-z@np.linalg.lstsq(z, ell, rcond=1.e-10)[0]
    assert np.linalg.norm(z.T@r) < 1.e-9
    change = r.T@r
    rank = int(np.linalg.matrix_rank(change))
    assert rank == 4*(q-1)*(q**3-(q-2)**3)-(q**4-(q-2)**4)+1
    k = np.linalg.inv(a+change)
    tree = {edge[shift(x, 1, -1), 1] for x in pts if all(0 < j < q-1 for j in x)}
    remaining = sorted(set(range(len(es)))-tree)
    full_hessian = c.T@c + np.diag(np.bincount(traces, minlength=len(es)))
    restricted = full_hessian[np.ix_(remaining, remaining)]
    direct = w[remaining].T @ np.linalg.solve(restricted, w[remaining])
    error = np.max(np.abs(k-direct))
    assert error < 2.e-11
    locked = np.linalg.inv(a+ell.T@ell)
    locked_error = np.linalg.norm(k-locked)
    if q > 2:
        assert locked_error > 1.e-4
        x = (0,0,1,1)
        face = np.zeros(len(es), dtype=np.int64)
        face[edge[x,0]] = face[edge[shift(x,0),1]] = 1
        face[edge[x,1]] = face[edge[shift(x,1),0]] = -1
        incidence = d.astype(np.int64).T
        assert not np.any(incidence@face)
        assert np.count_nonzero(incidence@(np.bincount(traces, minlength=len(es))*face)) == 2
    assert np.linalg.eigvalsh(f-k)[0] > -1.e-10
    assert (f-k).trace() <= np.linalg.norm(ell@f)**2 + 1.e-10
    ident = np.eye(len(a))
    def logdet(h):
        sign, log = np.linalg.slogdet(h)
        assert sign == 1
        return log
    cap = logdet(a+change)-logdet(a)
    assert cap <= np.trace(ell@f@ell.T)+1.e-9
    for tilt in (0., 1.e-5, 1., 10., 1.e6):
        diff = logdet(ident+tilt*f)-logdet(ident+tilt*k)
        check = cap-logdet(a+change+tilt*ident)+logdet(a+tilt*ident)
        assert -1.e-9 <= diff <= cap+1.e-9 and abs(diff-check) < 1.e-8
    if q == 2:
        assert abs(k.trace()/q**4 - 1399/11088) < 1.e-12
    return dict(q=q, mixed=len(traces), rank=rank,
                dimension=len(a), schur_max_error=float(error),
                locked_boundary_error=float(locked_error),
                logdet_cap=float(cap), trace_loss=float((f-k).trace()))


# S3 is used only to test noncommuting Haar substitutions in exact arithmetic.
group = list(it.permutations(range(3)))
unit = group[0]


def mul(*args):
    val = unit
    for g in args:
        val = tuple(val[i] for i in g)
    return val


def inv(g):
    return tuple(g.index(i) for i in range(3))


def last_axis(x):
    return max(i for i, val in enumerate(x) if val)


def interface(shape, q):
    rng = np.random.default_rng(81)
    cubes = cube(shape)
    fine = cube(tuple(n*q for n in shape))
    u = {e: group[rng.integers(6)] for e in links(fine)}
    decoded = {(x, i): g for (x, i), g in u.items() if x[i] % q != q-1}
    pairs = links(cubes)
    tree = {(shift(y, last_axis(y), -1), last_axis(y)) for y in cubes if any(y)}
    def origin(x, i):
        return tuple(q*a+(q-1 if b == i else 0) for b, a in enumerate(x))
    def face(b, i, j):
        return mul(u[b, i], u[shift(b, i), j], inv(u[shift(b, j), i]), inv(u[b, j]))
    def solve(b, i, j):
        v = mul(inv(decoded[b, j]), inv(face(b, i, j)), decoded[b, i],
                decoded[shift(b, i), j])
        assert (shift(b, j), i) not in decoded
        decoded[shift(b, j), i] = v
    count = [0, 0]
    for x, i in sorted(pairs, key=lambda e: (e not in tree, sum(e[0]))):
        anchor = origin(x, i)
        if (x, i) in tree:
            decoded[anchor, i] = u[anchor, i]
        else:
            j = last_axis(x)
            assert j > i
            solve(shift(anchor, j, -1), i, j)
            count[1] += 1
        for off in cube(tuple(q if j != i else 1 for j in range(4)))[1:]:
            j = last_axis(off)
            top = tuple(a+b for a, b in zip(anchor, off))
            solve(shift(top, j, -1), i, j)
            count[0] += 1
    assert decoded == u
    assert sum(count) == len(pairs)*q**3-len(cubes)+1
    return dict(coarse=shape, q=q, two=count[0], four=count[1], trees=len(tree))


def root_change():
    # One incoming link, one internal tree link, one internal cycle coordinate.
    # Two successive parallel paths represent the internal cycle after contracting its tree.
    bad = 0
    for parent in group:
        seen = set()
        for incoming, tree, extra in it.product(group, repeat=3):
            root = mul(inv(incoming), parent)
            leaf = mul(inv(tree), root)
            y = mul(inv(root), extra, leaf)
            corr = mul(y, group[3])
            g = mul(leaf, corr)
            assert mul(parent, inv(root)) == incoming
            assert mul(root, corr, inv(g)) == tree
            assert mul(root, y, corr, inv(g)) == extra
            bad += mul(root, corr, y, inv(g)) != extra
            seen.add((root, leaf, y))
        assert len(seen) == 6**3
    assert bad > 0
    return dict(tested=6**4, wrong_order_failures=bad)


def finite_ims():
    # A charged circle representation, periodic four-torus with a single -1 edge.
    n = 4
    pts = cube((n,)*4)
    idx = {x: k for k, x in enumerate(pts)}
    h = np.eye(len(pts))*8
    for k, x in enumerate(pts):
        for i in range(4):
            y = tuple(a % n for a in shift(x, i))
            h[k, idx[y]] = h[idx[y], k] = 1 if k == i == 0 else -1
    supports = np.array([[idx[tuple((a+b) % n for a,b in zip(x,z))]
                          for x in cube((2,)*4)] for z in pts])
    phi = np.zeros_like(h)
    phi[np.arange(len(pts))[:,None], supports] = .25
    np.testing.assert_allclose(np.diag(phi.T@phi), 1.)
    local = np.linalg.eigvalsh(h[supports[:,:,None], supports[:,None,:]])
    vals, vecs = np.linalg.eigh(h)
    shift_cost = 4.
    assert np.linalg.eigvalsh(h*(phi.T@phi)-h)[-1] <= shift_cost+1.e-10
    low, high = .02, 4.03
    active = vecs[:,vals <= low]
    exceptional = local[:,0] <= high
    weight = np.sum(phi[exceptional]**2, axis=0)
    assert 0 < exceptional.sum() < len(pts) and active.shape[1] == 1
    bound = 1-(low+shift_cost)/high
    assert np.linalg.eigvalsh(active.T@(weight[:,None]*active))[0] >= bound
    for a in (0., .02, 1., 4., 8., 12., 16.):
        assert np.maximum(0., a-vals).sum() <= np.maximum(0., a+4-local).sum()/16+1.e-8
    return dict(vertices=len(pts), positive_boxes=int(exceptional.sum()),
                low_rank=int(active.shape[1]), first=float(vals[0]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    results = dict(schur=[schur(q) for q in (2,3,4)],
                   interface=[interface(d,q) for d,q in
                              [((2,2,2,2),2), ((3,2,1,2),3), ((1,1,1,1),2)]],
                   incoming_root=root_change(), ims=finite_ims())
    print(json.dumps(results, sort_keys=True, indent=2))
