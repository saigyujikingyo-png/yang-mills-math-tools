"""Torus reconstruction, all short words, centre defects and averaged assignments."""
from itertools import combinations, product
from math import prod
import numpy as np
from scipy.spatial.transform import Rotation


def qmul(a, b):
    a, b = np.broadcast_arrays(a, b)
    s = a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    v = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((s[..., None], v), axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def ad(a):
    return Rotation.from_quat(a[:, [1, 2, 3, 0]]).as_matrix()


def normalized(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def complex_data(n, h):
    d = (n, n, n, h)
    sites = list(product(*(range(i) for i in d)))
    ids = {s: i for i, s in enumerate(sites)}
    def next_site(i, a, sign=1):
        s = list(sites[i])
        s[a] = (s[a] + sign) % d[a]
        return ids[tuple(s)]
    edges = [(i, next_site(i, a), a) for i, s in enumerate(sites)
             for a in range(4) if a < 3 or s[3] < h-1]
    lookup = {(i, a): k+1 for k, (i, j, a) in enumerate(edges)}
    def loop(i, a, b, sa=1, sb=1):
        word, j = [], i
        for x, sign in ((a, sa), (b, sb), (a, -sa), (b, -sb)):
            k = next_site(j, x, sign)
            word.append(sign*lookup[j if sign == 1 else k, x])
            j = k
        assert j == i
        return word
    faces = [(i, loop(i, a, b)) for i, s in enumerate(sites)
             for a, b in combinations(range(4), 2) if b < 3 or s[3] < h-1]
    frame = np.array([[loop(i, 0, b, sa, sb) for b in (1, 2)
                       for sa, sb in product((-1, 1), repeat=2)]
                      for i in range(len(sites))])
    for words in abs(frame):
        assert len(set(words[:, 2])) == 8
        assert all((words == e).sum() == 1 for e in words[:, 2])
    roots = np.array([i for i, word in faces])
    face_edges = np.array([word for i, word in faces])
    e = np.array(edges)
    assert len(e) == (4*h-1)*n**3 and len(roots) == (6*h-3)*n**3
    loops = []
    for a in range(3):
        v = 0
        chain = []
        for j in range(n):
            chain.append(lookup[v, a]-1)
            v = next_site(v, a)
        assert v == 0
        loops.append(chain)
    return sites, e, roots, face_edges, frame, np.array(loops)


def read_word(q, word):
    d = np.concatenate([np.array([[1., 0., 0., 0.]]), q, inv(q[::-1])])
    x = d[word[..., 0]]
    for j in range(1, word.shape[-1]):
        x = qmul(x, d[word[..., j]])
    return x


def readings(g, q, both=None):
    sites, edges, roots, faces, paths, _ = g
    x, y, _ = edges.T
    f = read_word(q, faces)
    a = read_word(q, paths)
    p, r = a[:, ::2], a[:, 1::2]
    w = np.stack((p, r, qmul(p, r)), axis=2).reshape(len(sites), 12, 4)
    mat = np.stack((p[..., 1:], r[..., 1:], np.cross(p[..., 1:], r[..., 1:])), axis=-1)
    cond = np.linalg.norm(mat[..., 2], axis=-1)
    index = np.argmax(cond, axis=-1) if both is None else both
    ids = np.arange(len(sites)), index
    J = cond[ids]
    u, _, vh = np.linalg.svd(mat[ids])
    rot = u @ vh
    assert np.all(np.linalg.det(rot) > .99999999)
    lift = Rotation.from_matrix(rot.transpose(0, 2, 1)).as_quat()[:, [3, 0, 1, 2]]
    e = qmul(qmul(lift[x], q), inv(lift[y]))
    b = qmul(qmul(lift[roots], f), inv(lift[roots]))
    # First evaluate complete quaternion words, then cross-check by traces.
    tr = qmul(qmul(q[:, None, :], w[y]), inv(q)[:, None, :])
    t = qmul(w[x, :, None, :], tr[:, None, :, :])[..., 0]
    m = np.einsum("nik,nkl,njl->nij", w[x, :, 1:], ad(q), w[y, :, 1:])
    assert np.max(abs(m + t - w[x, :, None, 0]*w[y, None, :, 0])) < 2e-13
    we = np.column_stack([w[x, :, 0], w[y, :, 0], t.reshape(len(q), -1)])
    wf = np.column_stack([w[roots, :, 0], f[:, 0],
                          qmul(w[roots], f[:, None, :])[..., 0]])
    assert we.shape[1] == 168 and wf.shape[1] == 25
    return index, J, e, b, we, wf


def invariant_signs(g, sign):
    _, _, _, faces, _, loops = g
    return np.prod(sign[np.abs(faces)-1], axis=1), np.prod(sign[loops], axis=1)


def gauge(g, field, vertex):
    _, edges, *_ = g
    x, y, _ = edges.T
    return qmul(qmul(vertex[x], field), inv(vertex[y]))


def check_torus(n, h, rng):
    g = complex_data(n, h)
    sites, edges, roots, faces, _, _ = g
    x, y, _ = edges.T
    V, M = len(sites), len(edges)
    a = normalized(rng.normal(size=(M, 4)))
    index, J, E, B, we, wf = readings(g, a)
    fixed = gauge(g, a, normalized(rng.normal(size=(V, 4))))
    twists = np.array([-1 if axis in (0, 2) and sites[i][axis] == n-1 else 1
                       for i, _, axis in edges])
    c0, t0 = invariant_signs(g, twists)
    assert np.all(c0 == 1) and tuple(t0) == (-1, 1, -1)
    # Make yz defects without changing the xy and xz frame loops.
    dsgn = twists * np.array([-1 if axis == 1 and sites[i][1:3] == (0, 0) else 1
                              for i, _, axis in edges])
    counts = []
    for kind in ("flat", "defects", "perturbed", "independent"):
        ss = twists if kind == "flat" else dsgn
        field = fixed*ss[:, None]
        if kind == "perturbed":
            field[rng.choice(M, 8, replace=False)] *= -1
            field = normalized(field + rng.normal(size=field.shape)*1e-6)
        if kind == "independent":
            field = normalized(rng.normal(size=field.shape))
        _, _, Ep, Bp, wp, up = readings(g, field, index)
        sig = np.where(np.sum(E*Ep, axis=1) >= 0, 1, -1)
        d = np.linalg.norm(E-sig[:, None]*Ep, axis=1)
        b = np.linalg.norm(B-Bp, axis=1)
        aa = np.sum((ad(E)-ad(Ep))**2, axis=(1, 2))
        assert np.min(aa/4-d*d) > -1e-12
        c, t = invariant_signs(g, sig)
        eps = np.max(abs(we-wp), axis=1)
        epf = np.max(abs(wf-up), axis=1)
        assert np.max(d*np.minimum(J[x], J[y])**2-100*eps) < 1e-10
        assert np.max(b*J[roots]**2 - 47*epf) < 1e-10
        delta = b + d[np.abs(faces)-1].sum(axis=1)
        assert np.all(delta[c < 0] > 2 - 1e-10)
        counts.append(np.sum(c < 0))
        if kind == "flat":
            assert eps.max() < 1e-12 and epf.max() < 1e-12
        if kind in ("flat", "defects"):
            truth, periods = invariant_signs(g, ss)
            assert np.array_equal(truth, c) and np.array_equal(periods, t)
            assert np.max(d) < 1e-12
            # Reconstruct a vertex sign field with no linear solver.
            z = np.zeros(V, dtype=int)
            z[0] = 1
            for _ in range(V):
                for i, j, s in zip(x, y, sig * ss):
                    if z[i]:
                        z[j] = s * z[i]
                    elif z[j]:
                        z[i] = s * z[j]
            assert np.all(z[x]*z[y] == sig * ss)
    assert counts[0] == 0 < counts[1]
    return 4 * (we.size + wf.size), list(map(int, counts))


def assignment(rng):
    for _ in range(100):
        W = rng.normal(size=(2, 2))
        a = (W[0, 0]+W[1, 1])/2
        b = (W[0, 1]+W[1, 0])/2
        assert abs(min(a, b) - W.mean() + abs(a-b)/2) < 1e-14
    for n in range(3, 12):
        M = rng.normal(size=(n, n))
        Q = np.eye(n)[rng.permutation(n)]
        C = M - M.mean(1)[:, None] - M.mean(0) + M.mean()
        assert abs((Q*M).sum()/n-M.mean()-((Q-1/n)*C).sum()/n) < 1e-14


def test():
    r = np.random.default_rng(981027)
    assignment(r)
    out = [check_torus(n, h, r) for n, h in ((4, 1), (4, 2), (5, 3))]
    print("Gauge", sum(x for x, _ in out), "word pairs, defect counts", [y for _, y in out])


if __name__ == "__main__":
    test()

