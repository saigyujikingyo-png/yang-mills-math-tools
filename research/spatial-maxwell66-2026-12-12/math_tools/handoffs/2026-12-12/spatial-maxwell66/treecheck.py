"""Matrix and geometry checks for the periodic Schur complements and the open trees."""
from itertools import product
from math import prod
import numpy as np


def geometry(dims, periodic):
    site = list(product(*(range(q) for q in dims)))
    index = {s: i for i, s in enumerate(site)}
    edges = {}
    for s in site:
        for j, q in enumerate(dims):
            if periodic or s[j] + 1 < q:
                t = tuple((s[i] + (j == i)) % w for i, w in enumerate(dims))
                edges[s, j] = (s, t)
    D = np.zeros((len(edges), len(site)), int)
    num = {k: i for i, k in enumerate(edges)}
    faces = []
    for k, (s, t) in edges.items():
        D[num[k], index[s]] = -1
        D[num[k], index[t]] = 1
        axis = k[1]
        for j in range(axis):
            if (s, j) in edges:
                a = edges[s, j][1]
                faces.append([num[k], num[t, j], num[s, j], num[a, axis]])
    C = np.zeros((len(faces), len(edges)), int)
    for i, face in enumerate(faces):
        C[i, face] = [1, 1, -1, -1]
    assert not np.any(C @ D)
    return edges, D.astype(float), C.astype(float)


def chords(D, order):
    vertices = list(range(D.shape[1]))

    def root(x):
        while vertices[x] != x:
            x = vertices[x]
        return x

    tree, free = [], []
    for i in order:
        a, b = map(root, np.flatnonzero(D[i]))
        if a == b:
            free.append(i)
        else:
            vertices[a] = b
            tree.append(i)
    assert len(tree) == len(vertices) - 1
    assert abs(np.linalg.det(D[tree, 1:])) == 1
    return tree, free


def hierarchy(origin, dims, parent):
    active = [j for j, q in enumerate(dims) if q >= 2]
    if not active:
        return
    for choice in product((0, 1), repeat=len(active)):
        high = [j for j, v in zip(active, choice) if v]
        lo = tuple(x + ((q // 2) if j in high else 0)
                   for j, (x, q) in enumerate(zip(origin, dims)))
        size = tuple((q + (j in high)) // 2 if q >= 2 else 1 for j, q in enumerate(dims))
        if high:
            assert lo not in parent
            parent[lo] = tuple(x - (j == high[-1]) for j, x in enumerate(lo))
        hierarchy(lo, size, parent)


def tree_geometry():
    count = 0
    for dims in product(range(2, 10), repeat=3):
        parent = {}
        hierarchy((0, 0, 0), dims, parent)
        assert len(parent) == prod(dims) - 1
        for s in parent:
            t = s
            last = None
            seg = []
            while t != (0, 0, 0):
                a = parent[t]
                j = next(i for i in range(3) if t[i] != a[i])
                assert sum(t) == sum(a) + 1 and t[j] == a[j] + 1
                if j == last:
                    seg[-1] += 1
                else:
                    seg.append(1)
                last, t = j, a
            assert len(seg) <= 3 * (max(dims) - 1).bit_length()
            assert sum(seg) == sum(s)
            count += 1
    return count


def schur(H, chosen):
    other = np.setdiff1d(np.arange(len(H)), chosen)
    off = H[np.ix_(other, chosen)]
    return H[np.ix_(chosen, chosen)] - off.T @ np.linalg.solve(H[np.ix_(other, other)], off)


def periodic():
    rng = np.random.default_rng(660157)
    err = count = 0
    for L in (3, 4):
        dims = (L,) * 3
        _, D, C = geometry(dims, True)
        e, v = D.shape
        lap = C.T @ C
        lam = np.array([4 * sum(np.sin(np.pi * i / L)**2 for i in k)
                        for k in product(range(L), repeat=3)])
        assert np.allclose(np.sort(lam), np.linalg.eigvalsh(D.T @ D))
        transverse = np.linalg.svd(D.T, full_matrices=True)[2][v-1:].T
        eigen, rotation = np.linalg.eigh(transverse.T @ lap @ transverse)
        U = transverse @ rotation
        assert np.allclose(eigen, sorted([0.]*3 + list(lam[1:])*2))
        for b in (2, 3):
            def q(x):
                a = np.arccosh(1 + np.maximum(x, 1.e-10) / 2)
                return np.where(x < 1.e-9, 2./b, 2 * np.sinh(a) / np.tanh(b * a))

            S0 = (U * q(eigen)) @ U.T
            goal = (np.log(v) + 3 * np.log(2/b)
                    + np.sum(2*np.log(q(lam[1:])) - np.log(lam[1:])))
            count += 1
            for eps in (0.05, 1.e-5):
                # Assemble the finite slab including the time links, no Fourier transforms.
                nt = 2*b - 1
                offset = nt * e
                h = np.zeros((offset + 2*b*v, offset + 2*b*v))
                h[:offset, :offset] = np.kron(np.eye(nt), lap)
                for i in range(2*b):
                    z = slice(offset + i*v, offset + (i+1)*v)
                    h[z,z] = D.T @ D
                    for j, sign in [(i-1, 1), (i, -1)]:
                        if 0 <= j < nt:
                            y = slice(j*e, j*e+e)
                            h[y,y] += np.eye(e)
                            h[z,y] = sign * D.T
                            h[y,z] = sign * D
                            if j == i and i >= 1:
                                x = slice((j-1)*e, j*e)
                                h[y,x] = h[x,y] = -np.eye(e)
                h += eps * np.eye(len(h))
                S = schur(h, np.arange((b-1)*e, b*e))
                err = max(err, np.max(abs(S @ U - U * q(eigen + eps))))
                assert np.linalg.eigvalsh(S - S0)[0] > -1.e-10
                for rep in range(6):
                    order = list(range(e)) if rep == 0 else rng.permutation(e)
                    tree, free = chords(D, order)
                    I = np.ix_(free, free)
                    direct = 2*np.log(np.diag(np.linalg.cholesky(S0[I]))).sum()
                    det = np.linalg.slogdet(S[I])[1]
                    err = max(err, abs(direct-goal))
                    assert det >= goal - 1.e-10
                    piv = np.diag(np.linalg.cholesky(S[I][::-1, ::-1]))**2
                    assert piv.min() >= eps and piv.max() <= 21/4 + 2*eps
                    for k in (0, 1, len(free)//2, len(free)-1):
                        J = np.ix_(free[k:], free[k:])
                        fit = 1/np.linalg.inv(S[J])[0,0]
                        err = max(err, abs(piv[-1-k] - fit))
                    T = D[tree]
                    assert np.min(np.linalg.eigvalsh(T.T@T)[1:]
                                  - np.arange(1,v)**2/(2*v*v)) > 0
                    count += len(piv)
    assert err < 2.e-9
    return count, err


if __name__ == '__main__':
    print("open tree paths", tree_geometry())
    print("periodic cases and pivots, max error", periodic())
