"""Verify the open Wilson cube geometry, transverse modes and cubic scalar multiplicity."""

from itertools import combinations, permutations, product
from math import factorial, pi, sqrt

import numpy as np


def neighbor(vertex, axis):
    out = list(vertex)
    out[axis] += 1
    return tuple(out)


def tree_path(vertex):
    start = (0, 0, 0)
    path = []
    for axis, length in enumerate(vertex):
        for _ in range(length):
            path.append((start, axis))
            start = neighbor(start, axis)
    return path


def quaternion_product(a, b):
    return np.r_[a[0]*b[0] - a[1:]@b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def inverse(q):
    return q * np.array([1, -1, -1, -1])


def word(items):
    result = np.array([1., 0., 0., 0.])
    for item in items:
        result = quaternion_product(result, item)
    return result


def angle(q):
    return np.arctan2(np.linalg.norm(q[1:]), q[0])


def modes(size):
    b = (2*np.sin(pi*np.arange(size+1)/(2*(size+1))))**2
    values = []
    for k in product(range(size+1), repeat=3):
        count = sum(i > 0 for i in k) - 1
        if count > 0:
            values.extend([b[list(k)].sum()] * count)
    return np.sort(values)


def check_geometry(size):
    vertices = list(product(range(size+1), repeat=3))
    edges = [(v, i) for v in vertices for i in range(3) if v[i] < size]
    idx = {e: i for i, e in enumerate(edges)}
    tree = {e for v in vertices for e in tree_path(v)}
    chords = [e for e in edges if e not in tree]
    faces = [(v, i, j) for v in vertices for i, j in combinations(range(3), 2)
             if v[i] < size and v[j] < size]
    assert len(tree) == len(vertices)-1 and len(chords) == 2*size**3+3*size**2
    curl = np.zeros((len(faces), len(edges)), dtype=int)
    rng = np.random.default_rng(133 + size)
    elements = rng.normal(size=(len(edges), 4))
    elements /= np.linalg.norm(elements, axis=1)[:, None]
    root = {v: word(elements[idx[e]] for e in tree_path(v)) for v in vertices}
    based = {e: word([root[e[0]], elements[i], inverse(root[neighbor(*e)])])
             for i, e in enumerate(edges)}
    face_angles = {}
    face_variables = {}
    for f, (v, i, j) in enumerate(faces):
        boundary = ((v, i), (neighbor(v, i), j), (neighbor(v, j), i), (v, j))
        indices = [idx[e] for e in boundary]
        curl[f, indices] = [1, 1, -1, -1]
        a, b, c, d = elements[indices]
        face_angles[v, i, j] = angle(word([a, b, inverse(c), inverse(d)]))
        a, b, c, d = (based[e] for e in boundary)
        face_variables[v, i, j] = word([a, b, inverse(c), inverse(d)])
    cycle = np.zeros((len(chords), len(edges)), dtype=int)
    for row, (v, axis) in enumerate(chords):
        w = neighbor(v, axis)
        paths = tree_path(v), tree_path(w)
        cycle[row, idx[v, axis]] = 1
        for orientation, path in zip((1, -1), paths):
            for edge in path:
                cycle[row, idx[edge]] += orientation
        loop = word([*(elements[idx[e]] for e in paths[0]), elements[idx[v, axis]],
                     *(inverse(elements[idx[e]]) for e in reversed(paths[1]))])
        filling = []
        for other in range(2, axis, -1):
            for height in range(v[other]):
                base = v[:other] + (height,) + (0,)*(2-other)
                filling.append((base, axis, other))
        assert 0 < len(filling) <= 2*size and len(filling) == len(set(filling))
        assert angle(loop) <= sum(face_angles[f] for f in filling) + 1e-12
    chord_cols = [idx[e] for e in chords]
    assert np.array_equal(curl[:, chord_cols] @ cycle, curl)
    selected = [i for i, (v, axis, other) in enumerate(faces) if other == 2 or v[2] == 0]
    assert len(selected) == len(chords)
    selected_curl = curl[selected]
    chart = selected_curl[:, chord_cols]
    sign, log_det = np.linalg.slogdet(chart)
    assert abs(sign) == 1 and abs(log_det) < 1e-13
    full_from_selected = np.linalg.solve(chart.T, curl[:, chord_cols].T).T
    assert np.allclose(full_from_selected @ selected_curl, curl)
    identity = np.array([1., 0., 0., 0.])
    for axis in (0, 1):
        for i in range(size + (axis == 1)):
            for j in range(size + (axis == 0)):
                link = identity
                if axis == 0:
                    for row in range(j):
                        link = quaternion_product(inverse(face_variables[(i, row, 0), 0, 1]), link)
                for k in range(size+1):
                    assert np.allclose(link, based[(i, j, k), axis], atol=3e-13)
                    if k < size:
                        link = quaternion_product(inverse(face_variables[(i, j, k), axis, 2]), link)
    eig, eigvecs = np.linalg.eigh(curl.T @ curl)
    positive = eig > 1e-9
    assert np.allclose(eig[positive], modes(size), atol=3e-12)
    lowest = eigvecs[:, np.isclose(eig, eig[positive][0])]
    assert lowest.shape[1] == 3
    if size <= 3:
        characters = []
        for perm in permutations(range(3)):
            for signs in product((-1, 1), repeat=3):
                def transform(v):
                    return tuple(v[i] if s > 0 else size-v[i] for i, s in zip(perm, signs))

                transported = np.empty_like(lowest)
                for i, (v, axis) in enumerate(edges):
                    g, h = transform(v), transform(neighbor(v, axis))
                    new_axis = perm.index(axis)
                    if g[new_axis] < h[new_axis]:
                        target, sign = g, 1
                    else:
                        target, sign = h, -1
                    transported[idx[target, new_axis]] = sign * lowest[i]
                matrix = lowest.T @ transported
                assert np.allclose(matrix.T @ matrix, np.eye(3), atol=1e-12)
                characters.append((np.trace(matrix)**2 + np.trace(matrix @ matrix))/2)
        assert len(characters) == 8*factorial(3)
        assert np.isclose(np.mean(characters), 1, atol=1e-13)
    print(f"R={size}: {len(chords)} chords, {len(faces)} faces, "
          "exact face reconstruction, filling and curl spectrum verified")


def check_weights(size):
    c = modes(size)
    energies = 4*np.arcsinh(np.sqrt(c)/2)
    weights = 3*c/(2*(4+c))
    lowest = np.isclose(energies, energies[0], rtol=0, atol=1e-12)
    assert lowest.sum() == 3
    fraction = weights[lowest].sum()/weights.sum()
    filtered = weights * -np.expm1(-energies)
    inverse_atom = filtered.sum() / filtered[lowest].sum()

    def reduced(time):
        return filtered @ np.exp(-time*(energies-energies[0]))

    late = 30*(size+1)
    doubling = reduced(0)*reduced(2*late)/reduced(late)**2
    assert 0.999*inverse_atom <= doubling <= inverse_atom*(1+1e-12)
    print(f"R={size:2d}: (R+1)E1={energies[0]*(size+1):.7f}, "
          f"R^5*lowest_fraction={size**5*fraction:.7f}, "
          f"late J/R^6={doubling/size**6:.7f}")


if __name__ == "__main__":
    for side in (1, 2, 3, 4):
        check_geometry(side)
    for side in (4, 8, 16, 32):
        check_weights(side)
    print(f"Energy coefficient 2 sqrt(2) pi = {2*sqrt(2)*pi:.8f}")
