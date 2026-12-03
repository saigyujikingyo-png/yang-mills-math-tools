"""Four-dimensional tree, face, and boundary determinants in the pressure bounds."""

from collections import deque
from itertools import combinations, product

import numpy as np
from scipy.sparse.linalg import splu

from scalar.shell_flux import box_geometry, forest_chords, incidence, shifted


def surface_tree(width):
    root = (-width,) * 4
    visited = {root}
    tree = set()
    todo = deque([root])
    while todo:
        x = todo.popleft()
        for axis in range(4):
            for step in (-1, 1):
                y = shifted(x, axis, step)
                if max(map(abs, y)) != width or y in visited:
                    continue
                visited.add(y)
                tree.add((x if step == 1 else y, axis))
                todo.append(y)
    size = 2 * width + 1
    assert len(tree) == size**4 - (size-2)**4 - 1
    return tree


def logdet(matrix):
    factor = splu(matrix.tocsc())
    return np.log(np.abs(factor.U.diagonal())).sum()


def check_determinants(width):
    edges, _, faces = box_geometry(width)
    full = incidence(faces, edges)
    internal = np.diff(full.indptr) == 4
    skin_tree = surface_tree(width)
    relative_columns = forest_chords(edges, width, 0)
    free_columns = [index for index in relative_columns if edges[index] not in skin_tree]
    dim = 2 * width + 1
    assert len(free_columns) == 4*(dim-1)*dim**3 - dim**4 + 1
    assert len(relative_columns) == len(free_columns) + len(skin_tree)
    pure = full[internal][:, free_columns]
    free_hessian = pure.T @ pure
    inner = full[internal][:, relative_columns]
    mixed = full[~internal][:, relative_columns]
    pinned_hessian = inner.T @ inner + 2*(mixed.T @ mixed)
    select = [i for i, col in enumerate(relative_columns) if edges[col] not in skin_tree]
    delta = pinned_hessian[select][:, select] - free_hessian
    rows, cols = delta.nonzero()
    assert np.array_equal(rows, cols) and np.min(delta.data) >= 2
    assert len(rows) <= 24*(dim-1)*dim**2
    if width == 1:
        for gram in (free_hessian, pinned_hessian):
            eigenvalues = np.linalg.eigvalsh(gram.toarray())
            assert eigenvalues[0] > 0
            np.testing.assert_allclose(logdet(gram), np.log(eigenvalues).sum(), rtol=1e-13)
    print(f"r={dim}, free and pinned chords {len(free_columns)}, {len(relative_columns)}, "
          f"added diagonal rank {len(rows)}, log determinants "
          f"{logdet(free_hessian):.8f}, {logdet(pinned_hessian):.8f}")


def check_partition(sides, width):
    def owner(x):
        blocks = tuple(xi//(width+1) for xi in x)
        if any(xi % (width+1) == width or b >= n//(width+1)
               for xi, b, n in zip(x, blocks, sides)):
            return None
        return blocks

    sites = list(product(*(range(n) for n in sides)))
    owners = {x: owner(x) for x in sites}

    def plus(x, i):
        return tuple((xi + (i == j)) % sides[j] for j, xi in enumerate(x))

    inside = {(x,i): owners[x] for x in sites for i in range(4)
              if owners[x] is not None and owners[x] == owners[plus(x,i)]}
    counts = {0: 0, 1: 0, 4: 0}
    for x in sites:
        for i, j in combinations(range(4), 2):
            face = ((x,i), (plus(x,i),j), (plus(x,j),i), (x,j))
            boxes = [inside[e] for e in face if e in inside]
            assert len(set(boxes)) <= 1
            counts[len(boxes)] += 1
    nbox = np.prod([n//(width+1) for n in sides])
    assert counts[4] == nbox * 6*(width-1)**2 * width**2
    assert counts[1] == nbox * 24*(width-1) * width**2
    print(f"torus {sides}, block width {width}, faces touching 0, 1, 4 inside edges: {counts}")


if __name__ == "__main__":
    for w in (1, 2):
        check_determinants(w)
    check_partition((8,9,10,11), 3)
