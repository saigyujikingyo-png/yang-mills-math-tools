"""Exact tile certificates and finite checks for NO. No Wilson samples."""
from itertools import combinations, product, permutations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe)\b", src)
    env = {**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libs))}
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Holonomy213\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results += [(name, "") for name in re.findall(
        r"'Holonomy213\.(\w+)' does not depend on any axioms", proc.stdout)]
    declared = re.findall(r"^theorem\s+(\w+)", src, re.MULTILINE)
    printed = re.findall(r"^#print axioms\s+(\w+)", src, re.MULTILINE)
    assert len(declared) == len(set(declared)) == 82
    assert sorted(declared) == sorted(printed) == sorted(name for name, _ in results)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, ax in results)
    print("audited Lean declarations", len(declared))


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def shift(v, axis, n=1):
    return tuple(t + n * int(i == axis) for i, t in enumerate(v))


def oriented_face(v, i, j):
    # Positive links in perimeter order, signs + + - -.
    return ((v, i), (shift(v, i), j), (shift(v, j), i), (v, j))


def box(shape):
    edges, faces = [], []

    def inside(v, axes):
        return all(i in axes or 0 < v[i] < n for i, n in enumerate(shape))

    for v in product(*(range(n+1) for n in shape)):
        for axis, n in enumerate(shape):
            if v[axis] < n:
                edges.append((v, axis))
        for i, j in combinations(range(len(shape)), 2):
            if v[i] < shape[i] and v[j] < shape[j] and inside(v, (i, j)):
                faces.append(oriented_face(v, i, j))
    slots = [e for e in edges if inside(e[0], (e[1],))]
    return edges, slots, faces


def rank_mod(mat, prime=65537):
    # Every product is bounded above by (prime-1)^2 before reduction.
    mat = np.array(mat, dtype=np.int64) % prime
    row = 0
    for col in range(mat.shape[1]):
        nz = np.flatnonzero(mat[row:, col])
        if len(nz) == 0:
            continue
        k = row + nz[0]
        mat[[row, k]] = mat[[k, row]]
        pivot = mat[row] * pow(int(mat[row, col]), -1, prime) % prime
        block = mat[row+1:, col:]
        block[:] = (block-block[:, 0:1]*pivot[None, col:]) % prime
        row += 1
        if row == len(mat):
            break
    return row


def additive_jacobian(edges, slots, faces):
    entries = [pow(j, -1, 65537) for j in range(1, 3*len(edges)+1)]
    field = dict(zip(edges, np.asarray(entries, dtype=np.int64).reshape(-1, 3)))
    key = {edge: i for i, edge in enumerate(slots)}
    jac = np.zeros((len(faces), len(slots), 3), dtype=np.int64)
    for r, (a, b, c, d) in enumerate(faces):
        f = field[a]+field[b]-field[c]-field[d]
        for e, sign in ((a, 1), (b, 1), (c, -1), (d, -1)):
            if e in key:
                jac[r, key[e]] = sign*f
    return jac.reshape(len(faces), -1)


def layer_shapes():
    sizes = ((2, 3), (4, 5), (4, 5))
    return sorted({(2,)+s for k in [1, 2, 3] for b in combinations(sizes, k)
                   for s in product(*b)})


def certificates():
    assert len(layer_shapes()) == 20
    count = 0
    for shape in layer_shapes():
        edges, slots, faces = box(shape)
        jac = additive_jacobian(edges, slots, faces)
        rank = rank_mod(jac)
        assert rank == len(faces)
        # A second certificate for the very same integer matrix.
        # No overflow: 576*(4*65536)^2 < 2^46.
        assert jac.shape[1] <= 576 and np.max(abs(jac)) <= 4*65536
        assert rank_mod(jac @ jac.T, 1000003) == rank
        print("tile", "x".join(map(str, shape)), "rank / columns", rank, jac.shape[1])
        count += rank
    print("two exact certificates per tile, total rows", count)


def cells(lengths, periodic):
    pairs, points = [], []
    left = 0
    for k in lengths:
        points.append((left, 0))
        pairs.append((left, k))
        left += k
    if not periodic:
        points.append((left, 0))
    return points+pairs


def tilings():
    count = 0
    for ts, ys, zs in product(((2,), (3,), (2, 3), (2, 2, 3)),
                              ((4, 4, 4), (4, 5, 4)), ((5, 5, 4), (5, 5, 5))):
        H, Y, Z = map(sum, (ts, ys, zs))

        def wrap(v):
            return (v[0], v[1], v[2] % Y, v[3] % Z)

        expected = set()
        for v in product(range(3), range(H+1), range(Y), range(Z)):
            for i, j in combinations(range(4), 2):
                if v[0] == 2 and i == 0 or v[1] == H and 1 in (i, j):
                    continue
                if v[0] in (0, 2) and i != 0 or v[1] in (0, H) and 1 not in (i, j):
                    continue
                expected.add((v, i, j))
        labels, rows = {}, {}
        for tile in product(cells(ts, False), cells(ys, True), cells(zs, True)):
            if tile[0] in ((0, 0), (H, 0)):
                continue
            axes = [0]+[i+1 for i, (_, n) in enumerate(tile) if n]
            shape = (2,)+tuple(n for _, n in tile if n)
            if len(axes) == 1:
                continue
            assert shape in layer_shapes()

            def embed(v):
                start = [0]+[u for u, _ in tile]
                for i, a in enumerate(axes):
                    start[a] += v[i]
                return wrap(start)

            _, slots, faces = box(shape)
            for v, a in slots:
                e = (embed(v), axes[a])
                assert e not in labels
                labels[e] = tile
            for f in faces:
                (v, i), (_, j) = f[:2]
                key = (embed(v), axes[i], axes[j])
                assert key not in rows
                rows[key] = tile, tuple((embed(v), axes[a]) for v, a in f)
        assert set(rows) == expected and len(expected) == (9*H-5)*Y*Z
        for tile, bdry in rows.values():
            for e in bdry:
                owner = labels.get(e, tile)
                assert owner == tile or sum(n > 0 for _, n in owner) < sum(n > 0 for _, n in tile)
        count += len(rows)
    print("16 periodic partitions, faces checked once each", count)


def unit(a):
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def inv(a):
    return a*np.array([1, -1, -1, -1])


def mul(a, b):
    a, b = np.broadcast_arrays(a, b)
    s = a[..., 0]*b[..., 0]-np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    x = (a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]
         + np.cross(a[..., 1:], b[..., 1:]))
    return np.concatenate([s[..., None], x], axis=-1)


def ident(shape=()):
    out = np.zeros(tuple(shape)+(4,))
    out[..., 0] = 1.
    return out


def imag(a):
    return np.concatenate((0*a[..., :1], a), axis=-1)


def ad(q, a):
    return mul(mul(q, imag(a)), inv(q))[..., 1:]


def stereo(x):
    d = np.sum(x*x, axis=-1, keepdims=True)
    return np.concatenate([1-d, 2*x], axis=-1)/(1+d)


def one_layer():
    rng = np.random.default_rng(21301)
    n = 0
    err = 0.
    for H, Y, Z in ((2, 3, 4), (3, 5, 3), (4, 4, 6), (6, 5, 5)):
        sites = list(product(range(1, H), range(Y), range(Z)))
        number = {v: j for j, v in enumerate(sites)}
        k = len(sites)
        faces = []
        for v in sites:
            t, y, z = v
            faces.extend(((shift(v, 0, -1), v), (v, (t, (y+1) % Y, z)), (v, (t, y, (z+1) % Z))))
        assert len(faces) == 3*k == (3*H-2)*Y*Z-Y*Z
        A = unit(rng.normal(size=(3*k, 4)))
        nrm = unit(rng.normal(size=(k, 3)))
        X = unit(rng.normal(size=(k+1, 4)))
        V = rng.normal(size=(k+1, 3))
        V[-1] = 0
        W = np.zeros((3*k, 3))
        D = np.zeros((3*k, k, 3))
        rhs = 0.
        for row, (a, b) in enumerate(faces):
            j = number[b]
            w = ad(A[row], nrm[j])*(-1 if row % 3 == 0 else 1)
            W[row] = w
            if a in number:
                D[row, number[a]] += w
            D[row, j] -= ad(inv(A[row]), w)
            if row % 3 == 2:
                block = np.stack([nrm[row//3], W[row-1], w])
                rhs += np.linalg.slogdet(block)[1]
        lhs = np.linalg.slogdet(D.reshape(3*k, 3*k))[1]
        close(lhs, rhs)
        n += 3*k
        # Check the left differential on all retained temporal and spatial rows.
        C = unit(rng.normal(size=(3*k, 4)))
        s = np.array([number.get(a, k) for a, _ in faces])
        e = np.array([number[b] for _, b in faces])

        def loops(h):
            R = mul(stereo(h*V/2), X)
            return mul(mul(R[s], C), inv(mul(A, R[e])))

        dh = 2.e-6
        fd = (loops(-dh)[:, 0]-loops(dh)[:, 0])/(2*dh)
        calc = np.sum(loops(0.)[:, 1:]*(V[s]-ad(A, V[e])), axis=-1)
        err = max(err, np.max(abs(fd-calc)))
        close(fd, calc)
    print("width one rows", n, "largest left differential error", f"{err:.4g}")


def rectangles():
    rng = np.random.default_rng(21302)
    checked = accepted = 0
    for rows, cols in product((2, 4, 9), (2, 3, 5)):
        for _ in range(50):
            # A finite product reference with a return depending on both ends.
            wx = rng.dirichlet(np.ones(rows))
            wy = rng.dirichlet(np.ones(cols))
            weights = wx[:, None]*wy
            M = np.exp(rng.normal(size=(rows, cols)))
            rate = rng.uniform(.1, 1., size=M.shape)
            ret = np.exp(rng.normal(size=M.shape))
            p = M*ret/np.sum(weights*M*ret)
            good = p*rate
            m = M*rate
            idx = np.floor(np.log(m)).astype(int)
            for j in np.unique(idx):
                E = ((idx == j) & (good >= .25)).astype(float)
                if not E.any():
                    continue
                delta = np.sum(weights*E)
                rect = np.sum(wx[:, None]*wx*((E*wy)@E.T)**2)
                assert rect+1.e-14 >= delta**4
                xx, yy = np.nonzero(E)
                x, t, y, u = xx[:, None], xx, yy[:, None], yy
                hit = E[x, u]*E[t, y]
                price = np.minimum(1., m[x, u]*m[t, y]/(m[x, y]*m[t, u]))
                mass = np.sum(hit*price*weights[x, y]*weights[t, u]*good[x, y]*good[t, u])
                assert mass+1.e-14 >= math.exp(-2)*rect/16
                assert np.all(price*m[x, y]*m[t, u] <= m[x, u]*m[t, y]+1.e-12)
                accepted += 1
            checked += 1
    print("weighted endpoint tables", checked, "tested equal-log intervals", accepted)


def tube_geometry():
    count = normals = 0
    for H, Y, Z, d in ((7, 7, 8, 1), (8, 9, 7, 2), (11, 8, 9, 7)):
        sizes = (2*H, 2*d+7, Y, Z)

        def wrap(v):
            return tuple(a % b for a, b in zip(v, sizes))

        def face(v, i, j):
            return frozenset((wrap(w), k) for w, k in oriented_face(v, *sorted((i, j))))

        owner = {}
        for t, y, z in product(range(2, H-1, 3), range(0, 3*(Y//3), 3), range(0, 3*(Z//3), 3)):
            for tau in (t, -t):
                keys = set()
                for x in range(d+1):
                    for b in [0, 1]:
                        keys.add(((tau, x, y+b, z), 3))
                        keys.add(((tau, x, y, z+b), 2))
                    if x < d:
                        for u, v in ((0, 1), (1, 0), (1, 1)):
                            keys.add(((tau, x, y+u, z+v), 1))
                assert len(keys) == 7*d+4
                for w, axis in keys:
                    owner[wrap(w), axis] = count
                count += 1
        used = set()
        for (w, i), tube in owner.items():
            normal = face(w, 0, i)
            assert len(normal & owner.keys()) == 1 and normal not in used
            used.add(normal)
            normals += 1
            for j in range(4):
                if j == i:
                    continue
                for v in (w, shift(w, j, -1)):
                    assert {owner[e] for e in face(v, i, j) if e in owner} == {tube}
    print("face-separated tubes", count, "distinct unused normal faces", normals)


def length(a):
    return np.sqrt(np.maximum(0., 2*(1-abs(a[..., 0]))))


def product4(A):
    return mul(mul(A[..., 0, :], A[..., 1, :]), mul(A[..., 2, :], A[..., 3, :]))


def tube_projective():
    rng = np.random.default_rng(21303)
    n = 96
    count = 0
    for d in (1, 2, 9, 29):
        slots = (n, d+1, 4)
        E = unit(rng.normal(size=slots+(4,)))
        X = unit(rng.normal(size=(n, d, 4, 4)))

        def sides(E, X):
            return mul(mul(X, E[:, 1:]), inv(mul(E[:, :-1], np.roll(X, -1, axis=2))))

        # Gauge along one column and a three-edge tree in each square.
        G = ident(slots)
        for k in range(d):
            G[:, k+1, 0] = mul(G[:, k, 0], X[:, k, 0])
        for i in range(3):
            G[:, :, i+1] = mul(G[:, :, i], E[:, :, i])
        W = mul(mul(G, E), inv(np.roll(G, -1, axis=2)))
        T = mul(mul(G[:, :-1], X), inv(G[:, 1:]))
        close(W[:, :, :3], ident())
        close(T[:, :, 0], ident())
        close(sides(W, T)[..., 0], sides(E, X)[..., 0])
        caps = length(product4(E))
        assert np.all(abs(caps[:, -1]-caps[:, 0]) <= length(sides(E, X)).sum(axis=(1, 2))+1.e-12)
        dist = lambda a: np.sum((a-ident())**2, axis=-1)
        assert np.all(dist(T).sum(axis=(1, 2)) <= 9*dist(sides(E, X)).sum(axis=(1, 2))+1.e-10)
        close(dist(W).sum(axis=2), dist(product4(E)))

        for B in (1., 1.e2, 1.e4):
            eps = 1/math.sqrt(B)
            S = ident(slots)
            S[:n//2, :, 3, 0] = 1-eps**2/2
            S[:n//2, :, 3, 1] = eps*math.sqrt(1-eps**2/4)
            # Perturbations of chord at most eps/(128*d).
            S = mul(stereo(unit(rng.normal(size=slots+(3,)))*(eps/(256*d))), S)
            V = stereo(unit(rng.normal(size=(n, d, 4, 3)))*(eps/(256*d)))
            V[:, :, 0] = ident()
            assert length(sides(S, V)).max() <= eps/(32*d)+1.e-9
            D = length(product4(S))
            assert np.all(D[:n//2, 0]-D[n//2:, -1] > eps/2)
            assert np.all(D[:n//2, -1]-D[n//2:, 0] > eps/2)
            count += n
    print("noncommuting frames and tube perturbations", count)


PAIRS = list(combinations(range(5), 2))


def determinant_batch(A, prime):
    n = A.shape[-1]
    assert A.dtype == np.int64
    out = np.zeros(A.shape[:-2], dtype=np.int64)
    for perm in permutations(range(n)):
        term = 1
        for i in range(n):
            term = term*A[..., i, perm[i]] % prime
        s = sum(perm[i] > perm[j] for i, j in combinations(range(n), 2))
        out += (-1 if s % 2 else 1)*term
    return out % prime


def fill(values, diag):
    M = np.empty(values.shape[:-1]+(5, 5), dtype=np.int64)
    M[..., range(5), range(5)] = diag
    for k, (i, j) in enumerate(PAIRS):
        M[..., i, j] = M[..., j, i] = values[..., k]
    return M


def mixed_tables():
    # Each assignment with a mixed choice on the four 0i pairs.
    labels = np.asarray([s for s in product([0, 1], repeat=10) if len(set(s[:4])) > 1])
    p = 1000000007
    assert labels.shape == (896, 10)
    rows = np.array([[[2, 7, 11], [8, 13, -29], [19, -10, 4], [32, 17, 5]],
                     [[20, -3, 16], [30, 14, 2], [-24, -47, 11], [65, -21, 3]]], dtype=np.int64)
    X = np.concatenate((np.zeros((2, 1, 3), dtype=np.int64), rows), axis=1)
    b = np.stack([2*np.sum((X[:, i]-X[:, j])**2, axis=1) for i, j in PAIRS], axis=1)

    def lead(v):
        D = fill(v, 0)
        C = D[..., 1:, :1]+D[..., :1, 1:]-D[..., 1:, 1:]
        return determinant_batch(C, p)

    assert np.all(lead(b) == 0)
    assert np.all(lead(b[labels, np.arange(10)]) != 0)
    # Rational stereographic points on S^3 for the full finite-grid claim.
    norm = 1+np.sum(X*X, axis=-1)
    G = np.ones_like(b)
    for a, k in product(range(2), range(10)):
        i, j = PAIRS[k]
        G[a, k] = (1-int(b[a, k])*pow(int(norm[a, i]*norm[a, j]), -1, p)) % p
    assert np.all(determinant_batch(fill(G, 1), p) == 0)
    mix = G[labels, np.arange(10)]
    # Simultaneous row-column signs fix the four 0i signs.
    s = np.asarray([[1]*4+list(t) for t in product((-1, 1), repeat=6)])
    dets = determinant_batch(fill(mix[:, None]*s, 1), p)
    assert np.all(dets != 0)
    print("mixed K5 assignments", len(labels), "full sign classes", dets.size)


def simple_loops():
    rng = np.random.default_rng(21304)
    n, count = 96, 0
    for signs in ((1, -1, 2, -2), (1, 3, 2, -2), (3, -1, 2, -2)):
        # Directions 1=x, 2=y, 3=t. Last coordinate is z.
        v = (0, 0, 0, 0)
        w = shift(v, 3)
        paths = [[v, w]]
        for s in signs:
            step = 1 if s > 0 else -1
            paths.append([v, shift(v, abs(s)-1, step), shift(w, abs(s)-1, step), w])

        def key(a, b):
            return tuple(sorted((a, b)))

        edges = [{key(i, j) for i, j in zip(path, path[1:])} for path in paths]
        assert sum(map(len, edges)) == len(set.union(*edges))
        labels = {e: unit(rng.normal(size=(n, 4))) for e in sorted(set.union(*edges))}
        all_nodes = {i for path in paths for i in path}
        gauges = {v: unit(rng.normal(size=(n, 4))) for v in sorted(all_nodes)}

        def read(path, gauge):
            out = ident((n,))
            for i, j in zip(path, path[1:]):
                edge = labels[key(i, j)]
                if i > j:
                    edge = inv(edge)
                if gauge:
                    edge = mul(mul(gauges[i], edge), inv(gauges[j]))
                out = mul(out, edge)
            return out

        Q = np.stack([read(p, False) for p in paths], axis=1)
        Dx = Q@Q.swapaxes(-1, -2)
        for i, j in PAIRS:
            p = paths[i]+paths[j][-2::-1]
            assert p[0] == p[-1] and len(set(p)) == len(p)-1 == (4 if i == 0 else 6)
            close(Dx[:, i, j], read(p, True)[:, 0])
            count += n
        close(np.linalg.det(Dx), 0.)
    print("simple elementary and six-link loops, gauge checks", count)


def coloring():
    # For every two-colouring, a path with at least height edges can be
    # traced. Corrupt endpoints are counted only once per vertex.
    count = 0
    for d, height in ((1, 4), (2, 5), (3, 4), (4, 4)):
        for inner in product((0, 1), repeat=(d-1)*height):
            C = np.zeros((d+1, height), dtype=int)
            C[-1] = 1
            C[1:d] = np.array(inner).reshape(d-1, height)
            graph = {}
            for x, y in product(range(d+1), range(height)):
                for dx, dy in ((0, 1), (1, 0)):
                    if x+dx > d or y+dy >= height or C[x, y] == C[x+dx, y+dy]:
                        continue
                    a = (x-dy, y-dx) if y-dx >= 0 else "bottom"
                    b = (x, y) if y < height-1 else "top"
                    for u, v in ((a, b), (b, a)):
                        graph.setdefault(u, []).append(v)
            assert len(graph["bottom"]) % 2 == len(graph["top"]) % 2 == 1
            seen = {"bottom"}
            todo = [("bottom", 0)]
            for a, dist in todo:
                if a == "top":
                    break
                for b in graph[a]:
                    if b not in seen:
                        seen.add(b)
                        todo.append((b, dist+1))
            assert a == "top" and dist >= height
            count += 1
    print("two-colour rectangular paths", count)


def abelian():
    squares = []
    edges, _, _ = box((1, 1, 1))
    for i, j in combinations(range(3), 2):
        for side in (0, 1):
            squares.append(oriented_face(shift((0, 0, 0), 3-i-j, side), i, j))
    A = np.array([[((1 if f.index(e) < 2 else -1) if e in f else 0) for f in squares] for e in edges])
    assert np.all(np.count_nonzero(A, axis=1) == 2)
    signs = np.array(list(product((-1, 1), repeat=6)))
    assert np.sum(np.all(signs@A.T == 0, axis=1)) == 2
    count = 0
    for lab in product((0, 1), repeat=6):
        if len(set(lab)) == 1:
            continue
        M = signs*np.array(lab)
        assert np.all(np.any(abs(M@A.T) == 1, axis=1))
        count += len(signs)
    print("mixed abelian cube tests", count)
    for scale in (8, 64, 8192, 65536):
        a = 1/scale
        energy = lambda x: (2/a)*math.asinh(math.sin(math.pi*a/x))
        assert 0 < energy(1) < 2*math.pi and 0 < energy(scale) <= 2*math.pi/scale*(1+1.e-15)
    print("free dispersion Y=1", f"{energy(1):.10g}", f"{energy(scale):.10g}")


# Cube axes are (grid edge, t, z). The first two outward faces are
# -F_source, +F_target. The remaining four sum to F_source-F_target.
CHAIRS = [(i, j, a, b) for i, j in combinations((1, 2, 3), 2)
          for a, b in product((-1, 1), repeat=2)]
OMIT = [(1, 2, 1, 1), (2, 3, 1, 1), (1, 3, 1, 1)]


def chair_jacobian(edges, rows_per_edge, vertices=None, add_caps=False):
    V = 1+max(max(e) for e in edges)
    n = V+3*len(edges)
    vectors = np.array([pow(j, -1, 65537) for j in range(1, 3*n+1)],
                       dtype=np.int64).reshape(n, 3)
    basis = np.eye(n, dtype=np.int64)
    keep = list(range(V)) if vertices is None else list(vertices)
    keep.extend(range(V, n))
    forms = []
    for k, (s, t) in enumerate(edges):
        F = [-basis[s], basis[t]] + list(basis[V+3*k:V+3*k+3])
        F.append(-sum(F))
        for i, j, a, b in CHAIRS:
            if (i, j, a, b) not in OMIT[:12-rows_per_edge]:
                forms.append(F[2*(i-1)+int(a == 1)]+F[2*(j-1)+int(b == 1)])
    if add_caps:
        forms.extend(basis[:V])
    return np.stack([(U[keep, None]*(U@vectors)).ravel() for U in forms])


def chairs():
    rectangle = [(0, 1), (2, 3), (4, 5), (0, 2), (2, 4), (1, 3), (3, 5)]
    M = chair_jacobian(rectangle, 11)
    assert M.shape == (77, 81)
    lower = [chair_jacobian([(0, 1)], 10, add_caps=True),
             chair_jacobian([(0, 1)], 9, vertices=[]),
             chair_jacobian([(0, 1), (1, 2)], 10, vertices=[1]),
             chair_jacobian([(0, 1), (1, 2), (3, 1)], 10, vertices=[1])]
    for p in (65537, 1000003):
        assert rank_mod(M, p) == 76
        assert all(rank_mod(np.delete(M, j, axis=0), p) == 76 for j in range(77))
        assert all(rank_mod(m, p) == len(m) for m in lower)
    print("chair patch 77x81, all 77 one-row deletions rank 76 on both moduli")
    print("chair local ranks / columns", *(m.shape for m in lower))

    # Elementary cochains on one oriented cube. Each selected chair leaves
    # one simple six-edge boundary after the shared edge is cancelled.
    edges, _, _ = box((1, 1, 1))
    faces = []
    for i in range(3):
        u, v = (i+1) % 3, (i+2) % 3
        for s in (-1, 1):
            anchor = shift((0, 0, 0), i, int(s == 1))
            bdry = oriented_face(anchor, u, v)
            faces.append([(s*(1 if bdry.index(e) < 2 else -1) if e in bdry else 0)
                          for e in edges])
    A = np.array(faces, dtype=np.int64)
    assert np.all(A.sum(axis=0) == 0) and rank_mod(A) == 5
    columns = [k for k, (_, axis) in enumerate(edges) if axis == 0]
    assert rank_mod(A[2:5, columns]) == 3
    loops = []
    for i, j, a, b in CHAIRS:
        coeff = A[2*(i-1)+int(a == 1)]+A[2*(j-1)+int(b == 1)]
        assert max(abs(coeff)) == 1 and sum(abs(coeff)) == 6
        directed = {}
        for h, (v, axis) in zip(coeff, edges):
            if h:
                start, end = v, shift(v, axis)
                if h < 0:
                    start, end = end, start
                assert start not in directed
                directed[start] = end
        start = min(directed)
        node = start
        cycle = []
        while node in directed:
            cycle.append(node)
            node = directed.pop(node)
        assert node == start and len(cycle) == 6
        loops.append(tuple(cycle))
    assert len(set(loops)) == 12
    print("chair boundaries", len(loops), "cube rank 5, four crossing links give rank 3")

    # Check that the actual nonlinear ten-chair map can see one extra
    # direction of the crossing links, beyond the nine additive ones.
    rng = np.random.default_rng(21305)
    U = dict(zip(edges, unit(rng.normal(size=(len(edges), 4)))))
    basis = np.eye(3)
    linear = np.zeros((12, 12))
    for i, cycle in enumerate(loops):
        factors, data = [], []
        for a, b in zip(cycle, cycle[1:]+cycle[:1]):
            u, v = sorted((a, b))
            key = (u, next(k for k in range(3) if u[k] != v[k]))
            factors.append(U[key] if a == u else inv(U[key]))
            data.append((key, a == u))
        for j, (key, forward) in enumerate(data):
            if key[1] != 0:
                continue
            pos = columns.index(edges.index(key))
            V = ident((3,))
            for h, step in enumerate(factors):
                if h == j and forward:
                    V = mul(V, imag(basis))
                V = mul(V, step)
                if h == j and not forward:
                    V = mul(V, -imag(basis))
            linear[i, 3*pos:3*pos+3] = -V[:, 0]
    S = np.linalg.svd(linear[[c not in OMIT[:2] for c in CHAIRS]], compute_uv=False)
    assert S[-1] > 1.e-5
    print("nonlinear crossing derivative, tenth singular value", f"{S[-1]:.7g}")

    # A box with n vertices (x,y) and seven edges has one ring of t,z
    # links per vertex and four independent connecting links per edge.
    count = 0
    for d, Y in product((1, 2, 7), (3, 4, 9)):
        for x, y in product(range(d+1), range(Y)):
            y0 = max(0, min(y-1, Y-3))
            patch = []
            for x0 in (x-1, x):
                if 0 <= x0 < d:
                    grid = [(x0+i, y0+j) for j in range(3) for i in range(2)]
                    patch.append({(grid[s], grid[t]) for s, t in rectangle})
            if len(patch) == 2:
                assert len(set.intersection(*patch)) == 2
            incident = set()
            for axis in (0, 1):
                for inc in (-1, 1):
                    w = shift((x, y), axis, inc)
                    if 0 <= w[0] <= d and 0 <= w[1] < Y:
                        incident.add(tuple(sorted(((x, y), w))))
            assert incident <= set.union(*patch)
            count += 1
    print("patch covering vertices", count)


def chair_tube():
    # A commuting field specified by its oriented face angles.
    # At every x step both end caps have the same outward flux.
    count = 0
    for d in (1, 2, 7, 32):
        prev = -1
        for k in range(d):
            h = (-1)**k
            F = [h, h, -h, -h, 0, 0]
            assert sum(F) == 0 and prev == -F[0]
            prev = F[1]
            for a in (-1, 1):
                assert (1, 2, a, -1) not in OMIT
                assert F[int(a == 1)] + F[2] == 0
            count += 1
    print("alternating two-chair tube cells", count)


def tangent_and_gauge():
    rng = np.random.default_rng(21306)
    max_err = max_gauge = 0.
    for shape in layer_shapes():
        edges, slots, faces = box(shape)
        ids = {e: i for i, e in enumerate(edges)}
        path = np.array([[ids[e] for e in f] for f in faces])
        start = np.array([v for v, a in edges])
        end = np.array([shift(v, a) for v, a in edges])
        G = unit(rng.normal(size=tuple(i+1 for i in shape)+(4,)))
        g = G[tuple(start.T)]
        w = G[tuple(end.T)]
        Y = rng.uniform(-.25, .25, (len(edges), 3))
        eps = 1.e-6
        U = stereo(eps*Y/2)
        V = mul(mul(g, U), inv(w))

        def jac(X):
            P = X[path].copy()
            P[:, 2:] = inv(P[:, 2:])
            out = np.empty((len(P), 4, 3))
            for k in range(4):
                i = k + int(k >= 2)
                out[:, k] = (1 if k < 2 else -1)*product4(np.roll(P, -i, axis=1))[:, 1:]/eps
            return out

        D = jac(U)
        F = Y[path[:, 0]]+Y[path[:, 1]]-Y[path[:, 2]]-Y[path[:, 3]]
        E = np.stack([F, F, -F, -F], axis=1)
        max_err = max(max_err, abs(D-E).max())
        max_gauge = max(max_gauge, abs(jac(V)-ad(g[path], D)).max())
    assert max_err < 2.e-6 and max_gauge < 5.e-9
    print("all tile left derivatives, tangent and gauge errors", f"{max_err:.6g}", f"{max_gauge:.6g}")


def schedules():
    cases = forms = 0
    for d, n in product((1, 2, 4), range(1, 8)):
        tables = list(product(range(d), repeat=n))
        for parent in (lambda i: i-1, lambda i: (i-1)//2):
            hist = np.bincount([sum(abs(row[i]-row[parent(i)]) for i in range(1, n))
                                for row in tables])
            for m, count in enumerate(np.cumsum(hist)):
                assert count <= d*2**m*math.comb(n-1+m, m)
            forms += len(tables)
        # Given two opposite endpoints, the first change always exists.
        for bits in product((0, 1), repeat=d-1):
            run = (0, *bits, 1)
            k = next(i for i in range(d) if run[i] != run[i+1])
            assert run[k] == 0 and run[k+1] == 1
            cases += 1
    print("first-change schedules and anchored label sequences", forms, cases)


def common_rotation():
    # Four x,t,z cubes along y. All t,z loops at a wall are transported
    # to that wall's first y position, including on the right wall.
    rng = np.random.default_rng(21307)
    edges, _, _ = box((1, 1, 1, 3))
    paths = {e: stereo(rng.normal(size=3)*1.e-4) for e in edges}
    gauges = {v: unit(rng.normal(size=4)) for v in product(range(2), range(2), range(2), range(4))}
    def tilted(field, g):
        return {(v, a): mul(mul(g[v], p), inv(g[shift(v, a)]))
                for (v, a), p in field.items()}
    field = tilted(paths, gauges)
    core = field[((0, 0, 0, 0), 0)]
    frame = {}
    for x in (0, 1):
        prefix = ident() if not x else core
        for y in range(4):
            root = (x, 0, 0, y)
            frame[root] = prefix
            a = shift(root, 1)
            b = shift(root, 2)
            frame[a] = mul(prefix, field[(root, 1)])
            frame[b] = mul(prefix, field[(root, 2)])
            frame[shift(a, 2)] = mul(frame[a], field[(a, 2)])
            if y < 3:
                prefix = mul(prefix, field[(root, 3)])
    fixed = tilted(field, frame)
    assert max(np.linalg.norm(v-ident()) for v in fixed.values()) < .02
    def cap(links, root):
        a, b, c, d = [links[f] for f in oriented_face(root, 1, 2)]
        return mul(mul(a, b), inv(mul(d, c)))
    err = 0.
    for x in (0, 1):
        prefix = ident()
        for y in range(4):
            v = (x, 0, 0, y)
            vector = ad(prefix, cap(field, v)[1:])
            if x:
                vector = ad(core, vector)
            exact = cap(fixed, v)[1:]
            err = max(err, np.linalg.norm(vector-exact))
            if y < 3:
                prefix = mul(prefix, field[(v, 3)])
    assert err < 1.e-13
    base = chair_jacobian([(0, 1)], 10)
    for pole in (0, 3):
        R = np.vstack((base, np.eye(15, dtype=np.int64)[pole:pole+3]))
        for p in (65537, 1000003):
            assert rank_mod(R, p) == 13
    print("two anchor-vector ranks 13, residual with one common right rotation", f"{err:.4g}")


def precision():
    rng = np.random.default_rng(21308)
    n = 4096
    biggest = 0.
    count = 0
    for b, zeta in product((1., 13., 1000.), (1., 1.e-2, 1.e-5, 1.e-7)):
        eps = 1/math.sqrt(b)
        A, C, X, Y = unit(rng.normal(size=(4, n, 4)))
        X2 = mul(stereo(.5*eps*zeta*unit(rng.normal(size=(n, 3)))), X)
        Y2 = mul(stereo(.5*eps*zeta*unit(rng.normal(size=(n, 3)))), Y)
        def h(x, y):
            return b*(1-abs(mul(mul(x, C), inv(mul(A, y)))[:, 0]))
        v = h(X2, Y2)
        u = np.maximum(0, h(X, Y)+rng.uniform(-zeta, zeta, n))
        ratio = abs(u-v)/(zeta*(1+np.sqrt(v)))
        assert np.max(ratio) <= 4.
        assert np.min(u-.5*v) >= -7
        largest = np.max(ratio)
        biggest = max(biggest, largest)
        codes = np.floor(u/zeta)
        cost = -math.log(-math.expm1(-zeta))+zeta*codes
        assert np.all(cost <= 2+math.log(1/zeta)+u)
        count += n
    print("thickened face and geometric-code tests", count, "largest width ratio", f"{biggest:.5g}")


def matched_components():
    # A representative finite box meeting a base and a private wall.
    # A common tree starts on their connected union. Frames are frozen
    # before the new free links are drawn.
    rng = np.random.default_rng(21309)
    edges, _, _ = box((2, 2, 2))
    nodes = list(product(range(3), repeat=3))
    boundary = {v for v in nodes if v[0] == 0 or v[1] == 0}
    fixed = {e for e in edges if e[0] in boundary and shift(*e) in boundary}
    root = (0, 0, 0)
    tree = {}
    for v in nodes[1:]:
        for i, x in enumerate(v):
            if x:
                w = shift(v, i, -1)
                if v not in boundary or (w, i) in fixed:
                    tree[v] = (w, i)
                    break
    assert len(tree) == len(nodes)-1
    n = 64
    def frame(U):
        g = {root: ident((n,))}
        for v in nodes[1:]:
            w, a = tree[v]
            g[v] = mul(g[w], U[w, a])
        return g
    draws = {e: stereo(.001*unit(rng.normal(size=(n, 3)))) for e in edges}
    common = {e: unit(rng.normal(size=(n, 4))) for e in fixed}
    aligned = []
    for _ in range(2):
        field = {e: common[e] if e in fixed else unit(rng.normal(size=(n, 4))) for e in edges}
        g = frame(field)
        output = {}
        for v, a in edges:
            item = (v, a)
            output[item] = (field[item] if item in fixed else
                            mul(mul(inv(g[v]), draws[item]), g[shift(v, a)]))
        aligned.append(np.stack([mul(mul(g[v], output[v, a]), inv(g[shift(v, a)]))
                                for v, a in edges]))
    delta = np.max(abs(aligned[0]-aligned[1]))
    assert delta < 1.e-13
    print("shared base and wall, frozen-frame comparisons", n*len(edges), f"{delta:.4g}")


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--lean"])
    certificates()
    tangent_and_gauge()
    chairs()
    chair_tube()
    schedules()
    common_rotation()
    precision()
    matched_components()
    tilings()
    one_layer()
    rectangles()
    tube_geometry()
    tube_projective()
    mixed_tables()
    simple_loops()
    coloring()
    abelian()
    if "--lean" in sys.argv:
        lean()
