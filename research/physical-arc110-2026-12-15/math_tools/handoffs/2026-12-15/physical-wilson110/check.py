"""Offline checks for physical-wilson110. No files are written."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, log, prod

import numpy as np


def scalar_checks():
    lo, hi = F("3.14"), F(22, 7)
    c_lo, c_hi = 11/(3*hi**2), 11/(3*lo**2)
    assert 5*c_hi < 2 and 3*c_hi/2 < 1
    assert 9*c_hi/2 < 2 < 6*c_lo
    assert 5*c_hi < F(19, 10) and 3*c_hi < F(6, 5) and 9*c_hi/2 < F(7, 4)
    assert c_lo*40_000/2000 > 4+3
    assert 25*F(2, 2000) < F(".2")**2 and 4*(1-F(1, 2000)) > F("3.9")
    assert 1-(2/F("3.9"))**2 > F(".85")**2
    assert 1/F("1.9") < F(".55")
    assert F("3.9")-1+F(".84")-F(".2") == F("3.54")
    assert F("3.54")-F(".55") == F("2.99")
    assert F("3.54")-F(".55")*F(".011")-F(".55")/(1-F(".01")**2) > F("2.98")
    assert 1/((1-F(".01")**2)*F("2.98")) < F(".35")
    assert 2*F(".35") == F(".7")
    assert 3*F(1, 999) < F(".1")
    assert 3*24*24//8 == 216
    assert 8/(3*hi**3) > F(".01")
    print("rational checks passed, J=40000 buys p=3, 5*c0 < %.6f" % float(5*c_hi))


def add_step(point, axis, step, dims):
    return tuple((p+step*(i == axis)) % dims[i] for i, p in enumerate(point))


def incidences(edges, dims):
    """Use the actual four links, ignoring the construction's intended graph."""
    graph = {}
    for edge in edges:
        *x, d = edge
        adj = set()
        for k in range(4):
            if k == d:
                continue
            for base in (tuple(x), add_step(x, k, -1, dims)):
                plaquette = [base + (d,), base + (k,),
                             add_step(base, k, 1, dims)+(d,),
                             add_step(base, d, 1, dims)+(k,)]
                extra = [e for e in plaquette if e != edge and e in edges]
                if len(extra) > 1:
                    raise ValueError("three active links on a plaquette")
                adj.update(extra)
        graph[edge] = adj
    return graph


def build_net(dims, R, ys, zs, lane=2):
    m_len, lx, ly, lz = dims
    qx = lx//(6*R)
    extra = lx-6*R*qx
    edges, lengths = set(), Counter()
    assert m_len % 2 == 0 and sum(ys) == ly and sum(zs) == lz
    for m, i, j in product(range(m_len), range(len(ys)), range(len(zs))):
        y0, z0, sign = sum(ys[:i])+4*(m%2), sum(zs[:j]), (-1)**m

        def put(x, y, z):
            edges.add((m, x, y % ly, z % lz, 0))

        for x in range(lx):
            put(x, y0, z0)
        lengths[R] += 6*qx-1
        lengths[R+extra] += 1
        for n, idx in product(range(qx), range(3)):
            s = 6*R*n+2*R*idx
            dy, dz = [(1, 0), (0, 1), (sign, 0)][idx]
            dist = [ys[i], zs[j], 3][idx]
            for r in range(1, dist+1):
                put(s if r <= lane else s+R, y0+r*dy, z0+r*dz)
            for x in range(s, s+R+1):
                put(x, y0+lane*dy, z0+lane*dz)
            if idx == 2:
                edges.add(((m+1) % m_len, s+R, (y0+3*sign-(sign < 0)) % ly, z0, 2))
            lengths[R+dist+2*(idx == 2)] += 1

    for gaps in (ys, zs):
        covered = {(sum(gaps[:i])+a) % sum(gaps)
                   for i in range(len(gaps)) for a in range(9)}
        assert len(covered) == sum(gaps)
    assert len(edges)*81 >= prod(dims)
    return edges, lengths


def integer_det(rows):
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(range(4), 2))
               * prod(rows[i][p[i]] for i in range(4)) for p in permutations(range(4)))


def check_open_path(dims, ys, zs):
    m_len, lx, ly, lz = dims
    order = [(i, j) for j in range(len(zs))
             for i in (range(len(ys)) if j % 2 == 0 else reversed(range(len(ys))))]
    rows = [(m, sum(ys[:i])+4*(m % 2), sum(zs[:j]))
            for m in range(m_len)
            for i, j in (order if m % 2 == 0 else reversed(order))]
    path = []
    for k, (m, y, z) in enumerate(rows):
        x_order = range(1, lx-1) if k % 2 == 0 else reversed(range(1, lx-1))
        path.extend((m, x, y, z, 0) for x in x_order)
        if k+1 == len(rows):
            break
        x = path[-1][1]
        p, u, v = rows[k+1]
        if m != p:
            assert p == m+1 and u-y == 4*(-1)**m and z == v
            dy = (-1)**m
            path.extend((m, x, y+r*dy, z, 0) for r in (1, 2, 3))
            path.append((p, x, min(y+3*dy, u), z, 2))
        else:
            n = abs(u-y)+abs(z-v)
            assert n in (8, 9) and ((y == u) != (z == v))
            path.extend((m, x, y+r*((u-y)//n), z+r*((v-z)//n), 0)
                        for r in range(1, n))
    assert len(path) == len(set(path)) and 81*lx*len(path) >= (lx-2)*prod(dims)
    graph = incidences(set(path), dims)
    assert all(graph[e] == set(path[max(0, k-1):k]+path[k+1:k+2]) for k, e in enumerate(path))
    print("induced Wilson path", dims, "links", len(path), "no chords")


def graph_checks():
    layouts = [
        ((6, 66, 18, 16), 5, [9]*2, [8]*2),
        ((8, 122, 58, 62), 16, [8]*5+[9]*2, [8]+[9]*6),
    ]
    for dims, R, ys, zs in layouts:
        edges, expected = build_net(dims, R, ys, zs)
        graph = incidences(edges, dims)
        assert set(map(len, graph.values())) == {2, 3}
        vertices = {e for e in edges if len(graph[e]) == 3}
        assert 3*len(vertices) == 2*sum(expected.values())

        actual, node_pairs = Counter(), set()
        for v in vertices:
            for w in graph[v]:
                i, j, length = v, w, 1
                while j not in vertices:
                    i, j = j, next(k for k in graph[j] if k != i)
                    length += 1
                    assert length <= 7*R
                assert v != j and (v, j) not in node_pairs
                node_pairs.add((v, j))
                if v < j:
                    actual[length] += 1
        assert actual == expected and min(actual) >= R

        root = next(iter(vertices))
        lifted = {root: root[:4]}
        stack, loops = [root], set()
        while stack:
            v = stack.pop()
            for w in graph[v]:
                step = tuple((w[i]-v[i]+1) % L-1 for i, L in enumerate(dims))
                assert all(-1 <= x <= 1 for x in step)
                x = tuple(a+b for a, b in zip(lifted[v], step))
                if w in lifted:
                    delta = tuple(a-b for a, b in zip(x, lifted[w]))
                    assert all(d % L == 0 for d, L in zip(delta, dims))
                    if any(delta):
                        loops.add(tuple(d//L for d, L in zip(delta, dims)))
                else:
                    lifted[w] = x
                    stack.append(w)
        assert len(lifted) == len(edges)
        # Four-dimensional integer winding with index one.
        index = 0
        for rows in combinations(sorted(loops, key=lambda x: (sum(map(abs, x)), x)), 4):
            index = gcd(index, integer_det(rows))
            if index == 1:
                break
        assert index == 1
        print("Wilson net", dims, "links", len(edges), "nodes", len(vertices),
              "arms", sorted(actual.items()), "winding index", index)
        check_open_path(dims, ys, zs)

    dims, R, ys, zs = layouts[0]
    bad, _ = build_net(dims, R, ys, zs, lane=1)
    try:
        graph = incidences(bad, dims)
    except ValueError:
        pass
    else:
        assert any(len(a) > 3 for a in graph.values())
    print("negative check passed for one-step transverse offsets")


def normalized(v):
    return v/np.linalg.norm(v)


def bridge_checks():
    rng = np.random.default_rng(110)
    worst = 0.
    n = 0
    for _ in range(1000):
        a, b = (np.array([normalized(x) for x in rng.normal(size=(4, 4))])
                for _ in range(2))
        m, d = (a+b)/2, (a-b)/2
        w1 = np.linalg.svd(np.array([m[1], d[1], m[2]]))[2][-1]
        w2 = normalized(w1-np.dot(w1, normalized(d[2]))*normalized(d[2]))
        assert np.linalg.norm(d[1])*np.linalg.norm(d[2])*np.dot(w1, w2) >= (
            abs(np.dot(d[1], d[2]))-1.e-10)
        fields = rng.normal(size=(4, 4))

        def action(x):
            return np.sum(x[:-1]*x[1:]) + np.sum(fields*x)

        cost = []
        for sign in (1., -1.):
            s = d.copy()
            s[3] = -d[3]
            for i, w in ((1, w1), (2, w2)):
                s[i] = ((-1)**(i-1)*d[i]+sign*np.sqrt(3.)*np.linalg.norm(d[i])*w)/2
            for v in (m+s, m-s):
                assert np.max(abs(np.linalg.norm(v, axis=1)-1)) < 1.e-10
            assert np.linalg.norm((m+s)[[0, 3]]-np.array([a[0], b[3]])) < 1.e-10
            cost.append(action(a)+action(b)-action(m+s)-action(m-s))
        assert np.mean(cost) <= 3.+1.e-10
        worst = max(worst, min(cost))
        n += 1
    # Antipodal endpoints, three pi/3 angles per path, equal fields zero.
    assert 2*3-2*3*F(1, 2) == 3
    print(n, "two-copy rotations, largest selected cost %.8f" % worst,
          "exact antipodal cost 3")


def projection(states, weights, block):
    keep = sorted(set(range(states.shape[1]))-set(block))
    eq = (states[:, None, keep] == states[None, :, keep]).all(axis=-1)
    s = np.sqrt(weights)
    return eq*np.outer(s, s)/(eq@weights)[:, None]


def density_checks():
    # Exact unnormalized positive integral kernels on three finite values.
    rng = np.random.default_rng(1101)
    for _ in range(150):
        A, B, C = (rng.integers(1, 11, (3, 3)) for _ in range(3))
        L, R = rng.integers(1, 11, (2, 3))
        K = A @ B @ C

        def worst(M):
            return max(F(int(M[i, s]*M[j, t]), int(M[i, t]*M[j, s]))
                       for i, j, s, t in product(range(3), repeat=4))

        bound = worst(K)
        assert bound <= min(map(worst, [A, B, C]))
        p = L[:, None]*K*R[None, :]
        for i, j in product(range(3), repeat=2):
            ratio = F(int(sum(p[i, :]))*int(sum(p[:, j])), int(p[i, j])*int(p.sum()))
            assert ratio <= bound
    print("150 exact hybrid density and positive-kernel composition checks")


def spectral_checks():
    nodes, ends = range(3), [(0, 1), (1, 2), (2, 0)]
    spins = np.array(list(product((-1., 1.), repeat=6)))
    partitions = [[[0], [1], [2]], [[0], [1, 2]], [[1], [0, 2]], [[2], [0, 1]], [[0, 1, 2]]]
    eye = np.eye(len(spins))
    for k in (.01, 2.2):
        h = np.zeros(6) if k > 1 else np.linspace(-.35, .42, 6)
        score = spins@h
        for j, (a, b) in enumerate(ends, 3):
            score += k*(spins[:, a]+spins[:, b])*spins[:, j]
        p = np.exp(score)
        p /= np.sum(p)
        full = eye-np.outer(np.sqrt(p), np.sqrt(p))
        diameters = []
        for j in range(3, 6):
            K = np.array([[2*np.cosh(h[j]+k*(a+b)) for a in (-1, 1)] for b in (-1, 1)])
            diameters.append(abs(log(K[0, 0]*K[1, 1]/(K[0, 1]*K[1, 0]))))
        errors = []
        for partition in partitions:
            T, G = eye, np.zeros_like(eye)
            for cluster in partition:
                star = cluster+[i for i, e in enumerate(ends, 3) if set(e) & set(cluster)]
                P = projection(spins, p, star)
                assert np.linalg.norm(P@P-P) < 1.e-11
                T = P@T
                G += eye-P
            D = eye-T.T@T
            c = len(partition)*(len(partition)+1)//2
            assert np.linalg.eigvalsh(c*D-G)[0] > -1.e-10
            assert np.linalg.eigvalsh(c*G-D)[0] > -1.e-10
            errors.append(np.linalg.eigvalsh(full-3*G)[-1])
        if k < 1:
            assert max(diameters) < .001 and max(errors) < 1.e-10
            # Each vertex in its own color. Refresh interiors given all vertices.
            U = eye
            for i in range(3):
                star = [i]+[j for j, pair in enumerate(ends, 3) if i in pair]
                U = U @ projection(spins, p, star)
            U = U @ projection(spins, p, [3, 4, 5])
            raw = U*np.sqrt(p[None, :]/p[:, None])
            tv = .5*abs(raw-p[None, :]).sum(axis=1).max()
            assert tv <= 3*3*(np.exp(.001)-1)
            H = sum(eye-projection(spins, p, [i]) for i in range(6))
            gap = np.linalg.eigvalsh(H)[1]
            err = np.linalg.norm(np.linalg.matrix_power(eye-H/6, 18)-(eye-full), 2)
            assert err <= np.exp(-3*gap)
            print("finite star sweep TV %.8g, random-site 18-step norm %.8g" % (tv, err))
        else:
            assert max(errors) > .5
        print("finite transfer k=%.2f, Dmax=%.8g, largest (14) defect %.8g" %
              (k, max(diameters), max(errors)))

    spins = np.array(list(product((-1., 1.), repeat=2)))
    for r in (.5, .99, .999999):
        p = (1+r*spins[:, 0]*spins[:, 1])/4
        P, Q = (projection(spins, p, [i]) for i in (0, 1))
        assert abs(np.linalg.eigvalsh(2*np.eye(4)-P-Q)[1]-(1-r)) < 1.e-12
        assert abs(np.linalg.eigvalsh(P@Q@P)[-2]-r*r) < 1.e-12
    print("two-bit slow mode checked at r=.5,.99,.999999")


if __name__ == "__main__":
    scalar_checks()
    bridge_checks()
    density_checks()
    spectral_checks()
    graph_checks()
