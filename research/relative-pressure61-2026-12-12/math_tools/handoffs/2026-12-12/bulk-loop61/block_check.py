"""Reproducible local checks for (258)-(301), no external reads or writes.

All numerical cases are independent diagnostics, not bounds on infinite
families. Run with Python 3 and NumPy. The quaternion helpers are the ones
from check.py in this directory.
"""
from itertools import combinations, product
from math import comb, pi, sqrt

import numpy as np

from check import ONE, act, chain, inv, maxabs, mul, normalize, qexp


rng = np.random.default_rng(611213)
axes = range(4)
planes = list(combinations(axes, 2))


def move(x, direction, amount=1):
    y = list(x)
    y[direction] += amount
    return tuple(y)


def complex4(n, fixed):
    # n vertices per side. With fixed exterior, d0 has columns only on the
    # inner vertices but every crossing edge occurs among its rows.
    points = list(product(range(n), repeat=4))
    vertices = [x for x in points if not fixed or min(x) > 0 and max(x) < n-1]
    vindex = {v: j for j, v in enumerate(vertices)}
    edges = [(x, i) for x in points for i in axes if x[i] < n-1]
    eindex = {e: j for j, e in enumerate(edges)}
    d0 = np.zeros((len(edges), len(vertices)))
    for z, (x, i) in enumerate(edges):
        y = move(x, i)
        if x in vindex:
            d0[z, vindex[x]] -= 1
        if y in vindex:
            d0[z, vindex[y]] += 1
    active = (abs(d0).sum(axis=1) != 0)
    faces = [(x, i, j) for x in points for i, j in planes if max(x[i], x[j]) < n-1]
    walk = np.array([[eindex[e] for e in
                      [(x, i), (move(x, i), j), (move(x, j), i), (x, j)]]
                     for x, i, j in faces], dtype=int)
    d = np.zeros((len(walk), len(edges)))
    for k, sign in enumerate((1, 1, -1, -1)):
        d[np.arange(len(walk)), walk[:, k]] = sign
    return vertices, edges, faces, walk, active, d0[active], d[:, active]


def check_hodge():
    worst = 0.
    diagonal = 0.
    for s in (1, 2, 3):
        _, edges, _, _, active, d0, d = complex4(s+2, True)
        selected = [e for e, relevant in zip(edges, active) if relevant]
        index = {e: i for i, e in enumerate(selected)}
        identity = np.zeros((len(selected), len(selected)))
        for k, (x, i) in enumerate(selected):
            for j in axes:
                for sign in (-1, 1):
                    neighbor = (move(x, j, sign), i)
                    if neighbor in index:
                        identity[k, index[neighbor]] -= 1
                        identity[k, k] += 1
                    elif j != i:
                        identity[k, k] += 1
        actual = d0 @ d0.T+d.T @ d
        assert np.array_equal(actual, identity)
        assert maxabs(d @ d0) == 0
        ground = 12*np.sin(pi/(2*(s+1)))**2
        worst = max(worst, abs(float(np.linalg.eigvalsh(actual)[0])-ground))
        diagonal = max(diagonal, float(np.max(np.diag(np.linalg.inv(d0.T @ d0)))))
    assert worst < 2.e-12 and diagonal < 0.16
    return float(worst), diagonal


def logdet(a):
    return np.linalg.slogdet(a)[1]


def check_fp():
    worst_det = worst_free = maximum_ratio = 0.
    for s in (1, 2):
        vertices, edges, _, walk, active, d0, d = complex4(s+2, True)
        vertex_index = {x: i for i, x in enumerate(vertices)}
        selected = [e for e, relevant in zip(edges, active) if relevant]
        degrees = 3*len(selected)
        dt = np.kron(d0, np.eye(3))
        t = dt.T @ dt
        h = np.linalg.qr(dt, mode="complete")[0][:, len(t):]
        a = 0.02*rng.normal(size=(len(edges), 3))
        on = a[active]
        q = qexp(on)
        eps = 1.e-6
        eblock = np.empty((len(q), 3, 3))
        for k in range(3):
            u = np.eye(3)[k]
            dq = (qexp(on+eps*u)-qexp(on-eps*u))/(2*eps)
            eblock[:, :, k] = mul(dq, inv(q))[:, 1:]
        j = np.sinc(np.linalg.norm(on, axis=1)/pi)**2
        assert maxabs(np.linalg.det(eblock)-j) < 3.e-10
        # Direct W-volume from the left trivialized gauge velocity.
        raw_gauge = np.zeros_like(dt)
        for k, (x, i) in enumerate(selected):
            y = move(x, i)
            for v, mat in ((x, -np.eye(3)), (y, act(q[k], np.eye(3)).T)):
                if v in vertex_index:
                    loc = vertex_index[v]
                    raw_gauge[3*k:3*k+3, 3*loc:3*loc+3] += mat
        jac = np.zeros((degrees, degrees))
        for k, block in enumerate(eblock):
            jac[3*k:3*k+3, 3*k:3*k+3] = block
        charge = np.column_stack((jac @ h, raw_gauge))
        p = np.linalg.solve(jac, raw_gauge)
        sign = np.linalg.slogdet(dt.T @ p)[0]
        assert sign > 0
        predicted = np.sum(np.log(j))+logdet(dt.T @ p)-logdet(t)/2
        worst_det = max(worst_det, abs(float(logdet(charge)-predicted)))

        # The complete list includes all plaquettes crossing a wall.
        def action(ar):
            links = qexp(ar)[walk]
            g = chain(links[:, 0], links[:, 1], inv(links[:, 2]), inv(links[:, 3]))
            return np.sum((g-ONE)**2)/2

        for _ in range(5):
            x = np.zeros_like(a)
            x[active] = (h @ normalize(rng.normal(size=h.shape[1]))).reshape(-1, 3)
            target = np.sum((d @ x[active])**2)
            delta = 0.0002
            free = (action(delta*x)+action(-delta*x))/delta**2
            actual = (action(a+delta*x)-2*action(a)+action(a-delta*x))/delta**2
            worst_free = max(worst_free, abs(float(free-target)))
            bound = s*np.linalg.norm(a, axis=1).max()*target
            maximum_ratio = max(maximum_ratio, abs(float(actual-target))/bound)
    assert worst_det < 1.e-8 and worst_free < 1.e-7 and maximum_ratio < 0.5
    return tuple(float(x) for x in (worst_det, worst_free, maximum_ratio))


def grid(n):
    return np.array(list(product(range(n), repeat=4)), dtype=int)


def path(field, sources, targets):
    n = field.shape[0]
    # Sources and targets are in the integer cover.
    x = sources.copy()
    out = np.broadcast_to(ONE, (len(x), 4)).copy()
    for j in axes:
        delta = targets[:, j]-x[:, j]
        for _ in range(int(np.max(delta))):
            mask = (x[:, j] < targets[:, j])
            link = field[tuple((x[mask] % n).T)+(j,)]
            out[mask] = mul(out[mask], link)
            x[mask, j] += 1
    assert np.all(x == targets)
    return out


def check_hierarchy():
    worst = 0.
    copies = []
    for n in (3, 4, 5, 7):
        field = normalize(rng.normal(size=(n,)*4+(4, 4)))
        size = 1 << (n-1).bit_length()
        vertices = np.zeros((1, 4), dtype=int)
        eye = np.eye(4, dtype=int)
        parent = [path(field, vertices, vertices+n*eye[i]) for i in axes]
        parent_gauge = ONE[None, :]
        fine_sites = grid(n)
        max_usage = 0
        while size > 1:
            size //= 2
            count = (n+size-1)//size
            parent_count = (count+1)//2
            sites = size*grid(count)
            base = 2*size*(sites//(2*size))
            parent_index = np.ravel_multi_index(tuple((sites//(2*size)).T),
                                                (parent_count,)*4)
            gp = parent_gauge[parent_index]
            h = path(field, base, sites)
            gauge = mul(gp, h)
            this = []
            for i in axes:
                ends = sites.copy()
                ends[:, i] = np.minimum(ends[:, i]+size, n)
                next_index = np.ravel_multi_index(tuple(((ends % n)//size).T), (count,)*4)
                parent_ends = base.copy()
                parent_ends[:, i] = np.minimum(parent_ends[:, i]+2*size, n)
                crosses = (ends[:, i] == parent_ends[:, i])
                climbed = path(field, base, parent_ends)
                predicted = np.where(crosses[:, None], climbed, ONE)
                raw = path(field, sites, ends)
                # Compute layer residue directly before any gauge choice.
                residual = chain(h, raw, inv(h[next_index]), inv(predicted))
                z = chain(gp, residual, inv(gp))
                coarser = np.where(crosses[:, None], parent[i][parent_index], ONE)
                actual = chain(gauge, raw, inv(gauge[next_index]))
                worst = max(worst, maxabs(mul(z, coarser)-actual))
                this.append(mul(z, coarser))
                # Each cell-face value is reused only on its last fine step.
                selected = fine_sites[((fine_sites[:, i]+1) % size == 0) |
                                      (fine_sites[:, i] == n-1)]
                positions = np.ravel_multi_index(tuple((selected//size).T), (count,)*4)
                uses = np.bincount(positions, minlength=count**4)
                assert min(uses) >= 1 and max(uses) <= size**3
                max_usage = max(max_usage, int(max(uses)))
            parent, parent_gauge = this, gauge
        copies.append(max_usage)
    assert worst < 5.e-13
    return worst, copies


def check_newton():
    # Integer finite differences with arbitrary repeated directions.
    t = rng.integers(-10, 11, size=(7,)*4)
    for bound in (1, 2, 3, 5, 8):
        for _ in range(20):
            steps = rng.integers(0, 4, size=11)
            while max(np.bincount(steps)) >= 7:
                steps = rng.integers(0, 4, size=11)
            u = np.bincount(steps, minlength=4)

            def difference(which):
                value = t
                for i in axes:
                    value = np.diff(value, int(which[i]), axis=i)
                return value

            total = 0
            for v in product(*(range(int(j)+1) for j in u)):
                if sum(v) < bound:
                    coefficient = np.prod([comb(int(z), e) for z, e in zip(u, v)])
                    total += coefficient*difference(v)[0, 0, 0, 0]
            for selected in combinations(range(len(steps)), bound):
                orders = np.bincount(steps[list(selected)], minlength=4)
                remain = np.bincount(steps[1+selected[-1]:], minlength=4)
                total += difference(orders)[tuple(remain)]
            assert total == t[tuple(u)]
    # Allocate a shifted first difference to each of k factors.
    for length in (3, 5):
        for k in (1, 2, 4, 5):
            raw = [np.ones(length, dtype=object) for _ in range(3*k)]
            unit = np.zeros(length+1, dtype=object)
            unit[0], unit[-1] = -1, 1
            base = np.array([1], dtype=object)
            for vector in raw:
                base = np.convolve(base, vector)
            left = base
            for _ in range(k):
                left = np.convolve(left, unit)
            right = np.array([1], dtype=object)
            for j in range(k):
                part = unit
                for vector in raw[3*j:3*j+3]:
                    part = np.convolve(part, vector)
                right = np.convolve(right, part)
            assert np.array_equal(left, right)
    return 100, 8


def check_potentials():
    worst = 0.
    nonlinear = []
    for w in (1, 2, 3):
        vertices, edges, faces, _, _, d0, d = complex4(w+1, False)
        one = np.ones(w*w)
        lap1 = 2*np.eye(w)-np.eye(w, k=1)-np.eye(w, k=-1)
        lap = np.kron(lap1, np.eye(w))+np.kron(np.eye(w), lap1)
        potential = np.linalg.solve(lap, one)
        m2 = (w+1)**2*sum(potential)
        a = np.zeros((len(edges), 6))
        for col, (i, j) in enumerate(planes):
            a[:, col] = [(x[i] if direction == j else 0.) for x, direction in edges]
        # Instead of solving 2-D face to edge, project arbitrary primitives
        # by the full 4-D graph gradient and compare all six Gram entries.
        b = a-d0 @ np.linalg.lstsq(d0, a, rcond=None)[0]
        target = np.array([[float((i, j) == alpha) for alpha in planes]
                           for _, i, j in faces])
        worst = max(worst, maxabs(d @ b-target), maxabs(d0.T @ b),
                    maxabs(b.T @ b-m2*np.eye(6)))
        if w != 2:
            continue
        b /= sqrt(m2)
        u = rng.normal(size=(len(edges), 3))
        exact = b.T @ u
        vindex = {x: k for k, x in enumerate(vertices)}
        eindex = {e: k for k, e in enumerate(edges)}
        sites = np.array(vertices)
        begin = np.array([vindex[x] for x, i in edges])
        end = np.array([vindex[move(x, i)] for x, i in edges])
        spins = normalize(rng.normal(size=(len(sites), 4)))
        for delta in (0.01, 0.005, 0.0025, 0.00125):
            links = chain(spins[begin], qexp(delta*u), inv(spins[end]))
            tree = []
            for point in sites:
                h, pos = ONE, (0,)*4
                for axis in axes:
                    for _ in range(point[axis]):
                        h = mul(h, links[eindex[(pos, axis)]])
                        pos = move(pos, axis)
                tree.append(h)
            tree = np.array(tree)
            closed = chain(tree[begin], links, inv(tree[end]))
            measured = b.T @ closed[:, 1:]/delta
            recovered = act(inv(spins[0]), measured)
            nonlinear.append(maxabs(exact-recovered))
    assert worst < 1.e-10
    assert all(1.75 < a/b < 2.25 for a, b in zip(nonlinear, nonlinear[1:]))

    # Explicit positive sums with tail bounded by the integral test.
    q = np.arange(1, 2048, 2, dtype=float)
    v = q*q
    beta2 = float(64/pi**6*np.sum(1./(v[:, None]*v[None, :]*(v[:, None]+v[None, :]))))
    tail_upper = 64/pi**6*2*(pi*pi/8)/(3*2047**3)
    assert 0.03514 < beta2 < beta2+tail_upper < 0.03515
    return worst, nonlinear, beta2, tail_upper


if __name__ == "__main__":
    print("Dirichlet Hodge spectrum residual and maximal inverse diagonal", check_hodge())
    print("SU(2) Jacobian, flat Hessian residual and perturbation ratio", check_fp())
    print("Dyadic 4D gauge product residual and largest multiplicities", check_hierarchy())
    print("Exact Newton identities and exact difference allocations", check_newton())
    print("Six orthogonal potentials, tree recovery errors, b^2, series tail", check_potentials())
