"""GL1–68 finite consistency checks.  Run python3 -I -B check.py with NumPy."""

from fractions import Fraction
from itertools import combinations, product
from math import exp, log
from pathlib import Path
import re

import numpy as np

rng = np.random.default_rng(1261015)


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def upper(x, y, tol=3e-10):
    if not np.all(np.asarray(x) <= np.asarray(y) + tol*(1+np.abs(y))):
        raise AssertionError((x, y))


def whiten(p):
    p = p / p.sum()
    return p / np.sqrt(np.outer(p.sum(1), p.sum(0)))


def singular(p):
    return np.linalg.svd(whiten(p), compute_uv=False)


def op(a):
    return np.linalg.norm(a, ord=2)


def tv(x, y):
    return np.abs(x-y).sum()/2


def finite_bridge(q, noise):
    """Two spatial cells of a Z/q plaquette model with strictly positive weights."""
    # Reflection uses the same local coordinates on the two arms.
    # The vertically transported difference is f in each arm.
    a, ap = np.indices((q, q)).reshape(2, -1)
    hol = (a-ap) % q
    labels = (hol[:, None]+hol[None, :])*pow(2, -1, q) % q
    ix = np.arange(q)
    u = (1-noise)*(ix == 0)+noise/q
    matrix = np.array([u[(ix[:, None]-ix[None, :]-f) % q] / np.sqrt(q)
                       for f in ix])
    w = sum(np.kron(k, k) for k in matrix)
    close(w.sum(1), 1)
    close(np.linalg.eigvalsh(w)[-q:], [(1-noise)**2]*(q-1)+[1.0])
    reflection = ap*q+a
    close(w, w[reflection][:, reflection])
    poww = np.linalg.matrix_power
    z = np.trace(poww(w, 10))
    close(z, 1+(q-1)*(1-noise)**20)
    h = np.array([w*(labels == j) for j in ix])
    # The complement has five one-step gaps and four one-step marks.
    block = np.array([w @ m @ w @ m for m in h])
    tail = np.array([b @ w @ b.T for b in block])
    row = np.linalg.norm(block, axis=2)
    upper(tail, row[:, :, None]*row[:, None, :]*op(w))
    block_norm = op(np.hstack(h))
    upper(block_norm, op(w))
    f = np.linalg.norm(w @ h, axis=2)
    upper(row, np.einsum("ij,kjl,kl->ki", w, h, f))
    upper(np.linalg.norm(row.sum(0)), op(w)*block_norm*np.linalg.norm(f))
    upper(np.linalg.norm(f), op(w)*np.linalg.norm(w))
    unmarked = poww(w, 9)
    marks = tail.sum(0)
    upper(marks, unmarked)
    tilted_mass = regular_mass = high = 0.0
    d = np.zeros((2, q, q, q, q))
    # For both observations compare the visible density with the product
    # of the two one-hidden-row integrals in the proof of GL6.
    for r, k in enumerate(matrix):
        law = np.kron(k, k)
        tilt = law[:, reflection]
        ratio = np.log(law/tilt)
        close(np.exp(-ratio)*law, tilt)
        regular_mass += (law*unmarked).sum()/z
        tilted_mass += (tilt*unmarked).sum()/z
        high += (law*unmarked*(ratio >= log(q))).sum()/z
        rx = row.reshape(q, q, q)
        left = np.einsum("jxu,uy->jxy", rx, k)
        right = np.einsum("xv,jvy->jxy", k, rx)
        for t, p in enumerate((law, tilt)):
            # In the second observation the visible Y coordinate is b, not b'.
            reduced = (tail*p/z).reshape(q, q, q, q, q).sum((2, 3 if t == 0 else 4))
            d[t, r] = reduced.transpose(1, 2, 0)
            other = right if t == 0 else np.einsum("xv,jyv->jxy", k, rx)
            upper(reduced, left*other*op(w)/z)
    close(regular_mass, 1)
    close(tilted_mass, np.trace(poww(w, 10)[:, reflection])/z)
    close(tilted_mass, 1/z)
    for t in (0, 1):
        data = d[t]
        close(data.sum(), (marks*(w if t == 0 else w[:, reflection])).sum()/z)
        middle = w if t == 0 else w[:, reflection]
        budget = op(w)*row.sum(0) @ middle @ row.sum(0)/z
        integral = np.square(np.sqrt(data).sum(-1)).sum()
        upper(integral, budget)
        upper(budget, op(w)**8*np.linalg.norm(w)**2/z)
        for m in range(1, q+1):
            miss = np.sort(data, axis=-1)[..., :q-m].sum()
            upper(miss*m, integral)
    # Under ordinary same-side observation, the actual holonomy is uniform.
    # Check it with the true unmarked complement and the physical K factors.
    for k in matrix:
        mass = (np.kron(k, k)*unmarked/z).reshape(q, q, q, q).sum(3)
        close(mass, np.repeat(mass.mean(axis=1, keepdims=True), q, axis=1))
    return z, tilted_mass, high, d[0].max(-1).sum()


def information_identities():
    """All cells of a strictly positive law, for every strict prefix."""
    # Coordinates A, B', U, common base F0, G1–G4.
    p = rng.lognormal(sigma=1.5, size=(2, 3, 4, 2, 2, 2, 2, 2))
    p /= p.sum()
    cache = {}

    def marginal(group):
        ids = frozenset(group)
        if ids not in cache:
            cache[ids] = p.sum(axis=tuple(i for i in range(p.ndim) if i not in ids),
                               keepdims=True)
        return cache[ids]

    def info(x, y, z=()):
        x, y, z = set(x), set(y), set(z)
        return np.log(marginal(x | y | z)*marginal(z) /
                      (marginal(x | z)*marginal(y | z)))

    a, b, u = {0}, {1}, {2}
    walls = {3, 4, 5, 6, 7}
    score = info(a, b, u | walls)
    close(score, info(a, b, walls)+info(u, a | b | walls)
          - info(u, a | walls)-info(u, b | walls)+info(u, walls))
    count = 0
    for n in range(1, 5):
        for subset in combinations(range(4, 8), n):
            gap = set(subset)
            rem = walls-gap
            for x, y in [(a, b), (b, a)]:
                close(score-info(a, b, u | rem),
                      info(x, gap, y | u | rem)-info(x, gap, u | rem))
            close(info(u, gap, a | b | rem),
                  info(u, a | b | walls)-info(u, a | b | rem))
            for left, right, cond in [(u, gap, a | b | rem), (a, b, u | rem)]:
                v = info(left, right, cond)
                close((p*np.exp(-v)).sum(), 1)
                for z in (0.25, 0.75, 1.25):
                    upper((p*(v < -z)).sum(), exp(-z))
            count += 1
    return count, p.size


def all_gaps(q=5, m=4):
    """Exact erasures in a flat finite-group strip, without using numerical SVD ranks."""
    # Choose A, A', F uniformly and independently. B' = A' - sum(F), T = A - A'.
    rows = np.asarray(list(product(range(q), repeat=m+2)))
    a, ap, wall = rows[:, 0], rows[:, 1], rows[:, 2:]
    bp, t = (ap-wall.sum(1)) % q, (a-ap) % q
    close((a-bp-wall.sum(1)) % q, t)
    count = 0
    for k in range(1, m+1):
        for missing in combinations(range(m), k):
            keep = [i for i in range(m) if i not in missing]
            g = wall[:, missing] @ (q**np.arange(k))
            rem = wall[:, keep] @ (q**np.arange(len(keep)))
            c = (q*a+bp)*q**len(keep)+rem
            d = np.bincount(c*q+t).reshape(-1, q)
            assert (d == q**(k-1)).all()
            # Given U=T, any proper subset leaves A and B' independent.
            e = (q*t+a)*q**len(keep)+rem
            assert (np.bincount(e*q+bp) == q**(k-1)).all()
            for cv in (0, 1, int(c.max())):
                idx = (c == cv)
                table = np.bincount(t[idx]*q**k+g[idx],
                                    minlength=q**(k+1)).reshape(q, -1)
                close(singular(table), np.ones(q))
                # GL16 with list size one, posterior at most 1/q and HS^2=q.
                close(np.square(whiten(table)).sum(), q)
            count += 1
    return count, len(rows), log(q)


def dense_filter():
    """GL19–22 for a positive semigroup with weakly coupled three-site cells."""
    # The two fast within-cell projections have distinct decay rates.
    q, r = 5, 3
    sector = np.repeat(np.arange(q), r)
    eye = np.eye(q*r)
    base = np.ones_like(eye)/(q*r)
    cell = (sector[:, None] == sector[None, :]).astype(float)/r
    contrast = np.array([1., -1., 0.])/np.sqrt(2)
    fast = np.kron(np.eye(q), np.outer(contrast, contrast))
    middle = eye-cell-fast

    def w(t):
        return base+exp(-.035*t)*(cell-base)+exp(-45*t)*middle+exp(-415*t)*fast

    ell = .125
    marker = (sector[:, None]+sector[None, :])*pow(2, -1, q) % q
    h = [w(ell)*(marker == j) for j in range(q)]
    vec = []
    for mat in h:
        eig, basis = np.linalg.eigh(mat)
        assert np.sum(eig > .5) == 1
        u = basis[:, -1]
        if u.sum() < 0:
            u = -u
        assert min(u) >= -1.e-12
        vec.append(np.abs(u))
    proj = np.array([np.outer(u, u) for u in vec])
    frame = proj.sum(0)
    close(w(ell) @ w(ell), w(2*ell))
    close(sum(np.trace(a @ b) for i, a in enumerate(proj)
              for j, b in enumerate(proj) if i != j),
          np.linalg.norm(frame)**2-q)
    z = np.trace(w(1))
    c = np.array([w(ell) @ m @ w(ell) for m in h])
    true = np.einsum("ij,ajk,kl,ali->aijkl", w(ell), c, w(ell), c)/z
    ideal = np.einsum("ij,ajk,kl,ali->aijkl", w(ell), proj, w(ell), proj)/z
    cost = sum(np.linalg.norm(ci-pi)*(np.linalg.norm(ci)+1)*op(w(ell))**2
               for ci, pi in zip(c, proj))/z
    upper(np.abs(true-ideal).sum(), cost)
    upper(true.sum(), 1)
    # Apply the same interaction filter at several positions of the paired path.
    mask = ((np.arange(q*r)[:, None] % r == 0) &
            (np.arange(q*r)[None, :] % r == 1))
    step = ell/6
    cells = 0
    for j, u in enumerate(vec):
        p = proj[j]
        nunu = np.outer(u*u, u*u)
        prob = nunu[mask].sum()
        for select in combinations(range(7), 4):
            y = np.outer(u, u)
            prev = 0
            errs = 0
            for k, point in enumerate(select):
                t = (point-prev)*step
                old = y
                mat = w(t)
                if k:
                    f = w(prev*step) @ u
                    upper(old, np.outer(f, f))
                    tail = exp(-415*t)*fast
                    residual = mat-frame-tail
                    err = (op(mat)+1)*np.linalg.norm(f)*(
                        np.linalg.norm(np.abs(residual) @ f)
                        + np.linalg.norm((frame-p) @ f))
                    ctail = (op(mat)+1)*op(tail)
                    upper(np.linalg.norm(mat @ old @ mat-p @ old @ p),
                          ctail*np.linalg.norm(old)+err)
                    errs = max(errs, err)
                y = (mat @ y @ mat)*mask
                if k:
                    upper(np.linalg.norm(y), (prob+ctail)*np.linalg.norm(old)+err)
                prev = point
                cells += 1
            end = w(ell-select[-1]*step) @ u
            mass = end @ y @ end
            assert 0 < mass <= 1
            rate = prob+2*exp(-415*step)
            upper(mass, rate**(len(select)-1)+errs/(1-rate))
    return cells, 1-true.sum(), tv(true, ideal), cost


def diagonal_list(table, tau, upper_rank):
    left, right = table.sum(1), table.sum(0)
    choose = np.diag(table) >= (1-tau)*np.maximum(left, right)
    ids = np.nonzero(choose)[0]
    eps = 1-np.trace(table)
    upper(left[~choose].sum(), 3*eps/tau)
    if len(ids):
        comp = whiten(table)[np.ix_(ids, ids)]
        upper(1-2*tau, np.linalg.svd(comp, compute_uv=False).min())
    assert len(ids) <= upper_rank
    return choose


def corner_lists():
    """Direct conditional product, tensor compression and GL33 test."""
    total = count = 0
    for n, noise, mixing in product((2, 3, 4), (.0002, .018, .15), (0., .03, .35)):
        # A=(U,X), B=(V,Y). Two arms are i.i.d. given the wall.
        u = rng.random(3)+.1
        u /= u.sum()
        v = rng.random(3)+.1
        v /= v.sum()
        uv = (1-mixing)*np.outer(u, v)+mixing*np.eye(3)/3
        u, v = uv.sum(1), uv.sum(0)
        mass = rng.random((3, 3, n))+.2
        mass /= mass.sum(-1, keepdims=True)
        corr = (1-noise)*np.eye(n)+noise/n
        p = np.einsum("uv,uvx,xy->uxvy", uv, mass, corr)
        joint = p.reshape(3*n, 3*n)
        close(joint.sum(), 1)
        logratio = np.log(joint/np.outer(joint.sum(1), joint.sum(0)))
        close(np.sum(joint*np.exp(logratio)), np.square(singular(joint)).sum())
        # GL34, including every normalizing term in the pointwise identity.
        first = np.log(uv/np.outer(u, v))
        second = np.log(p*u[:, None, None, None] /
                        (p.sum((2, 3))[:, :, None, None]*p.sum(1)[:, None]))
        third = np.log(p.sum(1)*v[None, :, None] /
                       (uv[:, :, None]*p.sum((0, 1))[None]))
        close(logratio.reshape(p.shape),
              first[:, None, :, None]+second+third[:, None])
        # The two endpoint labels are ordered pairs (X,X') and (Y,Y').
        # Their conditional alphabets can attain the square of the one-arm rank.
        tau = .026
        epsilon = 4*tau
        full_rank = (singular(joint) >= 1-epsilon).sum()
        base = p.sum((0, 2))
        diagonal_list(np.kron(base, base), tau, full_rank**2)
        groups = []
        for s, weights in [(p, u), (p.transpose(2, 3, 0, 1), v)]:
            laws = [s[i].reshape(n, -1)/weights[i] for i in range(3)]
            ranks = [(singular(a) >= 1-epsilon).sum() for a in laws]
            norm2 = [np.square(singular(a)).sum() for a in laws]
            upper((1-epsilon)**2*np.dot(ranks, weights), np.dot(norm2, weights))
            lists = np.zeros((3, 3, n*n), dtype=bool)
            for i, j in product(range(3), repeat=2):
                table = np.kron(s[i].sum(1)/weights[i], s[j].sum(1)/weights[j])
                lists[i, j] = diagonal_list(table, tau, ranks[i]*ranks[j])
                count += 1
            inc = np.einsum("i,j,ijk->k", weights, weights, lists)
            upper(inc.sum(), np.dot(ranks, weights)**2)
            groups.append((inc, lists))
        (inc, left), (other, right) = groups
        dependence = tv(uv, np.outer(u, v))
        upper(tv(np.kron(uv, uv), np.outer(np.kron(u, u), np.kron(v, v))),
              2*dependence)
        for threshold in (.001, .2, .67, .99):
            keep = inc >= threshold
            upper(keep.sum(), inc.sum()/threshold)
            hit = sum(uv[i, k]*uv[j, l] for i, j, k, l in product(range(3), repeat=4)
                      if np.any(left[i, j] & right[k, l] & ~keep))
            upper(hit, np.sum((inc*other)[~keep])+2*dependence)
            upper(np.sum((inc*other)[~keep]), threshold*other.sum())
            total += 1
    return count, total


def graph_and_exponents():
    """Graph enlargement in GL27 and strict rational exponent choices."""
    n, width, threshold, length = 83, 7, 10, 5
    graph = np.zeros((n, n), dtype=bool)
    for i in range(n):
        graph[i, rng.choice(n, size=width, replace=False)] = True
    light = graph.sum(0) <= threshold
    upper((~light).sum(), n*width/threshold)
    for _ in range(200):
        d = np.zeros(n, dtype=bool)
        d[rng.choice(n, size=length, replace=False)] = True
        good = (graph & d & light).any(1)
        expanded = graph[good].any(0)
        upper(expanded.sum(), length*threshold*width)
        assert not (graph[good] & ~expanded).any()
    # Arbitrarily near both strict endpoints, with exact rational comparisons.
    f = Fraction
    for cut in (False, True):
        end = f(1, 16) if cut else f(1, 6)
        for power in range(1, 24):
            slack = end/10**power
            kappa = end-slack
            gamma = kappa+slack/8
            a = f(1, 3)
            b = (2*kappa if cut else kappa)+slack/8
            if cut:
                assert 2*kappa < b < min(1-a, f(7, 32), f(1, 4)-2*gamma)
                eta = b+slack/16
                d0, e = 4*gamma+eta, eta
            else:
                assert kappa < b < min(1-a, f(1, 2)-2*gamma)
                d0, e = 2*gamma, 1-a
            beta = b+slack/32
            tau = slack/32
            p = beta+slack/32
            assert b < beta < min(e, f(1, 2)-d0)
            assert beta < p < 1-2*d0-2*tau-beta
    return 200, 46


def clipped_bridge(q, noise):
    """GL36–39, with overlapping positive eigenvectors before the clipping."""
    ix = np.arange(q)
    a, ap = np.indices((q, q)).reshape(2, -1)
    hol = (a-ap) % q
    label = np.minimum(hol[:, None], hol[None, :])
    u = (1-noise)*(ix == 0)+noise/q
    k = np.array([u[(ix[:, None]-ix[None, :]-f) % q]/np.sqrt(q) for f in ix])
    w = sum(np.kron(m, m) for m in k)
    z = np.trace(np.linalg.matrix_power(w, 7))
    pos, clip, true = [], [], []
    price = 0
    for j in ix:
        h = w*(label == j)
        eig, v = np.linalg.eigh(h)
        assert np.sum(eig > .5) == 1
        y = np.abs(v[:, -1])
        pos.append(y)
        clip.append(y*(hol == j))
        proj = np.outer(y, y)
        c = w @ h @ w
        true.append(c @ c)
        price += op(w)*np.linalg.norm(c-proj)*(np.linalg.norm(c)+1)/z
    pos, clip = np.asarray(pos), np.asarray(clip)
    keep = np.array([np.outer(zv, zv) for zv in clip])
    full = np.array([np.outer(zv, zv) for zv in pos])
    assert np.linalg.norm(pos-clip) > 1.e-5
    close(clip @ clip.T, np.diag(np.diag(clip @ clip.T)))
    close(np.sum((pos-clip)*pos), np.linalg.norm(pos-clip)**2)
    upper((np.abs(true-full)*w).sum()/z, price)
    loss = ((full-keep)*w).sum()/z
    upper(loss, 2*np.sum((pos-clip)*(pos @ w))/z)
    kept = (keep*w).sum()/z
    cl = clip.reshape(q, q, q)
    error = cross = observed = 0.
    for m in k:
        l = np.einsum("jxu,uy->jxy", cl, m)
        r = np.einsum("xv,jvy->jxy", m, cl)
        density = l*r/z
        actual = (np.asarray(true)*np.kron(m, m)/z).reshape(
            q, q, q, q, q).sum((2, 3))
        close(density, (keep*np.kron(m, m)/z).reshape(
            q, q, q, q, q).sum((2, 3)))
        best = np.argmax(density, axis=0)
        other = np.arange(q)[:, None, None] != best
        error += density[other].sum()
        observed += actual[other].sum()
        cross += np.sum(l.sum(0)*r.sum(0))/z-density.sum()
    value = clip.sum(0) @ w @ clip.sum(0)/z
    close(cross, value-kept)
    upper(value, op(w)*np.square(clip).sum()/z)
    upper(error, cross/2)
    upper(observed, cross/2+loss+price)
    return error, observed, cross, loss, price


def repeated_rows():
    """Projection and logarithmic identities for both transverse cuts."""
    # J, G, A0,A1,A2, R0,R1,R2, base
    raw = rng.lognormal(sigma=1.6, size=(2,)*9)
    perm = (0, 1, 3, 4, 2, 6, 7, 5, 8)
    p = raw+raw.transpose(perm)+raw.transpose(perm).transpose(perm)
    p /= p.sum()
    assert np.min(p) > 0

    def marginal(x):
        return p.sum(axis=tuple(i for i in range(p.ndim) if i not in x), keepdims=True)

    def info(x, y, z):
        return np.log(marginal(x | y | z)*marginal(z) /
                      (marginal(x | z)*marginal(y | z)))

    def mi(x, y, z):
        return np.sum(p*info(x, y, z))

    def tc(coords, z):
        result = 0
        seen = set()
        for i in sorted(coords):
            result += mi({i}, seen, z)
            seen.add(i)
        return result

    j, g, rows, right = {0}, {1}, {2, 3, 4}, {5, 6, 7}
    parts = [mi({i}, right, j) for i in sorted(rows)]
    close(parts, [parts[0]]*3)
    close(sum(parts), mi(rows, right, j)+tc(rows, j)-tc(rows, right | j))
    upper(sum(parts), 2*log(2)+mi(rows, right, g)+tc(rows, j))
    close(mi(j, {2} | right, set()),
          mi(j, {2}, set())+mi(j, right, set())+mi({2}, right, j)
          -mi({2}, right, set()))
    x, gap, z = {2, 3}, {5, 6}, {4, 7, 8}
    val = info(x, gap, z | j)
    close(val, info(x, gap, z)+info(j, x | gap | z, set())
          -info(j, x | z, set())-info(j, gap | z, set())+info(j, z, set()))
    close(val, sum(info({a}, {b}, z | j | {i for i in x if i < a}
                        | {i for i in gap if i < b})
                   for a in x for b in gap))
    return p.size, parts[0]


def exact_splits():
    """Every erased pair in the flat cyclic model is an exact conditional channel."""
    q = 3
    data = np.asarray(list(product(range(q), repeat=8)))
    # Four horizontal free increments. Four wall increments in two windows.
    j = (data @ np.array([1, 1, 1, -1, 1, -1, 1, -1])) % q
    count = 0
    for x in [(0, 1), (0, 2), (1, 2)]:
        for g in [(4, 5), (6, 7), (4, 5, 6, 7)]:
            keep = sorted(set(range(8))-set(x)-set(g))
            subset = (data[:, keep] == 0).all(1)
            xx = data[subset][:, x] @ (q**np.arange(len(x)))
            gg = data[subset][:, g] @ (q**np.arange(len(g)))
            target = j[subset]
            sizeg = q**len(g)
            kernel = np.bincount((target*q**2+xx)*sizeg+gg,
                                 minlength=q**3*sizeg).reshape(q, q**2, sizeg)
            # Condition on the local retained observations, then also on J.
            # The unrevealed row-pair and wall-pair become perfectly related modulo q.
            for pair in [kernel.sum(1), kernel.sum(2)]:
                close(singular(pair), np.array([1., 0., 0.]))
            for table in kernel:
                mat = whiten(table)
                joint = table/table.sum()
                marginal = np.outer(joint.sum(1), joint.sum(0))
                close((joint/marginal)[joint > 0], q)
                close(np.sum(mat*mat), q)
                close(singular(table)[:q], np.ones(q))
                count += 1
            # When only one unknown group remains and the rest is fixed, it reads J.
            close(singular(kernel[:, :, 0]), np.ones(q))
            close(singular(kernel[:, 0, :]), np.ones(q))
    return count, len(data)


def response():
    """GL49–50 for a finite hidden sector with no direct mixed derivative."""
    nodes, weights = np.polynomial.legendre.leggauss(28)
    t = (1+nodes)/2
    weights /= 2
    worst = 0.
    for _ in range(20):
        a, b, c = rng.normal(size=(3, 6))

        def mass(x, y):
            return np.exp(c+x*a+y*b)

        table = np.array([[mass(i, j).sum() for j in (0, 1)] for i in (0, 1)])
        p = table/table.sum()
        logratio = np.log(p/np.outer(p.sum(1), p.sum(0)))
        value = log(table[0, 0]*table[1, 1]/(table[0, 1]*table[1, 0]))
        close(value, logratio[0, 0]+logratio[1, 1]-logratio[0, 1]-logratio[1, 0])
        cond = mass(t[:, None, None], t[None, :, None])
        cond /= cond.sum(-1, keepdims=True)
        cov = cond @ (a*b)-(cond @ a)*(cond @ b)
        integ = weights @ cov @ weights
        close(value, integ)
        worst = max(worst, abs(value-integ))
    return worst


def binary_rank(rows):
    pivot = {}
    for item in rows:
        row = item
        while row:
            key = row.bit_length()-1
            if key not in pivot:
                pivot[key] = row
                break
            row ^= pivot[key]
    return len(pivot)


def staircase_signs():
    """The four interval x torus panels glue to a three-torus."""
    shape = (8, 5, 5)
    verts = list(product(*(range(v) for v in shape)))
    index = {x: i for i, x in enumerate(verts)}

    def step(x, j):
        return tuple((a+int(i == j)) % shape[i] for i, a in enumerate(x))

    def edge(x, i):
        return 1 << (3*index[x]+i)

    gauge = [0]*len(verts)
    faces = []
    for x in verts:
        for i in range(3):
            gauge[index[x]] ^= edge(x, i)
            gauge[index[step(x, i)]] ^= edge(x, i)
        for i, j in combinations(range(3), 2):
            faces.append(edge(x, i) ^ edge(x, j) ^
                         edge(step(x, i), j) ^ edge(step(x, j), i))
    cuts = [sum(edge(x, j) for x in verts if x[j] == 0) for j in range(3)]
    assert all((f & v).bit_count() % 2 == 0 for f in faces for v in gauge+cuts)
    r = binary_rank(gauge)
    assert r == len(verts)-1
    assert 3*len(verts)-binary_rank(faces) == binary_rank(gauge+cuts) == r+3
    coboundary = {tuple(v[j] ^ v[(j+1) % 4] for j in range(4))
                  for v in product(range(2), repeat=4)}
    assert len(coboundary) == 8
    assert len(coboundary | {(1-v[0], *v[1:]) for v in coboundary}) == 16
    matching = sum(all(v[i] == v[(i+1) % 4] for i in range(4))
                   for v in product(range(4), repeat=4))
    assert matching == 4
    return len(verts), r, binary_rank(faces), matching


def density(p):
    return p/np.outer(p.sum(1), p.sum(0))


def pair_push(p, q):
    """Two labels from the two factors of a product table, with no alignment assumed."""
    n = p.shape[0]
    ids = np.arange(n)
    labels = ((ids[:, None]+2*ids[None, :]) % n).ravel()
    b = np.eye(n)[labels]
    return b.T @ np.kron(p, q) @ b


def moments_and_tails():
    """GL57–59 and GL62–64 on genuinely different hidden components."""
    # Joint coordinates H,U,X,B. The last two each have three values.
    joint = rng.lognormal(sigma=1.9, size=(4, 3, 3, 3))
    joint /= joint.sum()
    pi = joint.sum((1, 2, 3))
    post = joint.sum((2, 3))
    marginal = post.sum(0)
    post = post/marginal[None, :]
    base = joint.sum(0)/marginal[:, None, None]
    comp = joint/joint.sum((2, 3), keepdims=True)
    count = 0
    heights = [.025, .12, .25, .45]
    for theta in (.15, .3, 1., 2.):
        zeta = theta/(1+theta)
        r = np.array([(p*density(p)**theta).sum()**(1/theta) for p in base])
        pooled = (marginal @ (r**theta))**(1/theta)
        for h in range(len(pi)):
            u = joint[h].sum((1, 2))/pi[h]
            close(post[h]*marginal, u*pi[h])
            upper(np.dot(u, r**zeta/post[h]), pooled**zeta/pi[h])
            for t in heights:
                miss = 0.
                for i, j in product(range(len(u)), repeat=2):
                    p = pair_push(base[i], base[j])
                    q = pair_push(comp[h, i], comp[h, j])
                    kept = p.sum(1)*p.sum(0) >= t*t
                    upper(kept.sum(), 1/t)
                    bad = np.diag(q)[~kept].sum()
                    upper(bad, (t*r[i]*r[j])**zeta/(post[h, i]*post[h, j]))
                    miss += bad*u[i]*u[j]
                    # Repeat with the genuine rather than the pooled margins.
                    selected = q.sum(1)*q.sum(0) >= t*t
                    for level in (.05, .3, .8):
                        one, two = comp[h, i], comp[h, j]
                        tail = sum(x[np.log(density(x)) > level].sum()
                                   for x in [one, two])
                        upper(np.diag(q)[~selected].sum(), tail+t*exp(2*level))
                    count += 1
                upper(miss, (t*pooled**2)**zeta/pi[h]**2)
    for z in (1., 2., 3., 4., 5., 6.):
        rare = 0.
        for h in range(len(pi)):
            for i in range(len(marginal)):
                high = np.log(density(comp[h, i])/density(base[i])) > 3*z
                rare += joint[h, i][high].sum()
                # Likelihood comparison in GL64, applied to an arbitrary score set.
                r = density(comp[h, i])
                keep = r >= 1.05
                threshold = .05*z
                upper(comp[h, i][keep].sum(),
                      comp[h, i][r > exp(threshold)].sum() +
                      exp(threshold)*(comp[h, i]/r)[keep].sum())
        upper(rare, (len(pi)+2)*exp(-z))
    return count


def low_order_choices():
    f = Fraction
    count = 0
    for theta in (f(1, 10), f(1, 4), f(1, 2), f(1), f(2), f(5)):
        zeta = theta/(1+theta)
        for corners in (False, True):
            limit = 1/(24+8/theta) if corners else 1/(8+2/theta)
            for r in range(1, 20):
                eps = limit/10**r
                kappa = limit-eps
                b = (2 if corners else 1)*kappa+eps/8
                e = b+eps/8
                d0 = 2*kappa+e/zeta
                if corners:
                    d0 = 2*d0+e
                    assert 2*kappa < b < e < f(7, 32)
                else:
                    assert kappa < b < e < 1
                assert b+d0 < f(1, 2)
                count += 1
    return count



def local_heat_bath():
    """GL66–68.  A positive latent mixture makes all heat-bath sums finite."""
    values = np.asarray(list(product(range(2), repeat=6)))
    count = 0
    worst = 0.
    for _ in range(8):
        prior = rng.random(9)+.1
        prior /= prior.sum()
        kernel = rng.lognormal(sigma=1.5, size=(6, 9, 2))
        kernel /= kernel.sum(2, keepdims=True)
        p = np.array([prior @ np.prod([kernel[k, :, z] for k, z in enumerate(x)], axis=0)
                      for x in values])
        close(p.sum(), 1)
        total = np.log(density(p.reshape(8, 8))).ravel()
        scores = np.zeros((3, 3, len(values)))
        mean_chi = 0.
        for e, f in product(range(3), range(3, 6)):
            prefix = list(range(e))+list(range(3, f))
            for bits in product(range(2), repeat=len(prefix)):
                prob = prior.copy()
                hit = np.ones(len(values), dtype=bool)
                for k, z in zip(prefix, bits):
                    prob *= kernel[k, :, z]
                    hit &= values[:, k] == z
                mass = prob.sum()
                close(p[hit].sum(), mass)
                prob /= mass
                a, b = kernel[e], kernel[f]
                x, y = prob @ a, prob @ b
                table = a.T @ (prob[:, None]*b)
                factors = np.outer(x, y)
                info = np.log(table/factors)
                scores[e, f-3, hit] = info[values[hit, e], values[hit, f]]
                ca = (a-x)/np.sqrt(x)
                cb = (b-y)/np.sqrt(y)
                cov = ca.T @ (prob[:, None]*cb)
                chi = np.sum(np.square(cov))
                direct = np.sum(np.square(table-factors)/factors)
                close(chi, direct)
                worst = max(worst, abs(chi-direct))
                upper(np.sum(table*info), chi)
                mean_chi += mass*chi
                count += 1
        close(scores.sum((0, 1)), total)
        upper(total @ p, mean_chi)
        for cap in (.05, .5, 2.):
            upper(np.clip(total, 0, cap), np.clip(scores, 0, cap).sum((0, 1)))
    return count, worst



def links():
    path = Path(__file__).resolve().parent / "README.md"
    doc = path.read_text()
    tags = [int(s) for s in re.findall(r"\\tag\{GL(\d+)\}", doc)]
    assert tags == list(range(1, max(tags)+1))
    files = set(re.findall(r"\]\((\.\./[^)]+)\)", doc))
    for file in files:
        assert (path.parent/file).is_file(), file
    for opening, ending in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert doc.count(opening) == doc.count(ending)
    return len(tags), len(files)


def main():
    print("GL1–16, all nonempty subsets, cells", information_identities())
    for q, noise in [(3, .07), (5, .01), (9, .002)]:
        print("GL4–8, q, noise, Z, tilted mass, P(Delta >= log q), marked success",
              q, noise, *finite_bridge(q, noise))
    print("GL11–16, flat subsets, rows, information", all_gaps())
    print("GL19–22, filters, mismatch, TV, L1 budget", dense_filter())
    print("GL24–27, graph comparisons, exact exponent choices", graph_and_exponents())
    print("GL28–35, tensor lists and intersection checks", corner_lists())
    print("GL36–39, clipped error, marked error, cross mass, loss, price",
          clipped_bridge(5, .04))
    print("GL42–46, cyclic cells, MI", repeated_rows())
    print("GL41–52, conditional tables, flat rows", exact_splits())
    print("GL49–50, largest quadrature residual", response())
    print("GL53–54, staircase vertices and ranks, matching signs", staircase_signs())
    print("GL55–64, mixture and tail checks", moments_and_tails())
    print("GL56, rational low-order choices", low_order_choices())
    print("GL66–68, conditional heat-bath tables, largest residual", local_heat_bath())
    print("GL tags, local references", links())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
