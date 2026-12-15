#!/usr/bin/env python3
"""Small finite checks for DF1–33. No assertion here takes a physical limit."""
from itertools import product
from math import cos, log, pi, sin, sqrt, asin
import numpy as np

rng = np.random.default_rng(1279301)


def close(a, b, tol=4e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def mass_by_block(a, left, right, labels):
    return np.array([np.abs(a[(left == j), :][:, right == j]).sum()
                     for j in range(labels)])


def check_rank():
    n = 0
    for a, b, labels in [(7, 9, 11), (21, 38, 13), (40, 25, 8), (18, 23, 17)]:
        for d in range(1, 7):
            for trial in range(12):
                u, v = rng.normal(size=(a, d)), rng.normal(size=(d, b))
                if trial % 3 == 0:
                    u[:, -1] = 0
                score = u @ v
                score *= np.exp(rng.normal(size=(a, 1)) + rng.normal(size=(1, b)))
                left, right = rng.integers(labels, size=a), rng.integers(labels, size=b)
                h = mass_by_block(score, left, right, labels)
                norm = np.abs(score).sum()
                assert np.sqrt(h).sum()**2 <= d * norm + 1e-9
                h = np.sort(h)[::-1]
                for m in range(1, labels + 1):
                    assert h[m:].sum() * m <= d * norm + 1e-9
                    n += 1
    # The exact first bound is attained by a positive block diagonal array.
    for d in range(1, 18):
        a = np.kron(np.eye(d), np.ones((3, 2)))
        h = mass_by_block(a, np.repeat(np.arange(d), 3),
                          np.repeat(np.arange(d), 2), d)
        close(np.sqrt(h).sum()**2, d * np.abs(a).sum())
    return n


def check_two_holes():
    n = 0
    for size, d in [(3, 1), (5, 1), (4, 2), (6, 2)]:
        q = size**2
        for _ in range(20):
            k1, k2 = [rng.random((size, size)) * 0.2 + np.eye(size)
                      for _ in range(2)]
            n1, n2 = [rng.normal(size=(size, d)) @ rng.normal(size=(d, size))
                      for _ in range(2)]
            h = rng.random((q, q))**4 + 2 * np.eye(q)
            extra = rng.random((q, q))
            extra = (extra + extra.T) / 2 + q * np.eye(q)
            extra /= np.linalg.eigvalsh(extra)[-1]
            # The complementary weight and its endpoint bound.
            actual = h @ extra @ h.T
            diag = np.sqrt(np.diag(h @ h.T))
            opened = np.outer(diag, diag)
            assert np.max(actual - opened) < 1e-10
            joint = actual * np.kron(k1, k2)
            opened_joint = opened * np.kron(k1, k2)
            signed = opened * np.kron(n1, n2)
            ratio1 = np.kron(abs(n1 / k1), np.ones_like(k2))
            ratio2 = np.kron(np.ones_like(k1), abs(n2 / k2))
            close(opened_joint * ratio1 * ratio2, abs(signed))
            assert np.linalg.matrix_rank(signed, tol=1e-8) <= d*d
            row = rng.permutation(q)
            col = row if rng.random() < .6 else rng.permutation(q)
            truth = np.where(rng.random((q, q)) < .9, row[:, None], col[None, :])
            eta = joint * rng.random(q)[truth]
            bad_label = (row[:, None] != truth) | (col[None, :] != truth)
            h_blocks = mass_by_block(signed, row, col, q)
            order = np.argsort(-h_blocks)
            for m in (1, max(1, q//3), q//2, q-1):
                chosen = np.isin(truth, order[:m])
                for tau in (0.5, 2., 4., 7., 10., 25.):
                    cost = (d*d)*np.abs(signed).sum()/(m*tau*tau)
                    high = (ratio1 > tau) & (ratio2 > tau)
                    # Check the off-list event separately before the union bound.
                    assert eta[high & ~bad_label & ~chosen].sum() <= cost + 1e-10
                    assert eta[high].sum() <= cost + eta[chosen].sum() + eta[bad_label].sum() + 1e-10
                    n += 1
    return n


def entropy(joint, *axes):
    rem = tuple(i for i in range(joint.ndim) if i not in axes)
    p = joint.sum(axis=rem)
    p = p[p > 0]
    return -(p*np.log(p)).sum()


def cmi(joint, a, b, cond=()):
    return (entropy(joint, *a, *cond) + entropy(joint, *b, *cond)
            - entropy(joint, *a, *b, *cond) - entropy(joint, *cond))


def product_kl_given_i(joint, axes):
    h = entropy(joint, 0)
    return (sum(entropy(joint, 0, a) - h for a in axes)
            - entropy(joint, 0, *axes) + h)


def check_posterior_selection():
    count = 0
    for copies in range(2, 8):
        words = np.array(list(product(range(2), repeat=copies)))
        for _ in range(25):
            # J is initially generated, then conditionally i.i.d. bits,
            # and finally I can use all the bits and J.
            pj = rng.dirichlet(np.ones(4))
            bias = rng.uniform(.02, .98, size=4)
            prob = np.prod(np.where(words[None, :, :], bias[:, None, None],
                                    1-bias[:, None, None]), axis=2)
            latent = rng.uniform(.01, 1, (3, 4, len(words)))**4
            latent /= latent.sum(axis=0, keepdims=True)
            p = (prob * pj[:, None])[None, :, :] * latent
            sel = rng.uniform(0, 1, 3)
            sigma = p * sel[:, None, None]
            # DF12 compares the selected random sample with the projected
            # selection followed by a fresh draw from the original J row.
            post = sigma.sum(axis=(0, 2))
            sample = words.mean(axis=1)
            hit = (sigma * sample).sum(axis=(0, 2))
            diff = 2 * np.abs(hit - post*bias).sum()
            assert diff <= 1/sqrt(copies) + 1e-12
            law = sigma.reshape((3, 4) + (2,)*copies) / sigma.sum()
            axes = tuple(range(2, 2+copies))
            tc = product_kl_given_i(law, axes)
            assert tc >= -1e-10
            directed = sum(cmi(law, (1,), (j,), (0,)) for j in axes)
            assert directed <= entropy(law, 0, 1)-entropy(law, 0)+tc+1e-10
            p_jy = np.array([post-hit, hit]).T / sigma.sum()
            mi = cmi(p_jy, (0,), (1,))
            separate = sum(cmi(law, (1,), (j,)) for j in axes)
            assert copies * mi <= separate + 1e-10
            assert separate <= sum(cmi(law, (0,), (j,)) for j in axes) + entropy(law, 1) + tc + 1e-10
            count += 1
    return count


def check_positive_insertions():
    count = 0
    for s in (2, 3, 4):
        ext = 3
        # The full slice has a common environment and two separated windows.
        # Local half-kernels depend on both the entering and the cut environment.
        for _ in range(8):
            mats = []
            for i in range(2):
                loc = rng.random((ext, ext, s, s))
                loc = loc + loc.transpose(1, 0, 3, 2)
                mats.append(loc)
            weight = rng.random((ext, ext))
            weight = (weight + weight.T)/2
            t = np.block([[weight[i, j] * np.kron(mats[0][i, j], mats[1][i, j])
                           for j in range(ext)] for i in range(ext)])
            t /= np.linalg.norm(t, 2)
            fac = weight[0, 0] * np.kron(mats[0][0, 0], mats[1][0, 0])[0, 0] / t[0, 0]
            weight /= fac
            d = np.sqrt(np.diag(np.linalg.matrix_power(t, 4)))
            z = np.trace(np.linalg.matrix_power(t, 6))
            for signed in (False, True):
                ps = []
                for j in range(ext):
                    if signed:
                        g = rng.normal(size=(s, max(1, s-1)))
                        u = np.linalg.qr(g)[0]
                        p = u @ u.T
                    else:
                        groups = np.arange(s) % 2
                        p = np.zeros((s, s))
                        for c in np.unique(groups):
                            a = (groups == c) * rng.random(s)
                            p += np.outer(a, a) / np.dot(a, a)
                    ps.append(p)
                peak = max(np.linalg.norm(abs(p), 2) for p in ps)
                b, c = 0., 0.
                op = np.zeros_like(t)
                single = np.zeros_like(t)
                for z0 in range(ext):
                    cut = slice(z0*s*s, (z0+1)*s*s)
                    op[cut, cut] = np.kron(abs(ps[z0]), abs(ps[z0]))
                    single[cut, cut] = np.kron(ps[z0], np.eye(s))
                for i, cut, j in product(range(ext), repeat=3):
                    left, right = d[i*s*s:(i+1)*s*s], d[j*s*s:(j+1)*s*s]
                    prod = []
                    upper = []
                    for loc in mats:
                        a, b0 = loc[i, cut], loc[cut, j]
                        prod.append(abs(a @ ps[cut] @ b0))
                        upper.append(a @ abs(ps[cut]) @ b0)
                    coeff = weight[i, cut] * weight[cut, j] / z
                    b += coeff * (left @ np.kron(*prod) @ right)
                    c += coeff * (left @ np.kron(*upper) @ right)
                close(c, d @ t @ op @ t @ d / z)
                assert b <= c + 1e-10
                assert c <= peak**2 * np.dot(d, d)/z + 1e-10
                if not signed:
                    close(b, c)
                    assert np.trace(single @ np.linalg.matrix_power(t, 6))/z <= 1 + 1e-10
                count += 1
    return count


def _bits(keys, fields):
    return sum((fields[key] << i) for i, key in enumerate(keys))


def check_bent_cuts():
    # Every assignment to the non-wall links of a 2 by 4 plaquette graph.
    nx, nt = 2, 4
    active = ([("x", i, j) for i in range(nx) for j in range(nt+1)] +
              [("t", i, j) for i in range(1, nx) for j in range(nt)])
    shape = 2**len(active)
    all_ids = np.arange(shape)
    fixed = [("t", i, j) for i in (0, nx) for j in range(nt)]
    cells = {(i, j): [("x", i, j), ("t", i+1, j), ("x", i, j+1), ("t", i, j)]
             for i in range(nx) for j in range(nt)}

    def path(heights):
        a, b = heights
        return ([("x", 0, a)] + [("t", 1, j) for j in range(min(a, b), max(a, b))]
                + [("x", 1, b)])

    count = 0
    for _ in range(9):
        fields = {key: (all_ids >> i) & 1 for i, key in enumerate(active)}
        fields.update({key: rng.integers(2) for key in fixed})
        weights = {cell: 1 + rng.uniform(.75, .998) *
                   (1 - 2*(sum(fields[link] for link in links) % 2))
                   for cell, links in cells.items()}
        h0, h1 = (0, 0), (nt, nt)

        def submatrix(lo, hi):
            edges0, edges1 = path(lo), path(hi)
            if lo == hi:
                return np.eye(2**len(edges0))
            area = [c for c in cells if lo[c[0]] <= c[1] < hi[c[0]]]
            covered = set(e for c in area for e in cells[c])
            multiplicity = 2**len(set(active) - covered)
            mass = np.prod([weights[c] for c in area], axis=0) / multiplicity
            a = np.zeros((2**len(edges0), 2**len(edges1)))
            np.add.at(a, (_bits(edges0, fields), _bits(edges1, fields)), mass)
            return a

        k_full = submatrix(h0, h1)
        plans = [((1, 2), (3, 3)), ((2, 1), (3, 3)), ((1, 1), (2, 3)),
                 ((1, 1), (3, 2)), (h0, (2, 1)), ((2, 3), h1),
                 ((1, 1), (2, 2)), (h0, h1)]
        for lo, hi in plans:
            a, h, b = submatrix(h0, lo), submatrix(lo, hi), submatrix(hi, h1)
            close(k_full, a @ h @ b)
            exact = np.zeros((4, h.shape[0], h.shape[1], 4))
            indices = tuple(_bits(path(level), fields) for level in (h0, lo, hi, h1))
            np.add.at(exact, indices, np.prod(list(weights.values()), axis=0))
            close(exact, np.einsum("ai,ij,jb->aijb", a, h, b))
            for d in (1, 2, 3):
                anchors = rng.choice(len(h), d, replace=False)
                logs = np.log(h[:, None, :]) - np.log(h[None, anchors, :])
                dist = np.ptp(logs, axis=2)
                chosen = np.argmin(dist, axis=1)
                reps = anchors[chosen]
                scale = (h/h[reps]).min(axis=1)
                minor = scale[:, None] * h[reps]
                assert np.linalg.matrix_rank(minor, tol=1e-9) <= d
                assert (minor <= h + 1e-11).all()
                close(np.min(minor/h, axis=1), np.exp(-dist.min(axis=1)))
                altered = a @ minor @ b
                assert np.linalg.matrix_rank(altered, tol=1e-9) <= d
                close(altered/k_full, np.einsum("aijb,ij->ab", exact, minor/h) / k_full)
                threshold = rng.uniform(.05, .98)
                posterior = np.einsum("aijb,ij->ab", exact,
                                      minor/h >= threshold) / k_full
                assert np.all(threshold*posterior <= altered/k_full + 1e-10)
                count += 1
    return count, shape


def check_two_way_gauge():
    # Periodic x and open t. Full edge records on a proper x arc.
    nx, nt = 3, 2
    keys = ([("x", i, t) for t in range(nt+1) for i in range(nx)] +
            [("t", i, t) for t in range(nt) for i in range(nx)])
    size = 2**len(keys)
    ids = np.arange(size)
    links = {k: (ids >> j) & 1 for j, k in enumerate(keys)}
    rows = [_bits([("x", 0, t), ("x", 1, t)], links) for t in range(3)]
    cols = [_bits([("t", i, 0), ("t", i, 1)], links) for i in range(3)]
    signs = []
    for t, i in product(range(nt), range(nx)):
        parity = (links[("x", i, t)] ^ links[("t", (i+1) % nx, t)]
                  ^ links[("x", i, t+1)] ^ links[("t", i, t)])
        signs.append(1 - 2*parity)
    tests = []
    for theta in (.94, .99, .999, .9999):
        prob = np.prod(1 + theta*np.array(signs), axis=0)
        prob /= prob.sum()
        for r, walls in ((rows, cols), (cols, rows)):
            bare = np.zeros((4, 4, 4))
            np.add.at(bare, tuple(r), prob)
            close(bare, np.full_like(bare, 1/64.))
            w = walls[0] + 4*walls[2]
            table = np.zeros((4, 4, 4, 16))
            np.add.at(table, (*r, w), prob)
            bound = cmi(table, (1,), (0, 2), (3,))
            endpoint = cmi(table, (0,), (2,), (3,))
            err = (1-theta**4)/2
            close(endpoint, log(2) + err*log(err)+(1-err)*log(1-err))
            assert endpoint <= bound + 1e-10 and endpoint > 0.2
            tests.append((bound, endpoint))
    return size, len(tests), tests[-1]


def quat(v, w):
    v, w = np.asarray(v), np.asarray(w)
    return np.r_[v[0]*w[0]-np.dot(v[1:], w[1:]),
                 v[0]*w[1:]+w[0]*v[1:]+np.cross(v[1:], w[1:])]


def inv(v):
    return np.asarray(v)*[1., -1., -1., -1.]


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def chain(xs):
    out = np.array([1., 0., 0., 0.])
    for x in xs:
        out = quat(out, x)
    return out


def check_quaternions():
    # Fixed-group geometry only. These draws are not heat-bath samples.
    count = 0
    e = np.array([1., 0., 0., 0.])
    for beta in (.1, 1., 4., 16., 160.):
        sphere = unit(rng.normal(size=(30, 4)))
        plaquette = np.exp(beta*(sphere @ sphere.T - 1))
        assert np.linalg.eigvalsh(plaquette)[0] >= -1e-10
    for r in np.geomspace(.001, .5, 80):
        angle = 2*asin(r/2)
        vol = (angle-sin(angle)*cos(angle))/pi
        assert .10*r**3 <= vol <= .30*r**3
    nx, nt = 4, 5
    for _ in range(6):
        h = unit(rng.normal(size=(nx+1, nt+1, 4)))
        u = np.empty((nx, nt+1, 4))
        u[:, 0] = unit(rng.normal(size=(nx, 4)))
        for i, j in product(range(nx), range(nt)):
            delta = unit(e+.002*rng.normal(size=4))
            u[i, j+1] = quat(delta, u[i, j])
        ux, ut = {}, {}
        for i, j in product(range(nx), range(nt+1)):
            ux[i, j] = chain([h[i, j], u[i, j], inv(h[i+1, j])])
        for i, j in product(range(nx+1), range(nt)):
            ut[i, j] = quat(h[i, j], inv(h[i, j+1]))

        def boundary(a, b, c, d):
            return chain([ux[i, c] for i in range(a, b)] +
                         [ut[b, j] for j in range(c, d)] +
                         [inv(ux[i, d]) for i in reversed(range(a, b))] +
                         [inv(ut[a, j]) for j in reversed(range(c, d))])
        faces = {(i, j): np.linalg.norm(boundary(i, i+1, j, j+1)-e)
                 for i, j in product(range(nx), range(nt))}
        for a, b, c, d in product(range(nx), range(1, nx+1), range(nt), range(1, nt+1)):
            if a >= b or c >= d:
                continue
            hol = boundary(a, b, c, d)
            assert np.linalg.norm(hol-e) <= sum(faces[i, j] for i in range(a, b)
                                                  for j in range(c, d)) + 1e-11
            center_blind = min(np.dot(hol-e, hol-e), np.dot(hol+e, hol+e))
            close(center_blind, 2*(1-abs(hol[0])))
            bare = chain([u[i, c] for i in range(a, b)]
                         + [inv(u[i, d]) for i in reversed(range(a, b))])
            close(hol, chain([h[a, c], bare, inv(h[a, c])]))
            count += 1
    return count



def check_conditional_spectra():
    n = 0
    for a, b in [(5, 6), (17, 23), (31, 28), (64, 42)]:
        for _ in range(9):
            score = rng.normal(size=(a, b))*3.
            score[np.arange(min(a, b)), np.arange(min(a, b))] += 8.
            p = np.exp(score)
            p /= p.sum()
            prod = np.outer(p.sum(1), p.sum(0))
            info = np.log(p/prod)
            close(np.linalg.norm(p/np.sqrt(prod), 2), 1.)
            u = np.sqrt(p)
            sing = np.linalg.svd(u, compute_uv=False)
            close(np.dot(sing, sing), 1.)
            for threshold in (.1, .7, 1., 2., 3., 4., 6.):
                low = info < threshold
                hi = np.where(low, 0, u)
                err = p[low].sum()
                cap = np.exp(-threshold/2)
                assert np.linalg.norm(hi, 2) <= cap + 1e-10
                for d in (1, 2, 4, 5):
                    assert np.linalg.norm(sing[:d]) <= sqrt(d)*cap + sqrt(err) + 1e-10
                    n += 1
    return n


def check_information_density():
    # Variables I, a, Wa, M, Wm, b, Wb, G. The same table checks
    # the three-group chain and the two complementary wall-hole identities.
    n = 0
    shape = (3, 2, 2, 2, 2, 2, 2, 2)
    for _ in range(30):
        p = np.exp(3*rng.normal(size=shape))
        p /= p.sum()

        def lp(axes):
            omit = tuple(i for i in range(len(shape)) if i not in axes)
            return np.log(p.sum(axis=omit, keepdims=True))

        def info(a, b, z=()):
            return lp(a+b+z) + lp(z) - lp(a+z) - lp(b+z)

        u, m, ends, rem, hole = (0,), (3,), (1, 5), (2, 4, 6), (7,)
        wall = rem + hole
        x, y, z = (1, 2), (3, 4), (5, 6)
        full = tuple(range(1, 8))
        all_visible = x+y+z
        chain = lp(all_visible)-lp(x)-lp(y)-lp(z)
        given = lp(u+all_visible)+2*lp(u)-lp(u+x)-lp(u+y)-lp(u+z)
        # Broadcast across the held-out coordinates before comparing.
        close(np.broadcast_to(chain, shape), given-info(u, all_visible)
              +3*info(u, full)-sum(info(u, full, g) for g in (x, y, z)))
        cost = info(x, z)+info(y, x+z)
        close(chain, cost)
        cost = info(x, z) + info((4,), (2, 6)) + info(m, (2, 6), (4,)) \
               + info((4,), ends, (2, 6)) + info(m, ends, rem)
        close(chain, cost)
        for i, j in ((m, ends), (ends, m)):
            close(info(i, hole, j+rem),
                  info(i, j, wall)-info(i, j, rem)+info(i, hole, rem))
            n += 1
    return n


def check_signed_square_blocks():
    count = 0
    for d, q in product(range(1, 10), (4, 9, 16)):
        nl, nr = 31, 37
        for _ in range(4):
            z = rng.normal(size=(nl, d)) @ rng.normal(size=(d, nr))
            i, j = rng.integers(q, size=nl), rng.integers(q, size=nr)
            h = mass_by_block(z*z, i, j, q)
            tr = np.linalg.svd(z, compute_uv=False).sum()
            assert np.sqrt(h).sum() <= tr+1e-9
            assert tr <= sqrt(d)*np.linalg.norm(z)+1e-9
            count += 1
    return count



def check_mixed_tables():
    # Cell j uses horizontal or vertical endpoint/middle bits.
    # Both orientations are present in one sample. R includes a rare
    # correlated component, so the comparison uses a single whole-table TV.
    n, m = 3, 8
    indices = np.indices((m,)*n)
    count = 0
    for _ in range(12):
        factors = rng.random((n, m)) + .01
        factors /= factors.sum(axis=1, keepdims=True)
        q = np.prod([factors[j][indices[j]] for j in range(n)], axis=0)
        other = np.exp(rng.normal(size=q.shape)*4.)
        other /= other.sum()
        r = .98*q+.02*other
        tv = np.abs(r-q).sum()/2
        for b in (2., 5., 8.):
            badp, badm = np.zeros_like(r, dtype=bool), np.zeros_like(r, dtype=bool)
            for orient in product(range(2), repeat=n):
                left = [((indices[j] >> orient[j]) & 1) for j in range(n)]
                right = [((indices[j] >> (1-orient[j])) & 1) for j in range(n)]
                wall = [((indices[j] >> 2) & 1) for j in range(n)]

                def logm(p, coords):
                    num = sum(val << idx for idx, val in enumerate(coords))
                    outs = np.bincount(num.ravel(), weights=p.ravel(), minlength=2**len(coords))
                    return np.log(outs[num])

                def parts(p, a, e, w):
                    return np.stack([logm(p, c) for c in (a+e+w, w, a+w, e+w)])

                def loginfo(blocks):
                    return blocks[0]+blocks[1]-blocks[2]-blocks[3]

                f, g = parts(q, left, right, wall), parts(r, left, right, wall)
                joint = loginfo(f)
                local = sum(loginfo(parts(q, [left[j]], [right[j]], [wall[j]]))
                            for j in range(n))
                close(local, joint)
                badp |= np.max(g-f, axis=0) > b
                badm |= np.min(g-f, axis=0) < -b
                ok = ~(badp | badm)
                assert np.max(np.abs(loginfo(g)[ok]-joint[ok])) <= 4*b + 1e-11
                count += 1
            assert q[badp].sum() <= 4 * 2**n * np.exp(-b) + 1e-12
            assert r[badm].sum() <= 4 * 2**n * np.exp(-b) + 1e-12
            assert r[badp | badm].sum() <= tv + 8 * 2**n * np.exp(-b) + 1e-12
    return count


def check_one_hole():
    """DF34 for a random signed operator and a discrete Haar path product."""
    rnd = np.random.default_rng(7741)
    count = 0
    for q in (7, 13, 29, 53):
        # Multiplicity two on the input path, three on the output path.
        x, y = np.arange(2*q)[:, None] % q, np.arange(3*q)[None, :] % q
        for d in (1, 2, 4):
            for _ in range(12):
                shift = int(rnd.integers(q))
                hit = (x + shift - y) % q == 0
                pa = rnd.uniform(0.2, 1, 2*q).reshape(2, q)
                pa = (pa / pa.sum(axis=0) / q).reshape(-1, 1)
                noise = rnd.uniform(0.0001, 0.07)
                s = rnd.uniform(0.3, 1.0, size=(2*q, 3*q))
                t = s * hit
                p = pa * ((1-noise)*t/t.sum(axis=1, keepdims=True)
                          + noise*s/s.sum(axis=1, keepdims=True))
                close((pa*hit).sum(axis=0), 1/q)
                a = rnd.normal(size=(2*q, d)) @ rnd.normal(size=(d, 3*q))
                a /= np.abs(a).sum()
                tau = rnd.uniform(0.0, 0.03)
                perturb = np.exp(rnd.uniform(-tau, tau, size=p.shape))
                ratio = np.abs(a) / (p*perturb)
                l1 = (p*ratio).sum()
                for threshold in (0.02, 0.1, 0.5, 1.0, 2.0):
                    success = p[hit & (ratio>threshold)].sum()
                    bound = np.exp(tau) * np.sqrt(d*l1/(threshold*q))
                    assert success <= bound + 1e-12
                    # DF29k with a new signed kernel and random marginals.
                    m = rnd.normal(size=(2*q, d)) @ rnd.normal(size=(d, 3*q))
                    law = rnd.uniform(0.1, 2.0, size=p.shape) * p
                    law /= law.sum()
                    prod = (law.sum(axis=1, keepdims=True)
                            * law.sum(axis=0, keepdims=True))
                    cutoff = rnd.uniform(0.1, 1.25) * q
                    # Randomize amplitude to test the useful range as well.
                    m *= np.exp(rnd.uniform(-3, 3))/np.abs(m).sum()
                    high = (law >= cutoff*prod) & (np.abs(m) > threshold*law)
                    score = np.sqrt(d*np.abs(m).sum()/(threshold*cutoff))
                    assert law[high].sum() <= score + 1e-12
                    count += 1
    return count

if __name__ == "__main__":
    print("signed block tails", check_rank())
    print("two-hole weighted inequalities", check_two_holes())
    print("posterior selection and entropy tables", check_posterior_selection())
    print("cut-operator estimates", check_positive_insertions())
    print("bent and straight insertions, assignments per wall", check_bent_cuts())
    size, runs, info = check_two_way_gauge()
    print("Z2 cylinder assignments, oriented tests", size, runs)
    print("largest coupling conditional information (middle, endpoints)", *info)
    print("SU(2) rectangle transports", check_quaternions())
    print("conditional squared singular value bounds", check_conditional_spectra())
    print("conditional information identities", check_information_density())
    print("signed square-root blocks", check_signed_square_blocks())
    print("mixed orientation/threshold tables", check_mixed_tables())
    print("one-hole Haar and signed density estimates, each", check_one_hole())
    print("DF finite checks passed")
