"""Finite checks for JL1--23. No network, sampling chain, or file output."""
from __future__ import annotations

from collections import Counter
from itertools import combinations, product
from math import comb, exp, log, sqrt
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(20261215128)
counts = Counter()
TOL = 3e-9


def close(x, y, eps=TOL):
    np.testing.assert_allclose(x, y, rtol=eps, atol=eps)


def upper(x, y):
    assert x <= y + TOL * (1 + abs(y)), (x, y)


def normalize(a):
    assert a.min() >= 0 and a.sum() > 0
    return a / a.sum()


def sqroot_normalized(table):
    """Matrix of conditional expectation, not the entrywise sqrt coupling."""
    r, c = table.sum(axis=1), table.sum(axis=0)
    t = table[np.ix_(r > 0, c > 0)]
    return t / np.sqrt(np.outer(r[r > 0], c[c > 0]))


def spectrum(table):
    if not table.size or table.sum() == 0:
        return np.empty(0)
    s = np.linalg.svd(sqroot_normalized(table), compute_uv=False)
    close(s[0], 1)
    return s


def rank(table, threshold):
    return int(np.count_nonzero(spectrum(table) > threshold))


def lump(table, labels_a, labels_b, number):
    out = np.zeros((number, number))
    np.add.at(out, (labels_a[:, None], labels_b[None, :]), table)
    return out


def topmass(p, n):
    return np.sort(p, axis=-1)[..., ::-1][..., :n].sum()


def check_lists():
    for rep in range(480):
        na, nb, nj = rng.integers([3, 3, 2], [26, 23, 13])
        la, lb = rng.integers(nj, size=na), rng.integers(nj, size=nb)
        p = rng.lognormal(0, 2, size=(na, nb))
        if rep % 3:
            p *= 1 + (10 ** (rep % 7)) * (la[:, None] == lb[None, :])
        if rep % 4 == 1:
            p[0] = 0
            p[:, -1] = 0
        p = normalize(p)
        v = lump(p, la, lb, nj)
        p0, p1, w = v.sum(1), v.sum(0), np.diag(v)
        ss = spectrum(p)
        ss_lump = spectrum(v)
        assert np.all(ss_lump <= ss[:len(ss_lump)] + TOL)
        for cut in (.02, .35, .8, .995, 1 - 1e-5):
            gamma = 1 - cut
            d = np.count_nonzero(ss > cut)
            m = int(rng.integers(1, nj + 1))
            upper(w.sum() - topmass(w, m), cut + d / m)
            upper(w.sum(), cut + gamma * topmass(.5 * (p0+p1), d))
            upper(1 - topmass(p0, d), (1 + 1/gamma) * (1 - w.sum()))
            counts["JL1_2"] += 1


def check_open_kernels():
    """A 6-column positive spin transfer with nonconstant complement diagonal."""
    states = np.array(list(product((-1, 1), repeat=6)), dtype=float)
    n = len(states)
    seen = [0, 1, 2, 3]
    hidden = [4, 5]
    for rep in range(10):
        j = rng.normal(.2, .4, size=6)
        h = rng.uniform(.15, 1.35, size=6)
        field = rng.normal(0, .2, size=6)
        spatial = (states * np.roll(states, -1, axis=1)) @ j + states @ field
        e = np.exp(.5 * spatial)
        S = np.outer(e, e) * np.exp((states * h) @ states.T) / n
        scale = np.linalg.eigvalsh(S)[-1] / 1.3
        S /= scale
        assert np.linalg.eigvalsh(S)[0] > 0
        p = 4 if rep % 2 else 5
        C = np.linalg.matrix_power(S, p - 1)
        D = C.diagonal()
        assert np.ptp(D) > 1e-9
        z = np.trace(S @ C)
        rho = S * C / z
        Op = S * np.sqrt(np.outer(D, D)) / z
        close(rho.sum(), 1)
        upper((rho - Op).max(), 0)
        upper(Op.sum(), 1.3 * D.sum() / z)
        # Left and right factors of JL4. Remove the visible arc potentials.
        visible = (states[:, :3] * states[:, 1:4]) @ j[:3] + states[:, :4] @ field[:4]
        outer_vis = np.exp(.5*(visible[:, None]+visible[None, :])
                            + (states[:, seen]*h[seen]) @ states[:, seen].T)
        actual = Op / np.sqrt(np.outer(D, D)) / outer_vis
        # This expression uses only the two side walls (x=0,3) and activity (4,5).
        path = states[:, [3, 4, 5, 0]]
        inner = (path[:, :-1]*path[:, 1:]) @ j[3:] + states[:, hidden] @ field[hidden]
        test = np.exp(.5*(inner[:, None]+inner[None, :])
                      + (states[:, hidden] * h[hidden]) @ states[:, hidden].T)
        close(actual*n*z*scale, test)
        for a in range(16):
            for b in range(16):
                block = np.s_[4*a:4*a+4, 4*b:4*b+4]
                close(normalize(Op[block]),
                      normalize((test * np.sqrt(np.outer(D, D)))[block]))
                counts["JL3_4"] += 1
        labels = rng.integers(4, size=n)
        light = rng.random(4) > .3
        light[0] = True
        rj, oj = lump(rho, labels, labels, 4), lump(Op, labels, labels, 4)
        mass = np.bincount(labels, weights=D/D.sum(), minlength=4)
        eig = np.linalg.eigvalsh(S)
        upper(oj.diagonal()[light].sum(), D.sum()/z * (
              1 + mass[light].max()*np.maximum(eig-1, 0).sum()))
        for B in (2, 3):
            errors = []
            for word in product(range(B), repeat=4):
                a = np.array(word)
                keep = (a[:, None] == a[None, :]) & np.outer(light, light)
                errors.append(np.abs(oj * keep - rj).sum())
                counts["JL8_hash"] += 1
            # rho <= O, so the lumped L1 error equals the error on all paths.
            upper(np.mean(errors), 1 + oj.diagonal()[light].sum()
                  - 2*rj.diagonal()[light].sum() + Op.sum()/B)
        counts["JL8_transfer"] += 1


def check_hash_and_selection():
    """Enumerate every hash. Left and right cells have unrelated sizes."""
    for rep in range(36):
        nf, na, nb, nl = 3, 9, 11, 4
        labels_a = rng.integers(nl, size=(nf, na))
        labels_b = rng.integers(nl, size=(nf, nb))
        labels_a[:, :nl] = labels_b[:, :nl] = np.arange(nl)
        same = labels_a[:, :, None] == labels_b[:, None, :]
        op = rng.lognormal(0, .8, size=(nf, na, nb))
        op *= (1 + 10 ** (rep % 6) * same)
        op = normalize(op)
        eta = op * rng.uniform(.3, 1, size=op.shape) * np.where(same, 1, .0001)
        ef = eta.sum((1, 2))
        err = eta[~same].sum()
        post = np.array([np.bincount(labels_a[i], weights=eta[i].sum(1),
                                     minlength=nl) for i in range(nf)])
        B = 2 + rep % 2
        M = 3 + rep % 2
        gamma = (.005, .15, .5)[rep % 3]
        d = 1 + rep % 2
        threshold, m = .2, 3
        bad0 = sum(ef[i] for i in range(nf) if rank(op[i], threshold) <= d)
        upper(bad0, err + topmass(post, m) + op.sum()*(threshold+d/m))
        lost = []
        collisions = []
        errors = []
        bad_uniform = []
        for word in product(range(B), repeat=nl):
            h = np.array(word)
            realized = 0.
            independent = 0.
            l1 = 0.
            off = 0.
            for i in range(nf):
                a, b = h[labels_a[i]], h[labels_b[i]]
                real_hash_mass = np.bincount(a, weights=eta[i].sum(1), minlength=B)
                l1 += np.abs(real_hash_mass - ef[i]/B).sum()
                off += op[i][(a[:, None] == b[None, :]) & ~same[i]].sum()
                for y in range(B):
                    t = op[i][np.ix_(a == y, b == y)]
                    if rank(t, 1-gamma) <= d:
                        realized += real_hash_mass[y]
                        independent += ef[i]/B
            upper(realized, err+topmass(post, B*d)+(1+1/gamma)*off)
            upper(abs(realized-independent), l1/2)
            lost.append(realized)
            errors.append(l1)
            collisions.append(off)
            bad_uniform.append(independent)
            counts["JL11_13_tables"] += 1
        close(np.mean(collisions), op[~same].sum()/B)
        upper(np.mean(errors), 2*topmass(post, M)+sqrt(B/M))
        upper(np.mean(bad_uniform), err + topmass(post, B*d) + 2*topmass(post, M)
              + sqrt(B/M) + (1+1/gamma)*op.sum()/B)
        counts["JL11_13_laws"] += 1


def check_rank_one_leak():
    """Spectrum on a bucket for S_v=I+(exp(cv)-1)P_const, with true closure."""
    for n, B, c, v in product((24, 48, 96), (1, 2, 3, 4, 6), (.13, .7), (.5, 2, 4)):
        a = exp(c*v) - 1
        S = np.eye(n) + a/n
        C = np.eye(n) + (exp(c*4)-1)/n
        rho = normalize(S*C)
        op = S * C[0, 0] / np.trace(S@C)
        upper((rho-op).max(), 0)
        labels = np.arange(n) % B
        keep = labels[:, None] == labels[None, :]
        accepted = op * keep
        block = op[np.ix_(labels == 0, labels == 0)]
        s = spectrum(block)
        close(s[1:], 1/(1+a/B))
        close(spectrum(accepted)[:B], 1)
        close(spectrum(accepted)[B:], 1/(1+a/B))
        close(accepted.sum(), C[0, 0]*(n+a*n/B)/np.trace(S@C))
        counts["single_pass_buckets"] += 1


def entropy(p):
    a = np.asarray(p).ravel()
    a = a[a > 0]
    return float(-a @ np.log(a))


def check_orthogonal_walls():
    # Tensor product of the two independent half boxes, with an arbitrary
    # function of both early endpoint reports and both late reports.
    for rep in range(220):
        n, r = int(rng.integers(2, 8)), int(rng.integers(2, 9))
        t = rng.random((n, n)) + np.eye(n)*10**(rep % 6)
        t = normalize(t)
        tt = np.kron(t, t)
        sf = spectrum(t)
        st = spectrum(tt)
        close(st, np.sort(np.outer(sf, sf).ravel())[::-1])
        la = rng.integers(r, size=n*n)
        lb = la.copy()
        if rep % 3 == 1:
            rng.shuffle(lb)
        uv = lump(tt, la, lb, r)
        mismatch = 1-np.trace(uv)
        pu = uv.sum(axis=1)
        for gamma in (.002, .17, .87):
            d = np.count_nonzero(sf > 1-gamma)
            assert np.count_nonzero(st > 1-gamma) <= d*d
            upper(1-topmass(pu, d*d), (1+1/gamma)*mismatch)
            counts["JL16"] += 1
    # V has four values. W_j are iid given V, but U is a function of all
    # walls. All sums are exact enumerations of finite conditional tables.
    for rep in range(36):
        k = 4
        nw = 4
        nu = 7
        pv = normalize(rng.random(4))
        W = rng.random((4, nw))
        W /= W.sum(1, keepdims=True)
        def phi(v, word):
            return (v + sum((2*i+1)*j for i, j in enumerate(word))) % nu
        assignment = rng.integers(nu, size=nw)
        joint = np.zeros((nu, 4, nw, nw, nw, nw))
        for v, w in product(range(4), product(range(nw), repeat=k)):
            joint[(phi(v, w), v)+w] = pv[v] * W[v, list(w)].prod()
        law = joint.sum((2, 3, 4, 5))
        close(law.sum(), 1)
        post = law / pv[None, :]
        # Chain rule, without assuming independence conditional on (U,V).
        hu_v = entropy(law) - entropy(pv)
        cost = 0.
        for j in range(k):
            p = joint.sum(tuple(2+l for l in range(k) if j != l))
            cost += entropy(law)+entropy(p.sum(0))-entropy(pv)-entropy(p)
        upper(cost, hu_v)
        for m, s in product((1, 3, 5), (2, 4)):
            ans = 0.
            bessel = 0.
            hot_p = topmass(post.T*pv[:, None], m)
            for v, w in product(range(4), product(range(nw), repeat=k)):
                u = phi(v, w)
                wt = joint[(u, v)+w]
                ans += wt * np.mean(assignment[list(w)] == u)
                q = np.bincount(assignment[list(w)], minlength=nu)/k
                # E<e_U-p(U|V), Ybar-E[Ybar|V]> with the centred mean.
                pred = np.bincount(assignment, weights=W[v], minlength=nu)
                bessel += wt*((q-pred)[u]-post[:, v] @ (q-pred))
            upper(ans, hot_p+s/k+comb(k, s)/m**(s-1))
            upper(bessel, k**(-.5))
            counts["JL17_19"] += 1
        S = sqroot_normalized(law)
        xi = np.sum(S**2)
        # Non-uniform version of the list Cauchy bound.
        for m in (1, 2, 4):
            upper(topmass(law.T, m), sqrt(xi*topmass(law.sum(1), m)))
        counts["JL22_chain"] += 1


def check_cyclic():
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 17):
        # Hold a transverse pair fixed first. This avoids forming n^3 by n^3.
        block = np.zeros((n, n))
        for x, t in product(range(n), repeat=2):
            block[x, t] += n**(-2)
        ss = spectrum(block)
        xi = n*n*np.sum(ss**2)
        X = n**3
        close(xi, n**2)
        close(ss[1:], 0)
        info = 2*log(n) + 2*log(n)-entropy(block)
        close(info, 2*log(n))
        assert int((ss > .99).sum())*n*n == n*n
        # Uniform x winding. The vertical wall data fix the change of frame
        # at both ends. Keep the relative displacement between the two walls.
        for left, right in product(range(n), repeat=2):
            one = np.zeros((n, n))
            half = np.zeros((n, n))
            for x, a in product(range(n), repeat=2):
                b = (x-a) % n
                anew = (a+right-left) % n
                bnew = (b+left-right) % n
                xnew = (anew + bnew) % n
                assert xnew == x
                one[x, xnew] += n**(-2)
                half[a, anew] += n**(-2)
            close(spectrum(one), 1)
            close(spectrum(half), 1)
            D1, D2 = rank(one, .999), rank(half, .999)
            close(D1/n, 1)
            close(D1*xi/X, 1)
            close(log(D1)+info, log(X))
            upper(log(X), 2*log(D2)+info)
            counts["JL22_23_cyclic"] += 1


def hmul(q, p):
    a = q[..., :1]*p[..., :1] - np.sum(q[..., 1:]*p[..., 1:], axis=-1, keepdims=True)
    b = q[..., :1]*p[..., 1:] + p[..., :1]*q[..., 1:] + np.cross(q[..., 1:], p[..., 1:])
    return np.concatenate((a, b), axis=-1)


def inv(q):
    return q * np.array([1., -1., -1., -1.])


def su2(shape):
    q = rng.normal(size=tuple(shape)+(4,))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def shifted(field, i, steps):
    return np.roll(field, -steps, axis=i)


def path(field, steps):
    # Directions are one-based signed integers.
    s = np.zeros(3, dtype=int)
    q = np.zeros(field.shape[:-2]+(4,))
    q[..., 0] = 1
    for j in steps:
        k = abs(j)-1
        if j < 0:
            s[k] -= 1
        u = np.roll(field[..., k, :], -s, axis=(0, 1, 2))
        q = hmul(q, inv(u) if j < 0 else u)
        if j > 0:
            s[k] += 1
    return q


def loop_reports(field):
    # At each positively oriented edge there are four incident plaquettes.
    # Each quotient of two plaquettes cancels that edge.
    squares, hexagons = [], []
    for j in (1, 2, 3):
        neigh = [k for k in (1, -1, 2, -2, 3, -3) if abs(k) != j]
        q = [path(field, (j, k, -j, -k)) for k in neigh]
        squares.extend(g[..., 0] for k, g in zip(neigh, q) if k > j)
        for a, b in combinations(range(4), 2):
            u, v = neigh[a], neigh[b]
            value = np.sum(q[a] * q[b], axis=-1)
            direct = path(field, (u, -j, -u, v, j, -v))[..., 0]
            # The direct six-link loop starts one step beyond the common origin.
            close(value, shifted(direct, j-1, 1))
            hexagons.append(value)
    return np.array(squares), np.array(hexagons)


def winding(field):
    n = field.shape[0]
    return np.array([path(field, (k,)*n)[0, 0, 0, 0] for k in (1, 2, 3)])


def check_su2():
    n = 5
    for _ in range(5):
        field = su2((n, n, n, 3))
        g = su2((n, n, n))
        rotated = np.empty_like(field)
        for k in range(3):
            rotated[..., k, :] = hmul(hmul(g, field[..., k, :]), inv(shifted(g, k, 1)))
        p4, p6 = loop_reports(field)
        assert p4.size == 3*n**3 and p6.size == 18*n**3
        w = winding(field)
        assert np.all(np.abs(w) > 1e-8)
        labels = set()
        for twist in product((-1, 1), repeat=3):
            u = rotated.copy()
            for k, eps in enumerate(twist):
                layer = [slice(None)]*3
                layer[k] = int(rng.integers(n))
                u[tuple(layer)+(k, slice(None))] *= eps
            r4, r6 = loop_reports(u)
            close(r4, p4)
            close(r6, p6)
            read = winding(u)
            close(read, w*twist)
            labels.add(tuple(read > 0))
            counts["SU2_transforms"] += 1
            counts["SU2_loop_comparisons"] += p4.size+p6.size
        assert len(labels) == 8


def check_pinned_transfer():
    """Check the trace bound, the split endpoint inequality and the lost mass."""
    for n, k, B, power in product((16, 32, 64), (4, 6, 10), (4, 8), (0., 1., 4.)):
        a = (n+1)**(1/k) - 1
        v = np.exp(power*rng.normal(size=n))
        v /= np.linalg.norm(v)
        S = np.eye(n) + a*np.outer(v, v)
        A = S-np.eye(n)
        S2 = np.linalg.matrix_power(S, k//2)
        z = np.trace(S2@S2)
        close(z, 2*n)
        z2 = np.trace(S@S)
        p = S2**2/z
        D = p <= 2*S**2/z2
        h = np.arange(n) % B
        rng.shuffle(h)
        omega = 1.
        e = np.zeros_like(S)
        total, opened, drops = 0., 0., 0
        for y in range(B):
            mask = h == y
            idx = np.ix_(mask, mask)
            top = np.linalg.eigvalsh(A[idx])[-1]
            if top > omega/k:
                drops += 1
                continue
            t = S[idx]
            v0 = np.sqrt(np.diag(t))
            e[idx] = np.linalg.matrix_power(t, k//2)**2/z
            total += np.trace(np.linalg.matrix_power(t, k))
            opened += v0 @ np.linalg.matrix_power(t, k-1) @ v0 / n
        upper(drops, k**2/omega**2*np.sum(A*A))
        upper(total, exp(omega)*np.trace(S))
        upper(opened, exp(omega)*np.trace(S)/n)
        upper((e-p).max(), 0)
        close(e.sum()*z, total)
        upper(2*e.sum(), opened)
        symdiff = (p-e)[D].sum()+e[~D].sum()
        close(symdiff, p[D].sum()+e.sum()-2*e[D].sum())
        # Check a direct lower bound for the L1 discrepancy after projection
        # to the first endpoint of the open trajectory.
        row = np.zeros(n)
        for y in range(B):
            mask = h == y
            idx = np.ix_(mask, mask)
            if np.linalg.eigvalsh(A[idx])[-1] <= omega/k:
                t = S[idx]
                v0 = np.sqrt(np.diag(t))
                row[mask] = v0*(np.linalg.matrix_power(t, k-1) @ v0)/n
        close(row.sum(), opened)
        upper(np.abs(row-2*(p*D).sum(1)).sum(), opened-2*e.sum()+2*symdiff)
        counts["JL24_25"] += 1


def check_propagation():
    for rep in range(96):
        n, k = rng.integers([3, 2], [12, 10])
        m = normalize(rng.lognormal(size=n))
        m0 = m.copy()
        total = np.eye(n)
        T = np.eye(n)
        stages = []
        for _ in range(k):
            a = np.eye(n)+10**(-1-rep % 6)*rng.lognormal(size=(n, n))
            a /= a.sum(axis=1, keepdims=True)
            joint = m[:, None]*a
            stages.append(spectrum(joint))
            T = T @ sqroot_normalized(joint)
            total = total @ a
            m = m @ a
        end = m0[:, None]*total
        close(T, sqroot_normalized(end))
        ss, tt = spectrum(end), np.array(stages)
        for d in range(1, n+1):
            if ss[d-1] <= 1e-12:
                continue
            upper(ss[d-1], tt[:, d-1].min())
            upper(np.prod(ss[:d]), np.prod(tt[:, :d]))
            upper((1-tt[:, :d]**2).mean(), -2*np.log(ss[d-1])/k)
            counts["JL26"] += 1


def check_peak_tail():
    """Diagonal plateau and a diffuse, possibly strongly nonuniform, high law."""
    def sing(a):
        return np.linalg.svd(a, compute_uv=False)

    for rep in range(80):
        n = (12, 24, 48, 72)[rep % 4]
        prior = normalize(rng.lognormal(0, .1+rep % 5, size=n))
        a = rng.uniform(.25, 1.75, size=(n, n))
        a = (a+a.T)/2
        high = .5*normalize(a*np.outer(prior, prior))
        plateau = .5*np.eye(n)/n
        law = high+plateau
        margin = law.sum(1)
        w = rng.uniform(0, 1, size=(n, n))
        w = (w+w.T)/2
        w = .5+.49*(w-(w*law).sum())
        close((w*law).sum(), .5)
        delta = (high*w+plateau*(1-w)).sum()
        random_features = rng.normal(size=(n, n+5))
        random_features /= np.linalg.norm(random_features, axis=1, keepdims=True)
        lumped = np.eye(n)[np.arange(n)//8]
        for y, weight in enumerate((1-w, w)):
            h = plateau*weight
            target = h.sum()
            close(2*target, 1-delta if y else delta)
            b = high*weight
            density = b/np.sqrt(np.outer(prior, prior))
            c = np.linalg.norm(density)
            for z, f in enumerate((np.eye(n), lumped, random_features)):
                s = sing(f.T @ (law*weight) @ f)
                small = sing(f.T @ b @ f)
                cap = (4 if z == 1 else .5)/n
                clipped = np.minimum(s, cap).sum()
                for m in (1, 2, 5, n//2):
                    tail = s[m:].sum()
                    residual = c/sqrt(m)
                    upper(small[m:].sum(), residual)
                    upper(tail, target+residual)
                    upper(clipped, target+residual+m*cap)
                    if z != 2:
                        upper(target, tail+2*m*cap+residual)
                        upper(target, clipped+m*cap+residual)
                    exact_clip = min(r*cap+s[r:].sum() for r in range(1+len(s)))
                    close(clipped, exact_clip)
                    counts["JL27_32"] += 1
        for r in (1., n**.6, float(n)):
            A = law > r*np.outer(margin, margin)
            K = r**(1/3)
            H = sqrt(n/r)
            ratio = np.max(high/np.outer(prior, prior))
            upper(high[A].sum(), 2/K+ratio*K*K/r)
            upper(plateau[~A].sum(), .5/H+r*H/n)
            err = high[A].sum()+plateau[~A].sum()
            upper(abs(delta - 2*np.sum((law*(1-w))[A])), 2*err)
            counts["JL33"] += 1


def check_heat_rows():
    """A centre-neutral slow window, normalized heat rows, and a genuine cut.

    The heat is positive, symmetric, and commutes with all eight translations.
    This tests the finite matrix identities, not a Yang--Mills vacuum estimate.
    """
    def trnorm(a):
        return np.linalg.svd(a, compute_uv=False).sum()

    def project_top(mats, m):
        n = len(mats[0])
        dirs = np.hstack([np.linalg.svd(t, full_matrices=False)[0][:, :m] for t in mats])
        u, ss, _ = np.linalg.svd(dirs, full_matrices=False)
        r = u[:, ss > 1e-10]
        return np.eye(n)-r@r.T

    for rep in range(36):
        # Eight translations act on the first component of (g,i).
        n = 8*(3+rep % 6)
        r = n//8
        labels = np.arange(n) % r
        centre = np.array([np.arange(n) ^ (x*r) for x in range(8)]) if r in (4, 8) else None
        # Use the product coordinates also when r is not a power of two.
        perms = np.array([((np.arange(n)//r)^x)*r+labels for x in range(8)])
        if centre is not None:
            assert np.array_equal(centre, perms)
        Pi = np.eye(n)[perms].mean(axis=0)
        close(Pi@Pi, Pi)
        prior = normalize(rng.lognormal(0, 1.6, size=r))
        u = np.sqrt(np.tile(prior, 8)/8)
        diagonal = np.ones(r)
        diagonal[-1] = .2
        S = np.diag(np.tile(diagonal, 8))+.18*np.outer(u, u)
        S2 = S@S
        z = np.trace(S2)
        sigma = np.diag(S2)/z
        v, U = np.linalg.eigh(S)
        bases = U[:, v >= exp(-1)]
        P = bases@bases.T
        K = S/np.sqrt(np.diag(S2))[:, None]
        close(K.T @ (sigma[:, None]*K), S2/z)
        norms = np.linalg.norm(K@Pi, axis=1)
        assert norms.min() >= 1/sqrt(8)-TOL
        F = (K@Pi)/norms[:, None]
        M = S2@Pi
        angle = M/np.sqrt(np.outer(np.diag(M), np.diag(M)))
        close(F@F.T, angle)
        for p in perms:
            close(F[p], F)
            close(angle[p], angle)
            counts["JL34_center"] += 1
        # A half/half peak with an exactly coherent plateau and a high part
        # dominated by a constant times an arbitrary product distribution.
        lo = np.diag(.5*sigma)
        nu = normalize(rng.lognormal(0, 2, size=n))
        factor = rng.uniform(.08, 1.8, size=(n, n))
        hi = .5*normalize((factor+factor.T)*np.outer(nu, nu))
        true = lo+hi
        pi = true.sum(1)
        sh = rng.uniform(0, 1, size=(n, n))
        sh = .5*(sh+sh.T)
        w = .5+.48*(sh-np.sum(true*sh))
        close(np.sum(true*w), .5)
        delta = 2*np.sum(lo*(1-w))
        L2 = np.sqrt(np.sum(hi**2/np.outer(pi, nu)))
        domination = (hi/np.outer(nu, nu)).max()
        upper(L2**2, domination)
        for X in (n, n*13, n*n):
            # Compare the heat-row criterion at a range of finite cutoffs.
            m = X**(2/3)
            R = pi@(angle**2)
            gate = (R[None, :] <= 1/m) & (angle > .5)
            upper(hi[gate].sum(), 2*L2/sqrt(m))
            upper(lo[~gate].sum(), .5*m*8*v[-1]**2/z)
            err = lo[~gate].sum()+hi[gate].sum()
            upper(abs(delta-2*np.sum(gate*true*(1-w))), 2*err)
            counts["JL40_41_gate"] += 1
        for f in (K@P, K@Pi@P, F@P):
            assert np.linalg.norm(f, axis=1).max() <= 1+TOL
            moments = [f.T@(true*w0)@f for w0 in (1-w, w)]
            bg = [f.T@(lo*w0)@f for w0 in (1-w, w)]
            g = f.T@(pi[:, None]*f)
            vals, dirs = np.linalg.eigh(g)
            for m in (1, 2, 5):
                Q = project_top(moments, m)
                q = dirs[:, vals <= 1/m]
                q = q@q.T
                upper(n-np.trace(Q), 2*m)
                upper(n-np.trace(q), m)
                for A, B, w0 in zip(moments, bg, (1-w, w)):
                    b = hi*w0
                    c = np.linalg.norm(b/np.sqrt(np.outer(pi, nu)))
                    upper(trnorm(q@(A-B)@q), c/sqrt(m))
                    # Dimension-uniform Ky Fan bound in JL36.
                    c2 = np.linalg.norm(b/np.sqrt(np.outer(nu, nu)))
                    tm = np.linalg.svd(B, compute_uv=False)[:m].sum()
                    upper(trnorm(Q@(A-B)@Q), 2*tm+3*c2/sqrt(m))
                    counts["JL36_39_compression"] += 1
                T = 2*z*Q@bg[1]@Q
                eig, U0 = np.linalg.eigh(T)
                clipped = (U0*np.clip(eig, 0, 1))@U0.T
                upper(trnorm(T-clipped), trnorm(2*z*Q@(bg[0]+bg[1])@Q-Q))
                counts["JL36_38_clip"] += 1


def check_fractional_overlap():
    for n, d in product((16, 32, 64, 128), (.125, .25, .49, .5, .9)):
        I = np.eye(n)
        P = np.ones((n, n))/n
        neutral = np.kron(np.eye(n//8), np.ones((8, 8))/8)
        x0 = d*I+(1-d)*P
        x1 = (1-d)*I+d*P
        for Q in (I-P, neutral-P):
            close(Q@Q, Q)
            close(Q@x0@Q, d*Q)
            close(Q@x1@Q, (1-d)*Q)
            close(Q@(x0+x1)@Q, Q)
            counts["fractional_overlap"] += 1
        close(np.trace((neutral-P)@x0), d*(n//8-1))


if __name__ == "__main__":
    check_lists()
    check_open_kernels()
    check_hash_and_selection()
    check_rank_one_leak()
    check_orthogonal_walls()
    check_cyclic()
    check_su2()
    check_pinned_transfer()
    check_propagation()
    check_peak_tail()
    check_heat_rows()
    check_fractional_overlap()
    for name, n in sorted(counts.items()):
        print(f"{name:<28} {n:>8}")
    print("PASS  joint128")
