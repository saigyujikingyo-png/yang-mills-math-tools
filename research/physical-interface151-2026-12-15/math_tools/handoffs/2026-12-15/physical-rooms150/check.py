"""Finite checks for RM, run from any directory with python3 -B."""
from itertools import combinations, product
from math import sqrt
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
rng = np.random.default_rng(1500327)


def close(a, b, tol=2.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def kron_all(mats):
    out = np.asarray(mats[0])
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def multiply(mats):
    out = mats[0]
    for m in mats[1:]:
        out = out @ m
    return out



def rank2(rows):
    """Exact rank over F2, columns packed from the low bit."""
    basis = {}
    for x in rows:
        while x:
            top = x.bit_length()
            if top not in basis:
                basis[top] = x
                break
            x ^= basis[top]
    return len(basis)


def topology(room, extra=()):
    # Circle length 32.  Use doubled coordinates below in the tests on midpoints.
    # Endpoints of all cuts are vertices.  A cell belongs iff its open midpoint does.
    a = tuple(range(0, 8 * room, 8))
    old = a[:-1]
    ts = sorted({j % 32 for j in [-3, -2, -1, 1, 2, 3]} | set(extra))
    xs = sorted({(j + d) % 32 for j in old for d in [-2, -1, 1, 2]}
                | {(j + d) % 32 for j in a for d in [-3, 3]}
                | {0, 16} | set(extra))
    axes = [ts] + [xs] * 3
    lengths = [len(x) for x in axes]
    vertex = [[2 * x for x in axis] for axis in axes]
    mid = [[(x + y) % 64 for x, y in zip(axis, axis[1:] + [axis[0] + 32])]
           for axis in axes]

    # Per-axis bit masks for coverage by some spatial coordinate, at each
    # threshold. Keep the two levels distinct: the interior test is strict.
    def distances(v):
        d = [abs((v - 2*j + 32) % 64 - 32) for j in a]
        return sum(1 << (4*k + j) for k, cut in enumerate((1, 4, 6))
                   for j, dv in enumerate(d) if dv <= cut)

    vm, mm = [[distances(x) for x in v[1]] for v in (vertex, mid)]
    old_mask, all_mask = (1 << (room-1)) - 1, (1 << room) - 1

    def probe(t, mask):
        c = t <= 6 and (mask >> 8) == all_mask
        shell = t <= 4 and (mask >> 4) & old_mask == old_mask
        inner = t < 2 and mask & old_mask == old_mask
        return c, shell and not inner

    def memberships(idx, dirs):
        t, i, j, k = idx
        y = (mid if 0 in dirs else vertex)[0][t]
        mask = ((mm if 1 in dirs else vm)[i] | (mm if 2 in dirs else vm)[j]
                | (mm if 3 in dirs else vm)[k])
        return probe(min(y, 64-y), mask)

    def add(i, k):
        pos = list(i)
        pos[k] = (pos[k] + 1) % lengths[k]
        return tuple(pos)

    def cells(d):
        for dirs in combinations(range(4), d):
            xx, yy, zz = [(mm if axis in dirs else vm) for axis in (1, 2, 3)]
            for t, y in enumerate((mid if 0 in dirs else vertex)[0]):
                cut = min(y, 64-y)
                if cut > 6:
                    continue
                for i, xi in enumerate(xx):
                    for j, yj in enumerate(yy):
                        mask = xi | yj
                        for k, zk in enumerate(zz):
                            c, o = probe(cut, mask | zk)
                            if c or o:
                                yield (t, i, j, k), dirs, c

    vertices = {i: c for i, _, c in cells(0)}
    free = {x: j for j, x in enumerate(x for x in vertices if not vertices[x])}
    parent = {v: v for v in vertices}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    edges = {}
    b0 = []
    for i, (k,), c in cells(1):
        j = add(i, k)
        assert i in vertices and j in vertices
        if c:
            assert vertices[i] and vertices[j]
            parent[root(i)] = root(j)
        else:
            edges[i, k] = len(edges)
            b0.append(sum(1 << free[x] for x in (i, j) if x in free))
    b1 = []
    for i, (k, l), c in cells(2):
        if c:
            continue
        row = 0
        square = [(i, k), (i, l), (add(i, k), l), (add(i, l), k)]
        for x, j in square:
            if (x, j) in edges:
                row ^= 1 << edges[x, j]
            else:
                assert memberships(x, (j,))[0]
        test = 0
        for e in square:
            if e in edges:
                test ^= b0[edges[e]]
        assert test == 0
        b1.append(row)
    components = {r: j for j, r in enumerate(set(map(root, vertices)))}
    broad = [(1 << components[root(i)]) ^ (1 << components[root(add(i, k))])
             for i, k in edges]
    if room == 3:
        cuts = []
        for i, (k,), c in cells(1):
            x = axes[k][i[k]]
            y = axes[k][(i[k] + 1) % lengths[k]]
            y += 32 * (y < x)
            # The cut at 24.5 is away from all three spatial gaps.
            hit = k and any(x < t < y for t in (24.5, 56.5))
            if c:
                assert not hit
            else:
                cuts.append((1 << (k-1)) if hit else 0)
        assert rank2([(v << 3) ^ c for v, c in zip(broad, cuts)]) == rank2(broad) + 3
        assert all(not (row & mask).bit_count() % 2 for mask in
                   [sum(1 << j for j, c in enumerate(cuts) if c == h)
                    for h in (1, 2, 4)] for row in b1)
    r0, r1 = rank2(b0), rank2(b1)
    rg = rank2(broad)
    return (len(free), len(edges), len(b1), r0, rg, r1, len(edges) - rg - r1)


def tube_side_betti(d, width):
    # Grid on [0,2] x boundary of [0,width]^d.  Compare d=2 and d=3.
    limits = (2,) + (width,) * d

    def cells(k):
        for axes in combinations(range(d+1), k):
            for x in product(*(range(lim + (i not in axes)) for i, lim in enumerate(limits))):
                if any(j not in axes and x[j] in (0, width) for j in range(1, d+1)):
                    yield x, axes

    def add(x, j):
        return x[:j] + (x[j]+1,) + x[j+1:]

    v = {x: i for i, (x, _) in enumerate(cells(0))}
    e = {(x, k): i for i, (x, (k,)) in enumerate(cells(1))}
    r0 = rank2(((1 << v[x]) ^ (1 << v[add(x, k)]) for x, k in e))
    r1 = rank2(((1 << e[x, k]) ^ (1 << e[x, l]) ^ (1 << e[add(x, k), l])
                 ^ (1 << e[add(x, l), k]) for x, (k, l) in cells(2)))
    return len(e) - r0 - r1


def topology_checks():
    expected = [(4, 26, 60, 4, 4, 22, 0),
                (1940, 7658, 10956, 1940, 1940, 5718, 0),
                (4080, 14424, 18708, 4080, 4085, 10332, 7),
                (2400, 7440, 8640, 2394, 2394, 5046, 0)]
    for j, answer in enumerate(expected, 1):
        got = topology(j)
        assert got == answer, got
        assert topology(j, (4, 24))[-1] == answer[-1]
    for width in (2, 3, 4):
        assert tube_side_betti(3, width) == 0
        assert tube_side_betti(2, width) == 1
    print("RM23-24 F2 ranks", expected, "extra cuts ok, transverse side H1=0 vs 1")


def rare_pairs():
    # Independent roots given B. Include nonconstant endpoint weights and two
    # overlapping emissions in the conditioned measure. All paths are summed.
    n, k = 4, 3
    words = np.array(list(product(range(k), repeat=n+1)))
    basis = np.eye(k)
    checked = missed = contrasts = 0
    for test in range(36):
        ts = []
        for j in range(n):
            p = 10 ** rng.uniform(-3.0, -0.6)
            t = rng.uniform(.3, 1.7, (k, k)) * p
            t += np.eye(k)
            ts.append(t)
        left = rng.uniform(.1, 2, k)
        right = rng.uniform(.1, 2, k)
        joint = left[words[:, 0]] * right[words[:, -1]]
        for j in range(n):
            joint *= ts[j][words[:, j], words[:, j+1]]
        prior = joint / joint.sum()
        obs1, obs2 = rng.uniform(.02, .98, (2, k))
        label = basis[words[:, 0]]
        terminal = basis[words[:, n]]
        all_d = np.zeros(k)
        all_l = np.zeros((k, k))
        fail = np.zeros(k)
        error = prior @ ((label - terminal) ** 2)
        for first, second in product((0, 1), repeat=2):
            q1 = obs1 if first else 1-obs1
            q2 = obs2 if second else 1-obs2
            w = prior * q1[words[:, 1]] * q2[words[:, 3]]
            mass = w.sum()
            w = w / mass
            marg = w @ label
            H = []
            for j in range(n+1):
                indicator = basis[words[:, j]]
                h = indicator.T @ (w[:, None] * label) / (w @ indicator)[:, None]
                H.append(h[words[:, j]])
            gamma = label * (np.min(H, axis=0) > .75)
            fail += mass * (w @ (label - gamma))
            missed += int(np.sum(gamma) < len(words))
            for a, d in ((0, 2), (2, 3), (3, 4)):
                loss = w @ (H[a] - H[d]) ** 2
                close(loss, w @ (H[a] ** 2 - H[d] ** 2))
                all_d += mass * loss
                ia, ib = basis[words[:, a]], basis[words[:, d]]
                P = ia.T @ (w[:, None] * ib)
                K = np.eye(k)
                for j in range(a, d):
                    K = K @ ts[j]
                    if j+1 < d:
                        if j+1 == 1:
                            K = K * q1
                        if j+1 == 3:
                            K = K * q2
                def swap_ratio(m):
                    pair = m[:, :, None, None] * m[None, None, :, :]
                    return np.sqrt(pair.transpose(2, 1, 0, 3) / pair)
                close(swap_ratio(P), swap_ratio(K))
                contrasts += int(np.max(abs(swap_ratio(P) - swap_ratio(
                    multiply(ts[a:d])))) > 1.e-5)
                # Operators in RM9 use Gamma on both complete paths, not just
                # the event of endpoint agreement.
                gc = np.einsum("na,nb,nv,n->vab", ia, ib, gamma, w)
                L = np.einsum("vab,ucd,abcd->vu", gc, gc, swap_ratio(P))
                L /= np.sqrt(np.outer(marg, marg))
                np.fill_diagonal(L, 0.)
                all_l += mass * L
                close(L, L.T)
                assert np.linalg.eigvalsh(np.diag(16*loss/3) - L).min() > -1e-9
                checked += 1
        assert np.all(all_d <= error + 1e-12)
        assert np.all(fail <= 160 * error + 1e-12)
        assert np.linalg.eigvalsh(np.diag(16*error/3) - all_l).min() >= -1e-10
    # Ranked residual after deleting unstable posterior columns.
    for _ in range(1000):
        p = rng.dirichlet(np.ones(15))
        r = p * rng.uniform(size=p.shape)
        x = r / np.sqrt(p)
        h = rng.integers(1, len(p))
        assert (x.sum()**2 - x @ x >=
                h/2 * (np.sort(p)[::-1][h:].sum() - 2*(p-r).sum()) - 1e-12)
    assert missed and contrasts
    print("RM7-11 path/interval tables", checked, "unconditioned kernels differ", contrasts)


def integer_switch():
    # Binary tubes with arbitrary joint endpoint weights on three lanes.
    # Verify the two-copy barrier split exactly, before a floating TV test.
    checked = 0
    for _ in range(90):
        kernels, successes = [], []
        for lane in range(3):
            chain = [rng.integers(1, 7, (2, 2)) for j in range(4)]
            K = multiply(chain)
            no_stop = []
            for t in chain:
                a = np.kron(t, t)
                b = a[[0, 2, 1, 3]]
                stop = np.minimum(a, b)
                assert np.array_equal(stop, stop[[0, 2, 1, 3]])
                no_stop.append(a - stop)
            ok = np.kron(K, K) - multiply(no_stop)
            assert np.array_equal(ok, ok[[0, 2, 1, 3]])
            assert np.all(ok >= 0)
            kernels.append(K)
            successes.append(ok.astype(float))
        F, G = rng.uniform(.01, 1., (2, 8))
        p = F[:, None] * kron_all(kernels) * G
        z = p.sum()
        p /= z
        tv = np.abs(p - np.outer(p.sum(1), p.sum(0))).sum()/2
        crossing = (kron_all(successes).reshape((2,) * 12)
                    .transpose(0, 2, 4, 1, 3, 5, 6, 8, 10, 7, 9, 11).reshape(8, 8, 8, 8))
        success = np.einsum('abcd,a,b,c,d', crossing, F, F, G, G)/z**2
        assert tv <= 1 - success + 1e-10
        assert 0 < success <= 1 + 1e-12
        checked += 1
    print("RM15-17 coupled endpoint tables", checked, "exact integer lane tests", 3*checked)


def ly_checks():
    # Positive kernels with nonorthogonal vectors. Test the single-arm estimate
    # using a signed spectral truncation and an absolute-value domination.
    rings = tensors = signed = 0
    for _ in range(64):
        d = 4
        raw = rng.uniform(.1, 1., (d, d))
        W = raw @ raw.T
        W /= np.linalg.norm(W, 2)
        eig, vec = np.linalg.eigh(W)
        K = (vec[:, -2:] * eig[-2:]) @ vec[:, -2:].T
        # Use a truncated projection as well, which can have negative entries.
        if _ % 2:
            K = vec[:, -2:] @ vec[:, -2:].T
        signed += int(K.min() < 0)
        F = np.eye(d) + rng.uniform(0., .12, (d, d))
        F /= np.linalg.norm(F, axis=0, keepdims=True)
        S = F @ F.T
        B = np.linalg.norm(S, 2)
        for p in (2, 3):
            R = 2
            kp = kron_all([K] * p)
            total = 0
            for v in F.T:
                y = kron_all([W @ v] * p)
                raw = rng.random((5, len(y)))
                raw *= np.minimum(1, R/raw.sum(axis=0))
                psi = raw * y
                z = kron_all([v] * p)
                total += np.linalg.norm(psi @ (kp - np.outer(z, z)))**2
            cross = F.T @ W @ F
            np.fill_diagonal(cross, 0.)
            rhs = 2*p*p*R*B*(np.linalg.norm(K-S)**2+np.linalg.norm(cross)**2)
            assert total <= rhs + 1e-9
            tensors += 1
        v = F[:, 0]
        P = np.outer(v, v)
        H = []
        for j in range(6):
            h = W * rng.uniform(.01, 1., (d, d))
            H.append((h+h.T)/2)
        lhs = np.trace(multiply(H)) + 1 - 2*np.trace(multiply([np.sqrt(h*P) for h in H]))
        direct = 0.
        for x in product(range(d), repeat=len(H)):
            a = b = 1.
            for H0, i, j in zip(H, x, x[1:] + x[:1]):
                a *= H0[i, j]
                b *= P[i, j]
            direct += (sqrt(a)-sqrt(b))**2
        close(lhs, direct)
        for h in H:
            e = np.sqrt(h*P)-P
            assert np.sum((h-P-2*e)*P) <= np.linalg.norm(h-P)**2 + 1e-12
        rings += 1
    assert signed
    for n in range(2, 81):
        for m in range(2, n+1):
            b = n//m
            assert b*m >= n/2
            # Compare an independent second test against reusing the first.
            prob = 1/(m+1)
            assert prob*prob < prob
    print("LY24 rings", rings, "LY27 tensors", tensors, "signed truncations", signed)
def qmul(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return (a*e-b*f-c*g-d*h, b*e+a*f+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def qinv(u):
    a, b, c, d = u
    return (a, -b, -c, -d)


def qword(word):
    u = (1., 0., 0., 0.)
    for v in word:
        u = qmul(u, v)
    return u


def qnorm(v):
    return tuple(map(float, v / np.linalg.norm(v)))


def qdist2(u, v):
    return sum((x-y)**2 for x, y in zip(u, v))


def plaquette(x):
    return qword((x[0], x[1], qinv(x[2]), qinv(x[3])))


def tube_geometry():
    # Coordinates 0,1,2,3 = longitudinal, first and two other transverse axes.
    # Interior vertex frames fluctuate on order one, but physical fields are close.
    checked = swapped = bad_raw = 0
    one = (1., 0., 0., 0.)
    for width in (2, 3, 4):
        m = 4
        limits = (m, width, width, width)
        vertices = list(product(*(range(n+1) for n in limits)))

        def add(x, k):
            return x[:k] + (x[k]+1,) + x[k+1:]

        def inner(x):
            return 0 < x[0] < m and all(0 < t < width for t in x[1:])

        def fixed(e):
            x, k = e
            return any(j != k and x[j] in (0, width) for j in (1, 2, 3))

        edges = [(x, k) for x in vertices for k in range(4) if x[k] < limits[k]]
        faces = [(x, k, j) for x in vertices for k, j in combinations(range(4), 2)
                 if x[k] < limits[k] and x[j] < limits[j]]

        def boundary(f):
            x, k, j = f
            return [(x, k), (add(x, k), j), (add(x, j), k), (x, j)]

        def rotate(field, frame):
            return {(x, k): qword((frame[x], field[x, k], qinv(frame[add(x, k)])))
                    for x, k in edges}

        def fix(field):
            frame = {}
            for x in vertices:
                z, i, j, k = x
                frame[x] = (qword([field[(z, s, j, k), 1] for s in range(i)])
                            if inner(x) else one)
            out = rotate(field, frame)
            assert max(qdist2(out[x, k], one) for x, k in edges if
                       k == 1 and inner(add(x, k))) < 1e-22
            return out

        def price(field, f):
            return .5*qdist2(plaquette([field[e] for e in boundary(f)]), one)

        def rnd(s):
            return qnorm(np.r_[1., s*rng.normal(size=3)])

        for noise in (1e-6, 3e-4, .25):
            base = {e: rnd(noise) for e in edges}
            second = {e: base[e] if fixed(e) else rnd(noise) for e in edges}
            copies = []
            for raw in (base, second):
                rot = rotate(raw, {x: qnorm(rng.normal(size=4)) if inner(x) else one
                                   for x in vertices})
                adj = fix(rot)
                close([price(raw, f) for f in faces], [price(adj, f) for f in faces])
                copies.append((rot, adj))
            (u, a), (v, b) = copies
            assert all(qdist2(a[e], b[e]) < 1e-23 for e in edges if fixed(e))
            for z in range(1, m):
                layer = [e for e in edges if e[0][0] == z and e[1] != 0]
                price_h = sum(price(a, f)+price(b, f) for f in faces
                              if f[0][0] == z and f[1] != 0)
                bound = 16*width**3*price_h
                assert sum(qdist2(a[e], b[e]) for e in layer) <= bound+1.e-10
                bad_raw += int(sum(qdist2(u[e], v[e]) for e in layer) > bound+1.e-10)
                checked += 1
                if z == 1:
                    continue
                cross = [f for f in faces if f[0][0] == z-1 and f[1] == 0]
                p0 = sum(price(a, f)+price(b, f) for f in cross)
                A = {e: b[e] if e[0][0] < z else a[e] for e in edges}
                B = {e: a[e] if e[0][0] < z else b[e] for e in edges}
                delta = sum(price(A, f)+price(B, f) for f in cross)-p0
                delta_all = sum(price(A, f)+price(B, f)-price(a, f)-price(b, f) for f in faces)
                close(delta, delta_all)
                assert delta <= p0+2*bound+1.e-10
                swapped += 1
    assert bad_raw > 0
    print("RM16-18 noncommuting slices", checked, "cut actions", swapped,
          "unfixed frames violate the same bound", bad_raw)


def splitting():
    # Two simultaneous reports in the same bins. Every partial continuous swap
    # preserves the product of stop-factor weights. Test both signs of s_star.
    count = wrong = 0
    for beta, delta in [(3., 2.**-21), (17., 2.**-20/sqrt(18)), (23., .01)]:
        for _ in range(30):
            c = [qnorm(rng.normal(size=4)) for e in range(4)]
            m0 = plaquette(c)[0]
            sign = 1 if m0 >= 0. else -1
            wrong += int(sign < 0)
            field = [[qnorm(np.asarray(z) + delta*.4*qnorm_vector)
                      for z, qnorm_vector in zip(c, [np.array(qnorm(rng.normal(size=4)))
                                                   for _j in range(4)])] for _i in range(2)]

            def logstop(word):
                value = sign*plaquette(word)[0]
                J = sign*(m0+sum(plaquette(c[:j]+[word[j]]+c[j+1:])[0]-m0
                                 for j in range(4)))
                assert abs(value-J) <= 11*delta**2+1.e-14
                logprob = beta*(J-11*delta**2-value)
                assert -22*beta*delta**2-1.e-12 <= logprob <= 1.e-12
                return beta*value + logprob
            expected = sum(logstop(q) for q in field)
            for mask in product((0, 1), repeat=4):
                swapped = [[field[t ^ bit][j] for j, bit in enumerate(mask)] for t in range(2)]
                close(sum(logstop(q) for q in swapped), expected, 1.e-12)
                count += 1
    assert wrong
    print("RM21 partial lift exchanges", count, "negative representatives", wrong)


def budgets():
    # Mixed radii in one family, including long blocks in nearly empty regions.
    checked = 0
    for _ in range(120):
        n = 201
        x = np.arange(n)
        centers = rng.choice(x, 60)
        radii = 2**rng.integers(0, 6, len(centers))
        R = radii[np.argsort(radii)]
        centers = centers[np.argsort(radii)]
        nearby = abs(centers[:, None]-x) <= 6*R[:, None]
        raw = rng.uniform(.01, 1, len(R))
        c = raw/R**2/np.max(raw @ nearby)
        d = abs(centers[:, None]-centers)
        T = ((np.triu(np.ones_like(d)) * (d <= 6*R[:, None])) *
             np.sqrt(np.outer(c, c)) * R[:, None]**2)
        s = np.sqrt(c) * R**2
        assert np.max(T@s/s) <= 1 + 1.e-12
        assert np.max(T.T@s/s) <= 1 + 1.e-12
        assert np.linalg.norm(T, 2) <= 1 + 1.e-12
        phase = np.cumsum(rng.normal(size=n))/rng.uniform(1, 100)
        phi = np.array([np.cos(phase), np.sin(phase)]).T
        lip = np.linalg.norm(np.diff(phi, axis=0), axis=1).max()
        chi = np.clip((6-abs(centers[:, None]-x)/R[:, None])/2, 0, 1)
        psi = np.sqrt(c[:, None])*chi*(1-phi[centers]@phi.T)
        assert np.linalg.norm(psi, axis=0).max() <= 6*lip+1.e-12
        assert np.linalg.norm(np.diff(psi), axis=0).max() <= 30*lip**2+1.e-12
        checked += 1
    print("RM31-34 Schur and direct-sum bounds", checked)


def level_checks():
    # Stress the dyadic remainder at larger bin sizes so that the nonzero
    # increments have comfortable floating-point resolution.
    count = comparisons = 0
    for delta, beta in ((.02, 5.), (.06, 11.)):
        for _ in range(16):
            c = np.array([qnorm(rng.normal(size=4)) for _j in range(4)])
            sign = 1 if plaquette(c)[0] >= 0 else -1
            width = delta/4
            origin = c - rng.uniform(.1, .9, size=(4, 4))*width

            def J(word):
                m = plaquette(c)[0]
                s = m
                for k in range(4):
                    chk = c.copy()
                    chk[k] = word[k]
                    s += plaquette(chk)[0]-m
                return sign*s

            def log_r(word):
                return beta*(sign*plaquette(word)[0]-J(word)+11*delta**2)

            def logs(word, nmax=15):
                levels = [0.]
                for n in range(1, nmax+1):
                    step = width * 2.**(-n)
                    center = origin + (np.floor((word-origin)/step) + .5)*step
                    approx = log_r(center)
                    bias = 28*beta*delta**2*2.**(-n)
                    levels.append(max(levels[-1], approx-bias))
                return np.array(levels)

            for n in (3, 5, 7):
                u = np.array([qnorm(x + rng.normal(size=4)*width*1e-3) for x in c])
                v = np.array([qnorm(x + rng.normal(size=4)*width*1e-7) for x in u])
                if not np.array_equal(np.floor((u-origin)*2**n/width),
                                      np.floor((v-origin)*2**n/width)):
                    continue
                for word in (u, v):
                    b = logs(word)
                    lr = log_r(word)
                    tail = -np.expm1(b-lr)
                    assert np.min(tail) >= -1.e-12
                    assert np.max(tail-56*beta*delta**2 * 2.**(-np.arange(len(tail)))) < 1.e-12
                    probs = np.diff(np.r_[0., np.exp(b-lr)])
                    assert np.min(probs) >= -1.e-13
                    close(probs.sum() + tail[-1], 1.)
                    count += 1
                vals = logs(u, n)
                inc = np.exp(vals[-1])-np.exp(vals[-2])
                assert inc > 0
                # Both roots share the level-n record. For any continuous
                # exchange the reported joint density has the same product.
                pair = np.stack([u, v])
                truth = None
                for mask in product((0, 1), repeat=4):
                    flipped = pair[np.asarray(mask), np.arange(4)]
                    other = pair[1-np.asarray(mask), np.arange(4)]
                    cost = 0.
                    for w in (flipped, other):
                        a = logs(w, n)
                        close(a, vals)
                        probability = (np.exp(a[-1])-np.exp(a[-2]))*np.exp(-log_r(w))
                        cost += beta*sign*plaquette(w)[0]+np.log(probability)
                    if truth is None:
                        truth = cost
                    close(truth, cost)
                    comparisons += 1
    assert count >= 160
    print("RM21 dyadic tails", count, "shared higher-level swaps", comparisons)


def tree_paths():
    # Reconstruct the paths of the ordered forest and bound multiplicities
    # in the bit-length charge. No Wilson density is involved in this test.
    edges_seen = 0
    for lengths in ((3, 5, 6, 4), (2, 3, 7, 8), (5, 4, 3, 5)):
        points = list(product(*(range(j) for j in lengths)))
        idx = {p: i for i, p in enumerate(points)}
        lim = max(lengths).bit_length()
        for _ in range(6):
            shift = tuple(map(int, rng.integers(0, 2**lim, 4)))

            def cell(v, s):
                if s > lim:
                    return ()
                return tuple((x+y) >> s for x, y in zip(points[v], shift))

            edges = []
            for i, p in enumerate(points):
                for k in range(4):
                    q = p[:k]+(p[k]+1,)+p[k+1:]
                    if q not in idx:
                        continue
                    j = idx[q]
                    s = next(s for s in range(lim+2) if cell(i, s) == cell(j, s))
                    edges.append((s, i, j))
            parent = list(range(len(points)))
            groups = [{v} for v in parent]

            def find(i):
                while i != parent[i]:
                    parent[i] = parent[parent[i]]
                    i = parent[i]
                return i

            # Every vertex of a component reachable at threshold s must lie
            # in the same s-cell. The union certificate avoids walking all paths.
            charges = {}
            for s, i, j in sorted(edges):
                u, v = find(i), find(j)
                if u == v:
                    key = s, cell(i, s)
                    charges[key] = charges.get(key, 0)+1
                    edges_seen += 1
                else:
                    parent[v] = u
                    groups[u] |= groups[v]
                assert all(cell(h, s) == cell(i, s) for h in groups[u])
            assert len({find(x) for x in range(len(points))}) == 1
            assert all(w <= 4*2**(4*s) for (s, _k), w in charges.items())
            for x in range(len(points)):
                assert sum(charges.get((s, cell(x, s)), 0)*2**(-8*s)
                           for s in range(1, lim+2)) <= 4/15 + 1e-10
    print("RM26a forest cycle/cell checks", edges_seen)


def center_and_lists():
    # Merging tags can lose conditional independence. The hidden original tag
    # still gives the correct product and deterministic target.
    latent = np.arange(6)
    psi = latent // 2
    before = np.eye(6)/6
    after = (psi[:, None] == psi[None, :])/12
    close(.5*np.abs(before - after).sum(), .5)
    # RM25: lists of posterior mass greater than D/(D+1) are deterministic;
    # check that the cost to miss any one label increases by at most D+1.
    for d in (1, 2, 4, 16, 128):
        for _ in range(80):
            n = 2*d+3
            weights = rng.dirichlet(np.ones(11))
            tab = np.zeros((len(weights), n))
            for row in tab:
                row[rng.choice(n, d, replace=False)] = 1
            p = weights @ tab
            keep = p > d/(d+1)
            assert keep.sum() <= d
            assert np.all((~keep).astype(int) <= (d+1)*(1-p)+1.e-12)
    print("RM6 coarsening negative control TV=1/2, RM25 list checks", 400)


def common_source():
    # Work with an actual finite Markov chain and a projection to a thin
    # separating record. Each state is (slow colour, transverse nuisance).
    # All records and all intermediate estimates are evaluated on each path.
    q, steps = 4, 6
    omega = np.array(list(product(range(q), repeat=steps+1)))
    colours = omega % 2
    kernels = []
    for j in range(steps):
        t = rng.uniform(.5, 1., (2, q))
        t[(np.arange(2)[:, None] != (np.arange(q) % 2))] *= 0.003
        t /= t.sum(1, keepdims=True)
        kernels.append(t)
    p = rng.uniform(.3, 1., q)[omega[:, 0]]
    for j, t in enumerate(kernels):
        p *= t[colours[:, j], omega[:, j+1]]
    p *= np.array([.8, 1.1, 1., 1.25])[omega[:, -1]]
    p /= p.sum()
    f = np.where(colours[:, 0] == 0, -1., 1.)

    def prediction(vals, tag):
        return (np.bincount(tag, weights=p*vals)/np.bincount(tag, weights=p))[tag]
    h = [prediction(f, j) for j in omega.T]
    reference = p @ ((f - h[-1])**2)
    loss = 0.
    estimates = []
    for a, j, d in [(0, 1, 2), (2, 3, 4), (4, 5, 6)]:
        B = colours[:, j]
        for b in (0, 1):
            w = p * (B == b)
            w /= w.sum()
            joint = np.eye(q)[omega[:, a]].T @ (w[:, None] * np.eye(q)[omega[:, d]])
            close(joint, np.outer(joint.sum(1), joint.sum(0)))
        est = prediction(h[a], B)
        local = p @ (h[a] - h[d])**2
        assert p @ (h[a] - est)**2 <= local + 1.e-11
        estimates.append(est)
        loss += local
    close(loss, reference)
    assert p @ np.max((f - estimates)**2, axis=0) <= 22*reference + 1.e-11
    # A list of size two need not give a near-unit channel even with zero misses.
    # Sending the first of two fair bits gives singular values (1,1) including constant.
    first = (np.arange(4)[:, None]//2 == [0, 1])/np.sqrt(2)
    close(np.linalg.eigvalsh(first@first.T), [0., 0., 1., 1.])
    print("RM19,30b simultaneous estimates on paths", len(omega), "list/rank contrast ok")


def local_heat():
    # A finite positive spin analogue of the signed term replacement in RM33.
    # Mixed, overlapping radii, nearest-neighbour actions and noncommuting updates.
    n = 10
    words = np.array(list(product((-1., 1.), repeat=n)))
    p = np.exp(.45*np.sum(words[:, 1:]*words[:, :-1], axis=1))
    p /= p.sum()
    coords = np.arange(n)
    pos = np.array([0, 2, 5, 8, 9, 1, 4, 6, 9, 5])
    radii = np.array([1, 1, 1, 1, 1, 2, 2, 2, 2, 4])
    tags = []
    for z, r in zip(pos, radii):
        tags.append(((words[:, np.abs(coords-z)>r]+1)/2 @
                     (2**np.arange(np.sum(np.abs(coords-z)>r)))).astype(int))

    def Q(f, i):
        a = tags[i]
        return f - (np.bincount(a, weights=p*f)/np.bincount(a, weights=p))[a]
    rates = np.asarray([.1, .02, .01, .05, .04, .01, .08, .04, .03, .07])/radii**2
    noncommuting = 0
    for _ in range(50):
        f = rng.normal(size=len(p))
        blocks = np.array([Q(f, i) for i in range(len(pos))])
        values = rates[:, None] * blocks
        gram = (values*p) @ values.T
        en = p @ (f*values.sum(0))
        close(np.trace((blocks*p) @ values.T), en)
        noncommuting += int(np.linalg.norm(Q(blocks[0], 1)-Q(blocks[1], 0)) > .01)
        scale = rng.uniform(.03, .5)
        theta = scale*pos
        w = 1 - np.cos(theta[:, None]-theta)
        chi = np.clip((6 - abs(pos[:, None] - pos)/radii[:, None])/2, 0, 1)
        # The discarded tails must have the favourable sign.
        assert np.min(gram[np.tril(chi < 1, -1)]) >= -1.e-12
        excess = -(w*gram).sum()
        full = -2*(w*chi*gram).sum()
        correction = 2*np.triu(w*chi*gram).sum()
        assert excess <= full + correction + 1.e-12
        assert abs(correction) <= 36*scale**2*en + 1.e-12
        left = sum((p*((b @ values)**2)).sum() for b in (np.cos(theta), np.sin(theta)))
        close(left, gram.sum()+excess)
    assert noncommuting == 50
    print("RM33 mixed heat-bath tests with noncommuting updates", noncommuting)


def disjoint_groups():
    # Lists are not conditionally independent. A shared decoy is always present.
    # Compare full-set and first-entry aggregation, and check the charge to incoming
    # and outgoing atoms, even when several groups disagree.
    samples = 200
    k, M, B, D = 37, 180, 10, 3
    counts = np.zeros((samples, M, k), dtype=np.int8)
    z = rng.integers(1, k-4, samples)
    counts[np.arange(samples), :, z] = 1
    counts[:, :, 0] = 1
    # A last nuisance starts at an arbitrary point and persists for the rest.
    start = rng.integers(0, M, samples)
    extra = rng.integers(k-4, k, samples)
    counts[np.arange(samples), :, extra] = np.arange(M) >= start[:, None]
    assert counts.sum(2).max() <= D
    freq = counts.mean(1)
    ideal = freq >= .6
    assert np.all(np.argmax(ideal, axis=1) == 0)
    assert len(np.unique(ideal, axis=0)) > 30
    A = counts[:, rng.permutation(M)].reshape(samples, B, M//B, k).mean(2)
    fluct = np.max(abs(A-freq[:, None, :]), axis=(1, 2))
    near = np.min(abs(freq-.6), axis=1)
    groups = A >= .6
    mismatch = np.any(groups != ideal[:, None, :], axis=(1, 2))
    assert not np.any(mismatch & (near > fluct))
    weights = {}
    charged = np.zeros(samples)
    maxima = np.zeros(samples)
    for i in range(samples):
        target = tuple(np.flatnonzero(ideal[i]))
        symbols = {tuple(np.flatnonzero(s)) for s in groups[i]}
        if not mismatch[i]:
            continue
        changed = symbols | {target}
        assert len(changed) <= 1 + 2**(3*D)
        for key in changed:
            if key not in weights:
                weights[key] = rng.normal()
        charged[i] = sum(weights[a]**2 for a in changed)
        maxima[i] = max((weights[a]-weights[target])**2 for a in symbols)
    assert np.all(maxima <= 2*charged + 1e-12)
    assert 0 < mismatch.sum() < samples
    print("RM30d-f dependent list trials", samples, "set changes", mismatch.sum(),
          "first-choice labels=1, set labels", len(np.unique(ideal, axis=0)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Please run with assertions enabled.')
    rare_pairs()
    integer_switch()
    tube_geometry()
    splitting()
    budgets()
    ly_checks()
    topology_checks()
    level_checks()
    tree_paths()
    center_and_lists()
    common_source()
    local_heat()
    disjoint_groups()
    print("RM finite checks passed")
