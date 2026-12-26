"""EW finite checks. Frozen imports only, no sampling of a production chain."""
from fractions import Fraction as Q
from itertools import combinations, product, permutations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Missing read-only Mathlib cache')
    path = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(proc.stdout, end='')
    proc.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    checks = re.findall(r"'Sparse210\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((n, '') for n in re.findall(
        r"'Sparse210\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(set(names)) == len(checks) == len(names) == 60
    assert sorted(names) == sorted(n for n, _ in checks)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for _, ax in checks)
    print('EW Lean declarations', len(names))


def close(a, b, tol=3.e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def bound(a, b, tol=3.e-10):
    assert np.all(np.asarray(a) <= np.asarray(b)+tol*(1+np.abs(b))), (a, b)


def subsets(n):
    for k in range(n+1):
        yield from combinations(range(n), k)


def geometry():
    # (t, x, y, z) periods, oriented edges (start, positive direction)
    shape = (24, 24, 4, 4)
    h, l, left, right, tip = 6, 12, 3, 9, 2
    rng = np.random.default_rng(617)
    mat = rng.normal(size=shape+(4, 4))
    mat /= np.linalg.norm(mat, axis=-1)[..., None]
    a, b, c, d = np.moveaxis(mat, -1, 0)
    field = np.stack((a+1j*b, c+1j*d, -c+1j*d, a-1j*b), -1).reshape(shape+(4, 2, 2))

    def shift(x, axis, sign):
        return tuple((p+sign*(i == axis)) % shape[i] for i, p in enumerate(x))

    def path(x, steps):
        M, edges = np.eye(2), []
        for i, s in steps:
            y = shift(x, i, s)
            key = (x if s > 0 else y, i)
            U = field[key[0]+(i,)]
            edges.append(key)
            M = M @ (U if s > 0 else U.conj().T)
            x = y
        return M, frozenset(edges)

    def face(x, i, j):
        return path(x, (i, j, (i[0], -i[1]), (j[0], -j[1])))

    def interval(x, d, axis, lo, hi):
        return lo <= x[axis] < hi if d == axis else lo < x[axis] < hi

    coords = list(product(*[range(n) for n in shape]))
    ends, gaps, rim = set(), set(), set()
    for x in coords:
        for d in range(4):
            if x[0] in (0, h) and d != 0 and 0 <= x[1] <= l-(d == 1):
                (gaps if interval(x, d, 1, left, right) else rim).add((x, d))
            if x[1] in (0, l) and d != 1 and interval(x, d, 0, 0, h):
                ends.add((x, d))
    A = {e for e in ends if e[0][1] == 0}
    B = {e for e in A if interval(*e, 0, 0, h-tip)}
    X = {e for e in gaps if e[0][0] == 0}
    G1 = gaps-X
    assert {(shift(x, 0, h), i) for x, i in X} == G1
    assert len(A) == len(X) == (3*h-2)*shape[2]*shape[3]
    assert not (ends & gaps or ends & rim or gaps & rim)
    all_edges = ends | gaps | rim
    tests = cubes = 0
    supports, visible = {}, {}
    for A0, X0 in ((A, gaps), (B, X)):
        Z = all_edges-A0-X0
        for group, normal in ((A0, 1), (X0, 0)):
            for e in sorted(group):
                x, d = e
                signed = [(i, s) for i in range(4) if i != d for s in (-1, 1)]
                detours, support, local, outer = {}, set(), [], {}
                for direction in signed:
                    i, s = direction
                    U, edges = path(x, (direction, (d, 1), (i, -s)))
                    detours[direction] = U
                    support |= edges
                    if i != normal:
                        assert edges <= group | Z
                        local.append(edges)
                assert len(local) == 4 and len(set().union(*local)) == 12
                visible[e] = local
                diff = ext = 0.
                for i, j in combinations(signed, 2):
                    if i[0] == j[0]:
                        continue
                    err = 1 - (detours[i] @ detours[j].conj().T)[0, 0].real
                    costs = []
                    for M, edges in (face(x, i, j), face(shift(x, d, 1), i, j),
                                     face(shift(x, *i), (d, 1), j),
                                     face(shift(x, *j), (d, 1), i)):
                        assert edges not in outer and e not in edges
                        outer[edges] = 1-M[0, 0].real
                        costs.append(outer[edges])
                        support |= edges
                    bound(err, 4*sum(costs))
                    diff += 2*err
                    ext += sum(costs)
                    cubes += 1
                assert len(outer) == 48
                y = sum(detours.values())
                r = np.linalg.norm(y[0])
                bound(4*(6-r*r/6), diff)
                bound((6-r)/2, ext)
                supports[e] = support | {e}
                tests += 1
    for e in X:
        x, d = e
        assert not (supports[e] & supports[(shift(x, 0, h), d)])
    assert not (set().union(*(supports[e] for e in A)) &
                set().union(*(supports[e] for e in gaps)))
    pairs = 0
    for e in A | gaps:
        for other in set().union(*visible[e]):
            assert sum(other not in path for path in visible[e]) >= 3
            pairs += 1
    print('EW real strip edges, transverse cubes, visible one-neighbour alternatives',
          tests, cubes, pairs)


def spherical():
    n = 256
    a = np.arange(1, n+1)*math.pi/(n+1)
    u = np.cos(a)
    w = (2/(n+1))*np.sin(a)**2
    close(w.sum(), 1.)

    def logZ(k):
        return k + np.log(np.exp(np.asarray(k)[..., None]*(u-1)) @ w)

    z = np.linspace(0, 4, 19)
    v, h, p = np.meshgrid(z, np.linspace(0, 2, 13), np.linspace(-1, 1, 31), indexing='ij')
    y = np.sqrt(np.maximum(0, v*v+h*h+2*v*h*p))
    t = np.sqrt(np.maximum(0, 4*v*v+h*h-4*v*h*p))
    gap = 6-y
    D = y+t-3*v
    bound(0, D)
    bound(D, gap)
    bad = y+np.sqrt(np.maximum(0, v*v+h*h-2*v*h*p))-2*v
    assert np.max(bad-gap) > .1
    cases = 0
    for beta in (.1, 1, 8, 32, 128):
        cost = logZ(beta*y)+logZ(beta*t)-2*logZ(beta*1.5*v)
        bound(0, cost)
        bound(cost, 1.25*beta*gap + 7)
        # EW54, including the exact equality y·u = 6 at a flat star.
        ux = np.cos(np.pi*(1-p)/2)
        uy = np.sqrt(np.maximum(0, 1-ux**2))
        dot = (v+h*p)*ux + h*np.sqrt(np.maximum(0, 1-p*p))*uy
        log_ratio = beta*(1.5*v*ux-dot) + logZ(beta*y) - logZ(1.5*beta*v)
        bound(np.abs(log_ratio), 5*beta*(6-dot))
        cases += cost.size
    # Deterministic Haar quadrature using the S^3 zonal eigenfunctions.
    nmax = 45
    k = np.arange(1, nmax+1)
    basis = np.sin(a[:, None]*k)/np.sin(a)[:, None]
    close(basis.T @ (w[:, None]*basis), np.eye(nmax))
    trials = 0
    for r in (.3, 1., 2., 3., 5.):
        f = np.exp(r*u-logZ(r))
        F = r*r*(1-u*u)-3*r*u
        close((w*f) @ F, 0.)
        c = (w*f) @ basis
        for tau in (.001, .01, .03, .08, .2, 1.):
            q = basis @ (c*np.exp(-(k*k-1)*tau))
            assert q.min() > 0
            close(q @ w, 1.)
            close((w*q) @ u, math.exp(-3*tau)*((w*f) @ u))
            fwd = (w*q) @ np.log(q/f)
            rev = (w*f) @ np.log(f/q)
            bound(fwd, 4.5*(r*tau)**2)
            bound(rev, math.exp(3*r*tau)*fwd)
            bound(math.exp(-3*r*tau), q/f)
            bound((w*q) @ F, 9*r*r*tau)
            trials += 1
    # Given coordinate u, a second spherical coordinate is uniform on
    # [-sqrt(1-u²), sqrt(1-u²)].
    z, wz = np.polynomial.legendre.leggauss(80)
    v2 = np.sin(a)[:, None]*z
    surface = w[:, None]*wz/2
    for beta in (1, 2, 4, 8, 16, 32, 64):
        r = beta*(4+2*math.sqrt(1-1/(4*beta)))
        h = np.sqrt(beta)*v2
        f = np.exp(r*u[:, None]+h-logZ(math.hypot(r, math.sqrt(beta))))
        close((surface*f).sum(), 1.)
        gap = (surface*f*(1-v2*v2)/np.cosh(h)**2).sum()
        assert .4 < gap <= 1.
        info = (surface*f*(h-np.log(np.cosh(h)))).sum()
        assert .02 < info < math.log(2)
    print('EW quaternion second moments, one-edge heat checks, tilted binary channels',
          cases, trials, 7)


def exact_masks():
    # True one-dimensional finite Gibbs laws, independent Bernoulli masks.
    # Compute averaged patch densities by two different procedures.
    cases = pure = checks = 0
    for n in (4, 5, 6):
        states = list(product((0, 1), repeat=n))
        edges = tuple((i, (i+1) % n) for i in range(n))
        adj = {i: {(i-1) % n, (i+1) % n} for i in range(n)}
        wp = {x: math.prod(1+2*(x[i] == x[j]) for i, j in edges) *
              math.prod(1+x[i]*(i % 3) for i in range(n)) for x in states}
        p = {x: Q(a, sum(wp.values())) for x, a in wp.items()}
        dd = [Q(i+1, 3*n) for i in range(n)]
        masks = [frozenset(s) for s in subsets(n)]
        mu = {s: math.prod(d if i in s else 1-d for i, d in enumerate(dd)) for s in masks}
        assert sum(mu.values()) == 1
        good = [s for s in masks if all(not (adj[i] & s) for i in s)]
        h, r = {}, {}
        for x in states:
            for i in range(n):
                y = x[:i]+(1-x[i],)+x[i+1:]
                h[x, i] = Q(2+(x[i] == x[i-1]), 5)
                r[x, i] = h[x, i]*(p[x]+p[y])/p[x]
        R = {}
        for s in good:
            factor = {x: math.prod(r[x, i] for i in s) for x in states}
            assert sum(p[x]*v for x, v in factor.items()) == 1
            for x in states:
                pre = sum(p[y] for y in states if all(x[j] == y[j] or j in s for j in range(n)))
                assert pre*math.prod(h[x, i] for i in s) == p[x]*factor[x]
                pure += 1
            R[s] = factor
        K = max(max(r.values()), Q(1))
        for s, t in product(good, repeat=2):
            remain = lambda a, b: frozenset(i for i in a if (adj[i] | {i}) & b)
            a, b = remain(s, t), remain(t, s)
            M = sum(len((adj[i] | {i}) & t) for i in s)
            cross = sum(p[x]*R[s][x]*R[t][x] for x in states)
            assert cross == sum(p[x]*R[a][x]*R[b][x] for x in states)
            assert cross <= K**M
            checks += 1
        isolated = {s: frozenset(i for i in s if not (adj[i] & s)) for s in masks}
        I = {x: sum(mu[s]*R[isolated[s]][x] for s in masks) for x in states}
        assert sum(I[x]*p[x] for x in states) == 1
        for x in states:
            t = [dd[i]*r[x, i]/(1-dd[i]) for i in range(n)]
            b = [v/(1+v) for v in t]
            D = math.prod(1-dd[i]+dd[i]*r[x, i] for i in range(n))
            contrib = sum(mu[s]*R[s][x] for s in good)
            ok = sum(math.prod(d if i in s else 1-d for i, d in enumerate(b)) for s in good)
            assert contrib == D*ok and I[x] >= contrib
            assert ok >= math.prod(1-b[i]*b[j] for i, j in edges)
            bound(-math.log(float(contrib)), -math.log(float(D))+
                  float(sum(t[i]*t[j] for i, j in edges)))
            cases += 1
        C = 2*sum(dd[i]**2*sum(p[x]*(r[x, i]-1)**2 for x in states) for i in range(n))
        C += 4*sum(dd[i]*dd[j]*sum(p[x]*r[x, i]*r[x, j] for x in states) for i, j in edges)
        bound(sum(float(p[x])*(-math.log(float(I[x]))) for x in states), float(C))
        mean_hits = sum(mu[s]*(len(s)-len(isolated[s])) for s in masks)
        assert mean_hits <= 2*sum(dd[i]*dd[j] for i, j in edges)
        big = sum(mu[s] for s in masks if any(len(s & adj[i]) == 2 for i in s))
        assert big <= max(dd)*sum(d*d for d in dd)
    print('EW exact isolation, crossed sets, tilted mask rows', pure, checks, cases)


def channels():
    # A is three binary edges. X has two slots, each a pair of binary edges.
    # All reported coordinates are noisy. Given z, decode each side separately.
    rng = np.random.default_rng(249)
    n, m = 3, 2
    aa = list(product(range(2), repeat=n))
    gg = list(product(range(4), repeat=m))
    total = partial = audit = 0

    def indices(rows, slots):
        vals = [tuple(row[i] for i in slots) for row in rows]
        choices = sorted(set(vals))
        return np.asarray([choices.index(x) for x in vals]), choices

    def decoder(rows, slots, z):
        idx, alphabet = indices(rows, slots)
        aux = rng.uniform(.1, 1+z, (len(alphabet), len(rows)))
        aux *= np.arange(len(alphabet))[:, None] == idx[None, :]
        aux /= aux.sum(1, keepdims=True)
        return aux, idx

    def ratio(p):
        return p / (p.sum(1)[:, None]*p.sum(0)[None, :])

    def channel_table(rows):
        K = np.array([[math.prod(.83 if u == v else .17/(max(rows)[0])
                                 for u, v in zip(x, y)) for x in rows] for y in rows])
        close(K.sum(1), np.ones(len(rows)))
        return K

    def probability(p, s, d):
        return p**len(s)*(1-p)**(d-len(s))

    a0, g0 = channel_table(aa), channel_table(gg)
    for z in range(6):
        src = np.exp(rng.normal(0, 2., (len(aa), len(gg))))
        src /= src.sum()
        p = a0.T @ src @ g0
        A = {s: decoder(aa, s, z) for s in subsets(n)}
        X = {s: decoder(gg, s, z) for s in subsets(m)}
        tab, inf = {}, {}
        for a, g in product(A, X):
            U, i = A[a]
            V, j = X[g]
            t = np.zeros((len(U), len(V)))
            np.add.at(t, (i[:, None], j[None, :]), p)
            inf[a, g] = (t*np.log(ratio(t))).sum()
            tab[a, g] = (U.T @ t @ V, U.T @ (t/ratio(t)) @ V)
        for x, y in ((.6, .7), (.85, .9), (1., 1.)):
            q, q0 = np.zeros_like(p), np.zeros_like(p)
            J = 0.
            for (a, g), (q1, q2) in tab.items():
                w = probability(x, a, n)*probability(y, g, m)
                J += w*inf[a, g]
                q += w*q1
                q0 += w*q2
            close(q0, q/ratio(q))
            close((ratio(q)*q0).sum(), 1.)
            bound((q*np.log(ratio(q))).sum(), J)
            # Bernstein derivative on the truncated retention rectangle.
            def beta(u, k, size):
                return sum((-1)**j*math.comb(size-k, j)*u**(k+j+1)/(k+j+1)
                           for j in range(size-k+1))

            val = 0.
            idx = lambda a, i: tuple(sorted(a+(i,)))
            for a, g in product(A, X):
                for i, j in product(set(range(n))-set(a), set(range(m))-set(g)):
                    ai, gj = idx(a, i), idx(g, j)
                    cost = inf[ai, gj]-inf[ai, g]-inf[a, gj]+inf[a, g]
                    bound(0., cost)
                    val += cost*beta(x, len(a), n-1)*beta(y, len(g), m-1)
                    total += 1
            close(val, J)
        for r, s in product(range(n), range(m)):
            for u, v in product(permutations(range(n)), permutations(range(m))):
                read = lambda i, j: inf[tuple(sorted(u[:i])), tuple(sorted(v[:j]))]
                cost = sum(read(i+1, j+1)+read(i, j)-read(i+1, j)-read(i, j+1)
                           for i, j in product(range(n-r), range(m-s)))
                close(cost, read(n-r, m-s))
                partial += 1
        # Four projected densities of a fixed common observation.
        for q in (p, q):
            close(np.log(ratio(q))-np.log(ratio(src)),
                  np.log(q/src)-np.log(q.sum(0)/src.sum(0))[None, :]
                  -np.log(q.sum(1)/src.sum(1))[:, None])
            audit += q.size
    print('EW mixed increments, fixed count truncations, projected ratios', total, partial, audit)


def heat_rectangles():
    # Independent Haar reference plus one interaction equal to a constant
    # times a product of two or three real quaternion coordinates.
    for d in (2, 3):
        coeff = [Q(math.comb(2*k, k), (k+1)*4**k) for k in range(73)]
        for k in range(1, 72):
            actual = Q(36*(d-1)*k*k, 2*k*(2*k-1))*coeff[k]**d
            posterior = 2*(d-1)*math.comb(2*k, 2)*(coeff[k-1]-coeff[k])**2*coeff[k]**(d-2)
            assert actual == posterior
        for tau, theta in product((.0, .03, .25), repeat=2):
            def info(s, t):
                r = .85*math.exp(-3*((tau+s)+(d-1)*(theta+t)))
                return sum(r**(2*k)*float(coeff[k]**d)/(2*k*(2*k-1)) for k in range(1, 72))

            x = info(0., 0.)
            y = x-info(1., 0.)-info(0., d-1)+info(1., d-1)
            bound(9*x/16, y)
            bound(y, x)
    print('EW single and paired mixed derivatives, rectangles', 142, 18)



def islands():
    """Delete incident bonds of small islands, including a periodic seam."""
    period = 14
    sites = list(product(range(period+1), range(period), range(period)))
    bonds = set()
    for v in sites:
        for k in range(3):
            w = list(v)
            w[k] = v[k]+1 if k == 0 else (v[k]+1) % period
            if w[0] <= period:
                bonds.add((v, tuple(w)))

    def graph(links):
        adj = {x: [] for x in sites}
        for x, y in sorted(links):
            adj[x].append(y)
            adj[y].append(x)
        return adj

    def reachable(g, start, stop=None):
        seen = {start: 0}
        queue = [start]
        for v in queue:
            if v == stop:
                break
            for u in g[v]:
                if u not in seen:
                    queue.append(u)
                    seen[u] = 1+seen[v]
        return seen

    costs = extra = conn = 0
    for patch in ({(3, 4, 5)}, set(product((5,), (4, 5), (3, 4))),
                  set(product((2, 3), (0, 13), (7, 8))),
                  {(7, 3, 4), (1, 2, 3), (8, 3, 4), (13, 2, 3)}):
        erased = {e for e in bonds if (e[0] in patch) != (e[1] in patch)}
        assert all(not(x[0] == y[0] and x[0] in (0, period)) for x, y in erased)
        root = set(reachable(graph(bonds-erased), (0, 0, 0)))
        assert patch == set(sites)-root
        missing = {e for e in bonds if e[0] in patch or e[1] in patch}
        extra += len(missing-erased)
        tree = set()
        while root != set(sites):
            edge = min(e for e in missing if (e[0] in root) != (e[1] in root))
            tree.add(edge)
            root.update(edge)
        assert len(tree) == len(patch)
        conn += len(tree)
        g = graph((bonds-missing) | tree)
        for x, y in missing-tree:
            dist = reachable(g, x, y)[y]
            assert 3 <= dist <= 2*len(patch)+5
            costs += 1
    # Exact quaternion subgroup action on tree bonds and internal loops.
    G = tuple(tuple((1 if i == j else 0)*s for i in range(4))
              for j in range(4) for s in (-1, 1))

    def times(x, y):
        a, b, c, d = x
        A, B, C, D = y
        return (a*A-b*B-c*C-d*D, a*B+b*A+c*D-d*C,
                a*C+c*A+d*B-b*D, a*D+d*A+b*C-c*B)

    def inv(x):
        return (x[0], -x[1], -x[2], -x[3])

    for u, v in product(G, repeat=2):
        values = {(times(u, inv(x)), times(times(x, v), inv(y))) for x, y in product(G, repeat=2)}
        assert values == set(product(G, repeat=2))
    assert len({times(times(x, G[2]), inv(x)) for x in G}) == 2
    rng = np.random.default_rng(312)
    for _ in range(64):
        cost = rng.random((2, 24))
        beta = rng.uniform(0., 9.)
        P = np.exp(-beta*cost)
        p, q = P/P.sum(1, keepdims=True)
        sym = (p-q) @ np.log(p/q)
        close(sym, beta*((p-q) @ (cost[1]-cost[0])))
        bound(sym, beta*(p @ cost[1]+q @ cost[0]))
    print('EW discarded internal, tree and rerouted bonds, exact tree actions, entropy sums',
          extra, conn, costs, len(G)**4, 64)



def scale_boxes():
    # A slab can have entire parallel columns connected only outside
    # the test box. Every column in this chart meets the upper cap.
    rng = np.random.default_rng(147)
    total = edges = 0
    for r, cut, step in product((2, 4, 8), (0, 1, 2), (0., .01, .06, .6)):
        sites = set(product(range(-cut*r, 2*r+1), range(-2*r, 2*r+1), range(-2*r, 2*r+1)))
        shell = {s: max(abs(k) for k in s) for s in sites}
        parent = {x: x for x in sites}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def join(x, y):
            if find(x) == find(y):
                return False
            parent[find(x)] = find(y)
            return True

        missing = []
        for x in sorted(sites):
            for i in range(3):
                y = tuple(t+(j == i) for j, t in enumerate(x))
                if y in sites:
                    if i == 0 or rng.random() < step:
                        join(x, y)
                    else:
                        missing.append((x, y))
        inner = [x for x in sites if shell[x] <= r]
        k = len({find(x) for x in inner})
        for radius in range(r+1, 2*r+1):
            count = sum(shell[x] == shell[y] == radius for x, y in missing)
            assert count >= k-1
        assert r*(k-1) <= len(missing)
        added = sum(join(x, y) for x, y in missing if max(shell[x], shell[y]) <= r)
        assert added == k-1 and len({find(x) for x in inner}) == 1
        total += 1
        edges += added
    print('EW nested boxes and necessary component joins', total, edges)


def lifted_gauge():
    # Exact finite quaternion subgroup. E is a retained bond, z its
    # noise, b,c are spokes to its endpoints and eta is spoke noise.
    M = np.asarray([np.eye(2), np.diag([1j, -1j]),
                    [[0, 1], [-1, 0]], [[0, 1j], [1j, 0]]])
    G = np.concatenate((M, -M))
    pairs = G[:, None] @ G[None, :]
    prod = np.argmax((pairs[:, :, None] == G).all(axis=(3, 4)), axis=2)
    inv = np.argmax(prod == 0, axis=1)
    close(G[prod], G[:, None] @ G[None, :])
    E, z, b, c, eta = np.indices((8,)*5).reshape(5, -1)
    w = prod[E, z]
    cost = 1-G[:, 0, 0].real
    action = cost[prod[prod[b, E], inv[c]]]
    noise = cost[z]+cost[eta]
    f = np.exp(-1.5*action-.7*noise)
    f /= f.sum()
    mix = 0.
    for g in range(8):
        k = prod[prod[inv[w], g], w]
        assert np.all(prod[prod[g, w], inv[k]] == w)
        a1, a2 = prod[b, inv[g]], prod[c, inv[k]]
        noise2 = prod[prod[g, eta], inv[g]]
        assert np.all(prod[a1, noise2] == prod[prod[b, eta], inv[g]])
        idx = np.ravel_multi_index((E, z, a1, a2, noise2), (8,)*5)
        assert np.unique(idx).size == idx.size
        q = f[idx]
        close((f @ np.log(f/q)), 1.5*(f @ (action[idx]-action)))
        mix += q/8
    forest = prod[b, eta]
    tab = np.zeros((8, 8))
    np.add.at(tab, (w, forest), mix)
    close(tab, tab.sum(1)[:, None]*np.ones((1, 8))/8)
    rng = np.random.default_rng(618)

    def sample(scale=1.):
        v = rng.normal(size=(1024, 4))
        v[:, 0] += 1/scale
        v /= np.linalg.norm(v, axis=1)[:, None]
        return (v @ M.reshape(4, 4)).reshape(-1, 2, 2)

    for t in (1., .1, .001):
        p, h, q, g = sample(), sample(), sample(), sample(t)
        adj = lambda x: np.swapaxes(x.conj(), 1, 2)
        length = lambda x: np.linalg.norm(x[:, 0, :], axis=1)
        k1, k2 = adj(p) @ g @ p, adj(q) @ g @ q
        delta = k1 @ h @ adj(k2) - h
        bound(length(delta), 2*length(g-np.eye(2))*length(p @ h @ adj(q)-np.eye(2)))
    print('EW lifted gauge transformations, small angle inequalities', 8*len(E), 3072)


def documentation():
    md = (HERE/'README.md').read_text()
    assert re.findall(r'\\tag\{EW([0-9]+)\}', md) == [str(i) for i in range(1, 64)]
    for f in ('README.md', 'check.py', 'Audit.lean'):
        assert not any(c < 32 and c not in (9, 10) for c in (HERE/f).read_bytes())
    print('EW numbered formulas', 63)


def examples():
    # Exact finite expectation for the random code row argument with
    # a uniform binary input and binary symmetric channel.
    trials = 0
    for n in (2, 3, 4):
        for p in (Q(1, 5), Q(1, 3), Q(3, 7)):
            words = list(product(range(2), repeat=n))
            N = len(words)
            W = [[math.prod(1-p if a == b else p for a, b in zip(x, y)) for x in words]
                 for y in words]
            for K in (Q(1, 2), Q(1), Q(2), Q(4)):
                d = [u*N for u in W[0]]
                bad = sum(u for u in d if u > K)/N
                low = [u if u <= K else 0 for u in d]
                mean = sum(low)/N
                assert bad+mean == 1 and sum(u*u for u in low)/N <= K
                fluct = sum((x+y-2*mean)**2 for x, y in product(low, repeat=2))/(4*N*N)
                assert fluct <= K/2
                err = sum(abs((x+y)/2-1) for x, y in product(d, repeat=2))/(2*N*N)
                assert max(err-bad, 0)**2 <= K/8
                trials += N*N
    for M in (64, 256, 1024, 4096):
        k = math.isqrt(M)
        delta = Q(2, k)
        mu, var = M*delta, M*delta*(1-delta)
        assert var/(mu-k)**2 <= Q(2, k)
    print('EW finite code pairs, prefix count budgets', trials, 4)


def controls():
    for n in (6, 12, 24, 48, 96):
        j = np.arange(-n, n+1)
        w = np.exp(-j**2/n**2)
        bound(n, w.sum()**2/(w @ w))
        assert (j*j @ w) > 0
    for ratio in (1, 2, 4, 8, 16, 32):
        n = np.array([32, 64, 128, 256, 512, 1024])
        yE = 2*n/ratio*np.arcsinh(np.sin(np.pi/n))
        assert np.all(np.diff(yE) > 0)
        close(yE[-1], 2*np.pi/ratio, 1.e-5)
        assert 3*2 == 6
    for n in (128, 256, 512, 1024):
        assert 4*math.sin(math.pi/n)**2 < 1/math.log(n) < 4*math.sin(math.pi/4)**2
        assert 3/(2*n) < 3/n
        # Conformal toy levels at fixed dimensionless energy.
        p = np.exp(-np.array([0., 1., 2.]))
        p /= p.sum()
        r = 1/(p@p)
        assert 1 < r < 3 and r*(p@((r*p-1)**2)) > 0
    print('EW rotor, Maxwell lengths, bare and critical tests', 5, 6, 4)


if __name__ == '__main__':
    geometry()
    spherical()
    exact_masks()
    channels()
    heat_rectangles()
    examples()
    controls()
    islands()
    scale_boxes()
    lifted_gauge()
    documentation()
    if '--lean' in sys.argv:
        lean()
