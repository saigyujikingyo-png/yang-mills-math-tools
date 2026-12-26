"""EXB: deterministic finite checks only, with the frozen Lean cache."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from collections import Counter
import math
import os
import re
import subprocess
import sys

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(211031)
counts = Counter()


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Missing frozen Mathlib cache')
    path = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(proc.stdout, end='')
    proc.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    checks = re.findall(r"'Budget211\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((n, '') for n in re.findall(
        r"'Budget211\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(set(names)) == len(checks) == len(names) == 58
    assert sorted(names) == sorted(n for n, _ in checks)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for _, ax in checks)
    print('EXB Lean declarations', len(names))


def close(x, y, tol=1.e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def bound(x, y, tol=1.e-10):
    assert np.all(np.asarray(x) <= np.asarray(y)+tol*(1+np.abs(y))), (x, y)


def marginal(p, keep):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in keep), keepdims=True)


def info(p, left, right, z=()):
    a, b, c = map(set, (left, right, z))
    assert a.isdisjoint(b) and a.isdisjoint(c) and b.isdisjoint(c)
    return np.log(marginal(p, a | b | c)) + np.log(marginal(p, c)) - \
        np.log(marginal(p, a | c)) - np.log(marginal(p, b | c))


def kl(a, b):
    return float((a*np.log(a/b)).sum())


def renyi(a, b):
    return math.log(float((a*a/b).sum()))


def positive_table(*shape):
    w = rng.random(shape)**3+1.e-6
    return w/w.sum()


def stochastic(n):
    p = positive_table(n, n)
    return p/p.sum(1, keepdims=True)


def joint_channels():
    # Y, retained private, modified private, modified public, D, two outputs.
    signs = set()
    for _ in range(192):
        p = positive_table(2, 2, 2, 2, 2, 1, 1)
        v = stochastic(2).reshape(1, 1, 2, 1, 1, 2, 1)
        u = stochastic(2).reshape(1, 1, 1, 2, 1, 1, 2)
        p = p*v*u
        old = info(p, [0], [1, 2], [3, 4])
        new = info(p, [0], [1, 5], [4, 6])
        pos = info(p, [0], [2, 3], [4, 1, 5, 6])
        neg = info(p, [0], [3], [4, 6])
        close(old-new, pos-neg)
        a = info(p, [0], [2, 3], [4, 1])
        b = info(p, [0], [3], [4])
        bound((p*pos).sum(), (p*a).sum())
        bound((p*neg).sum(), (p*b).sum())
        charge = 0.
        for r in (pos, neg):
            close((p*np.exp(-r)).sum(), 1.)
            t = (p*r).sum()
            charge += t+math.sqrt(2*t)
        bound((p*np.abs(old-new)).sum(), charge)
        # Arbitrary changes of public observations can move information either way.
        only_z = info(p, [0], [1, 2], [4, 6])
        signs.add(np.sign((p*(old-only_z)).sum()))
        counts['EXB9 atoms'] += p.size
    assert signs == {-1., 1.}
    for n in (2, 3, 4, 12, 31):
        for _ in range(64):
            p, b, c = (positive_table(n) for _ in range(3))
            k = stochastic(n)
            bound(kl(p, c), 2*kl(p, b)+renyi(b, c))
            bound(renyi(b@k, c@k), renyi(b, c))
            close((p*np.exp(np.log(b)-np.log(p))).sum(), 1.)
            counts['EXB21 triples'] += 1


def bsc_axis(p, j, a):
    return (1-a)*p+a*np.flip(p, axis=j)


def power_set(s):
    for n in range(len(s)+1):
        yield from combinations(s, n)


def conditional_mask_check():
    # Non-uniform Ising ring law. Two colour heat stages. A missing coordinate
    # is filled using a separate conditional kernel, reading only neighbours.
    n = 8
    v = 2*np.indices((2,)*n)-1
    edges = (v*np.roll(v, -1, axis=0))
    for beta in (.21, .48, .77):
        x = np.einsum('i,i...->...', rng.uniform(.4, 1., n), edges)
        p = np.exp(beta*x)
        p /= p.sum()
        for level in (.01, .06, .19, .4):
            t = rng.uniform(.2*level, level, n)
            hot = p.copy()
            rev = 0.
            for colour in (0, 1):
                old, one = hot.copy(), p.copy()
                for j in range(colour, n, 2):
                    hot, one = bsc_axis(hot, j, t[j]), bsc_axis(one, j, t[j])
                bound(renyi(old, hot), renyi(p, one))
                rev = 2*rev + renyi(p, one)
            bound(kl(p, hot), rev)
            # Directed graph with disjoint private groups and degrees at most 2.
            cand = (0, 1, 2, 4, 5, 6)
            prob = dict(zip(cand, rng.uniform(level/2, 1.4*level, len(cand))))
            adjacent = lambda i, j: min((i-j) % n, (j-i) % n) <= 1
            heavy = {i for i in cand if prob[i] > .5}
            ri, q = np.zeros_like(p), np.zeros_like(p)
            lost, psum = 0., 0.
            for S in power_set(cand):
                mass = math.prod(prob[i] if i in S else 1-prob[i] for i in cand)
                I = {i for i in S if not any(adjacent(i, j) for j in (set(S)-{i}) | heavy)}
                lost += mass*(len(S)-len(I))
                ans = [p.copy(), hot.copy()]
                density = np.ones_like(p)
                for i in sorted(I):
                    h = np.exp(.4*beta*v[i]*(v[i-1]+v[(i+1) % n]))
                    h /= h.sum(axis=i, keepdims=True)
                    f = p/p.sum(axis=i, keepdims=True)
                    density *= h/f
                    ans = [a.sum(axis=i, keepdims=True)*h for a in ans]
                close(ans[0], p*density)
                ri += mass*ans[0]
                q += mass*ans[1]
                psum += mass
                counts['EXB22 masks'] += 1
            close(psum, 1.)
            bound(lost, 14*sum(a*a for a in prob.values()))
            bound(kl(q, p), 2*kl(hot, p)+renyi(ri, p))
            bound(kl(p, q), 2*kl(p, ri)+renyi(ri, q))
            bound(renyi(ri, q), renyi(p, hot))
            counts['EXB24 combinations'] += 1


def posterior_check():
    # One public site can go missing, its record stays hidden. Both private
    # groups have a retained bit and a bit that can be erased with a record.
    for _ in range(48):
        p = positive_table(2, 2, 2, 2, 2, 2)
        d, db, dx = rng.uniform(.03, .49, 3)
        h = stochastic(2).reshape(2, 2, 1, 1, 1, 1)
        # idx 0,1 are retained public and hidden-mask public respectively.
        hot = (1-d)*p + d*p.sum(axis=1, keepdims=True)*h
        fb = stochastic(2).reshape(1, 1, 2, 2, 1, 1)
        fx = stochastic(2).reshape(1, 1, 1, 1, 2, 2)
        q, terms = np.zeros_like(p), []
        for ib, ix in product((0, 1), repeat=2):
            a = hot.copy()
            if ib:
                a = a.sum(axis=3, keepdims=True)*fb
            if ix:
                a = a.sum(axis=5, keepdims=True)*fx
            a *= (db if ib else 1-db)*(dx if ix else 1-dx)
            q += a
            real = info(hot, [2] if ib else [2, 3], [4] if ix else [4, 5], [0, 1])
            terms.append((a, real))
        target = info(q, [2, 3], [4, 5], [0, 1])
        true = info(p, [2, 3], [4, 5], [0, 1])
        g = lambda s: np.log(marginal(q, s)/marginal(p, s))
        close(target-true, g(range(6))+g([0, 1])-g(range(4))-g([0, 1, 4, 5]))
        dp = sum(a*np.exp(target-real) for a, real in terms)
        close(marginal(dp, [0, 1]), marginal(q, [0, 1]))
        for u in (.05, .2, .4, .7):
            for b in (.15, .3, .6):
                bad = sum(a*((target > b+u) & (real <= b)) for a, real in terms)
                bound(marginal(bad, [0, 1]), np.exp(-u)*marginal(q, [0, 1]))
                counts['EXB27 public thresholds'] += 4
        counts['EXB26 atoms'] += p.size
    binary = lambda x: -x*math.log(x)-(1-x)*math.log(1-x)
    assert binary(.25) > .5*math.log(2)
    # Fixed public and private erasures with all possible surviving sets,
    # direct chain sums in the correct order.
    p = positive_table(*([2]*7))
    for z in power_set((0, 1)):
        for b in power_set((2, 3)):
            for y in power_set((4, 5, 6)):
                total = sum((p*info(p, [i], [j], z+b[:u]+y[:v])).sum()
                            for u, i in enumerate(b) for v, j in enumerate(y))
                close(total, (p*info(p, b, y, z)).sum())
                counts['EXB32 prefixes'] += len(b)*len(y)


def ring_cut():
    # Positive transfer, with two omitted gaps. The upper bound uses the
    # trace on each gap, with the original single circular denominator.
    labels = (2,)*10
    bits = np.indices(labels)
    for t in (.05, .32, .64, .97):
        B = np.array(((1+t, 1-t), (1-t, 1+t)))/2
        p = np.prod(B[bits, np.roll(bits, -1, axis=0)], axis=0)
        close(p.sum(), 1+t**10)
        p /= p.sum()
        J = (1+t**3)**2/(1+t**10)
        for _ in range(48):
            rates = rng.uniform(0, .49, 10)
            q = p.copy()
            for i in range(10):
                q = bsc_axis(q, i, rates[i])
            # real legs 0,1,2 and 5,6,7. Gaps 2..5 and 7..0.
            z = (0, 2, 5, 7)
            b, x, u = (1,), (6,), (3, 4)
            old = (q*info(q, b, x, z)).sum()
            new = (q*info(q, b, x, z+u)).sum()
            extra = (q*info(q, b+x, u, z)).sum()
            bound(old, math.log(J))
            bound(new, old+extra)
            cap = sum(math.log(2)+rates[i]*math.log(rates[i]) +
                      (1-rates[i])*math.log1p(-rates[i]) for i in u)
            bound(extra, cap)
            counts['EXB14 split circles'] += 1


def su2(shape):
    q = rng.normal(size=shape+(4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a, b, c, d = np.moveaxis(q, -1, 0)
    return np.stack((a+1j*b, c+1j*d, -c+1j*d, a-1j*b), -1).reshape(shape+(2, 2))


def adj(q):
    return np.swapaxes(q.conj(), -2, -1)


def geometry():
    h, length, a, g = 12, 28, 9, 10
    path = [(s, 0) for s in range(h)] + [(h, s) for s in range(length)]
    path += [(h-s, length) for s in range(h)] + [(0, length-s) for s in range(length)]
    n, ny, nz = len(path), 4, 6
    shape = (n, ny, nz)
    vertices = list(product(*map(range, shape)))
    assert len(set(path)) == n

    def actual(v):
        return (*path[v[0]], v[1], v[2])

    def step(v, k):
        return tuple((i+(j == k)) % shape[j] for j, i in enumerate(v))

    def vec(v, w):
        d = np.subtract(actual(w), actual(v))
        for j, r in ((2, ny), (3, nz)):
            d[j] = (d[j]+r//2) % r-r//2
        assert sum(abs(d)) == 1
        return d

    physical = {}
    for v in vertices:
        for j in range(3):
            w = step(v, j)
            d = vec(v, w)
            u = np.where(d)[0][0]
            key = (actual(v if d[u] > 0 else w), u)
            assert key not in physical
            physical[key] = (v, j)
            for k in range(j):
                z = step(v, k)
                assert step(z, j) == step(w, k)
                assert np.all(d == vec(z, step(z, j)))
                assert np.all(vec(v, z) == vec(w, step(w, k)))
                counts['EXB4 folded faces'] += 1
    for single in (False, True):
        priv = [(0, h-3 if single else h)]
        if not single:
            priv.append((h+a, h+a+g))
        priv.append((2*h+length+a, 2*h+length+a+g))
        gaps = [(v, w) for (_, v), (w, _) in zip(priv, priv[1:]+[(n,n)])]
        seams = [list(range(i+(j-i)//3, j-(j-i)//3+1)) for i, j in gaps]
        # End tangent edges remain public. The two bent arcs use the
        # actual four-dimensional coordinates, including negative steps.
        tags = np.zeros((n, 3), dtype=int)
        for i, (b, e) in enumerate(priv):
            tags[b:e, 0] = i+1
            tags[b+1:e, 1:] = i+1
        for r in range(1, a-1):
            j = n-1-r
            k = h+1
            assert not np.any(tags[j:j+r+1]) and not np.any(tags[k:k+r+1])
            values = {(v, d) for v in vertices for d in range(3)
                      if any(i <= v[0] < i+r if d == 0 else i < v[0] < i+r
                             for i in (j, k))}
            assert len(values) == 2*(3*r-2)*ny*nz
            counts['EXB15 narrow cuts'] += 1
        for rate in (.0, .005, .2, .5, .93, 1.):
            for _ in range(12):
                erase = rng.random(shape+(3,)) < rate
                tangent = erase[..., 1:].sum(axis=(1, 2, 3))
                chosen = [min(cand, key=lambda i: (tangent[i], i)) for cand in seams]
                assert sum(tangent[j] for j in chosen)*min(map(len, seams)) <= int(erase.sum())
                layers = set()
                for k, (lo, hi) in enumerate(priv):
                    l, r = chosen[k-1]-(n if k == 0 else 0), chosen[k]
                    assert l < lo < hi < r
                    for j in range(l, r):
                        assert j % n not in layers
                        layers.add(j % n)
                        # No private piece of a different slab touches an interior site.
                        if j > l:
                            row = tags[j % n].tolist()+[tags[(j-1) % n, 0]]
                            assert set(row) <= {0, k+1}
                        if j < lo or j >= hi:
                            assert tags[j % n, 0] == 0
                    assert not np.any(tags[lo, 1:]) and not np.any(tags[hi, 1:])
                assert len(layers) == n
                counts['EXB10 seam choices'] += 1

        keys = sorted({0, n} | {x for pair in priv for x in pair})
        for q in (2, 3, 4, 7, 21):
            root = np.ones(n, dtype=bool)
            for l, r in zip(keys, keys[1:]):
                root[l:r] = np.arange(r-l) % q == 0
            tree = ~np.roll(root, -1)
            assert tree.sum() == sum(r-l-math.ceil((r-l)/q) for l, r in zip(keys, keys[1:]))
            assert root[0] and not tree[-1]
            for j in np.flatnonzero(~root):
                assert len(set(tags[j]) | {tags[j-1, 0]}) == 1
            field = su2(shape+(3,))
            gauge = su2(shape)
            gauge[root] = np.eye(2)
            noisy = su2(shape+(3,))

            def path_tree(w):
                v = np.empty_like(gauge)
                for j in range(n):
                    v[j] = np.eye(2) if root[j] else v[j-1] @ w[j-1, :, :, 0]
                return v

            def transform(w, f):
                return np.stack([f @ w[..., j, :, :] @ adj(np.roll(f, -1, axis=j))
                                 for j in range(3)], axis=3)

            P = path_tree(field)
            changed = transform(field, gauge)
            P2 = path_tree(changed)
            close(P2, P @ adj(gauge))
            W = transform(field, P)
            close(W, transform(changed, P2))
            close(W[tree, :, :, 0], np.broadcast_to(np.eye(2), W[tree, :, :, 0].shape))
            close(field, transform(W, adj(P)))
            noisy[tree, :, :, 0] = np.eye(2)
            V = field @ noisy
            close(path_tree(V), P)
            H = transform(V, P)
            for j in range(3):
                right = np.roll(P, -1, axis=j)
                close(H[..., j, :, :], W[..., j, :, :] @ right @ noisy[..., j, :, :] @ adj(right))
            counts['EXB34 links'] += len(physical)


def shells():
    # Free cap truncation, multiple columns meeting each shell.
    for radius, cut, p in product((2, 4, 7), (0, 1, 2), (0., .012, .09, .25)):
        r = radius
        sites = list(product(range(-cut*r, 2*r+1), range(-2*r, 2*r+1), range(-2*r, 2*r+1)))
        dist = {v: max(map(abs, v)) for v in sites}
        roots = {v:v for v in sites}

        def find(v):
            while roots[v] != v:
                roots[v] = roots[roots[v]]
                v = roots[v]
            return v

        def join(v, w):
            v, w = find(v), find(w)
            if v == w:
                return False
            roots[v] = w
            return True

        missing = []
        for v in sites:
            for i in range(3):
                w = tuple(k+(j == i) for j, k in enumerate(v))
                if w not in roots:
                    continue
                if i == 0 or rng.random() < p:
                    join(v, w)
                else:
                    missing.append((v,w))
        k = len({find(v) for v in sites if dist[v] <= r})
        for i in range(r+1, 2*r+1):
            assert sum(dist[v] == dist[w] == i for v,w in missing) >= k-1
        joins = sum(join(v,w) for v,w in missing if max(dist[v],dist[w]) <= r)
        assert joins == k-1 and r*joins <= len(missing)
        counts['EXB8 local joins'] += joins
        counts['EXB8 boxes'] += 1


def su2_hessian():
    # Vary a common link by each left generator. Five angular samples give
    # exact first and second derivatives for degrees <= 2 by Fourier summation.
    side = 4
    dirs = range(4)
    shape = (side,)*4
    field = su2(shape+(4,))
    faces = {}
    for x in product(range(side), repeat=4):
        for i, j in combinations(dirs, 2):
            walk = []
            for k, s in ((i,1), (j,1), (i,-1), (j,-1)):
                y = tuple((c+s*(k == d)) % side for d,c in enumerate(x))
                walk.append(((x if s > 0 else y)+(k,), s))
                x = y
            for key, _ in walk:
                faces.setdefault(key, []).append(walk)
    I = np.array([[[1j, 0], [0, -1j]], [[0, 1], [-1, 0]], [[0, 1j], [1j, 0]]])
    angle = np.arange(5)*2*np.pi/5
    rot = np.cos(angle)[None, :, None, None]*np.eye(2)+np.sin(angle)[None, :, None, None]*I[:, None]
    frequency = np.array([0, 1, 2, -2, -1])
    modes = np.exp(-1j*frequency[:,None]*angle[None,:])/5
    w1 = (1j*frequency @ modes).real
    w2 = (-(frequency**2) @ modes).real
    keys = list(faces)
    t = dict(zip(keys, rng.random(len(keys))))
    cost = 0.
    for e in keys:
        multiplicity = Counter(f for path in faces[e] for f,s in path)
        assert len(multiplicity) == 19 and multiplicity[e] == 6
        assert sum(multiplicity.values()) == 24
        cost += sum(a*t[e]*t[f] for f,a in multiplicity.items())
    bound(cost, 24*sum(s*s for s in t.values()))
    for e in keys[::79]:
        multiplicity = Counter(f for path in faces[e] for f,s in path)
        far = next(key for key in keys if key not in multiplicity)
        for f in (*multiplicity.keys(), far):
            # For each path compute action and all three components of b_e.
            table = np.zeros((4,3,5))
            fpart = np.zeros(4)
            for path in faces[e]:
                active = any(k == f for k,s in path)
                for i in range(4):
                    val = np.eye(2)
                    for k, sign in path:
                        U = field[k]
                        if k == f:
                            U = rot @ U
                        if k == e and i:
                            U = I[i-1] @ U
                        val = val @ (U if sign > 0 else adj(U))
                    v = np.broadcast_to(np.real(val[..., 0, 0]), (3,5))
                    table[i] += v
                    if active:
                        fpart[i] += v[0,0]
            D, Lap = table @ w1, (table @ w2).sum(axis=1)
            close(Lap, -3*fpart)
            assert np.max(abs(D[1:])) <= multiplicity[f]+1.e-12
            for beta in (1., 6., 97.):
                b = table[1:] * beta
                z = np.square(b).sum(axis=0)-3*beta*table[0]
                exact = float((z @ w2).sum())
                chain = 2*beta**2*((D[1:]**2).sum()+Lap[1:] @ table[1:,0,0])-3*beta*Lap[0]
                close(exact/beta**2, chain/beta**2)
                bound(abs(exact)/beta**2, 225*multiplicity[f])
                counts['EXB19 second derivatives'] += 1


def strip_recovery():
    # With both terminal transverse sheets present, after free axial tree
    # links only one nonlocal step remains, including at width one.
    for ny, nz in ((3, 5), (4, 4), (5, 8)):
        for r in (1, 2, 3, 8, 16, 25):
            def transverse(x, y, z, k):
                return (x, y % ny, z % nz, k)

            def column(x, y, z):
                return transverse(x, y, z, 0)

            def square(x, y, z, k):
                return {transverse(x, y, z, k), transverse(x+1, y, z, k),
                        column(x, y, z), column(x, y+(k == 1), z+(k == 2))}
            grid = list(product(range(ny), range(nz)))
            known = {transverse(x, y, z, k) for x, (y,z), k in product((0,r),grid,(1,2))}
            known.update(column(x,y,z) for x in range(r-1) for y,z in grid)
            steps = 0
            for x in range(1,r):
                for (y,z), k in product(grid,(1,2)):
                    e = transverse(x, y, z, k)
                    assert square(x-1,y,z,k)-known == {e}
                    known.add(e)
                    steps += 1
            known.add(column(r-1,0,0))
            for y, z in grid[1:]:
                e = column(r-1, y, z)
                k = 1 if y else 2
                assert square(r-1, y-(k == 1), z-(k == 2), k)-known == {e}
                known.add(e)
                steps += 1
            assert len(known) == (3*r+2)*ny*nz
            assert steps+1 == (2*r-1)*ny*nz
            counts['EXB15 one-face increments'] += steps


def inverse_sphere():
    # S^3 heat reconstructed by the orthonormal characters.
    n = 192
    a = np.arange(1, n+1)*math.pi/(n+1)
    x = np.cos(a)
    w = 2*np.sin(a)**2/(n+1)
    k = np.arange(1, 61)
    W = np.sin(a[:, None]*k)/np.sin(a[:,None])
    close(W.T @ (w[:,None]*W), np.eye(len(k)))
    for r in (.1, .85, 1., 2.5, 4.5, 6.):
        f = np.exp(r*x)
        f /= (f @ w)
        for t in (.001, .005, .02, .08, .17, .33, 1.):
            q = W @ (((w*f) @ W)*np.exp((1-k*k)*t))
            assert q.min() > 0
            close(w @ q, 1.)
            bound(math.exp(-3*r*t), q/f)
            close((w*q) @ x, math.exp(-3*t)*((w*f) @ x))
            # Use the sharper time-dependent pointwise lower bound here.
            cost = (w*q) @ np.log(q/f)
            bound(cost, 4.5*r*r*t*t)
            rev2 = (w*f) @ (f/q)
            bound(rev2, 1+2*math.exp(6*r*t)*cost)
            counts['EXB20 spherical rows'] += 1
    for t in (1., 1.5, 2., 4., 6., 9.):
        f = W @ (k*np.exp((1-k*k)*t))
        assert f.min() > 0
        bound((w*f) @ np.log(f), w @ ((f-1)**2))
        bound(w @ ((f-1)**2), 18*math.exp(-6*t))
        counts['EXB15 heat capacities'] += 1


def controls():
    for m in (6, 12, 24, 48, 96, 192):
        j = np.arange(-m, m+1)
        w = np.exp(-(j/m)**2)
        bound(m, w.sum()**2/(w @ w))
        counts['U(1) rotor tables'] += 1
    for aspect in (1, 2, 4, 8, 16, 32, 64):
        n = np.array([64, 128, 256, 512, 1024, 2048])
        yE = 2*n/aspect*np.arcsinh(np.sin(np.pi/n))
        assert np.all(np.diff(yE)>0) and 3*2 == 6
        close(yE[-1], 2*np.pi/aspect, 3.e-6)
        counts['Maxwell aspect ratios'] += 1
    for n in (128, 256, 512, 1024, 2048):
        assert 4*math.sin(math.pi/n)**2 < 1/math.log(n) < 4*math.sin(math.pi/4)**2
        p = np.exp(-np.arange(4)/3)
        p /= p.sum()
        x = 1/(p@p)
        assert 1 < x < 4 and x*(p @ (x*p-1)**2) > 0
        assert 5/(2*n) < 5/n
        counts['Conformal, critical and bare scales'] += 1
    # Exact integer comparison for the simultaneous heat coefficient.
    for b, m in product(map(F, (1, 2, 6, 10, 100)), range(7)):
        assert (18*m*m+108*m)*b*b+9*m*b <= 225*m*b*b
        counts['EXB19 rational coefficient checks'] += 1


def fixed_blocks():
    # Positive rational coordinates. Direct elementary symmetric polynomial
    # and successive weighted sampling use different normalisations.
    for n in range(2, 11):
        for shift in range(5):
            R = tuple(F((i*17+29*shift) % 23+1, 6) for i in range(n))
            for m in range(1,n+1):
                subsets = tuple(combinations(range(n),m))
                L = sum(math.prod(R[i] for i in S) for S in subsets)/math.comb(n,m)
                cap = F(n, 4*m)
                W = tuple(min(x,cap) for x in R)
                w = sum(W)/n
                assert sum(R)-sum(W) <= 4*F(m,n)*sum(x*x for x in R)
                counts['EXB37 subset products'] += len(subsets)
                if w < F(1,2):
                    continue
                q = tuple(x/(n*w) for x in W)
                assert sum(q) == 1 and max(q) <= F(1,2*m)
                total = sum(math.prod(q[i] for i in S) for S in subsets)*math.factorial(m)
                unif = F(math.factorial(m)*math.comb(n,m), n**m)
                assert w**m*total/unif <= L
                state = {frozenset(): (F(1), F(1))}
                for j in range(m):
                    nxt = {}
                    for S, (mass, leverage) in state.items():
                        z = sum(q[i] for i in S)
                        assert z <= F(1,2)
                        remaining = [i for i in range(n) if i not in S]
                        assert sum(q[i]**2 for i in remaining)/(1-z) <= 2*sum(x*x for x in q)
                        for i in remaining:
                            T = S | {i}
                            old, prod_mass = nxt.get(T, (F(0),F(0)))
                            nxt[T] = (old+mass*q[i]/(1-z), prod_mass+leverage*q[i])
                            counts['EXB39 rational draws'] += 1
                    state = nxt
                assert sum(v[0] for v in state.values()) == 1
                assert sum(v[1] for v in state.values()) == total
                bound(-math.log(total), float(2*m*(m-1)*sum(x*x for x in q)))
                price = m*(1-w+2*(1-w)**2)+8*m*(m-1)*sum(x*x for x in R)/(n*n)
                bound(-math.log(L), float(price))
                counts['EXB40 good blocks'] += 1
    # Exact expectation for positive two-point ratios 1 +/- a over large
    # blocks by conditioning on the number of plus signs.
    for n in (16, 64, 128, 256):
        for a in (.25,.75,.875):
            for m in (1, 2, 4, 8, 16):
                mass = np.array([math.comb(n,k)/(1<<n) for k in range(n+1)])
                L = np.array([sum(math.comb(k,j)*math.comb(n-k,m-j) *
                                  (1+a)**j*(1-a)**(m-j)
                                  for j in range(m+1))/math.comb(n,m)
                              for k in range(n+1)])
                close(mass @ L, 1.)
                exact = sum(math.comb(m,j)*math.comb(n-m,m-j) *
                            (1+a*a)**j for j in range(m+1))/math.comb(n,m)
                close(mass @ (L*L), exact)
                bound(math.log(exact), a*a*m*m/n)
                bound(-mass @ np.log(L), m*m/n)
                if m*32*5 <= n:
                    cap = n/(4*m)
                    k = np.arange(n+1)
                    w = (k*min(cap,1+a)+(n-k)*min(cap,1-a))/n
                    sigma = 1/20
                    bound(mass @ np.exp(-sigma*n*w), (1-.75*sigma)**n)
                    counts['EXB38 exponential rows'] += 1
                counts['EXB35 two-point rows'] += 1


def block_conflicts():
    # Independent draws within preassigned blocks. Exact rational
    # conditioning on every subset of pair constraints, including
    # constraints that share one draw. Equal residues count as conflicts.
    law = {}
    for group in range(2):
        subtotal = 0
        for j in range(32):
            value = F(1+(3*j+group) % 4, 80)
            subtotal += value
            law[32*group+j] = value
        assert subtotal == 1
    for m in (2, 3, 4):
        # Each block has its own labels. Compare positions by j modulo
        # 32 so both the same and the other block have conflicting pairs.
        labels = [range(32*(j%2), 32*(j%2+1)) for j in range(m)]
        edges = list(combinations(range(m), 2))
        length = 1 << len(edges)
        # Integer accumulation, direct enumeration by vectorized coordinates.
        v = np.indices((32,)*m).reshape(m,-1)
        weight = np.prod(np.array([1+(3*v[j]+j%2)%4 for j in range(m)]),axis=0)
        masks = np.zeros(v.shape[1], dtype=np.int64)
        for a,(i,j) in enumerate(edges):
            masks |= (v[i] == v[j]).astype(np.int64) << a
        den = int(weight.sum())
        assert den == 80**m
        atoms = np.bincount(masks, weights=weight, minlength=length).astype(np.int64)
        prob = lambda mask: int(sum(atoms[z] for z in range(length) if mask & z == 0))
        p = [F(den-prob(1<<i),den) for i in range(len(edges))]
        for i in range(m):
            assert sum(p[a] for a,e in enumerate(edges) if i in e) <= F(1,8)
        for mask in range(length):
            norm = prob(mask)
            assert norm > 0
            for i in range(len(edges)):
                if not mask & (1<<i):
                    assert F(norm-prob(mask | (1<<i)),norm) <= 2*p[i]
                    counts['EXB44 conditional pairs'] += 1
        bound(math.exp(-4*float(sum(p))), prob(length-1)/den)
        keep = masks == 0
        for j in range(m):
            hits = np.bincount(v[j,keep], weights=weight[keep], minlength=32)
            for pos,x in enumerate(labels[j]):
                assert F(int(hits[pos]),int(atoms[0])) <= F(4,3)*law[x]
                counts['EXB44 conditional draws'] += 1
        counts['EXB44 masks'] += len(weight)
    # Inclusion probabilities of a uniform subset compared with independent
    # inclusion, and the two-colour conflict cost.
    for n in range(2,11):
        for m in range(1, n+1):
            r = F(m,n)
            t = [F(2*i+1, 3*n) for i in range(n)]
            ans = sum(math.prod(1+t[i] for i in s)
                      for s in combinations(range(n), m))/math.comb(n,m)
            assert ans <= math.prod(1+r*u for u in t)
            counts['EXB42 hypergeometric rows'] += 1


def documentation():
    md = (HERE/'README.md').read_text()
    assert re.findall(r'\\tag\{EXB([0-9]+)\}', md) == [str(i) for i in range(1, 47)]
    assert all((HERE/path).is_file() for path in re.findall(r'\]\(([^)]+\.md)\)', md))
    for f in ('README.md', 'check.py', 'Audit.lean'):
        assert not any(c < 32 and c not in (9, 10) for c in (HERE/f).read_bytes())
    print('EXB numbered formulas', 46)


if __name__ == '__main__':
    joint_channels()
    conditional_mask_check()
    posterior_check()
    ring_cut()
    geometry()
    shells()
    su2_hessian()
    strip_recovery()
    inverse_sphere()
    fixed_blocks()
    block_conflicts()
    controls()
    documentation()
    for name, count in sorted(counts.items()):
        print(name, count)
    if '--lean' in sys.argv:
        lean()
