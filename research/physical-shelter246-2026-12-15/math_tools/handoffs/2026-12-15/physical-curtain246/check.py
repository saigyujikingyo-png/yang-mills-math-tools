"""Reproduce finite CRN checks. No sampling from a Wilson ensemble."""
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Curtain246\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Curtain246\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 38
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b):
    err = np.max(np.abs(a-b))
    assert err < 3e-11, err


def table(keys, factors, rng):
    """Strictly positive binary table. Sum out unread keys before every log."""
    assert len(set(keys)) == len(keys) and set(keys) == set(''.join(factors))
    law = np.ones((2,) * len(keys))
    for f in factors:
        law *= rng.integers(1, 31, size=tuple(2 if k in f else 1 for k in keys))
    law /= law.sum()
    cache = {}

    def lp(s):
        k = frozenset(s)
        assert k <= set(keys)
        if k not in cache:
            cache[k] = np.log(law.sum(axis=tuple(i for i, a in enumerate(keys)
                                                if a not in k), keepdims=True))
        return cache[k]

    def info(s, t, z=''):
        assert len(set(s+t+z)) == len(s+t+z)
        score = lp(s+t+z) + lp(z) - lp(s+z) - lp(t+z)
        close(np.sum(law * np.exp(-score)), 1)
        return score
    return law, info


def five(info, q, left, right, x, y, l1, r1):
    return (info(left, right, q) + info(left, y+r1, q+right)
            + info(x+l1, right, q+left) + info(x, r1, q+left+right+y)
            + info(l1, y+r1, q+left+right+x))


def openings():
    # W,S and V,Z are walls in the middle, S,Z are their upper corners.
    # The two target holes A,T and two auxiliary holes B,R are at the flanks.
    # O is private to the return arc.
    rng = np.random.default_rng(24608)
    keys = 'XWSVZYPABHNTRKFCEQO'
    factors = ['XPABHWS', 'WSVZFCEQ', 'VZKYRTN', 'XYO']
    p, I = table(keys, factors, rng)
    d = I('A', 'BH', 'XPWS')
    e = I('A', 'WS', 'XP')
    cap = 'HSCEQZK'
    base = 'PABFRTN'
    score = I('X', 'Y', base+cap)
    t0 = base.replace('A', '')+cap
    t1 = t0.replace('T', '')
    mid = I('X', 'Y', t0)
    after = I('X', 'Y', t1)
    for a, x, y, f, h, w, cond, c0, c1 in (
            ('A', 'X', 'Y', 'P', 'BH', 'WS', t0, score, mid),
            ('T', 'Y', 'X', 'N', 'RK', 'VZ', t1, mid, after)):
        outer = ''.join(k for k in keys if k not in a+x+f+h+w)
        full = I(a, h+w+outer, x+f)
        close(full, I(a, w, x+f) + I(a, h, x+f+w))
        close(I(a, outer, x+f+w+h), 0)
        close(c0-c1, I(a, y, x+cond)-I(a, y, cond))
        extra = ''.join(k for k in keys if k not in a+x+y+cond)
        close(full, I(a, cond.replace(f, ''), x+f)
              + I(a, y, x+cond) + I(a, extra, x+cond+y))
    close(d+e, I('A', 'WSBH'+''.join(k for k in keys if k not in 'AXPWSBH'), 'XP'))

    # Replace the exterior law, including the distribution of the separator.
    p2, I2 = table(keys, factors[:1]+['WSVZFCEQKYRTNO'], np.random.default_rng(24608))
    assert np.abs(p2-p).sum() > 0.1
    close(I2('A', 'BH', 'XPWS'), d)
    # On the cap, only C and E are removed in the middle block.
    l, r = 'XPHWS', 'YNKVZ'
    dm = I('C', 'E', 'WSVZQ')
    close(dm, I('C', 'E', l+r+'Q'))
    top = I(l+'C', r+'E', 'Q')
    close(top, dm+I(l+'C', r, 'Q')+I(l, r+'E', 'Q')-I(l, r, 'Q'))
    last = I('X', 'Y', 'PN'+cap)
    close(top-last, five(I, 'Q', 'PCHS', 'NEKZ', 'X', 'Y', 'W', 'V'))
    m, q = 'BFR', 'PN'+cap
    close(after-last, I(m, 'X', q+'Y')-I(m, 'X', q))
    close(I(m, q+'XY'), I(m, q+'Y')+I(m, 'X', q+'Y'))
    assert np.max(np.abs(top-last)) > 0.01
    print(f'CRN8–14   {p.size:,} positive atoms, two orders, two exterior laws')


def inner_walls():
    # u,w are new cap corners, a,b,c form the inset cap, J surrounds M.
    rng = np.random.default_rng(24627)
    keys = 'XPLUuMJabcWwRNYO'
    factors = ['XPLUu', 'UuJabcWw', 'JM', 'WwRNY', 'XYO']
    count = 0
    for _ in range(3):
        p, I = table(keys, factors, rng)
        left, right = 'XPL', 'RNY'
        u, w, h, g = 'Uu', 'Ww', 'abc', 'Mabc'
        out = left+right+'uw'+h
        phi = I('M', 'J')
        psi = I('M', h, u+w)
        full = I('M', out)
        close(phi, full+I('M', 'J', out))
        close(psi+I('M', u+w), full+I('M', 'UW', out))
        close(I(g, left+right, u+w), 0)
        big = I(left+u, right+w, g)
        a1 = I('X', 'Y', g+'PLuwRN')
        ac, a0 = I(u, w, g), I(u, w, h)
        close(big-ac, I(left+u, right+w)-I(u, w)-I(left, g, u)-I(right, g, w))
        close(big-a1, five(I, g, 'PLu', 'wRN', 'X', 'Y', 'U', 'W'))
        for x, y, edge, rest in ((u, w, 'a', 'bc'), (w, u, 'c', 'ab')):
            xi = I('M', x, h+y)
            cost = I('M', edge, rest+x+y)
            close(ac-a0, xi-I('M', x, h))
            close(xi, I('M', x, rest+y)+cost-I('M', edge, rest+y))
            close(xi, psi-I('M', h, y)+I('M', x, y))
            assert np.max(np.abs(cost)) > 1e-3
        count += p.size
    print(f'CRN15,27–31   {count:,} positive atoms, two separators and both cap ends')


def cycle_budget(sigma):
    todo = set(range(len(sigma)))
    bound = 0
    while todo:
        i = min(todo)
        size = 0
        while i in todo:
            todo.remove(i)
            size += 1
            i = sigma[i]
        bound += size//2
    return bound


def occupancy():
    # z is an integer vector divided by 3. Check CRN19 and the squared
    # positive-part form of CRN20 with delta=1/3 by integer arithmetic.
    total, plain = 0, 0
    for r in range(1, 6):
        grid = list(product(range(4), repeat=r))
        for n in (1, 2, 4, 11):
            scale = 3**n
            lift = [scale-(3-t)**n for t in range(4)]
            for z in grid:
                q = sum(t*t*lift[t] for t in z)
                assert ((sum(z)**2*scale-r*q)*(n+2)**2
                        <= 36*r*r*scale)
                if n == 1:
                    assert r*r*q >= sum(z)**3
                plain += 1
            for s in permutations(range(r)):
                budget = cycle_budget(s)
                for z in grid:
                    bad = sum(t > 1 and z[j] <= 1 for t, j in zip(z, s))
                    assert bad <= budget
                    q = sum(t*t*lift[z[j]] for t, j in zip(z, s))
                    assert max(0, sum(z)-r-3*budget)**2*lift[1] <= r*q
                    total += 1
    print(f'CRN19–20   {plain:,} occupancy and {total:,} permuted exact tests')


def periodic():
    # K is a strictly positive, PSD symmetric transfer matrix. The involution
    # exchanges near-components, transposition reverses the right-hand box.
    p = np.kron(np.eye(2), np.ones((2, 2))/2)
    j = np.ones((4, 4))/4
    base = (np.eye(4)+p)/2
    mask = np.array([[1, 1, 0, 0], [0, 1, 1, 0],
                     [0, 1, 0, 1], [0, 1, 0, 0]], dtype=float)
    perm = [2, 3, 0, 1]
    target = base*mask
    zz = np.array([target[:2, :2].sum(), target[2:, 2:].sum()])/2
    close(zz, np.array([7/8, 1/8]))
    worst = 0
    count = 0
    for n in (1, 2, 3, 4):
        for spacing in (8, 16, 32, 48):
            g = spacing*n
            eps = 2.0**(-g)
            k = (1-eps)*base+eps*j
            assert np.min(k) > 0 and np.min(np.linalg.eigvalsh(k)) > 0
            a = k*mask
            close(k[np.ix_(perm, perm)], k)
            power = lambda m: np.linalg.matrix_power(k, m)
            denominator = np.trace(power(8*g))

            def read(b):
                z = a.copy()
                last = 0
                for t in range(n):
                    x = g+(2*t+1)*spacing
                    z = z @ power(x-last-1) @ b
                    last = x
                return np.trace(z @ power(4*g-last-2) @ a.T @ power(4*g))/denominator

            for flip in (False, True):
                b = a[np.ix_(perm, perm)] if flip else a
                actual = read(k)-read(k-b)
                zmid = zz[::-1] if flip else zz
                target = np.mean(zz**2*(1-(1-zmid)**n))
                assert abs(actual-target) < 20*(n+2)*(2.0**(-spacing)+8*g*eps)
                if spacing == 48:
                    worst = max(worst, abs(actual-target))
                count += 1
    assert worst < 1e-11
    print(f'CRN19   {count} positive periodic traces, final max error {worst:.3g}')


def swaps():
    # Exact rational test of CRN21–24 over all nonempty lower threshold sets.
    rng = np.random.default_rng(24621)
    atom_count, threshold_count = 0, 0
    for rows, cols in ((2, 2), (2, 3), (3, 3), (3, 4)):
        for trial in range(3):
            cells = tuple(product(range(rows), range(cols)))
            w = {ij: int(rng.integers(1, 61)) for ij in cells}
            if trial == 0:
                w = {(i, j): (i+1)*(j+1) for i, j in cells}
            p = {ij: F(t, sum(w.values())) for ij, t in w.items()}
            mu = [sum(p[i, j] for j in range(cols)) for i in range(rows)]
            nu = [sum(p[i, j] for i in range(rows)) for j in range(cols)]
            f = {(i, j): p[i, j]/(mu[i]*nu[j]) for i, j in cells}
            theta = {}
            for i, j in cells:
                m = sum(min(p[i, j]*p[a, b], p[i, b]*p[a, j]) for a, b in cells)
                theta[i, j] = m/p[i, j]
                assert 0 < theta[i, j] <= min(1, 1/f[i, j])
                atom_count += 1
            for d in set(theta.values()):
                low = sum(p[c] for c in cells if theta[c] <= d)
                for n in (1, 3, 12):
                    value = sum(p[c]*(1-theta[c])**n for c in cells)
                    assert low*(1-d)**n <= value <= low+(1-d)**n
                for k in set(f.values()):
                    event = {c for c in cells if theta[c] <= d and f[c] <= k}
                    if not event:
                        continue
                    mass = sum(p[c] for c in event)
                    acc = sum(p[c]*theta[c] for c in event)
                    v = {c: p[c] if c in event else F(0) for c in cells}
                    paired = sum(min(v[i, j]*v[a, b], v[i, b]*v[a, j])
                                 for i, j in event for a, b in event)
                    gram = sum(nu[j]*nu[b]*sum(
                        v[i, j]*v[i, b]/(mu[i]*nu[j]*nu[b]) for i in range(rows))**2
                               for j in range(cols) for b in range(cols))
                    assert mass**4 <= gram <= k*k*paired <= k*k*acc <= k*k*d*mass
                    assert mass**3 <= k*k*d
                    threshold_count += 1
    print(f'CRN21–24   {atom_count} exact atoms, {threshold_count} nonempty thresholds')


def counterexamples():
    # All strict subcollections independent, both end increments large.
    for n in (2, 3, 5, 7, 11):
        g = np.indices((n,)*5).sum(axis=0) % n == 0
        # Density w.r.t. uniform product, multiplied by n.
        w = np.where(g, n*(n-1)+1, 1)
        for axis in range(5):
            assert np.all(w.sum(axis=axis) == n*n)
        high_prob = F(int(w[g].sum()), n**6)
        assert high_prob == F(n-1, n)+F(1, n**2)

        # Positive, conditionally iid caps. K is hidden from A-to-cap tests.
        # prob(D=d | A,K,C) = (n(n-1) 1_{d=K+C*A} + 1)/n^2.
        a, k, c, d = np.indices((n,)*4)
        h = 1+n*(n-1)*((k+c*a-d) % n == 0).astype(np.int64)
        assert np.all(h.sum(axis=1) == n*n)
        joint = np.einsum('akcd,akef->acdef', h, h)
        assert np.all(joint == joint.transpose(0, 3, 4, 1, 2))
        a, c, d, e, f = np.indices((n,)*5)
        good = (c != e) & (((d-f)-(c-e)*a) % n == 0)
        den = np.broadcast_to(joint.sum(axis=0), joint.shape)
        alpha = F(n-1, n)**2
        ratio = 1-alpha+n*alpha
        assert np.all(joint[good]*n*ratio.denominator == den[good]*ratio.numerator)
        assert np.all(joint[c == e]*n == den[c == e])
        assert F(int(joint[good].sum()), int(joint.sum())) >= alpha*F(n-1, n)

        # A public fair coin chooses between an independent pair (theta=1)
        # and a noisy diagonal pair. Check the exact diagonal acceptance.
        matrix = np.eye(n, dtype=np.int64)*(n*(n-1))+1
        assert np.all(matrix.sum(axis=0) == n*n)
        accept = sum(min(int(matrix[0, 0]*matrix[i, j]),
                         int(matrix[0, j]*matrix[i, 0]))
                     for i, j in product(range(n), repeat=2))
        theta = F(accept, int(matrix[0, 0]*matrix.sum()))
        assert theta == F(n, n*(n-1)+1)
    print('CRN red team   5 alphabets, full support in all three examples')


def fixed_box():
    # Reversible kernels on a nonuniform probability space. Powers are exact.
    # A local randomized report, its conjugate by translation and its mirror.
    mu = np.array([F(1, 4), F(1, 4), F(1, 2)], dtype=object)
    pair = np.outer(mu, mu)
    sw = [1, 0, 2]
    rng = np.random.default_rng(24634)
    count = 0

    def k(s):
        return 1+(np.diag(1/mu)-1)*F(1, 2**s)

    def m(h):
        return h*mu

    for d, gs in product((1, 2, 5), ((1, 1, 2), (2, 4, 3), (1, 3, 5))):
        for trial in range(5):
            mask = rng.integers(1, 8, size=(3, 3)).astype(object)*F(1, 8)
            a = k(d)*mask
            b = a[np.ix_(sw, sw)]
            c = a.T
            z = (pair*a).sum()
            for h in (a, b, c):
                assert (pair*h).sum() == z and np.max(m(h).sum(axis=1)) <= 1
                assert np.max(m(h.T).sum(axis=1)) <= 1
            x, y, w = [k(t) for t in gs]
            trace = np.trace(m(a)@m(x)@m(b)@m(y)@m(c)@m(w))
            total = 3*d+sum(gs)
            assert np.trace(m(k(total))) == 1+F(2, 2**total)
            assert np.trace(m(k(d))@m(x)@m(k(d))@m(y)@m(k(d))@m(w)) == 1+F(2, 2**total)
            direct = sum(mu[i]*mu[j]*mu[l]*mu[r]*mu[s]*mu[t] *
                         a[i, j]*x[j, l]*b[l, r]*y[r, s]*c[s, t]*w[t, i]
                         for i, j, l, r, s, t in product(range(3), repeat=6))
            assert trace == direct
            short = k(trial+1)
            q = (pair*a*short.T).sum()
            for delta in (F(1, 3), F(3, 4), F(9, 10), F(5, 4)):
                loss = sum(pair[h < delta].sum() for h in (x, y, w))
                assert z**3 <= loss+trace/delta**3
                for cap in (F(1, 2), F(9, 8), F(2)):
                    tail = (pair*k(d)*np.maximum(short.T-cap, 0)).sum()
                    assert q <= tail+cap*z
                    assert max(0, q-tail)**3 <= cap**3*(loss+trace/delta**3)
                    count += 1
    print(f'CRN33–36   {count} exact finite-box comparisons')


def homogeneous():
    # w=1, s=1, alpha_2=1. Integer weights for independent binary
    # residuals with probabilities 3/4 and 1/4. Both closures use two faces.
    h = list(product(range(2), repeat=2))
    v = list(product(range(2), repeat=4))
    a = np.empty((4, 4, 16, 16), dtype=np.int64)
    for i, j, x, y in np.ndindex(a.shape):
        r = (h[j][0]+v[x][0]+v[y][1]) % 2
        t = (h[j][1]-h[i][0]+v[x][2]+v[y][3]) % 2
        a[i, j, x, y] = (3-2*r)*(3-2*t)
    temporal = a.reshape(16, 256) @ a.swapaxes(2, 3).reshape(16, 256).T
    spatial = a.reshape(16, 256).T @ a.swapaxes(0, 1).reshape(16, 256)
    assert np.all(temporal == (4*16)**2)
    assert np.all(spatial == (4*4)**2)

    # For longer words, each condition is tested as a span of row vectors
    # in the independent vertical letters, after *all* noise is fixed.
    checks = 0
    for modulus, w, s in product((2, 3, 5), (3, 4, 6), (1, 2, 3)):
        height = 2*s+3
        levels = range(1, s+2)
        index = dict(enumerate(product(range(w+1), range(height), levels, range(w+1))))
        pos = {val: key for key, val in index.items()}
        eye = np.eye(len(index), dtype=np.int64)

        def vertical(x, t, j, y):
            return eye[pos[x, t % height, j, y]]

        def horizontal(x, t, j, y):
            out = vertical(x, t-1, j, y)-vertical(x+1, t-1, j, y+1)
            if j > 2 or (j == 2 and 0 < y < w-1):
                out += horizontal(x, t-1, j-1, y)
            return out

        def spans(vec, given):
            pivots = {}
            for row in given+[vec]:
                x = row % modulus
                while x.any():
                    i = int(np.flatnonzero(x)[0])
                    if i not in pivots:
                        pivots[i] = x*pow(int(x[i]), -1, modulus) % modulus
                        break
                    x = (x-x[i]*pivots[i]) % modulus
            return not x.any()

        f = sum(horizontal(x, 0, 1, x) for x in range(1, w-1))
        g = sum(horizontal(x, s, s+1, x) for x in range(w))
        left = [vertical(0, t, j, y) for t, j, y in
                product(range(height), levels, range(w+1))]
        right = [vertical(w, t, j, y) for t, j, y in
                 product(range(height), levels, range(w+1))]
        wall_signal = sum(vertical(0, j-2, j, 0)-vertical(w, j-2, j, w)
                          for j in range(2, s+2))
        assert np.all(f == g-wall_signal)
        cap = [[horizontal(x, s, j, y) for j, y in product(levels, range(w))]
               for x in range(w)]
        full = sum(cap, [])
        assert spans(f, left+right+full)
        assert not spans(f, left+right)
        assert not spans(f, left+full) and not spans(f, right+full)
        for omit in range(w):
            assert not spans(f, left+right+sum(cap[:omit]+cap[omit+1:], []))
        checks += 4+w
    print(f'CRN39–41   {temporal.size+spatial.size:,} exact transfer entries, '
          f'{checks} conditional span checks')


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    assert __debug__, 'run without -O'
    openings()
    inner_walls()
    occupancy()
    periodic()
    swaps()
    fixed_box()
    counterexamples()
    homogeneous()
    if '--lean' in sys.argv:
        lean()
    print('CRN finite checks passed')


if __name__ == '__main__':
    main()

