"""Exact layout checks and finite probability tests for FEN. No production inputs."""
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    source = Path(__file__).resolve().with_name('Audit.lean')
    core = source.parents[4] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    paths = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert paths and release == 'leanprover/lean4:v4.32.0'
    run = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                          '-DwarningAsError=true', str(source)], text=True,
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths))),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end='')
    run.check_returncode()
    expected = re.findall(r'^theorem (\w+)', source.read_text(), re.M)
    found = re.findall(r"'Fence243\.(\w+)' depends on axioms: \[(.*?)\]", run.stdout)
    found += [(n, '') for n in re.findall(
        r"'Fence243\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in found) == sorted(expected)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Quot.sound', 'Classical.choice'}
               for _, a in found)
    print('Lean', len(expected))


def close(x, y):
    assert np.max(np.abs(x - y)) < 1e-9


def at_most(x, y):
    assert np.max(x - y) < 1e-9


class Law:
    def __init__(self, p):
        self.p = p / p.sum()
        self.idx = set(range(p.ndim))
        self.cache = {}

    def log(self, s):
        key = frozenset(s)
        if key not in self.cache:
            assert key <= self.idx
            self.cache[key] = np.log(self.p.sum(
                axis=tuple(sorted(self.idx-key)), keepdims=True))
        return self.cache[key]

    def i(self, x, y, d):
        assert not (x & y or x & d or y & d)
        return self.log(x|y|d) + self.log(d) - self.log(x|d) - self.log(y|d)

    def dtc(self, groups, z):
        u = set.union(z, *groups)
        return (len(groups)-1)*self.log(u) + self.log(z) - sum(
            self.log(u-g) for g in groups)

    def mean(self, a):
        return (self.p*a).sum()


def tests():
    rng = np.random.default_rng(243)
    tables = atoms = crossings = 0
    for m in (2, 3, 4):
        for _ in range(10):
            x0, y0, x, y, r, extra = {0}, {1}, {0, 2}, {1, 3}, {4}, {5}
            z = x | y | r | extra
            g = [{6+2*j, 7+2*j} for j in range(m)]
            # Two added private readings, including one in the last column.
            c = list(g)
            c[0] = g[0] | {6+2*m}
            c[-1] = g[-1] | {7+2*m}
            f = set.union(r, *g)
            p = Law(np.exp(rng.normal(size=(2,)*(8+2*m))*2))
            tables += 1
            atoms += p.p.size
            i = p.i
            initial = i(x0, y0, f)
            full = i(x, y, f|extra)
            charge_t = i(x0, extra, f)-i(x0, extra, f|y0)
            charge_t = charge_t - (i(x-x0, y0, f|extra|x0)+i(x, y-y0, f|extra|y0))
            close(initial-full, charge_t)
            # In these arbitrary tables, bound the cut by the exact
            # log sup of its density ratio against its own two marginals.
            jt = i(x0|y0|f, extra, set()).max()
            at_most(p.mean(np.exp((initial-full-jt)/5)), 1)
            jcuts = []
            left = []
            for j, a in enumerate(g):
                # A split of every other column, chosen separately for each cut.
                l = x | {min(v) for v in g if v != a}
                unassigned = sorted((z|f)-a-l-y)
                l |= {k for k in unassigned if k in r|extra and rng.random() < .5}
                left.append(l)
                jcuts.append(i(l, (z|f)-l-a, set()).max())
            pairs = 0
            extra_d = 0
            for j, a in enumerate(g[:-1]):
                b = g[-1]
                d = (f-a-b)|extra
                al, bl = a & left[-1], b & left[j]
                ar, br = a-al, b-bl
                assert al and ar and bl and br
                cross = i(x|al|bl, y|ar|br, d)
                dij = i(a, b, d|x|y)
                pairs += dij
                sum_cuts = i(x|al, y|ar, d)+i(x|bl, y|br, d)
                correction = i(x, y, d)+i(al, bl, d|x)+i(ar, br, d|y)
                close(cross, dij+sum_cuts-correction)
                close(cross-full, i(al|bl, y|ar|br, d)+i(x, ar|br, d|al|bl))
                if j < m-2:
                    extra_d += i(a, set.union(*g[j+1:-1]), set.union(z, *g[:j]))
                crossings += 1
            dg, dc = p.dtc(g, z), p.dtc(c, z)
            close(dg, pairs+extra_d)
            hidx = tuple(sorted(p.idx-(z|f)))
            bound = (p.p*np.exp((dg-dc)/(m-1))).sum(axis=hidx)
            at_most(bound, p.p.sum(axis=hidx))
            bstar = sum(jcuts)+(m-2)*jcuts[-1]
            for score, cost, scale in (
                    ((m-1)*initial-dc, bstar+(m-1)*jt, 4*(m-1)),
                    ((m-1)*full-dg, bstar, 3*(m-1))):
                at_most(p.mean(np.exp((score-cost)/scale)), 1)
                # Explicit change of measure including the common term k_Z.
                q = Law(p.p*np.exp(score/scale))
                divergence = lambda s: q.mean(q.log(s)-p.log(s))
                change = q.mean(q.dtc(c, z)-dc)
                calc = (m-1)*divergence(p.idx)+divergence(z)-sum(
                    divergence(p.idx-v) for v in c)
                close(change, calc)
                at_most(q.mean(score-cost), scale*divergence(p.idx))
    print('finite laws', tables, 'atoms', atoms, 'crossed pairs', crossings)


def twisted():
    rng = np.random.default_rng(413)
    checked = 0
    for n in (4, 6, 8, 12):
        v = np.roll(np.eye(n), n//2, axis=1)
        for _ in range(5):
            a = rng.uniform(.01, 1, (n, n))
            k = a @ a.T
            k = k+v@k@v
            k /= np.linalg.eigvalsh(k)[-1]
            close(k@v, v@k)
            for s, t in ((1, 3), (2, 4), (5, 2)):
                u, w = np.linalg.matrix_power(k, s), np.linalg.matrix_power(k, t)
                z = np.trace(u@k@w@k@v)
                dw, du = np.sqrt(np.diag(w)), np.sqrt(np.diag(u))
                at_most(w@v, np.outer(dw, dw))
                at_most(u, np.outer(du, du))
                joint = np.einsum('ab,bc,cd,da->abcd', k, u, k, w@v)/z
                close(joint.sum(), 1)
                q = k * np.outer(dw, du)
                q /= q.sum()
                envelope = np.einsum('ab,cd->abcd', q, q.T)*np.trace(u)*np.trace(w)/z
                at_most(joint, envelope)
                checked += joint.size
    print('twisted positive entries', checked)


def matchings(start, stop):
    if start > stop:
        yield ()
        return
    for tail in matchings(start+1, stop):
        yield (start,)+tail
    if start < stop:
        for tail in matchings(start+2, stop):
            yield (start+1, start)+tail


def geometry():
    layouts = 0
    for n in (3, 4, 5, 8, 16, 64):
        for m in (2, 3, 5):
            # Units chosen so the slabs and wall extensions have integer width.
            period = 240*n*(m+1)
            h = period//n
            step = (period//2-h)//(m+1)
            delta = min(step, h)//8
            centers = h//2 + step*np.arange(1, m+1)
            radius = min(step, h)//10
            for sign in (-1, 1):
                def rad(t, x):
                    s = (x+sign*(t-h//2)) % period
                    return np.minimum(s, period-s)
                ends = np.arange(-delta, h+delta+1)
                assert max(rad(ends, 0)) < min(centers)-radius
                assert min(rad(ends, period//2)) > max(centers)+radius
                x = np.arange(period//2+1)
                high = np.zeros((m, len(x)), dtype=int)
                for t in range(0, period, h):
                    inside = abs(rad(t, x)[None, :]-centers[:, None]) < radius
                    assert inside.sum(axis=0).max() <= 1
                    high += inside
                assert high.max() < n and np.all(high.max(axis=1) > 0)
                layouts += 1
    # Coordinates in units of 1/32, top row at t=16, wall at x=64.
    a, b = ((0, 16), (16, 32)), ((0, 32), (16, 16))
    for sign, pair, other in ((-1, a, b), (1, b, a)):
        v, = {x+sign*t for t, x in pair}
        left, right = [sign*t for t in (0, 16)], [64+sign*t for t in (0, 16)]
        assert max(left) < v-1 < v+1 < min(right)
        assert min(x+sign*t for t, x in other) < v-2
        assert max(x+sign*t for t, x in other) > v+2
        assert max(right)-min(left) < 128
    # Entire eight-row skeleton in units of 1/64. Both signed cuts use
    # two cyclic slabs. The slabs may meet away from the read skeleton.
    edge_sets = [(32*i, x) for i in range(8) for x in range(129)]
    edge_sets += [(t, x) for x in (0, 128) for t in range(256)]
    def radius(x, t, sign):
        y = (x+sign*(t-16)) % 256
        return min(y, 256-y)
    for t, x in edge_sets:
        a = abs(radius(x, t, -1)-48)
        b = abs(radius(x, t, 1)-64)
        assert a+b >= 16
    for sign, center, lo, hi in [(-1, 48, 32, 64), (1, 64, 80, 48)]:
        assert radius(lo, 0, sign) == radius(hi, 32, sign) == center
        assert max(radius(0, t, sign) for t in range(-4, 37)) < center-2
        assert min(radius(128, t, sign) for t in range(-4, 37)) > center+2
    count = 0
    n0, n1 = 1, 1
    for m in range(2, 18):
        n0, n1 = n1, n0+n1
        if m < 3:
            continue
        seen = set()
        for pi in matchings(1, m):
            assert sorted(pi) == list(range(1, m+1))
            for j, pos in enumerate(pi, 1):
                sign = j-pos
                assert abs(sign) <= 1 and pos+sign == j
                assert max(0, sign) <= j-1
                assert m+1+min(0, sign) >= j+1
            seen.add(pi)
        assert len(seen) == n1
        count += n1
    print('FEN12 layouts', count)
    print('full layouts', layouts, 'crossing directions', 2, 'signed positions', len(edge_sets))


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    geometry()
    twisted()
    tests()
    if '--lean' in sys.argv:
        lean()
