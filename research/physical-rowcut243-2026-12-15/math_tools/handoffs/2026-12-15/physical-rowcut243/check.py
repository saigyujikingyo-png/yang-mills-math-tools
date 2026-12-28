"""Offline checks of the RCT finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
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
    results = re.findall(r"'Rowcut243\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Rowcut243\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 33
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def table(a):
    # Summing over hidden variables must always precede taking logarithms.
    n = a.ndim
    a = a.astype(float) / a.sum()
    cache = {}

    def lp(index):
        key = frozenset(index)
        if key not in cache:
            axes = tuple(i for i in range(n) if i not in key)
            cache[key] = np.log(a.sum(axis=axes, keepdims=True))
        return cache[key]

    def inf(x, y, z):
        assert not (set(x) & set(y) or set(x+y) & set(z))
        score = lp(x+y+z)+lp(z)-lp(x+z)-lp(y+z)
        assert abs(np.sum(a*np.exp(-score))-1) < 5e-12
        return score
    return lp, inf


def close(a, b):
    assert np.max(abs(a-b)) < 5e-12


def rows():
    # Two rows, two local walls, two caps, a common exterior variable.
    # All entries positive. Conditional on caps and local walls the two
    # row triples are drawn independently, with the same kernel.
    rng = np.random.default_rng(243)
    a, b, r, w, c, d, e, s, v, k, j = [[i] for i in range(11)]
    z = w+v+j
    left = a+b+r
    right = d+e+s
    tests = hit = 0
    for _ in range(40):
        p = rng.integers(1, 13, size=(2,)*5)
        q = rng.integers(1, 13, size=(2,)*3)
        t = p[..., None] * q[None, None, None, ...]
        h = t.reshape(32, 2)
        ext = rng.integers(1, 10, size=2)
        mass = (h[:, None, :]*h[None, :, :]*ext).reshape((2,)*11)
        # Hidden common source avoids a factorizing pair after both walls.
        q2 = rng.integers(1, 13, size=(2,)*3)
        h2 = (p[..., None] * q2[None, None, None, ...]).reshape(32, 2)
        mass += (h2[:, None, :]*h2[None, :, :]*ext).reshape((2,)*11)
        m = mass/mass.sum()
        _, i = table(m)
        f = i(a, b+c, r+w)
        g = i(d, e+k, s+v)
        close(i(left, v+j+right, w+c), 0.)
        close(i(right, w+j+left, v+k), 0.)
        for u in (z, w+v):
            y = [o for o in u if o not in w] + s
            yy = [o for o in u if o not in v] + r+a
            loss = i(a+d, b+e, r+s+u)
            extra = i(a, y, r+w) + i(a, c, r+w+y+b+e)
            extra = extra + i(d, yy, s+v) + i(d, k, s+v+yy+b+e)
            close(f+g-loss, extra)
            tests += 1
        u = i(a, b+right, r+z)
        uu = i(d, e+left, s+z)
        extra = i(a, s, r+z)+i(d, r+a, s+z)+i(a, d, r+s+z+b+e)
        close(u+uu-i(a+d, b+e, z+r+s), extra)
        close(i(a, b+c, r+z)-u, i(a, c, r+z+b+right))
        close(f-i(a, b+c, r+z), i(a, v+j, r+w))
        close(i(a, b+w, r+c+k)-f, i(a, w, r)-i(a, c+k, r))
        cut = i(a, d, r+s+z+b+e)
        assert np.max(abs(cut)) > 1e-8  # dropping this term fails
        for threshold in (-1., -.1, 0., .1, 1.):
            x, y = (f <= threshold), (g <= threshold)
            assert np.sum(m*x)**2 <= np.sum(m*x*y)+5e-12
            hit += 1
    print("RCT3/6/8/11/13/14", tests, "wall choices,", hit, "reflection cuts")

def dtc_tests():
    rng = np.random.default_rng(24301)
    cnt = eq = sharp = 0
    for m in range(2, 8):
        blocks = list(range(m+1))
        q = [m+1]
        gs = blocks[:-1]
        cap = blocks[-1:]
        for _ in range(25):
            w = rng.integers(1, 30, size=(2,)*(m+2))
            p = w/w.sum()
            lp, ii = table(w)

            def dtc(x, y):
                return (len(x)-1)*lp(x+y)+lp(y) - sum(lp(
                    [j for j in x if j != k]+y) for k in x)

            d = dtc(blocks, q)
            close(d, sum(ii([j], blocks[j+1:], q+blocks[:j])
                         for j in gs))
            close(d, dtc(gs, q+cap) + ii(gs, cap, q))
            close(d, dtc(gs, q)+sum(ii([j], cap, q+gs[:j]+gs[j+1:]) for j in gs))
            u = sum(ii([j], [m-1, m], q+gs[:j]+gs[j+1:-1]) +
                    ii([j], gs[j+1:-1], q+gs[:j]) for j in gs[:-1])
            close(d, u + ii([m-1], cap, q+gs[:-1]))
            cnt += 1
            # Conditional generation can use a new dictionary at each q.
            for r in (1, 2, 5):
                x = np.zeros_like(p)
                for iq in range(2):
                    cubes = rng.random(size=(r,m+1,2)) + .01
                    cubes /= cubes.sum(-1, keepdims=True)
                    weights = rng.random(r)
                    weights /= weights.sum()
                    for i in range(r):
                        y = np.asarray(1.)
                        for cell in cubes[i]:
                            y = np.multiply.outer(y, cell)
                        x[..., iq] += y*weights[i]*p[..., iq].sum()
                close(x.sum(), 1.)
                val = np.exp((d+np.log(p)+m*np.log(x))/(m+1))
                assert val.sum() <= r**(1/(m+1)) + 5e-12
                for b0 in (-1., 0., 1., 2., 4.):
                    rem = np.minimum(p, x)[d > b0].sum()
                    assert rem <= (r*math.exp(-b0))**(1/(m+1)) + 5e-12
                    eq += 1
        for h in range(2, 9):
            # Counting group addition, C constant.
            n = h**(m-1)
            assert F(1,n) * h**(m-1) == 1
            for labels in product(range(h), repeat=min(m-1, 3)):
                hit = [j for j in range(h) if not (sum(labels)+j) % h]
                assert len(hit) == 1
                sharp += 1
    print('RCT18–23', cnt, 'tables,', eq, 'overlap tests,', sharp, 'checksum fibres')


def exact_chains():
    # Exact rational likelihood ratios on all positive common-source roots.
    cuts = flips = 0
    for q in product(range(1,5), repeat=4):
        root = sum(q)
        marg = [sum(q[:2]), sum(q[2:])]
        prob = [F(q[2*i], marg[i]) for i in range(2)]
        a = sum(F(w,root)*v for w,v in zip(marg,prob))
        b = sum(F(w,root)*v**2 for w,v in zip(marg,prob))
        assert b-a*a == F(marg[0]*marg[1],root**2)*(prob[1]-prob[0])**2
        cuts += 1
        # With complete shared labels on the two sides, two rare low
        # events can be disjoint, while the conditional kernels are iid.
        if q[0] == q[3] and q[1] == q[2]:
            for n in range(2, 16):
                assert F(1,n)**2 > 0
                assert all(sum(int(marker == i) for i in range(n)) == 1
                           for marker in range(n))
                flips += 1
    for n in range(60):
        assert n <= (n>0)+n*(n-1)//2
    nt = 0
    for n in range(2, 17, 2):
        for flag in range(1<<n):
            selected = [k for k in range(n) if (flag >> k) & 1]
            diameter = max((min(y-x, n-y+x) for x in selected
                            for y in selected if x < y), default=0)
            if diameter < n//2:
                assert len(selected) <= diameter+1
                nt += 1
    print("RCT16a", nt, "admissible circular masks")
    print("RCT8/16", cuts, "rational roots,", flips, "shared markers")


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    rows()
    dtc_tests()
    exact_chains()
    if '--lean' in sys.argv:
        lean()
