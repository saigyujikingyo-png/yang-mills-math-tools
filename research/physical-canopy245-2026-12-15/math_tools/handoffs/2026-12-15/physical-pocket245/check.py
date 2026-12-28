"""PKT finite checks. Optional direct Lean invocation in the existing cache."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def lean():
    source = Path(__file__).resolve().with_name('Audit.lean')
    core = source.parents[4] / 'VerifiedCore'
    toolchain = (core / 'lean-toolchain').read_text().strip()
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    if not libs or toolchain != 'leanprover/lean4:v4.32.0':
        raise RuntimeError('Lean 4.32.0 and the existing Mathlib cache are required')
    proc = subprocess.run(['elan', 'run', toolchain, 'lean', '-j2',
                           '-DwarningAsError=true', str(source)],
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end='')
    proc.check_returncode()
    expected = re.findall(r'^theorem (\w+)', source.read_text(), re.M)
    got = re.findall(r"'Pocket245\.(\w+)' depends on axioms: \[(.*?)\]", proc.stdout)
    got += [(n, '') for n in re.findall(
        r"'Pocket245\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert expected and sorted(n for n, _ in got) == sorted(expected)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in got)
    print('Lean', len(expected))


def maps(n):
    """Uniform half-matchings, with n as the undefined sentinel."""
    for rows in combinations(range(n), n//2):
        for cols in permutations(range(n), n//2):
            table = [n]*(n+1)
            for i, j in zip(rows, cols):
                table[i] = j
            yield tuple(table)


def close(a, b):
    assert np.allclose(a, b, rtol=2e-11, atol=2e-11)


def transfers():
    cases = matrix_cases = 0
    for n in (2, 4, 6):
        tables = list(maps(n))
        cases += len(tables)
        counts = np.zeros((n*n, n*n), dtype=np.int64)
        for t in tables:
            valid = [i for i in range(n) if t[i] < n]
            for a, b in product(valid, repeat=2):
                counts[n*a+b, n*t[a]+t[b]] += 1
        # Kernels are matrices in the normalized counting L2 basis.
        diag = np.eye(n).ravel()
        d, o = diag/n**.5, (1-diag)/(n*(n-1))**.5
        outer = np.outer
        proj = outer(d, d)+outer(o, o)
        hard = 4*counts/len(tables)
        close(hard, 2*outer(d, d)+(n-2)/(n-1)*outer(o, o))
        for eps, which, alpha in product((0., .01, .05), (0, 1), (0., .5, 1.)):
            g = np.diag([eps+(1-eps)*n*(z[which] == 0)
                         for z in product(range(n), repeat=2)])
            regular = (1-eps)**2*hard+(2*eps-eps**2)*np.ones_like(hard)/n**2
            special = (1-alpha)*regular+alpha*g@regular@g
            close(proj@g@proj, proj)
            close(proj@special@proj, regular)
            close(regular@special@regular, np.linalg.matrix_power(regular, 3))
            for x in (regular, special):
                assert np.linalg.eigvalsh(x).min() >= -1e-10
            for width in (2, 3, 5, 8):
                # Traces of powers test spectral multiplicities as well.
                circle = special@np.linalg.matrix_power(regular, width-1)
                for power in (1, 2, 3):
                    close(np.trace(np.linalg.matrix_power(circle, power)),
                          np.trace(np.linalg.matrix_power(regular, width*power)))
                matrix_cases += 1
    print('PKT transfer', cases, 'tables,', matrix_cases, 'step/length choices')


def closed_rows():
    # Exact full row enumeration.  A projected pin is on edge number one.
    n, w = 4, 3
    tables = list(maps(n))
    den = len(tables)**w
    v2 = vw = w2 = 0
    hist = Counter()
    for a, b, c in product(tables, repeat=w):
        cycles = pinned = 0
        for i in range(n):
            u, v = a[i], b[a[i]]
            if c[v] == i:
                cycles += 1
                pinned += int(u == v == 0)*n*n
        v2 += cycles**2
        vw += cycles*pinned
        w2 += pinned**2
        hist[sum(c[b[a[i]]] != n for i in range(n))] += 1
    # X density v(X) is 2**w times the number of closed paths.
    e = F(4**w, den)
    lam = F(n-2, n-1)
    z = 2**w+lam**w
    assert e*v2 == e*vw == z
    assert e*w2 > z
    assert sum(hist.values()) == den
    m2 = F(sum(h*h*f for h, f in hist.items()), den)
    assert F(4**w, n*n)*m2 == F(2**w, n)+F(n-1, n)*lam**w
    assert F(sum(h*f for h, f in hist.items()), den) == F(n, 2**w)
    # With a public fair switch, the two time vectors are not proportional.
    assert e*(v2+w2)/2 > e*vw
    print('PKT circle', den, 'horizontal triples, exact <v,w> = <v,v> =', z)


def two_windows():
    # Fix both endpoint letters and the reported middle table. Integrating
    # an omitted return edge gives one. The cap is an independent row.
    n = 4
    tables = list(maps(n))
    by_pair = {(a, b): [j for j, f in enumerate(tables) if f[a] == b]
               for a, b in product(range(n), repeat=2)}
    assert all(len(ids) == len(tables)//(2*n) for ids in by_pair.values())
    tested = [0, 0]
    atoms = [0, 0]
    for l, r, f, bit in product(range(n), range(n), tables, (0, 1)):
        joint = Counter()
        for i in range(n):
            j = f[i]
            if j == n or (bit and (i or j)):
                continue
            for a, b in product(by_pair[l, i], by_pair[j, r]):
                joint[a, b] += 1
        if not joint:
            continue
        mass = sum(joint.values())
        ma, mb = Counter(), Counter()
        for (a, b), m in joint.items():
            ma[a] += m
            mb[b] += m
        # All four true marginals, including the public table's mass.
        for (a, b), m in joint.items():
            assert m*mass == (1 if bit else n//2)*ma[a]*mb[b]
        tested[bit] += 1
        atoms[bit] += len(joint)
    assert tested == [1152, 144]
    print('PKT split', tested, 'off/on reports,', atoms, 'conditional atoms')


def masks():
    # A two-edge hole whose only private vertex supplies two pads. With a
    # repeated selector the observed mask lies on the graph of the flip.
    vals = list(product(range(2), repeat=3))
    mod = lambda x, y: tuple((a+b) % 2 for a, b in zip(x, y))
    flip = lambda x: (x[1], x[0], x[2])
    tests = 0
    for x, y in product(vals, repeat=2):
        for i, j in product(range(2), repeat=2):
            hist = Counter()
            for p in product(vals, repeat=2):
                u, v = mod(x, flip(p[i])), mod(y, p[j])
                hist[u, v] += 1
                assert flip(u) == mod(flip(x), p[i])
                tests += 1
            assert len(hist) == (8 if i == j else 64)
            assert max(hist.values()) == (8 if i == j else 1)
    print('PKT masks', tests, 'pad/selector checks')


def reflection():
    cases = 0
    # Scaled multiples of 1/8 on a circle of length 4. Test both short
    # sides, the shared cap case, and the positive return gap.
    for h in range(1, 9):
        for s in range(h, 16):
            for u, v in product(range(16-s), range(h, s+1)):
                j, k = 2*s, 16+s
                assert -u > k-32 and v <= s
                assert (j-v, j+u) == (2*s-v, 2*s+u)
                assert j+u < k and h <= j-h
                arc = set(range(-u, j+u+1))
                wi = set(range(-u, v+1))
                wj = set(range(j-v, j+u+1))
                assert not (arc-wi) & set(range(k-32, h+1))
                assert not (arc-wj) & set(range(j-h, k+1))
                cases += 1
    print('PKT reflection', cases, 'integer arc placements')


def chain():
    # Variables A,B,P,C,D,M,N,H,O,R. R is the row suffix. C is the near part of the left wall,
    # M its far part; D,N are the corresponding right-wall parts.
    rng = np.random.default_rng(245)
    p = rng.integers(1, 32, size=(2,)*10).astype(np.int64)
    # O models the rest of the full cap. Make it depend on the full walls.
    den = list('ABPCDMNHRO')
    p = p.sum(axis=-1, keepdims=True)*rng.integers(
        1, 8, size=(1, 1, 1, 2, 2, 2, 2, 1, 1, 2))
    marginals = {}
    def marginal(s):
        key = frozenset(s)
        if key not in marginals:
            drop = tuple(i for i, k in enumerate(den) if k not in key)
            marginals[key] = p.sum(axis=drop, keepdims=True).astype(object)
        return marginals[key]
    def info(y, q):
        return (marginal('A'+y+q)*marginal(q),
                marginal('A'+q)*marginal(y+q))
    # O is screened by the full walls. Cross multiply using Python integers.
    short = info('BHO', 'PRCD')
    whole = info('BH', 'PRCDMN')
    charge = info('M', 'PC')
    other = info('RDN', 'PCM')
    before = info('RD', 'PC')
    after = info('MN', 'PCRDBHO')
    left = short[0]*before[0]*after[0]*whole[1]*charge[1]*other[1]
    right = short[1]*before[1]*after[1]*whole[0]*charge[0]*other[0]
    assert np.array_equal(left, right)
    print('PKT conditional chain', p.size, 'positive joint atoms')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    if not __debug__:
        raise RuntimeError('This script requires Python assertions')
    transfers()
    closed_rows()
    two_windows()
    masks()
    reflection()
    chain()
    if '--lean' in sys.argv:
        lean()
