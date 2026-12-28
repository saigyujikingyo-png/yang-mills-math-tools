"""Finite PRN checks, with optional direct Lean invocation using the local cache."""
from fractions import Fraction
from itertools import combinations, permutations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from scipy.special import ive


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
    got = re.findall(r"'Prune244\.(\w+)' depends on axioms: \[(.*?)\]", proc.stdout)
    got += [(n, '') for n in re.findall(
        r"'Prune244\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert expected and sorted(n for n, _ in got) == sorted(expected)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in got)
    print('Lean', len(expected))


def close(a, b, tol=2e-11):
    assert np.max(np.abs(a-b)) < tol


def forests():
    # Count redundant edges by disjoint-set union after both caps are punctured.
    total = sparse = 0
    for width in range(2, 8):
        full = (1 << width)-1
        for upper, lower in product(range(full+1), repeat=2):
            parent = {}

            def find(i):
                parent.setdefault(i, i)
                while parent[i] != i:
                    i = parent[i]
                return i

            edges = [((x, y), (x, y+1)) for x in (0, width) for y in (-1, 0)]
            for t, mask in enumerate([lower, full, upper], -1):
                edges.extend(((j, t), (j+1, t)) for j in range(width) if mask & (1 << j))
            cycles = 0
            for i, j in edges:
                a, b = find(i), find(j)
                cycles += int(a == b)
                parent[a] = b
            assert cycles == int(upper == full)+int(lower == full)
            sparse += int(not cycles)
            total += 1
    print('PRN forests', total, 'cap masks,', sparse, 'acyclic')


def symmetric_three():
    # r=1/2 on the two-dimensional irreducible, r² on the sign. All exact.
    elts = list(permutations(range(3)))
    mul = np.array([[elts.index(tuple(a[b[i]] for i in range(3)))
                     for b in elts] for a in elts])
    inv = np.argmin(mul, axis=1)
    fix = np.array([sum(a[i] == i for i in range(3)) for a in elts])
    chi = fix-1
    sign = np.where(fix == 1, -1, 1)

    def path(a, *rest):
        for b in rest:
            a = mul[a, b]
        return a

    def disk(n):
        return 4**n+2*2**n*chi+sign  # denominator 4**n

    def outside(n):
        return 4**n+2**(n-1)*chi+sign

    def partition(n):
        return 4**n+2**n+1

    for s in range(1, 6):
        for t in range(1, 6):
            for g in range(6):
                assert sum(disk(s)[i] * disk(t)[mul[inv[i], g]]
                           for i in range(6)) == 6*disk(s+t)[g]
        for g in range(6):
            assert sum(disk(s)[path(g, a, b, inv[a], inv[b])]
                       for a, b in product(range(6), repeat=2)) == 36*outside(s)[g]

    # A 2x2 periodic torus after fixing a spanning tree. Five free group values.
    a, b, c, d, f = np.indices((6,)*5)
    faces = (c, path(a, inv[b], inv[c]), path(f, inv[d]), path(b, d, inv[a], inv[f]))
    w = np.prod([disk(1)[face] for face in faces], axis=0)
    assert w.sum() == partition(4)*w.size
    marginal = w.sum(axis=(0, 1, 3, 4))
    assert np.array_equal(marginal, 6**4 * disk(1)*outside(3))

    # The four wall edges are a gauge-fixed forest. Middle, top, bottom
    # each have two remaining edges. Use the actual genus-one exterior.
    a, b, c, d, e, f = np.indices((6,)*6)
    m, t, u = mul[a, b], mul[c, d], mul[e, f]
    plus, minus, outer = mul[m, inv[t]], mul[u, inv[m]], mul[u, inv[t]]
    tests = points = splits = 0
    for i, j, k in product(range(1, 4), repeat=3):
        z = partition(i+j+k)
        mass = disk(i)[plus]*disk(j)[minus]*outside(k)[outer]
        assert mass.sum() == z*mass.size
        # PRN5 cancels the outside term against the marginal without A.
        # Integer equality includes the six possible values of A.
        assert np.array_equal(6*mass*disk(i+j)[outer],
                              mass.sum(axis=0)*disk(i)[plus]*disk(j)[minus])
        for reveal in product([False, True], repeat=4):
            hidden = (1,)+tuple(index+2 for index, yes in enumerate(reveal) if not yes)
            aqe = mass.sum(axis=hidden)
            assert np.all(aqe == aqe[0])
            splits += 1
        for x, y in product([2, 3], [4, 5]):
            h = mass.sum(axis=(x, y))
            assert np.all(h == z*36)
            tests += 1
        for score, loop, s in ((mass.sum((4, 5)), plus[:, :, :, :, 0, 0], i),
                               (mass.sum((2, 3)), minus[:, :, 0, 0, :, :], j)):
            # Hiding one edge cuts the sole remaining cycle.
            assert all(np.all(score.sum(axis=m) == z*216) for m in range(4))
            assert np.array_equal(score, 36*disk(s)[loop]*outside(i+j+k-s)[loop])
            p = score.astype(float) / score.sum()
            dens = p*p.size
            assert np.max(dens) > 1 and np.min(dens) > 0
            for r in [.5, 1., 1.5, 3.]:
                test = (fix[loop] >= 2)
                assert p[dens <= r].sum() <= p[~test].sum()+r*test.mean()+1e-12
            points += score.size
    print('PRN S3', w.size, 'torus states,', tests, 'punctures,', points, 'one-cap atoms,',
          splits, 'public/private splits')

    # Finite noncommutative analogue of the tree-path integration in PRN14.
    # Fix the straight steps and both end frames, sum every interior frame.
    rng = np.random.default_rng(244)
    checks = 0
    for length in (2, 3, 4, 5):
        for _ in range(12):
            straight = rng.integers(6, size=length)
            left, right = rng.integers(6, size=2)
            dens = rng.integers(1, 50, size=(length, 6)).astype(float)
            dens /= dens.mean(axis=1, keepdims=True)
            frames = np.indices((6,)*(length-1))
            v = [left, *frames, right]
            direct = np.mean(np.prod([dens[i][path(v[i], straight[i], inv[v[i+1]])]
                                      for i in range(length)], axis=0))
            conv = dens[0]
            bound = np.mean((dens[0]-1)**2)**.5*np.mean((dens[-1]-1)**2)**.5
            for j in range(1, length):
                kernel = dens[j][mul[inv[:, None], np.arange(6)[None, :]]]/6
                conv = conv@kernel
                if j+1 < length:
                    bound *= np.linalg.norm(kernel-1/6, ord=2)
            close(direct, conv[path(left, *straight, inv[right])])
            assert np.max(abs(conv-1)) <= bound+1e-13
            checks += 1
    print('PRN S3', checks, 'ordered tree integrations')


def untouched():
    # Hit each edge independently with probability 1-1/r.
    # Only whether its Poisson clock has rung enters the unhit count.
    atoms = 0
    for n in range(2, 7):
        pairs = [((1 << i) | (1 << j)) for i, j in combinations(range(n), 2)]
        counts = {}
        for mask in range(1 << len(pairs)):
            hit = 0
            for i, pair in enumerate(pairs):
                if mask & (1 << i):
                    hit |= pair
            key = n-hit.bit_count(), mask.bit_count()
            counts[key] = counts.get(key, 0)+1
            atoms += 1
        for r in (2, 3, 4):
            a = [Fraction(sum(v*(r-1)**e * u**j for (u, e), v in counts.items()),
                          r**len(pairs)) for j in range(3)]
            p = Fraction(1, r**(n-1))
            assert a[0] == 1 and a[1] == n*p
            assert a[2] == n*p+n*(n-1)*r*p*p
            assert a[2]-a[1]**2 <= a[1]+a[1]**2*(r-1)
    print('PRN untouched', atoms, 'graphs, 15 rational moment checks')


def smoothing():
    # Four equally likely real outcomes with a binary hard label. Varying
    # confidence makes the soft marginal on a forest nonconstant.
    data = np.indices((4,)*8)
    d = np.array([-3, -2, 2, 3])[data]
    hard = 4*np.sign(d)

    def plaquettes(a):
        x = a[:4].reshape((2, 2)+(4,)*8)
        t = a[4:].reshape((2, 2)+(4,)*8)
        return x*np.roll(t, -1, axis=0)*np.roll(x, -1, axis=1)*t

    def weights(a):
        return np.prod(512+plaquettes(a), axis=(0, 1))

    w, v = weights(d), weights(hard)
    c = Fraction(13, 32)
    assert Fraction(int(w.sum()), 512**4*w.size) == 1+c**8/16
    assert Fraction(int(v.sum()), 512**4*v.size) == Fraction(17, 16)
    assert np.ptp(w.sum(axis=tuple(range(1, 8)))) > 0
    assert np.ptp(v.sum(axis=tuple(range(1, 8)))) == 0
    p, q = w/w.sum(), v/v.sum()
    assert np.all(p/q >= np.prod(((4+np.abs(d))/8)**2, axis=0))
    delta = np.abs(p-q).sum()/2
    tests = 0
    for axes in [(0,), (0, 2), (1, 2, 5), (0, 1, 2, 3), ()]:
        s, t = p.sum(axis=axes), q.sum(axis=axes)
        for b in (.0001, .001, .01, .1, 1.):
            bad = np.abs(np.log(s/t)) > b
            assert s[bad].sum() <= 2*delta/(-math.expm1(-b))+1e-12
            tests += 1
    print('PRN smoothing', w.size, 'torus states,', tests, 'density tails')


def compact_layers():
    # Midpoint angular quadrature checks the SU(2) Fourier ratio independently.
    grid = math.pi*(np.arange(4096)+.5)/4096
    d = np.arange(1, 129).astype(float)
    chars = np.sin(d[:, None]*grid)/np.sin(grid)
    haar = 2*np.sin(grid)**2/len(grid)
    close((chars*haar)@chars.T, np.eye(len(d)))
    count = 0
    for k in (4, 8, 16, 32, 64):
        for beta in (1., 12., k**2, 2*k**2/math.log(k)):
            coeff = ive(d, beta)/ive(1, beta)
            w = np.exp(beta*(np.cos(grid)-1))*haar
            w /= w.sum()
            close((chars@w)/d, coeff)
            close(3*coeff[1], beta*(w@np.sin(grid)**2), tol=1e-9)
            upper = (2*beta/(2*beta+3))**(d-1)
            assert np.all(coeff <= upper+1e-12)
            total = 16*k*k
            for area in (1, k*k//2, k*k, 3*k*k):
                inside, rest = coeff**area, coeff**(total-area)
                kernel = (d*inside)@chars
                exterior = (rest/d)@chars
                z = (coeff**total).sum()
                close((haar*kernel)@exterior, z, tol=1e-9)
                mean = (haar*kernel*np.cos(grid))@exterior / z
                # Fusion includes d=1 on the outside and d=2 on the inside.
                fused = ((d*inside)[1:]@(rest/d)[:-1] +
                         (d*inside)[:-1]@(rest/d)[1:])/(2*z)
                close(mean, fused, tol=1e-9)
                assert mean >= inside[1]/z-2e-10
                count += 1
    print('PRN SU(2)', count, 'disk and punctured torus projections')


def double_caps():
    # Integrate two independent SU(2) angles and the relative S² axis cosine.
    phi = math.pi*(np.arange(32)+.5)/32
    a, b = phi[:, None, None], phi[None, :, None]
    u, wt = np.polynomial.legendre.leggauss(16)
    measure = (2*np.sin(a)**2/32)*(2*np.sin(b)**2/32)*(wt/2)
    x = np.cos(a)*np.cos(b)-np.sin(a)*np.sin(b)*u
    d = np.arange(1., 21.)

    def characters(t):
        terms = [np.ones_like(t), 2*t]
        for _ in range(2, len(d)):
            terms.append(2*t*terms[-1]-terms[-2])
        return np.stack(terms)

    ca, cb, cx = map(characters, [np.cos(a), np.cos(b), x])
    count = 0
    for k in (12, 48, 192, 768, 3072):
        beta = 2*k*k/math.log(k)
        coeff = ive(d, beta)/ive(1, beta)
        area = 4*k*k//3
        total = 16*k*k
        z = (coeff**total).sum()

        def series(c, mode):
            return np.einsum('i,i...->...', c, mode)

        for j in (1, 2):
            upper = series(d*coeff**area, ca)
            lower = series(d*coeff**(j*area), cb)
            outer = series(coeff**(total-(1+j)*area)/d, cx)
            filled = series(d*coeff**((1+j)*area), cx)
            p = measure*upper*lower*outer/z
            q = measure*filled*outer/z
            close(p.sum(), 1.)
            close(q.sum(), 1.)
            ratio = upper*lower/filled
            close(p, ratio*q)
            score = np.log(ratio)
            mu = (p*score).sum()
            var = (p*(score-mu)**2).sum()
            assert mu > 0 and var > 0
            if k == 3072:
                limiting = 8 if j == 1 else 4
                close(mu*k*k, limiting/2, tol=.005)
                close(var*k*k, limiting, tol=.005)
            count += 1
    print('PRN SU(2)', count, 'double-cap moment checks')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    if not __debug__:
        raise RuntimeError('This script requires Python assertions')
    forests()
    symmetric_three()
    untouched()
    smoothing()
    compact_layers()
    double_caps()
    if '--lean' in sys.argv:
        lean()
