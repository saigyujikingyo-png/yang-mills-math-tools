"""Exact offline checks for XZH. No sampling or writes to the original history."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GROUP = list(product((0, 1), repeat=3))


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    if proc.returncode:
        print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Shifts240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shifts240\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(results) == len(names) == 40
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print("Lean 4.32.0:", len(results), "theorems, warnings as errors, axiom lists checked")


def references():
    note = (HERE / 'README.md').read_text()
    tags = list(map(int, re.findall(r'\\tag\{XZH(\d+)\}', note)))
    assert tags and tags == list(range(1, len(tags)+1))
    paths = re.findall(r'\]\(([^\s)]+)\)', note)
    for entry in paths:
        assert (HERE / entry).is_file(), entry
    print("XZH tags", len(tags), "local links", len(paths))


def shift(lengths, g, pivot):
    """Write the same lattice with coordinate pivot as the time direction."""
    sizes = list(lengths)
    seam = [0] + [n*e//2 for e, n in zip(g, lengths[1:])]
    if pivot:
        assert g[pivot-1] == 1
        sizes[0] *= 2
        sizes[pivot] //= 2
        seam[0] = lengths[0]
        seam[pivot] = 0
    assert prod(sizes) == prod(lengths)
    return tuple(sizes), tuple(seam)


def quotient(x, sizes, seam, pivot):
    k = x[pivot]//sizes[pivot]
    return tuple((a-k*b) % n for a, b, n in zip(x, seam, sizes))


def points(sizes):
    return product(*(range(n) for n in sizes))


def move(x, axis):
    return tuple(a+int(i == axis) for i, a in enumerate(x))


def period_lattices():
    views = vertices = faces = 0
    for length in [(2, 4, 6, 8), (3, 8, 8, 4), (4, 4, 8, 32)]:
        for g in GROUP[1:]:
            old = shift(length, g, 0)
            for pivot in [i+1 for i, e in enumerate(g) if e]:
                new = shift(length, g, pivot)
                views += 1
                vertices += prod(length)
                images = {x: quotient(x, *new, pivot) for x in points(length)}
                assert len(set(images.values())) == len(images)
                for x, y in images.items():
                    assert quotient(y, *old, 0) == x
                    for i in range(4):
                        assert images[quotient(move(x, i), *old, 0)] == quotient(move(y, i), *new, pivot)
                    # Check all six positive faces including the far vertex.
                    for i, j in combinations(range(4), 2):
                        assert images[quotient(move(move(x, i), j), *old, 0)] == quotient(
                            move(move(y, i), j), *new, pivot)
                        faces += 1
    print("period bases", views, "vertices", vertices, "oriented faces", faces)


def ising(sizes, seam, pivot):
    """Integer local weight 2 for equal signs and 1 otherwise, on every edge."""
    sites = {x: i for i, x in enumerate(points(sizes))}
    # Gray code. Maintain the number of equal edges under one spin flip.
    neighbors = [[] for _ in sites]
    for x, a in sites.items():
        for axis in range(len(sizes)):
            b = sites[quotient(move(x, axis), sizes, seam, pivot)]
            if a != b:
                neighbors[a].append(b)
                neighbors[b].append(a)
    spins = [0]*len(sites)
    equal = len(sites)*len(sizes)
    total = 1 << equal
    for j in range(1, 1 << len(sites)):
        i = (j & -j).bit_length()-1
        a = spins[i]
        equal += sum(1 if spins[k] != a else -1 for k in neighbors[i])
        spins[i] ^= 1
        total += 1 << equal
    return total


def transfer_test():
    length = (2,)*4
    unsheared = ising(length, (0,)*4, 0)
    count = 0
    cache = {}
    for g in GROUP[1:]:
        twisted = ising(*shift(length, g, 0), 0)
        assert 0 < twisted < unsheared
        for p in [i+1 for i, e in enumerate(g) if e]:
            sizes, seam = shift(length, g, p)
            assert ising(sizes, seam, p) == twisted
            if p not in cache:
                cache[p] = ising(sizes, (0,)*4, p)
            assert twisted < cache[p]  # The seam left after changing basis still matters.
            count += 1
    print("exact spin partitions", 1+len(cache)+7+count, "strict residual seams", count)


def pressure_arithmetic():
    q16, q32 = F(19, 64), F(67, 256)
    assert q16 == F(15, 16)/4+F(1, 16)
    assert q32 == F(63, 64)/4+F(1, 64)
    assert (1+3*q32)/4 == F(457, 1024)
    assert F(63, 64)/(1-F(1, 4)) == F(21, 16)
    assert (F(21, 16)+3*q16)/4 == F(141, 256)
    assert 1-F(141, 256) == F(115, 256) > F(1, 4)
    assert 4*8*32 == F(8*8*32, 2) == 8*8*16
    assert F(3, 64)+F(1, 4) == F(19, 64) < F(3, 8)
    assert F(3, 64)+F(21, 64) == F(3, 8)
    assert 1-F(3, 8) == F(5, 8)
    assert 4*(-F(4, 16)+(1+F(16, 16))/64) == -F(7, 8)
    assert (1-F(23, 16))/2 == -F(7, 32)
    for i in range(65):
        q = F(i, 64)
        p = (18-q)/32
        assert F(3, 4)+4*p == 3-q/8
        assert p >= F(17, 32)
    assert F(23, 8)*4*4*32 == F(23, 16)*4*8*32
    assert (1-F(79, 64))/2 == -F(15, 128)
    assert F(79, 32)*4*4*32 == F(79, 64)*4*8*32
    count = 0
    for start in (F(0), F(1), F(21, 16), F(16384)):
        x = start
        for i in range(1, 129):
            x = F(63, 64)+x/4
            assert x == F(21, 16)+(start-F(21, 16))/4**i
            count += 1
    # Max of the pair terms. The input here consists only of the pressure inequalities.
    grid = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32]
    def p(a, b, c):
        i, j = sorted([a, b, c])[:2]
        return F(1, (i*j)**2)
    checks = 0
    for a, b in product(grid, repeat=2):
        q = F(1, (a*b)**2)
        for u, t in combinations(grid, 2):
            assert t*t*(p(t, a, b)-q) <= u*u*(p(u, a, b)-q)
            checks += 1
        for u, t, v in combinations(grid, 3):
            assert (v-u)*t*p(t, a, b) <= (v-t)*u*p(u, a, b)+(t-u)*v*p(v, a, b)
            checks += 1
    for s in grid[:7]:
        assert p(s, 8, 32) == p(4, 2*s, 32)
    assert p(4, 4, 32) == 4*p(4, 8, 32)
    print("dyadic recurrence", count, "pressure and convexity", checks)


def fourier():
    chars = [[(-1)**sum(i*j for i, j in zip(a, g)) for g in GROUP] for a in GROUP]
    graphs = [[(a << 2) | (((a*c+b*d) % 2) << 1) | b
               for a, b in product((0, 1), repeat=2)] for c, d in product((0, 1), repeat=2)]
    cases = 0
    for w in product(range(3), repeat=8):
        n = sum(w)
        if not n:
            continue
        seam = [sum(s*x for s, x in zip(row, w)) for row in chars]
        assert seam[0] == n
        maxsix = max(abs(seam[g]) for g in (1, 3, 4, 5, 6, 7))
        for a, row in enumerate(chars):
            assert 8*w[a] == sum(s*x for s, x in zip(row, seam))
            assert abs(8*w[a]-n-row[2]*seam[2]) <= 6*maxsix
        for h in graphs:
            for u, v in product((-1, 1), repeat=2):
                mass = sum(w[i] for i in range(8) if chars[i][h[1]] == u and chars[i][h[2]] == v)
                assert abs(4*mass-n) <= 3*maxsix
        cases += 1
    print("residue measures", cases, "graph projections", cases*16)


def root_tests():
    cases = 0
    for values in product(range(5), repeat=4):
        w = [F(t, 4) for t in values]
        m = w.count(1)
        a = max([x for x in w if x != 1]+[F(0)])
        for n in (2, 3, 5, 12, 32):
            mass = sum(x**n for x in w)
            assert m <= mass <= m + a**(n-1)*(sum(w)-m)
            for k in (2, 3, 5):
                assert sum(x**(k*n) for x in w) <= mass**k
            r = m+1
            x = F(3, 4)**n
            assert abs(mass/(r+x)-F(m, r)) <= (x+mass-m)/r
            cases += 1
    # For signed weights, extreme exponents cannot hide outside a fixed slope interval.
    signed = 0
    for b in product(range(-2, 3), repeat=5):
        nz = [i-2 for i, x in enumerate(b) if x]
        if not nz:
            continue
        for sign in (-1, 1):
            x = F(64)**sign
            lead = max(sign*d for d in nz)
            y = sum(c*x**(i-2) for i, c in enumerate(b))
            assert abs(y) >= F(1, 2)*F(64)**lead
            if lead > 1:
                assert abs(y) > 10*64
            signed += 1
    print("fixed-length roots", cases, "signed extreme slopes", signed)


def local_expansion():
    # XZH29: compute exp of a series in w in two independent ways.
    checks = 0
    n = 8
    for jet in product(range(-1, 2), repeat=4):
        for v in range(-3, 4):
            a = [F(0)] + [F(c)*v**(i+2) for i, c in enumerate(jet)] + [F(0)]*(n-4)
            direct = [F(1)] + [F(0)]*n
            term = direct.copy()
            for j in range(1, n+1):
                term = [sum((a[i]*term[k-i] for i in range(1, k+1)), F(0))/j
                        for k in range(n+1)]
                direct = [x+y for x, y in zip(direct, term)]
            recurrent = [F(1)]
            for k in range(1, n+1):
                recurrent.append(sum(i*a[i]*recurrent[k-i] for i in range(1, k+1))/k)
            assert direct == recurrent
            if v == 0:
                assert direct == [1] + [0]*n
            checks += 1
    print("analytic jet expansions", checks)
    count = 0
    # Standard deviations chosen rationally. Compare densities only at zero.
    for ordinary in product(range(1, 7), repeat=3):
        h = sum(F(1, x) for x in ordinary)
        for sheared in product(range(1, 7), repeat=2):
            if sum(F(1, x) for x in sheared) <= h:
                assert len(sheared) <= max(sheared)*h
                count += 1
    print("curvature count tests", count)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ['--lean'])
    references()
    period_lattices()
    transfer_test()
    pressure_arithmetic()
    fourier()
    root_tests()
    local_expansion()
    if '--lean' in sys.argv[1:]:
        lean()
