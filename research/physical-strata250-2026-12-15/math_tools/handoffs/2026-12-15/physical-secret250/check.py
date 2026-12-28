"""Finite exact checks of SCR. No downloads, data files or production sampling."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    source = path.read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe)\b', source)
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Secret250\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Secret250\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 27
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', source, flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def privacy():
    paths = reports = colors = 0
    for m, q in product(range(2, 6), (2, 3)):
        laws = [Counter() for _ in range(m)]
        for h in range(m):
            for values in product(range(m), repeat=2*q-2):
                left = values[:q-1]
                right = values[q-1:]
                a = left + ((h-sum(left)) % m,)
                b = right + ((h-sum(right)) % m,)
                assert sum(a) % m == h == sum(b) % m
                paths += 1
                for i, j in product(range(q), repeat=2):
                    laws[h][i, j, a[:i]+a[i+1:], b[:j]+b[j+1:]] += 1
                    reports += 1
                # Query a[0], then pick the hole in the opposite table.
                j = a[0] % q
                i = 1 + b[(j+1) % q] % (q-1)
                laws[h]['adaptive', i, j, a[:i]+a[i+1:], b[:j]+b[j+1:]] += 1
                reports += 1
        assert all(law == laws[0] for law in laws)
        signs = Counter((h > r)-(h < r) for h, r in product(range(m), repeat=2))
        assert signs[0] == m and signs[1] == signs[-1] == m*(m-1)//2
        if q != 2:
            continue
        for size in (2, 3, 4):
            weights = [1+j*j for j in range(m)]
            total = sum(weights)
            acc = 0
            for table in product(range(size), repeat=m):
                vec = [0]*size
                for w, c in zip(weights, table):
                    vec[c] += w
                acc += sum((size*v-total)**2 for v in vec)
                colors += 1
            assert acc == size**m * size*(size-1)*sum(w*w for w in weights)
    return paths, reports, colors


def binary(n):
    return list(product(range(2), repeat=n))


def equal(a, b):
    return sum(x == y for x, y in zip(a, b))


def horizontal(row):
    return equal(row, row[1:]+row[:1])


def vertical(col):
    return equal(col, col[1:])


def row_partition(bottom, top):
    # Half-circle with six time steps. Horizontal interactions at both
    # boundaries are kept outside and later counted once in the full circle.
    w = {bottom: 1}
    for _ in range(5):
        w = {y: sum(v*2**equal(x, y) for x, v in w.items())*2**horizontal(y)
             for y in binary(4)}
    return sum(v*2**equal(x, top) for x, v in w.items())


def candidates(bottom, top, pins):
    # Only t=2 at x=0 and t=4 at x=2 are missing in the public internal rows.
    p, q, r, s, a, b = pins
    us = [(bottom[0], i, j, k, q, l, top[0]) for i, j, k, l in binary(4)]
    vs = [(bottom[2], i, r, k, j, l, top[2]) for i, j, k, l in binary(4)]
    left, right = (bottom[1], p, s, top[1]), (bottom[3], a, b, top[3])
    return us, vs, (left, right)


def terminal(col, sides):
    return 2**(vertical(col) + sum(col[2*j] == side[j]
                                  for side in sides for j in (1, 2)))


def entry(u, v, side, j):
    t = 2*j+1
    return sum(2**sum(i == k for k in (u[t], v[t], side[j], side[j+1]))
               for i in (0, 1))


def pinned_kernel(u, v, sides):
    return prod(entry(u, v, side, j) for side in sides for j in range(3))


def direct(u, v, sides):
    """Enumerate all six interior unpinned spins of the two x buffers."""
    t = vertical(u) + vertical(v)
    acc = 0
    for w in binary(6):
        c, d = sides
        l = (c[0], w[0], c[1], w[1], c[2], w[2], c[3])
        r = (d[0], w[3], d[1], w[4], d[2], w[5], d[3])
        x = sum(horizontal(row) for row in list(zip(u, l, v, r))[1:-1])
        acc += 2**(t+x+vertical(l)+vertical(r))
    return acc


def crossed(weights, kernels, us, vs):
    """SCR14-15 with two true conditional replicas and one binary label."""
    den = sum(weights.values())
    err = sum(v for (i, j), v in weights.items() if us[i][2] != vs[j][4])
    disagreed = 0
    total_acc = 0
    count = 0
    for (i, j), p in weights.items():
        for (k, l), q in weights.items():
            new = weights[i, l]*weights[k, j]
            assert new*kernels[i, j]*kernels[k, l] == p*q*kernels[i, l]*kernels[k, j]
            total_acc += min(p*q, new)
            if us[i][2] != us[k][2]:
                disagreed += min(p*q, new)
            count += 1
    assert 0 < total_acc < den*den
    assert disagreed <= 2*den*err
    return count


def arm():
    geometries = rows = exact = exchanges = 0
    norm = 0
    first_marginal = 0
    distinct = False
    for bottom, top in [((0,)*4, (0,)*4), ((0, 0, 1, 1), (1, 0, 1, 0)),
                        ((0, 0, 0, 1), (1, 0, 1, 1))]:
        geometries += 1
        mass = row_partition(bottom, top)
        outer = 2**(horizontal(bottom)+horizontal(top))
        norm += outer*mass**2
        total = 0
        for idx, pins in enumerate(binary(6)):
            us, vs, sides = candidates(bottom, top, pins)
            left = [terminal(u, sides) for u in us]
            right = [terminal(v, sides) for v in vs]
            mat = {(i, j): pinned_kernel(u, v, sides)
                   for i, u in enumerate(us) for j, v in enumerate(vs)}
            weights = {(i, j): left[i]*right[j]*k for (i, j), k in mat.items()}
            subtotal = sum(weights.values())
            total += subtotal
            rows += len(weights)
            if idx in (0, 21, 41, 63):
                for (i, j), w in weights.items():
                    assert w == direct(us[i], vs[j], sides)
                    exact += 1
                exchanges += crossed(weights, mat, us, vs)
            # Bottom law uses the square of the full arm integral.
            # One public row record has weight subtotal/mass, not its square.
            edge = F(outer*mass**2) * F(subtotal, mass)
            first_marginal += sum(edge * F(w, subtotal) for w in weights.values())
            assert edge == outer*mass*subtotal
            distinct |= edge != outer*subtotal**2
        assert mass == total
    assert norm == first_marginal and distinct
    return geometries, rows, exact, exchanges


def rank(matrix):
    a = [list(map(F, row)) for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        for i in range(r+1, len(a)):
            if a[i][j]:
                c = a[i][j]/a[r][j]
                a[i] = [x-c*y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def rank_check():
    samples = signs = clipped = diag_cases = 0
    for size, width, a in product(range(2, 13), range(1, 4), range(1, 7)):
        idx = range(size)
        x = [[((i+3)*(b+2)+a) % 11-5 for b in range(width)] for i in idx]
        y = [[((i+4)*(b+a)+b*b) % 13-6 for b in range(width)] for i in idx]
        r = [[sum(s*t for s, t in zip(x[i], y[j])) for j in idx] for i in idx]
        k = [[abs(r[i][j])+1+(i+2*j+a) % 3 for j in idx] for i in idx]
        w = [[F(r[i][j]*r[j][i], k[i][i]*k[j][j]) for j in idx] for i in idx]
        m = [[min(1, F(k[i][j]*k[j][i], k[i][i]*k[j][j])) for j in idx] for i in idx]
        true_rank = rank(w)
        assert true_rank <= width**2
        assert all(min(1, abs(w[i][j])) <= m[i][j] for i in idx for j in idx)
        signs += int(any(v < 0 for row in w for v in row))
        clipped += int(any(abs(v) > 1 for row in w for v in row))
        sums = [sum(m[i][j] for j in idx if i != j) for i in idx]
        good = [i for i in idx if sums[i] < w[i][i]]
        assert len(good) <= true_rank
        assert sum(w[i][i] for i in idx) <= true_rank + sum(sums)
        samples += 1
    assert signs and clipped
    # Diagonal kernel. Nonnegligible true entries approach the diagonal,
    # where an uncontrolled constant table takes the right value.
    for m in range(2, 65):
        z = F(1, m**3)
        p = 1/(1+(m-1)*z)
        assert p > 1-F(1, m**2)
        assert F(m*m) > ((m-1)*z + 1)**2
        # Given two diagonal samples, exact averaged acceptance is
        # 1/m + (1 - 1/m)*z^2. Each other branch costs at most one.
        bound = F(1, m) + (1-F(1, m))*z**2 + 2*(1-p)
        assert bound <= F(2, m)
        diag_cases += 1
    return samples, signs, clipped, diag_cases


def pivots():
    count = 0
    for n, seed in product(range(2, 8), range(12)):
        idx = range(n)
        k = [[1+(2*i*i+3*i*j+seed*(i+j*j)+3*j) % 37 for j in idx] for i in idx]
        for pivot in idx:
            g = [min(F(k[x][j], k[x][pivot]) for x in idx) for j in idx]
            r = [[k[i][pivot]*g[j] for j in idx] for i in idx]
            assert rank(r) == 1
            for i, j in product(idx, repeat=2):
                ratio = max(F(k[i][j]*k[x][pivot], k[i][pivot]*k[x][j]) for x in idx)
                assert 0 < r[i][j] <= k[i][j] and ratio*r[i][j] == k[i][j]
                count += 1
    return count


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def transpose(a):
    return tuple(zip(*a))


def trace(word):
    v = ((1, 0), (0, 1))
    for a in word:
        v = mul(v, a)
    return v[0][0]+v[1][1]


def reflection():
    count = 0
    for n, seed in product((4, 8, 16), range(35)):
        t = ((2+seed % 5, 1), (1, 3+seed % 7))
        whole = trace([t]*(2*n))
        f = tuple(tuple(t[i][j]*((seed+i*5+j*7) % 9) for j in (0, 1)) for i in (0, 1))
        word = [f]
        def value(w):
            return F(trace(w+[t]*(2*n-len(w))), whole*8**len(w))
        p = value(word)
        while len(word) < n:
            q = value(word)
            word += [transpose(v) for v in reversed(word)]
            assert value(word) >= q*q
            count += 1
        assert value(word) >= p**n
    # Strictly more than half of the windows forces a common success.
    hits = 0
    for j in range(1, 9):
        for a, b in product(range(1 << j), repeat=2):
            if 2*min(a.bit_count(), b.bit_count()) > j:
                assert a & b
                hits += 1
        if j % 2 == 0:
            a = (1 << (j//2))-1
            b = a << (j//2)
            assert a.bit_count()+b.bit_count() == j and not a & b
    return count, hits


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    print('exact privacy (paths, projections, colorings)', privacy())
    print('ordinary bridge (bases, weights, raw sums, exchanges)', arm())
    print('rank (tables, signed, clipped, diagonal)', rank_check())
    print('one rectangle, crossed pivots', pivots())
    print('reflection (doublings, double majorities)', reflection())
    if '--lean' in sys.argv:
        lean()

