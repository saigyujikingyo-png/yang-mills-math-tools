"""Finite exact checks of COC. No downloads, data files or production sampling."""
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
    results = re.findall(r"'Cocycle251\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Cocycle251\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', source, flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def times(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def power(a, n):
    ident = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    for _ in range(n):
        ident = times(ident, a)
    return ident


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def detours():
    """Each update retains the central value at the rotated cut."""
    circles = trials = witness = zeros = 0
    for k, seed in product((((5, 2), (2, 3)), ((6, 1), (1, 4))), range(17)):
        v = range(2)
        k2, k4, z = power(k, 2), power(k, 4), trace(power(k, 8))

        def bit(word):
            index = sum(y << i for i, y in enumerate(word))
            if seed == 0:
                return int(word[2] != word[4])
            return ((index**3 + 41*seed*index + seed**2) % (19+seed)) % 2

        def sign(word, t):
            return (bit(tuple(word[(t+i) % 8] for i in range(5)))
                    - bit(tuple(word[(t-i) % 8] for i in range(5))))

        for index, rotated in ((1, 2), (3, 2)):
            # Conditional probability that one arm changes its label.
            change = Counter()
            for arm in product(v, repeat=5):
                a, c = arm[0], arm[4]
                u, w = arm[index-1], arm[index+1]
                mass = F(prod(k[x][y] for x, y in zip(arm, arm[1:])), k4[a][c])
                for b in v:
                    new = arm[:index] + (b,) + arm[index+1:]
                    if bit(arm) != bit(new):
                        change[a, c] += mass*F(k[u][b]*k[b][w], k2[u][w])
            target = sum(k4[a][c]**2 * change[a, c]**2 for a, c in product(v, repeat=2))/F(z)
            double = fail = newfail = activity = 0
            for x in product(v, repeat=8):
                s = sign(x, 0)
                r = sign(x, rotated)
                weight = F(prod(k[x[i-1]][x[i]] for i in range(8)), z)
                fail += weight * (s != r)
                activity += weight * s**2
                i1, i2 = index, 8-index
                for c1, c2 in product(v, repeat=2):
                    new = list(x)
                    w = weight
                    for j, c in ((i1, c1), (i2, c2)):
                        new[j] = c
                        l, u = x[j-1], x[(j+1) % 8]
                        w *= F(k[l][c]*k[c][u], k2[l][u])
                    t, q = sign(new, 0), sign(new, rotated)
                    assert abs(r-q) <= 1
                    if abs(s-t) == 2:
                        assert s != r or t != q
                        double += w
                    newfail += w*(t != q)
                    trials += 1
                circles += 1
            assert newfail == fail and 2*double == target and double <= 2*fail
            assert activity <= F(1, 2)
            witness += int(double > 0)
            zeros += int(double == 0)
    assert witness and zeros
    return circles, trials, witness, zeros


def anchors():
    tables = sets = rotated = nested = valid = 0
    for n, count in ((2, 256), (3, 37), (4, 12)):
        indices = range(n)
        for seed in range(-1, count):
            vals = {}
            if seed == -1:
                def one_edge(x, y):
                    return int((x, y) == (0, 1))-int((x, y) == (1, 0))
                for a, c in product(indices, repeat=2):
                    row = [one_edge(a, b)+one_edge(b, c) for b in indices]
                    assert max(row)-min(row) <= 1
                    for b in indices:
                        vals[a, b, c] = row[b]-min(row)
            else:
                for i, t in enumerate(product(indices, repeat=3)):
                    vals[t] = ((seed >> i) & 1 if n == 2 else
                               (seed*11 + 13*i + 4*i**3 + seed*i*i) % 23 < 11)

            def h(a, b, c, d):
                return vals[a, b, c] - vals[a, d, c]

            def aligned(a, b, c, d):
                return h(a, b, c, d) == h(b, c, d, a)

            bad = sum(not aligned(*r) for r in product(indices, repeat=4))
            rates = []
            for w in indices:
                def edge(a, b):
                    return vals[a, b, w]
                def mixed(a, b, c, d):
                    return edge(a, b)-edge(a, d)-edge(c, b)+edge(c, d)
                fail = arc = two = 0
                for a, b, c, d in product(indices, repeat=4):
                    s = h(a, b, c, d)
                    y = mixed(a, b, c, d)
                    total = sum(edge(i, j)-edge(j, i)
                                for i, j in ((a, b), (b, c), (c, d), (d, a)))
                    assert total == y+mixed(b, c, d, a)
                    if aligned(a, b, c, d) and aligned(a, b, w, d) and aligned(c, b, w, d):
                        assert s == y
                        rotated += 1
                    fail += s != y
                    arc += total != 2*s
                    two += y == 2
                    sets += 1
                order = 0
                for x, y in product(indices, repeat=2):
                    up = sum(edge(x, b) > edge(y, b) for b in indices)
                    down = sum(edge(x, b) < edge(y, b) for b in indices)
                    order += up*down
                    if up*down == 0:
                        nested += 1
                assert order == two and two <= fail
                assert arc <= 2*fail + bad
                rates.append(fail)
            assert sum(rates) <= 3*n*bad
            if not bad:
                assert not any(rates)
                valid += 1
            tables += 1
    return tables, sets, rotated, nested, valid


def clip_and_min():
    checked = clipped = pairs = 0
    for k in (((4, 1), (1, 4)), ((7, 1, 2), (1, 6, 3), (2, 3, 5))):
        n, r = len(k), sum(k[0])
        idx = range(n)
        assert all(sum(row) == r for row in k)
        # Symmetric PSD by the principal minors of these small tables.
        assert all(k[i][i]*k[j][j] > k[i][j]**2 for i in idx for j in idx if i != j)
        if n == 3:
            assert sum(k[0][i]*(k[1][(i+1)%3]*k[2][(i+2)%3]
                               - k[1][(i+2)%3]*k[2][(i+1)%3]) for i in idx) > 0
        powers = [power(k, j) for j in range(17)]
        for m in range(1, 4):
            z = trace(powers[4*m])
            for s in range(1, 2*m):
                avg = sum(F(powers[4*m][x][x], z) *
                          F(powers[s][x][x]*r**(4*m-s), powers[4*m][x][x]) for x in idx)
                assert avg == F(trace(powers[s])*r**(4*m-s), z)
                clipped += 1
            # Same diameter law before and after independently supplementing one midpoint.
            h = powers[m]
            g = powers[2*m]
            weights = Counter()
            for a, b, c, d, w in product(idx, repeat=5):
                mass = F(h[a][b]*h[b][c]*h[c][d]*h[d][a]*h[b][w]*h[w][d], z*g[b][d])
                for j, v in enumerate((a, b, c, d)):
                    weights[j, w, v] += mass
                pairs += 4
            for j, w, v in product(range(4), idx, idx):
                length = (1 if j % 2 else 2)*m
                assert weights[j, w, v] == F(powers[length][w][v]*powers[4*m-length][v][w], z)
        for f, g in product(product(range(3), repeat=n), repeat=2):
            if not any(f) or not any(g):
                continue
            for t in range(3, 9):
                for m in range(1, (t-1)//2+1):
                    if t >= 4*m:
                        continue
                    def inner(p):
                        return F(sum(f[i]*powers[p][i][j]*g[j] for i, j in product(idx, repeat=2)),
                                 r**p)
                    norm_sq = max(sum(x*x for x in row) for row in (f, g))
                    assert inner(2*m)**4 <= 16 * inner(t) * norm_sq**3
                    checked += 1
    return checked, clipped, pairs

def supports():
    total = closed = paired = inequalities = 0
    for rows, columns in ((2, 3), (3, 3), (3, 4)):
        for flat in product((0, 1), repeat=rows*columns):
            k = tuple(tuple(flat[i*columns:(i+1)*columns]) for i in range(rows))
            cube = times(k, times(tuple(zip(*k)), k))
            saturated = all(cube[i][j] == 0 or k[i][j] > 0
                            for i, j in product(range(rows), range(columns)))
            different = {a for a in k if any(a)}
            disjoint = all(a == b or not any(x*y for x, y in zip(a, b))
                           for a, b in product(different, repeat=2))
            assert saturated == disjoint
            total += 1
            closed += saturated
    # Diameter estimates. The independent copies arise after drawing A,C.
    for k in (((4, 1), (1, 5)), ((6, 1, 1), (1, 4, 1), (1, 1, 5))):
        n = len(k)
        idx = range(n)
        double = power(k, 2)
        z = trace(power(k, 4))
        for mask in product((0, 1), repeat=n):
            marginal = sum(power(k, 4)[x][x] for x in idx if mask[x])
            joint = conditional = 0
            for a, c in product(idx, repeat=2):
                weight = sum(k[a][b]*k[b][c] for b in idx if mask[b])
                conditional += weight**2
                for b, d in product(idx, repeat=2):
                    mass = k[a][b]*k[b][c]*k[c][d]*k[d][a]
                    joint += mask[b]*mask[d]*mass
                    paired += 1
            assert conditional == joint and z*joint >= marginal**2
            for seed in range(9):
                active = both = 0
                for b, d in product(idx, repeat=2):
                    plus = sum(k[b][a]*k[a][d] for a in idx if (a+2*b+seed*d+seed)%3 < 2)
                    mass = 2*plus*(double[b][d]-plus)
                    assert 2*mass <= double[b][d]**2
                    active += mass
                    both += mask[b]*mask[d]*mass
                assert 2*(active-both)*z <= z**2 - marginal**2
                inequalities += 1
    return total, closed, paired, inequalities


def overlap():
    """Compare the seven sampled values in COC19 with the quotient in COC20."""
    cases = samples = prices = 0
    for k in (((5, 1), (1, 4)), ((6, 2, 1), (2, 6, 3), (1, 3, 5))):
        v = range(len(k))
        for j in (2, 3, 4, 5):
            t = j//2
            left, right, whole, inner = (power(k, a) for a in (t, j-t, j, 2*t))
            gates = Counter()
            raw = Counter()
            for a, c, d, b, u, p, q in product(v, repeat=7):
                mass = F(right[a][p]*left[p][b]*left[b][q]*right[q][c] *
                         whole[c][d]*whole[d][a] * left[p][u]*left[u][q], inner[p][q])
                gates[a, c, d, b, u] += mass
                raw[a, c, d, b] += mass
                samples += 1
            for a, c, d, b in product(v, repeat=4):
                assert raw[a, c, d, b] == whole[a][b]*whole[b][c]*whole[c][d]*whole[d][a]
            for b, u in product(v, repeat=2):
                f = tuple(tuple(left[p][b]*left[b][q] for q in v) for p in v)
                g = tuple(tuple(left[p][u]*left[u][q] for q in v) for p in v)
                r = tuple(tuple(F(f[p][q]*g[p][q], inner[p][q]) for q in v) for p in v)
                y = times(right, times(r, right))
                lhs = sum(f[p][q]*g[p][q] for p, q in product(v, repeat=2))
                assert lhs == inner[b][u]**2
                rf = sum(r[p][q]*f[p][q] for p, q in product(v, repeat=2))
                kg = sum(inner[p][q]*g[p][q] for p, q in product(v, repeat=2))
                assert kg == power(k, 4*t)[u][u] and lhs**2 <= rf*kg
                assert rf == times(left, times(r, left))[b][b]
                for a, c, d in product(v, repeat=3):
                    assert gates[a, c, d, b, u] == y[a][c]*whole[a][d]*whole[d][c]
                    assert 0 < y[a][c] <= power(k, 2*j)[a][c]
                    cases += 1
                prices += 1
    return samples, cases, prices


def private_exchange():
    """The public values are two ends and one coordinate of each internal state."""
    buckets = rows = checks = asymmetric = 0
    for seed in range(6):
        v = range(4)
        k = tuple(tuple((13+seed if i == j else 1+((i+j+1)*seed+i*j) % 4)
                        for j in v) for i in v)
        gate = {}
        for a, p, b, q, c in product(v, repeat=5):
            # Different hidden coordinates in the middle and outer slots.
            w = a, c, p//2, b % 2, q//2
            weight = k[a][p]*k[p][b]*k[b][q]*k[q][c]
            gate.setdefault(w, {})[p, b, q] = weight
            rows += 1
        for (a, c, *_), states in gate.items():
            def label(b):
                return (a+b//2+c+seed) % 2

            def guess(p, q):
                return int(2*sum(label(b)*k[p][b]*k[b][q] for b in v) >
                           sum(k[p][b]*k[b][q] for b in v))

            actual = sum(w for (p, b, q), w in states.items() if label(b) != guess(p, q))
            disputed = 0
            norm = sum(states.values())
            for (p, b, q), (x, u, y) in product(states, repeat=2):
                prior = states[p, b, q]*states[x, u, y]
                post = states[p, u, q]*states[x, b, y]
                ratio = F(k[p][u]*k[x][b]*k[q][u]*k[y][b],
                          k[p][b]*k[x][u]*k[q][b]*k[y][u])
                assert ratio * prior == post
                if label(b) != label(u):
                    disputed += min(prior, post)
                    assert label(u) != guess(x, y) or label(b) != guess(x, y)
                asymmetric += prior != post
                checks += 1
            assert disputed <= 2*actual*norm
            buckets += 1
    assert asymmetric
    return buckets, rows, checks, asymmetric


def torus(m, side=5):
    """Positive perturbation, midpoint classes, and oriented face obstruction."""
    sites = side**2
    graph = [set() for _ in range(sites)]
    paths = {}
    faces = {}
    clockwise = Counter()
    for x, y in product(range(side), repeat=2):
        a = x + side*y
        for b in (((x+1) % side)+side*y, x+side*((y+1) % side)):
            z = [a]
            for _ in range(m-1):
                z.append(len(graph))
                graph.append(set())
            z.append(b)
            for u, v in zip(z, z[1:]):
                graph[u].add(v)
                graph[v].add(u)
            paths[a, b] = tuple(z)
            paths[b, a] = tuple(reversed(z))
    for x, y in product(range(side), repeat=2):
        cx = (x+1) % side
        cy = (y+1) % side
        z = (x+side*y, cx+side*y, cx+side*cy, x+side*cy, x+side*y)
        face = ()
        for u, v in zip(z, z[1:]):
            clockwise[u, v] += 1
            face += paths[u, v][:-1]
        assert len(face) == 4*m
        for shift in range(4*m):
            ring = face[shift:]+face[:shift]
            first = ring[:2*m+1]
            second = (ring[0],)+tuple(reversed(ring[2*m:]))
            assert first not in faces and second not in faces
            faces[first], faces[second] = 1, 0
    assert all(clockwise[y, x] == k == 1 for (x, y), k in clockwise.items())

    size = len(graph)
    idx = range(size)
    assert size == sites*(2*m-1)
    assert set(map(len, graph)) <= {2, 4}

    def row(i, scale, jitter):
        # Entries of (scale*(5I + A) + jitter*J)^(2m).
        start = [int(x == i) for x in idx]
        for _ in range(2*m):
            extra = sum(start)*jitter
            start = [scale*(5*start[x] + sum(start[z] for z in graph[x]))+extra for x in idx]
        return start

    mass = perturbed = active = baseline = count = 0
    for start in idx:
        reduced = {start: [(start,)]}
        frontier = [(start,)]
        for _ in range(2*m):
            frontier = [p+(a,) for p in frontier for a in graph[p[-1]] if a not in p]
            for p in frontier:
                reduced.setdefault(p[-1], []).append(p)
        base = row(start, 1, 0)
        positive = row(start, 64, 1)
        for end in idx:
            options = reduced.get(end, [])
            assert 0 <= len(options) <= 2 and bool(options) == bool(base[end])
            assert positive[end] > 0 and positive[end] >= base[end]*64**(2*m)
            mass += base[end]**2
            perturbed += positive[end]**2
            if len(options) == 2:
                assert all(len(p) == 2*m+1 for p in options)
                assert {faces[p] for p in options} == {1, 0}
                assert base[end] == 2
                for a, b, c in product(options, repeat=3):
                    delta = faces[a]-faces[b]
                    assert delta + faces[b]-faces[c] + faces[c]-faces[a] == 0
                    assert delta == (1 if a != b and faces[a] else -1 if a != b else 0)
                    count += 1
                active += 2
            else:
                baseline += base[end]**2
    assert active == 8*m*sites == len(faces)
    assert mass == 2*active+baseline
    assert mass >= sites*5**(4*m)
    assert 0 < F(active, mass) <= F(8*m, 5**(4*m))
    # Weight of paths containing one or more all-to-all choices in the
    # expansion of (5I+A+J/64)^(4m). This also covers illegal jumps.
    assert 0 < 1 - F(mass*64**(4*m), perturbed) < 1
    return size, active, mass, count


def document():
    here = Path(__file__).resolve().parent
    book = (here/'README.md').read_text()
    tags = [int(x) for x in re.findall(r'\\tag\{COC(\d+)\}', book)]
    assert sorted(tags) == list(range(1, 31))
    links = re.findall(r'\]\(([^)]+)\)', book)
    for link in links:
        assert (here/link).exists(), link
    return len(tags), len(links)


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    print('numbering and links', document())
    print('quarter changes (circles, replacements, double hits, double zeros)', detours())
    print('anchored tables (tables, tuples, rotations, ordered rows, exact tables)', anchors())
    print('min, diagonals and supplementary pairs', clip_and_min())
    print('supports, closed supports, diameter rows and bounds', supports())
    print('midpoint redraw (raw choices, gates, trace checks)', overlap())
    print('public records, weights, interchanges and unequal weights', private_exchange())
    for m in (1, 2, 3):
        print('torus m, states, oriented paths, total, triangles', m, *torus(m))
    if '--lean' in sys.argv:
        lean()
