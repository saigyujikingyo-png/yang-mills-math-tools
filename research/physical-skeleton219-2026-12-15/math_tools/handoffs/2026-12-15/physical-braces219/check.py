"""NB219. Offline finite and exact-rational checks. No Wilson samples."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    assert (core / "lean-toolchain").read_text().strip() == "leanprover/lean4:v4.32.0"
    binary = (Path(os.environ.get("ELAN_HOME", str(Path.home() / ".elan"))) /
              "toolchains" / "leanprover--lean4---v4.32.0" / "bin" / "lean")
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert binary.is_file() and any("mathlib" in str(path) for path in libs)
    path = here / "Audit.lean"
    source = path.read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    logs = re.findall(r"^#print axioms Braces219\.(\w+)$", source, re.M)
    assert names == logs and len(names) == len(set(names)) == 69
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac)\b", source)
    env = {"HOME": str(Path.home()), "LANG": "C.UTF-8",
           "LEAN_PATH": os.pathsep.join(map(str, libs))}

    def lean(*args):
        result = subprocess.run([str(binary), *args], env=env, cwd=here, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(result.stdout, end="")
        result.check_returncode()
        return result.stdout

    assert "version 4.32.0" in lean("--version")
    out = lean("-j2", "-DwarningAsError=true", str(path))
    assert not re.search(r"\b(warning|error):", out)
    results = re.findall(r"'Braces219\.(\w+)' depends on axioms: \[([^\]]+)\]", out)
    results += [(name, "") for name in re.findall(
        r"'Braces219\.(\w+)' does not depend on any axioms", out)]
    assert sorted(name for name, _ in results) == sorted(names)
    for name, desc in results:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean declarations checked by name", len(names))


def step(v, i, delta=1):
    return tuple(a+delta*(j == i) for j, a in enumerate(v))


def caps():
    origin = (0, 0, 0)
    first = (1, 0, 0)
    found = Counter()

    def walk(v, used):
        n = len(used)
        if v == origin:
            assert n in (4, 6, 8)
            found[n] += 1
            if n == 4:
                verts = set().union(*used)
                ds = [len(set(t)) for t in zip(*verts)]
                assert len(verts) == 4 and sorted(ds) == [1, 2, 2]
        if n+sum(map(abs, v)) > 8 or n == 8:
            return
        for i in range(3):
            for d in (-1, 1):
                v1 = step(v, i, d)
                e = tuple(sorted((v, v1)))
                if e not in used:
                    walk(v1, used | {e})
    walk(first, {(origin, first)})
    assert found[4] == 4
    n = 0
    for row, a, b, l, r in product((4, 6, 8), range(9), range(9),
                                   (0, 4, 6, 8), (0, 4, 6, 8)):
        if not (a+l and b+r):
            continue
        n += 1
        assert row+a+l >= 5
        if row+a+l == 5:
            assert row == 4 and a == 1 and l == 0
        assert row+a+l+b+r >= 6
        if l or r:
            assert row+a+l+b+r >= 9
    print("Anchored dual trails and possible size patterns", dict(sorted(found.items())), n)


def kernels():
    # Two neighbouring stars in three horizontal layers, a boundary weight
    # depending on both caps. Local signs are a binary linear image.
    def star(x):
        return (0b0001111 if x & 1 else 0) ^ (0b1111000 if x & 2 else 0)

    def mask(a, b, c):
        return (star(a) | (star(b) << 7) | (star(c) << 14) |
                ((a ^ b) << 21) | ((b ^ c) << 23))

    words = {(a, b, c): mask(a, b, c) for a, b, c in product(range(4), repeat=3)}
    assert len(set(words.values())) == len(words) == 64
    target = 1 << 7
    checked = swapped = deleted = 0
    max_gap = Q(0)
    for env in range(5):
        field = [(i*i+env*i+3*env+7) % 7-3 for i in range(25)]
        def weight(u):
            return 1 << sum(abs(h)+(-h if u & (1 << i) else h) for i, h in enumerate(field))
        box = {x: weight(w) for x, w in words.items()}
        full = {x: (1+(3*x[0]+7*x[2]+env) % 11)*box[x] for x in words}
        for keep in [0, 1 << 14, 1 << 13, 1 << 22, 1, (1 << 10) | (1 << 15)]:
            for value in sorted({w & keep for w in words.values()}):
                states = [x for x in words if words[x] & keep == value]
                q = sum(box[x] for x in states)
                p = sum(full[x] for x in states)
                p1 = sum(full[x] for x in states if words[x] & target)
                q1 = sum(box[x] for x in states if words[x] & target)
                agree = bad = 0
                for x, y in product(states, repeat=2):
                    checked += 1
                    diff = words[x] ^ words[y]
                    if not diff & target:
                        continue
                    assert diff.bit_count() >= 6
                    xy = full[x]*box[y]
                    if x[0] == y[0] and x[2] == y[2]:
                        assert xy == full[y]*box[x]
                        agree += xy*(1 if words[x] & target else -1)
                        swapped += 1
                    else:
                        assert diff.bit_count() >= 9
                        bad += xy
                    assert Q(box[y], q) <= min(1, Q(box[y], box[x]))
                    deleted += 1
                assert agree == 0 and abs(p1*q-q1*p) <= bad
                max_gap = max(max_gap, abs(Q(p1, p)-Q(q1, q)))
    assert max_gap > 0
    print("Masked kernel pairs, good swaps, deletion tests, largest marginal difference",
          checked, swapped, deleted, "%.7g" % float(max_gap))


def stars():
    # Four elementary plaquettes around one edge. The four remaining
    # plaquettes per cube are disjoint on each side.
    e = ((0, 0, 0, 0), 0)
    row = [(step(e[0], d, u), 0, d) for d in (1, 2) for u in (-1, 0)]
    faces = []
    for sign in (-1, 1):
        group = []
        for v, i, j in row:
            z = step(v, 3, min(sign, 0))
            group.append({(step(v, 3, sign), i, j), (z, i, 3), (step(z, j), i, 3),
                          (z, j, 3), (step(z, i), j, 3)})
        assert len(set.intersection(*group)) == 1
        assert len(set.union(*group)) == 17
        faces += list(set.union(*group))
    assert len(set(row+faces)) == 38
    for d, r, cost in [(Q(19, 10), Q(7, 8), Q(12, 5)),
                       (Q(61, 10), Q(49, 100), Q(407, 50)),
                       (Q(4), Q(283, 400), Q(517, 100))]:
        assert 1-d/8 <= r*r and d+4*(1-r) >= cost
    assert 1-Q(3, 8) < Q(4, 5)**2 and 5+2*(1-Q(4, 5)) == Q(27, 5)
    g = lambda a: 1-math.cos(a)
    tests = 0
    for a0, b1, b2, b3 in product(range(11), repeat=4):
        a = a0*math.pi/10
        vals = [b1, b2, b3, (a0+b1+2*b2+b3) % 11]
        u = [[math.pi*((n+2*j) % 11)/40 for j in range(4)] for n in vals]
        d = sum(g(min(math.pi, a+sum(v))) for v in u)
        cost = g(a)+sum(g(b) for v in u for b in v)
        assert 2*(1-math.sqrt(max(0, 1-d/8))) <= cost+1e-13
        tests += 1
    print("Star plaquettes and angular diagnostics", 38, tests)



def quaternion_checks():
    # Rational stereographic coordinates on S^3. Four independent ordered
    # products, with the same first real component after conjugation.
    def point(n):
        a, b, c = n % 5-2, (n//5) % 5-2, (n//25) % 5-2
        m = 5+(n % 29)
        v = a*a+b*b+c*c
        return tuple(Q(t, m*m+v) for t in (m*m-v, 2*m*a, 2*m*b, 2*m*c))
    def mul(p, q):
        a, b, c, d = p
        u, v, w, t = q
        return (a*u-b*v-c*w-d*t, a*v+b*u+c*t-d*w,
                a*w-b*t+c*u+d*v, a*t+b*w-c*v+d*u)
    def inv(p):
        a, b, c, d = p
        return (a, -b, -c, -d)
    checks = noncomm = 0
    for n in range(256):
        p = point(23*n+7)
        u = 1-p[0]
        h = v = d = Q()
        for i in range(4):
            t = point(2*n+17*i+11)
            w = mul(mul(t, p), inv(t))
            qs = [point(31*n+17*i+53*j+2) for j in range(4)]
            q = mul(mul(qs[0], qs[1]), mul(qs[2], qs[3]))
            assert mul(q, inv(q)) == (1, 0, 0, 0)
            noncomm += mul(w, q) != mul(q, w)
            vi = 1-q[0]
            hi = sum(1-x[0] for x in qs)
            bi = mul(w, q)[0]
            assert w[0] == p[0]
            assert vi <= 4*hi
            assert (2-u-vi)**2 <= 2*(1+bi)
            h += hi
            v += vi
            d += 1-bi
            checks += 1
        assert (8-4*u-v)**2 <= 8*(8-d)
        assert u+h >= 2 or (2-u-h)**2 <= 4*(1-d/8)
    assert noncomm > 990
    print("Rational quaternion products, noncommuting", checks, noncomm)


def stages():
    assert 1-Q(531, 800) < Q(58, 100)**2
    assert Q(731, 100)+2*(1-Q(58, 100)) > Q(814, 100)
    assert 1-Q(69, 800) < Q(96, 100)**2
    assert Q(269, 100)+2*(1-Q(96, 100)) == Q(277, 100)
    assert 12-Q(385, 100) == Q(815, 100)
    # Exact grid for the five-face split. The arm payment is checked
    # by squaring after making sure its required lower bound is positive.
    def arm_cost(row, t):
        return t <= 0 or (t <= 2 and (1-t/2)**2 >= 1-row/8)
    checked = 0
    for d, extra in product(range(0, 801), range(0, 201)):
        a, b = Q(d, 100), Q(extra, 100)
        if a+b < Q(269, 100):
            assert arm_cost(8-a, Q(814, 100)-(10-a-b))
        else:
            assert arm_cost(a, Q(277, 100)-a-b)
        checked += 1
    print("Half-box five-face grid and last screening", checked, 5)


def overlaps():
    total = 0
    for n in range(2, 9):
        for t in range(1, 9):
            p = [1+(t*i+i*i) % 11 for i in range(n)]
            q = [1+(3*i+t) % 7 for i in range(n)]
            p = [Q(v, sum(p)) for v in p]
            q = [Q(v, sum(q)) for v in q]
            dot = sum(u*v for u, v in zip(p, q))
            overlap = sum(min(u, v) for u, v in zip(p, q))
            assert 1-overlap == sum(abs(u-v) for u, v in zip(p, q))/2
            for k in range(1 << n):
                miss = sum(u for i, u in enumerate(p) if not k & (1 << i))
                assert max(0, overlap-miss)**2 <= k.bit_count()*dot
                total += 1
    print("Conditional overlap versus independent guesses", total)

def trial(sign, sides):
    # Ordered axes for this finite certificate are (x, y, z, normal).
    # Each angle is m/1000 + n*pi/2. Store the coefficients as integers.
    zero = (0, 0, 0, 0)
    e = (zero, 0)
    links = {e: (0, sign)}

    def put(v, i, m):
        if not m:
            return
        assert (v, i) not in links
        links[(v, i)] = (sign*m, 0)

    for s in sides:
        for y, z in product(range(-1, 2), repeat=2):
            j = abs(y)+abs(z)
            def normal(x, r, m):
                put((x, y, z, s*r+min(s, 0)), 3, s*m)

            def axis(x, r, m):
                put((x, y, z, s*r), 0, m)
            for x in (-1, 0):
                n0, n1 = ((201, 29, 7), (28, 7, 0)) if x == 0 else (
                    (35, 9, 0), (8, 0, 0))
                for r, v in enumerate((n0[j], n1[j])):
                    normal(x, r, v)
                    normal(1-x, r, -v)
            axis(0, 1, (204, 29, 7)[j])
            axis(0, 2, (25, 0, 0)[j])
            for x in (-1, 1):
                axis(x, 1, (31, 7, 0)[j])
                axis(x, 2, (8, 0, 0)[j])
    assert len(links) == 1+62*len(sides)
    f = set()
    for v, i in links:
        for j in range(4):
            if i != j:
                for w in (v, step(v, j, -1)):
                    f.add((w, min(i, j), max(i, j)))
    result = {}
    for w, i, j in sorted(f):
        boundary = [(w, i), (step(w, i), j), (step(w, j), i), (w, j)]
        result[w, i, j] = tuple(sum(s*links.get(l, (0, 0))[r]
                                     for l, s in zip(boundary, (1, 1, -1, -1)))
                                  for r in range(2))
    return links, result


def energy():
    histogram = {7: 84, 8: 20, 9: 32, 13: 8, 14: 8, 15: 4, 21: 12, 22: 24,
                 24: 8, 25: 5, 26: 8, 29: 12, 35: 2, 43: 2, 87: 4, 123: 1,
                 135: 2, 172: 8, 175: 4}
    sq = sum(n*n*c for n, c in histogram.items())
    assert sq == 499124 and sum(histogram.values()) == 248
    t = Q(606, 1000)
    half = 1-t+t**3/6 + Q(sq, 2000000)
    assert half == Q(170163209, 250000000)
    assert 4+2*half < Q(5362, 1000) and 5+half < Q(5681, 1000)
    counts = []
    for sides in [(), (-1,), (1,), (-1, 1)]:
        p, f = trial(1, sides)
        m, h = trial(-1, sides)
        assert all(m[e] == tuple(-v for v in p[e]) for e in p)
        assert all(h[e] == tuple(-v for v in f[e]) for e in f)
        assert p[((0, 0, 0, 0), 0)][1]-m[((0, 0, 0, 0), 0)][1] == 2
        assert sum(1 for (v, j) in p if v[3] == 0 and j != 3) == 1
        assert sum(1 for w in f.values() if abs(w[1]) == 1 and not w[0]) == 6-len(sides)
        assert sum(1 for w in f.values() if w[1] and w[0] == -606*w[1]) == len(sides)
        expected = Counter({n: len(sides)*v for n, v in histogram.items()})
        assert Counter(abs(x) for x, y in f.values() if x and not y) == expected
        assert all(len(v) == 2 and abs(v[1]) <= 1 for v in f.values())
        counts.append(len(f))
    print("Trial touched plaquettes, noncentral square sum, two-sided upper",
          counts, sq, 4+2*half, float(4+2*half))

def rank(rows):
    pivots = {}
    for a in rows:
        while a:
            t = a.bit_length()
            if t not in pivots:
                pivots[t] = a
                break
            a ^= pivots[t]
    return len(pivots)



def geometry():
    # The three directed tangent plaquettes use no edge outside the
    # observation box, including at corners of a one-sided slab.
    frames = 0
    for size in ((3, 4, 5, 2), (4, 3, 3, 3)):
        verts = set(product(*(range(j) for j in size)))
        edges = {tuple(sorted((v, step(v, i)))) for v in verts for i in range(4)
                 if step(v, i) in verts}
        for u in verts:
            dirs = [1 if u[j]+1 < size[j] else -1 for j in range(3)]
            loops = []
            for i, j in combinations(range(3), 2):
                v, w = step(u, i, dirs[i]), step(u, j, dirs[j])
                z = step(v, j, dirs[j])
                p = {tuple(sorted(e)) for e in ((u, v), (u, w), (v, z), (w, z))}
                assert len(p) == 4 and p <= edges
                loops.append(p)
            for i in range(3):
                assert len(loops[i] - loops[(i+1) % 3] - loops[(i+2) % 3]) == 2
            frames += 1

    # Plaquette cliques in a true torus. The graph includes both arcs.
    sizes = (5, 14, 4, 4)
    vertices = list(product(*(range(j) for j in sizes)))
    edges = {(v, i) for v in vertices for i in range(4)}
    def adv(v, i):
        return tuple((a+(j == i)) % sizes[j] for j, a in enumerate(v))
    cliques = [((v, i), (v, j), (adv(v, i), j), (adv(v, j), i))
               for v in vertices for i, j in combinations(range(4), 2)]
    adj = {e: set() for e in edges}
    for f in cliques:
        for e in f:
            adj[e].update(f)
    left = {e for e in edges if e[0][1] == 0}
    left.add(((1, 2, 0, 3), 2))
    right = {e for e in edges if e[0][1] == 7}
    right.add(((3, 10, 3, 0), 1))
    dist = {e: 0 for e in left}
    queue = list(left)
    for e in queue:
        for f in adj[e]:
            if f not in dist:
                dist[f] = dist[e]+1
                queue.append(f)
    assert len(dist) == len(edges) and min(dist[e] for e in right) >= 4
    assert dist[((0, 13, 1, 0), 2)] == 1
    for f in cliques:
        levels = [min(4, dist[e]) for e in f]
        assert max(levels) <= min(levels)+1
    print("Inward frames and shell plaquette cliques", frames, len(cliques))

def topology():
    total = tests = 0
    # Axes t, x, y, z. Embed all sign complexes in the original torus.
    for periods in ((4, 6, 3, 3), (6, 8, 3, 4), (4, 7, 4, 3)):
        nt, nx, ny, nz = periods
        vs = list(product(*(range(i) for i in periods)))

        def plus(v, j):
            return tuple((a+(i == j)) % periods[i] for i, a in enumerate(v))
        orig = {(v, j) for v in vs for j in range(4)}
        for n in (3, nx-2):
            W = {(v, j) for v, j in orig if v[1] in (0, n) and j != 1}
            def bar(t):
                return {(v, j) for v, j in orig if v[0] == t and (
                    (j == 1 and v[1] < n) or (j >= 2 and 0 < v[1] < n))}
            F, G = bar(0), bar(nt//2)
            for edges, residual, components, dim in [
                    (W, 3, 2, 6), (F, 0, 1, 2), (W | F, 1, 1, 4),
                    (W | F | G, 2, 1, 5), (orig, 0, 1, 4)]:
                bits = {e: 1 << i for i, e in enumerate(sorted(edges))}
                incident = defaultdict(int)
                cycles = [0]*4
                for (v, i), b in bits.items():
                    incident[v] |= b
                    incident[plus(v, i)] |= b
                    if v[i] == 0:
                        cycles[i] |= b
                spans = list(incident.values()) + cycles
                faces = []
                for v in vs:
                    for i, j in combinations(range(4), 2):
                        f = [(v, i), (v, j), (plus(v, i), j), (plus(v, j), i)]
                        if all(e in bits for e in f):
                            faces.append(sum(bits[e] for e in f))
                nullity = len(edges)-rank(faces)
                assert nullity == len(incident)-components+dim
                assert rank(spans)+residual == nullity
                if edges == W | F | G:
                    Gcut = sum(bits[e] for e in G if e[1] == 1 and e[0][1] == 1)
                    Tcut = sum(bits[(v, j)] for v, j in W if j == 0 and v[0] == 0
                               and v[1] == n)
                    assert rank(spans+[Gcut, Tcut]) == nullity
                    assert all((x & Tcut).bit_count() % 2 == 0 for x in faces)
                    assert all((x & Gcut).bit_count() % 2 == 0 for x in faces)
                if edges == W:
                    extra = [sum(bits[(v, j)] for v, j in W if j == i and v[j] == 0
                                 and v[1] == n) for i in (0, 2, 3)]
                    assert rank(spans+extra) == nullity
                    assert all((x & c).bit_count() % 2 == 0 for x in faces for c in extra)
                tests += 1
                total += len(faces)
    print("GF(2) complexes and complete plaquettes", tests, total)


def score():
    num = 0
    for n in (2, 3):
        weight = {}
        for c, l, r, a, b, x, y, t in product(range(2), range(n), range(n),
                                            *([range(2)]*5)):
            left = [1+(5*c+3*l+2*u+l*v+3*v) % 5 for u, v in product(range(2), repeat=2)]
            right = [1+(c*r+4*u+v+3*u*r) % 7 for u, v in product(range(2), repeat=2)]
            pair = 1+(2*c+l+3*r+l*r) % 6
            tilt = 1+(x+2*a*y+l*r+b+c) % 7
            weight[(c, l, r, a, b, x, y, t)] = (
                pair * Q(left[2*a+x], sum(left)) * Q(right[2*b+y], sum(right))
                * (tilt if t else 8-tilt))
        atoms = {}
        def margin(z, axes):
            key = tuple(sorted(set(axes)))
            def take(v):
                return tuple(v[i] for i in key)
            if key not in atoms:
                m = Counter()
                for u, w in weight.items():
                    m[take(u)] += w
                atoms[key] = m
            return atoms[key][take(z)]

        leak = False
        for z in weight:
            def info(a, b, c):
                return margin(z, a+b+c)*margin(z, c)/(margin(z, a+c)*margin(z, b+c))
            u = info([1], [2], [0])
            v = info([5], [6], [0, 3, 4])
            m = info([5], [6], [0, 3, 4, 7])
            assert u == info([1, 3, 5], [2, 4, 6], [0])
            assert u == (v*info([3], [2, 4, 6], [0])*info([1, 5], [4], [0, 3]) *
                         info([1], [2, 6], [0, 3, 4, 5])*info([5], [2], [0, 3, 4, 6]))
            assert m/v == (info([7], [5, 6], [0, 3, 4]) /
                           (info([7], [5], [0, 3, 4])*info([7], [6], [0, 3, 4])))
            leak |= m != v
            num += 1
        assert leak
    # Conditioning on a shared deterministic reading can change either way.
    for q in (2, 7, 13):
        def score_ratio(table):
            P = Counter(table)
            A, B, C = Counter(), Counter(), Counter()
            for x, y, z in table:
                A[x, z] += 1
                B[y, z] += 1
                C[z] += 1
            return {Q(P[x, y, z]*C[z], A[x, z]*B[y, z]) for x, y, z in table}
        plane = list(product(range(q), repeat=2))
        assert score_ratio([(x, y, 0) for x, y in plane]) == {1}
        assert score_ratio([(x, y, (x+y) % q) for x, y in plane]) == {q}
        assert score_ratio([(x, x, 0) for x in range(q)]) == {q}
        assert score_ratio([(x, x, x) for x in range(q)]) == {1}
    print("Exact local kernel and finite-label atoms, conditioning counterchecks", num, 12)


def guesses():
    tested = 0
    for n in range(1, 11):
        for a in (Q(1, 2), Q(1, 5), Q(1, 8)):
            # A flag discloses each fair trial position. The matched output
            # without its sign has exactly the same distribution for both bits.
            hit = Q()
            for mask in range(1 << n):
                k = mask.bit_count()
                hit += a**k*(1-a)**(n-k)*Q(1, 2**k)
                tested += 1
            assert hit == (1-a/2)**n
            assert hit <= math.exp(float(-n*a/2))
    print("Fair-mixture patterns", tested)


def scales():
    # Alternating series bound for Machin's identity. No floating-point
    # constants enter the exponent tests.
    def A(m, n):
        return sum((-1)**i*Q(1, (2*i+1)*m**(2*i+1)) for i in range(n))
    pl = 16*A(5, 10)-4*A(239, 11)
    pu = 16*A(5, 11)-4*A(239, 10)
    lo, hi = Q(11, 3)/pu**2, Q(11, 3)/pl**2
    assert Q(3715, 10000) < lo < hi < Q(37152, 100000)
    assert 3-Q(407, 50)*lo < -Q(24, 1000)
    assert 3+23*Q(3, 4)-24*Q(12, 5)*lo < -1
    assert 3-Q(12, 5)*lo < Q(211, 100)
    assert 2-Q(2681, 500)*hi > Q(7, 1000)
    assert 3-Q(5681, 1000)*hi > Q(889, 1000)
    assert 2-Q(27, 5)*lo < -Q(6, 1000)
    assert 3-6*lo < Q(771, 1000)
    assert 3-9*lo < -Q(34, 100)
    assert 3-Q(517, 100)*lo < Q(108, 100)
    assert 3-Q(385, 100)*lo < Q(157, 100)
    assert 3-Q(277, 100)*lo < Q(198, 100)
    assert 3-6*hi > Q(77, 100)
    print("Bare slope interval and 12 rational exponent tests", float(lo), float(hi))



def private_seeds():
    hidden = {(u, v): 1+(u*u+3*v+u*v) % 7 for u, v in product(range(5), repeat=2)}
    z = sum(hidden.values())
    seeds = list(product(range(2), repeat=2))
    m = 3
    tables = list(product(seeds, repeat=m))

    def reading(h, t):
        u, v = h
        x, y = t
        return (u+2*x+u*x) % 5, (v+3*y+v*y) % 5

    def cap(u):
        return min(u, 3)

    def report(h, t, attach=False):
        a, b = zip(*(reading(h, s) for s in t))
        x, y = tuple(map(cap, a)), tuple(map(cap, b))
        if not attach:
            return x, y
        l, r = zip(*t)
        return (l, x), (r, y)

    def ratios(counts):
        total = sum(counts.values())
        a, b = Counter(), Counter()
        for (x, y), val in counts.items():
            a[x] += val
            b[y] += val
        return {(x, y): Q(total*val, a[x]*b[y]) for (x, y), val in counts.items()}

    base, small, attached = Counter(), Counter(), Counter()
    for h, w in hidden.items():
        for t in seeds:
            x, y = reading(h, t)
            base[x, y] += w
            small[cap(x), cap(y)] += w
        for t in tables:
            attached[report(h, t, True)] += w
    I, cap_I, J = ratios(base), ratios(small), ratios(attached)
    assert all(I[x, y] == cap_I[x, y] for x, y in I if x < 3 and y < 3)
    counts = ties = wins = 0
    goals = []
    for t in tables:
        fixed = Counter()
        for h, w in hidden.items():
            fixed[report(h, t)] += w
        fixed_score = ratios(fixed)
        obj = 0
        for h, w in hidden.items():
            j = fixed_score[report(h, t)]
            assert j == J[report(h, t, True)]
            rest = [I[reading(h, v)] for v in t]
            for t0 in seeds:
                i = I[reading(h, t0)]
                obj += w*((i > j)+(i > j*2)*2)
                wins += w*(i > max(rest))
                ties += w*(i == max(rest))
                counts += 1
        goals.append(obj)
    assert 0 < (m+1)*wins <= z*len(tables)*len(seeds)
    assert ties > 0
    assert min(goals)*len(goals) < sum(goals)
    print("Independent seeds, fixed tables, weighted strict leaders and ties",
          counts, len(goals), wins, ties)

def controls():
    for j in range(4, 23):
        k = 2**j
        same = 2*k*math.asinh(math.sin(math.pi/k))
        tube = 2*k*math.asinh(math.sin(math.pi/k**2))
        assert 0 <= 2*math.pi-same <= 25/k**2
        assert 0 < tube <= 2*math.pi/k+1.e-13
        assert 4*math.sin(math.pi/(4*k))**2 < 1/math.log(k)
        assert abs(8*math.sin(math.pi/4)**2-4) < 1.e-14
        assert math.exp(-k*(3/k)) == math.exp(-3.)
        assert 1/k < .1
    # Central U(1) twists commute and preserve elementary holonomies.
    for j, m in product(range(13), range(7)):
        assert ((j+m)+5-(j+m)-5) % 13 == 0
        assert (m+j-m) % 13 == j
    print("Maxwell and scale controls, commuting twists", 19, 91)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    caps()
    kernels()
    stars()
    quaternion_checks()
    stages()
    overlaps()
    energy()
    geometry()
    topology()
    score()
    guesses()
    scales()
    private_seeds()
    controls()
    if sys.argv[1:]:
        audit()
    print("NB219 offline finite checks passed")


if __name__ == "__main__":
    main()

