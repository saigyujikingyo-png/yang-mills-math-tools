"""Original finite audits for physical-chamber193. No production data or generated files."""
import argparse
import math
import os
import re
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def lean():
    root = HERE.parents[3] / "VerifiedCore"
    toolchain = (root / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in p.parts for p in libs)
    path = HERE / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(names)) == len(names) == 81
    assert names == re.findall(r"^#print axioms (\w+)", src, re.M)
    run = subprocess.run(
        ["elan", "run", toolchain, "lean", "-j1", "-DwarningAsError=true", str(path)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    deps = re.findall(r"'Chamber193\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    deps += [(n, "") for n in re.findall(
        r"'Chamber193\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names), run.stdout
    for n, val in deps:
        assert not val or set(val.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print("Lean", len(names), toolchain, "single-threaded, warnings fatal, standard axioms only")


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def normalize(table):
    s = sum(table.values())
    return {a: F(p, s) for a, p in table.items()}


def marginal(p, key):
    out = defaultdict(F)
    for z, v in p.items():
        out[key(z)] += v
    return dict(out)


@lru_cache(None)
def sqrt_up(q):
    scale = 1 << 38
    k = math.isqrt(q.numerator*scale**2//q.denominator)
    lo, hi = F(k, scale), F(k+1, scale)
    assert lo**2 <= q < hi**2
    return lo if lo**2 == q else hi


def reverse_square(a, i, j, x, y):
    return F(a[i][y]*a[x][j], a[i][j]*a[x][y])


def join(a, b):
    return [[a[i][j]*b[y][x] for j, y in product(BITS, repeat=2)]
            for i, x in product(BITS, repeat=2)]


def colored_bridges():
    rng = Random(4193)
    grids = fragments = stopping = split = occupied = 0
    for dim, n, rep in [(2, 5, k) for k in range(7)] + [(3, 4, k) for k in range(4)] + [(4, 3, 0)]:
        def arm():
            return [[rng.randrange(1, 8) + (11 if i == j else 0)
                     for j in BITS] for i in BITS]
        times = tuple(range(n+1))
        states = range(dim)
        maps = {}
        for k in range(n):
            maps[k, k+1] = join(arm(), arm()) if dim == 4 else [
                [rng.randrange(1, 5) + ((24 if rep % 2 else 5) if i == j else 0)
                 for j in states] for i in states]
        for a in range(n):
            for b in range(a+2, n+1):
                maps[a, b] = matmul(maps[a, b-1], maps[b-1, b])
        start, alt = 0, dim-1
        m = maps[0, n]
        left, right = F(m[alt][start], m[start][start]), F(m[start][alt], m[alt][alt])
        lam2 = left * right
        assert lam2 == reverse_square(m, start, start, alt, alt)
        colors = {0: {start: 0, alt: 1}, n: {start: 0, alt: 1}}
        for k in times[1:-1]:
            f = maps[0, k]
            colors[k] = {u: int(F(f[alt][u], f[start][u])**2 > left/right)
                         for u in states}
            if k > 1:
                h, a = maps[0, k-1], maps[k-1, k]
                for v in states:
                    assert sum(F(h[start][u]*a[u][v], f[start][v]) *
                               F(h[alt][u], h[start][u]) for u in states) == F(f[alt][v], f[start][v])

        def paths(cuts, a, b):
            p = {}
            for mid in product(states, repeat=len(cuts)-2):
                xs = (a,)+mid+(b,)
                mass = math.prod(maps[j, k][u][v]
                                 for j, k, u, v in zip(cuts, cuts[1:], xs, xs[1:]))
                p[xs] = F(mass, m[a][b])
            assert sum(p.values()) == 1
            return p

        def label(cuts, z):
            return tuple(colors[t][x] for t, x in zip(cuts, z))

        def retained(cuts, a, d):
            law = paths(cuts, a, a)
            good = {x: p for x, p in law.items() if set(label(cuts, x)) == {d}}
            assert (1-sum(good.values()))**2 <= lam2
            return good

        def switches(cuts, a, b, d):
            # The mass remaining in the other color after its first exit.
            q = defaultdict(F)
            for xs, value in paths(cuts, a, b).items():
                marks = label(cuts, xs)
                j = marks.index(1-d)
                if set(marks[j:]) == {1-d}:
                    q[j-1] += value
            assert sum(q.values()) <= 1
            return q

        for k in range(n):
            for mid in combinations(times[1:-1], k):
                cuts = (0,)+mid+(n,)
                good0, good1 = retained(cuts, start, 0), retained(cuts, alt, 1)
                s0, s1 = switches(cuts, start, alt, 0), switches(cuts, alt, start, 1)
                grids += 1
                for j, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
                    a = maps[lo, hi]
                    mass = sum(px*py*reverse_square(a, x[j], x[j+1], y[j], y[j+1])
                               for x, px in good0.items() for y, py in good1.items())
                    assert mass == lam2*s0[j]*s1[j]
                    fragments += 1
                    occupied += len(good0)*len(good1)

        # Refine an interval with inherited coloring, not a freshly balanced one.
        for lo, mid, hi in combinations(times, 3):
            a, b, c = maps[lo, mid], maps[mid, hi], maps[lo, hi]
            for i, u in product(colors[lo], repeat=2):
                if colors[lo][i] != 0 or colors[lo][u] != 1:
                    continue
                for j, v in product(colors[hi], repeat=2):
                    if colors[hi][j] != 0 or colors[hi][v] != 1:
                        continue
                    parent = reverse_square(c, i, j, u, v)
                    direct = [F(0), F(0)]
                    crossed = [[F(0), F(0)], [F(0), F(0)]]
                    for w in states:
                        d = colors[mid][w]
                        crossed[0][1-d] += F(a[i][w]*b[w][v], c[i][v])
                        crossed[1][d] += F(a[u][w]*b[w][j], c[u][j])
                    for x, y in product(states, repeat=2):
                        if (colors[mid][x], colors[mid][y]) != (0, 1):
                            continue
                        w = F(a[i][x]*b[x][j]*a[u][y]*b[y][v], c[i][j]*c[u][v])
                        direct[0] += w*reverse_square(a, i, x, u, y)
                        direct[1] += w*reverse_square(b, x, j, y, v)
                    assert all(sum(row) == 1 for row in crossed)
                    for j0 in BITS:
                        assert direct[j0] == parent*crossed[0][j0]*crossed[1][j0]
                    # sqrt(direct[0])+sqrt(direct[1]) <= sqrt(parent), without rounding.
                    assert parent >= sum(direct)
                    assert (parent-sum(direct))**2 >= 4*direct[0]*direct[1]
                    split += 1

        # A nested, data-dependent order. Test the maximum against an upper enclosure.
        seq = paths(times, start, start)
        other = paths(times, alt, alt)
        levels = (F(1, 8), F(1, 2), F(3, 2), F(5))
        failures = {t: F(0) for t in levels}
        for x, px in seq.items():
            for y, py in other.items():
                cuts = [0, n]
                worst = F(0)
                while True:
                    cost = sum(sqrt_up(reverse_square(maps[i, j], x[i], x[j], y[i], y[j]))
                               for i, j in zip(cuts, cuts[1:]))
                    worst = max(worst, cost)
                    if len(cuts) == n+1:
                        break
                    missing = sorted(set(times)-set(cuts))
                    k = sum(x[t]+2*y[t] for t in cuts) % len(missing)
                    cuts = sorted(cuts+[missing[k]])
                for t in levels:
                    if worst > t:
                        failures[t] += px*py
                stopping += 1
        for t, mass in failures.items():
            assert mass**2 <= (2+1/t)**2 * lam2
    print("Exact first exit", grids, "grids,", fragments, "switches,", occupied,
          "occupied pairs,", split, "inherited refinements,", stopping, "adaptive pairs")


def density_checks():
    rng = Random(193512)
    count = pairs = 0
    for rep in range(8):
        base = normalize({e: rng.randrange(1, 7) for e in range(3)})
        rows = {}
        for e in base:
            def matrix(n):
                return [[rng.randrange(1, 11)+(5 if i == j else 0) for j in range(n)] for i in range(n)]
            a, b, f, d = matrix(2), matrix(2), matrix(4), matrix(4)
            h = join(a, b)
            raw = {(i, j): f[0][i]*h[i][j]*d[j][0] for i, j in product(range(4), repeat=2)}
            p = normalize(raw)
            x = marginal(p, lambda v: v[0])
            y = marginal(p, lambda v: v[1])
            ratio = {(i, j): w/(x[i]*y[j]) for (i, j), w in p.items()}
            link = {}
            for (i, j), (u, v) in product(p, repeat=2):
                k = reverse_square(h, i, j, u, v)
                assert k == ratio[i, v]*ratio[u, j]/(ratio[i, j]*ratio[u, v])
                km = reverse_square(a, i//2, j//2, u//2, v//2)
                kp = reverse_square(b, j % 2, i % 2, v % 2, u % 2)
                assert km*kp == k
                link[i, j, u, v] = (sqrt_up(k), sqrt_up(min(km, kp)))
                pairs += 1
            rows[e] = (p, ratio, link)
        for level in (F(1, 2), F(3, 2), F(2), F(4)):
            one = two = full = half = F(0)
            for e, prior in base.items():
                p, ratio, link = rows[e]
                good = [z for z in p if ratio[z] >= level]
                g = sum(p[z] for z in good)
                one += prior*g
                two += prior*g*g
                for i, j in good:
                    assert sum(p[u, v]*ratio[i, v] for u, v in p) == 1
                    assert sum(p[u, v]*ratio[u, j] for u, v in p) == 1
                    for u, v in good:
                        k, side = link[i, j, u, v]
                        w = prior*p[i, j]*p[u, v]
                        full += w*k
                        half += w*side
            assert one**2 <= two and full*level <= 1 and half**2*level <= two
            count += 1
    print("Shared exterior", pairs, "two-arm cross ratios,", count, "density selections")


def log_range(x):
    """Rigorous rational enclosure of log(x) for positive rational x."""
    assert x > 0
    def local(u):
        assert 1 <= u <= 2
        r = (u-1)/(u+1)
        lo = 2*sum(r**(2*k+1)/(2*k+1) for k in range(10))
        return lo, lo + 2*r**21/(21*(1-r*r))
    p = 0
    while x < 1:
        x *= 2
        p -= 1
    while x > 2:
        x /= 2
        p += 1
    lo, hi = local(x)
    a, b = local(F(2))
    return lo + min(p*a, p*b), hi + max(p*a, p*b)


def entropy_clip():
    # C is visible on each local record. h is a hidden, commonly held exterior bit.
    count = 0
    for n in (2, 3):
        states = tuple(product(BITS, repeat=2))
        prior = {e: F(1, 2**(n+1)) for e in product(BITS, repeat=n+1)}
        base = {(c, x, y): F(4 if x == y else 1, 20) for c, x, y in product(BITS, repeat=3)}
        assert sum(base.values()) == 1
        truth = defaultdict(F)
        rows = {}
        for e, w in prior.items():
            raw = {}
            for coords in product(states, repeat=n):
                marks = tuple((e[j],)+v for j, v in enumerate(coords))
                parity = sum(x+y for x, y in coords) % 2
                tilt = 10 + (-1)**(e[-1]+parity)*3 + (-1)**parity
                raw[marks] = tilt*math.prod(base[v] for v in marks)
            rows[e] = normalize(raw)
            for a, p in rows[e].items():
                truth[a] += w*p
        ref = {a: math.prod(base[v] for v in a) for a in truth}
        assert sum(truth.values()) == sum(ref.values()) == 1
        tv = sum(max(p-ref[a], F(0)) for a, p in truth.items())
        assert tv > 0
        gate = {a: F(a[0][1] == a[-1][2]) for a in truth}
        clip = {a: gate[a]*min(1, ref[a]/p) for a, p in truth.items()}
        joint = defaultdict(F)
        amount = weight = F(0)
        law = defaultdict(F)
        for e, prior_e in prior.items():
            q = {a: w*clip[a] for a, w in rows[e].items() if clip[a]}
            m = sum(q.values())
            amount += prior_e*sum(w*gate[a] for a, w in rows[e].items())**2
            weight += prior_e*m**2
            for a, w in q.items():
                law[a] += prior_e*m*w
            for a, w in q.items():
                for b, w2 in q.items():
                    for x, y in zip(a, b):
                        assert x[0] == y[0]
                        joint[x, y] += prior_e*w*w2/n
                    count += 1
        assert amount-2*tv <= weight <= amount
        assert sum(law.values()) == sum(joint.values()) == weight
        assert all(v <= ref[a] for a, v in law.items())
        assert all(v == joint[y, x] for (x, y), v in joint.items())
        mu = marginal(normalize(joint), lambda a: a[0])
        assert all(mu[v] == sum(t*a.count(v) for a, t in law.items())/(weight*n) for v in mu)
        upper = sum(u*log_range(u/base[x])[1] for x, u in mu.items())
        assert n*upper <= log_range(1/weight)[0]
    print("Clipped product reference", count, "latent iid pairs, rational KL bounds")


def proposals():
    rng = Random(209193)
    count = menus = rows = 0
    for context in range(5):
        states = tuple(product(BITS, repeat=2))
        # S and Y are pinned before forming each conditional table.
        raw = {(a, b, y, k): rng.randint(1, 9)**2
               for a, b, y, k in product(BITS, repeat=4)}
        for pinned in (None, 0, 1):
            source = {(a, b, (y, k) if pinned is None else (k,)): w
                      for (a, b, y, k), w in raw.items() if pinned is None or y == pinned}
            table = marginal(source, lambda z: z[:2])
            p = normalize(table)
            x = marginal(p, lambda z: z[0])
            y = marginal(p, lambda z: z[1])
            f = {(i, j): w/(x[i]*y[j]) for (i, j), w in p.items()}
            free = tuple(product(BITS, repeat=(2 if pinned is None else 1)))
            pairs = tuple(product(free, repeat=2))
            k = {u: normalize({v: rng.randrange(1, 6) for v in pairs}) for u in pairs}
            l = {v: normalize({u: rng.randrange(1, 6) for u in pairs}) for v in pairs}
            for (a, b), (c, d) in product(states, repeat=2):
                H = F(table[a, b]*table[c, d], table[a, d]*table[c, b])
                assert H == f[a, b]*f[c, d]/(f[a, d]*f[c, b])
                direct = {(u, v): source[a, b, u] * source[c, d, v] for u, v in pairs}
                other = {(u, v): source[a, d, u] * source[c, b, v] for u, v in pairs}
                assert H == F(sum(direct.values()), sum(other.values()))
                row = normalize(direct)
                total = F(0)
                for u in pairs:
                    for v in pairs:
                        neg = F(other[v]*l[v][u], direct[u]*k[u][v])
                        total += row[u]*k[u][v]*neg
                        count += 1
                assert total == 1/H
                sparse = sum(row[u]*F(other[u]*l[u][u], direct[u]) for u in pairs)
                assert sparse < 1/H
                opts = {u: F(other[u], direct[u]) for u in pairs}
                flip = {u: F(other[u[::-1]], direct[u]) for u in pairs}
                assert sum(row[u]*opts[u] for u in pairs) == 1/H
                assert sum(row[u]*flip[u] for u in pairs) == 1/H
                # Choosing the most favorable map after seeing u can break the identity.
                if sum(row[u]*max(opts[u], flip[u]) for u in pairs) > 1/H:
                    menus += 1
                for t in (F(1, 3), F(4, 3), F(5)):
                    for w in (F(1, 4), F(1, 2), F(3, 4)):
                        bad = sum(row[u] for u in pairs if max(w*opts[u], (1-w)*flip[u]) >= t)
                        assert bad*H*t <= 1
                rows += 1
    assert menus
    print("Conditional proposals", rows, "endpoint pairs,", count, "proposal edges,",
          menus, "unpriced choices violating equality")


def seams():
    shape = (16, 16, 3, 3)
    pts = tuple(product(*map(range, shape)))
    rng = Random(193193)
    def plus(pt, d):
        return pt[:d] + ((pt[d]+1) % shape[d],) + pt[d+1:]
    edges = {(x, j): (x, plus(x, j)) for x in pts for j in range(4)}
    faces = [((x, i), (plus(x, i), j), (plus(x, j), i), (x, j))
             for x in pts for i, j in combinations(range(4), 2)]
    H = {e for e, (x, y) in edges.items() if x[0] == y[0] and x[0] in (3, 6, 10, 13)
         and 4 <= x[1] <= 12 and 4 <= y[1] <= 12}
    V = {e for e, (x, y) in edges.items() if x[1] == y[1] and x[1] in (4, 12)
         and 3 <= x[0] <= 13 and 3 <= y[0] <= 13}
    distance = {e: min(abs(p[1]-j) for p in ends for j in (4, 12)) for e, ends in edges.items()}
    C = {e for e in H if distance[e] <= 2}
    T = {e for e, (x, y) in edges.items() if x[0] == y[0] and x[0] in (0, 1)}
    Y = {e for e, ends in edges.items() if all(7 <= x[0] <= 9 and 7 <= x[1] <= 9 for x in ends)}
    A, B = H-C, V-C
    assert H & V and H & V <= C and A and B and A.isdisjoint(B)
    observed = A | B
    counts = nonempty = 0
    for common in (T | C, T | C | Y):
        assert observed.isdisjoint(common)
        x = {e: rng.choice((-1, 1)) for e in edges}
        y = {e: x[e] if e in common else rng.choice((-1, 1)) for e in edges}
        swapped = {e for e in edges if distance[e] <= 1 and e not in common}
        assert B <= swapped and A.isdisjoint(swapped)
        xp = {e: y[e] if e in swapped else x[e] for e in edges}
        yp = {e: x[e] if e in swapped else y[e] for e in edges}
        def tr(field, face):
            return math.prod(field[e] for e in face)
        for face in faces:
            changed = (tr(x, face)+tr(y, face)-tr(xp, face)-tr(yp, face))
            mix = bool(swapped.intersection(face) and set(face)-swapped-common)
            if mix:
                assert observed.isdisjoint(face)
            else:
                assert changed == 0
            nonempty += changed != 0
            counts += 1
    assert nonempty > 0
    print("4D common walls", counts, "face checks,", nonempty, "nonzero free seam terms")


def red_team():
    # The changing heat scale. Direct samples almost always use off-diagonal entries.
    for m in (2, 4, 8, 16, 64, 100):
        size, k = m**8, F(1, m**4)
        diag = k+(1-k)/size
        off = (1-k)/size
        assert diag+(size-1)*off == 1 and diag < 2*k
        kap = off/diag
        assert kap == F(m**4-1, m**8+m**4-1)
        assert m*m*kap < F(1, m*m)
        assert off*off <= min(u*v for u, v in product((diag, off), repeat=2))
    # The hidden class counterexample. The labels only count as typical when sharing E.
    examples = 0
    for q in (2, 3, 4, 5, 6):
        cells = tuple(product(range(q), repeat=2))
        source = {}
        kernel = {(i, j): (F(1) if i[0] != j[0] or i == j else F(1, q*q))
                  for i, j in product(cells, repeat=2)}
        for e in range(q):
            w = {x: F(1) if x[0] == e else F(1, q**5) for x in cells}
            row = {(i, j): w[i]*w[j]*k for (i, j), k in kernel.items()}
            assert sum(row.values()) <= q+2
            law = normalize(row)
            source[e] = law
            pm = marginal(law, lambda z: z[0])
            assert all(law[x, x]/pm[x]**2 >= F(q, 4) for x in cells if x[0] == e)
            assert sum(law[x, x] for x in cells if x[0] == e) >= 1-F(2, q)
        aligned = F(0)
        independent = F(0)
        for i, j in product(cells, repeat=2):
            ratio = 1/(kernel[i, j]*kernel[j, i])
            assert ratio == (q**4 if i[0] == j[0] and i != j else 1)
            if ratio > 1:
                aligned += source[i[0]][i, i]*source[i[0]][j, j]/q
                independent += source[i[0]][i, i]*source[j[0]][j, j]/q**2
                examples += 1
        assert aligned == q*independent and independent <= F(1, q)
    # Same good marginals, arbitrary pairing may enforce opposite diagonals.
    for m in (3, 4, 12, 20):
        eps, noise = F(1, m*m), F(1, m)
        k = [[1, eps], [eps, 1]]
        pi = {(a, b): (noise if a != b else 1-noise)/2 for a, b in product(BITS, repeat=2)}
        cost = {(i, j, x, y): min(1, sqrt_up(reverse_square(k, i, j, x, y)))
                for (i, j), (x, y) in product(pi, repeat=2)}
        assert all(c == (sqrt_up(eps*eps) if i == j and x == y and i != x else 1)
                   for (i, j, x, y), c in cost.items())
        forced = sum(p*cost[i, j, 1-i, 1-j] for (i, j), p in pi.items())
        assert forced < (1+eps)/2
        for a in range(m+1):
            for b in range(m+1-a):
                assert 1-2*F(a, m)*F(b, m)*(1-eps) >= (1+eps)/2
    # Linear order and the exceptional path cost.
    for n in (2, 5, 10, 20, 40):
        eps = F(1, n*n)
        a = ((1+eps)**n+(1-eps)**n)/2
        b = ((1+eps)**n-(1-eps)**n)/2
        assert b/a <= n*eps and F(n)*eps/a**2 >= b/a/2
        # At zero interior jump rate the two bridges can coincide on the whole plateau.
        assert 2*eps**2/(1+eps**2)**2 > 0
    print("Red teams", examples, "matched classes, rare heat diagonals, iid restriction, linear order")


def midpoint():
    rng = Random(193036)
    crosses = gram_checks = moments = predictors = 0
    cells = tuple(product(BITS, repeat=2))
    for run in range(4):
        def square():
            return [[(rng.randrange(1, 6)+(5 if a == b else 0))**2 for b in BITS] for a in BITS]
        M, phi, score = {}, {}, {}
        for side, step in cells:
            left, right = square(), square()
            mat = matmul(left, right)
            M[side, step] = mat
            for i, j in cells:
                raw = [left[i][v]*right[v][j] for v in BITS]
                k = [F(t, mat[i][j]) for t in raw]
                roots = [math.isqrt(t) for t in raw]
                assert sum(k) == 1 and all(x*x == y for x, y in zip(roots, raw))
                feature = [F(roots[x]*roots[y], mat[i][j]) for x, y in cells]
                phi[side, step, i, j] = feature
                assert sum(t*t for t in feature) == 1
                for u, v in cells:
                    num = sum(roots[r]*math.isqrt(left[u][r]*right[r][v]) for r in BITS)
                    assert num*num <= mat[i][v]*mat[u][j]
                    assert F(num*num, mat[i][j]*mat[u][v]) <= reverse_square(mat, i, j, u, v)
                    # Deliberately omit one internal value to obtain a nonzero rank-one minorant.
                    assert raw[0]*left[u][0]*right[0][v] <= mat[i][v]*mat[u][j]
                    crosses += 1
                for a, b in ((3, 4), (5, 12), (8, 15)):
                    q = (F(a*a, a*a+b*b), F(b*b, a*a+b*b))
                    aff2 = F((a*roots[0]+b*roots[1])**2, mat[i][j]*(a*a+b*b))
                    # The signed rank-one projection can be strictly smaller.
                    signed = F((a*roots[0]-b*roots[1])**2, mat[i][j]*(a*a+b*b))
                    assert 0 <= signed <= aff2 <= 1
                    for ratio in (F(1, 3), F(3, 2), F(7)):
                        low = sum(k[v] for v in BITS if k[v] <= ratio*q[v])
                        assert low**2 <= ratio*aff2
                        predictors += 1
                    score[side, step, i, j] = aff2

        # Keep the full pair of endpoints. The exterior and the interior join different arms.
        F0 = {a: rng.randrange(1, 10) for a in cells}
        D0 = {a: rng.randrange(1, 10) for a in cells}
        raw = {(x, u, y): F0[x]*D0[y]*math.prod(
            M[t, 0][x[t]][u[t]]*M[t, 1][u[t]][y[t]] for t in BITS)
            for x, u, y in product(cells, repeat=3)}
        p = normalize(raw)
        joint = marginal(p, lambda z: (z[0], z[-1]))
        po, pi = marginal(joint, lambda z: z[0]), marginal(joint, lambda z: z[1])
        d = {(x, y): value/(po[x]*pi[y]) for (x, y), value in joint.items()}
        level = F(4, 3)
        good = {z: u for z, u in p.items() if d[z[0], z[2]] >= level}
        assert good
        gate2 = sum(v*d[x, j]*d[i, y]/d[x, y]/d[i, j]*w
                    for (x, y), v in joint.items() if d[x, y] >= level
                    for (i, j), w in joint.items() if d[i, j] >= level)
        for lo, hi in cells:
            # Independently sum both sides of EC38 with possibly different positions.
            def local(z, side):
                j = (lo, hi)[side]
                return side, j, z[j][side], z[j+1][side]

            def local_lam(z, w, side):
                h, j, x, y = local(z, side)
                _, _, u, v = local(w, side)
                return reverse_square(M[h, j], x, y, u, v)
            matrix = {z: [a*b for a in phi[local(z, 0)] for b in phi[local(z, 1)]]
                      for z in good}
            mean = [sum(good[z]*matrix[z][j] for z in good) for j in range(16)]
            norm = sum(x*x for x in mean)
            direct = sum(w*score[local(z, 0)]*score[local(z, 1)] for z, w in good.items())
            assert direct**2 <= norm
            check = ir2 = ir = F(0)
            for z, w in product(good, repeat=2):
                mass = good[z]*good[w]
                local2 = local_lam(z, w, 0)*local_lam(z, w, 1)
                dot = sum(a*b for a, b in zip(matrix[z], matrix[w]))
                assert dot >= 0 and dot**2 <= local2
                ir2 += mass*local2
                ir += mass*sqrt_up(local2)
                check += mass*dot
                gram_checks += 1
            assert norm == check and ir2 == gate2 and norm <= ir <= 1/level
            moments += 1
    # Two independent arms of the complete-graph heat approach the half exponent.
    for size in (3, 4, 8, 16, 64, 256):
        keep = F(size-1, size)
        diag = keep + (1-keep)/size
        two = keep**2+(1-keep**2)/size
        assert two == diag**2+(size-1)*((1-keep)/size)**2
        joint_ratio = (size*two)**2
        pred_ratio = size*diag**2/two
        assert size**2*keep**4 <= joint_ratio <= size**2
        assert size*keep**2 <= pred_ratio <= size
        assert keep**4 >= 1-4*(1-keep)
    print("Short-column posterior", crosses, "affinity and subkernel comparisons,",
          predictors, "prediction tails,", moments, "two-arm moments,", gram_checks, "Gram pairs")


def local_exchange():
    rng = Random(193047)
    count = grids = 0
    cells = tuple(product(BITS, repeat=2))
    for rep in range(12):
        # The exterior may couple the endpoints. It is integrated before taking a copy.
        def matrix():
            return [[rng.randint(1, 5)+(7 if i == j else 0) for j in BITS] for i in BITS]
        a, b, outside = matrix(), matrix(), matrix()
        m = matmul(a, b)
        law = normalize({((i, j), x): outside[j][i]*a[i][x]*b[x][j]
                         for (i, j), x in product(cells, BITS)})
        wlaw = marginal(law, lambda z: z[0])
        q = marginal(law, lambda z: z[1])
        d = {}
        for ((i, j), x), p in law.items():
            post = F(a[i][x]*b[x][j], m[i][j])
            assert post == p/wlaw[i, j]
            d[i, j, x] = post/q[x]
        for level in (F(1), F(5, 4), F(3, 2)):
            both = root = bad = F(0)
            for ((i, j), x), p in law.items():
                cross1 = cross2 = F(0)
                for ((h, k), y), r in law.items():
                    val = reverse_square(a, i, x, h, y)*reverse_square(b, x, j, y, k)
                    assert val == d[i, j, y]*d[h, k, x]/(d[i, j, x]*d[h, k, y])
                    cross1 += r*d[i, j, y]
                    cross2 += r*d[h, k, x]
                    if min(d[i, j, x], d[h, k, y]) >= level:
                        both += p*r
                        root += p*r*sqrt_up(val)
                        if val*level**2 > 4:
                            bad += p*r
                    count += 1
                assert cross1 == cross2 == 1
            assert root*level <= 1 and bad <= F(1, 2)
            assert both == sum(p for ((i, j), x), p in law.items() if d[i, j, x] >= level)**2
            grids += 1
    print("Local walls only", count, "mid-slice exchanges,", grids, "true-marginal thresholds")


def physics():
    a, b = [1/math.tanh(math.pi*s/32) for s in (1, 3)]
    ratio = 4*a*b/(a+b)**2
    assert 0 < ratio**3 < ratio < 1
    assert F(4, 3)**3 == F(64, 27)
    for u, v in combinations((F(1), F(4, 5), F(1, 4), F(1, 7)), 2):
        p, q = 3, 5
        assert ((p*u+q*v)*(p*u**3+q*v**3)-(p*u**2+q*v**2)**2 ==
                p*q*u*v*(u-v)**2 > 0)
    assert 2-40*F(1, 20) == 0 and 4*math.pi < 32
    for n in (512, 1024, 4096):
        x, y, z = [2*n*math.asinh(math.sin(math.pi/(n*r))) for r in (1, 16, 256)]
        assert 2*math.pi > x > y > z and x > 6.28 and z < 0.025
        assert 4*math.sin(math.pi/n)**2*math.log(n) < 0.001
    assert abs(8*math.sin(math.pi/4)**2-4) < 1e-12
    print("Physical controls", round(ratio, 8), round(ratio**3, 8), "longitudinal and UV scales")


def docs():
    md = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{EC(\d+)\}", md)
    assert tags == list(map(str, range(1, 51))), tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}"), expr
        stack = []
        for tag, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if tag == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    for path in re.findall(r"\]\(([^)]+)\)", md):
        assert (HERE / path).is_file(), path
    print("README", len(tags), "ordered equations, paired delimiters and local links")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    colored_bridges()
    density_checks()
    entropy_clip()
    proposals()
    seams()
    red_team()
    midpoint()
    local_exchange()
    physics()
    docs()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
