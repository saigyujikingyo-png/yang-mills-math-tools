"""Finite checks for TU1-48. No chain and no output file."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = Random(181)
ONE = (1., 0., 0., 0.)
EPS = 7e-10


def docs():
    doc = (HERE / "README.md").read_text()
    assert list(map(int, re.findall(r"\\tag\{TU(\d+)\}", doc))) == list(range(1, 49))
    for a, b in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}"), (r"\begin{", r"\end{")]:
        assert doc.count(a) == doc.count(b), (a, b)
    for block in re.findall(r"\\\[(.*?)\\\]", doc, re.S):
        assert block.count("{") == block.count("}"), block
        assert re.findall(r"\\begin\{(\w+)\}", block) == re.findall(r"\\end\{(\w+)\}", block)
    links = set(re.findall(r"\]\(([^)]+)\)", doc))
    for link in links:
        assert (HERE / link).is_file(), link
    print(f"README    TU1-48, {len(links)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Missing read-only Mathlib cache in VerifiedCore")
    src = HERE / "Audit.lean"
    code = src.read_text()
    assert not re.search(r"\b(?:sorry|admit|unsafe|axiom|native_decide)\b", code)
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    claimed = set(re.findall(r"^theorem (\w+)", code, re.M))
    checked = dict(re.findall(r"'Tube181\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout))
    for item in re.findall(r"'Tube181\.(\w+)' does not depend on any axioms", result.stdout):
        checked[item] = ""
    assert len(claimed) == 83 and set(checked) == claimed, claimed ^ set(checked)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not s or set(s.split(", ")) <= allowed for s in checked.values())
    print(f"Lean      {release}, {len(checked)} theorems, warnings fatal, standard axioms only OK")


def shift(v, i, k=1):
    return v[:i] + (v[i]+k,) + v[i+1:]


def geom(n):
    sites = tuple(product(*(range(x+1) for x in n)))
    edges = [(v, i) for v in sites for i in range(4) if v[i] < n[i]]
    faces = {}
    for v in sites:
        for i, j in combinations(range(4), 2):
            if v[i] < n[i] and v[j] < n[j]:
                faces[v, i, j] = ((v, i), (shift(v, i), j), (shift(v, j), i), (v, j))
    return sites, edges, faces


def on_wall(e, n):
    v, i = e
    return any(v[j] in (0, n[j]) for j in range(3) if j != i)


def tree(e, n):
    v, i = e
    return (i == 0 and v[0] < n[0]-1 and 0 < v[3] < n[3]
            and not on_wall(e, n))


def pivots():
    count = nfree = 0
    for n in product(range(2, 6), range(2, 5), range(2, 5), range(2, 6)):
        sites, edges, faces = geom(n)
        known = {e for e in edges if on_wall(e, n) or tree(e, n)
                 or (e[1] < 3 and e[0][3] in (0, n[3]))}
        free = set(edges) - known
        assert sum(tree(e, n) for e in edges) == math.prod(x-1 for x in n)
        used = set()

        def order(e):
            v, i = e
            return (0, v[0]) if i in (1, 2) else (1, v[1]) if i == 0 else (2, v[0])

        for e in sorted(free, key=order):
            v, i = e
            f = (shift(v, 1, -1), 0, 1) if i == 0 else (shift(v, 0, -1), 0, i)
            assert f not in used and set(faces[f])-known == {e}, (n, e, f)
            known.add(e)
            used.add(f)
        assert known == set(edges)
        count += 1
        nfree += len(free)
    print(f"TU7-8     {count} open boxes, {nfree} distinct triangular pivots OK")


def periodic_cells():
    count = 0
    for size, cuts in [(8, [0, 2, 5, 8]), (10, [0, 3, 6, 10]), (12, [0, 2, 6, 8, 12])]:
        def tag(v, i):
            cell = []
            for j in range(3):
                if j != i and v[j] in cuts:
                    return None
                cell.append(next(k for k in range(len(cuts)-1)
                                 if cuts[k] <= v[j] < cuts[k+1]))
            return tuple(cell)

        for v in product(range(size), repeat=3):
            for i, j in combinations(range(4), 2):
                a = shift(v + (0,), i)
                b = shift(v + (0,), j)
                touched = {tag(v, i), tag(v, j), tag(tuple(t % size for t in a), j),
                           tag(tuple(t % size for t in b), i)}
                assert len(touched - {None}) <= 1
                count += 1
    print(f"TU3       {count} periodic plaquettes including wraparound OK")


def mul(x, y):
    a, b, c, d = x
    w, u, v, z = y
    return (a*w-b*u-c*v-d*z, a*u+b*w+c*z-d*v,
            a*v-b*z+c*w+d*u, a*z+b*v-c*u+d*w)


def inv(x):
    return x[0], -x[1], -x[2], -x[3]


def unit(x):
    s = math.sqrt(sum(z*z for z in x))
    return tuple(z/s for z in x)


def quat(scale=None):
    if scale is None:
        return unit(tuple(RNG.gauss(0, 1) for _ in range(4)))
    return unit((1.,) + tuple(RNG.uniform(-scale, scale) for _ in range(3)))


def power(x, u):
    t = math.atan2(math.hypot(*x[1:]), x[0])
    if t < 1e-13:
        return ONE
    return (math.cos(t*u),) + tuple(y*math.sin(t*u)/math.sin(t) for y in x[1:])


def curved(field, face):
    a, b, c, d = [field[e] for e in face]
    return math.dist(mul(a, b), mul(d, c))


def transform(field, gauge):
    return {(v, i): mul(mul(gauge[v], q), inv(gauge[shift(v, i)]))
            for (v, i), q in field.items()}


def axial(field, n, sites):
    gauge = {v: ONE for v in sites}
    for v in sites:
        if tree((v, 0), n):
            gauge[shift(v, 0)] = mul(gauge[v], field[v, 0])
    return gauge, transform(field, gauge)


def align(field, other, data, j, smooth):
    n, sites, edges, faces = data
    gp, p = axial(field, n, sites)
    gq, q = axial(other, n, sites)
    h = {}
    for y, z in product(range(n[1]+1), range(n[2]+1)):
        e = ((n[0]-1, y, z, j), 0)
        h[y, z] = mul(p[e], inv(q[e]))
    price = sum((curved(p, f)**2 + curved(q, f)**2)/2
                for (v, _, k), f in faces.items() if v[3] == j and k < 3
                and not all(on_wall(e, n) for e in f))
    for (y, z), hv in h.items():
        for a in (1, 2):
            if (y, z)[a-1] >= n[a]:
                continue
            v0 = (0, y, z, j)
            hw = h[shift(v0, a)[1:3]]
            row = [faces[shift(v0, 0, x), 0, a] for x in range(n[0])]
            bnd = sum(curved(fld, f) for f in row for fld in (p, q)
                      if not all(on_wall(e, n) for e in f))
            right = (shift(v0, 0, n[0]), a)
            assert math.dist(p[right], q[right]) < EPS
            for x in range(n[0]):
                e = (shift(v0, 0, x), a)
                assert math.dist(p[e], q[e]) <= bnd+EPS
                assert math.dist(hv, mul(mul(p[e], hw), inv(q[e]))) <= bnd+EPS
    if smooth:
        assert max(math.dist(x, ONE) for x in h.values()) < .5
    out = {}
    for v in sites:
        if v[3] == j:
            x, y, z, _ = v
            r = power(h[y, z], x/n[0]) if x < n[0] and smooth else ONE
            out[v] = mul(mul(inv(gp[v]), r), gq[v])
            if any(v[i] in (0, n[i]) for i in range(3)):
                assert math.dist(out[v], ONE) < EPS
    cost = sum(math.dist(field[v, i],
                         mul(mul(out[v], other[v, i]), inv(out[shift(v, i)])))**2
               for v, i in edges if v[3] == j and i < 3)
    assert cost <= 2000*max(n[:3])**(2 if smooth else 3)*price + EPS
    return out, cost


def exchange(field, other, data, j, smooth, reverse=False):
    n, sites, edges, faces = data
    pair = (other, field) if reverse else (field, other)
    rot, cost = align(*pair, data, j, smooth)
    first, second = {}, {}
    for e in edges:
        v, i = e
        p, q = field[e], other[e]
        if v[3] >= j:
            p, q = q, p
        elif v[3] == j-1 and i == 3:
            r = rot[shift(v, 3)]
            if reverse:
                r = inv(r)
            p, q = mul(p, r), mul(q, inv(r))
        if on_wall(e, n):
            assert math.dist(p, field[e]) + math.dist(q, other[e]) < EPS
        first[e], second[e] = p, q
    old = new = 0.
    for (v, _, k), face in faces.items():
        before = (curved(field, face)**2 + curved(other, face)**2)/2
        after = (curved(first, face)**2 + curved(second, face)**2)/2
        if k == 3 and v[3] == j-1:
            old += before
            new += after
        else:
            assert abs(before-after) < EPS
    if not reverse:
        assert new <= 2*old+2*cost+EPS
    return first, second


def gauge_tests():
    checked = pairs = 0
    for n in [(2, 2, 2, 2), (4, 3, 2, 4), (5, 5, 4, 3), (6, 2, 5, 3)]:
        sites, edges, faces = geom(n)
        data = n, sites, edges, faces
        for smooth in (False, True):
            scale = .002 if smooth else None
            p = {e: quat(scale) for e in edges}
            q = {e: p[e] if on_wall(e, n) else quat(scale) for e in edges}
            def gauge():
                return {v: ONE if any(v[i] in (0, n[i]) for i in range(3))
                        else quat() for v in sites}

            p = transform(p, gauge())
            q = transform(q, gauge())
            for j in range(1, n[3]):
                x, y = exchange(p, q, data, j, smooth)
                a, b = exchange(x, y, data, j, smooth, True)
                assert max(math.dist(a[e], p[e])+math.dist(b[e], q[e]) for e in edges) < EPS
                checked += len(faces)
                pairs += 1
    print(f"TU9-16    {pairs} SU(2) swaps, {checked} face comparisons, inverses OK")


def slit():
    count = 0
    for r, s, u in [(3, 5, 6), (5, 3, 4), (8, 8, 8)]:
        h = unit((1., 2., -.25, 3.))
        positive = {}
        for v in product(range(r+1), range(s), range(u)):
            for i in range(3):
                if i == 0 and v[0] == r:
                    continue
                positive[v, i] = h if i == 0 and v[0] == r//2 else ONE

        def nxt(v, i):
            w = shift(v, i)
            return w[0], w[1] % s, w[2] % u

        for v, i in positive:
            for k in range(i+1, 3):
                assert curved(positive, [(v, i), (nxt(v, i), k),
                                         (nxt(v, k), i), (v, k)]) < EPS
                count += 1
        for y, z in product(range(s), range(u)):
            w = ONE
            for x in range(r):
                w = mul(w, positive[(x, y, z), 0])
            assert math.dist(w, h) < EPS and math.dist(w, ONE) > 1.
    print(f"TU30      {count} exactly flat slit plaquettes, nontrivial path products OK")


def finite_wilson():
    """Independent center subgroup orbit sum on one two-step 2x2x2 tube."""
    n = (2, 2, 2, 2)
    _, edges, faces = geom(n)
    spatial = [[e for e in edges if e[1] < 3 and not on_wall(e, n) and e[0][3] == j]
               for j in range(3)]
    temporal = [e for e in edges if e[1] == 3 and not on_wall(e, n)]
    assert list(map(len, spatial)) == [6, 6, 6] and len(temporal) == 2
    spatial_faces = [f for (v, _, k), f in faces.items() if k < 3 and v[3] == 1
                     and not all(on_wall(e, n) for e in f)]
    time_faces = [[f for (v, _, k), f in faces.items() if k == 3 and v[3] == j
                   and not all(on_wall(e, n) for e in f)] for j in range(2)]
    assert len(spatial_faces) == 12 and list(map(len, time_faces)) == [6, 6]
    all_faces = spatial_faces + sum(time_faces, [])
    states = list(product([-1, 1], repeat=6))
    tests = 0
    for trial in range(4):
        wall = {e: (RNG.choice([-1, 1]) if trial else 1) for e in edges if on_wall(e, n)}
        caps = [[dict(zip(es, st)) for st in states] for es in spatial]

        def weight(q, fs):
            return 3**sum(math.prod(q[e] for e in f) == 1 for f in fs)

        v = np.array([weight(wall | u, spatial_faces) for u in caps[1]], dtype=np.int64)
        steps = []
        for j in range(2):
            steps.append(np.array([
                [sum(weight(wall | a | b | {temporal[j]: g}, time_faces[j]) for g in [-1, 1])
                 for b in caps[j+1]] for a in caps[j]], dtype=np.int64))
        z = (steps[0]*v[None, :]) @ steps[1]
        assert np.all(z > 0) and np.array_equal(z, z[::-1]) and np.array_equal(z, z[:, ::-1])
        for a, b in [(0, 0), (0, 1), (8, 22), (43, 53), (21, 10)]:
            tot = 0
            for mid in caps[1]:
                for ts in product([-1, 1], repeat=2):
                    q = wall | caps[0][a] | caps[2][b] | mid | dict(zip(temporal, ts))
                    tot += weight(q, all_faces)
            assert int(z[a, b]) == tot
            tests += 1
    print(f"TU3-16    {tests} integer center-group sums vs transfer contractions OK")


def dot(a, b):
    return [list(map(sum, zip(*[[x*y for y in v] for x, v in zip(row, b)]))) for row in a]


def delta(a):
    m, n = len(a), len(a[0])
    return max(F(a[i][k]*a[j][h], a[i][h]*a[j][k])
               for i, j in product(range(m), repeat=2)
               for k, h in product(range(n), repeat=2))


def positive():
    tests = 0
    for n in range(2, 10):
        for trial in range(20):
            def step():
                return [[RNG.randint(1, 31) for _ in range(3)] for _ in range(3)]

            mats = [step() for _ in range(n)]
            a = mats[0]
            for b in mats[1:]:
                a = dot(a, b)
            # Declare an arbitrary sparse subset good, including internal blocks.
            ids = sorted(RNG.sample(list(range(n)), RNG.randint(1, n)))
            h = max(delta(mats[i]) for i in ids)
            assert delta(a)-1 <= (h-1)*(1-F(1, h))**(len(ids)-1)
            l = [RNG.randint(1, 6) for _ in range(3)]
            r = [RNG.randint(1, 6) for _ in range(3)]
            j = [[l[x]*a[x][y]*r[y] for y in range(3)] for x in range(3)]
            assert delta(j) == delta(a)
            total = sum(map(sum, j))
            tv = sum(abs(F(j[x][y], total) - F(sum(j[x])*sum(c[y] for c in j), total**2))
                     for x, y in product(range(3), repeat=2))/2
            assert tv <= delta(a)-1
            tests += 1
    print(f"TU17-21   {tests} exact noncommuting products with arbitrary end weights OK")


def opened():
    # Symmetric stochastic full transfer with equal diagonal at every time.
    tests = 0
    for m, d, n, cut in product(range(2, 6), range(2, 7), [8, 12], [1, 2, 3, 4]):
        t = F(1, d)

        def powt(i, same):
            return F(1, m) + t**i*(int(same)-F(1, m))

        z = 1+(m-1)*t**n
        zb = m*powt(n-cut, True)
        tv = F(0)
        for a, b in product(range(m), repeat=2):
            x = powt(cut, a == b)
            mass = powt(n-cut, a == b)*x
            upper = powt(n-cut, True)*x
            assert upper >= mass
            tv += abs(mass/z - upper/zb)/2
        assert tv <= zb/z-1
        tests += 1
    print(f"TU22-24   {tests} exact closed and open comparisons OK")


def ballots():
    tests = 0
    for m in range(2, 8):
        for tr in range(6):
            if not tr:
                a = [[m*(m-1)**2 if i == j else m for j in range(m)] for i in range(m)]
            else:
                a = [[RNG.randint(1, 11) for _ in range(m)] for _ in range(m)]
                a = [[a[i][j]+a[j][i]+(m**3 if i == j else 0)
                      for j in range(m)] for i in range(m)]
            z = sum(map(sum, a))
            p = [F(sum(row), z) for row in a]
            miss = 1-F(sum(a[i][i] for i in range(m)), z)
            for root in [1, 2, m, (m-1)**2, m*m]:
                num = 0
                for i, j, k, l in product(range(m), repeat=4):
                    f = a[i][j]*a[k][l]
                    rev = a[i][l]*a[k][j]
                    if not tr and i == j and k == l and i != k:
                        assert f == (m-1)**4 * rev
                    num += f * int(f <= root**2 * rev)
                assert F(num, z*z) <= 2*miss + sum(x*x for x in p) + root*max(p)*miss
                tests += 1
    print(f"TU25-26   {tests} exact cutoffs, including the sharp family OK")


def traces():
    rng = np.random.default_rng(181)
    tests = 0
    for m in range(2, 13):
        for num in [1, 2, 3]:
            p = rng.uniform(.95, 1.05, size=m)
            p /= np.sum(p)
            main = np.zeros((num*m, num*m))
            for i in range(m):
                u, v = [rng.dirichlet(np.ones(num)) for _ in range(2)]
                ix = slice(num*i, num*(i+1))
                main[ix, ix] = p[i]*np.outer(u, v)
            # A positive distribution with equal ballot margins.
            eta = 1./(m+1)
            j = (1-eta)*main+eta*np.outer(main.sum(axis=1), main.sum(axis=0))
            b = np.sqrt(j)
            s = np.linalg.svd(b, compute_uv=False)
            hop = b@b.T
            purity = np.einsum("ij,kl,il,kj->", b, b, b, b)
            assert abs((s**4).sum()-purity) < EPS
            q, _ = np.linalg.qr(np.sqrt(main)[:, ::num])
            proj = q@q.T
            rhs = np.sum((hop-proj/m)**2) + 1/m - 2*(1-np.trace(proj@hop))/m
            assert abs(purity-rhs) < EPS
            assert abs(1/m - purity) <= 30/m**2
            miss = eta*(1 - (p*p).sum())
            for rank in range(m+1):
                u, sv, v = np.linalg.svd(j, full_matrices=False)
                appr = (u[:, :rank]*sv[:rank])@v[:rank]
                assert np.abs(j-appr).sum()+EPS >= 1-sum(sorted(p, reverse=True)[:rank])-2*miss
                tests += 1
    print(f"TU27-29   {tests} spectral tests, signed approximations and four-corner sums OK")


def split_check():
    # Coupled votes from independent copies given a vertical wall.
    tests = 0
    for m in (2, 3):
        for run in range(12):
            cells = range(m)
            score = [[[RNG.randint(1, 9) for _ in cells] for _ in cells] for _ in range(2)]
            for w, i in product(range(2), cells):
                score[w][i][i] *= 13
            z = sum(sum(map(sum, t)) for t in score)
            weight = [F(sum(map(sum, t)), z) for t in score]
            law = [[[F(x, z)/pw for x in row] for row in t] for t, pw in zip(score, weight)]
            p = [[sum(t[i][j] for i in cells) for j in cells] for t in law]
            miss = sum(weight[w]*(1-sum(law[w][i][i] for i in cells)) for w in range(2))
            col = sum(weight[w]*sum(x*x for x in p[w]) for w in range(2))
            prior = [sum(weight[w]*p[w][i] for w in range(2)) for i in cells]
            for k in [1, 2, 3]:
                tube = F(0)
                for w, t in enumerate(law):
                    for a, b, c, d in product(cells, repeat=4):
                        tube += weight[w]*max(0, t[a][b]*t[c][d]-k*t[a][d]*t[c][b])
                wall = sum(weight[i]*weight[j]*max(0, p[i][a]*p[j][b]-k*p[i][b]*p[j][a])
                           for i, j, a, b in product(range(2), range(2), cells, cells))
                assert wall >= col-k*max(prior)
                assert tube >= 1-col-(2+k)*miss
                tests += 1
    print(f"TU30      {tests} exact wall/strip tests with a common wall OK")



def gf2_rank(rows):
    basis = {}
    for z in rows:
        while z:
            i = z.bit_length()-1
            if i not in basis:
                basis[i] = z
                break
            z ^= basis[i]
    return len(basis)


def short_homology():
    tests = 0
    for length, cuts in [(4, {0, 2}), (5, {0, 2}), (6, {0, 2, 4})]:
        # Assemble actual three-cubes of the wall sheets and of the three thickened ribbons.
        for mode, want in [("one", 3), ("uncoupled", 6), ("joined", 3)]:
            verts, edges, faces = set(), set(), set()

            def move(v, axis):
                w = shift(v, axis)
                return tuple(t % length for t in w[:3]) + w[3:]

            def cube(v, axes):
                for bits in product([0, 1], repeat=3):
                    w = v
                    dirs = []
                    for i, bit in zip(axes, bits):
                        if bit:
                            w = move(w, i)
                        else:
                            dirs.append(i)
                    verts.add(w)
                    for i in dirs:
                        edges.add((w, i))
                    for i, j in combinations(sorted(dirs), 2):
                        faces.add((w, i, j))

            for v in product(range(length), repeat=3):
                for t in ([0, 3] if mode != "one" else [0]):
                    for i in range(3):
                        if v[i] in cuts:
                            cube(v+(t,), [a for a in range(4) if a != i])
                if mode == "joined":
                    for t in (1, 2):
                        for i in range(3):
                            if v[(i+1) % 3] == 0 and v[(i+2) % 3] == 0:
                                cube(v+(t,), [i, (i+2) % 3, 3])
            vv = {v: i for i, v in enumerate(sorted(verts))}
            ee = {e: i for i, e in enumerate(sorted(edges))}
            b1 = [(1 << vv[v]) ^ (1 << vv[move(v, i)]) for v, i in edges]
            b2 = [(1 << ee[v, i]) ^ (1 << ee[move(v, i), j]) ^
                  (1 << ee[move(v, j), i]) ^ (1 << ee[v, j]) for v, i, j in faces]
            rank1, rank2 = gf2_rank(b1), gf2_rank(b2)
            assert len(edges)-rank1-rank2 == want
            assert len(verts)-rank1 == (2 if mode == "uncoupled" else 1)
            tests += 1
    print(f"TU31      {tests} binary chain complexes, dimensions 3,6,3 OK")


def orbit_votes():
    checks = 0
    for m in (2, 3, 5, 13):
        for _ in range(64):
            # Arbitrary labels on each of equally weighted free central orbits.
            rows = [[RNG.randrange(m) for _ in range(8)] for _ in range(11)]
            guess = [row.copy() for row in rows]
            for _ in range(5):
                guess[RNG.randrange(len(rows))][RNG.randrange(8)] = RNG.randrange(m)
            sorted_rows = [tuple(sorted(row)) for row in rows]
            mp = max(sorted_rows.count(z) for z in sorted_rows)
            p = max(sum(row.count(i) for row in rows) for i in range(m))
            assert mp <= p
            base = sum(a != b for x, y in zip(rows, guess) for a, b in zip(x, y))
            for c in range(8):
                err = sum(sorted(row[i ^ c] for i in range(8)) != sorted(vote)
                          for row, vote in zip(rows, guess))
                assert err <= base
                checks += 1
    print(f"TU32-33   {checks} orbit reorderings, arbitrary label lists OK")


def haar_bound(z, steps):
    z = F(z)
    s = w = F(1)
    for j in range(1, steps+1):
        w = w*z*z/(4*j*(j+1))
        s += w
    r = z*z/(4*(steps+1)*(steps+2))
    assert 0 < r < 1
    return s, s + w*r/(1-r)


def analytic():
    lo, hi = haar_bound(6, 36)
    scale = 10**10
    a, b = (lo*lo*scale).__floor__(), (hi*hi*scale).__ceil__()
    assert b-a == 1
    print(f"TU34-35   beta=1 exact: {a}/{scale} < exp(Delta) < {b}/{scale}")
    tests = 0
    for z in [F(1), F(11, 10), F(3, 2), F(2), F(3), F(4), F(7), F(17)]:
        for i, j in product(range(41), repeat=2):
            u, v = F(i, 40), F(j, 40)
            if u*(1-v) <= z*z*v*(1-u):
                assert (1+u-v)**2 <= z*z*(1-u+v)**2
                assert u-v <= (z-1)/(z+1)
                tests += 1
        u, v = z/(1+z), 1/(1+z)
        assert u*(1-v) == z*z*v*(1-u) and u-v == (z-1)/(z+1)
    print(f"TU36      {tests} rational contraction tests incl. equality cases OK")



def bounded_likelihood():
    rng = np.random.default_rng(18137)
    tests = 0

    def stats(j):
        u, v = j.sum(axis=1), j.sum(axis=0)
        l = j / np.outer(u, v)
        p = j[:, :, None, None] * j[None, None, :, :]
        d = p / p.transpose(0, 3, 2, 1)
        return l, p, d

    def cut(j, d, k):
        return (j*np.maximum(0., 1-k/d)).sum()

    for m in (2, 3, 5, 7, 11):
        p = np.full(m, 1./m)
        p[:2] += np.array([.12, -.12])/m
        for rep in (1, 2):
            rows = np.kron(np.eye(m), np.ones((1, rep)) / rep)
            cols = np.roll(rows, rep, axis=1)
            x = rows.T @ np.diag(p) @ cols
            z = np.outer(p@rows, p@cols)
            j = (1-1./m)*x + z/m
            l, pair, d = stats(j)
            psi = (j*np.minimum(1., (l/m-1.)**2)).sum()
            assert psi <= 4./m
            for r in range(m+1):
                ids = np.argsort(-p)[:r]
                approx = rows[ids].T @ np.diag(p[ids]) @ cols[ids]
                loss = np.abs(j-approx).sum()
                assert abs(loss-(1.-sum(p[ids]))) <= 2./m + EPS
            for eta in (1e-6, 2e-4, .03):
                q = j*np.exp(rng.uniform(-eta, eta, j.shape))
                q /= q.sum()
                l2, pair2, d2 = stats(q)
                assert np.abs(np.log(l/l2)).max() <= 6*eta+EPS
                assert np.abs(np.log(d/d2)).max() <= 8*eta+EPS
                psi2 = (q*np.minimum(1., (l2/m-1.)**2)).sum()
                err = math.expm1(2*eta)
                assert abs(psi-psi2) <= err+24*eta+EPS
                for k in (0, 1, .8*m, 1.05*m, m*m, m**4, 10**10):
                    assert abs(cut(j, l, k)-max(0., 1-k/m)) <= 2*math.sqrt(psi)+EPS
                    assert abs(cut(j, l, k)-cut(q, l2, k)) <= err+6*eta+EPS
                    assert abs(cut(pair, d, k)-cut(pair2, d2, k)) <= 2*err+8*eta+EPS
                    tests += 1
    print(f"TU37-39   {tests} likelihood, rank truncation and log perturbation tests OK")



def commuting():
    n = (3, 3, 2, 5)
    sites, edges, faces = geom(n)
    data = n, sites, edges, faces
    tests = 0
    for smooth in (False, True):
        scale = .003 if smooth else None
        p = {e: quat(scale) for e in edges}
        q = {e: p[e] if on_wall(e, n) else quat(scale) for e in edges}
        def gauge():
            return {v: ONE if any(v[i] in (0, n[i]) for i in range(3))
                    else quat() for v in sites}

        p, q = transform(p, gauge()), transform(q, gauge())

        def act(fields):
            return math.fsum(curved(u, f)**2/2 for u in fields for f in faces.values())

        def apply(steps, start=(p, q)):
            u, v = start
            for j in steps:
                u, v = exchange(u, v, data, j, smooth)
            return u, v

        def same(x, y):
            return max(math.dist(a[e], b[e]) for a, b in zip(x, y) for e in edges) < EPS

        base = act((p, q))
        extra = {j: act(apply([j])) - base for j in range(1, n[3])}
        for bits in product((0, 1), repeat=n[3]-1):
            steps = [j for j, bit in enumerate(bits, 1) if bit]
            ans = apply(steps)
            assert same(ans, apply(reversed(steps)))
            assert same(apply(steps, ans), (p, q))
            assert abs(act(ans)-base-sum(extra[i] for i in steps)) <= EPS
            tests += 1
    print(f"TU42      {tests} non-Abelian commuting subsets, involutions and weights OK")


def parity():
    tests = 0
    for n in range(1, 8):
        for trial in range(10):
            rows = [[RNG.randrange(1, 10) for _ in (0, 1)] for _ in range(n)]
            wt = {x: math.prod(rows[j][bit] for j, bit in enumerate(x))
                  for x in product((0, 1), repeat=n)}
            even = sum(w for i, w in wt.items() if sum(i) % 2 == 0)
            odd = sum(w for i, w in wt.items() if sum(i) % 2)
            mass = F(0)
            for bits, w in wt.items():
                if sum(bits) % 2:
                    continue
                r = [F(row[1-bit], row[bit]) for row, bit in zip(rows, bits)]
                v = math.prod((1-x)/(1+x) for x in r)
                assert -1 < v < 1
                assert (1-v)/(1+v) == F(odd, even)
                mass += w*(1-v)/(1+v)
                tests += 1
            assert mass == odd
    print(f"TU43-44   {tests} exact parity orbit weights and crossed partitions OK")



def annulus():
    # The x,t plane of XL94. A nonconstant frame at corners, both cuts,
    # and the old time-slice strip. Directions tangent to y,z do not change height.
    l = 64
    a, b = 9*l//32, 11*l//32
    vs = list(product(range(-b, b+1), repeat=2))
    height = {v: max(map(abs, v)) for v in vs}
    bands = list(range(a+1, b))
    edges = [(v, i) for v in vs for i in (0, 1) if v[i] < b
             and min(height[v], height[shift(v, i)]) >= a]
    idx = set(edges)
    faces = []
    for v in vs:
        f = ((v, 0), (shift(v, 0), 1), (shift(v, 1), 0), (v, 1))
        if set(f) <= idx:
            rank = {height[v], height[shift(v, 0)], height[shift(v, 1)],
                    height[shift(shift(v, 1), 0)]}
            assert max(rank)-min(rank) <= 1
            faces.append((f, max(rank)))
    assert len(faces) == (2*b)**2-(2*a)**2
    incident = {v: [] for v in vs}
    for e in edges:
        v, i = e
        u = shift(v, i)
        if height[v] == height[u]:
            incident[v].append(e)
            incident[u].append(e)
    count = 0
    for fixed in (False, True):
        past = {e for e in edges if fixed and e[1] == 0 and abs(e[0][1]) == l//8}
        assert len(past) == 4*(b-a)*int(fixed)
        frozen = {v for v, i in past} | {shift(v, i) for v, i in past}
        x = {e: quat() for e in edges}
        y = {e: x[e] if e in past else quat() for e in edges}

        def step(p, q, j):
            rot = {}
            for v in vs:
                if height[v] == j:
                    assert len(incident[v]) == 2
                    e = incident[v][0]
                    rot[v] = ONE if v in frozen else mul(p[e], inv(q[e]))
            u, w = {}, {}
            for e in edges:
                v, i = e
                z = shift(v, i)
                c, d = p[e], q[e]
                if min(height[v], height[z]) >= j:
                    c, d = d, c
                elif height[v] == j-1 and height[z] == j:
                    c, d = mul(c, rot[z]), mul(d, inv(rot[z]))
                elif height[v] == j and height[z] == j-1:
                    c, d = mul(inv(rot[v]), c), mul(rot[v], d)
                u[e], w[e] = c, d
                if e in past:
                    assert math.dist(c, x[e]) + math.dist(d, x[e]) < EPS
            return u, w

        def run(seq, fields=(x, y)):
            for j in seq:
                fields = step(*fields, j)
            return fields

        def action(pair, j=None):
            return math.fsum(curved(p, f)**2/2 for p in pair for f, r in faces
                             if j is None or r == j)
        ds = {j: action(run([j]), j)-action((x, y), j) for j in bands}
        base = action((x, y))
        for bits in product((0, 1), repeat=len(bands)):
            seq = [j for j, flag in zip(bands, bits) if flag]
            p = run(seq)
            q = run(reversed(seq))
            back = run(seq, p)
            assert max(math.dist(u[e], v[e]) for u, v in zip(p, q) for e in edges) < EPS
            assert max(math.dist(u[e], v[e]) for u, v in zip(back, (x, y)) for e in edges) < EPS
            assert abs(action(p)-base-sum(ds[j] for j in seq)) < EPS
            count += 1
    print(f"TU45-46   {count} square annular exchanges on {len(faces)} planar faces OK")


def jensen():
    tests = 0
    for trial in range(32):
        w = [RNG.randrange(1, 9) for _ in range(9)]
        price = [[F(RNG.randint(1, 21), RNG.randint(1, 21)) for _ in range(3)] for _ in w]
        v = [math.prod((1-r)/(1+r) for r in row) for row in price]
        y = [(1-x)/(1+x) for x in v]
        mean = sum(a*b for a, b in zip(w, y))/sum(w)
        for k in (F(1), F(6, 5), F(2), F(5)):
            lo = max(0, 1-k*mean)
            up = sum(a*max(0, 1-k*b) for a, b in zip(w, y))/sum(w)
            mass = sum(F(a, sum(w)) for a, b in zip(w, v) if b > (k-1)/(k+1))
            assert lo <= up <= mass
            for row, point in zip(price, v):
                if k > 1 and point > (k-1)/(k+1):
                    assert min(max(z, 1/z) for z in row) > k
                    assert sum(z > 1 for z in row) % 2 == 0
                    assert sum(2/(1+max(z, 1/z)) for z in row) < math.log((k+1)/(k-1))
            tests += 1
    print(f"TU47-48   {tests} conditional Jensen and parity thresholds OK")


def controls():
    assert F(4, 3)**3 == F(64, 27)
    assert 2-40*F(1, 20) == 0
    x, y = (1/math.tanh(math.pi*i/32) for i in (1, 3))
    assert 0 < 4*x*y/(x+y)**2 < 1
    assert abs(8*math.sin(math.pi/4)**2-4) < EPS
    assert abs(2*10**7*math.asinh(math.sin(math.pi/10**7))-2*math.pi) < EPS
    print("Controls  compact U(1), three colors, Maxwell, formal two-loop zero, UV mode OK")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    docs()
    periodic_cells()
    pivots()
    gauge_tests()
    finite_wilson()
    positive()
    opened()
    ballots()
    traces()
    slit()
    split_check()
    short_homology()
    orbit_votes()
    analytic()
    bounded_likelihood()
    commuting()
    parity()
    annulus()
    jensen()
    controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

