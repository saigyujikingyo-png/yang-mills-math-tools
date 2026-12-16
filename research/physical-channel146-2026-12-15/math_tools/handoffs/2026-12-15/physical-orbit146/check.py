"""第 146 轮 OA 的有限核查。只用标准库，无外部数据，不读写文件。"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scale(t, x):
    return tuple(t * y for y in x)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def norm2(x):
    return dot(x, x)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b * f - c * e, c * d - a * f, a * e - b * d


def quat(v):
    n = norm2(v)
    ans = (F(1 - n, 1 + n),) + scale(F(2, 1 + n), v)
    assert norm2(ans) == 1
    return ans


def random_quat(rng):
    return quat(tuple(F(rng.randrange(-32, 33), 31) for _ in range(3)))


ONE = (1, 0, 0, 0)


def inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


def multiply(q, r):
    a, x, b, y = q[0], q[1:], r[0], r[1:]
    return (a * b - dot(x, y),) + tuple(
        a * yi + b * xi + zi for xi, yi, zi in zip(x, y, cross(x, y)))


def walk(*qs):
    a = ONE
    for q in qs:
        a = multiply(a, q)
    return a


def reflect(x, n):
    return sub(x, scale(2 * dot(n, x) / norm2(n), n))


def frames():
    rng = Random(14601)
    total = 0
    tested = 0
    degenerate = 0
    for count in (2, 3):
        for _ in range(24):
            qs = [random_quat(rng) for _ in range(count + 3)]
            ns = [q[1:] for q in qs]
            normals = [cross(ns[i], ns[j]) for i, j in combinations(range(3), 2)]
            # K211 uses (z,x+) and (z,x-). K4 uses all three pairs.
            distances = [q[0] ** 2 for q in qs]
            for i, j, k in combinations(range(len(ns)), 3):
                det2 = dot(ns[i], cross(ns[j], ns[k])) ** 2
                for p, q in combinations((i, j, k), 2):
                    distances.append(det2 / norm2(cross(ns[p], ns[q])))
            if min(distances) == 0:
                assert count == 3 and norm2(cross(normals[0], normals[1])) == 0
                assert dot(reflect(ns[3], normals[0]), reflect(ns[4], normals[1])) == dot(ns[3], ns[4])
                degenerate += 1
                continue
            for mask in range(1, 1 << count):
                choice = lambda i, z: reflect(z, normals[i]) if mask >> i & 1 else z
                for i, j in combinations(range(count), 2):
                    if not (mask >> i & 1 or mask >> j & 1):
                        continue
                    x, y = ns[3 + i], ns[3 + j]
                    w = sub(choice(i, choice(j, y)), y)
                    err = dot(choice(i, x), choice(j, y)) - dot(x, y)
                    assert dot(x, w) == err and err != 0
                    # Choose a common threshold small enough for the projection tests.
                    t = min(*distances, err ** 2 / norm2(w), F(1, 4))
                    assert norm2(w) >= 4 * t ** 2 and err ** 2 >= 4 * t ** 3
                    total += 1
                tested += 1
    # Flat fields on a three-torus with inequivalent Wilson lines.
    a = (0, 1, 0, 0)
    assert walk(a, ONE, inverse(a), ONE) == ONE
    assert walk(*(5 * [a]))[0] == 0 and walk(*(5 * [ONE]))[0] == 1
    assert degenerate == 1
    return tested, total, degenerate


def rank2(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def step(v, i, sign=1):
    return v[:i] + (v[i] + sign,) + v[i + 1:]


def edge(a, b):
    return (a, b) if a < b else (b, a)


def edges_of(face):
    return tuple(edge(v, w) for v, w in zip(face, face[1:] + face[:1]))


def square(v, a, b):
    return (v, step(v, a), step(step(v, a), b), step(v, b))


def skeleton(vertices):
    axes = range(len(next(iter(vertices))))
    links = {(x, step(x, a)) for x in vertices for a in axes if step(x, a) in vertices}
    faces = []
    for v in vertices:
        for a, b in combinations(axes, 2):
            f = square(v, a, b)
            if all(w in vertices for w in f[1:]):
                faces.append(edges_of(f))
    return vertices, links, faces


def graph_betti(vertices, links, faces, wall=None):
    wall_vertices = set() if wall is None else wall[0]
    wall_links = set() if wall is None else wall[1]
    assert wall_vertices <= vertices and wall_links <= links
    # One free vertex gauge is lost per component that never touches the wall.
    parent = {v: v for v in vertices}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    tree = set()
    for x, y in sorted(links):
        u, v = root(x), root(y)
        if u != v:
            parent[u] = v
            tree.add((x, y))
    components = len(vertices) - len(tree)
    touching = len({root(v) for v in wall_vertices})
    gradients = len(vertices) - len(wall_vertices) - components + touching
    index = {e: j for j, e in enumerate(sorted(links - wall_links))}
    rows = [sum(1 << index[e] for e in f if e in index) for f in faces]
    b1 = len(index) - rank2(rows) - gradients
    if wall is None:
        tree_rows = [1 << index[e] for e in tree]
        # After tree fixing, greedily choose chord signs completing the rank.
        if len(index) < 1000:
            chosen = []
            for e in sorted(links - tree):
                j = index[e]
                if rank2(rows + tree_rows + chosen + [1 << j]) > len(index) - b1 + len(chosen):
                    chosen.append(1 << j)
                if len(chosen) == b1:
                    break
            assert len(chosen) == b1 and rank2(rows + tree_rows + chosen) == len(index)
    return components, b1


def cells(i):
    sides = 2 * i - 1
    required = set(range(1, sides, 2))
    return set(c for c in product(range(sides), repeat=3) if required <= set(c))


def gridpoint_cells(c, w):
    return product(*(range(k*w, (k+1)*w+1) for k in c))


def geometry():
    out = []
    path_tests = 0
    for i in range(1, 5):
        n = 2 * i - 1
        cubes = cells(i)
        assert len(cubes) == (1, 19, 24, 6)[i - 1]
        at = defaultdict(list)
        for c in sorted(cubes):
            for v in gridpoint_cells(c, 1):
                at[v].append(c)
        for v, options in at.items():
            canonical = tuple(next((k for k in {p[j] for p in options} if k % 2), options[0][j])
                              for j in range(3))
            for c in options:
                current = list(c)
                for axis in range(3):
                    current[axis] = canonical[axis]
                    assert tuple(current) in options
                    path_tests += 1
        # Use two subdivisions per segment, so no vertex-induced spurious faces.
        area = {v for c in cubes for v in gridpoint_cells(c, 2)}
        wall = {v for v in area if any(x in (0, 2*n) for x in v)}
        h = skeleton(area)
        w = skeleton(wall) if wall else (set(), set(), [])
        hw = graph_betti(*h)
        jw = graph_betti(*w)
        relative_dim = graph_betti(*h, wall=w)[1]
        assert hw == [(1, 0), (1, 0), (1, 1), (6, 0)][i - 1]
        assert jw == [(1, 0), (1, 7), (12, 0), (0, 0)][i - 1]
        assert relative_dim == [0, 0, 12, 0][i - 1]
        out.append((len(cubes), hw, jw, relative_dim))
    # Vertex-induced squares are correct on a two-step shell of a side-six cell.
    shell = {v for v in product(range(7), repeat=4) if min(min(v), 6 - max(v)) <= 2}
    shell_complex = skeleton(shell)
    assert graph_betti(*shell_complex) == (1, 0)
    return out, path_tests, [len(t) for t in shell_complex]


def mixed_geometry(i, w):
    """Verify the actual cut. Spatial long arc, old bands and expanded walls are distinct."""
    n = 2 * i - 1
    cubes = cells(i)
    h = set()
    a = set()
    forest = set()
    regular = {}
    # Time runs from -2 to w+2 in the containing D. Only [0,w] is H.
    for c in sorted(cubes):
        lo = (0,) + tuple(k*w for k in c)
        for x in product(range(w + 1), repeat=4):
            v = tuple(s + t for s, t in zip(lo, x))
            h.add(v)
            if 0 in x or w in x:
                a.add(v)
        for normal in range(4):
            for direction in (-1, 1):
                if normal:
                    neighbour = step(c, normal - 1, direction)
                    if neighbour in cubes or not all(0 <= z < n for z in neighbour):
                        continue
                tangents = [j for j in range(4) if j != normal]
                first = tangents[0]
                pos = lo[normal] + (w if direction > 0 else 0)
                domains = [range(lo[j]+1, lo[j]+w) if j != normal else (pos,)
                           for j in range(4)]
                for x in product(*domains):
                    for j in tangents:
                        if x[j] + 1 == lo[j] + w:
                            continue
                        y = step(x, j)
                        e = (x, y)
                        if j == first:
                            forest.add(e)
                        p = frozenset((x, y, step(x, normal, direction), step(y, normal, direction)))
                        assert p not in regular
                        regular[p] = (e, j, first, lo[first]+1)
    side = lambda v: any(x in (0, n*w) for x in v[1:])
    jset = {v for v in h if side(v)}
    assert jset <= a and not any(x in jset or y in jset for x, y in forest)
    assert len({x for x, _ in forest}) == len(forest)
    assert len({y for _, y in forest}) == len(forest)
    # Complete all mixed faces by a step from a vertex of H to a vertex outside.
    faces = {}
    inside = lambda v: -2 <= v[0] <= w+2 and all(0 <= z <= n*w for z in v[1:])
    for v in a:
        for j in range(4):
            for dj in (-1, 1):
                u = step(v, j, dj)
                if u in h or not inside(u):
                    continue
                for b in range(4):
                    if j == b:
                        continue
                    for db in (-1, 1):
                        x = step(v, b, db)
                        y = step(u, b, db)
                        if inside(x) and inside(y):
                            p = (v, u, y, x)
                            faces[frozenset(p)] = p
    stats = Counter()
    for key, p in faces.items():
        e = edges_of(p)
        inner = [z for z in e if all(x in h for x in z)]
        m = [z for z in inner if not all(x in jset for x in z)]
        if not m:
            continue
        assert all((x in a and y in a) for x, y in m)
        assert all(x in a for x in p if x in h)
        stats['mixed'] += 1
        stats['multi'] += len(m) >= 2
        if key in regular:
            z, direction, forest_axis, start = regular[key]
            assert len(inner) == 1 and m == [z]
            if direction == forest_axis:
                assert z in forest
                stats['tree'] += 1
            elif z[0][forest_axis] != start:
                prev = tuple(step(v, forest_axis, -1) for v in z)
                assert all((x, y) in forest for x, y in zip(prev, z))
                stats['differences'] += 1
            else:
                stats['start'] += 1
        else:
            near = sum(any(x[j] % w in (0, 1, w-1) for x in p) for j in range(4))
            assert near >= 2
            stats['exception'] += 1
    assert len(regular) == stats['tree'] + stats['differences'] + stats['start']
    assert stats['mixed'] == len(regular) + stats['exception']
    return [stats[k] for k in ('mixed', 'multi', 'tree', 'differences', 'start', 'exception')]



def rooted_signs():
    """Tree lift from sampled coordinates. Gradient signs disappear, one chord detects a twist."""
    rng = Random(14602)
    links = [(j, j+1) for j in range(5)] + [(0, 5), (0, 2), (3, 5)]
    base = [random_quat(rng) for _ in links]
    anchors = [random_quat(rng) for _ in range(6)]
    gauge = [random_quat(rng) for _ in range(6)]
    pairs = [walk(anchors[u], q, inverse(anchors[v])) for (u, v), q in zip(links, base)]
    coords = [max(range(4), key=lambda i: abs(q[i])) for q in pairs]

    def rooted(quats):
        signs = [1]
        for q, k in zip(quats[:5], coords):
            signs.append(signs[-1] * (1 if q[k] > 0 else -1))
        return [scale(signs[u] * signs[v], q) for (u, v), q in zip(links, quats)]

    ref = rooted(pairs)
    changed = [walk(gauge[u], q, inverse(gauge[v])) for q, (u, v) in zip(base, links)]
    anchors_new = [scale((-1)**j, walk(p, inverse(g)))
                   for j, (p, g) in enumerate(zip(anchors, gauge))]
    for signs in product((-1, 1), repeat=6):
        temp = [scale(signs[u]*signs[v], walk(anchors_new[u], q, inverse(anchors_new[v])))
                for q, (u, v) in zip(changed, links)]
        assert rooted(temp) == ref
        temp[5] = scale(-1, temp[5])
        out = rooted(temp)
        assert out[5] == scale(-1, ref[5]) and out[:5] == ref[:5] and out[6:] == ref[6:]
    # Axial forest: one parallel pair measures an interior plaquette exactly.
    for _ in range(32):
        a, b, x, y, u, v = (random_quat(rng) for _ in range(6))
        xnew = walk(u, x, inverse(v))
        ynew = walk(u, a, y, inverse(b), inverse(v))
        assert norm2(sub(xnew, ynew)) == 2*(1-walk(a, y, inverse(b), inverse(x))[0])
    return 2**6, 32


def fixed_projection():
    """Use the same rational projection for two weighted ensembles and every edge."""
    rng = Random(14613)
    tree = [(0, 1), (0, 2), (1, 3), (2, 4), (2, 5)]
    chords = [(1, 2), (2, 3), (3, 5), (4, 5)]
    links = tree + chords
    # Include two exact ties for the first coordinate direction.
    fields = [[random_quat(rng) for _ in links] for _ in range(12)]
    fields[0][0] = (0, 1, 0, 0)
    fields[1][-1] = (0, 0, -1, 0)
    units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    directions = units + [random_quat(rng) for _ in range(24)]
    def signed(a, q):
        v = dot(a, q) or next(x for x in q if x)
        return 1 if v > 0 else -1
    for q in units:
        for a in units:
            assert signed(a, q) == -signed(a, scale(-1, q))
    margin = F(1, 10000)
    priors = [list(range(1, 13)), [1+k*k for k in range(12)]]
    def failures(a):
        counts = [sum(abs(dot(a, q)) <= margin for q in f) for f in fields]
        return sum(F(dot(p, counts), sum(p)) for p in priors)
    costs = [failures(a) for a in directions]
    direction = directions[costs.index(min(costs))]
    assert min(costs) == 0 < costs[0] and min(costs) <= sum(costs)/len(costs)
    perturb = quat([F(1, 10**6)]*3)
    for qs in fields:
        for q in qs:
            y = multiply(perturb, q)
            assert norm2(sub(q, y)) < margin**2
            assert signed(direction, q) == signed(direction, y)
    # Tree normalization must remove every vertex sign and retain all four chord bits.
    bits = [signed(direction, q) for q in fields[0]]
    def read(fs):
        point = {0: 1}
        for (u, v), b in zip(tree, fs):
            point[v] = point[u]*b
        return tuple(point[u]*point[v]*b for (u, v), b in zip(chords, fs[len(tree):]))
    reports = set()
    checks = 0
    for extra in product((-1, 1), repeat=4):
        raw = [a*b for a, b in zip(bits, (1,)*len(tree)+extra)]
        report = read(raw)
        reports.add(report)
        for point in product((-1, 1), repeat=6):
            assert read([point[u]*point[v]*b for (u, v), b in zip(links, raw)]) == report
            checks += 1
    assert len(reports) == 16
    return len(directions), len(fields)*len(links), len(reports), checks


def soft(z, delta):
    a = z // delta
    u = z / delta - a
    weights = {a * delta: 1 - u}
    if u:
        weights[(a + 1) * delta] = u
    assert sum(weights.values()) == 1 and sum(y*p for y, p in weights.items()) == z
    return weights


def round_vector(x, step_size, rng):
    vals = []
    for z in x:
        prob = soft(z, step_size)
        den = prod(q.denominator for q in prob.values())
        k = rng.randrange(den)
        for y, p in prob.items():
            k -= p * den
            if k < 0:
                vals.append(y)
                break
    return tuple(vals)


def plaquette_increments():
    """Check the real logarithms by exact rational arithmetic, including mixed corners."""
    rng = Random(14603)
    beta = 15
    base_step = F(1, 4)
    assert (1+beta)*base_step**2 == 1
    tests = 0
    for k in (1, 2, 3):
        for _ in range(8):
            q = [random_quat(rng) for _ in range(4)]
            x, y = q[:k], q[k:]
            phi = lambda a, b: beta*walk(*(a+b))[0]
            x0 = [round_vector(z, base_step, rng) for z in x]
            y0 = [round_vector(z, base_step, rng) for z in y]
            rem = lambda u, v: phi(u, v) - phi(u, y0) - phi(x0, v) + phi(x0, y0)
            assert rem(x0, y0) == 0
            rstar = rem(x, y)
            prev = None
            prevx, prevy = x0, y0
            for j in range(9):
                scale_j = base_step / 2**j
                xj = x0 if j == 0 else [round_vector(z, scale_j, rng) for z in x]
                yj = y0 if j == 0 else [round_vector(z, scale_j, rng) for z in y]
                if j:
                    for u, v in zip(prevx+prevy, xj+yj):
                        assert all(abs(a - b) <= 3*scale_j for a, b in zip(u, v))
                rj = rem(xj, yj)
                assert abs(rj-rstar) <= F(2048, 2**j)
                logb = rj - F(8192, 2**j)
                assert (prev is None or prev <= logb) and logb <= rstar
                for logterm in (logb,) if prev is None else (logb, prev):
                    assert phi(x, y)+logterm-rstar == logterm - phi(x0, y0)+phi(x, y0)+phi(x0, y)
                    tests += 1
                prev, prevx, prevy = logb, xj, yj
    return tests


def finite_positive_channel():
    """A directly summable two-level dyadic test of the decoder and the conditional bound."""
    values = [F(i, 4) for i in range(-2, 3)]
    kernel = {}
    laws = defaultdict(lambda: defaultdict(F))
    for x, y in product(values, repeat=2):
        row = defaultdict(F)
        for (x0, px), (y0, py) in product(soft(x, F(1, 2)).items(), soft(y, F(1, 2)).items()):
            # Here exp(phi) = 2^(16xy). At level one both values are exact.
            remainder = 16*(x-x0)*(y-y0)
            assert remainder.denominator == 1 and abs(remainder) <= 1
            early = F(1, 2) / (F(2)**int(remainder))
            row[0, x0, y0] += px*py*early
            row[1, x0, y0, x, y] += px*py*(1-early)
        assert sum(row.values()) == 1 and all(a >= 0 for a in row.values())
        kernel[x, y] = row
        for b in range(3):
            # Boundary b affects only y.
            mass = (x+2)**2 * (y+b+2)**2 * F(2)**int(16*x*y)
            for t, p in row.items():
                if p:
                    laws[b, t][x] += mass*p
    post = {}
    for (b, t), dic in laws.items():
        normal = sum(dic.values())
        probs = {x: v/normal for x, v in dic.items()}
        assert post.setdefault(t, probs) == probs
    assert len(laws) == 3*len(post)
    # V is correlated with b, and q_prev is an arbitrary probability vector given x.
    prob_v = (F(1, 3), F(2, 3))
    trial = {t: F(1, len(post)) for t in post}
    lhs = 0
    for v, pv in enumerate(prob_v):
        for b in range(3):
            pbv = F(1 + b + v, 6 + 3*v)
            zb = sum(sum(laws[b, t].values()) for t in post)
            for t in post:
                kt = sum(laws[b, t].values()) / zb
                for x, mass in laws[b, t].items():
                    qprev = F(1, 2) + (-1)**v * x / 2
                    lhs += pv*pbv*(mass/zb)*(qprev/pv)*(trial[t]/kt)
    assert lhs == 1
    return len(kernel), len(post), len(laws), str(lhs)


def raw_and_binned():
    # Four walls, two per bin. Conditional distributions have support holes.
    raw = [[F(n, 10) for n in row] for row in
           ((7, 3, 0), (5, 4, 1), (0, 3, 7), (1, 4, 5))]
    mu = [F(i, 10) for i in (1, 2, 3, 4)]
    by_bin = {}
    for q in (0, 1):
        subset = (2*q, 2*q+1)
        total = sum(mu[b] for b in subset)
        by_bin[q] = [sum(mu[b]*raw[b][s] for b in subset)/total for s in range(3)]
    g = [sum(mu[b]*raw[b][s] for b in range(4)) for s in range(3)]
    low = [[min(raw[b - b % 2][s], raw[b - b % 2 + 1][s]) for s in range(3)] for b in range(4)]
    for b in range(4):
        eps = F(1, 5)
        below = sum(raw[b][s] for s in range(3) if low[b][s] < (1-eps)*raw[b][s])
        assert eps*below <= 1-sum(low[b])
    scores = []
    for s in range(3):
        ans = sum(mu[b] * raw[b][s] / g[s] * max(1, by_bin[b//2][s]/g[s])
                  * g[s] / raw[b][s] for b in range(4) if raw[b][s])
        assert ans <= 2
        scores.append(str(ans))
    masses = {b: F(2 + 5*(b[0] == b[1]) + 7*(b[0] == b[2]) + b[1])
              for b in product(range(4), repeat=3)}
    seen = 0
    for r in range(1, 4):
        for selected in combinations(range(3), r):
            groups = defaultdict(list)
            for b in masses:
                groups[tuple(b[j] // 2 if j in selected else b[j] for j in range(3))].append(b)
            for group in groups.values():
                z = sum(masses[b] for b in group)
                for letters in product(range(3), repeat=r):
                    combine = lambda table, b: prod(table[b[j]][s] for j, s in zip(selected, letters))
                    true = sum(masses[b]*combine(raw, b) for b in group) / z
                    assert all(true >= combine(low, b) for b in group)
                    seen += 1
    # Fixed-seed comparison OA31. Two different deterministic maps.
    full = [[F(4, 5), F(1, 5), F(0)], [F(0), F(1, 5), F(4, 5)]]
    observed = 0
    for q in (0, 1):
        for f0, f1 in product(product(range(2), repeat=3), repeat=2):
            prob = [[sum(full[b][s] for s in range(3) if f[s] == 1)
                     for b in (0, 1)] for f in (f0, f1)]
            val = 0
            for t in (0, 1):
                part = [[v if t else 1-v for v in row] for row in prob]
                a = sum(row[q] for row in part) / 2
                b = sum(sum(row) for row in part) / 4
                if b:
                    val += sum(a*sum(row)/(4*b) for row in part if row[q])
            assert val <= 1
            observed += 1
    return scores, seen, observed


def matmul(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def trace_power(a, p):
    n = len(a)
    result = [[int(i == j) for i in range(n)] for j in range(n)]
    for _ in range(p):
        result = matmul(result, a)
    return sum(result[i][i] for i in range(n))


def spectral():
    chars = [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]
    projection = [[F(int(i//2 == j//2), 2) for j in range(4)] for i in range(4)]
    for d in (F(1, 2), F(1, 4), F(1, 8)):
        sv = [F(1), F(1, 2), d**3, d**3/2]
        a = [[sum(v*c[i]*c[j] for v, c in zip(sv, chars))/4
              for j in range(4)] for i in range(4)]
        assert min(map(min, a)) > 0 and all(sum(row) == 1 for row in a)
        h = matmul(matmul(projection, a), projection)
        for p in range(1, 10):
            gap = trace_power(matmul(a, a), p) - trace_power(matmul(h, h), p)
            assert gap == sum(v**(2*p) for v in sv[2:]) and 0 <= gap <= 8*p*d**3
    return 27


def precision():
    # Exponents for d = 2^-q. The local and spectral error powers must remain positive.
    for q in (3, 5, 8, 12, 32):
        d = F(1, 2**q)
        t, h, fine = d**8, d**64, d**112
        assert h < t**5 and h / t**4 == d**32 and fine / t**4 == d**80
        assert (fine / t**4 / h)**2 / d**5 == d**27
        assert (h / t**4 / t**2) == d**16
        assert 2**(7*q)*d**16 / d <= d**7
        assert (1/d)**8 * (t*t/d**5) == d**3
        assert (t**4 / d**9) == d**23 and d**23 / d**7 == d**16
        assert d**15 / d**8 / d**3 == d**4
        assert (d**72/h)**2 / d**5 == d**11
        assert d**16 / d == d**15
        b = 2**(32*q)
        assert (2 // h) % b == 0 and b*h == d**32
        assert (b*h)**2 / d**5 == d**59
        assert (b*h)**2 / d**7 == d**57
        assert d**-64 / b**4 <= d**8 and F(8*q+1, b) <= d**8
    return 5


def restricted_signs():
    """Restriction from C2 to the smaller J2, after fixing the tree, by cycle duality."""
    n = 16
    old = {0, 1, 2, 14, 15}
    thin = {0, 1, 15}
    new = {4, 5, 6, 7, 8}
    long_arc = set(range(n)) - {5, 6, 7}
    total = {v for v in product(range(n), repeat=3) if old & set(v) and new & set(v)}
    thin_wall = {v for v in total if set(v) <= long_arc and set(v) & thin}
    full_wall = {v for v in total if set(v) <= long_arc}

    def periodic_complex(vol):
        inc = lambda v, j: v[:j] + ((v[j]+1) % n,) + v[j+1:]
        elist = sorted(edge(v, inc(v, j)) for v in vol for j in range(3) if inc(v, j) in vol)
        faces = []
        for v in vol:
            for a, b in combinations(range(3), 2):
                p = (v, inc(v, a), inc(inc(v, a), b), inc(v, b))
                if all(u in vol for u in p):
                    faces.append(edges_of(p))
        return elist, faces

    links, faces = periodic_complex(total)
    index = {e: j for j, e in enumerate(links)}
    rows = [sum(1 << index[e] for e in f) for f in faces]
    r = rank2(rows)
    assert len(links)-r-len(total)+1 == 7
    out = []
    for wall in (thin_wall, full_wall):
        elist, flist = periodic_complex(wall)
        rr = rank2(sum(1 << index[e] for e in f) for f in flist)
        assert len(elist)-rr-len(wall)+1 == 7
        adj = defaultdict(list)
        for u, v in elist:
            adj[u].append(v)
            adj[v].append(u)
        stack = [min(wall)]
        path = {stack[0]: 0}
        while stack:
            v = stack.pop()
            for u in adj[v]:
                if u not in path:
                    path[u] = path[v] ^ (1 << index[edge(v, u)])
                    stack.append(u)
        assert len(path) == len(wall)
        cycles = [path[u] ^ path[v] ^ (1 << index[u, v]) for u, v in elist]
        # Evaluation of flat signs along all these cycles is their rank modulo C2 faces.
        assert rank2(rows + cycles) - r == 4
        selected = []
        for cycle in cycles:
            if cycle and rank2(rows + selected + [cycle]) > r + len(selected):
                selected.append(cycle)
            if len(selected) == 4:
                break
        assert len(selected) == 4
        # Every one of the 16 assignments to the four retained bits is admissible.
        for bits in product((0, 1), repeat=4):
            system = [f << 1 for f in rows] + [(a << 1) | b for a, b in zip(selected, bits)]
            assert rank2(system) == r+4
        out.append((len(wall), len(elist), len(selected), 2**len(selected)))
    return out


def branch_mixture():
    """A finite analogue of OA33 with both an incompatible coset and unequal priors."""
    priors = [F(i, 10) for i in (1, 2, 3, 4)]
    pushes = 0
    for shift in range(4):
        raw = [[F(1+(x ^ eta ^ shift), 10) for x in range(4)] for eta in range(4)]
        def read(eta, x):
            return eta >> 1, (x >> 1) ^ (eta & 1)
        g = defaultdict(F)
        for eta, x in product(range(4), repeat=2):
            g[read(eta, x)] += priors[eta]*raw[eta][x]
        for anchor, x in product(range(4), repeat=2):
            target = read(anchor, x)
            compatible = (anchor, anchor ^ 1)
            exact = raw[anchor][x] + raw[anchor][x ^ 1]
            denominator = sum(priors[eta]*raw[eta][x ^ (2*(anchor ^ eta)) ^ f]
                              for eta in compatible for f in (0, 1))
            assert denominator == g[target]
            assert F(exact, denominator) == F(
                sum(raw[anchor][z] for z in range(4) if read(anchor, z) == target),
                g[target])
            assert sum(g.values()) == 1
            pushes += 1
    return pushes


def solve_signs(equations):
    """Row reduction over F2. Missing pivots are fixed to zero."""
    rows = {}
    for row, target in equations:
        while row:
            bit = row.bit_length()-1
            if bit not in rows:
                rows[bit] = row, target
                break
            row ^= rows[bit][0]
            target ^= rows[bit][1]
        assert row or target == 0
    solution = 0
    for bit in sorted(rows):
        row, target = rows[bit]
        if (row & solution).bit_count() % 2 != target:
            solution |= 1 << bit
    assert all((solution & row).bit_count() % 2 == t for row, t in equations)
    return solution, len(rows)


def align_patches():
    """OA37–38 on adjacent 4-cells including corner-only and ridge-only intersections."""
    dims = (3, 2, 2, 2)
    rng = Random(14610)
    boxes = list(product(*(range(k) for k in dims)))
    vertices = {}
    signs = {}
    readings = {}
    links = {}
    owners = defaultdict(list)
    edge_owners = defaultdict(list)
    eps = F(1, 10**6)
    noise = [quat([j*eps, -eps, eps]) for j in range(-2, 3)]
    for box in boxes:
        shell = sorted(v for v in gridpoint_cells(box, 2) if any(u % 2 == 0 for u in v))
        vertices[box] = set(shell)
        local_sign = {v: rng.choice((-1, 1)) for v in shell}
        signs[box] = local_sign
        readings[box] = {}
        for v in shell:
            owners[v].append(box)
            for axis in range(4):
                w = step(v, axis)
                if w not in vertices[box]:
                    continue
                e = v, w
                edge_owners[e].append(box)
                if e not in links:
                    links[e] = random_quat(rng)
                readings[box][e] = scale(local_sign[v]*local_sign[w],
                                         multiply(rng.choice(noise), links[e]))
    transport = {}
    graph = {}
    single = 0
    for a, b in combinations(boxes, 2):
        common = vertices[a] & vertices[b]
        if not common:
            continue
        single += len(common) == 1
        graph[a, b] = len(graph)
        queue = [min(common)]
        r = {queue[0]: 1}
        while queue:
            v = queue.pop()
            for axis in range(4):
                for move in (1, -1):
                    w = step(v, axis, move)
                    if w not in common:
                        continue
                    e = edge(v, w)
                    scalar = dot(readings[a][e], readings[b][e])
                    assert abs(scalar) > F(99, 100)
                    value = r[v] * (1 if scalar > 0 else -1)
                    if w in r:
                        assert value == r[w]
                    else:
                        r[w] = value
                        queue.append(w)
        assert set(r) == common
        assert len({s*signs[a][v]*signs[b][v] for v, s in r.items()}) == 1
        transport[a, b] = r
    equations = []
    for a, b, c in combinations(boxes, 3):
        common = vertices[a] & vertices[b] & vertices[c]
        if not common:
            continue
        pairs = [(a, b), (b, c), (a, c)]
        alpha = {prod(transport[e][v] for e in pairs) for v in common}
        assert len(alpha) == 1
        equations.append((sum(1 << graph[e] for e in pairs), int(alpha.pop() < 0)))
    solution, rank = solve_signs(equations)
    assert rank == len(graph)-len(boxes)+1
    chosen = {v: rng.choice(options) for v, options in owners.items()}
    chart_signs = {}

    def factor(a, x):
        b = chosen[x]
        if a == b:
            return 1
        pair = edge(a, b)
        return transport[pair][x] * (-1 if (solution >> graph[pair]) & 1 else 1)

    for e, options in edge_owners.items():
        v, w = e
        owner = rng.choice(options)
        candidate = scale(factor(owner, v)*factor(owner, w), readings[owner][e])
        scalar = dot(candidate, links[e])
        assert abs(scalar) > F(99, 100)
        chan = 1 if scalar > 0 else -1
        assert norm2(sub(candidate, scale(chan, links[e]))) <= 24*eps**2
        chart_signs[e] = chan
    # The reconstructed signs must be a single point gauge on the whole union.
    index = {v: j for j, v in enumerate(owners)}
    eq = [((1 << index[v]) | (1 << index[w]), int(s < 0)) for (v, w), s in chart_signs.items()]
    _, grank = solve_signs(eq)
    assert grank == len(owners)-1
    # A punctured macro grid need not have this property.
    punctured = [b for b in product(range(3), repeat=2) if b != (1, 1)]
    join = [(a, b) for a, b in combinations(punctured, 2) if max(map(abs, sub(a, b))) == 1]
    indices = {e: j for j, e in enumerate(join)}
    cycles = [sum(1 << indices[e] for e in combinations(triple, 2))
              for triple in combinations(punctured, 3)
              if all(e in indices for e in combinations(triple, 2))]
    hole = len(join) - len(punctured)+1-rank2(cycles)
    assert hole == 1
    return len(boxes), len(graph), single, len(equations), rank, len(owners), len(links), hole


def fn_bins():
    """Non-tree edge rounding, nested bins, cover errors and local envelope after a branch."""
    rng = Random(14612)
    draws = 0
    for _ in range(100):
        q = random_quat(rng)
        delta = F(1, 32)   # FN width at beta=15
        levels = 7
        tiny = F(1, 1 << 32)
        u = multiply(quat([tiny, tiny, -tiny]), q)
        assert norm2(sub(q, u)) < 16*tiny**2
        fine = delta / 2**levels
        for x, y in zip(q, u):
            if min(x % fine, fine-x % fine) <= 4*tiny:
                continue
            for j in range(levels+1):
                h = delta/2**j
                assert (x // h) == (y // h) == ((x // fine) >> (levels-j))
            draws += 1
    # A signed amplitude of separable rank one for each of four candidates.
    # Squaring and mixing still permits a nonnegative envelope of mass four.
    width = 7
    cols = []
    env = [F(0) for _ in range(width)]
    for j in range(4):
        x = [(-1)**(i+j)*(1+((i-j) % width)) for i in range(width)]
        y = [(-1)**i*(i+j+1) for i in range(width)]
        z = norm2(x)
        env = [p + F(a*a, z) for p, a in zip(env, x)]
        cols.append([[a*a*b*b for b in y] for a in x])
    assert sum(env) == 4
    for right in range(width):
        vec = [sum(t[left][right] for t in cols) for left in range(width)]
        assert all(v <= p*sum(vec) for v, p in zip(vec, env))
    return draws, width**2


def raw_wall_lift():
    """OA32a–b on three correlated exteriors, all subsets, bins and private branches."""
    eps = F(1, 256)
    branches = (1, 1, 4)
    rows = {}
    small = {}
    # At one fixed wall, e = 2*q + hidden, x = (bin, branch, within-cell bit).
    for i, n in enumerate(branches):
        for e in range(4):
            q, hidden = divmod(e, 2)
            row = {(s, b, z): 1 + 2*b + (q+1)*(s+1)
                   + eps*((-1)**z + (-1)**(hidden+s))
                   for s, b, z in product(range(2), range(n), range(2))}
            mass = sum(row.values())
            rows[i, e] = {x: w/mass for x, w in row.items()}
            small[i, e] = {s: sum(w/mass for (t, b, z), w in row.items() if s == t)
                           for s in range(2)}
            assert all(2*n*w <= n*(1+eps)*small[i, e][x[0]]
                       for x, w in rows[i, e].items())
        for e, s in product(range(4), range(2)):
            assert small[i, e][s] <= (1+2*eps)*small[i, e ^ 1][s]

    exteriors = {e: 1+sum(e)+prod(1+v for v in e)+8*(e[0] == e[2])
                 for e in product(range(4), repeat=3)}
    contexts = atoms = 0
    for mask in range(1, 8):
        selected = [i for i in range(3) if mask >> i & 1]
        r = prod(branches[i] for i in selected)
        upper = r*((1+eps)*(1+2*eps))**len(selected)
        fibre = (2**len(selected))*r
        outside = defaultdict(dict)
        for e, w in exteriors.items():
            outside[tuple(e[i] for i in range(3) if i not in selected)][e] = w
        for group in outside.values():
            contexts += 1
            total = sum(group.values())
            p_raw = defaultdict(F)
            p_bin = defaultdict(F)
            p_joint = defaultdict(F)
            p_q = defaultdict(F)
            trial = {s: 1 + prod(1+v for v in s)
                     for s in product(range(2), repeat=len(selected))}
            z = sum(trial.values())
            trial = {s: F(w, z) for s, w in trial.items()}
            atoms_here = []
            for e, weight in group.items():
                q = tuple(e[i]//2 for i in selected)
                p_q[q] += F(weight, total)
                for x in product(*(rows[i, e[i]] for i in selected)):
                    s = tuple(v[0] for v in x)
                    k = prod(rows[i, e[i]][v] for i, v in zip(selected, x))
                    mass = F(weight, total)*k
                    p_raw[x] += mass
                    p_bin[s] += mass
                    p_joint[q, s] += mass
                    atoms_here.append((q, s, x, k, mass))
            assert sum(trial[tuple(v[0] for v in x)]/fibre for x in p_raw) == 1
            forward = backward = F(0)
            for q, s, x, k, mass in atoms_here:
                atoms += 1
                binned = p_joint[q, s]/p_q[q]
                # The first check uses a lifted trial, the two means use both true laws.
                assert k/(trial[s]/fibre) <= upper*binned/trial[s]
                ratio = (k/p_raw[x])/(binned/p_bin[s])
                forward += mass*ratio
                backward += mass/ratio
            assert backward == 1 and 1 <= forward <= upper
    return 7, contexts, atoms


def low_bits():
    """OA41–43. Test bounded-variation rounding, conditional ratios and a local packing."""
    # Test densities 1 + a*(2*x-1) + b*(6*x*x-6*x+1) on [0,1].
    def residues(a, b, count, width):
        assert abs(a)+abs(b) < 1 and count % width == 0
        def primitive(x):
            return x+a*(x**2-x)+b*(2*x**3-3*x**2+x)
        whole = [primitive(F(j, count)) for j in range(count+1)]
        p = [sum(whole[j+1]-whole[j] for j in range(y, count, width))
             for y in range(width)]
        variation = 2*abs(a)+3*abs(b)
        err = F(width, count)*variation
        assert sum(p) == 1 and all(abs(width*z-1) <= err for z in p)
        return p, err
    width = 8
    raw = defaultdict(F)
    fair = defaultdict(F)
    bounds = []
    checks = 0
    for h, prior in enumerate([F(1, 6), F(1, 3), F(1, 2)]):
        tests = [residues(F(h-i, 8), F(1+i, 16), 256, width) for i in range(3)]
        lower = prod(1-e for p, e in tests)
        upper = prod(1+e for p, e in tests)
        bounds.append((lower, upper))
        for y in product(range(width), repeat=3):
            probability = prod(p[r] for r, (p, error) in zip(y, tests))
            assert lower <= width**3 * probability <= upper
            # Data reduction depending both on the remaining edges h and the extracted bits.
            key = ((h+y[0]+2*y[1]) % 3, (y[0]*y[2]+h+y[1]) % 7)
            raw[key] += prior*probability
            fair[key] += prior / width**3
            checks += 1
    assert sum(raw.values()) == sum(fair.values()) == 1
    lower = min(x for x, y in bounds)
    upper = max(y for x, y in bounds)
    for (g, out), value in raw.items():
        assert lower <= value/fair[g, out] <= upper
        p = value/sum(v for (s, t), v in raw.items() if g == s)
        q = fair[g, out]/sum(v for (s, t), v in fair.items() if g == s)
        assert lower/upper <= p/q <= upper/lower
    # Reserve interior corners in two adjacent blocks, independently of the tests above.
    side = 48
    anchors = [tuple(v[j]+(shift if j == 0 else 0) for j in range(4))
               for shift in (0, side) for v in product(range(16, side-13, 4), repeat=4)]
    selected = {(v, step(v, 0)) for v in anchors}
    assert len(anchors) == len(selected)
    for v in anchors:
        for j in (1, 2, 3):
            for r in (-1, 1):
                a = step(v, j, r)
                assert (a, step(a, 0)) not in selected
        for u in (v, step(v, 0), step(v, 1), step(step(v, 1), 0)):
            assert all(min(x % side, side-(x % side)) > 10 for x in u)
    # A deliberately large sufficient constant, not a recommended block size.
    side = 2**24
    available = ((side-28)//4)**4
    demand = (4+24)*8*9*(2*side+1)**3
    assert available >= demand
    return checks, len(raw), len(anchors)


def local_codes():
    """Two rooted trees and a plaquette. Test all point signs and every integer reflection."""
    rng = Random(14614)
    square = [(0, 1), (1, 2), (2, 3), (3, 0)]
    root = (4, 5, 2, 3)
    links = square + [(4, 0), (5, 1)]
    steps = [F(1, 32*2**j) for j in range(8)]

    def gauge(xs):
        lifts = [xs[4], xs[5], ONE, ONE, ONE, ONE]
        gauged = [walk(lifts[u], q, inverse(lifts[v])) for (u, v), q in zip(links, xs)]
        assert gauged[4] == gauged[5] == ONE
        return gauged[:4]

    while True:
        xs = [random_quat(rng) for _ in links]
        local = gauge(xs)
        if all(z % steps[-1] for q in local for z in q):
            break
    checks = nonsymmetric = 0
    for signs in product((-1, 1), repeat=6):
        changed = gauge([scale(signs[u]*signs[v], q) for (u, v), q in zip(links, xs)])
        assert walk(*changed) == walk(*local)
        flips = [signs[root[u]]*signs[root[v]] for u, v in square]
        assert prod(flips) == 1
        for i, s in enumerate(flips):
            assert changed[i] == scale(s, local[i])
        for step_size in steps:
            left, right = [], []
            for q, q2, s in zip(local, changed, flips):
                a = tuple(z // step_size for z in q)
                b = tuple(z // step_size for z in q2)
                assert b == tuple(s*v-(1-s)//2 for v in a)
                for v, w in zip(a, b):
                    assert sorted((s*v, s*(v+1))) == [w, w+1]
                    checks += 1
                left.append(scale(step_size, a))
                right.append(scale(step_size, b))
            nonsymmetric += norm2(sub(ONE, walk(*left))) != norm2(sub(ONE, walk(*right)))
    assert nonsymmetric > 0
    # At an exact grid cut the reflection formula is not valid.
    zero = F(0)
    assert (-zero // steps[0]) != -1-(zero // steps[0])
    return 64, checks, nonsymmetric


if __name__ == "__main__":
    print("OA2–4  reflections, residuals, degenerate example", frames())
    print("OA5–7  cells and Betti numbers, joins, collar", geometry())
    print("OA22   mixed, multi, tree, differences, start, exception")
    for i in range(1, 5):
        print("room", i, mixed_geometry(i, 4))
    print("OA22   signed gauge changes, forest identities", rooted_signs())
    print("OA23–24  positive increment log identities", plaquette_increments())
    print("OA25–29  inputs, transcripts, posteriors, integral", finite_positive_channel())
    print("OA30a  small/full wall, V, E, restricted rank, assignments", restricted_signs())
    print("OA30a  projections, perturbed edges, reports, point gauge tests", fixed_projection())
    print("OA11–12,18,31  conditional integrals, subsets, seeds", raw_and_binned())
    print("OA20   spectral compressions", spectral())
    print("OA1    precision choices", precision())
    print("OA32a–b   position sets, exterior contexts and lifted atoms", raw_wall_lift())
    print("OA33   branch mixtures", branch_mixture())
    print("OA37–38   boxes, joins, point joins, triples, rank, vertices, links, hole", align_patches())
    print("OA39–40   nested rounding tests and absolute envelopes", fn_bins())
    print("OA41–43   residue products, conditional ratios, separated anchors", low_bits())
    print("OA44   point signs, reflected intervals, asymmetric left corners", local_codes())

