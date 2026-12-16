"""第 145 轮原格短环的独立有限复算。只用标准库，不读写外部数据。"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random


# Integer quaternion q represents q / sqrt(q dot q). Keep every denominator implicit.
def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    u, v, w = y
    return b*w-c*v, c*u-a*w, a*v-b*u


def scale(t, x):
    return tuple(t*a for a in x)


def conj(q):
    return q[0], -q[1], -q[2], -q[3]


def mul(p, q):
    a, b = p[0], q[0]
    x, y = p[1:], q[1:]
    return (a*b-dot(x, y), *(a*v+b*u+w for u, v, w in zip(x, y, cross(x, y))))


def walk(path, links):
    q = (1, 0, 0, 0)
    for v, w in zip(path, path[1:]):
        edge = links[v, w] if v < w else conj(links[w, v])
        q = mul(q, edge)
    return q


def reflect(x, a, b):
    normal = cross(a, b)
    size = dot(normal, normal)
    assert size > 0
    return tuple(size*u-2*dot(x, normal)*v for u, v in zip(x, normal)), size


def test_k4(f, directions):
    """Fix a triangle. Test all seven spurious three-vector reflections exactly."""
    a, b, c, d = directions
    roots = [f(a, b), f(a, c), f(b, c)]
    targets = [f(a, d), f(b, d), f(c, d)]
    alt = [reflect(x, roots[i], roots[j])
           for x, (i, j) in zip(targets, combinations(range(3), 2))]
    for mask in range(1, 8):
        trial = [alt[i] if mask >> i & 1 else (x, 1) for i, x in enumerate(targets)]
        assert any(dot(trial[i][0], trial[j][0]) !=
                   dot(targets[i], targets[j])*trial[i][1]*trial[j][1]
                   for i, j in combinations(range(3), 2))


def test_k211(f, pair, p, q):
    """Exclude both a nonidentity rotation and a reflection on z-perp."""
    z = f(p, q)
    x = [f(p, t) for t in pair]
    y = [f(q, t) for t in pair]
    for u in [x[0], y[0]]:
        for v in [x[1], y[1]]:
            assert dot(z, cross(u, v)) != 0
    angles = [(dot(z, z)*dot(u, v)-dot(z, u)*dot(z, v), dot(z, cross(u, v)))
              for u, v in zip(x, y)]
    (a, b), (c, d) = angles
    assert a*d != b*c


def components(vertices, edges):
    adj = defaultdict(list)
    for v, w in edges:
        adj[v].append(w)
        adj[w].append(v)
    todo = set(vertices)
    groups = []
    while todo:
        stack = [todo.pop()]
        piece = set(stack)
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v in todo:
                    todo.remove(v)
                    stack.append(v)
                    piece.add(v)
        groups.append(piece)
    return groups


def rank2(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def relative(complex_, frozen=None):
    """dim Z^1(K,A;F2) - rank d^0 on vertex signs equal to 0 on A."""
    vertices, edges, squares = complex_
    vs, es = frozen[:2] if frozen is not None else (set(), set())
    assert vs <= vertices and es <= edges
    pieces = components(vertices, edges)
    columns = {edge: j for j, edge in enumerate(sorted(edges - es))}
    rows = (sum(1 << columns[edge] for edge in face if edge in columns)
            for face in squares)
    gradients = len(vertices - vs)-sum(not (vs & block) for block in pieces)
    return len(pieces), len(columns)-rank2(rows)-gradients


def step(v, j, n=None):
    return v[:j]+((v[j]+1) % n if n else v[j]+1,)+v[j+1:]


def face_edges(face):
    return tuple(tuple(sorted(e)) for e in zip(face, face[1:]+face[:1]))


def rectangle(lengths, shell=False):
    """Test every edge, every 4-loop, every pair of adjacent plaquettes and every star."""
    d = len(lengths)
    dims = tuple(range(d))
    rng = Random(14500+sum(lengths)+17*d+shell)
    corners = set(product(*[(0, m) for m in lengths]))
    vertices = set(product(*(range(n+1) for n in lengths)))

    def on_boundary(v, active):
        return any(v[j] in (0, lengths[j]) for j in dims if j not in active)

    if shell:
        vertices = {v for v in vertices if on_boundary(v, ())}
    edges = {(v, step(v, i)) for v in vertices for i in dims
             if v[i] < lengths[i] and (not shell or on_boundary(v, (i,)))}
    squares = [(v, step(v, i), step(step(v, i), j), step(v, j))
               for v in sorted(vertices) for i, j in combinations(dims, 2)
               if v[i] < lengths[i] and v[j] < lengths[j]
               and (not shell or on_boundary(v, (i, j)))]
    complex_ = vertices, edges, [face_edges(f) for f in squares]
    assert relative(complex_) == (1, 0)
    links = {e: tuple(rng.randint(-10000, 10000) for _ in range(4)) for e in sorted(edges)}
    stars = defaultdict(dict)
    across = defaultdict(list)
    for face in squares:
        for j, v in enumerate(face):
            w, x, y = face[(j+1) % 4], face[(j+2) % 4], face[(j-1) % 4]
            q = walk([v, w, x, y, v], links)
            assert q[0] != 0
            stars[v][frozenset((w, y))] = q[1:]
            if v < w:
                across[v, w].append([w, x, y, v])
            if v < y:
                across[v, y].append([y, x, w, v])
    assert set(across) == edges
    six = 0
    strong = set()
    for e, tails in across.items():
        v, w = e
        g = links[e]
        if len(tails) >= 3:
            strong.add(e)
        for path in tails:
            qv = walk([v]+path, links)
            qw = walk(path+[w], links)
            assert mul(mul(g, qw), conj(g)) == scale(dot(g, g), qv)
        for a, b in combinations(tails, 2):
            p, q = walk([v]+a, links), walk([v]+b, links)
            ring = a+b[-2::-1]
            assert len(ring) == 7 and ring[0] == ring[-1]
            assert len(set(ring[:-1])) == 6
            assert dot(p, q) == dot(g, g)*walk(ring, links)[0]
            six += 1
    if d == 3:
        assert all(len(across[e]) >= 2 for e in edges)
        assert len(components(vertices-corners, strong)) == 1
        assert all(not set(e) & corners for e in strong)
        assert any(not set(f) & corners for f in squares)
        for v in corners:
            corner_faces = [f for f in squares if v in f]
            assert len(corner_faces) == 3
            for f in corner_faces:
                assert len(set(f) & corners) == 1
                j = f.index(v)
                a, b = f[j-1], f[(j+1) % 4]
                opposite = f[(j+2) % 4]
                partial = walk([a, v, b], links)
                rest = walk([b, opposite, a], links)
                p = walk([a, v, b, opposite, a], links)
                assert mul(p, conj(rest)) == scale(dot(rest, rest), partial)
    else:
        assert strong == edges
    tally = Counter()
    for v in vertices:
        data = stars[v]
        for a, b, c in combinations(data.values(), 3):
            assert dot(cross(a, b), c) != 0
        def vector(a, b):
            return data[frozenset((a, b))]
        outgoing = set().union(*data)
        axes = defaultdict(list)
        for w in sorted(outgoing):
            axes[next(i for i in dims if v[i] != w[i])].append(w)
        groups = list(axes.values())
        if shell and sum(v[j] in (0, lengths[j]) for j in dims) == 2:
            groups = [g for g in groups if len(g) == 2]+[
                [g[0] for g in groups if len(g) == 1]]
        assert len(groups) in (3, 4)
        assert set(data) == {frozenset((a, b)) for g, h in combinations(groups, 2)
                             for a in g for b in h}
        if len(groups) == 4:
            for directions in product(*groups):
                test_k4(vector, directions)
                tally["K4"] += 1
        else:
            for j, pair in enumerate(groups):
                if len(pair) == 2:
                    for p, q in product(*(g for i, g in enumerate(groups) if i != j)):
                        test_k211(vector, pair, p, q)
                        tally["K211"] += 1
    print("LX1–3", lengths, "边界" if shell else "全盒",
          "面", len(squares), "六步", six, "K4", tally["K4"], "K211", tally["K211"])


def macro(i, refine=False):
    """Keep all switch positions on the spatial circle. The time factor is an interval."""
    rad = [1, 6, 12, 18, 24]  # 16 times the physical lengths
    p, r = rad[i-1:i+1]
    centers = [0, 64, 128, 192]
    cuts = set(range(0, 256, 32))
    for j in range(i):
        for shift in [-r, r] + ([-p, p] if j < i-1 else []):
            cuts.add((centers[j]+shift) % 256)
    if refine:
        cuts.update(range(16, 256, 32))
    coords = sorted(cuts)
    n = len(coords)
    distances = [[min((a-s) % 256, (s-a) % 256) for s in centers] for a in coords]
    prev, cur, dom, side = set(), set(), set(), set()
    for v in product(range(n), repeat=3):
        d = [min(distances[x][j] for x in v) for j in range(i)]
        if all(x <= p for x in d[:-1]):
            prev.add(v)
        if max(d) <= r:
            cur.add(v)
        if d[-1] >= r:
            dom.add(v)
        if d[-1] == r:
            side.add(v)

    def make(vertices):
        edges, faces = set(), set()
        for v in vertices:
            for a in range(3):
                x = step(v, a, n)
                if x not in vertices:
                    continue
                edges.add(tuple(sorted((v, x))))
                for b in range(a+1, 3):
                    y, z = step(v, b, n), step(x, b, n)
                    if y in vertices and z in vertices:
                        faces.add(tuple(sorted(face_edges((v, x, z, y)))))
        return vertices, edges, faces

    P, C, D, S, H, W, J = (make(u) for u in
                            (prev, cur, dom, side, prev & dom, cur & dom, prev & cur & dom))
    for j in range(3):
        assert P[j]-C[j] == H[j]-J[j]
        assert P[j] <= H[j] | C[j]
        assert W[j] == C[j] & D[j] == C[j] & S[j]
        assert J[j] == H[j] & W[j] == H[j] & S[j]
    m, e = P[1]-C[1], S[1]-W[1]
    vertices_m = set().union(*(set(edge) for edge in m)) | (prev-cur)
    vertices_e = set().union(*(set(edge) for edge in e)) | (side-cur)
    assert vertices_m.isdisjoint(vertices_e)
    assert m and not m & S[1]
    for v, w in S[1]:
        assert any(a == b and distances[a][i-1] == r for a, b in zip(v, w))
    for f in S[2]:
        values = {v for edge in f for v in edge}
        assert any(len({v[k] for v in values}) == 1 and
                   distances[next(iter(values))[k]][i-1] == r for k in range(3))
    c = [(1, 3), (1, 3), (1, 7), (6, 0), (0, 0)]
    h = [(1, 0), (1, 0), (1, 1), (6, 0)]
    w = [(1, 0), (1, 7), (12, 0), (0, 0)]
    assert relative(P) == c[i-1] and relative(C) == c[i]
    assert relative(H) == h[i-1]
    assert relative(W) == relative(J) == w[i-1]
    raw = relative(H, J)[1]
    assert raw == (0, 0, 12, 0)[i-1]
    if i == 2:
        assert relative(C, W)[1] == 3
    if i == 3:
        cells = components(*C[:2])
        strips = components(*J[:2])
        assert [sum(bool(a & b) for b in strips) for a in cells] == [2]*6
        basis = [sum(1 << j for j, b in enumerate(strips) if a & b) for a in cells]
        assert rank2(basis+[(1 << 12)-1])-1 == 5
        assert raw-5 == 7
    print("LX4–6", "室", i, "轴点", n, "C,H,W", c[i], h[i-1], w[i-1],
          "H 对 J 相对维", raw)


def masks():
    # One intrinsic cycle and twelve ends modulo the common sign. Each of six
    # components of C3 allows a simultaneous sign on its two ends.
    count = Counter()
    for intrinsic, signs in product(range(2), range(1 << 11)):
        values = [0]+[(signs >> j) & 1 for j in range(11)]
        count[intrinsic, tuple(values[j] ^ values[j+1] for j in range(0, 12, 2))] += 1
    assert len(count) == 128 and set(count.values()) == {32}
    print("LX8–11", "第三室 4096 种相对号，合并后 128 种，每种 32 重")


def prob(seq):
    s = sum(seq)
    return [Fraction(x, s) for x in seq]


def likelihood():
    """Finite disintegration including holes in the support and nonproduct predictions."""
    rng = Random(20261216)
    passed = strict = 0
    for _ in range(16):
        nv, ny, nx, nb = 4, 3, 4, 8
        joint = prob([rng.randrange(1, 100) for _ in range(nv*ny)])
        k = [prob([0 if (x+y) % nx == 0 else rng.randrange(1, 100)
                   for x in range(nx)]) for y in range(ny)]
        py = [sum(joint[v*ny+y] for v in range(nv)) for y in range(ny)]
        pv = [sum(joint[v*ny:(v+1)*ny]) for v in range(nv)]
        g = [sum(py[y]*k[y][x] for y in range(ny)) for x in range(nx)]
        pred = prob([rng.randrange(1, 100) for _ in range(nx)])
        # For fixed C_i, draw V,Y; then X from K(.|Y), then a hidden branch.
        # There is no independence between the branch and V. The posterior
        # is taken on the reduced record (X, branch).
        branch = {(v, y, x): prob([rng.randrange(1, 100) for _ in range(nb)])
                  for v, y, x in product(range(nv), range(ny), range(nx))}
        post = {}
        for x, b in product(range(nx), range(nb)):
            post[x, b] = prob([sum(joint[v*ny+y]*k[y][x]*branch[v, y, x][b]
                                    for y in range(ny)) for v in range(nv)])
        total = Fraction(0)
        for v, y, x, b in product(range(nv), range(ny), range(nx), range(nb)):
            if k[y][x]:
                total += (joint[v*ny+y]*k[y][x]*branch[v, y, x][b]
                          * post[x, b][v]/pv[v]*pred[x]/k[y][x])
        upper = sum(pred[x]*max(post[x, b][v] for b in range(nb))
                    for x, v in product(range(nx), range(nv)))
        assert total <= upper <= nb
        # AR12, with two scored leaves and a third kept leaf. For numerical
        # clarity replace exp(R) by its upper bound max(1,K/G).
        for x in range(nx):
            cond = sum(py[y]*k[y][x]/g[x]*(g[x]/k[y][x])
                       for y in range(ny) if k[y][x])
            assert cond <= 1
            strict += int(cond < 1)
        triplets = list(product(range(nx), repeat=3))
        phi = prob([rng.randrange(1, 100) for _ in triplets])
        payment = Fraction(0)
        for xx, f in zip(triplets, phi):
            for yy in product(range(ny), repeat=3):
                pr = prod(py[y] for y in yy)
                den = prod(k[y][x] for y, x in zip(yy, xx))
                if den:
                    boost = prod(max(1, k[y][x]/g[x]) for y, x in zip(yy[:2], xx[:2]))
                    payment += pr*den*boost*f/den
        assert payment <= 4
        passed += 1
    assert strict > 0
    print("LX9–14", passed, "张有理表，负尾积分严格小于一", strict, "次")


def raw_lift():
    """A ratio check separate from the posterior bound, including singular trial mass."""
    rng = Random(145009)
    n = 0
    for size in [1, 8, 128, 4096]:
        # At fixed wall, model a loop table, a private orbit and a boundary.
        nx, ny = 3, 2
        py = prob([5, 17])
        rows = [prob([rng.randrange(1, 1000) for _ in range(size*nx)])
                for _ in range(ny)]
        table = [[sum(row[x*size:(x+1)*size]) for x in range(nx)] for row in rows]
        pred = prob([7, 9, 2, 5])  # the last atom lies outside the true support
        lift = [(pred[x]+pred[-1]/nx)/size for x in range(nx)]
        assert size*sum(lift) == 1
        for x in range(nx):
            # Conditional exponential moment from LX9.
            raw = [sum(py[y]*rows[y][x*size+j] for y in range(ny)) for j in range(size)]
            norm = sum(raw)
            moment = 0
            for y in range(ny):
                k = table[y][x]
                for j in range(size):
                    atom = rows[y][x*size+j]
                    moment += py[y]*atom/norm*(atom/raw[j])/(k/norm)
                    assert atom/lift[x] <= size*k/pred[x]
                    n += 1
            assert 1 <= moment <= size
            if size == 1:
                assert moment == 1
    print("LX9、9a", n, "处真实分支比与含奇异质量的预测提升")


def invariant_slices():
    """A simultaneous, not independent, translation and center action on two sheets."""
    rng = Random(145018)
    labels = range(4)
    group = list(product(range(3), range(8)))
    states = list(product(labels, group))
    weights = {(i, j, g): rng.randint(1, 90)
               for i, j, g in product(labels, labels, group)}

    def joint(a, b):
        i, (u, x) = a
        j, (v, y) = b
        return weights[i, j, ((v-u) % 3, x ^ y)]

    rows = {}
    for flip in (False, True):
        def weight(a, b):
            return joint(b, a) if flip else joint(a, b)
        for i in labels:
            coarse = prob([sum(weight((i, a), (j, b)) for a in group for b in group)
                           for j in labels])
            for h in group:
                actual = prob([sum(weight((i, h), (j, b)) for b in group) for j in labels])
                assert actual == coarse
            rows[flip, i] = coarse
    for i in labels:
        two_steps = [sum(rows[False, i][j]*rows[True, j][k] for j in labels)
                     for k in labels]
        for h in group:
            alpha = prob([joint((i, h), b) for b in states])
            assert two_steps == [sum(a*rows[True, j][k] for a, (j, _) in zip(alpha, states))
                                 for k in labels]
    print("LX18", len(states), "个状态，正反条件期望与往返在共同平移及八个号下相合")


def main():
    for lengths, shell in [((2, 3, 4), False), ((2, 2, 2, 2), False),
                           ((2, 3, 3, 4), True), ((3, 3, 3, 3), False)]:
        rectangle(lengths, shell)
    for i in range(1, 5):
        macro(i)
    macro(3, True)
    masks()
    raw_lift()
    likelihood()
    invariant_slices()
    print("通过。数值检查不替代一般证明。")


if __name__ == "__main__":
    main()
