"""Finite checks for the adaptive lower bound, using exact arithmetic."""

from fractions import Fraction as F
from itertools import product
from math import comb


def combinatorics():
    projections = positions = 0
    for p in range(1, 21):
        counts = [1] + [0] * (2 * p)
        for k in range(1, p + 1):
            for j in range(1, 2 * p + 1):
                counts[j] += counts[j - 1]
            assert sum(counts) == comb(2 * p + k, k) <= 2 ** (3 * p)
            projections += 1
    for k in range(1, 5):
        d = 3 * k
        radius = 24
        exact = [1] + [0] * radius
        for _ in range(d):
            exact = [exact[j] + 2 * sum(exact[:j]) for j in range(radius + 1)]
        for b in range(radius + 1):
            n = sum(exact[: b + 1])
            assert n == sum(2**j * comb(d, j) * comb(b, j) for j in range(min(b, d) + 1))
            assert n <= 2**d * comb(b + d, d)
            positions += 1
    print("端点表示次数表", projections, "相继位移表", positions)


def query_fibres():
    # The full side information is fixed in each outer iteration.
    leaves = 0
    for side in range(3):
        preimages = {}
        for values in product(range(3), repeat=7):
            unseen, path = list(range(7)), []
            state = side
            while unseen:
                i = unseen.pop(state % len(unseen))
                path.append((i, values[i]))
                state = 3 * state + i + values[i]
                if state % 4 == 0:
                    break
            preimages[tuple(path)] = preimages.get(tuple(path), 0) + 1
        for path, size in preimages.items():
            assert size == 3 ** (7 - len(path))
            leaves += 1
    # Reading a hidden value before choosing the only reported edge breaks this test.
    assert sum(x[6] == 0 and x[0] == 1 for x in product(range(3), repeat=7)) != 3**6
    print("自适应查询叶", leaves, "另查未报告信号的反例")


# Unit quaternions for SU(2), with the imaginary subspace as its Lie algebra.
ZERO = (F(0),) * 4
ONE = (F(1),) + ZERO[1:]
AXES = tuple(tuple(F(i == j) for i in range(4)) for j in (1, 2, 3))


def plus(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(a, q):
    return tuple(a * x for x in q)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def mul(a, b):
    t, x, y, z = a
    u, i, j, k = b
    return (t*u-x*i-y*j-z*k, t*i+x*u+y*k-z*j,
            t*j+y*u+z*i-x*k, t*k+z*u+x*j-y*i)


def rotate(u, v):
    return mul(mul(u, v), conj(u))


def group_point(j):
    x, y, z = (j % 5 - 1, (2 * j + 1) % 7 - 2, (3 * j + 1) % 4 - 2)
    s = x*x + y*y + z*z
    g = scale(F(1, 25 + s), (25 - s, 10*x, 10*y, 10*z))
    assert mul(g, conj(g)) == ONE
    return g


EDGES = ((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5))
VERTICES = range(6)
FIELDS = {name: [group_point(11 * j + i + 1) for i in range(n)]
          for j, (name, n) in enumerate((("X", 7), ("Y", 7), ("Z", 7), ("q", 6), ("p", 6)))}


def solve(matrix, target):
    rows = [r[:] + [a] for r, a in zip(matrix, target)]
    for i in range(len(rows)):
        pivot = rows[i][i]
        assert pivot > 0
        rows[i] = [x / pivot for x in rows[i]]
        for j in range(len(rows)):
            if i != j:
                rows[j] = [a - rows[j][i] * b for a, b in zip(rows[j], rows[i])]
    return [r[-1] for r in rows]


def speed(cluster):
    root = AXES[0]
    active = sorted({v for i in cluster for v in EDGES[i]} - {0})
    variables = [(x, a) for x in active for a in range(3)]

    def unpack(values):
        f = [ZERO] * 6
        f[0] = root
        for (x, a), t in zip(variables, values):
            f[x] = plus(f[x], scale(t, AXES[a]))
        return f

    def residual(f):
        out = [ZERO] * 6
        for i in cluster:
            x, y = EDGES[i]
            u = FIELDS["X"][i]
            r = max(x % 3, x // 3)
            # Positive rational weights suffice for the algebra of (R7).
            weight = 1 + F(3, (1 + r) ** 4)
            v = scale(weight, plus(f[x], scale(-1, rotate(u, f[y]))))
            out[x] = plus(out[x], v)
            out[y] = plus(out[y], scale(-1, rotate(conj(u), v)))
        return [out[x][a + 1] for x, a in variables]

    c = residual(unpack([F(0)] * len(variables)))
    columns = []
    for k in range(len(variables)):
        b = residual(unpack([F(i == k) for i in range(len(variables))]))
        columns.append([x-y for x, y in zip(b, c)])
    assert list(map(list, zip(*columns))) == columns
    f = unpack(solve(columns, [-x for x in c]))
    assert not any(residual(f))
    assert all(sum(t*t for t in v) <= 1 for v in f)
    return f


def jet(u, a=ZERO, b=ZERO):
    # d^r/dt^r exp(t a) u exp(-t b) for r=0,1,2.
    first = plus(mul(a, u), scale(-1, mul(u, b)))
    second = plus(mul(a, first), scale(-1, mul(first, b)))
    return u, first, second


def stabilizer_check():
    # With one independent cycle its rotation axis is fixed at the root.
    x = FIELDS["X"]
    g = [ONE] * 6
    tree = (0, 1, 4, 5, 6)
    for edge in tree:
        a, b = EDGES[edge]
        g[b] = mul(conj(x[edge]), g[a])
    a, b = EDGES[2]
    w = mul(mul(conj(g[a]), x[2]), g[b])
    axis = (F(0), *w[1:])
    assert axis != ZERO and rotate(w, axis) == axis
    f = [rotate(h, axis) for h in g]
    for edge in (*tree, 2):
        a, b = EDGES[edge]
        assert f[a] == rotate(x[edge], f[b])
    # The second independent cycle in this particular field loses that axis.
    a, b = EDGES[3]
    assert f[a] != rotate(x[3], f[b])
    print("单回路保留固定轴，第二回路破坏该轴的对照通过")


def inverse_jet(a):
    return tuple(conj(q) for q in a)


def compose(a, b):
    return (mul(a[0], b[0]), plus(mul(a[1], b[0]), mul(a[0], b[1])),
            plus(mul(a[2], b[0]), scale(2, mul(a[1], b[1])), mul(a[0], b[2])))


def force_checks(read, cluster, tree=False):
    f = speed(cluster)
    v = []
    for i, (x, y) in enumerate(EDGES):
        u = FIELDS["X"][i]
        v.append(plus(f[x], scale(-1, rotate(u, f[y]))) if i in read else ZERO)
    assert all(v[i] == ZERO for i in read - cluster)
    if tree:
        assert all(t == ZERO for t in v)
    else:
        assert any(t != ZERO for t in v)

    def action(kind):
        X = []
        for i, (x, y) in enumerate(EDGES):
            u = FIELDS["X"][i]
            if kind == "D":
                X.append(jet(u) if i in read else jet(u, f[x], f[y]))
            elif kind == "V":
                X.append(jet(u, v[i]))
            else:
                bracket = plus(mul(f[x], v[i]), scale(-1, mul(v[i], f[x])))
                X.append(jet(u, bracket))
        q = [jet(u, f[i]) if kind == "D" else jet(u) for i, u in enumerate(FIELDS["q"])]
        p = [jet(u, ZERO, f[i]) if kind == "D" else jet(u) for i, u in enumerate(FIELDS["p"])]
        inv = inverse_jet
        faces = [(X[0], X[5], inv(X[2]), inv(X[4])),
                 (X[1], X[6], inv(X[3]), inv(X[5]))]
        for i, (x, y) in enumerate(EDGES):
            faces.append((q[x], jet(FIELDS["Y"][i]), inv(q[y]), inv(X[i])))
            faces.append((p[x], X[i], inv(p[y]), inv(jet(FIELDS["Z"][i]))))
        d1 = d2 = F(0)
        for factors in faces:
            z = jet(ONE)
            for value in factors:
                z = compose(z, value)
            d1 -= z[1][0]
            d2 -= z[2][0]
        return d1, d2

    d1, d2 = action("D")
    v1, v2 = action("V")
    correction = action("bracket")[0]
    assert d1 == -v1
    assert d2 == v2 + correction
    return correction


if __name__ == "__main__":
    combinatorics()
    query_fibres()
    stabilizer_check()
    force_checks({0, 2, 4, 6}, {0, 2, 4}, tree=True)
    correction = force_checks({0, 2, 4, 5, 6}, {0, 2, 4, 5})
    assert correction != 0
    force_checks(set(range(7)), set(range(7)))
    print("SU(2) 三组有理数检验均通过，漏掉有序括号的二阶偏差", float(correction))
