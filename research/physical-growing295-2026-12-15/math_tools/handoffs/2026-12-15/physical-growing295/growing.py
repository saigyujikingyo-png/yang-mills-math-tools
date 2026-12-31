"""Exact finite checks of G17, double summation by parts and G25–26. No Wilson draws."""
from fractions import Fraction as Q
from random import Random

rng = Random(295663)
one = (Q(1), Q(0), Q(0), Q(0))
zero = (Q(0),) * 4


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scale(x, a):
    return tuple(y * a for y in x)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def prod(values):
    acc = one
    for q in values:
        acc = mul(acc, q)
    return acc


def matrix_test():
    # Unit quaternions with exactly rational distances 10/13 or 6/5 to the identity.
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    pool = [(Q(119, 169),) + scale(ax, Q(120, 169)) for ax in axes]
    pool += [(Q(7, 25),) + scale(ax, Q(24, 25)) for ax in axes]
    chord = dict(zip(pool, [Q(10, 13)]*3 + [Q(6, 5)]*3))
    for x in pool:
        assert dot(x, x) == 1
        assert dot(sub(x, one), sub(x, one)) == chord[x] ** 2
    cases = wrong = 0
    for _ in range(48):
        x, y = rng.randrange(2, 7), rng.randrange(2, 7)
        w = [[Q(rng.randint(-9, 9), 17) for _ in range(y)]+[Q(0)]
             for _ in range(x)] + [[Q(0)]*(y+1)]
        f = [[rng.choice(pool) for _ in range(y)] for _ in range(x)]
        links = [[one for _ in range(y)]]
        for j in range(x):
            links.append([mul(f[j][t], links[j][t]) for t in range(y)])
        lhs = rhs = zero
        for j in range(x):
            for t in range(y):
                face = mul(links[j+1][t], conj(links[j][t]))
                assert face == f[j][t]
                ordered = [f[u][v] for v in range(t+1)
                           for u in reversed(range(j+1))]
                rect = prod(links[j+1][:t+1])
                assert prod(ordered) == rect
                wrong += int(prod(f[u][v] for v in range(t+1)
                                  for u in range(j+1)) != rect)
                linear = zero
                for value in ordered:
                    linear = add(linear, sub(value, one))
                delta = sub(sub(rect, one), linear)
                assert dot(delta, delta) <= sum(chord[z] for z in ordered)**4 / 4
                lhs = add(lhs, scale(sub(face, one), w[j][t]))
                dw = w[j][t] - w[j+1][t] - w[j][t+1] + w[j+1][t+1]
                rhs = add(rhs, scale(linear, dw))
                cases += 1
        assert lhs == rhs
    assert wrong > 0
    print("G17 prefixes", cases, "incorrect forward products", wrong,
          "exact double summations", 48)


def solve(matrix, vector):
    a = [row[:] + [b] for row, b in zip(matrix, vector)]
    for i in range(len(a)):
        pivot = a[i][i]
        assert pivot > 0
        a[i] = [q / pivot for q in a[i]]
        for j in range(len(a)):
            if j != i and a[j][i]:
                p = a[j][i]
                a[j] = [x-p*y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def operator(n, edges, dimension, r):
    size = n * dimension
    a = [[Q(i == j) for j in range(size)] for i in range(size)]
    for i, j, z in edges:
        for c in range(dimension):
            u, v = i*dimension+c, j*dimension+c
            a[u][u] += r*r
            a[v][v] += r*r
            for b in range(dimension):
                v = j*dimension+b
                entry = z[c][b] if dimension == 3 else 1
                a[u][v] -= r*r*entry
                a[v][u] -= r*r*entry
    return a


def resolvent_test():
    # Nine sites with independent signed cyclic rotations, positive determinant.
    n = 9
    axes = [(1, 0, 0), (Q(3, 5), Q(4, 5), 0), (Q(-2, 3), Q(2, 3), Q(1, 3))]
    alpha, gamma = Q(1, 20), Q(1, 8)
    for test in range(24):
        edges = []
        for i in range(n):
            for j in [i+1, i+3]:
                if j >= n or (j == i+1 and i % 3 == 2):
                    continue
                offset = rng.randrange(3)
                u, v = rng.choice([-1, 1]), rng.choice([-1, 1])
                z = [[int((t+offset) % 3 == s) * (u, v, u*v)[t]
                      for s in range(3)] for t in range(3)]
                edges.append((i, j, z))
        r = 2 ** (test % 4)
        scalar = operator(n, edges, 1, r)
        cov = operator(n, edges, 3, r)
        chi = [Q(rng.randrange(20), 20) for _ in range(n)]
        pchi = solve(scalar, chi)
        assert all(0 <= x <= 1 for x in pchi)
        lap_chi = sub([dot(row, chi) for row in scalar], chi)
        assert max(map(abs, sub(chi, pchi))) <= max(map(abs, lap_chi))
        direction = [rng.choice(axes) for _ in range(n)]
        magnitude = [Q(rng.randrange(30), 40) for _ in range(n)]
        z = [scale(t, m) for t, m in zip(direction, magnitude)]
        parts = []
        for mode in [0, 1]:
            mag = [min(m, alpha) if mode == 0 else
                   min(m, gamma) - min(m, alpha) for m in magnitude]
            a = [scale(t, m) for t, m in zip(direction, mag)]
            p = solve(scalar, mag)
            xx = solve(cov, [w for v in a for w in v])
            parts.append(xx)
            x = [xx[3*i:3*i+3] for i in range(n)]
            assert all(p[i] >= 0 and dot(x[i], x[i]) <= p[i]**2 for i in range(n))
            rest = [dot(sub(z[i], a[i]), sub(a[i], x[i])) for i in range(n)]
            if mode == 0:
                assert min(rest) >= 0
            else:
                assert dot(chi, rest) >= alpha*dot(sub(chi, pchi), mag)
        full = [scale(t, min(m, gamma)) for t, m in zip(direction, magnitude)]
        assert list(add(*parts)) == solve(cov, [w for v in full for w in v])
    # A nonconstant spatial mask can make the second pairing strictly negative.
    chi, z, a = [1, 0], [alpha, gamma], [Q(0), gamma-alpha]
    x = solve([[Q(2), Q(-1)], [Q(-1), Q(2)]], a)
    cross = dot(chi, [u*v for u, v in zip(sub(z, a), sub(a, x))])
    assert cross == -alpha * (gamma-alpha)/3
    print("G25–26 vector resolvents", 48, "negative masked cross", cross,
          "G33 linear sums", 24)


def scales():
    # Dyadic exponents check the two geometric sums in G13 and G15.
    for j in range(60):
        h = 4**j
        assert sum(2**i for i in range(j+1)) <= 2 * 2**j
        assert sum(4**i for i in range(j+1)) <= 2*h
        assert j+1 <= h
    for depth in range(33):
        # t = 16^depth and sqrt(t) = H. Bound the G32 sums by rational
        # geometric majorants, using exp(-3)<1/8 in G31.
        H = 4**depth
        lengths = [2**(depth-j) for j in range(depth+1)]
        small = [Q(1, H)]*depth + [Q(1)]
        assert sum(a*a*d for a, d in zip(lengths, small)) <= Q(7, 3)
        assert sum(Q(a, 2**depth) for a in lengths[:-1]) + 1 <= 3
        assert sum(Q(1, 4**j) for j in range(depth+1)) <= Q(4, 3)
    print("dyadic profiles", 60, "G32 majorants", 33)


def common_axis():
    for _ in range(128):
        u = [tuple(Q(rng.randrange(-11, 12), 19) for _ in range(3))
             for _ in range(5)]
        cut = [[Q(rng.randrange(25), 24) for _ in u] for _ in range(4)]
        df = [Q(rng.randint(-11, 11), 23) for _ in range(3)]
        df.append(-sum(df))
        ref = [sum(a*z[b] for a, z in zip(cut[0], u)) for b in range(3)]
        for b in range(3):
            assert sum(ref[b] * x for x in df) == 0
        for i in range(4):
            for b in range(3):
                actual = sum(cut[i][j]*u[j][b] for j in range(len(u))) * df[i]
                err = sum(abs(cut[i][j]-cut[0][j])*abs(u[j][b]) for j in range(len(u)))
                assert abs(actual - df[i]*ref[b]) <= err*abs(df[i])
    print("G33 common axes", 128)


def grouped_tests():
    # Simultaneous translated segments may overlap, including across the seam.
    n = 97
    starts = {i for j in [1, 22, 43, 64] for i in range(j, j+4)}
    for q in range(1, 79):
        counts = [0]*n
        for x in starts:
            for h in range(q):
                counts[(x+h) % n] += 1
        assert max(counts) <= q
        assert sum(counts) == q * len(starts)
    columns = [(t, i) for t in (0, 104, 208) for i in range(11)]
    rows = [(j, (t+s) % 312, i) for t, i in columns
            for j in range(7) for s in range(-11, 14)]
    assert len(set(rows)) == len(rows)
    print("G39 distinct normal rows", len(rows), "segment multiplicities", 78)


if __name__ == "__main__":
    matrix_test()
    resolvent_test()
    scales()
    common_axis()
    grouped_tests()
