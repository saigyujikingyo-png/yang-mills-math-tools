"""Exact finite checks of the real three-colour Wilson box. Standard library only.

The direct Hessian differentiates the four original quaternion links, including
the two oriented inverses. None of its entries use the split into scalar,
first-order spin and contact terms.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import sys

ZERO = (0, 0, 0)
ONE = (1, 0, 0)
QONE = (1, 0, 0, 0)
QZERO = (0, 0, 0, 0)
K = (0, 0, 0, 1)
UNITS = tuple(tuple(int(j == i) for j in range(4)) for i in (1, 2, 3))
J = ((0, -2, 0), (2, 0, 0), (0, 0, 0))


def qmul(a, b):
    u, x, y, z = a
    v, r, s, t = b
    return (u*v-x*r-y*s-z*t, u*r+x*v+y*t-z*s,
            u*s+y*v+z*r-x*t, u*t+z*v+x*s-y*r)


def plus(*values):
    return tuple(map(sum, zip(*values)))


def scale(v, a):
    return tuple(t*a for t in v)


def qjetmul(a, b):
    # Unscaled derivatives at b_field = 0.
    return (qmul(a[0], b[0]),
            plus(qmul(a[1], b[0]), qmul(a[0], b[1])),
            plus(qmul(a[2], b[0]), scale(qmul(a[1], b[1]), 2),
                 qmul(a[0], b[2])))


def expjet(p):
    return QONE, scale(K, p), scale(QONE, -p*p)


def unitjet(i, sign):
    return scale(UNITS[i], sign), QZERO, QZERO


@lru_cache(None)
def plaquette(phases, row=-1, col=-1):
    # Distinct links receive independent left velocities. On an inverse
    # link the generator acts from the right with a minus sign.
    out = (QONE, QZERO, QZERO)
    for h, p in enumerate(phases):
        sign = 1 if h < 2 else -1
        if sign == -1:
            out = qjetmul(out, expjet(-p))
        for mark in (row, col):
            if mark // 3 == h:
                out = qjetmul(out, unitjet(mark % 3, sign))
        if sign == 1:
            out = qjetmul(out, expjet(p))
    return tuple(q[0] for q in out)


def jmul(a, b):
    return (a[0]*b[0], a[0]*b[1]+a[1]*b[0],
            a[0]*b[2]+2*a[1]*b[1]+a[2]*b[0])


@lru_cache(None)
def rotation(p):
    # Apply B X B^{-1} directly to each colour.
    cols = [qjetmul(qjetmul(expjet(p), unitjet(i, 1)), expjet(-p))
            for i in range(3)]
    return tuple(tuple(tuple(x[j+1] for x in col) for col in cols)
                 for j in range(3))


def add(m, i, j, v):
    value = plus(m.get((i, j), ZERO), v)
    if value == ZERO:
        m.pop((i, j), None)
    else:
        m[i, j] = value


def block(m, i, j, table, sign=1, symmetric=False):
    for a, b in product(range(3), repeat=2):
        val = scale(table[a][b], sign)
        if val != ZERO:
            add(m, 3*i+a, 3*j+b, val)
            if symmetric:
                add(m, 3*j+b, 3*i+a, val)


def rows(m):
    result = defaultdict(list)
    for (i, j), x in m.items():
        result[i].append((j, x))
    return result


def jproduct(a, b):
    r, out = rows(b), {}
    for (i, k), v in a.items():
        for j, w in r[k]:
            add(out, i, j, jmul(v, w))
    return out


def component(m, order):
    return {ij: x[order] for ij, x in m.items() if x[order]}


def matmul(a, b):
    r, out = rows(b), defaultdict(int)
    for (i, k), v in a.items():
        for j, w in r[k]:
            out[i, j] += v*w
    return dict(out)


def tr(a, b):
    return sum((v*b.get((j, i), 0) for (i, j), v in a.items()), F(0))


def invert_scalar(m, indices):
    # Reuse the same scalar inverse for all three colours.
    n = len(indices)
    a = [[F(m.get((3*i, 3*j), 0)) for j in indices] +
         [F(i == j) for j in indices] for i in indices]
    for k in range(n):
        pivot = a[k][k]
        assert pivot > 0
        a[k] = [v/pivot for v in a[k]]
        for i in range(n):
            if i != k and a[i][k]:
                mult = a[i][k]
                a[i] = [u-mult*v for u, v in zip(a[i], a[k])]
    return {(3*i+c, 3*j+c): a[p][n+q]
            for p, i in enumerate(indices) for q, j in enumerate(indices)
            for c in range(3)}


def inverse(m, blocks):
    m0 = component(m, 0)
    inv = {}
    for indices in blocks:
        inv.update(invert_scalar(m0, indices))
    size = 3 * sum(map(len, blocks))
    assert {k: v for k, v in matmul(m0, inv).items() if v} == {
        (i, i): 1 for i in range(size)}
    return inv


def shift(x, i, step=1):
    return tuple(v + (j == i)*step for j, v in enumerate(x))


def phase(x, i):
    return x[0] if i == 1 else 0


def geometry(n):
    """Check the relative two-form identities away from commuting links."""
    def inverse_unit(q):
        return (q[0], -q[1], -q[2], -q[3])

    def conjugate(u, q):
        return qmul(qmul(u, q), inverse_unit(u))

    def sub(q, r):
        return plus(q, scale(r, -1))

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    def norm2(q):
        return dot(q, q)

    def domain(*axes):
        return product(*(range(n) if i in axes else range(1, n)
                         for i in range(4)))

    edges = {}
    for i in range(4):
        for x in domain(i):
            number = 17*i + sum((j+1)*a for j, a in enumerate(x))
            edges[x, i] = plus(scale(QONE, F(24, 25)),
                               scale(UNITS[number % 3], F((-1)**number*7, 25)))

    def link(x, i):
        return edges.get((x, i), QONE)

    def path(x, i, j, k):
        return qmul(link(x, i), qmul(link(shift(x, i), j),
                                    link(shift(shift(x, i), j), k)))

    @lru_cache(None)
    def plaquette_value(x, i, j):
        u = qmul(link(x, i), link(shift(x, i), j))
        v = qmul(link(x, j), link(shift(x, j), i))
        return qmul(u, inverse_unit(v))

    def field(x, i, j):
        return (0,) + plaquette_value(x, i, j)[1:]

    def diff(x, i, j, k):
        return sub(conjugate(link(x, i), field(shift(x, i), j, k)),
                   field(x, j, k))

    direct = defaultdict(int)
    energy = 0
    for i, j in combinations(range(4), 2):
        for x in domain(i, j):
            oriented = [(x, i), (shift(x, i), j), (shift(x, j), i), (x, j)]
            for r, edge in enumerate(oriented):
                if edge not in edges:
                    continue
                for a, gen in enumerate(UNITS):
                    value = QONE
                    for t, e in enumerate(oriented):
                        u = link(*e)
                        if r == t:
                            u = qmul(gen, u)
                        value = qmul(value, u if t < 2 else inverse_unit(u))
                    direct[edge, a] -= value[0]
        for k in range(4):
            for x in domain(i, j, k):
                if k in (i, j) and x[k] == n-1:
                    continue
                energy += norm2(diff(x, k, i, j))

    delta2 = 0
    for x, k in edges:
        delta = QZERO
        for i in range(4):
            if i == k:
                continue
            y = shift(x, i, -1)
            delta = plus(delta, sub(conjugate(inverse_unit(link(y, i)),
                                               field(y, i, k)), field(x, i, k)))
        assert delta[1:] == tuple(direct[(x, k), a] for a in range(3))
        delta2 += norm2(delta)

    curl2 = 0
    for a, b, c in combinations(range(4), 3):
        for x in domain(a, b, c):
            identity, curl = QZERO, QZERO
            for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
                upper = sub(plaquette_value(shift(x, i), j, k), QONE)
                lower = sub(plaquette_value(x, j, k), QONE)
                identity = plus(identity, sub(
                    qmul(conjugate(link(x, i), upper), path(x, i, k, j)),
                    qmul(lower, path(x, k, j, i))))
                curl = plus(curl, diff(x, i, j, k))
            assert identity == QZERO
            curl2 += norm2(curl)

    cross = 0
    for k in range(4):
        for i, j in combinations([v for v in range(4) if v != k], 2):
            for x in domain(j, k):
                y = shift(x, i, -1)
                z = shift(y, j)
                first = qmul(link(x, j), inverse_unit(link(z, i)))
                second = qmul(inverse_unit(link(y, i)), link(y, j))
                h = field(z, i, k)
                cross += 2*dot(field(x, j, k),
                               sub(conjugate(first, h), conjugate(second, h)))
    assert curl2 + delta2 == energy + cross
    assert curl2 and delta2 and cross
    return curl2, cross


def audit(n):
    all_sites = list(product(range(n+1), repeat=4))
    omega = {x: i for i, x in enumerate(product(range(1, n), repeat=4))}
    edges = {}
    blocks = []
    for i in range(4):
        start = len(edges)
        for x in all_sites:
            if x[i] < n and all(j == i or 0 < x[j] < n for j in range(4)):
                edges[x, i] = len(edges)
        blocks.append(range(start, len(edges)))
    assert len(edges) - len(omega) == (3*n+1)*(n-1)**3

    # Direct real Hessian, including the neutral colour.
    h, d = {}, {}
    classical = 0
    for x in all_sites:
        for i, j in combinations(range(4), 2):
            if x[i] == n or x[j] == n:
                continue
            face = [(x, i), (shift(x, i), j), (shift(x, j), i), (x, j)]
            p = tuple(phase(*e) for e in face)
            diag = plaquette(p)
            classical -= diag[2]
            for s, e in enumerate(face):
                if e not in edges:
                    continue
                for a in range(3):
                    ia = 3*edges[e]+a
                    # Mixed second derivative on one exponential is
                    # (E_a E_b + E_b E_a)/2 = -delta_ab.
                    add(h, ia, ia, diag)
                    for t in range(s+1, 4):
                        if face[t] not in edges:
                            continue
                        for b in range(3):
                            ib = 3*edges[face[t]]+b
                            v = scale(plaquette(p, 3*s+a, 3*t+b), -1)
                            add(h, ia, ib, v)
                            add(h, ib, ia, v)
    assert classical == n*n*(n+1)**2
    for (x, i), e in edges.items():
        y = shift(x, i)
        if x in omega:
            block(d, e, omega[x], rotation(0), -1)
        if y in omega:
            block(d, e, omega[y], rotation(phase(x, i)))
    dt = {(j, i): v for (i, j), v in d.items()}
    assert not jproduct(h, d)
    w, ghost = h.copy(), jproduct(dt, d)
    for (i, j), v in jproduct(d, dt).items():
        add(w, i, j, v)

    # Independent scalar Laplacian, V(0), diagonal V'(0) and twice
    # the diagonal contact matrix. All matrices use the real colour basis.
    scalar, spin, contact2 = {}, {}, {}
    for (x, i), e in edges.items():
        deg = 6 + (x[i] > 0) + (x[i] < n-1)
        block(scalar, e, e, rotation(0), deg)
        for j in range(4):
            f = edges.get((shift(x, j), i))
            if f is not None:
                block(scalar, e, f, rotation(phase(x, j)), -1, True)
        if i > 1:
            continue
        j = 1-i
        block(contact2, e, e, rotation(0), -2)
        f = edges.get((shift(x, j), i))
        if f is not None:
            block(contact2, e, f, rotation(0), 1, True)
            r = rotation(phase(x, j))
            value = [[plus(*(scale(r[k][b], J[a][k]//2)
                              for k in range(3))) for b in range(3)]
                     for a in range(3)]
            block(spin, e, f, value, 2*i-1, True)
        if i == 0:
            for h0, h1 in product((0, 1), (0, -1)):
                y = shift(shift(x, 0, h0), 1, h1)
                f = edges.get((y, 1))
                if f is not None:
                    value = [[scale(ONE, -J[a][b]//2) for b in range(3)]
                             for a in range(3)]
                    block(spin, e, f, value, 1, True)

    direction = [i for i, indices in enumerate(blocks) for _ in indices]
    for ij in set(w) | set(scalar) | set(spin) | set(contact2):
        ij0, ij1 = ij
        diff = plus(w.get(ij, ZERO), scale(scalar.get(ij, ZERO), -1))
        assert diff[0] == 0
        assert diff[1] == spin.get(ij, ZERO)[0]
        if direction[ij0//3] == direction[ij1//3]:
            assert diff[2] == (2*spin.get(ij, ZERO)[1]
                               + contact2.get(ij, ZERO)[0])

    g = inverse(scalar, blocks)
    gd = inverse(ghost, [range(len(omega))])
    gv = matmul(g, component(spin, 0))
    gl = matmul(g, component(scalar, 1))
    assert tr(g, component(spin, 1)) == tr(gl, gv)

    def logsecond(inv, m):
        first = matmul(inv, component(m, 1))
        return tr(inv, component(m, 2)) - tr(first, first)

    full = (logsecond(g, w)/2 - logsecond(gd, ghost))/n**4
    orbital = (logsecond(g, scalar)/2 - logsecond(gd, ghost))/n**4
    double = -tr(gv, gv)/(2*n**4)
    per_colour = -(F((n-1)**4, 4)+F((n-1)**3, 3))/n**4
    for colour in range(3):
        g1 = {ij: v for ij, v in g.items() if ij[0] % 3 == colour}
        assert tr(g1, component(contact2, 0))/(2*n**4) == per_colour
    assert full == orbital + double + 3*per_colour
    assert orbital >= 0 and double < 0
    return full, orbital, double, per_colour


if __name__ == "__main__":
    print("noncommuting R=3   covariant curl squared, mixed term", *geometry(3))
    print("R   all-colour determinant    orbital    spin    contact per colour")
    for size in ((2, 3, 4) if "--full" in sys.argv else (2, 3)):
        print(size, *audit(size))
