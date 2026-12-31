"""Exact finite tests for Sync SY3–5 and the double Haar factor in SY9.

Run python3 -IB exact.py. Standard library only.
The signed axes integrate the required spherical second moments. This is
an algebra test. It makes no sampling or asymptotic claim about Wilson fields.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod


def multiply(u, v):
    a, b, c, d = u
    w, x, y, z = v
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y+c*w+d*x-b*z, a*z+d*w+b*y-c*x)


def bar(u):
    return (u[0], -u[1], -u[2], -u[3])


def rotate(g, v):
    return multiply(multiply(g, v), bar(g))


def add(*matrices):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*matrices))


def times(s, a):
    return tuple(tuple(s*x for x in row) for row in a)


def transpose(a):
    return tuple(zip(*a))


def mm(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols)
                 for row in a)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def outer(u, v):
    return tuple(tuple(x*y for y in v) for x in u)


I = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
one = I[0]
frames = [one] + [tuple(Q(n, 5) for n in r) for r in (
    (1, 2, 2, 4), (2, -4, 1, 2), (4, 1, -2, 2),
    (1, -2, 4, -2), (2, 1, 2, -4), (4, 2, 2, -1))]


def adjoint(g):
    return transpose([rotate(g, v)[1:] for v in I[1:]])


def check(sequence):
    # M is the full 4 by 4 cross moment E[Z Z'^T] in real coordinates.
    # Each step right-multiplies both words by a shared random increment
    # in their respective frames. Variable radii keep c - l^2 nonzero.
    M = outer(one, one)
    poly = [I]
    eta, rotations = [], []
    cprod = lprod = bprod = Q(1)
    for t, g in enumerate(sequence):
        assert multiply(g, bar(g)) == one
        a, b, n = [(4, 3, 5), (12, 5, 13), (15, 8, 17)][t % 3]
        law = [one] + [(Q(a, n), *(Q(s*b*x, n) for x in v[1:]))
                       for v in I[1:] for s in (-1, 1)]
        pairs = [(v, rotate(g, v)) for v in law]
        l = sum(v[0] for v in law)/len(law)
        c = sum(v[0]**2 for v in law)/len(law)
        B = (4*c-1)/3
        e = (1-B)/(1+3*B)
        assert c > l*l
        H = add(times(4, outer(bar(g), bar(g))), times(-1, I))
        direct = transpose([tuple(sum(col)/len(law) for col in zip(*(
            multiply(multiply(v, x), bar(w)) for v, w in pairs))) for x in I])
        assert direct == times(c, add(I, times(e, H)))
        updates = []
        for v, w in pairs:
            Rv = [multiply(x, v) for x in I]
            Rw = [multiply(x, w) for x in I]
            updates.append(mm(mm(transpose(Rv), M), Rw))
        M = times(Q(1, len(law)), add(*updates))
        poly.append(times(0, I))
        for k in range(len(poly)-1, 0, -1):
            poly[k] = add(poly[k], times(e, mm(poly[k-1], H)))
        cprod, lprod, bprod = cprod*c, lprod*l, bprod*B
        eta.append(e)
        rotations.append(times(e, adjoint(g)))
    powers = [trace(p)*Q(1, 4) for p in poly]
    frob2 = sum(x*x for row in add(*rotations) for x in row)
    assert powers[:2] == [1, 0]
    assert powers[2] == (frob2-3*sum(x*x for x in eta))/2
    assert M[0][0] == cprod*sum(powers)
    if len(set(sequence)) == 1:
        assert M[0][0] == (1+3*bprod)/4
    assert powers[7] != 0
    return M[0][0]-lprod*lprod, powers[7]


def double_haar():
    # Twelve tetrahedral rotations have exactly Haar second moments.
    group = [tuple(tuple(s[i]*int((i+p) % 3 == j) for j in range(3))
                   for i in range(3)) for p in range(3)
             for s in product((-1, 1), repeat=3) if prod(s) == 1]
    T = adjoint(multiply(frames[1], bar(frames[3])))
    assert trace(T) != 0
    pairs = [(mm(x, transpose(y)), mm(mm(x, T), transpose(y)))
             for x, y in product(group, repeat=2)]
    for a, b, c, d in product(range(3), repeat=4):
        total = sum(u[a][b]*v[c][d] for u, v in pairs)
        assert total == len(pairs)*(a == c)*(b == d)*trace(T)/9
    print("double Haar, all 81 entries, diagonal =", trace(T)/9)


if __name__ == "__main__":
    varying = check(frames)
    fixed = check([frames[1]]*7)
    assert varying[0] != fixed[0]
    print("varying frame, covariance and order seven =", *varying)
    print("fixed frame, covariance and order seven =", *fixed)
    double_haar()
