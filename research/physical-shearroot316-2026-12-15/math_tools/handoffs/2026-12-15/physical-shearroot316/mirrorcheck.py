"""Exact audit of Mirror.  Integer objects only.  No imported project code."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm

import numpy as np


counts = Counter()


def eq(a, b):
    assert np.array_equal(a, b)


def eye(n):
    return np.eye(n, dtype=object)


def power(a, k):
    return np.linalg.matrix_power(a, k)


def norm2(x):
    return (x*x).sum()


def doubles(seq):
    return sum(np.kron(t, t) for t in seq)


def contract(t, graph, external=()):
    """Open indices are named directed original edges, in the requested order."""
    a = np.array(1, dtype=object)
    legs = []
    for v in graph:
        assert len(v) == len(set(v)) == 4
        take = [i for i, edge in enumerate(legs) if edge in v]
        meet = [v.index(legs[i]) for i in take]
        a = np.tensordot(a, t, axes=(take, meet))
        legs = [edge for edge in legs if edge not in v] + [
            edge for i, edge in enumerate(v) if i not in meet]
        assert a.ndim == len(legs)
    assert set(legs) == set(external) and len(legs) == len(external)
    return a.transpose(tuple(legs.index(k) for k in external))


def open_strip(t, w, b, d):
    """Cylinder modulo (4w,b). The set of sites has constant bottom height."""
    xsize = 4*w
    heights = [d]*(2*w) + [d+b]*(2*w)

    def edge(x, y, a):
        f, x = divmod(x, xsize)
        return x, y-f*b, a

    def site(x, y):
        return (edge(x-1, y, 0), edge(x, y, 0),
                edge(x, y, 1), edge(x, y-1, 1))

    graph = [site(x, y) for y in range(d+b) for x in range(xsize)
             if y < heights[x]]
    top = [edge(x, h-1, 1) for x, h in enumerate(heights)]
    bot = [edge(x, -1, 1) for x in range(xsize)]
    high = [edge(2*w-1, d+i, 0) for i in range(b)]
    low = [edge(xsize-1, i, 0) for i in range(b)]
    mat = contract(t, graph, top + high + bot[2*w:] + bot[:2*w] + low)
    dim = 2**(xsize+b)
    return mat.reshape(dim, dim)


def quotient(t, a, v):
    """All vertices and oriented edge labels directly from adj([a,v]) mod det."""
    x, b = a
    r, h = v
    det = x*h-b*r
    assert det > 0

    def add(z, dx, dy):
        return ((z[0]+h*dx-r*dy) % det, (z[1]-b*dx+x*dy) % det)

    reps = set()
    stack = [(0, 0)]
    while stack:
        z = stack.pop()
        if z not in reps:
            reps.add(z)
            stack += [add(z, 1, 0), add(z, 0, 1)]
    assert len(reps) == det
    graph = [( (add(z, -1, 0), 0), (z, 0), (z, 1), (add(z, 0, -1), 1) )
             for z in sorted(reps, key=lambda q: q[1])]
    counts['closed torus contractions'] += 1
    counts['vertices contracted on tori'] += det
    return contract(t, graph).item()


def tensors():
    # First specimen has no imposed symmetry. Second has two active involutions.
    raw = np.array([5, -1, 0, 3, -2, 1, 4, 2, 1, 3, -1, 5, 0, 7, -3, 2],
                   dtype=object).reshape(2, 2, 2, 2)
    yield raw, False
    a = raw + raw.transpose(1, 0, 2, 3)[:, :, ::-1, ::-1]
    a = a + a.transpose(0, 1, 3, 2)[::-1, ::-1]
    eq(a, a.transpose(1, 0, 2, 3)[:, :, ::-1, ::-1])
    eq(a, a.transpose(0, 1, 3, 2)[::-1, ::-1])
    assert not np.array_equal(a, a.transpose(1, 0, 2, 3))
    yield a, True


@cache
def words(length):
    return tuple(product((0, 1), repeat=length))


def rect_builder(t):
    @cache
    def rect(width, l, r):
        """Open sides fixed bottom to top. Multiply individual vertex entries."""
        assert len(l) == len(r) > 0
        if len(l) > 1:
            return rect(width, l[-1:], r[-1:]) @ rect(width, l[:-1], r[:-1])
        ans = np.zeros((2**width, 2**width), dtype=object)
        for i, u in enumerate(words(width)):
            for j, v in enumerate(words(width)):
                part = eye(2)
                for top, bottom in zip(u, v):
                    part = part @ t[:, :, top, bottom]
                ans[i, j] = part[l[0], r[0]]
        return ans
    return rect


def period_checks(t, w, b, d, m):
    x, e = 4*w, d+b
    a = (x, b)
    s = Fraction((2*d+b)*x, x*x-b*b)
    sb = s * Fraction(b, x)
    q = lcm(s.denominator, sb.denominator)
    n = int(q*s)
    assert (2*q*(2*w), 2*q*e) == (n*b+(q-int(q*sb))*x, n*x+(q-int(q*sb))*b)
    for k in (1, 2, 3):
        val = np.trace(power(m, k))
        assert val == quotient(t, a, (2*w*k, k*e))
        counts['W4 odd' if k % 2 else 'W4 even'] += 1
    # Check the actual lattice in both the slanted and vertical descriptions.
    for j in (1, 2):
        val = np.trace(power(m, 2*q*j))
        assert val == quotient(t, a, (j*n*b, j*n*x))
        assert val == quotient(t, a, (0, q*j*(2*d+b)))
        counts['commensurate powers'] += 1
    vertical = np.trace(power(m, 2))
    assert vertical == quotient(t, a, (0, 2*d+b))


def commuting_wires():
    # For t[l,r,u,v] = delta(l,r) delta(u,v), each straight cycle has two labels.
    # A = (x,b), C = (b,x), s=1. Rotation on the b extra bits is exact.
    for den in (2, 4, 8, 16):
        x, b, y = 4*den**2, 4*den, 4*(den**2-1)
        d = (y-b)//2
        assert x % 4 == b % 2 == d % 2 == 0 and x*y == x*x-b*b
        for j in range(1, 2*den+1):
            slanted = 2**(gcd(x, j*b)+gcd(b, j*x))
            vertical = 2**(x+gcd(b, j*y))
            by_layer = 2**(x+gcd(b, 2*j*d))
            assert vertical == by_layer
            assert (slanted == vertical) == (j % den == 0)
            counts['wire commensurate' if j % den == 0 else 'wire mismatch'] += 1


def reflection_checks(t, w, h, rect, D):
    x = 4*w
    z = 2**(2*w)
    W = sum(rect(x, l, l) for l in words(1))
    eq(W, W.T)
    R = eye(z)[[words(2*w).index(tuple(1-c for c in reversed(seq)))
                for seq in words(2*w)]]
    O = np.kron(eye(z), R)
    swap = eye(z*z).reshape(z, z, z*z).transpose(1, 0, 2).reshape(z*z, z*z)
    actual = power(W, h)
    eq(D, O @ actual @ O)
    eq(D, D.T)
    assert norm2(D) == quotient(t, (x, 0), (0, 2*h))
    half = quotient(t, (x, 0), (2*w, h))
    assert np.trace((O @ swap @ O) @ D) == half
    if np.trace(swap @ D) != half:
        counts['bare half swap detected'] += 1
    counts['W5 and physical half turn'] += 1


def recut(t, w, b, d, reflect):
    rect = rect_builder(t)
    raw = open_strip(t, w, b, d)
    u, h, z = 2**w, 2**(2*w), 2**b
    g = h*z
    pi = np.arange(h*g).reshape(u, u, u, u, z).transpose(3, 0, 1, 2, 4).ravel()
    m = raw[pi][:, pi]
    short, long = words(b), words(d)
    E, F = {}, {}
    for a in short:
        E[a] = np.stack([np.kron(eye(u), rect(w, j, a)) for j in short],
                        axis=1).reshape(g, h)
        F[a] = np.stack([np.kron(rect(w, a, j), eye(u)) for j in short],
                        axis=-1).reshape(h, g)
    for q, v in product(short, repeat=2):
        eq(F[q] @ E[v], rect(2*w, q, v))
        counts['FqEv'] += 1
    A, B = [], []
    wrong = []
    for p, omega in product(long, words(d+b)):
        A.append(E[omega[d:]] @ rect(2*w, p, omega[:d]))
        B.append(rect(2*w, omega[b:], p) @ F[omega[:b]])
        # Deliberately exchange bottom and top intervals on Q's right half.
        wrong.append(rect(2*w, omega[:d], p) @ F[omega[d:]])
    cols = np.arange(g*h).reshape(g, h).T.ravel()

    def combine(aa, bb):
        return sum(np.kron(bi, ai) for ai, bi in zip(aa, bb))[:, cols]

    eq(m, combine(A, B))
    counts['open strip matrices'] += 1
    counts['open strip entries'] += m.size
    if not np.array_equal(m, combine(A, wrong)):
        counts['wrong vertical interval detected'] += 1
    if not np.array_equal(m, m[:, cols]):
        counts['missing swap detected'] += 1
    if not np.array_equal(m, raw[pi]):
        counts['one-sided rotation detected'] += 1
    if b > 1:
        bits = np.arange(h*g).reshape((-1,) + (2,)*b)
        flip = bits.transpose(0, *range(b, 0, -1)).ravel()
        if not np.array_equal(m, m[flip]):
            counts['vertical word reversed on output detected'] += 1

    # Two-letter quarter words test order within the words. Omit the large
    # doubled-space matrix products and high powers in these two cases.
    if w == 2:
        flip = np.arange(h*g).reshape(2, 2, -1).transpose(1, 0, 2).ravel()
        assert not np.array_equal(m, m[flip][:, flip])
        counts['reversed quarter detected'] += 1
        return

    Db = doubles(rect(2*w, l, r) for l, r in product(short, repeat=2))
    Dd = doubles(rect(2*w, l, r) for l, r in product(long, repeat=2))
    EF, FF = doubles(E.values()), doubles(F.values())
    eq(FF @ EF, Db)
    eq(doubles(A), EF @ Dd)
    eq(doubles(B), Dd @ FF)
    counts['three double-map identities'] += 1

    def gram(lst):
        X = np.stack(lst).reshape(len(lst), -1)
        return X @ X.T

    if reflect:
        reflection_checks(t, w, b, rect, Db)
        if b != d:
            reflection_checks(t, w, d, rect, Dd)
        K2 = np.trace((Dd @ Dd).reshape(h,h,h,h), axis1=1, axis2=3)
        vals = Db @ eye(h).ravel()
        assert norm2(gram(A)) == norm2(gram(B)) == K2.ravel() @ vals
        counts['unweighted Gram'] += 1

    # Symmetric positive, integral, determinant 1. Couples the three coordinates.
    N = np.zeros((g, g), dtype=object)
    N[0, -1], N[1, -2] = 2, -3
    T, U = eye(g)+N, eye(g)-N
    S, Si = T.T @ T, U @ U.T
    eq(S @ Si, eye(g))
    P = [S @ a for a in A]
    Q = [b0 @ Si for b0 in B]
    new = np.kron(eye(h), S) @ m @ np.kron(eye(h), Si)
    eq(new, combine(P, Q))
    gp, gq = gram(P), gram(Q)
    assert norm2(new) == (gp*gq).sum()
    assert norm2(gp) == norm2(doubles(P))
    assert norm2(gq) == norm2(doubles(Q))
    counts['mixed Gram'] += 1
    period_checks(t, w, b, d, m)


if __name__ == '__main__':
    commuting_wires()
    for t, reflect in tensors():
        for b, d in [(1,1), (1,2), (2,1), (2,2), (2,3), (3,1)]:
            recut(t, 1, b, d, reflect)
        recut(t, 2, 1, 2, reflect)
    for k, v in sorted(counts.items()):
        print(k, v)
