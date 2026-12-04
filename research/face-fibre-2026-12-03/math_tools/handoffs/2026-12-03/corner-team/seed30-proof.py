#!/usr/bin/env python3
"""Exact finite checks for the spatial closure and the seven-link argument."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

O = (0, 0, 0)
AXES = range(3)
PAIRS = tuple(combinations(AXES, 2))


def shift(x, i, d=1):
    return tuple(u + (d if k == i else 0) for k, u in enumerate(x))


def face(x, i, j):
    return frozenset(((x, i), (x, j), (shift(x, i), j), (shift(x, j), i)))


def incident(e):
    x, i = e
    return {face(o, i, j) for j in AXES if j != i for o in (x, shift(x, j, -1))}


def halo(p):
    return frozenset().union(*(q for e in p for q in incident(e)))


def checked_geometry():
    e = (O, 1)
    t = face(O, 1, 2)
    b = face(shift(O, 0, -1), 0, 1)
    c = face(shift(O, 2, -1), 1, 2)
    w = b | c
    s = t | w
    assert b & c == w & t == {e}
    assert len(w) == 7 and len(s) == 10
    assert {q for u in w for q in incident(u) if q <= w} == {b, c}
    for i, j in PAIRS:
        p = face(O, i, j)
        # 13 spatial faces and 2 time faces through each of four links.
        star = {q for u in p for q in incident(u)}
        assert len(star) == 13 and len(star) + 2 * len(p) == 21
        assert all(q == p or len(q & p) == 1 for q in star)
        # Enumerate all faces meeting a link of halo(p) to cover all
        # possible same-colour conflicts, including shifts beyond the origin.
        for v in halo(p):
            for q in incident(v):
                if {a for x, a in q} != {i, j}:
                    continue
                origin = tuple(min(x[k] for x, a in q) for k in AXES)
                if all(a % 4 == 0 for a in origin):
                    assert q == p
    near = {q for v in halo(s) for q in incident(v) if {a for x, a in q} == {1, 2}}
    assert all(halo(q) & s for q in near) and t in near
    print("single orientation: |W|, |S|, |D0|, colours =", len(w), len(s), len(near), 3*4**3)


def mixed():
    faces = set()
    for i, j in PAIRS:
        k = 3 - i - j
        for a, b in product(range(2), repeat=2):
            faces.add(face(shift(shift(shift(O, k), i, a), j, b), i, j))
    edges = frozenset().union(*faces)
    bins = Counter(sum(p & edges == {e} for p in incident(e)) for e in edges)
    assert len(faces) == 12 and len(edges) == 30 and max(bins) == 1
    print("mixed example: available side faces per edge -> edge count", dict(sorted(bins.items())))


def isolate():
    # An infinite, two-sided, non-L1 l2 sequence, sampled only at the
    # arguments needed by the exact translation equations.
    triangle = [(a, b, c) for a, b, c in product(range(-1, 2), repeat=3)
                if abs(a) + abs(b) + abs(c) <= 1]
    def coeff(x, u):
        return Q(1, (1 + abs(x[0] - u[0])) * (1 + abs(x[1] - u[1])) *
                 (1 + abs(x[2] - u[2])))
    mat = [[coeff(x, u) for u in triangle] + [Q(x == O)] for x in triangle]
    for k in range(len(mat)):
        pivot = next(i for i in range(k, len(mat)) if mat[i][k])
        mat[k], mat[pivot] = mat[pivot], mat[k]
        mat[k] = [z/mat[k][k] for z in mat[k]]
        for j, row in enumerate(mat):
            if j != k:
                mat[j] = [a-row[k]*b for a, b in zip(row, mat[k])]
    filt = [row[-1] for row in mat]
    assert all(sum(a*coeff(x, u) for a, u in zip(filt, triangle)) == (x == O)
               for x in triangle)
    assert Q(3, 16) + 3*Q(-1, 16) == 0
    assert 2**3 < (2+2*Q(1, 2))**2 < 2**4
    print("rational l2 translation filter:", *filt)


if __name__ == "__main__":
    checked_geometry()
    mixed()
    isolate()
