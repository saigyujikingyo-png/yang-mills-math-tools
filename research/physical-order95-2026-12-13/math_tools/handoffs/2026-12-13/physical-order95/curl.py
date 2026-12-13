"""Finite rational certificate for the spatial SU(2) plaquette differential.

No Fourier grid is sampled. Polynomials have degree at most 9 and exponents are
packed as powers of ten. The exceptional block is computed over the rationals.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
from random import Random

AXES = range(3)
PAIRS = ((0, 1), (0, 2), (1, 2))
MODES = [tuple(1 if i == j else -1 for j in AXES) for i in AXES]
E = [[int(i == j) for j in AXES] for i in AXES]


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def add(a, b, m=1):
    return [[x+m*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def tr(a):
    return list(zip(*a))


def hat(v):
    x, y, z = v
    return [[0, -z, y], [z, 0, -x], [-y, x, 0]]


def rot(q):
    t, *v = q
    n = sum(x*x for x in q)
    a = hat(v)
    return add(E, add(mul(a, a), a, t), F(2, n))


def terms(bases):
    a = [rot(u) for u in bases]
    for i, j in PAIRS:
        d = mul(mul(a[i], a[j]), tr(a[i]))
        yield i, j, a[i], d, mul(d, tr(a[j]))


def rank(mat, prime=None):
    if prime:
        a = [[int(z) % prime for z in row] for row in mat]
    else:
        a = [list(map(F, row)) for row in mat]
    h = 0
    for j in range(len(a[0])):
        t = next((i for i in range(h, len(a)) if a[i][j]), None)
        if t is None:
            continue
        a[t], a[h] = a[h], a[t]
        inv = pow(a[h][j], -1, prime) if prime else 1 / a[h][j]
        for k in range(h+1, len(a)):
            if a[k][j]:
                s = a[k][j]*inv
                row = [x-s*y for x, y in zip(a[k], a[h])]
                a[k] = [x % prime for x in row] if prime else row
        h += 1
    return h


def detpoly(bases):
    """Signed row subset DP. Clear all fractions by positive row scaling."""
    a = [[[] for _ in range(9)] for _ in range(9)]
    for k, (i, j, r, d, b) in enumerate(terms(bases)):
        for u, v in product(AXES, repeat=2):
            a[3*k+u][3*i+v] = [(0, E[u][v]), (10**j, -d[u][v])]
            a[3*k+u][3*j+v] = [(10**i, r[u][v]), (0, -b[u][v])]
    pol = {0: {0: 1}}
    for row in a:
        denom = lcm(*(x.denominator for t in row for p, x in t))
        data = [(j, p, int(x*denom)) for j, t in enumerate(row) for p, x in t if x]
        step = {}
        for mask, vec in pol.items():
            for j, p, x in data:
                if mask & (1 << j):
                    continue
                if (mask >> (j+1)).bit_count() & 1:
                    x = -x
                dest = step.setdefault(mask | (1 << j), {})
                for e, y in vec.items():
                    if y:
                        dest[e+p] = dest.get(e+p, 0)+x*y
        pol = step
    return {p: v for p, v in pol[511].items() if v}


def value(p, mode):
    x, y, z = mode
    return sum(c*x**(j % 10)*y**((j//10) % 10)*z**(j//100) for j,c in p.items())


def bases13():
    r = Random(95)
    out = []
    for i in range(14):
        x = [tuple(r.randint(1, 6) for _ in range(4)) for _ in AXES]
        if i != 4:
            out.append(x)
    return out


def span():
    rows = [detpoly(b) for b in bases13()]
    exponents = sorted([1, 10, 100, 2, 20, 200, 11, 101, 110, 111,
                        12, 102, 21, 120, 201, 210])
    assert set().union(*rows) == set(exponents)
    assert all(value(f, q) == 0 for f in rows for q in MODES)
    assert rank([[value({e: 1}, q) for e in exponents] for q in MODES]) == 3
    matrix = [[f.get(e, 0) for e in exponents] for f in rows]
    assert rank(matrix, 1000003) == 13
    assert all(1000003 % t for t in range(2, 1001))
    tests = [{100: 1, 102: -1}, {20: 1, 2: -1}, {200: 1, 2: -1},
             {111: 1, 2: -1}, {1: 1, 2: 1, 12: 1, 102: 1}]
    assert not any(value(f, q) for f in tests for q in MODES)
    assert {q for q in product((-1, 1), repeat=3)
            if not any(value(f, q) for f in tests)} == set(MODES)
    return len(rows), len(exponents)


def column(a):
    return [[t] for t in a]


def crossvariation(bases, p, q=None, u=None):
    """9 by 9 Fourier block, or its variation at modulation q."""
    out = [[0]*9 for _ in range(9)]
    for k, (i, j, a, d, b) in enumerate(terms(bases)):
        if q is None:
            left, right = add(E, d, -p[j]), add(mul(a, E), b, -p[i])
            right = [[p[i]*v for v in row] for row in right]
        else:
            t = add(add(column(u[i]), mul(a, column(u[j])), q[i]),
                    mul(d, column(u[i])), -q[j])
            db = add(t, mul(b, column(u[j])), -1)
            left = [[-p[j]*x for x in row] for row in mul(hat(tr(t)[0]), d)]
            right = add(mul(hat(u[i]), a), mul(hat(tr(db)[0]), b), -p[i])
            right = [[p[i]*v for v in row] for row in right]
        for r, c in product(AXES, repeat=2):
            out[3*k+r][3*i+c] = left[r][c]
            out[3*k+r][3*j+c] = right[r][c]
    return out


def coupling():
    q0 = ((1,1,0,0),(1,0,1,0),(2,0,0,1))
    right = [[F(t) for t in row.split()] for row in (
        '-1/3 1/3 2/3 1 -1/3 -1/6 13/15 3/5 1',
        '3 -1 3/2 1 -1 2 13/5 9/5 1',
        '-1 -1 -3 -3 -3 1 -7/5 -1/5 1')]
    left = [[F(t) for t in row.split()] for row in (
        '-1 1 -3 -3/2 -1 3 -1 2 1',
        '3 -1 3 -2 -1 -1 3 -1/2 1',
        '1 1 -1 1 1 3 -3 -3 1')]
    for p, x, y in zip(MODES, right, left):
        a = crossvariation(q0,p)
        assert rank(a) == 8
        assert mul(a, column(x)) == [[0]]*9
        assert mul([y], a) == [[0]*9]
    block = [[F(0)]*3 for _ in AXES]
    for i, q in enumerate(MODES):
        u = [[int((b == c) == (c == i)) for c in AXES] for b in AXES]
        for j, p in enumerate(MODES):
            if j == i:
                continue
            k = 3-i-j
            assert MODES[k] == tuple(x*y for x,y in zip(p,q))
            a = crossvariation(q0, p, q, u)
            block[k][j] = mul(mul([left[k]], a), column(right[j]))[0][0]
    a, b, c = block
    det = a[1]*b[2]*c[0]+a[2]*b[0]*c[1]
    assert det == F(-905,24)
    return det


def periodic(steps):
    size = 1+max(steps)
    a = [list(map(rot, base)) for base in bases13()[:size]]
    out = [[F(0)]*(9*size) for i in range(9*size)]
    for x in range(size):
        for k, (i,j) in enumerate(PAIRS):
            y = x ^ steps[i]
            z = x ^ steps[j]
            d = mul(mul(a[x][i], a[y][j]), tr(a[z][i]))
            b = mul(d, tr(a[x][j]))
            for r,c in product(AXES,repeat=2):
                row = out[x*9+3*k+r]
                row[9*x+3*i+c] += E[r][c]
                row[9*y+3*j+c] += a[x][i][r][c]
                row[9*z+3*i+c] -= d[r][c]
                row[9*x+3*j+c] -= b[r][c]
    return rank(out)


if __name__ == "__main__":
    assert periodic((0,1,1)) == 18 and periodic((1,2,3)) == 36
    print("symbol rank, monomials, exceptional block determinant", *span(), coupling())
