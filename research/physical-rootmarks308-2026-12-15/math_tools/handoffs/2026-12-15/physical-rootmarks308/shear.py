"""Exact finite checks for the shear audit. Standard library, read-only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from random import Random

counts = Counter()


def check(name, ok):
    if not ok:
        raise ArithmeticError((name, counts[name]))
    counts[name] += 1


def addmul(a, x, b, y):
    return tuple(a * i + b * j for i, j in zip(x, y))


def bezout():
    for q in range(1, 17):
        for p in range(-q, q + 1):
            if gcd(p, q) != 1:
                continue
            j = pow(p, -1, q) if q > 1 else 0
            m = (1 - j*p)//q
            for n in (1, 11):
                for s in (F(3, 7), F(15, 2)):
                    a = (F(5, 3), F(-8, 9))
                    d = (F(-2, 7), F(4, 5))  # L beta
                    C = (s*n, *a, 0)
                    W = addmul(F(p, q), C, 1, (0, *d, 13))
                    U = addmul(m, C, j, W)
                    V = addmul(-p, C, q, W)
                    check("basis", U == (s*n/q, *addmul(F(1, q), a, j, d), 13*j)
                          and V == (0, q*d[0], q*d[1], 13*q)
                          and addmul(q, U, -j, V) == C
                          and addmul(p, U, m, V) == W)


def spin():
    # Nearest-neighbour ferromagnetic spins. Equal ends cost factor 2.
    # Coordinates (u,v,c,w), u,v same parity. Vol = 4*4*2*1/2 = 16.
    C, R, S, W = (4, 4, 0, 0), (0, 4, 1, 0), (0, 0, 2, 0), (2, 4, 1, 1)
    U, V = W, addmul(2, W, -1, C)

    def reduce_point(x, rules):
        for i, period in rules:
            x = addmul(1, x, -(x[i]//period[i]), period)
        return x

    axes = ((1, -1, 0, 0), (1, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    original = [(u, v, c, 0) for u, v, c in product(range(4), range(4), range(2))
                if (u-v) % 2 == 0]
    ids = {x: i for i, x in enumerate(original)}
    rules = ((3, W), (0, C), (1, R), (2, S))
    edges = []
    for i, site in enumerate(original):
        for step in axes:
            other = reduce_point(addmul(1, site, 1, step), rules)
            edges.append((i, ids[other]))
    ordinary = sum(1 << sum(((bits >> i) ^ (bits >> j)) & 1 == 0 for i, j in edges)
                   for bits in range(1 << len(ids)))

    # Even and odd layers each have 8 spin sites. M maps an even layer
    # to an odd one. On closing, the other factor is its transpose.
    layers = [[(h, v, c, w) for v in range(h, 4, 2)
               for c, w in product(range(2), repeat=2)] for h in (0, 1)]
    ids = {x: i for layer in layers for i, x in enumerate(layer)}
    tangential = ((3, V), (1, R), (2, S))
    configs = list(product(range(2), repeat=8))

    def neighbour(x, step):
        return ids[reduce_point(addmul(1, x, 1, step), tangential)]

    pairs = [(i, neighbour(x, step)) for i, x in enumerate(layers[0]) for step in axes[:2]]
    inside = []
    for layer in layers:
        inner = [(i, neighbour(x, step)) for i, x in enumerate(layer) for step in axes[2:]]
        inside.append([sum(bits[i] == bits[j] for i, j in inner) for bits in configs])
    cross = [[sum(left[i] == right[j] for i, j in pairs) for right in configs]
             for left in configs]
    ix = {bits: i for i, bits in enumerate(configs)}

    def transfer(seam):
        shift = [neighbour(x, addmul(1, (2, 0, 0, 0), -1, seam)) for x in layers[0]]
        perm = [ix[tuple(bits[k] for k in shift)] for bits in configs]
        check("layer permutation", sorted(perm) == list(range(256))
              and all(inside[0][i] == inside[0][perm[i]] for i in range(256)))
        return sum(1 << (inside[0][x]+inside[1][y]+cross[x][y]+cross[perm[x]][y])
                   for x, y in product(range(256), repeat=2))

    exact = transfer(U)
    missing = transfer((2, 2, 1, 1))  # omitted a/q = (2,0)
    no_seam = transfer((2, 0, 0, 0))
    check("spin traces", ordinary == exact and exact != missing and exact < no_seam)
    print("spin original, diagonal, omitted a/q, unseamed", ordinary, exact, missing, no_seam)


def step(columns, letter):
    x, y, z = columns
    q, swap = letter
    return (addmul(q, x, 1, y), z, x) if swap else (addmul(q, x, 1, y), x, z)


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def shear_paths():
    def shear(r):
        return ((1, r), (0, 1))

    def diag(x, y):
        return ((x, 0), (0, y))

    def sym(a):
        return ((1, a), (a, 1))

    A = sym(F(-1, 4))
    A = multiply(diag(F(1, 2), 1), A)
    A = multiply(sym(F(1, 2)), A)
    A = multiply(diag(F(8, 3), F(16, 15)), A)
    check("unit shear", A == shear(1))
    for q in range(1, 43):
        for p in range(-q, q+1):
            r = F(p, q)
            z = 2+r
            lifted = multiply(diag(z, 1), multiply(A, diag(1/z, 1)))
            check("rational shear", multiply(lifted, shear(-2)) == shear(r))
        check("cover", multiply(A, diag(1, q)) == multiply(diag(1, q), shear(q)))


def pivot(rows):
    m = [list(map(F, row)) for row in rows]
    maximal = max(abs(x) for row in rows for x in row)
    dual = max(abs(x) for i in range(3) for x in cross(rows[i-1], rows[i-2]))
    pivots = []
    for k in range(3):
        tail = range(k, 3)
        r, c = max(product(tail, repeat=2), key=lambda s: abs(m[s[0]][s[1]]))
        m[k], m[r] = m[r], m[k]
        for row in m:
            row[k], row[c] = row[c], row[k]
        p = m[k][k]
        pivots.append(abs(p))
        for i in range(k+1, 3):
            for j in range(k+1, 3):
                m[i][j] -= m[i][k]*m[k][j]/p
    a, b, c = pivots
    check("pivot", a == maximal and a*b <= dual and c <= 2*b and a*b*c == 1
          and prod(max(x, 1/x) for x in pivots) <= 4*max(maximal, dual)**2)


def verify(columns):
    a, b, c = columns
    x, y, z = map(sum, columns)
    cofs = (cross(a, b), cross(a, c), cross(b, c))
    u, v, w = (max(map(abs, minor)) for minor in cofs)
    check("minors", a[0] == max(map(max, columns)) and
          max(u, v, w) <= x <= 3*a[0] and v+w <= x+y and u+v <= x+y+z
          and abs(sum(p*q for p, q in zip(a, cofs[-1]))) == 1)


def letters(v):
    x, y, z = v
    while y:
        q, r = divmod(x, y)
        yield q, r < z
        x, y, z = y, max(z, r), min(z, r)


def blocks(words, h):
    cur = I
    for q, swap in words:
        if q >= h:
            if cur != I:
                yield cur, False
            yield step(I, (q, swap)), True
            cur = I
        else:
            cur = step(cur, (q, swap))
            if cur[0][0] >= h:
                yield cur, False
                cur = I
    if cur != I:
        yield cur, False


def directions():
    # Includes every non-increasing primitive triple of norm at most 40.
    rng = Random(366)
    cases = [(x, y, z) for x in range(1, 41) for y in range(x+1) for z in range(y+1)
             if gcd(x, y, z) == 1]
    for _ in range(100):
        trial = sorted((rng.randrange(10**20) for _ in range(3)), reverse=True)
        cases.append(tuple(x//gcd(*trial) for x in trial))
    for v in cases:
        words = list(letters(v))
        A = I
        for letter in words:
            A = step(A, letter)
            verify(A)
        check("primitive", A[0] == v)
        pivot(A)
        pivot(tuple(cross(A[i-2], A[i-1]) for i in range(3)))
        for h in (2, 5, 19, 1000):
            chunks = list(blocks(words, h))
            for P, large in chunks:
                verify(P)
                check("bounded block", large or P[0][0] <= 2*h*h)
            n = sum(P[0][0] >= h for P, _ in chunks)
            check("block count", len(chunks) <= 2*n+1 and
                  h**n <= prod(P[0][0] for P, _ in chunks) <= v[0])


def rays():
    primitive = [u for u in product(range(-3, 4), repeat=3) if gcd(*u) == 1]
    sizes = {k: k*k+4 for k in range(-9, 10) if k}
    low = Counter(tuple(k*x for x in u) for u in primitive for k in sizes)
    check("two signs", set(low.values()) == {2})
    rng = Random(308)
    low = {p: (rng.randint(1, 8) if rng.randint(1, 200) == 1 else 0) for p in low}
    kept = sum(min(max(0, r-low[tuple(k*x for x in u)]) for u in primitive)
               for k, r in sizes.items())
    check("common count", kept >= sum(sizes.values()) - 2*sum(low.values()))


if __name__ == "__main__":
    bezout()
    spin()
    shear_paths()
    directions()
    rays()
    for name, n in counts.items():
        print(name, n)
    print("PASS", sum(counts.values()))
