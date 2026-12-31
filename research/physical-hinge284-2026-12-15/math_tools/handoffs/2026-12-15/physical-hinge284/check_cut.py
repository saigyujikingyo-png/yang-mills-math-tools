"""Finite checks for SC1–5. No Wilson-field simulation or file writes."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod


def seams():
    # Start from physical faces. Keep the two choices of x orientation.
    faces = cut_pairs = wrong_gluings = 0
    for n, sign in product(range(4, 34, 2), (-1, 1)):
        d = n // 2

        def physical(u, v):
            assert (u + v) % 2 == 0
            return sign * ((u + v) // 2) % n, ((v - u) // 2) % n

        def reflect(p):
            return sign * p[1] % n, sign * p[0] % n

        for x, t in product(range(n), repeat=2):
            p, end = (x, t), ((x + sign) % n, (t + 1) % n)
            middle = ((x + sign) % n, t), (x, (t + 1) % n)
            u = (sign * x - t) % n
            if u > d:
                u -= n
            v = (2 * sign * x - u) % (2 * n)
            assert physical(u, v) == p
            assert physical(u, v + 2) == end
            assert tuple(physical(u + du, v + 1) for du in (1, -1)) == middle
            assert physical(-u, v) == reflect(p)
            faces += 1
            if u not in (0, d):
                assert min(u - 1, u + 1) >= 0 or max(u - 1, u + 1) <= 0
                continue
            shift = 0 if u == 0 else n
            assert (u - v - shift) % 2 == 0
            assert physical(-u, v + shift) == p
            assert physical(-u, v + 2 + shift) == end
            inside = 1 if u == 0 else -1
            first = (p, physical(u + inside, v + 1), end)
            second = (p, physical(-u - inside, v + shift + 1), end)
            assert {first[1], second[1]} == set(middle)
            if u:
                assert physical(-u, v) != p  # Negative control. Dropping J is wrong.
                wrong_gluings += 1
            cut_pairs += 1
        # Quotient by the untwisted periods (d,-d),(0,2n).
        def quotient(x, t):
            turns, x = divmod(x, d)
            return x, (t + turns * d) % (2 * n)

        reps = Counter(
            quotient((v + u) // 2, (v - u) // 2)
            for u in range(n) for v in range(u % 2, 2 * n, 2)
        )
        assert len(reps) == n * n and set(reps.values()) == {1}
        assert quotient(n, n) == quotient(d, -d) == quotient(0, 0)
    print("physical xt faces", faces, "cut pairs", cut_pairs,
          "wrong endpoints without half shift", wrong_gluings)


# Signed units 1, i, j, k in the exact quaternion group, no spherical sampling.
G = (1, 2, 3, 4, -1, -2, -3, -4)
TABLE = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
MUL = {(a, b): (1 if a * b > 0 else -1) * TABLE[abs(a)-1][abs(b)-1]
       for a, b in product(G, repeat=2)}
INV = {a: a if abs(a) == 1 else -a for a in G}


def mul(*args):
    a = 1
    for b in args:
        a = MUL[a, b]
    return a


def face(q):
    v, a, w, b = q
    return mul(a, w, INV[b], INV[v])


def lower(q, s, t):
    v, a, w, b = q
    return mul(s, v, INV[t]), mul(s, a), w, mul(t, b)


def upper(q, s, t):
    v, a, w, b = q
    return v, mul(a, INV[s]), mul(s, w, INV[t]), mul(b, INV[t])


def move(q, g, h):
    v, a, w, b = q
    return v, mul(g, a), w, mul(h, b)


def gauss():
    tests = 0
    for q in product(G, repeat=4):
        v, a, w, b = q
        p = face(q)
        assert face(move(q, -1, -1)) == p
        g, h = mul(w, 2, b), mul(a, 3, v)
        target = move(q, g, h)
        assert face(target) == mul(g, p, v, INV[h], INV[v])
        seen = set()
        for s, t in product(G, repeat=2):
            qs, ts = upper(q, s, t), upper(target, s, t)
            seen.add((qs[1], qs[3]))
            assert face(qs) == p and ts == move(qs, g, h)
            ql = lower(q, s, t)
            # A deliberately noninvariant raw choice, evaluated at transformed V.
            ga, gb = mul(ql[0], 2), mul(3, INV[ql[0]])
            pulled = mul(INV[s], ga, s), mul(INV[t], gb, t)
            assert lower(move(q, *pulled), s, t) == move(ql, ga, gb)
            tests += 1
        assert len(seen) == 64
    print("Q8 upper and lower Gauss pairs", tests)


def positive(matrix):
    matrix = [list(map(F, row)) for row in matrix]
    while matrix:
        p, *v = matrix[0]
        assert p >= 0
        if p == 0:
            assert not any(v)
            matrix = [row[1:] for row in matrix[1:]]
        else:
            matrix = [[x - a * b / p for x, b in zip(row[1:], v)]
                      for row, a in zip(matrix[1:], v)]


def gram():
    # beta=log(4), multiply both kernels by 16.
    def kernel(a, b):
        return 16 if a == b else 1 if a == -b else 4

    def half(a, b):
        return 16 if a == b else 4 if a == -b else 8

    for fun in (kernel, half, lambda a, b: 14*kernel(a, b) - 5*half(a, b)):
        positive([[fun(a, b) for b in G] for a in G])
    checks = 0
    for n, h in product(range(4, 24, 2), G):
        # A finite feature before the opposite half shift. Signed coefficients
        # test the Gram comparison for linear combinations of arbitrary atoms.
        def amplitude(a, j):
            return (a * (j + 7) + j * j + 5 * n) % 17 - 8

        def form(fun, shift):
            return sum(amplitude(a, i) * amplitude(b, (i + shift) % n) * fun(a, b)
                       for i, a, b in product(range(n), G, G))

        bulk = form(kernel, 0)
        assert abs(form(lambda a, b: kernel(mul(h, a), b), n//2)) <= bulk
        assert 5 * abs(form(half, n//2)) <= 14 * bulk
        checks += 1
    print("exact Gram comparisons at beta=log(4)", checks)


def matmul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def power_table(a, n):
    eye = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    out = [eye]
    for _ in range(n):
        out.append(matmul(out[-1], a))
    return out


def product_law():
    # Counting measure. The common scalar in the transfer cancels from SC5.
    t = ((5, 2, 1), (2, 3, 2), (1, 2, 4))
    positive(t)
    p = power_table(t, 40)
    z = [sum(row[i] for i, row in enumerate(a)) for a in p]
    layouts = [((2,), (3,)), ((3,), (1,)), ((1, 2), (2, 1)),
               ((2, 2), (1, 4)), ((1, 2, 3), (4, 1, 2)), ((2, 2, 2), (2, 1, 1))]
    count = 0
    for lengths, gaps in layouts:
        n = sum(lengths) + sum(gaps)
        sets = [tuple((row, prod(t[x][y] for x, y in zip(row, row[1:])))
                      for row in product(range(3), repeat=d+1)) for d in lengths]
        total = reference = selected = selected2 = 0
        square = F(0)
        denominators = prod(z[2*d] for d in lengths)
        cost = prod(z[2*g] for g in gaps)
        for records in product(*sets):
            rows, a = zip(*records)
            actual = prod(a)
            base = actual
            for j, (d, g) in enumerate(zip(lengths, gaps)):
                base *= p[d][rows[j][-1]][rows[j][0]]
                actual *= p[g][rows[j][-1]][rows[(j+1) % len(rows)][0]]
            total += actual
            reference += base
            square += F(actual * actual, base)
            # A joint rule using the labels at all lower endpoints.
            label = sum((j + 1) * row[0] for j, row in enumerate(rows))
            f = sum(1 + row[-1] for j, row in enumerate(rows)
                    if (label + j + row[0]) % 3 != 1)
            selected += actual * f
            selected2 += base * f * f
            count += 1
        assert total == z[n] and reference == denominators
        assert square == cost and selected**2 <= cost * selected2
        assert denominators * cost >= z[n]**2
        assert cost > 1  # Negative control. Omitting the open-gap traces fails.
        for c in (F(1, 8), F(3, 5), F(7)):
            scaled = prod(z[2*d] * c**(2*d) for d in lengths + gaps)
            assert scaled / (z[n] * c**n)**2 == F(denominators * cost, z[n]**2)
    print("SC5 lengths and gaps", len(layouts), "full path records", count)


if __name__ == "__main__":
    seams()
    gauss()
    gram()
    product_law()
