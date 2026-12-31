"""Exact finite checks for the marked replicas and the two-point bounds."""

from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def multiply(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*y))
                 for row in x)


def diagonal(values):
    return tuple(tuple(a if i == j else 0 for j in range(len(values)))
                 for i, a in enumerate(values))


def power(x, n):
    result = diagonal([1]*len(x))
    for _ in range(n):
        result = multiply(result, x)
    return result


def trace(x):
    return sum(row[i] for i, row in enumerate(x))


def triple():
    # The negative block at a third of the circle has scalar factor 2^(-1/3).
    # Move the three irrational scalar factors to one full-circle factor 1/2.
    plus = tuple(tuple(F(1, 6) + F(i == j, 2) for i in range(3)) for j in range(3))
    minus = tuple(tuple((i == j) - F(1, 6) for i in range(3)) for j in range(3))
    mass = F(5, 4)*trace(power(plus, 3)) + F(3, 8)*trace(power(minus, 3))
    assert mass == F(151, 64)
    for i, j, k in product(range(3), repeat=3):
        if len({i, j, k}) != 3:
            continue
        retained = plus[i][j]*plus[j][k]*plus[k][i]
        other = minus[i][j]*minus[j][k]*minus[k][i]
        assert (retained/4 + F(3, 8)*other)/mass == -F(1, 4077)


def replicas():
    # Integer half-kernel up to scale. Conditional means here depend only on x.
    kernel = ((7, 2, 1), (2, 5, 3), (1, 3, 6))
    heat = power(kernel, 2)
    expected = power(heat, 2)[0][1]*power(heat, 3)[1][0]
    raw = clockwise = reverse = F()
    count = 0
    for rest in product(range(3), repeat=4):
        x = (0,) + rest
        # All skipped configurations have both marks zero.
        if x[-2] != 1 and x[2] != 1:
            continue
        for y in product(range(3), repeat=5):
            a = prod(kernel[x[i]][y[i]] for i in range(5))
            b = prod(kernel[x[i]][y[(i+1) % 5]] for i in range(5))
            weighted = F(2*a**3*b, a*a+b*b)
            if x[-2] == 1:
                raw += a*b
                clockwise += weighted
            if x[2] == 1:
                reverse += weighted
            count += 1
    assert raw == expected == (clockwise + reverse)/2
    assert clockwise != raw
    return count


def short_bridge():
    # z follows x by one step. The true y-given-x density is a squared row.
    checks = 0
    for n, steps in product((8, 12, 20, 60, 90), range(2, 10)):
        kernel = ((n-3, 2, 1), (2, n-5, 3), (1, 3, n-4))
        p = power(kernel, steps)
        q = power(kernel, steps-1)
        total = trace(power(p, 2))
        ratio = F(trace(power(q, 2))*n*n, total)
        error = F()
        for x, z, y in product(range(3), repeat=3):
            full = F(kernel[x][z]*q[z][y]*p[x][y], total)
            marginal = F(kernel[x][z]*sum(a*b for a, b in zip(q[z], p[x])), total)
            conditional = F(p[x][y]**2, sum(a*a for a in p[x]))
            error += abs(full - marginal*conditional)
        # If b <= sqrt(ratio), then sqrt(2 b (b-1)) + b-1 <= 3 sqrt(ratio-1).
        assert 0 <= error**2 <= 9*(ratio - 1)
        checks += 1
    return checks


def spectral_words():
    # Three distinct positive eigenvalues with a double first root.
    values = (F(1, 3), F(1, 5), F(1, 9))
    index = (0, 0, 1, 2)
    direction = (1, -2, 2, 4)
    rotation = tuple(tuple((i == j) - F(2*a*b, 25)
                           for i, a in enumerate(direction))
                     for j, b in enumerate(direction))
    assert power(rotation, 2) == diagonal([1]*4)
    words = [multiply(multiply(rotation, diagonal(x)), rotation)
             for x in ((1, 1, 0, 0), (0, 0, 0, 1), (1, -1, 0, 1))]
    powers = [diagonal([values[i]**n for i in index]) for n in range(2, 5)]
    blocks = [diagonal([int(i == j) for i in index]) for j in range(3)]

    def cyclic(terms, key):
        result = diagonal([1]*4)
        for obs, i in zip(words, key):
            result = multiply(multiply(result, obs), terms[i])
        return trace(result)

    exact = {key: cyclic(powers, key) for key in product(range(3), repeat=3)}
    coeffs = []
    for x in values:
        y, z = [a for a in values if a != x]
        den = x**2*(x-y)*(x-z)
        coeffs.append((y*z/den, -(y+z)/den, 1/den))
    for block in exact:
        recovered = sum(value*prod(coeffs[i][k] for i, k in zip(block, key))
                        for key, value in exact.items())
        assert recovered == cyclic(blocks, block)
    return len(exact)


def two_point_bound():
    # Rank-one effects on a diagonal state. W^(p/q) uses integer powers of roots.
    checks = negative = 0
    vectors = ((1, -1, 0), (1, 2, 3), (1, -3, 5), (2, -1, 4), (3, 1, 2))
    for roots, u, v in product(((1, 2, 3), (1, 4, 9), (1, 2, 7)), vectors, vectors):
        norm = sum(a*a for a in u)*sum(b*b for b in v)

        def mixed(n):
            return sum(a*b*x**n for x, a, b in zip(roots, u, v))

        for q in range(4, 21, 2):
            den = norm*sum(x**q for x in roots)
            middle = F(mixed(q//2)**2, den)
            for p in range(1, q):
                val = F(mixed(p)*mixed(q-p), den)
                t = F(p, q)
                assert val >= 4*t*(1-t)*middle - (1-2*t)**2/8
                checks += 1
                negative += val < 0
    assert negative > 0
    return checks, negative


def nonantipodal():
    # For every reduced p/q tested, pick a rational z close to the strict
    # zero-crossing choice z^q = 4 r^q/(1+r^q)^2. No floating-point logs.
    checks = 0
    for q in range(3, 28):
        r = F(q-1, q)
        lo, hi = F(0), F(1)
        target = 4*r**q/(1+r**q)**2
        for _ in range(24):
            z = (lo+hi)/2
            if z**q < target:
                lo = z
            else:
                hi = z

        def entry(p):
            x, y = r**p, z**p
            return (1+x*x-2*x*y)/4, (y*(1+x*x)-2*x)/4

        for p in range(1, (q+1)//2):
            if gcd(p, q) != 1:
                continue
            a, b = entry(p)
            c, d = entry(q-p)
            assert a > 0 and c > 0 and b < 0 < d
            delta = -b*d/(a*c)
            assert 0 < delta < 1
            w = (2+delta)/(2-delta)
            even, odd = (w+1/w)/2, (w-1/w)/2
            remainder = (even-1)*a*c + odd*b*d
            plus = 1 + r**(2*q) + 2*(r*z)**q
            minus = z**q*(1 + r**(2*q)) + 2*r**q
            tail = (even-1)*plus + odd*minus
            assert -tail*(1-2*F(p, q))**2/8 <= remainder < 0
            assert remainder/tail == -a*c*delta/(2*minus + delta*plus)
            checks += 1
    return checks


if __name__ == "__main__":
    triple()
    print("Three distinct labels in all six orders give -1/4077")
    print("A1 nonzero configurations", replicas())
    print("A2 short bridges", short_bridge())
    print("A3 projected words", spectral_words())
    print("A4 tests and negative values", two_point_bound())
    print("Distinct gaps below a half with negative remainders", nonantipodal())
