"""Exact finite algebra checks for Audit (3), (6) and Pointwise.
No Wilson-law simulation or proof of the uniform analytic estimates.
"""
from fractions import Fraction as F
from itertools import product
from random import Random

unit = (1, 0, 0, 0)
colors = [(0, int(j == 0), int(j == 1), int(j == 2)) for j in range(3)]


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def multiply(q, p):
    a, b, c, d = q
    x, y, z, w = p
    return (a*x-b*y-c*z-d*w, a*y+b*x+c*w-d*z,
            a*z-b*w+c*x+d*y, a*w+b*z-c*y+d*x)


def word(*seq):
    q = unit
    for p in seq:
        q = multiply(q, p)
    return q


def rotate(q, color):
    return word(q, color, conjugate(q))


def divergence(prefix, edge, suffix, color):
    # The insertion is T^{-1} color T with T = prefix edge^{-1} suffix.
    # Differentiate the occurrence of edge^{-1} in T directly.
    t = word(prefix, conjugate(edge), suffix)
    total = 0
    for i, f in enumerate(colors, 1):
        de = multiply(f, edge)
        dt = word(prefix, conjugate(de), suffix)
        total += word(conjugate(dt), color, t)[i] + word(conjugate(t), color, dt)[i]
    return total


def trace_formula(inv_suffix, b):
    # For pure f,b, the pure part of f*b equals f cross b.
    return 2 * sum(rotate(inv_suffix, multiply(f, b))[i]
                   for i, f in enumerate(colors, 1))


def test_exchange():
    rng = Random(377)
    options = [tuple(F(x, 2) for x in signs) for signs in product((-1, 1), repeat=4)]
    options += [(F(3, 5), *(F(4*x, 5) for x in f[1:])) for f in colors]
    count = nonzero = 0
    for _ in range(120):
        prefix, edge, a, b = (rng.choice(options) for _ in range(4))
        for color in colors:
            axis = rotate(word(edge, conjugate(prefix)), color)
            forward = divergence(prefix, edge, word(a, b), color)
            backward = divergence(prefix, edge, word(conjugate(a), conjugate(b)), color)
            assert forward == trace_formula(conjugate(word(a, b)), axis)
            assert backward == trace_formula(word(b, a), axis)
            assert forward + backward == (trace_formula(word(b, a), axis)
                                          - trace_formula(word(a, b), axis))
            assert divergence(prefix, edge, unit, color) == 0
            count += 1
            nonzero += bool(forward + backward)
    assert 0 < nonzero < count
    print('Divergence pairs', count, 'nonzero', nonzero)


def oriented_sum(stop, fn):
    if stop >= 0:
        return sum(fn(t) for t in range(stop))
    return -sum(fn(t) for t in range(stop, 0))


def test_gamma():
    # One arbitrary matrix entry suffices for the linear identity.
    rng = Random(15377)
    a = {(x, y, i, j, d): rng.randrange(-12, 13)
         for x, y, i, j, d in product(range(-3, 5), range(-3, 5),
                                     range(-1, 3), range(-1, 3), range(2))}

    def gamma(x, y, i, j):
        return (oriented_sum(x, lambda t: a[t, 0, 0, 0, 0]) +
                oriented_sum(y, lambda t: a[x, t, 0, 0, 1]))

    count = 0
    for x, y, i, j in product(range(-3, 4), range(-3, 4), range(-1, 2), range(-1, 2)):
        z = (x, y, i, j)
        for d in range(4):
            nxt = tuple(k + int(l == d) for l, k in enumerate(z))
            direct = a.get((*z, d), 0) + gamma(*z) - gamma(*nxt)
            if d == 0:
                delta = oriented_sum(y, lambda t: a[x+1, t, 0, 0, 1] - a[x, t, 0, 0, 1])
                compact = a[x, y, i, j, 0] - a[x, 0, 0, 0, 0] - delta
            elif d == 1:
                compact = a[x, y, i, j, 1] - a[x, y, 0, 0, 1]
            else:
                compact = 0
            assert direct == compact
            count += 1
    print('Tree differences', count)


def test_pointwise():
    # Instead of sqrt(2) use the equivalent adjoint of i+j divided by norm squared.
    a = colors[0]
    b = (0, 1, 1, 0)
    count = 0
    for l, m in product(range(-8, 9), repeat=2):
        # Both adjoint rotations have order two.
        q = word(b if m % 2 else unit, a if l % 2 else unit)
        norm = sum(x*x for x in q)
        value = F(trace_formula(q, colors[2]), norm)
        assert value == (4 if l % 2 and m % 2 else 0)
        count += 1
    print('Pointwise parity tests', count)


if __name__ == '__main__':
    test_exchange()
    test_gamma()
    test_pointwise()
