"""Run in this directory with python3 -IB first.py.

Finite exact checks for signs, coefficients, and powers. No field sampling.
"""

from fractions import Fraction as F
from itertools import product, accumulate
from random import Random

rng = Random(305)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(t, a):
    return tuple(t * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return (y * k - z * j, z * i - x * k, x * j - y * i)


def quat(a, b):
    r, u = a[0], a[1:]
    s, v = b[0], b[1:]
    return (r * s - dot(u, v), *add(add(mul(r, v), mul(s, u)), cross(u, v)))


e0 = (1, 0, 0, 0)
q0 = (0,) * 4
v0 = (0,) * 3
basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def qseries(ts):
    out = [e0, q0, q0]
    for one in ts:
        z = [q0, q0, q0]
        for j in range(3):
            for i in range(j + 1):
                z[j] = add(z[j], quat(out[i], one[j - i]))
        out = z
    return out


def expseries(a):
    return (e0, (0, *a), (-dot(a, a) // 2, 0, 0, 0))


def vector():
    return tuple(2 * rng.randrange(-5, 6) for _ in range(3))


def score_check():
    """Compare P9 with direct left and right Lie insertions."""
    size = 0
    for signs in product((-1, 1), repeat=4):
        for _ in range(16):
            t = [mul(sign, vector()) for sign in signs]
            w = [rng.randrange(-4, 5) for _ in t]
            ds = [expseries(x) for x in t]
            lin, quad = v0, v0
            for x in t:
                quad = add(quad, cross(lin, x))
                lin = add(lin, x)
            for a in basis:
                actual = [0] * 3
                expected = [0] * 3
                for j, sign in enumerate(signs):
                    k = j + (sign < 0)
                    ins = (0, *mul(w[j] * sign, a))
                    terms = qseries(ds[:k] + [(ins, q0, q0)] + ds[k:])
                    pre = v0
                    for x in t[:k]:
                        pre = add(pre, x)
                    actual = add(actual, [-q[0] for q in terms])
                    expected = add(expected, mul(w[j] * sign, [
                        0, dot(lin, a), dot(quad, a) + 2 * dot(lin, cross(pre, a))
                    ]))
                assert actual == expected
                size += 1
    return size


def periodic_difference(u):
    return tuple(u[(i + 1) % len(u)] - x for i, x in enumerate(u))


def primitive(s):
    assert sum(s) == 0
    prefix = list(accumulate(s, initial=0))[:-1]
    return [x - F(sum(prefix), len(s)) for x in prefix]


def summation_checks():
    n = 0
    for p in range(1, 9):
        for s in product((-1, 0, 1), repeat=p):
            if sum(s) != 0:
                continue
            u = primitive(primitive(s))
            assert periodic_difference(periodic_difference(u)) == s
            r = rng.randrange(2, 25)
            g = [rng.randrange(-20, 21) for _ in range(r)]
            # Zero extension accounts for both endpoints of the finite segment.
            h = [0, 0] + g + [0, 0]
            x = sum(s[i % p] * g[i] for i in range(r))
            y = sum(u[i % p] * (h[i + 2] - 2 * h[i + 1] + h[i]) for i in range(r + 2))
            assert x == y
            n += 1
    return n


def exact_unit():
    v = vector()
    d = dot(v, v)
    return (F(1 - d, 1 + d), *mul(F(2, 1 + d), v))


def qprod(t):
    u = e0
    for v in t:
        u = quat(u, v)
    return u


def adj(q, v):
    return quat(quat(q, (0, *v)), (q[0], *mul(-1, q[1:])))[1:]


def words():
    total = 0
    for length in range(1, 6):
        axis = [exact_unit() for _ in range(length)]
        m = [exact_unit() for _ in range(length)]
        z = [adj(qprod(axis[:j]), q[1:]) for j, q in enumerate(m)]
        candidates = []
        for s in product((-1, 1), repeat=length):
            local = [(q[0], *mul(h, q[1:])) for h, q in zip(s, m)]
            factors = [(q[0], *mul(h, w)) for h, q, w in zip(s, m, z)]
            assert qprod(quat(u, v) for u, v in zip(local, axis)) == quat(qprod(factors), qprod(axis))
            candidates.append((s, factors, qprod(factors)))
        for (s, a, x), (t, b, y) in product(candidates, repeat=2):
            rhs = q0
            for j in range(length):
                rhs = add(rhs, qprod(a[:j] + [(0, *mul(s[j] - t[j], z[j]))] + b[j + 1:]))
            assert add(x, mul(-1, y)) == rhs
            total += 1
    return total


def codebook():
    """Finite Jensen input for positive geometric moment models."""
    n = 0
    for length in range(1, 9):
        for _ in range(7):
            rows = [[rng.choice((-1, 1)) for _ in range(length)] for _ in range(4)]
            weights = [rng.randrange(1, 20) for _ in rows]
            weights = [F(z, sum(weights)) for z in weights]
            mean = [dot(weights, col) for col in zip(*rows)]
            for v in (F(1, 2), F(2, 3)):
                def energy(a):
                    return sum(x * y * v**abs(i - j) for i, x in enumerate(a) for j, y in enumerate(a))

                avg = sum(p * q * energy(mul(F(1, 2), add(x, mul(-1, y))))
                          for x, p in zip(rows, weights) for y, q in zip(rows, weights))
                assert avg == (sum(p * energy(x) for x, p in zip(rows, weights)) - energy(mean)) / 2
                assert 0 <= avg <= length * (1 + v) / (2 * (1 - v))
                n += 1
    return n


def spectral():
    """Equation 27, including x beyond [-1,1], and the finite Fejer weights."""
    points = [F(-3, 2), F(-1, 2), F(0), F(3, 4), F(1), F(13, 12)]
    count = 0
    for m in range(1, 7):
        for s in product((-1, 0, 1), repeat=m):
            corr = [sum(x * y for x, y in zip(s, s[r:])) for r in range(m)]
            v = [0] + [sum(sum(s[max(0, j):min(j + l, m)])**2 for j in range(1 - l, m))
                       for l in range(1, m + 1)]
            for x in points:
                lhs = corr[0] + 2 * sum(corr[j] * x**j for j in range(1, m))
                rhs = (x**m * sum(s)**2 + (1 - x) * x**(m - 1) * v[m]
                       + (1 - x)**2 * sum(x**(l - 1) * v[l] for l in range(1, m)))
                assert lhs == rhs
                count += 1
    return count


def powers():
    assert 1 + 10 * F(1, 12) == F(11, 6)
    assert 2 * F(11, 12) - 1 == F(5, 6)
    assert F(7, 12) - 1 - F(1, 8) == -F(13, 24)
    for a in (F(1, 12), F(1, 10), F(1, 7)):
        assert -F(1, 2) + 3 * a < 0
        assert -F(1, 2) + F(5, 2) * a < 0
        assert F(1, 2) - 7 * a < 0
        assert (F(1, 2) - 5 * a < 0) == (a > F(1, 10))


if __name__ == "__main__":
    powers()
    print("P9 insertion identities", score_check())
    print("periodic primitives and finite endpoints", summation_checks())
    print("ordered quaternion pairs", words())
    print("codebook identities", codebook())
    print("finite spectral identities", spectral())
    print("endpoint exponents OK")
