"""Finite algebra for the independent audit. Run with python3 -IB clustercheck.py."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, gcd, lcm, prod


def geometry():
    # Coordinates in order (old longitudinal, transverse 1, transverse 2, old time).
    count = 0
    for q in range(1, 25):
        for p in range(q):
            g = gcd(p, q)
            a, l = p // g, q // g
            h = pow(a, -1, l) if l > 1 else 0
            m = (1 - h * a) // l
            assert m * l + h * a == 1
            for psi, j, y, t in product(
                [(Q(0), Q(0)), (Q(2, 7), Q(-5, 3))],
                [(0, 0), (1, -1), (-17, 32)],
                [Q(5, 4), Q(187, 13)],
                [1, 13],
            ):
                c = (y, *psi, 0)
                w = (a * y / l, *(a * (v + z) / l for v, z in zip(psi, j)), t)
                u = tuple(m * s + h * x for s, x in zip(c, w))
                v = tuple(l * x - a * s for s, x in zip(c, w))
                assert u == (y / l, *((s + h * a * z) / l for s, z in zip(psi, j)), h * t)
                assert v == (0, *(a * z for z in j), l * t)
                assert u[0] * v[-1] == y * t
                assert tuple(l * s - h * x for s, x in zip(u, v)) == c
                assert tuple(a * s + m * x for s, x in zip(u, v)) == w
                count += 1
    return count


def mobius(n):
    parity = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            parity *= -1
        p += 1
    return -parity if n > 1 else parity


def ramanujan(l, r):
    return sum(d * mobius(l // d) for d in range(1, l + 1) if l % d == r % d == 0)


def divisors():
    count = 0
    for q in range(1, 26):
        for r in range(q):
            for m in range(1, 32):
                d = gcd(m, q)
                c = sum(ramanujan(l, r) for l in range(1, d + 1) if d % l == 0)
                assert c == (d if r % d == 0 else 0)
                count += 1
            for cap in range(2, 8):
                for j in (1, 2, q):
                    l = 1 + factorial(cap) * j
                    for d in range(1, cap + 1):
                        assert (q * l % d == 0) == (q % d == 0)
                        if q % d == 0:
                            assert ramanujan(d, r) == ramanujan(d, r + q * (l - 1))
                        count += 1
    for cap in range(2, 12):
        for n in range(1, 40):
            items = [1 + factorial(cap) * (n + j) for j in range(1, n + 1)]
            assert lcm(*items) * factorial(n - 1) >= prod(items) >= 2**n * factorial(n - 1)
            count += 1
    return count


def eval_poly(coeffs, x):
    y = Q(0)
    for c in reversed(coeffs):
        y = x * y + c
    return y


def step_poly(roots, k, tau):
    # Confluent divided differences. Equal arguments carry zero derivatives.
    nodes = sorted(roots * (2 * k))
    values = [Q(x > tau) for x in nodes]
    first = []
    for m in range(1, len(nodes) + 1):
        first.append(values[0])
        values = [
            (values[i + 1] - values[i]) / (nodes[i + m] - nodes[i])
            if nodes[i + m] != nodes[i] else Q(0)
            for i in range(len(values) - 1)
        ]
    coeffs = []
    for node, a in reversed(list(zip(nodes, first))):
        tmp = [a] + coeffs
        for j, b in enumerate(coeffs):
            tmp[j] -= b * node
        coeffs = tmp
    return coeffs


def hermite():
    count = 0
    for e in (3, 19, 61):
        eps = Q(1, 10**e)
        for roots in (
            [],
            [Q(1)],
            [Q(-1), Q(1)],
            [-eps, eps, eps],
            [Q(-1), Q(-1) + eps, eps, 2 * eps, Q(1)],
            [Q(-1), Q(-1), -eps, eps, Q(1), Q(1)],
        ):
            for tau, k in product([Q(0), Q(1, 8), -eps / 2], [1, 2, 3]):
                assert tau not in roots
                p = step_poly(roots, k, tau)
                assert len(p) == 2 * k * len(roots)
                for z in set(roots):
                    # Check all prescribed jets, including merged repeated roots.
                    test = p[:]
                    test[0] -= int(z > tau)
                    for _ in range(2 * k * roots.count(z)):
                        assert eval_poly(test, z) == 0
                        test = [(i + 1) * c for i, c in enumerate(test[1:])]
                gaps = [abs(tau - z) for z in roots]
                delta = min([Q(1)] + gaps) / 2
                bound = 1 + 3 / delta * (Q(2**len(roots)) / prod(gaps)) ** (2 * k)
                for x in [*roots, tau, tau - delta, tau + delta, tau + eps**2,
                          Q(-7), Q(0), Q(7, 9), Q(4), Q(9, 2), Q(5), Q(7)]:
                    right = prod((x - z) ** (2 * k) for z in roots)
                    assert abs(eval_poly(p, x) - int(x > tau)) <= bound * right
                    count += 1
    return count


def extrapolation():
    count = 0
    for degree in range(1, 17):
        for scale in (2, 10**4, 10**20):
            points = [1 + Q(i, scale * degree) for i in range(degree + 1)]
            weights = [prod(z / (z - x) for z in points if z != x) for x in points]
            for j in range(degree + 1):
                assert sum(w * x**j for w, x in zip(weights, points)) == int(j == 0)
                count += 1
            assert sum(map(abs, weights)) * factorial(degree) <= (4 * degree * scale)**degree
            # S16 with k=L+1, and failure of this exponent test at k=L.
            for d, t in ((5, 2), (33, 30), (173, 128)):
                k = degree + 1
                b = t + k * d + 3
                a = b * degree + b + 4
                assert b * degree + max(-a, t + k * (d - b)) < -2
                assert b * degree + t + degree * (d - b) >= 0
                count += 1
    return count


def vandermonde():
    count = 0
    for denominator in (17, 10**8, 10**32):
        e = Q(1, denominator)
        nodes = [Q(-1), -1 + e, -e, Q(0), e, 2 * e, Q(3, 4), Q(1)]
        for degree in range(1, len(nodes)):
            def det(xs):
                return prod(abs(x - y) for x, y in combinations(xs, 2))
            choice = max(combinations(nodes, degree + 1), key=det)
            for x in choice:
                other = [t for t in choice if t != x]
                at_x = prod(abs(x - t) for t in other)
                for y in nodes:
                    assert prod(abs(y - t) for t in other) <= at_x
                    count += 1
    return count


def separation():
    count = 0
    for scale in (3, 9, 27):
        nodes = sorted(set([Q(-1), Q(0), Q(1)] + [
            sign * Q(1, scale**j) for j in range(1, 7) for sign in (-1, 1)
        ]))
        degree = len(nodes) - 1
        floor = min(prod(abs(x - y) for y in nodes if y != x) for x in nodes)
        for exponent in range(1, 39):
            width = Q(1, 2**exponent)
            selected = []
            for x in nodes:
                if all(abs(x - y) > width / 2 for y in selected):
                    selected.append(x)
            assert all(any(abs(x - y) <= width / 2 for y in selected) for x in nodes)
            cap = 0
            for x in selected:
                block = [y for y in nodes if abs(x - y) <= width / 2]
                m = len(block)
                cap = max(cap, m)
                assert floor <= width ** (m - 1) * 2 ** (degree + 1 - m)
                count += 1
            assert len(selected) * cap >= len(nodes)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions are required")
    for test in (geometry, divisors, hermite, extrapolation, vandermonde, separation):
        print(test.__name__, test())
