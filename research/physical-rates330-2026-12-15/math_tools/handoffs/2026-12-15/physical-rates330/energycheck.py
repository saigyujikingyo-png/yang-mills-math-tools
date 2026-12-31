"""Finite exact checks for Energy.md. Run with python3 -IB energycheck.py."""

from fractions import Fraction as Q
from pathlib import Path
from re import findall


def product(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def plus(*polys):
    r = [0] * max(map(len, polys))
    for p in polys:
        for i, x in enumerate(p):
            r[i] += x
    return r


def scale(p, a):
    return [a * x for x in p]


def value(p, s):
    return sum(a * s**j for j, a in enumerate(p))


def euler(p, s):
    return sum(j * a * s**j for j, a in enumerate(p))


def two_roots():
    f = [0, 1, 0, -1, 0, 3]
    g = [0, 0, 0, 0, 3, 0, 3]
    p = plus(g, f)
    P = plus([1], p)
    assert P == [1, 1, 0, -1, 3, 3, 3]
    rows = []
    a = [1]
    for k in range(1, 81):
        a = product(a, P)
        assert min(a[::2]) >= 0
        assert k <= 3 or min(a) >= 0
        assert sum(a) == 10**k
        if k <= 7:
            rows.append((min(a[::2]), min(a[1::2])))
    assert rows == [(0, -1), (1, -2), (0, -2), (0, 0), (0, 5), (1, 6), (1, 7)]
    s = Q(1, 8)
    assert value(p, s) == Q(32475, 262144)
    assert euler(p, s) == Q(32138, 262144)
    assert euler(f, s) > 0
    slope = euler(p, s) / (2 * value(p, s))
    assert slope == Q(16069, 32475)
    v = Q(1, 1024)
    assert 0 < v < value(p, s) - euler(p, s) == Q(337, 262144)
    bound = euler(p, s) / (2 * (value(p, s) - v))
    assert slope < bound < Q(1, 2)
    # A second, rational parameter has an exactly rational square root.
    r = Q(1, 512)
    f0 = value(f, s)
    v = f0 * (2 * r) / (1 - r * r)
    h = f0 * (1 + r * r) / (1 - r * r)
    assert h * h == v * v + f0 * f0
    N = value(g, s) - v + h
    derivative = (euler(g, s) + f0 * euler(f, s) / h) / (2 * N)
    assert derivative == Q(720316407663, 1450108807225) < Q(1, 2)
    # Reflection of the two signs eliminates precisely the odd powers.
    for i in range(1, 12):
        assert value(p, -i) == value(g, i) - value(f, i)
        assert value(f, i) > 0
    print("Two roots    minima", rows)
    print("             slope at v=0", slope, "upper bound at v=1/1024", bound)


def three_roots():
    a, b = Q(1, 32), Q(16)
    C = 1 + b - a
    D = a * b**4 / C**2
    assert D > 4 and 27**2 < 4 * 4 * 72
    # Discriminant of x^3 + x^2 + h x + k in the polynomial variable s.
    h = [0, 0, -D]
    k = [0, -1]
    disc = plus(
        product(h, h),
        scale(product(product(h, h), h), -4),
        scale(k, -4),
        scale(product(k, k), -27),
        scale(product(h, k), 18),
    )
    assert disc == [0, 4, -27, 18 * D, D**2, 0, 4 * D**3]
    assert (C + 2 * a) / (3 + 2 * b - a) == Q(545, 1119) < Q(1, 2)
    # Compare tr Q(t)^n from matrix multiplication and Newton recurrence.
    for t in [Q(i, 7) for i in range(11)] + [Q(4), Q(20)]:
        matrix = [[0, 1, 0], [0, 0, 1], [C * t, a * t**2, -b]]
        M = [[int(i == j) for j in range(3)] for i in range(3)]
        traces = [3, -b, b**2 + 2 * a * t**2]
        for n in range(1, 16):
            M = [[sum(M[i][k] * matrix[k][j] for k in range(3))
                  for j in range(3)] for i in range(3)]
            if n >= 3:
                traces.append(-b * traces[-1] + a * t**2 * traces[-2] + C * t * traces[-3])
            assert sum(M[j][j] for j in range(3)) == traces[n]
    print("Three roots  D", D, "slope", Q(545, 1119))


def equality_case():
    for n in range(21):
        v = Q(n, 7)
        slope = (1 + v) / (2 + v)
        assert Q(1, 2) <= slope < 1
        for j in range(21):
            beta = Q(j, 20)
            t = beta * (beta + v) / (1 + v)
            other = -v - beta
            assert beta + other == -v
            assert beta**2 + other**2 - v**2 == 2 * (1 + v) * t
            assert 0 <= t <= 1
    print("Equality     441 rational profiles")


def endpoint():
    # E8 for v=0. Rescale time by N so coefficients remain small.
    p = [0, 1, 0, -1, 3, 3, 3]
    powers = [[1]]
    for _ in range(24):
        powers.append(product(powers[-1], p))
    count = 0
    for r in (Q(1, 5), Q(1), Q(4), Q(11, 2)):
        a = [Q(1)]
        for n in range(1, 25):
            # d/ds exp(r p) = r p' exp(r p).
            a.append(r * sum(j * p[j] * a[n - j]
                             for j in range(1, min(n, 6) + 1)) / n)
            if n % 2:
                continue
            m = n // 2
            term = Q(1)
            atom = Q(0)
            for k in range(1, 2 * m + 1):
                term *= r / k
                if len(powers[k]) > n:
                    atom += term * powers[k][n]
            assert atom == a[n] >= 0
            if m == 1:
                assert 2 * atom == r * r
            if m == 2:
                assert 2 * atom == 6 * r - 2 * r**2 + r**4 / 12
            count += 1
    print("Endpoint    ", count, "band coefficient identities")


def links():
    path = Path(__file__).with_name("Energy.md")
    names = findall(r"\]\(([^)]+\.md)\)", path.read_text())
    assert len(names) >= 4
    for name in names:
        assert (path.parent / name).is_file(), name
    print("Links       ", len(names))


if __name__ == "__main__":
    two_roots()
    three_roots()
    equality_case()
    endpoint()
    links()
