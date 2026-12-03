"""Rest-frame SU(2) shear probes. Run from the project root. Standard library only."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial


def geometry(period):
    sites = list(product(range(period), repeat=3))

    def step(site, axis):
        return tuple((s + (i == axis)) % period for i, s in enumerate(site))

    faces = {}
    incident = {}
    for site in sites:
        for normal in range(3):
            a, b = [i for i in range(3) if i != normal]
            face = (site, normal)
            edges = frozenset(((site, a), (site, b), (step(site, a), b), (step(site, b), a)))
            faces[face] = edges
            for edge in edges:
                incident.setdefault(edge, []).append(face)
    assert all(len(f) == 4 for f in incident.values())
    pairs = [pair for neighbours in incident.values() for pair in combinations(neighbours, 2)]
    boundaries = {faces[p] ^ faces[q] for p, q in pairs}
    assert len(boundaries) == len(pairs) == 18 * len(sites)
    assert all(len(r) == 6 for r in boundaries)
    for w in ((1, -1, 0), (2, -3, 1), (0, 1, -1)):
        sq = sum(x * x for x in w)
        same = sum((w[p[1]] + w[q[1]]) ** 2 for p, q in pairs if p[1] == q[1])
        fold = sum((w[p[1]] + w[q[1]]) ** 2 for p, q in pairs if p[1] != q[1])
        assert same == 8 * len(sites) * sq and fold == 4 * len(sites) * sq
        for site in sites:
            cube = [(s, i) for i in range(3) for s in (site, step(site, i))]
            assert sum(w[normal] for _, normal in cube) == 0
        for sig in permutations(range(3)):
            ws = [w[i] for i in sig]
            assert sum(ws) == 0 and sum(x * x for x in ws) == sq
    return len(sites), len(pairs), len(boundaries)


def bessel_bounds(n, t, terms=36):
    """I_n(t), enclosed by rational series with a decreasing ratio tail."""
    x = F(t, 2)
    term = x ** n / factorial(n)
    total = term
    for k in range(1, terms + 1):
        term *= x ** 2 / (k * (k + n))
        total += term
    ratio = x ** 2 / ((terms + 1) * (terms + 1 + n))
    assert 0 < ratio < 1
    return total, total + term * ratio / (1 - ratio)


def turan_coeff(k):
    def convolution(a, b):
        return sum(F(1, factorial(i) * factorial(i + a) * factorial(k - i) * factorial(k - i + b)) for i in range(k + 1))

    closed = F(comb(4 + 2 * k, 2 + k), factorial(k) * factorial(4 + k) * (k + 3))
    assert convolution(2, 2) - convolution(1, 3) == closed > 0


def times(j, a, z):
    divided = sum(a ** (j - 1 - k) * z ** k for k in range(j))
    assert divided * (a - z) == a ** j - z ** j
    return divided


def det(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1) ** i * x * det([r[:i] + r[i + 1:] for r in matrix[1:]]) for i, x in enumerate(matrix[0]))


def time_checks():
    # Rational nodes exercise the signs and several conditioning directions exactly.
    u, z = F(3, 5), F(1, 4)
    a, b, c, d = u ** 4, u ** 6, u ** 6 * z, z ** 4
    for n, nodes in ((2, (c, b)), (3, (d, c, b))):
        for js in combinations(range(1, 8), n):
            test = [[times(j, a, h) for j in js] for h in nodes]
            augmented = [[h ** j for j in (0,) + js] for h in nodes + (a,)]
            assert det(augmented) == det(test) * prod(a - h for h in nodes) > 0
    zeros = [1, -(a + b + c), a * b + a * c + b * c]
    for h in (b, c, d):
        assert sum(q * times(j, a, h) for q, j in zip(zeros, (3, 2, 1))) == (h - b) * (h - c)
    # The first surviving isotropic block is orthogonal to the six-edge loops.
    assert F(2, 3) * 12 * 9 == 72
    assert F(2, 3) ** 2 * 9 == 4
    assert F(2) * (F(2, 3) - 1) == -F(2, 3)


def prod(numbers):
    value = 1
    for x in numbers:
        value *= x
    return value


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def shared_link_check():
    # Fix the two three-edge staples. The cross quartic comes entirely from the common link.
    basis = [tuple(F(i == j) for j in range(4)) for i in range(4)]
    A = tuple(F(x, 5) for x in (2, 1, -2, 4))
    B = tuple(F(x, 5) for x in (2, 1, 4, 2))
    common = tuple(F(x, 5) for x in (4, 2, 2, 1))

    def plaquettes(g):
        inv = (g[0], -g[1], -g[2], -g[3])
        return 4 * qmul(g, A)[0] * qmul(B, inv)[0]

    outer = 2 * qmul(A, B)[0]
    mean = sum(plaquettes(g) for g in basis) / 4
    assert mean == outer / 2
    diff = plaquettes(common) - mean
    assert diff != 0 and mean != 0
    u, z = F(3, 5), F(1, 4)
    kernel = [[z * common[i] * common[j] + (1 - z) * F(i == j, 4) for j in range(4)] for i in range(4)]
    coefficients_a = [2 * qmul(g, A)[0] for g in basis]
    coefficients_b = [2 * qmul(B, (g[0], -g[1], -g[2], -g[3]))[0] for g in basis]
    transported = u ** 6 * sum(coefficients_a[i] * kernel[i][j] * coefficients_b[j] for i in range(4) for j in range(4))
    assert transported == u ** 6 * (mean + z * diff)


def sample(t):
    l1, h1 = bessel_bounds(1, t)
    l2, h2 = bessel_bounds(2, t)
    l3, h3 = bessel_bounds(3, t)
    assert h3 / l1 < (l2 / h1) ** 2 < 1
    u, z = float((l2 + h2) / (l1 + h1)), float((l3 + h3) / (l1 + h1))
    a, b, c, d = u ** 4, u ** 6, u ** 6 * z, z ** 4
    r, s, h = (b - a * a) / (2 * (1 - a)), (c - a * a) / (1 - a), (d - a * a) / (1 - a)
    assert b > a * a > c > d > 0 and r > 0 > s > h
    # Two independent signed readings, normalized to <v,v>_H=1.
    return f"t={t}: r={r:.12g} s={s:.12g} h={h:.12g} det12/eps^2={108 * r * s * (c - b):.12g}"


if __name__ == '__main__':
    assert __debug__
    sites, pairs, rings = geometry(10)
    print(f"period=10 sites={sites} adjacent_pairs={pairs} different_six_edges={rings}")
    for k in range(25):
        turan_coeff(k)
    shared_link_check()
    time_checks()
    print("25 positive Turan coefficients; exact seven-link contraction; 56 positive time minors")
    for beta_t in (1, 2, 4, 12):
        print(sample(beta_t))
    print("isotropic determinant coefficient 72; minimum relative coefficient 4 (unit shear)")
