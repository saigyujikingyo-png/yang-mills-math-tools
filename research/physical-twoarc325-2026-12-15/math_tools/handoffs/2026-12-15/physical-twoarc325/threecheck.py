"""Exact finite checks for Three.md. No assertion tests Wilson dynamics or spectral limits."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, lcm
from pathlib import Path


def comb(*terms):
    return tuple(sum(a * v[i] for a, v in terms) for i in range(len(terms[0][1])))


def diag(v):
    return v[0] + v[1], v[1] - v[0], *v[2:]


def ordinary(v):
    return (v[0] - v[1]) / F(2), (v[0] + v[1]) / F(2), *v[2:]


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def finite_groups():
    total = 0
    # A cyclic projection of each character must see a small but nonzero frequency.
    # The two CRT idempotents model restrictions of discontinuous rational characters.
    for c2, c3 in ((64, 81), (128, 81), (128, 243)):
        q = c2 * c3
        e2 = c3 * pow(c3, -1, c2)
        e3 = c2 * pow(c2, -1, c3)
        assert (e2 + e3) % q == 1
        for chars in ((e2, e3), (3, e2), (5, e3), (e2 + 2 * e3, 2 * e2 - e3)):
            for B in (4, 5, 6, 7):
                fiber = sum(gcd(m, q) for m in chars)
                if fiber * B ** len(chars) >= q:
                    continue
                boxes = defaultdict(list)
                for a in range(q):
                    boxes[tuple((m * a % q) * B // q for m in chars)].append(a)
                box = max(boxes.values(), key=len)
                assert len(box) > fiber
                g = next(a - box[0] for a in box
                         if all(m * (a - box[0]) % q for m in chars))
                order = q // gcd(g, q)
                N = (order - 1) // 2
                assert 2 * N < order
                mass = sum(range(1, len(chars) + 1))
                z = 10 ** 250 + mass
                captured = F()
                for weight, m in enumerate(chars, 1):
                    angle = F(g * m, q) % 1
                    j = min(angle, 1 - angle) * order
                    assert j.denominator == 1 and 0 < j <= N and j * B < order
                    coeff = 1 - j / (N + 1)
                    assert 1 - F(2, B) <= coeff <= 1
                    captured += weight * coeff ** 2
                assert 0 <= z - 10 ** 250 - captured <= 4 * F(mass, B)
                total += 1
    return total


def small_angle(U, V, h):
    assert V > 0 and h
    n = V / U

    def value(k):
        return (k + k / (1 - 2 * k * h)) / 2

    lo, hi = ceil(n / 2), int(2 * n)
    assert value(lo) < n + 2 <= value(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if value(mid) < n + 2:
            lo = mid
        else:
            hi = mid
    k = hi
    Q = value(k)
    t = V / Q
    assert n + 2 <= Q <= n + 4
    z1 = (Q - k) / 2
    z2 = z1 - (1 if z1 > 0 else -1) * ceil(2 * abs(z1) + 1)
    assert z1 * z2 < 0 and 1 + abs(z1) <= abs(z2) <= 2 + abs(z1)
    assert abs(z2) / (abs(z1) + abs(z2)) >= F(1, 2)
    assert 2 * z1 / (Q ** 2 - 4 * z1 ** 2) == h
    checked = 0
    for z in (F(0), z1, z2):
        s = t / (1 - 4 * z ** 2 / Q ** 2)
        hz = 2 * z / (Q ** 2 - 4 * z ** 2)
        A = (s, V * hz, F(0), F(0))
        J = V / (1 + 2 * z / Q)
        B = (-J, J, F(0), F(0))
        assert area(A, B) == s * V
        assert t <= s <= U
        assert ordinary(A)[:2] == (t / (2 * (1 + 2 * z / Q)), t / (2 * (1 - 2 * z / Q)))
        assert ordinary(A)[0] / ordinary(B)[0] == -1 / (2 * Q)
        assert area(ordinary(A), ordinary(B)) == s * V / 2
        for y in (F(3, 4), F(7, 8), F(1)):
            G = (0, 0, y, 0)
            W = comb((1, G), (F(1, 2), B), (F(k, 2), A))
            assert comb((2, W), (-1, B), (-k, A)) == (0, 0, 2 * y, 0)
            if z == 0:
                assert W == ((k - Q) * t / 2, V / 2, y, 0)
            else:
                ki = Q - 2 * z
                assert ki.denominator == 1 and (ki - k) % 2 == 0
                assert comb((1, B), (ki, A)) == (0, V, 0, 0)
                C = comb((1, W), ((ki - k) / 2, A))
                assert C == (0, V / 2, y, 0)
                assert comb((1, A), (-2 * hz, C), (2 * hz, G)) == (s, 0, 0, 0)
            checked += 1
    return checked


def farey_cell(t, N):
    # Return either closed cell when t is a grid node.
    a, b, c, d = 0, 1, 1, 1
    while b + d <= N:
        if (a + c) * t.denominator <= (b + d) * t.numerator:
            a, b = a + c, b + d
        else:
            c, d = a + c, b + d
    assert b * c - d * a == 1 and F(a, b) <= t <= F(c, d)
    return ((a, b), (c, d)) if b > d else ((c, d), (a, b))


def shifts():
    first = second = low = below_two = half = short = nonintegral = 0
    om = F(-3, 11), F(8, 17)
    for Y in (F(4003, 2), F(12013), F(201713)):
        for dv in (-3, 0, 2):
            x = 1 + dv / Y
            for q in (2, 3, 4, 5, 9, 13, 19, 29):
                for p in sorted({1, q - 1, q // 2}):
                    if gcd(p, q) != 1:
                        continue
                    alpha = F(p, q)
                    s = pow(p, -1, q)
                    n = (1 - s * p) // q
                    L = (0, Y, 0, 0)
                    E = (x, Y * alpha, *om)
                    b0 = comb((s, E), (n, L))
                    c0 = comb((q, E), (-p, L))
                    assert comb((1, b0), (-F(s, q), c0)) == (0, Y / q, 0, 0)
                    assert area(b0, c0) == -x * Y
                    first += 1
                    for delta in (F(0), F(1, 100), F(1, 4), F(9, 8), F(2)):
                        theta = alpha + delta / (q * Y)
                        z = theta + x / Y
                        N = ceil(Y / (2 * x)) + 4
                        (l, j), (a, b) = farey_cell(z, N)
                        assert j * 2 > N and F(a, b) != alpha
                        assert b >= Y / (5 * q)
                        assert abs(F(l, j) - z) <= 22 * q / Y ** 2
                        M = min(l, j - l)
                        assert M >= Y / (6 * q)
                        U, V = Y / j, 2 * j * x
                        assert 2 - 30 / Y <= U < 5
                        approx = tuple(F(round(w * j), j) for w in om)
                        assert all(abs(w - t) * 2 * j <= 1 for w, t in zip(approx, om))
                        E = (x, Y * F(l, j) - x, *approx)
                        r = pow(l, -1, j)
                        s = (1 - r * l) // j
                        xi = tuple(r * t for t in approx)
                        A = diag(comb((r, E), (s, L)))
                        C = diag(comb((-j, E), (l, L)))
                        assert A == (U, U - 2 * r * x, *xi)
                        assert C[:2] == (0, V) and all(t.denominator == 1 for t in C[2:])
                        assert area(A, C) == 2 * x * Y
                        C = (0, V, 0, 0)
                        sign = 1 if M == l else -1
                        A0, rem = divmod(r * M - sign, j)
                        assert rem == 0 and gcd(A0, M) == 1
                        beta, alt = U / V - F(r, j), U / V - F(A0, M)
                        assert beta - alt == F(-sign, j * M)
                        Ap = ordinary((U, V * alt, *xi))
                        Cp = ordinary(C)
                        X, S = V / (2 * M), M * U
                        assert Ap == (A0 * X, U - A0 * X, *xi)
                        assert Cp == (-M * X, M * X, 0, 0)
                        c = pow(A0, -1, M)
                        d = (c * A0 - 1) // M
                        B = comb((c, Ap), (d, Cp))
                        H = comb((M, Ap), (A0, Cp))
                        assert B == (X, c * U - X, *(c * t for t in xi))
                        assert H == (0, S, *(M * t for t in xi))
                        assert comb((1, B), (-(c * U - X) / S, H)) == (X, 0, *(X * t / U for t in xi))
                        assert X >= 2 * x and X * S == area(B, H) == x * Y
                        assert all((M * f - sign * t).denominator == 1 for f, t in zip(xi, approx))
                        nonintegral += all(t.denominator > 1 for t in H[2:])
                        second += 1
                        half += q == 2
                        low += sign == -1
                        below_two += U < 2
                        if delta in (0, F(1, 4), F(2)):
                            short += small_angle(U, V, beta - alt)
    assert 0 < below_two <= half and 0 < low < second and nonintegral > 0
    return first, second, half, below_two, nonintegral, short


def triangle():
    # Rational cosine values for a product of cyclic groups of order four.
    def loss(a, b, c):
        return sum(w * (1 - (1, 0, -1, 0)[(a * i + b * j + c * k) % 4])
                   for i, j, k, w in ((0, 0, 0, 10 ** 400), (1, 0, 3, 7),
                                      (1, 2, 2, 1), (2, 3, 1, 11), (3, 2, 1, 2)))

    total = 0
    for a, am, b, c in product(range(4), repeat=4):
        A, B, C = loss(a, b, c), loss(am, b, c), loss(a - am, 0, 0)
        assert (A + B - C) ** 2 <= 4 * A * B
        total += 1
    return total


if __name__ == "__main__":
    paper = Path(__file__).with_name("Three.md").read_text()
    assert all(paper.count(a) == paper.count(b) for a, b in
               ((r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")))
    assert not any(t.endswith("\\") and not t.endswith("\\\\") for t in paper.splitlines())
    print("finite subgroup tests", finite_groups())
    print("first grid, second grid, half-center, U<2, both transverse nonintegral, small-angle readings", shifts())
    print("square root triangle", triangle())
