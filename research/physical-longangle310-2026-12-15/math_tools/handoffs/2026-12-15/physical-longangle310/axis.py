"""Exact finite checks for the three companion notes, using only the standard library."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb, cos, exp, factorial, isclose, log, pi, prod


def diagonal(t, x):
    return t + x, x - t


def add_multiple(col, multiple, src):
    return tuple(u + multiple * v for u, v in zip(col, src))


def geometry():
    checks = 0
    for q in (1, 2, 7, 65, 1003):
        for t in (F(1, 8), F(2, 5), F(2)):
            T = q * t
            for v in (F(0), F(1, 57), F(1, 4)):
                s = t * (1 + v)
                V = 2 * T * (1 + v)
                phi = F(1, 2 * q) / (1 + v) - F(1, q)
                first = diagonal(s, -t * v)
                assert first == (t, V * phi)
                assert add_multiple(diagonal(0, T), -q, first) == (0, V)
                assert s * T == t * V / 2
                assert F(1, q) - F(1, 2 * q) / (1 + v)**2 >= F(1, 2 * q)
                assert F(1, q) / (1 + v)**3 >= F(64, 125 * q)
                h = t * v / (q + 1)
                s, U = t - h, t - 2 * h
                S, V = q * s, 2 * q * s
                first = diagonal(s, h)
                assert first == (t, -U)
                assert add_multiple(diagonal(0, T), -q, first) == (0, V)
                assert add_multiple(diagonal(-S, S), q, diagonal(U, 0)) == diagonal(-q * h, S)
                assert s * T == t * V / 2 and S * U == U * V / 2
                checks += 1
    return checks


def contraction():
    checks = 0
    for u in (1, 2, 4, 7, 25):
        T = u**3
        for j in range(T + 1):
            w = F(j*j, T)
            L = max(u, j)
            ratio = F(2*T - L, L)
            assert L <= T and ratio >= 1
            assert L + ratio * (w + F(1, L)) <= 5 * L
            checks += 1
    return checks


def interpolation():
    for Y in (4, 7, 100, F(37, 4)):
        nodes = (1, 2, 3)
        c = {r: prod(F(Y - j, r - j) for j in nodes if j != r) for r in nodes}
        for k in range(3):
            assert sum(c[r]*r**k for r in nodes) == Y**k
        assert Y**3 - sum(c[r]*r**3 for r in nodes) == prod(Y-j for j in nodes)
    for b in range(16):
        delta = F(1, 2**(b + 3))
        for k in range(b + 2):
            value = sum((-1)**(b-m)*comb(b, m)*(m*delta)**k for m in range(b+1)) / delta**b
            expected = 0 if k < b else factorial(b) if k == b else delta * factorial(b)*comb(b+1, 2)
            assert value == expected


def f(r):
    return r**2*(1-r)**2


def mixed_coefficients():
    roots = [F(-3, 4), F(-2, 5), F(1, 4), F(7, 9), F(1), F(4, 3)]
    platform = F(80231, 7)
    powers = [sum(r**n for r in roots) - platform for n in range(60)]
    count = 0
    for a in range(4):
        explicit = {(0, 0): F(1)}
        for r in roots:
            extended = explicit.copy()
            for (p, q), value in explicit.items():
                for key, factor in (((p+1, q), f(r)), ((p, q+1), f(r)*r**a)):
                    extended[key] = extended.get(key, 0) - value * factor
            explicit = extended
        via_power = {(0, 0): F(1)}
        moments = {}
        for j in range(1, 9):
            for q in range(j+1):
                p = j - q
                P = sum((-1)**l * comb(2*j, l) * powers[2*j + a*q + l] for l in range(2*j+1))
                assert P == sum(f(r)**j * r**(a*q) for r in roots)
                moments[p, q] = comb(j, q)*P
                # Apply z*d/dz + w*d/dw to the formal determinant.
                via_power[p, q] = -sum(value * via_power[p-i, q-k]
                                       for (i, k), value in moments.items()
                                       if i <= p and k <= q) / j
                assert via_power[p, q] == explicit.get((p, q), 0)
                count += 1
    poly = {(0, 0): 1}
    for N in range(1, 37):
        new = {}
        for (a, j), coefficient in poly.items():
            terms = [(a + 1, j, 1)] if a < 3 else [(0, j+1, 1), (3, j, 2), (2, j, -1)]
            for b, k, mul in terms:
                new[b, k] = new.get((b, k), 0) + coefficient * mul
        poly = new
        assert sum(abs(v) for v in poly.values()) <= 4**N
        assert poly.get((0, 0), 0) == 0
        assert sum(poly.get((a, 0), 0) for a in range(1, 4)) == 1
        assert all(r**N == sum(c * r**a * f(r)**j for (a, j), c in poly.items()) for r in roots)
    return count


def multiply(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def traces(A, max_power):
    result = []
    value = A
    for _ in range(max_power):
        result.append(sum(row[i] for i, row in enumerate(value)))
        value = multiply(value, A)
    return result


def determinant(A):
    n = len(A)
    total = 0
    for p in permutations(range(n)):
        inv = sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
        total += (-1)**inv * prod(row[c] for row, c in zip(A, p))
    return total


def circulant():
    for s in range(5, 12):
        # Work with the integer matrix s*A to avoid numerical eigenvalues.
        A = [[1+s*(j == (i+1) % s) for j in range(s)] for i in range(s)]
        raw = [F(value, s**l) for l, value in enumerate(traces(A, 2*s), 1)]
        assert all(x == 2**l - 1 + s*(l % s == 0) and x <= 3**l for l, x in enumerate(raw, 1))
        assert raw[1] - 2*raw[2] + raw[3] == 4
        B = multiply(A, [[s*(i == j)-x for j, x in enumerate(row)] for i, row in enumerate(A)])
        assert F(sum(x*x for row in B for x in row), s**4) == 4 + 2*s
        if s <= 7:
            assert F(determinant(B)**2, s**(4*s)) == 4*s*s


def ising():
    rows = list(product(range(2), repeat=3))
    K = [[2**((a[0] == a[1]) + (a[1] == a[2]) + (a[0] == b[2])
             + sum(u == v for u, v in zip(a, b))) for b in rows] for a in rows]
    moments = traces(multiply(K, K), 7)
    for j in (1, 2):
        height = 2*j
        Z = 0
        for cfg in product(range(2), repeat=3*height):
            equal = 0
            for x, y in product(range(3), range(height)):
                spin = cfg[x*height+y]
                equal += spin == cfg[x*height+(y+1) % height]
                equal += spin == cfg[((x+1) % 3)*height + (y - (x == 2)) % height]
            Z += 2**equal
        assert Z == moments[j-1]
    minor = determinant([[moments[i+j] for i in range(4)] for j in range(4)])
    assert minor == -13242633412213403353674618118626219255039995601676664832
    return minor


def spectator():
    cases = 0
    for q in (F(1, 3), F(2, 7)):
        for u in (F(1), F(-1), q, F(7, 5)):
            def pochhammer(n):
                return prod(1-q**(2*j) for j in range(1, n+1))
            for n in range(1, 8):
                lhs = prod((1+u*q**(2*r-1))*(1+q**(2*r-1)/u) for r in range(1, n+1))
                rhs = sum(u**l * q**(l*l) * pochhammer(2*n)
                          / (pochhammer(n+l)*pochhammer(n-l)) for l in range(-n, n+1))
                assert lhs == rhs
                cases += 1

    def H(a):
        return exp(pi*a/12) / prod(1-exp(-2*pi*j*a) for j in range(1, 181))

    def original(a, v=0):
        return H(a)*sum(exp(-pi*a*m*m)*cos(2*pi*m*v) for m in range(-100, 101))

    def dual(a, v=0):
        return H(1/a)*sum(exp(-pi*(l-v)**2/a) for l in range(-100, 101))

    count = 0
    for T, x, y, z in ((1, 1, 1, 1), (4, 1, 1, 1), (3, 1.2, 1.5, 0.75),
                       (6, 1.25, 1, 0.75), (2, 0.75, 1.25, 1.5)):
        a, b = x*y*z/T, x/(T*y*z)
        for theta in (F(0), F(1, 3), F(7, 20), F(1, 64), F(3, 7)):
            values = []
            for read in (original, dual):
                total = (H(a)-exp(pi*a/12))*sum(exp(-pi*a*s*s) for s in range(-25, 26))*read(b)
                total += exp(pi*a/12)*sum(exp(-pi*a*s*s)*read(b, float(2**abs(s)*theta % 1))
                                           for s in range(-25, 26))
                values.append(total)
            assert isclose(*values, rel_tol=1e-11, abs_tol=1e-11)
            assert 0 <= values[1] <= original(a)*original(b)*(1+1e-11)
            count += 1
    assert original(1) < 2 and original(16) > 12
    assert log(2)**2/(4*pi) < pi/12
    return cases, count


if __name__ == "__main__":
    print("Basis pairs", geometry())
    print("Low-window bounds", contraction())
    interpolation()
    print("Moment cancellation and forward differences passed")
    print("Mixed coefficients", mixed_coefficients())
    circulant()
    print("Cyclic model and exact filtered mass passed")
    print("Helical Ising Hankel determinant", ising())
    print("Finite theta identities and spectator readings", spectator())