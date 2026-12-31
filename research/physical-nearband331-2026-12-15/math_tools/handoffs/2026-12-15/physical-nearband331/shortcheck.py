"""Finite checks of the divisor inversion and the short real interval argument."""

from collections import Counter
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm, prod


def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


def mobius(n):
    sign = 1
    for p in range(2, n + 1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign *= -1
    return sign


def ramanujan(n, r):
    return sum(d * mobius(n // d) for d in divisors(gcd(n, r)))


def arithmetic(count):
    for q in range(1, 41):
        for r in range(q):
            for n in range(1, 13):
                expected = ramanujan(n, r) if q % n == 0 else 0
                actual = sum(
                    gcd(m, q) * mobius(n // m)
                    for m in divisors(n) if r % gcd(m, q) == 0
                )
                assert actual == expected
                for degree in (1, 2, 5):
                    factors = (
                        F(gcd(m, q) * mobius(n // m), (m * (n // m)) ** degree)
                        for m in divisors(n) if r % gcd(m, q) == 0
                    )
                    assert sum(factors) == F(expected, n**degree)
                count["D2-D3"] += 1
            assert sum(ramanujan(d, r) for d in divisors(q)) == (q if r == 0 else 0)
            count["D2 inverse"] += 1
    for cutoff in range(2, 10):
        step = factorial(cutoff)
        for n in range(1, 20):
            seq = [1 + step * (n + j) for j in range(1, n + 1)]
            assert lcm(*seq) * factorial(n - 1) >= prod(seq) >= 2**n * factorial(n - 1)
            count["D9 lcm"] += 1
        for j in range(1, 8):
            ell = 1 + step * j
            # Include q sharing factors with ell.
            for q in (1, 2, 3, 4, 15, ell, 2 * ell):
                for r in (0, 1, q - 1):
                    lift = r + q * (ell - 1)
                    for d in range(1, cutoff + 1):
                        assert (q * ell % d == 0) == (q % d == 0)
                        if q % d == 0:
                            assert ramanujan(d, lift) == ramanujan(d, r)
                    count["D7-D8 lifts"] += 1


def change_basis(count):
    length, time = F(29, 7), F(13, 4)
    psi, marks = (F(-1, 3), F(7, 11)), (-5, 4)
    for q in range(2, 52):
        for p in range(1, q):
            a, d = p // gcd(p, q), q // gcd(p, q)
            inv = pow(a, -1, d)
            b = (inv * a - 1) // d
            temporal = (time, length * F(a, d), *((x + j) * F(a, d) for x, j in zip(psi, marks)))
            spatial = (0, length, *psi)
            t_new = tuple(inv * x - b * y for x, y in zip(temporal, spatial))
            s_new = tuple(d * x - a * y for x, y in zip(temporal, spatial))
            assert inv * a - b * d == 1
            assert s_new == (d * time, 0, *(a * j for j in marks))
            assert t_new == (
                inv * time, length / d,
                *((x + inv * a * j) / d for x, j in zip(psi, marks))
            )
            assert s_new[0] * t_new[1] == length * time
            count["D4-S5 basis"] += 1


def evaluate(coeffs, x):
    result = F(0)
    for c in reversed(coeffs):
        result = result * x + c
    return result


def binomial_and_taylor(count):
    for m in range(2, 9):
        b = 24 * m
        coefficients = [0] * (b + 1)
        for j in range(m, b + 1):
            coefficients[j] = (-1)**(j - m) * comb(b, j) * comb(j - 1, m - 1)
        assert sum(abs(c) for c in coefficients) <= 3**b
        for i in range(17):
            x = F(i, 16)
            value = evaluate(coefficients, x)
            direct = 1 - sum(comb(b, k) * x**k * (1 - x)**(b-k) for k in range(m))
            assert value == direct and 0 <= value <= 1
            if x >= F(1, 4):
                assert 1 - value <= F(1, 3**m)
            for v in range(1, 1 + m // 2):
                assert value <= F(comb(b, v), comb(m, v)) * x**v <= (96 * x)**v
            count["S4 binomial"] += 1
    for q in range(1, 10):
        for r in range(q):
            for degree in (1, 3, 6):
                terms = [
                    (F(ramanujan(d, r), q), F(s, d * (d + 8)))
                    for d in divisors(q) for s in (-1, 2, 3)
                ]
                coeffs = [0] + [
                    sum(w * z**j for w, z in terms) / factorial(j)
                    for j in range(1, 1 + degree)
                ]
                assert evaluate(coeffs, 0) == 0
                for y in (F(1), F(3, 2), F(2)):
                    direct = sum(
                        w * (sum((y*z)**j / factorial(j) for j in range(degree + 1)) - 1)
                        for w, z in terms
                    )
                    assert evaluate(coeffs, y) == direct
                count["S5 Taylor"] += 1


def kernel_and_extension(count):
    for exponent in range(2, 14):
        rho = F(1, 2**exponent)
        b = 1024 * 2**exponent
        for power in (1, 2, 3, 6, 12, 25, 61):
            n = b * power
            assert (1 - F(b**2, 2 * n**2))**power >= F(1, 2)
            for ratio in (F(1, 16), F(1, 8), F(3, 8), F(1, 2), F(1), F(1, rho)):
                d = rho * ratio
                assert F(22, 7) / (b * d) <= 1 / (8 * (1 + ratio))
                count["S7 kernel"] += 1
    for degree in range(1, 12):
        for scale in (2, 3, 10, 101, 4096):
            nodes = [1 + F(i, scale * degree) for i in range(degree+1)]
            weights = [
                prod(-x / (y - x) for x in nodes if x != y) for y in nodes
            ]
            assert sum(abs(v) for v in weights) <= F((4 * degree * scale)**degree, factorial(degree))
            for j in range(1 + degree):
                assert sum(w * y**j for w, y in zip(weights, nodes)) == int(j == 0)
                count["S9 extrapolation"] += 1
            assert max(abs((1-y)**degree) for y in nodes) == F(1, scale**degree)
        for t in (1, 3, 7, 18, 67):
            k = degree + 1
            d = t + 5
            b = t + k * d + 3
            a = b * degree + b + 4
            assert b > d and a > b + 2
            assert b * degree - a < -2 and b * degree + t + k * (d-b) < -2
            count["S16 powers"] += 1


def hermite(nodes, tau, k):
    """Confluent Newton coefficients with all positive derivatives set to zero."""
    if not nodes:
        return [F(0)]
    xs = [x for x in sorted(nodes) for _ in range(2 * k)]
    layer = [F(int(x > tau)) for x in xs]
    divided = [layer[0]]
    for d in range(1, len(xs)):
        layer = [
            (layer[i+1]-layer[i]) / (xs[i+d]-xs[i]) if xs[i+d] != xs[i] else F(0)
            for i in range(len(layer)-1)
        ]
        divided.append(layer[0])
    coeffs = [divided[-1]]
    for xi, c in reversed(list(zip(xs[:-1], divided[:-1]))):
        coeffs = [c - xi*coeffs[0]] + [
            coeffs[j-1] - xi*coeffs[j] for j in range(1, len(coeffs))
        ] + [coeffs[-1]]
    return coeffs


def hermite_checks(count):
    for nodes in (
        (), (F(0),), (F(1, 2),), (F(-1), F(1)),
        (F(-1), F(0), F(1)), (F(-1, 8), F(-1, 9), F(1, 7), F(1, 6)),
        (F(-1), F(1, 3), F(1, 3) + F(1, 10**12), F(1, 3) + F(1, 10**13)),
        tuple(F(j, 8) for j in range(-2, 3)),
        tuple(F(j, 8) for j in range(-3, 4)),
    ):
        n = len(nodes)
        grid = [F(-1, 4) + F(i, 2 * max(1, n)) for i in range(n+1)]
        def product_at(t):
            return prod((abs(t-x) for x in nodes), start=F(1))
        tau = max(grid, key=product_at)
        lower = product_at(tau)
        assert lower >= F(factorial(n), (4 * max(n, 1))**n)
        delta = lower / (2**(n+1))
        assert all(abs(x-tau) >= 2 * delta for x in nodes)
        count["S11 threshold"] += 1
        for k in (1, 2, 3, 5):
            p = hermite(nodes, tau, k)
            assert len(p) <= max(1, 2 * k * n)
            for x in nodes:
                derivative = p
                for j in range(2*k):
                    assert evaluate(derivative, x) == int(j == 0 and x > tau)
                    derivative = [index * c for index, c in enumerate(derivative)][1:]
                    count["S12 derivatives"] += 1
            points = (
                [F(j, 5) for j in range(-12, 13)] +
                [F(4), F(5), tau, tau + delta/2, tau - delta/2] +
                [x + direction*F(1, 10**15) for x in nodes for direction in (-1, 1)]
            )
            for xi in points:
                err = abs(evaluate(p, xi) - int(xi > tau))
                assert err <= (16 * delta**(-2*k - 1) + 1) * product_at(xi)**(2*k)
                count["S12 error"] += 1
            masses = [product_at(v)**2 for v in points[::8]]
            assert sum(x**k for x in masses) <= sum(masses)**k
            count["S15 moments"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions are required")
    results = Counter()
    for check in (arithmetic, change_basis, binomial_and_taylor, kernel_and_extension, hermite_checks):
        check(results)
    for key, value in results.items():
        print(f"{key}  {value}")
    print(f"total  {sum(results.values())}")
