"""Exact finite checks for Grid.md. Run with python3 -IB gridcheck.py."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt, lcm, prod

cases = Counter()


def verify(name, condition):
    if not condition:
        raise AssertionError(name)
    cases[name] += 1


@lru_cache(None)
def divisors(n):
    return tuple(j for j in range(1, n + 1) if n % j == 0)


def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def quotient_monic(a, b):
    """Long division in ascending powers."""
    a = trim(list(a))
    assert b[-1] == 1
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        j = len(a) - len(b)
        q[j] = a[-1]
        for i, value in enumerate(b):
            a[j + i] -= q[j] * value
        trim(a)
    return q, a


@lru_cache(None)
def cyclotomic(q):
    a = [-1] + [0] * (q - 1) + [1]
    for d in divisors(q)[:-1]:
        a, rest = quotient_monic(a, cyclotomic(d))
        assert not rest
    return tuple(a)


@lru_cache(None)
def ramanujan(d, r):
    return d * int(r % d == 0) - sum(
        ramanujan(e, r % e) for e in divisors(d)[:-1]
    )


def geometry():
    for j in range(2, 36):
        for p in range(1, j):
            if gcd(p, j) != 1:
                continue
            u = pow(p, -1, j)
            v = (1 - p * u) // j
            for omega in ((F(1, 3), F(-5, 7)), (F(8, 11), F(2, 9))):
                t, y = F(37, 5), F(10**4, 3)
                e = (t, F(p, j) * y, *omega)
                f = (0, y, 0, 0)
                a = tuple(u * x + v * z for x, z in zip(e, f))
                c = tuple(j * x - p * z for x, z in zip(e, f))
                verify("basis", u * p + v * j == 1 and a[1] == y / j
                       and c[1] == 0 and c[0] * a[1] == y * t
                       and all(a[h] == F(u, j) * c[h] for h in (0, 2, 3))
                       and c[2:] == tuple(j * w for w in omega))


D, R = 5, factorial(5)
rows = ((0, 0), (1, 0), (2, -6), (12, 0), (30, 60), (15, -45))
platform = F(10**90 * 7 + 1, 7)
common = F(11, 13)
zero_heat = platform + common - 3
pollution = platform + common - zero_heat


def row_term(row, j):
    if j > D or any(x % j for x in row):
        return 0
    return 10**5 if j == 1 else 2 * j + 1


@lru_cache(None)
def small(row, q):
    return tuple(j for j in range(1, D + 1)
                 if q % j == 0 and all(x % j == 0 for x in row))


def projected(row, q, r):
    total = sum(ramanujan(j, r % j) * row_term(row, j) for j in small(row, q))
    return total + q * pollution * int(row == (0, 0) and r % q == 0)


def fourier():
    for row, q in product(rows, range(1, 23)):
        for r in range(q):
            # Direct character sum in Q[z]/Phi_q. Full platform is kept until projection.
            a = [F(0)] * q
            for h in range(q):
                j = q // gcd(h, q)
                weight = row_term(row, j)
                if row == (0, 0):
                    weight += platform + common - zero_heat
                a[-h * r % q] += weight
            a[0] -= projected(row, q, r)
            verify("full_fourier", not quotient_monic(a, cyclotomic(q))[1])
            if row != (0, 0):
                g = gcd(q, R, *row)
                verify("small_gcd", projected(row, q, r) == projected(row, g, r % g)
                       and (r % g or projected(row, q, r) >= row_term(row, 1)))
            for ell in (1, 7, 11, 49):
                assert gcd(ell, R) == 1
                sample = {0, ell // 2, ell - 1}
                if ell <= 11:
                    sample = range(ell)
                for j in sample:
                    child = projected(row, q * ell, r + q * j)
                    correction = (q * pollution * (ell * int(j == 0) - 1)
                                  if row == (0, 0) and r == 0 else 0)
                    verify("lift", child - projected(row, q, r) == correction)
    # Pure repetition in the finite divisor equations can remove the odd class.
    for d in range(1, 21):
        verify("signed_example", d + ramanujan(2, 1) * d == 0
               and d + ramanujan(2, 0) * d == 2 * d)


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return trim(result)


def value(a, x):
    result = 0
    for c in reversed(a):
        result = result * x + c
    return result


def chebyshev(n):
    a, b = [1], [0, 1]
    for _ in range(1, n):
        c = [0] + [2 * x for x in b]
        for j, x in enumerate(a):
            c[j] -= x
        a, b = b, c
    return b


def tests():
    for m in range(6, 31):
        h, n = 3 * m // 2, m // 3
        binomial = [0] * (h + 1)
        for j in range(m, h + 1):
            for k in range(h - j + 1):
                binomial[j + k] += comb(h, j) * comb(h - j, k) * (-1)**k
        p = chebyshev(n)
        p[0] += 1
        p = [F(x, 2) for x in p]
        w = multiply(binomial, p)
        w = multiply(w, w)
        verify("degree", all(x == 0 for x in w[:2 * m])
               and len(w) <= 4 * m + 1 and sum(map(abs, w)) <= 3**(4 * m))
        for x in (F(0), F(1, 20), F(3, 4), F(19, 20), F(1), F(21, 20), F(3, 2)):
            b = sum(comb(h, j) * x**j * (1 - x)**(h-j) for j in range(m, h + 1))
            test = value(w, x)
            verify("square", b == value(binomial, x)
                   and test == (b * value(p, x))**2 and test >= 0)
            if x <= 1:
                v = m // 2
                verify("tails", 0 <= test <= b <= comb(h, v) * x**v / comb(m, v)
                       <= (3 * x)**v and
                       (x < F(19, 20) or (1 - b)**2 <= F(2**(2*h), 20**m)))


def divisibility():
    for r in (6, 24, 120, 720):
        for count in range(1, 14):
            ls = [1 + r * (count + j) for j in range(1, count + 1)]
            cumulative, increments = 1, []
            for x in ls:
                new = lcm(cumulative, x)
                increments.append(new // cumulative)
                cumulative = new
            verify("lcm", cumulative * factorial(count - 1) >= prod(ls)
                   >= 2**count * factorial(count - 1))
            for mask in range(1 << min(count, 9)):
                used = [i for i in range(count) if mask & (1 << (i % 9))]
                b = prod(increments[i] for i in used)
                chosen = lcm(*(ls[i] for i in used))
                verify("increment", chosen % b == 0)
    for ell in range(2, 42):
        for total in range(1, 83):
            # Two thresholds can have a very large common prefix.
            prefix = 10**80 + 3
            low = [prefix + j**2 for j in range(ell)]
            moved = [0] * ell
            for j in range(total):
                moved[(j*j + 7*j) % ell] += 1
            high = [a + b for a, b in zip(low, moved)]
            d = sum(abs(ell * (b - a) - total) for a, b in zip(low, high))
            t = total % ell
            verify("integer_distance", d >= ell * min(t, ell - t)
                   and (not t or d >= ell))


def differences():
    for r in (1, 6, 24, 120, 720):
        size = (128 * r)**2
        for a in (size, size + 13, 3 * size, size**2 // 7, size**2):
            den = (64 * r)**2 * a
            h = r * (1 + isqrt((size**3 - 1) // den))
            verify("rounding", (64 * h)**2 * a >= size**3 >= (32 * h)**2 * a)
            lo = (size // 2 // r) * r + 1
            hi = (3 * size // 4 - 1) // r * r + 1
            for start in (lo, lo + r, hi - r, hi):
                b = [F(a, start + i * h) for i in range(3)]
                diff = b[0] - 2 * b[1] + b[2]
                dist = [abs(y - round(y)) for y in b]
                verify("second_difference", start + 2 * h <= size
                       and F(1, 2048) <= diff <= F(1, 64)
                       and diff == F(2 * a * h**2, prod(start + i*h for i in range(3)))
                       and diff <= dist[0] + 2 * dist[1] + dist[2])
            if r == 1:
                ls = range(size // 2, size + 1)
                d = sum(min(a % x, (-a) % x) for x in ls)
                verify("mean", d * 32768 >= size * len(ls))


def groups():
    # Same weights are used for all p, including p dividing d or q.
    for q, d in ((7, 7), (11, 3), (3, 5)):
        primes = (3, 5, 7)
        length = prod(primes)
        for r in (0, q - 1):
            for a in range(d):
                ks = [r + q * (a + d * i) for i in range(-length // 2, -length // 2 + length)]
                values = {k: F(1, length) + F((k % 5) - 2, 10**40) for k in ks}
                parts = {}
                for p in primes:
                    for j in range(p):
                        group = [k for k in ks if ((k-r)//q - a - j*d) % (d*p) == 0]
                        parts[p, j] = group
                        verify("groups", len(group) == length // p
                               and abs(sum(values[k] for k in group) - F(1, p)) < F(1, 10**35))
                seen = set()
                for choices in product(range(3), repeat=len(primes)):
                    c = Counter(k for p, j in zip(primes, choices)
                                for i in range(j) for k in parts[p, i])
                    key = tuple(c[k] for k in ks)
                    weight = sum(c[k] * values[k] for k in c)
                    target = sum(F(j, p) for j, p in zip(choices, primes))
                    verify("vectors", key not in seen and abs(weight - target) < F(1, 10**34))
                    seen.add(key)


if __name__ == "__main__":
    for check in (geometry, fourier, tests, divisibility, differences, groups):
        check()
    print("Grid504", sum(cases.values()), "exact cases")
    for name, number in cases.items():
        print(name, number)
