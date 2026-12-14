"""Finite rational checks for the two positive transfers, spectral weights and cone."""
from fractions import Fraction as F
from math import comb, gcd, lcm
from pathlib import Path
import re


def geometry():
    cases = wrong_volume = omitted = 0
    for Y in [F(1), F(5, 2)]:
        for Z in [F(2), F(11, 7)]:
            for b, c in [(F(1, 2), F(2, 3)), (F(3, 4), F(1, 5)),
                         (F(0), F(1, 3)), (F(0), F(0))]:
                d = lcm(b.denominator, c.denominator)
                for L, T in [(F(1), F(48)), (F(59), F(1)), (F(2), F(13, 3))]:
                    for X in (F(1), F(3, 7)):
                        for q in [d, d * 2, d * 5]:
                            t = L * T * X / (2 * q)
                            for k in range(-2, 5):
                                v = t * k / 2
                                s, u = t + v, 2 * t + v
                                x = q * u / (L * T)
                                assert s + t == u and s - t == v
                                assert L * x - q * u / T == 0
                                assert L * x - q * v / T == L * X
                                assert (q * b).denominator == (q * c).denominator == 1
                                assert u * X == 2 * t * x
                                assert t / T * L * x * Y * Z == u / T * L * X * Y * Z / 2
                                wrong_volume += (t * x != u * X)
                                omitted += (b != 0 or c != 0)
                                assert X ** 2 * u ** 2 / (x ** 2 * t ** 2) == 4
                                assert u ** 2 + v ** 2 == 2 * (t ** 2 + s ** 2)
                                cases += 1
    assert cases == wrong_volume and omitted * 4 == 3 * cases
    return cases, wrong_volume, omitted


def angular():
    cases = signs = 0
    for den in range(1, 18):
        for num in range(-den + 1, 3 * den + 1):
            z = F(num, den)
            w = (z - 1) / (z + 1)
            assert (1 + w) / (1 - w) == z
            assert (1 + w * w) * (1 + z) ** 2 == 2 * (1 + z * z)
            square = z * z / (1 + z * z) ** 2
            if z:
                assert square == (1 / z) ** 2 / (1 + (1 / z) ** 2) ** 2
            for a, b in [(F(1), F(1)), (F(3), F(-4)), (F(5, 7), F(0))]:
                diag = a / 4 + b / 16 - b * w * w / (4 * (1 + w * w) ** 2)
                assert a + b * square == 4 * diag
                cases += 1
    for n in range(4, 21):
        for b in [-3, -2, -1, 1, 2, 3]:
            r = 1 - F(1, n)
            k = r * r / (1 - r * r) ** 2
            original, diagonal = -b * k, F(b, 4) * k
            assert (original < 0) != (diagonal < 0)
            signs += 1
    return cases, signs


def differences():
    cases = 0
    # Laurent coefficient of (2-X-1/X)^j
    coeff = {0: 1}
    for j in range(1, 17):
        coeff = {r: 2 * coeff.get(r, 0) - coeff.get(r - 1, 0) - coeff.get(r + 1, 0)
                 for r in range(-j, j + 1)}
        for l, value in coeff.items():
            assert value == (-1 if l % 2 else 1) * comb(2 * j, j + l)
        for k in range(2 * j):
            assert sum(v * l ** k for l, v in coeff.items()) == 0
            cases += 1
        from math import factorial
        assert sum(v * l ** (2 * j) for l, v in coeff.items()) == (-1) ** j * factorial(2 * j)
    return cases


def shells():
    # Pythagorean masses make all E-p boundaries rational.
    cases = wrong = 0
    for k in range(1, 14):
        for d in range(1, 12):
            p, r = F(k * k - d * d, 2 * d), F(k * k + d * d, 2 * d)
            a = F(k * k)
            assert r * r == p * p + a
            for width in (F(1, 9), F(1, 2), F(1), F(7)):
                E = r + width
                integrated = width ** 2 + 2 * r * width
                assert integrated == E * E - p * p - a
                # Dropping the continuum above the curve gives the wrong invariant.
                wrong += (2 * r * width != E * E - p * p - a)
                assert 2 * width + 2 * r == 2 * E
                cases += 1
    assert wrong == cases
    return cases, wrong


def mobius(n):
    value, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            value *= -1
        p += 1
    return -value if n > 1 else value


def divisors():
    cases = wrong = 0
    for d in range(1, 100):
        for m in range(0, 110):
            div = [r for r in range(1, d + 1) if gcd(m, d) % r == 0]
            cd = sum(r * mobius(d // r) for r in div)
            assert abs(cd) <= d
            value = sum(F(mobius(d // r), r ** 3 * (d // r) ** 4) for r in div)
            assert value == F(cd, d ** 4)
            wrong += (value != F(cd, d ** 3))
            cases += 1
    assert wrong > 0
    return cases, wrong


def density():
    values = []
    for k in range(81):
        velocity = F(5, 16) * (F(5, 2*k+1) - F(6, 2*k+3) + F(1, 2*k+5))
        assert velocity == F(comb(k+3, 3), comb(2*k+5, 5))
        values.append(velocity)
    assert values[:3] == [F(1), F(4, 21), F(5, 63)]
    return len(values), *values[:3]


def three_dimensions():
    # A radial speed density proportional to 3-|v|^2 on the three-ball.
    # Normalizing cancels both the polar 4*pi and all overall spectral constants.
    cases = 0
    mass = 3 * F(1, 3) - F(1, 5)
    for k in range(81):
        projection = (3 * F(1, 2*k + 3) - F(1, 2*k + 5)) / ((2*k+1) * mass)
        assert projection == F(comb(k+3, 3), comb(2*k+5, 5))
        cases += 1
    # For q(a)=a, (D44) is the derivative of B*(B^2-p^2)^2 on B>|p|.
    for m in range(24):
        p = F(m, 11)
        for n in range(1, 24):
            E = p + F(n, 13)
            a = E*E - p*p
            assert a*a + 4*E*E*a == 5*E**4 - 6*p*p*E*E + p**4
            cases += 1
    return cases


def references():
    base = Path(__file__).parent
    labels, links = [], 0
    for name in ("README.md", "THRESHOLD.md", "POINT.md", "WINDING.md", "THREE.md"):
        body = (base / name).read_text(encoding="utf-8")
        for link in re.findall(r"\]\(([^)]+)\)", body):
            assert (base / link.split("#")[0]).is_file(), link
            links += 1
        labels += list(map(int, re.findall(r"\\tag\{D(\d+)\}", body)))
    assert labels == list(range(1, 45)), labels
    return len(labels), links


if __name__ == "__main__":
    print("basis / wrong area / spectator wraps", *geometry())
    print("angular identities / opposite sign witnesses", *angular())
    print("central differences", differences())
    print("mass shells / deleted continuum failures", *shells())
    print("divisor coefficients / wrong scale failures", *divisors())
    print("velocity moments / first three", *density())
    print("three-dimensional projection and mass density", three_dimensions())
    print("formula tags / local references", *references())
    print("all finite checks passed")

