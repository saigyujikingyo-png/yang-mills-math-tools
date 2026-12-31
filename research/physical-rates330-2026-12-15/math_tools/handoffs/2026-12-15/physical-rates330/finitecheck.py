"""Finite algebra and quadrature checks for Finite.md and Model.md. Python 3 stdlib."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import cos, cosh, exp, expm1, fsum, hypot, log, log1p, pi, sinh, sqrt
from random import Random


def convex_checks():
    """Exact finite differences, weights, and the two branches of the log trace."""
    checks = 0
    for n in range(2, 25):
        x = Fraction(n)
        for c in (Fraction(1), Fraction(3, 2), Fraction(2)):
            minus = (1 - 1 / x) ** 8 / c
            plus = (1 + 1 / x) ** 8 * c
            assert minus * plus == (1 - 1 / x**2) ** 8 <= 1 - 1 / x**2
            checks += 1
        for base in (2, 3, 7):
            second = sum(coef * Fraction(1, base ** (n + j))
                         for j, coef in ((-1, 1), (0, -2), (1, 1)))
            assert second == Fraction((base - 1) ** 2, base ** (n + 1))
            checks += 1
    rng = Random(487)
    for _ in range(200):
        weights = [Fraction(rng.randrange(1, 12), 13) for _ in range(6)]
        nodes = [Fraction(rng.randrange(1, 15), 17) for _ in weights]
        n = rng.randrange(1, 18)
        low, mid, high = [sum(w * z ** j for w, z in zip(weights, nodes))
                          for j in (n - 1, n, n + 1)]
        assert mid**2 <= low * high
        checks += 1
    # Normalize M=1. Positive r must be below mu.
    for i in range(20, 41):
        mu = Fraction(i, 40)
        for j in range(1, i):
            r = Fraction(j, 40)
            c = 1 / r
            p = max(1 - c, 2 - 2 * c * mu)
            assert -r * p == min(1 - r, 2 * mu - 2 * r)
            assert (2 - 2 * c * mu > 1 - c) == (r > 2 * mu - 1)
            checks += 1
    return checks


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def hankel_checks():
    """Exact cancellation at a distant point and finite Hankel complements."""
    checks = 0
    rng = Random(491)
    for _ in range(180):
        far = rng.randrange(3, 16)
        indices = (0, 1, far)
        values = [Fraction(1)] + [Fraction(rng.randrange(0, 90), 17)
                                  for _ in range(2 * far)]
        constant = Fraction(rng.randrange(-20, 20), 11)
        r = values[1]
        coeff = (-r, 1, r - 1)
        total = sum(a * b * (constant + values[j + k])
                    for j, a in zip(indices, coeff) for k, b in zip(indices, coeff))
        formula = (values[2] - r ** 2 + (r - 1) ** 2 * (values[2 * far] - 2 * values[far])
                   + 2 * (r - 1) * (values[far + 1] - values[far]))
        assert total == formula
        checks += 1
        nodes = sorted({Fraction(rng.randrange(1, 14), 15) for _ in range(6)})
        weights = [Fraction(rng.randrange(1, 15), 7) for _ in nodes]
        hist = [sum(w * z**j for w, z in zip(weights, nodes)) for j in range(2 * far + 1)]
        trial = [rng.randrange(-7, 8) for _ in range(3)]
        projected = sum(a * b * hist[i + j]
                        for i, a in enumerate(trial) for j, b in enumerate(trial))
        far_schur = projected - dot(trial, hist[far:far + 3])**2 / hist[2 * far]
        exact_subtraction = projected - weights[-1] * sum(
            a * nodes[-1]**i for i, a in enumerate(trial))**2
        assert far_schur >= 0 and exact_subtraction >= 0
        checks += 2
        # Newton recovery, allowing collisions and either sign of a root.
        roots = [Fraction(rng.randrange(-4, 5), 5) for _ in range(6)]
        scale = Fraction(rng.randrange(1, 6), 7)
        powers = [sum((scale * x)**k for x in roots) for k in range(1, 7)]
        coeff = [Fraction(1)]
        for k in range(1, 7):
            coeff.append(-sum(coeff[k - i] * powers[i - 1] for i in range(1, k + 1)) / k)
        expected = [Fraction(1)]
        for x in roots:
            expected = [a - scale * x * b for a, b in zip(expected + [0], [0] + expected)]
        assert coeff == expected
        checks += 1
    return checks


def lattice_checks():
    """Exact GL(4,Z) actions on all signs and exact occupancy projections."""
    rng = Random(489)
    chars = list(product(range(2), repeat=4))
    checks = 0
    for _ in range(100):
        u = [[int(i == j) for j in range(4)] for i in range(4)]
        for _ in range(7):
            a, b = rng.sample(range(4), 2)
            mult = rng.choice((-2, -1, 1, 2))
            u[a] = [x + mult * y for x, y in zip(u[a], u[b])]
        if rng.randrange(2):
            u[0], u[1] = u[1], u[0]
        transformed = set()
        n = tuple(rng.randrange(-4, 5) for _ in range(4))
        m = [dot(row, n) for row in u]
        for sign in chars:
            sign_prime = tuple(dot(sign, col) % 2 for col in zip(*u))
            transformed.add(sign_prime)
            assert (dot(sign, m) - dot(sign_prime, n)) % 2 == 0
            checks += 1
        assert transformed == set(chars)
        checks += 1
    # The momenta below are recorded in half-units.
    labels = ((0, 0, 0), (1, 0, 0), (-1, 1, 0), (0, 0, -1))
    for alpha in product(range(2), repeat=3):
        slots = [tuple(2 * k + a for k, a in zip(p, alpha)) for p in labels]
        seen = set()
        for occ in product(range(4), repeat=len(slots)):
            total = sum(occ)
            projection = Fraction(1 + (-1) ** total, 2)
            assert projection == int(total % 2 == 0)
            checks += 1
            if not projection:
                continue
            p = tuple(dot(occ, row) for row in zip(*slots))
            assert all(j % 2 == 0 for j in p)
            for power in range(1, 6):
                scaled = tuple(power * x for x in occ)
                assert (power, scaled) not in seen
                seen.add((power, scaled))
                assert sum(scaled) % 2 == 0
                assert tuple(dot(scaled, row) for row in zip(*slots)) == tuple(
                    power * j for j in p)
                energy = dot(occ, (7, 9, 10, 11))
                assert dot(scaled, (7, 9, 10, 11)) + 2 <= power * (energy + 2)
                checks += 1
    return checks


# Midpoint quadrature on [-5,5] for the positive mass integrals.
GRID = tuple(((j + 0.5) / 64, cosh((j + 0.5) / 64)) for j in range(-320, 320))


@lru_cache(None)
def gaussian_integral(z, degree):
    return fsum(exp(-degree * x - z * ch) for x, ch in GRID) / 64


def twist_checks():
    """Compare 4D winding logs with oscillator logs at a joint rational seam."""
    mass = 5.0
    time = 5 / 4
    volume = time * 3 / 2
    # Columns in quarter-units. The spatial columns have psi=(1/2,-1/2).
    # The time seam in spatial coordinates is theta=(1/2,1/4,1/2).
    cutoff = 26
    full, spatial = Counter(), Counter()
    for j, k in product(range(-6, 7), range(-9, 10)):
        first_two = (5 * j) ** 2 + (3 * j + 6 * k) ** 2
        if first_two > cutoff**2:
            continue
        for l, n in product(range(-15, 16), repeat=2):
            r2 = first_two + (2 * j + 2 * k + 4 * l) ** 2 + (j - 2 * k + 4 * n) ** 2
            if 0 < r2 <= cutoff**2:
                parity = tuple(x % 2 for x in (j, k, l, n))
                full[r2, parity] += 1
                if j == 0:
                    spatial[r2, parity] += 1

    @lru_cache(None)
    def integral(r2):
        r = sqrt(r2) / 4
        return mass**2 / (8 * pi**2 * r**2) * gaussian_integral(mass * r, 2)

    def winding(values, sign):
        return volume * fsum(
            count * (-1) ** dot(sign, parity) * integral(r2)
            for (r2, parity), count in values.items())

    errors = []
    for sign in product(range(2), repeat=4):
        direct = winding(full, sign)
        ground = winding(spatial, sign)
        eps, a, b, c = [x / 2 for x in sign]
        factors = []
        for k, l, n in product(range(-8, 9), repeat=3):
            p, q, r = k + a, l + b, n + c
            freq = hypot(mass, 2 * pi * (p - q / 2 + r / 2) / 1.5, 2 * pi * q, 2 * pi * r)
            amp = exp(-time * freq)
            phase = 2 * pi * (eps + p / 2 + q / 4 + r / 2)
            factors.append(-0.5 * log1p(-2 * amp * cos(phase) + amp**2))
        errors.append(abs(direct - ground - fsum(factors)))
    assert max(errors) < 1e-9, max(errors)
    return len(errors), max(errors)


@lru_cache(None)
def positive_parts(mass, s):
    """Even and odd longitudinal winding contributions, both positive."""
    even, odd = [], []
    for j in range(1, 11):
        for k, l in product(range(-3, 4), repeat=2):
            a = hypot(mass, 2 * pi * k, 2 * pi * l)
            term = a * gaussian_integral(a * s * j, 1) / (2 * pi * j)
            (odd if j % 2 else even).append(term)
    return fsum(even), fsum(odd)


def rates_checks():
    checks = 0
    for m in (1.0, 1.25, 1.5, 1.75, 2.0):
        mass = 2.0
        for s in (8, 16, 32, 64):
            common = sum(positive_parts(mass, s))
            even, odd = positive_parts(m, s)
            leading = sqrt(m / (2 * pi * s)) * exp(-m * s)
            assert 0 < even < odd
            assert abs((even + odd) / leading - 1) < 0.5 / (m * s)
            assert abs((even - odd) / leading + 1) < 0.5 / (m * s)
            checks += 3
            for mult in (0.25, 0.5, 0.75):
                r = m * mult
                t = exp(r * s)
                linear, split = t * (common + even), t * odd
                # Stable evaluation of 2 exp(linear) cosh(split) - 2.
                exact = 2 * expm1(linear) + 4 * exp(linear) * sinh(split / 2) ** 2
                second = 2 * linear + linear**2 + split**2
                assert abs(exact - second) <= 2 * (linear + split) * second
                expected = min(mass - r, 2 * m - 2 * r)
                assert abs(-log(exact) / s - expected) <= (log(s) + 3) / s
                checks += 2
    return checks


def main():
    convex = convex_checks()
    hankel = hankel_checks()
    lattice = lattice_checks()
    sectors, error = twist_checks()
    rates = rates_checks()
    print(f"凸性与分段率 {convex}，Hankel 与 Newton {hankel}，换基及投影倍乘 {lattice}")
    print(f"联合缝 {sectors}，长轴展开 {rates}")
    print(f"联合缝对数读数最大绝对差 {error:.3e}")
    print(f"总计 {convex + hankel + lattice + sectors + rates} 组有限检查通过")


if __name__ == "__main__":
    main()
