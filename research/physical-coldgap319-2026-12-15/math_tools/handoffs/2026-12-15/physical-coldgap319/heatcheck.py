"""Finite algebra checks for Q1–8 and M1–7, independent of Wilson inputs."""

from fractions import Fraction as F
from itertools import product
from math import atan2, cos, gcd, hypot, pi, sin, sqrt
from random import Random

rng = Random(393)


def tilted_holder():
    count = 0
    for size in (4, 7, 13):
        for t in range(2, 10):
            for _ in range(18):
                weights = [rng.randrange(1, 20) for _ in range(size)]
                x = [F(rng.randrange(1, 16), 8) for _ in range(size)]
                selected = [i for i, y in enumerate(x) if y >= 1]
                weight = sum(weights)
                mass = sum(weights[i] for i in selected)
                lower = sum(weights[i] * x[i] for i in selected)
                first = sum(w * y for w, y in zip(weights, x))
                last = sum(w * y**t for w, y in zip(weights, x))
                assert first**t <= weight ** (t - 1) * last
                assert lower**t <= mass ** (t - 1) * last
                count += 1
    return count


def rayleigh():
    count = 0
    for R, g0, slope, other, coupling in product(
        [1, 3, 8, 10], [3, 4, 8], range(-2, 3), range(-2, 3), range(5)
    ):
        # The norm of J is at most 6.  Check the Schur complement of
        # bound*I - (R J - G) with exact rational arithmetic.
        g = F(g0 * 6 * R)
        upper = R * slope + F(R * R * coupling**2, g - 12 * R)
        d0, d1 = upper - R * slope, upper + g - R * other
        assert min(d0, d1) >= 0
        assert d0 * d1 >= (R * coupling) ** 2
        count += 1
    for t in (16, 64, 256, 1024):
        g = t**2 * sqrt(t)
        r, R = t, t * t

        def extra(u):
            return 2 * u * u / (hypot(g, 2 * u) + g)

        defect = (r * extra(R) - R * extra(r)) / (R - r)
        assert 0.8 < defect * g / (r * R) <= 1
        count += 1
    return count


def quotient_lattice():
    count = 0
    T = F(721, 9)
    for n in range(2, 52):
        for b in range(1, n):
            if gcd(b, n) != 1:
                continue
            l = pow(b, -1, n)
            s = (1 - l * b) // n
            for x, c, d in ((F(3, 4), -3, 7), (F(11, 12), 3, -4), (F(1), 0, 0)):
                col1 = [x, b * T / n, F(c, n), F(d, n)]
                col2 = [0, T, 0, 0]
                spatial = [n * u - b * v for u, v in zip(col1, col2)]
                time = [l * u + s * v for u, v in zip(col1, col2)]
                assert spatial == [n * x, 0, c, d]
                assert time == [l * x, T / n, F(l * c, n), F(l * d, n)]
                assert n * s + b * l == 1
                assert spatial[0] * time[1] == x * T
                assert [(s * u + b * v) for u, v in zip(spatial, time)] == col1
                assert [(-l * u + n * v) for u, v in zip(spatial, time)] == col2
                count += 1
    # Primitive and nonprimitive longitudinal characters upon averaging.
    for n in range(2, 30):
        for b in range(1, n):
            d = gcd(b, n)
            assert 2 <= n // d <= n and gcd(b // d, n // d) == 1
            count += 1
    return count


def rectangle_growth():
    count = 0
    for _ in range(1600):
        a = F(rng.randint(1, 2**18))
        b = F(rng.randint(1, 2**8))
        U, V = max(a, b), min(a, b)
        R = U / V
        assert R <= U * V
        seen_balanced, expense, steps = False, F(0), 0
        while U > 4:
            assert U >= V >= 1
            ratio = U / V
            if ratio <= 4:
                seen_balanced = True
            else:
                assert not seen_balanced
                expense += ratio
            U, V = sorted([U * rng.randint(1, 3) / 4, V], reverse=True)
            steps += 1
            assert U * V <= a * b * F(3, 4) ** steps
        assert expense <= 4 * R
        assert 1 <= V <= U <= 4
        count += 1
    return count


def angular_harmonic_measure():
    count = 0
    for j in range(1, 120):
        angle = pi * j / 240
        z = complex(cos(angle), sin(angle))

        def measure(w):
            value = (1 + w**2) / (1 - w**2)
            return 2 * atan2(value.imag, value.real) / pi

        assert abs(measure(z) - 1) < 1e-12
        for k in range(1, 51):
            w = z * k / 100
            assert 0 <= measure(w) <= 4 * w.real * w.imag
            count += 1
    return count


def finite_inversion():
    # In (M2), use toy distributions on the full finite group with a
    # platform and arbitrary horizontal masses.  Compare by discrete sums.
    count = 0
    for n in [2, 3, 5, 7]:
        values = {(j, u, v): rng.randint(-11, 17)
                  for j, u, v in product(range(n), repeat=3)}
        h = 8
        roots = [complex(cos(2 * pi * i / n), sin(2 * pi * i / n))
                 for i in range(n)]
        coeff = {(b, c, d): sum(w * roots[(b*j + c*u + d*v) % n]
                                   for (j, u, v), w in values.items()) - h
                 for b, c, d in product(range(1, n), range(n), range(n))}
        for (j, u, v), weight in values.items():
            predicted = sum(val * roots[(-b*j - c*u - d*v) % n]
                            for (b, c, d), val in coeff.items()) / n**3
            marginal = sum(values[(s, u, v)] for s in range(n)) - h * (u == v == 0)
            residual = weight - h * (j == u == v == 0) - marginal / n
            assert abs(residual - predicted) < 1e-10
            count += 1
    return count


if __name__ == "__main__":
    totals = {}
    for check in (tilted_holder, rayleigh, quotient_lattice, rectangle_growth,
                  angular_harmonic_measure, finite_inversion):
        totals[check.__name__] = check()
    print(totals)
    print("total", sum(totals.values()))
