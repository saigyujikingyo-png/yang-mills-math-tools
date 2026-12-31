"""Finite algebra for Stratum.md. Run with python3 -IB stratumcheck.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isclose, pi
from pathlib import Path
import re


def polynomial(roots):
    """Monic coefficients in descending order, including repeated roots."""
    coefficients = [F(1)]
    for root in roots:
        coefficients = multiply(coefficients, [F(1), -root])
    return coefficients


def multiply(left, right):
    result = [F(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return result


def difference_checks():
    # e^{h lambda_i} are rational. Both the volume roots and the plateau
    # are removed in taking the second difference in (4).
    tests = 0
    for d, n, start, step in product(range(1, 6), range(2, 13), range(1, 5), range(1, 6)):
        roots = [F(n, 3), F(1, 2), F(3, 2), F(2, 3)] + [F(1)] * n
        top = F(n + 8)
        platform = 10**80 + F(7, 11)

        def residual(time):
            ordinary = platform + sum(r**time for r in roots + [top] * d)
            return ordinary - platform - d * top**time

        end = start + 2 * step
        lhs = residual(start) - 2 * residual(start + step) + residual(end)
        assert lhs == sum(r**end * (1 - r**-step) ** 2 for r in roots)
        assert lhs > 0
        tests += 1
    return tests


def power_checks():
    # A multiplicity at the highest exponent survives each one-copy deletion.
    tests = 0
    for mults in product(range(4), repeat=4):
        roots = sorted([r for r, n in enumerate(mults, 2) for _ in range(n)], reverse=True)
        for x, t in ((3, 5), (4, 9), (7, 11)):
            current = sum((r**x) ** t for r in roots)
            assert current == sum((r**t) ** x for r in reversed(roots))
            for i, r in enumerate(roots):
                assert r ** (x * t) <= current <= (len(roots) - i) * r ** (x * t)
                current -= r ** (x * t)
                assert current == sum(v ** (x * t) for v in roots[i + 1 :])
                tests += 1
            assert current == 0
    return tests


GAMMA = F(7, 4)
LOSS = F(1, 5)


def single(z):
    return GAMMA / z**4 - LOSS


def pair(y, z):
    return GAMMA / (y * z) ** 2 - LOSS


def branch_checks():
    tests = 0
    near = [F(8, 9), F(1), F(9, 8)]
    for k, b in product(range(4), repeat=2):
        if not k + b:
            continue
        d = 2 * k + b
        rank = 3 * (d - k)
        assert rank >= max(3, 3 * k)
        for dimensions in product(near, repeat=3):
            plane = [single(z) for z in dimensions for _ in range(k)]
            pairs = [pair(y, z) for y, z in combinations(dimensions, 2) for _ in range(b)]
            spectrum = plane + pairs
            assert min(spectrum) > 0 and len(spectrum) == rank
            individual = polynomial(spectrum)
            combined = [F(1)]
            for y, z in combinations(dimensions, 2):
                line = [single(y), single(z)] * k + [pair(y, z)] * b
                assert len(line) == d
                assert not (Counter(line) - Counter(spectrum))
                combined = multiply(combined, polynomial(line))
            # Each of the three single-variable factors was counted twice.
            assert combined == multiply(individual, polynomial(plane))
            if len(set(dimensions)) == 3:
                a, mid, c = sorted(dimensions)
                if k:
                    assert single(a) > single(mid) > single(c)
                else:
                    assert pair(a, mid) > pair(a, c) > pair(mid, c)
            if len(set(dimensions)) == 2:
                repeated, unique = [v for v, _ in Counter(dimensions).most_common()]
                if k:
                    assert spectrum.count(single(repeated)) >= 2 * k
                    assert spectrum.count(single(unique)) >= k
                else:
                    assert spectrum.count(pair(repeated, unique)) == 2 * b
                    assert spectrum.count(pair(repeated, repeated)) == b
            tests += 1
    return tests


def pressure_checks():
    grid = [F(1, 3), F(2, 3), F(1), F(4, 3), F(3, 2), F(2), F(3)]
    tests = 0
    for use_single, use_pair in ((False, True), (True, False), (True, True)):

        def value(*dimensions):
            values = [F(0)]
            if use_single:
                values.extend(single(z) for z in dimensions)
            if use_pair:
                values.extend(pair(y, z) for y, z in combinations(dimensions, 2))
            return max(values)

        for size in range(3):
            for rest in product(grid, repeat=size):
                reference = value(*rest)
                for x, y in combinations(grid, 2):
                    lhs = x**2 * (value(x, *rest) - reference)
                    rhs = y**2 * (value(y, *rest) - reference)
                    assert lhs >= rhs >= 0
                    tests += 1
    return tests


def crossing_checks():
    # Real scale in #319 Exchange I. gamma = pi/12 here, not the toy scale above.
    gamma = pi / 12
    loss = gamma - 1 / 24
    scales = {m: ((gamma - 1 / m) / loss) ** 0.25 for m in range(24, 57)}

    def density(y, z):
        return gamma / (y * z) ** 2 - loss

    for m, u in scales.items():
        assert isclose(u**4 * density(u, u), 1 / m, rel_tol=1e-13)
        assert 1 <= u < (gamma / loss) ** 0.25
        assert m * (gamma - loss * (u - 1e-6) ** 4) > 1
        assert m * (gamma - loss * (u + 1e-6) ** 4) < 1
    tests = 0
    for a, b, c in combinations(scales.values(), 3):
        first, second, third = density(a, b), density(a, c), density(b, c)
        assert first > second > third > 0
        assert isclose(first - second, gamma / a**2 * (b**-2 - c**-2), abs_tol=1e-14)
        assert isclose(second - third, gamma / c**2 * (a**-2 - b**-2), abs_tol=1e-14)
        tests += 1
    return tests


def slope_checks():
    # Exact trace identity in (8a) and the obstruction for the #324 example.
    tests = 0
    for k in range(1, 5):
        for values in product((4, 5, 8), repeat=k):
            matrices = [[v if i == j else 0 for i in range(3) for v in values] for j in range(3)]
            for left, right in combinations(matrices, 2):
                trace_square = sum((a + b) ** 2 for a, b in zip(left, right))
                assert trace_square == 2 * sum(v**2 for v in values)
                assert sum(a * b for a, b in zip(left, right)) == 0
                tests += 1

    # D_i=4 v_i v_i^t (in units c=1). For the nonorthogonal example
    # each pair violates the necessary sum-of-squares identity by 800.
    columns = [(2, 1, 1), (1, 2, 1), (1, 1, 2)]
    for left, right in combinations(columns, 2):
        defect = 0
        for i, j in product(range(3), repeat=2):
            a, b = 4 * left[i] * left[j], 4 * right[i] * right[j]
            defect += (a + b) ** 2 - a**2 - b**2
        assert defect == 800
        tests += 1
    return tests


def local_links():
    document = Path(__file__).with_name("Stratum.md")
    body = document.read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)]+\.md)\)", body)
    assert links
    for path in links:
        assert (document.parent / path).is_file(), path
    for opening, closing in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert body.count(opening) == body.count(closing)
    return len(links)


if __name__ == "__main__":
    for check in (
        difference_checks,
        power_checks,
        branch_checks,
        pressure_checks,
        crossing_checks,
        slope_checks,
        local_links,
    ):
        print(check.__name__, check())
