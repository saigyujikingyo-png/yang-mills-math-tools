"""Half-period trace and absolute block powers on the archived Wilson box."""

import csv
import gzip
import json
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path

from scalar.half_period_star import DATA, raw_loss


HERE = Path(__file__).parent
EXPANSION = HERE / "mixed_paired_expansion_data"


def archive_lower(name):
    record = json.loads((EXPANSION / name).read_text(), parse_float=D)
    return record["union_lower"]


def star_lower():
    bounds = []
    for shift in (0, 3):
        chains = []
        for chain in range(8):
            with gzip.open(DATA / f"seam{shift}_chain{chain}.csv.gz", "rt") as stream:
                next(stream)
                rows = list(csv.DictReader(stream))
            assert len(rows) == 12
            chains.append(sum(map(raw_loss, rows)) / len(rows))
        bounds.append((prod(chains) / 100) ** (D(1) / 8))
    return min(bounds[0], sum(bounds) / 2)


def multiplet_ratio(purity, count):
    count = D(count)
    return (1 - purity) / (
        count * purity + (count**2 * purity - count * (1 - purity)).sqrt()
    )


def rational_box_check(purity, shift, endpoints):
    purity, shift = F(purity), F(shift)
    top, mass, odd16, odd32, block, four = map(F, endpoints)
    vacuum = F("0.78800140316")
    assert vacuum > F(1, 2) and (2 * vacuum - 1)**2 <= 2 * purity - 1
    cost = (1 - shift) / vacuum
    assert top >= cost / 2
    assert top >= cost or (1 + 6 * top**2) / (1 + 6 * top)**2 <= purity
    for steps, upper in ((16, odd16), (32, odd32)):
        assert upper**6 >= (2 * cost)**6 * top ** (steps - 6)
    assert block**6 >= (2 * cost)**3 * top
    assert four**3 >= (2 * cost)**6 * top**2
    z = (1 - top) / (1 + top)
    log_lower = 2 * sum(z**(2 * j + 1) / (2 * j + 1) for j in range(100))
    assert F(2, 3) * log_lower > mass


def wilson_box():
    purity = archive_lower("sewn.json")
    vacuum = (1 + (2 * purity - 1).sqrt()) / 2
    odds = (1 - vacuum) / vacuum
    loss = star_lower()
    seed = (1 - loss) * (1 + odds ** (D(8) / 3))
    assert D("0.98920747") < seed < D("0.98920748")
    print("joint star loss, four-block seed, absolute block norm")
    print(loss, seed, seed ** (D(1) / 4))
    displayed = {
        "axis.json": (".038481902", "2.17171", ".000643732", ".000000108657",
                      ".222595", ".00245505"),
        "axis_repeat.json": (".03405267015", "2.25323", ".000243651", ".000000029683",
                             ".148577", ".000487301"),
    }
    for name, endpoints in displayed.items():
        shift = archive_lower(name)
        rational_box_check(purity, shift, endpoints)
        cost = (1 - shift) / vacuum
        top = max(min(cost, multiplet_ratio(purity, 6)), cost / 2)

        def odd(n):
            return 2 * cost * top ** (D(n) / 6 - 1)

        absolute = odd(8).sqrt()
        print(name, "shift lower, top (six steps), gap / Tc")
        print(shift, top, -D(2) / 3 * top.ln())
        print("signed 16, signed 32, absolute block norm, absolute four blocks")
        print(odd(16), odd(32), absolute, absolute**4)
        assert absolute < (D(".223") if name == "axis.json" else D(".149"))


def matrix_multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def matrix_power(a, n):
    result = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        result = matrix_multiply(result, a)
    return result


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def signed_block_check():
    # The odd matrix is a Gram matrix plus I/8. Its entrywise modulus has a
    # negative eigenvalue, while both blocks of the double cover are positive.
    vectors = ((1, 0), (1, 1), (0, 1), (-1, 1))
    odd = [[u[0]*v[0] + u[1]*v[1] + F(int(i == j), 8)
            for j, v in enumerate(vectors)] for i, u in enumerate(vectors)]
    even = [[2 + 5 * int(i == j) for j in range(4)] for i in range(4)]
    absolute = [[abs(x) for x in row] for row in odd]
    assert sum((-1)**(i+j) * absolute[i][j] for i, j in product(range(4), repeat=2)) < 0
    # Loop integrals, including an odd number of blocks, use the matrix with
    # entrywise moduli. Its fourth moment bounds its higher Schatten norms.
    def traces(a, j):
        return trace(matrix_power(a, j))

    fourth = traces(absolute, 4)
    for j in range(4, 12):
        assert traces(odd, j) < traces(absolute, j)
        assert traces(absolute, j) ** 4 <= fourth**j
        assert F(traces(absolute, j), traces(even, j)) ** 4 <= F(fourth, 13**4) ** j
    # A last arc two unit steps thick has kernel |O^2| when the other arcs
    # have length one. This also checks that entrywise absolute and power differ.
    last = [[abs(x) for x in row] for row in matrix_power(odd, 2)]
    assert last != matrix_power(absolute, 2)
    for j in (4, 5, 6):
        residual = trace(matrix_multiply(matrix_power(absolute, j), last))
        assert traces(odd, j + 2) <= residual
        assert F(residual, traces(even, j + 2)) ** 4 <= F(fourth, 13**4) ** j


def momentum_check():
    # Enumerate full signed-permutation orbits on the actual size-six grid.
    momenta = list(product(range(6), repeat=3))
    def label(v):
        return tuple(sorted(min(j, 6 - j) for j in v))

    for k in momenta:
        orbit = [v for v in momenta if label(k) == label(v)]
        cost = sum((F(0), F(1, 2), F(3, 2), F(2), F(3, 2), F(1, 2))[v[0]] for v in orbit)
        if k[0] in (1, 5):
            assert len(orbit) >= 6 and cost >= 1
        elif k[0] == 3:
            assert cost >= 2
    for side in (4, 8, 12, 16, 20, 24):
        assert all((-j) % side != j for j in range(1, side, 2))
    assert -3 % 6 == 3
    for rel in (F(1, 100), F(1, 50), F(1, 20)):
        ratio_purity = (1 + 6 * rel**2) / (1 + 6 * rel) ** 2
        assert ratio_purity > F(1, 2)
        ratio = multiplet_ratio(D(ratio_purity.numerator) / ratio_purity.denominator, 6)
        assert abs(ratio - D(rel.numerator) / rel.denominator) < D("1e-55")


def quarter_spectrum_check():
    plus = [F(1), F(1, 4), F(1, 5), F(1, 9)]
    minus = [F(1, 3), F(1, 3), F(1, 11), F(1, 11)]
    def z(spectrum, t):
        return sum(x**t for x in spectrum)

    purity = z(plus, 2) / z(plus, 1)**2
    short = z(minus, 1) / z(plus, 1)
    for q in range(2, 12):
        actual = z(minus, q) / z(plus, q)
        assert actual <= short * (short / (2 * purity)) ** (q - 1)
        assert actual <= 2 * (z(minus, 1) / 2) ** q
    # With two equal odd levels and a single even level the bounds are attained.
    for q in (2, 3, 8):
        assert 2 * F(1, 3)**q == (2 * F(1, 3))**q / 2**(q - 1)


def obstruction():
    side = 64
    group = side**3
    q = F(side**2 - 1, side**2)
    u = (1 - q) / 2
    dimension = (2 * side**2)**8
    v = u / dimension
    assert 0 < v < u < 1 - q

    def ratio(s):
        odd = group // 2 * (q**s + (dimension - 1) * v**s)
        even = 1 + (group // 2 - 1) * q**s + (dimension - 1) * u**s
        even += (group // 2 - 1) * (dimension - 1) * v**s
        return odd / even

    assert all(ratio(s) < F(1, 10**10) for s in range(1, 5))
    assert ratio(side) > F(999999, 1000000)
    print("full cubic translation counterexample, four steps and full period")
    print(float(ratio(4)), float(ratio(side)))


def strong_box():
    # The referenced absolute cluster bound applies to every nonzero shift.
    n, side = 4, 8
    tube = D(128) * D(1).exp() * (D(".001").exp() - 1)
    area = D(n * side**3) / 4 * tube ** (4 * n)
    top = (area / 2) / (2 * (-2 * area).exp())
    print("beta=.001, L=8, upper r(4), r(8), r(16)")
    print(area / 2, 2 * top**2, 2 * top**4)

    def exp_upper(x, order):
        term = total = F(1)
        for j in range(1, order + 1):
            term *= x / j
            total += term
        return total + term * x / (order + 1) / (1 - x / (order + 2))

    tube_upper = 128 * exp_upper(F(1), 25) * (exp_upper(F(1, 1000), 8) - 1)
    area_upper = F(n * side**3, 4) * tube_upper ** (4 * n)
    top_upper = area_upper / 4 * exp_upper(2 * area_upper, 4)
    assert area_upper / 2 < F("0.00001190655")
    assert 2 * top_upper**2 < F("7.0890e-11")
    assert 2 * top_upper**4 < F("2.5127e-21")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 70
        signed_block_check()
        momentum_check()
        quarter_spectrum_check()
        obstruction()
        strong_box()
        wilson_box()
