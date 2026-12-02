"""Exact spatial colouring and periodic centre-sign covariance checks for SU(2)."""

from fractions import Fraction as Q
from itertools import combinations, product
from decimal import Decimal, localcontext
from math import exp, log, pi

from scalar.strong_layers import SHIFTS, edges_of_face


def column_colour(site, axis):
    """Dual covering colour of a positively oriented spatial link."""
    for colour, shift in enumerate(SHIFTS):
        x, y, z = ((a - b) % 2 for a, b in zip(site, shift))
        if ((axis == 0 and (y, z) == (0, 1))
                or (axis == 1 and (x, z) == (0, 0))
                or (axis == 2 and (x, y) == (1, 1))):
            return colour
    raise ValueError("Invalid axis.")


def spatial_check(length):
    if length < 4 or length % 2:
        raise ValueError("Use an even spatial side of at least four.")
    sites = tuple(product(range(length), repeat=3))
    selected = {(x, i) for x in sites for i in range(3) if column_colour(x, i) == 0}
    assert len(selected) == 3 * length**3 // 4
    touching = {}
    for x in sites:
        degree = 0
        for i in range(3):
            left = list(x)
            left[i] = (left[i] - 1) % length
            degree += int((x, i) in selected) + int((tuple(left), i) in selected)
        assert degree in (0, 2)
        for axes in combinations(range(3), 2):
            edges = edges_of_face(x, axes, length)
            assert len({column_colour(*e) for e in edges}) == 4
            chosen, = (e for e in edges if e in selected)
            for e in edges:
                if e != chosen:
                    touching.setdefault(e, set()).add(chosen)
    assert all(len(neighbours) == 4 for neighbours in touching.values())
    upper = ((0, 1, 1), 0)
    lower = ((0, length - 1, 1), 0)
    assert column_colour(*upper) == column_colour(*lower) != 0
    if length >= 6:
        assert touching[upper] & touching[lower] == {((0, 0, 1), 0)}
    return len(selected)


SPINS = (-1, 1)
SITE = ((-1, -1), (1, 1))
BOND = ((1, -1), (-1, 1))


def sign_trace(field_odds, bond_odds, insertions=()):
    """Exact ring trace. Input exp(2H_t), exp(2J_t); a Fraction gives a rational result."""
    if len(field_odds) != len(bond_odds) or not field_odds:
        raise ValueError("Nonempty site and bond arrays must have equal lengths.")
    matrices = {}
    for t, observable in insertions:
        if not 0 <= t < len(field_odds):
            raise ValueError("Insertion time outside the ring.")
        matrices.setdefault(t, []).append(observable)
    accum = ((Q(1), Q(0)), (Q(0), Q(1)))
    for t, (field, bond) in enumerate(zip(field_odds, bond_odds)):
        if field <= 0 or bond <= 0:
            raise ValueError("All Boltzmann odds must be positive.")
        weight = [[bond, 1], [field, field * bond]]
        for observable in matrices.get(t, ()):
            for i, j in product(range(2), repeat=2):
                weight[i][j] *= observable[i][j]
        accum = tuple(tuple(sum(accum[i][k] * weight[k][j] for k in range(2))
                            for j in range(2)) for i in range(2))
    return accum[0][0] + accum[1][1]


def sign_covariance(field_odds, bond_odds, first, second):
    z = sign_trace(field_odds, bond_odds)
    mixed = sign_trace(field_odds, bond_odds, (first, second))
    left = sign_trace(field_odds, bond_odds, (first,))
    right = sign_trace(field_odds, bond_odds, (second,))
    return (mixed * z - left * right) / z**2


def check_sign_ring():
    bonds = list(map(Q, (3, 7, 2, 4, 5, 2, 3, 4)))
    fields = list(map(Q, (1, "2/3", 5, "1/2", 2, "3/4", 4, 1)))
    first, second = ((1, SITE), (5, BOND))
    totals = [Q(0)] * 4
    for spin in product(range(2), repeat=len(bonds)):
        weight = Q(1)
        for i, (u, v) in enumerate(zip(fields, bonds)):
            weight *= u**spin[i] * v**(spin[i] == spin[(i + 1) % len(spin)])
        f, g = SPINS[spin[1]], SPINS[spin[5]] * SPINS[spin[6]]
        for j, value in enumerate((1, f, g, f * g)):
            totals[j] += weight * value
    z, f, g, fg = totals
    exact = (z * fg - f * g) / z**2
    assert exact == sign_covariance(fields, bonds, first, second)
    zero_field = [Q(1)] * len(bonds)
    for distance in range(1, len(bonds)):
        arcs = []
        for piece in (bonds[:distance], bonds[distance:]):
            contraction = Q(1)
            for v in piece:
                contraction *= (v - 1) / (v + 1)
            arcs.append(contraction)
        a, b = arcs
        assert sign_covariance(zero_field, bonds, (0, SITE), (distance, SITE)) == (a + b) / (1 + a * b)
    return exact


def main():
    for length in (4, 6, 8, 10):
        print("L", length, "eliminated spatial columns", spatial_check(length))
    print("periodic conditional sign site-bond covariance", check_sign_ring())
    slope = 11 / (3 * pi**2)
    print("SU(2) beta slope", slope, "physical decay exponent", 1 - 2 * slope)
    with localcontext() as context:
        context.prec = 70
        for n in (10**4, 10**8, 10**12):
            x = Decimal.from_float(exp(-2 * slope * log(n)))
            rate = (1 + x).ln() - (1 - x).ln()
            assert 2 * x < rate < 2 * x / (1 - x**2)
            print("1/a", n, "-log(q)/a", float(n * rate))


if __name__ == "__main__":
    main()
