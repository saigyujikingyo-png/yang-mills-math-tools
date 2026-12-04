"""Finite geometry, Haar moments, endpoint projections and certified Bessel ratios."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod


def geometry(length, times):
    sizes = (times, length, length, length)
    sites = list(product(*(range(n) for n in sizes)))

    def shift(site, axis):
        result = list(site)
        result[axis] = (result[axis] + 1) % sizes[axis]
        return tuple(result)

    loops = {}
    for t, x, y, z in sites:
        if t or z not in (1, 2):
            continue
        for axis, transverse in ((1, y), (2, x)):
            loops[((t, x, y, z), axis)] = (axis, z, transverse)
    colours = {row: (row[0], (row[1] + row[2]) % 2) for row in loops.values()}
    assert Counter(colours.values()) == {
        (axis, parity): length for axis in (1, 2) for parity in (0, 1)
    }
    assert set(Counter(loops.values()).values()) == {length}

    pair = {((0, 0, 0, z), 1) for z in (1, 2)}
    incidence = Counter()
    for site in sites:
        for i, j in combinations(range(4), 2):
            face = ((site, i), (shift(site, i), j), (shift(site, j), i), (site, j))
            hits = [e for e in face if e in loops]
            assert len({colours[loops[e]] for e in hits}) == len(hits)
            for axis in (1, 2):
                same_axis = [e for e in hits if e[1] == axis]
                if len(same_axis) == 2:
                    assert same_axis[0][0][axis] == same_axis[1][0][axis]
                    assert colours[loops[same_axis[0]]] != colours[loops[same_axis[1]]]
            overlap = frozenset(pair.intersection(face))
            if overlap:
                incidence[overlap] += 1
    assert incidence[frozenset(pair)] == 1
    assert all(incidence[frozenset([e])] == 5 for e in pair)
    print(f"geometry L={length}, N={times}: {len(colours)} loops, 4 colours, pair 5+5+1")


def flat_pair():
    # Signed coordinate axes of S^3 reproduce Haar moments of degree at most 2.
    nodes = [tuple(sign * (j == i) for j in range(4))
             for i in range(4) for sign in (-1, 1)]
    ez = ezs = ez2 = 0
    for g, h in product(nodes, repeat=2):
        z = sum(x * y for x, y in zip(g, h))
        s = 5 * g[0] + 5 * h[0] + z
        ez += z
        ezs += z * s
        ez2 += z * z
    assert ez == 0 and Q(ezs, 64) == Q(ez2, 64) == Q(1, 4)
    beta = Q(1, 1024)
    radius = 11 * beta
    inv_exp_lower = 1 - radius
    lower = (beta / 4 - radius**2 / (2 * inv_exp_lower)) * inv_exp_lower
    upper_full_colour = (6 * beta / 4)**2
    assert lower == Q(771, 4194304) > upper_full_colour == Q(9, 4194304)
    assert sum(g[0]**2 for g in nodes) == 2
    print(f"positive-beta adjacent pair: singlet >= {lower}, squared ratio <= {upper_full_colour}")


def finite_channels():
    epsilon = Q(1, 3)
    for prior in (Q(1, 5), Q(1, 2), Q(7, 8)):
        weights = {-1: 1 - prior, 1: prior}
        hs_square = 0
        expected_square = 0
        source_mean = sum(weights[s] * s for s in weights)
        for h in (-1, 1):
            densities = {s: 1 + h * s * epsilon for s in weights}
            marginal = sum(weights[s] * densities[s] for s in weights)
            variance = sum(weights[s] * (densities[s] - marginal)**2 for s in weights)
            posterior = sum(weights[s] * (s - source_mean) * densities[s] for s in weights)
            hs_square += variance / (2 * marginal)
            expected_square += posterior**2 / (2 * marginal)
        explained = expected_square / (1 - source_mean**2)
        assert explained == hs_square <= epsilon**2
        if prior == Q(1, 2):
            assert explained == epsilon**2
    print("fibrewise posterior comparison: exact for the balanced binary channel")


def two_ends():
    r = Q(1, 2)
    states = list(product((-1, 1), repeat=5))
    weights = {
        path: Q(1, 2) * prod((1 + r * x * y) / 2 for x, y in zip(path, path[1:]))
        for path in states
    }
    assert sum(weights.values()) == 1

    def predict(values, indices):
        total, moment = defaultdict(Q), defaultdict(Q)
        keys = {path: tuple(path[i] for i in indices) for path in states}
        for path, weight in weights.items():
            key = keys[path]
            total[key] += weight
            moment[key] += weight * values[path]
        return {path: moment[key] / total[key] for path, key in keys.items()}

    g = {path: path[3] for path in states}
    f = predict(g, [2])
    f_old, f_new = predict(f, [0, 4]), predict(f, [0, 2, 4])
    g_old, g_new = predict(g, [0, 4]), predict(g, [0, 2, 4])
    gain_f = gain_g = lag_cost = average_cost = 0
    for path, weight in weights.items():
        x, y = path[2], path[4]
        assert f[path] == r * x
        assert g_new[path] == r * (x + y) / (1 + r**2)
        df, dg = f_new[path] - f_old[path], g_new[path] - g_old[path]
        assert df == (1 + r**2) * dg
        gain_f += weight * df**2
        gain_g += weight * dg**2
        lag_cost += weight * (x - path[3])**2
        average_cost += weight * (x - Q(path[1] + path[3], 2))**2
    assert gain_f == Q(25, 16) * gain_g > 0
    assert lag_cost == 2 * (1 - r)
    assert average_cost == (1 - r) * (3 - r) / 2
    print(f"two true endpoints: increments {gain_f} and {gain_g}, ratio {gain_f/gain_g}")


def bessel_interval(order, argument, terms=45):
    term = (argument / 2)**order / factorial(order)
    total = term
    for j in range(1, terms + 1):
        term *= (argument / 2)**2 / (j * (order + j))
        total += term
    next_ratio = (argument / 2)**2 / ((terms + 1) * (order + terms + 1))
    assert 0 < next_ratio < 1
    return total, total + term * next_ratio / (1 - next_ratio)


def two_line_bound(q):
    return (1 + 18*q + 42*q**2 + 18*q**3 + q**4) / (1 - q)**6 - 1


def character_budget():
    numerator = (1, 18, 42, 18, 1)
    for degree in range(25):
        expansion = sum(c * comb(degree - j + 5, 5) for j, c in enumerate(numerator)
                        if j <= degree)
        shell = sum((n + 1)**2 * (m + 1)**2 for n in range(degree + 1)
                    for m in range(degree + 1) if max(n, m) == degree)
        assert expansion == shell == (degree + 1)**3 * (2 * (degree + 1)**2 + 1) // 3
    beta = Q("2.299188")
    one_lo, one_hi = bessel_interval(1, 6 * beta)
    two_lo, two_hi = bessel_interval(2, 6 * beta)
    lo, hi = Q("0.89339493594314"), Q("0.89339493594315")
    assert lo < two_lo / one_hi <= two_hi / one_lo < hi
    limits = {4: (15016, 15017), 6: (1661, 1662), 32: (0, Q(".793")),
              64: (0, Q(".01776")), 96: (0, Q(".000480"))}
    for length, (minimum, maximum) in limits.items():
        lower, upper = two_line_bound(lo**length), two_line_bound(hi**length)
        assert minimum < lower <= upper < maximum
        print(f"two lines beta={float(beta)}, L={length}, G={float(upper):.12g}")


if __name__ == "__main__":
    geometry(4, 4)
    geometry(6, 4)
    flat_pair()
    finite_channels()
    two_ends()
    character_budget()
