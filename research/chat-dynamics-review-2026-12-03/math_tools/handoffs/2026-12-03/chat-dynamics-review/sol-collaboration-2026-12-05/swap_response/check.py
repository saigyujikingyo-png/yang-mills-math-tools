#!/usr/bin/env python3
"""Exact finite checks for the swap, orbit drift and fixed-sum review."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import product
import json
from math import factorial
from random import Random


checks = Counter()


def check(condition, label):
    assert condition, label
    checks[label] += 1


def conditional_means(atoms, key, observable):
    totals = defaultdict(lambda: [F(0), F(0)])
    for probability, atom in atoms:
        mass = totals[key(atom)]
        mass[0] += probability
        mass[1] += probability * observable(atom)
    return {label: moment / probability for label, (probability, moment) in totals.items()}


def expected(atoms, observable):
    return sum(prob * observable(atom) for prob, atom in atoms)


def normalize(data):
    total = sum(weight for weight, _ in data)
    return [(weight / total, item) for weight, item in data]


def sum_state(pair):
    return tuple(a + b for a, b in zip(pair[0], pair[1]))


def swap_channel_checks():
    states = tuple(product((-1, 1), repeat=2))
    phi = dict(zip(states, map(F, (2, 3, 5, 7))))
    tilts = ((F(1, 2), F(2)), (F(1), F(3)), (F(3), F(1, 3)))
    terminal_weights = tuple(map(F, (2, 1, 4)))
    atoms = normalize([
        (phi[x] * phi[y] * terminal_weights[z] * tilts[z][0] ** (x[0] + y[0])
         * tilts[z][1] ** (x[1] + y[1]), (x, y, z))
        for x, y, z in product(states, states, range(len(tilts)))
    ])
    terminal_key = lambda a: a[2]
    intermediate = normalize([
        (mass * precision, (*a, coarse))
        for mass, a in atoms
        for coarse, precision in enumerate((F(a[2] + 1, 4), F(3 - a[2], 4)))
    ])
    for values in product(range(-1, 2), repeat=len(states)):
        uncentered = dict(zip(states, map(F, values)))
        center = expected(atoms, lambda a: uncentered[a[0]])
        w = {x: value - center for x, value in uncentered.items()}
        x_obs = lambda a: w[a[0]]
        plus = lambda a: (w[a[0]] + w[a[1]]) / 2
        minus = lambda a: (w[a[0]] - w[a[1]]) / 2
        variance = expected(atoms, lambda a: x_obs(a) ** 2)
        d = expected(atoms, lambda a: (x_obs(a) - w[a[1]]) ** 2) / 2
        u = conditional_means(atoms, sum_state, x_obs)
        ell = expected(atoms, lambda a: (x_obs(a) - u[sum_state(a)]) ** 2)
        check(d / 2 <= ell <= d, "two-sided swap")
        check(ell == d / 2 + expected(atoms, lambda a: (plus(a) - u[sum_state(a)]) ** 2),
              "positive residual of full fibre")
        check(expected(atoms, lambda a: minus(a) ** 2) == d / 2, "antisymmetric reserve")
        for data, key in ((atoms, terminal_key), (intermediate, lambda a: a[3])):
            m = conditional_means(data, key, x_obs)
            sym = conditional_means(data, key, plus)
            anti = conditional_means(data, key, minus)
            mix = conditional_means(data, key, lambda a: plus(a) * minus(a))
            check(m == sym, "conditional symmetric mean")
            check(all(value == 0 for value in (*anti.values(), *mix.values())),
                  "conditional antisymmetric terms")
            vp = expected(data, lambda a: (plus(a) - m[key(a)]) ** 2)
            v = expected(data, lambda a: (x_obs(a) - m[key(a)]) ** 2)
            b = expected(data, lambda a: (u[sum_state(a)] - m[key(a)]) ** 2)
            check(vp == v - d / 2 and b == v - ell, "conditional variance floors")
            for i in range(2):
                c = conditional_means(data, key, lambda a: (x_obs(a) - m[key(a)]) * sum_state(a)[i])
                c_anti = conditional_means(data, key, lambda a: minus(a) * sum_state(a)[i])
                c_u = conditional_means(data, key,
                                        lambda a: (u[sum_state(a)] - m[key(a)]) * sum_state(a)[i])
                check(c == c_u and all(value == 0 for value in c_anti.values()),
                      "source projection of response")
                for j in range(2):
                    t_anti = conditional_means(data, key,
                                               lambda a: minus(a) * sum_state(a)[i] * sum_state(a)[j])
                    check(all(value == 0 for value in t_anti.values()),
                          "antisymmetric mixed tensor")
        m = conditional_means(atoms, terminal_key, x_obs)
        vb = expected(atoms, lambda a: (x_obs(a) - m[terminal_key(a)]) ** 2)
        check(vb == d, "terminal loss")
        if d and variance > ell:
            j_exp = (variance - ell) / (d - ell)
            check(d >= 2 * variance / (1 + j_exp), "logistic quotient bound")
            check(d == 2 * variance / (1 + (variance - d / 2) / (d / 2)),
                  "exact antisymmetric logistic reserve")


def drift_checks():
    signals = (
        ((-1, 0), (1, 0), (0, 1)),
        ((1, 1), (-1, 1), (0, 2)),
        ((2, 0), (0, -2), (-2, 0)),
    )
    for values in product(range(-1, 2), repeat=3):
        if len(set(values)) == 1:
            continue
        data = normalize([
            (F((z + 1) * (m + 2) + (point + 1) ** 2), (z, m, coordinate))
            for z in range(3) for m, points in enumerate(signals)
            for point, coordinate in enumerate(points)
        ])
        slices = {
            z: normalize([(prob, a) for prob, a in data if a[0] == z])
            for z in range(3)
        }
        totals = Counter()
        for z, posterior in slices.items():
            mass = sum(prob for prob, a in data if a[0] == z)
            posterior_u = expected(posterior, lambda a: values[a[1]])
            sigma = expected(posterior, lambda a: (values[a[1]] - posterior_u) ** 2)
            latent = lambda a: a[1]
            b = [conditional_means(posterior, latent, lambda a: a[2][i]) for i in range(2)]
            center = [expected(posterior, lambda a: a[2][i]) for i in range(2)]
            c = [expected(posterior, lambda a: (values[a[1]] - posterior_u) * a[2][i])
                 for i in range(2)]
            c2 = sum(ci ** 2 for ci in c)
            raw = F(0)
            orbit = F(0)
            collective = F(0)
            for i, j in product(range(2), repeat=2):
                covariance = expected(posterior, lambda a: (a[2][i] - center[i]) *
                                                           (a[2][j] - center[j]))
                local = expected(posterior, lambda a: (a[2][i] - b[i][a[1]]) *
                                                      (a[2][j] - b[j][a[1]]))
                means = expected(posterior, lambda a: (b[i][a[1]] - center[i]) *
                                                      (b[j][a[1]] - center[j]))
                check(covariance == local + means, "conditional total covariance")
                raw += c[i] * covariance * c[j]
                orbit += c[i] * local * c[j]
                collective += c[i] * (means - c[i] * c[j] / sigma) * c[j]
            check(orbit >= 0 and collective >= 0, "nonnegative directional drift surplus")
            for key, value in (
                ("B", sigma), ("R", c2), ("D", raw),
                ("O", orbit), ("C", collective), ("square", c2 ** 2 / sigma),
            ):
                totals[key] += mass * value
        heterogeneity = totals["square"] - totals["R"] ** 2 / totals["B"]
        check(heterogeneity >= 0, "posterior rate heterogeneity")
        check(totals["D"] - totals["R"] ** 2 / totals["B"] ==
              totals["O"] + totals["C"] + heterogeneity, "exact drift surplus")


def bessel_checks():
    for p in (F(0), F(3, 22), F(3, 11), F(1, 2), F(9, 10)):
        for A in (F(0), F(1, 3), F(1), F(5, 2)):
            coefficients = [F(1)]
            for j in range(1, 13):
                coeff = coefficients[-1] * A ** 2 / (2 * j * (2 * j - 1 - p))
                coefficients.append(coeff)
                check(2 * j * (2 * j - 1 - p) * coeff == A ** 2 * coefficients[j - 1],
                      "Bessel regular differential equation")
            check(coefficients[1] == A ** 2 / (2 * (1 - p)), "Bessel initial slope")
            if not p:
                for j, c in enumerate(coefficients):
                    check(c == A ** (2 * j) / factorial(2 * j), "zero-Hardy cosh limit")
            # Check the independent singular branch t^(1+p) times an even series.
            singular = F(1)
            for j in range(1, 9):
                exponent = 1 + p + 2 * j
                after = singular * A ** 2 / (exponent * (exponent - 1 - p))
                check(exponent * (exponent - 1 - p) * after == A ** 2 * singular,
                      "Bessel singular differential equation")
                singular = after
    for theta in (F(4), F(11), F(18)):
        lam = 3 / (theta * (22 - theta))
        p = 3 / (22 - theta)
        for i, j in product(range(7), repeat=2):
            # Young on 2 sqrt(IJ) using I, J that are perfect rational squares.
            I, J = F(i * i, 9), F(j * j, 25)
            check(2 * F(i, 3) * F(j, 5) <= theta * I + J / theta and
                  lam * (22 - theta) == 3 / theta and p * (22 - theta) == 3,
                  "tunable Hardy Young bound")


def binary_control():
    states = tuple(product((-1, 1), repeat=3))
    polar = lambda x: len(set(x)) == 1
    summary = []
    for epsilon in (F(1, 2), F(1, 10), F(1, 100), F(1, 1000), F(1, 10000), F(1, 1000000)):
        prior = {x: F(1) if polar(x) else epsilon for x in states}
        atoms = normalize([
            (prior[x] * prior[y] * F(2) ** sum(a * b for a, b in zip(x, y)), (x, y))
            for x, y in product(states, repeat=2)
        ])
        w = lambda a: a[0][0]
        check(expected(atoms, w) == 0, "binary control centered")
        d = expected(atoms, lambda a: (w(a) - a[1][0]) ** 2) / 2
        u = conditional_means(atoms, sum_state, w)
        ell = expected(atoms, lambda a: (w(a) - u[sum_state(a)]) ** 2)
        check(d / 2 <= ell <= d and d >= F(1, 1024), "binary control full loss bounded")
        bad = expected(atoms, lambda a: F(not polar(a[0])))
        locals_by_color = []
        for omit in range(3):
            key = lambda a: (sum_state(a), tuple(x for i, x in enumerate(a[0]) if i != omit))
            local_mean = conditional_means(atoms, key, w)
            local_loss = expected(atoms, lambda a: (w(a) - local_mean[key(a)]) ** 2)
            check(local_loss <= 4 * bad, "binary control exterior predictor")
            locals_by_color.append(local_loss)
        summary.append({"epsilon": str(epsilon), "D1": str(d), "full_sum": str(ell),
                        "max_local_over_full": str(max(locals_by_color) / ell)})
    check(F(summary[-1]["max_local_over_full"]) < F(1, 1000), "binary local ratio tends small")
    return summary


def torus_control(side):
    vertices = tuple(product(range(side), repeat=3))
    directions = range(3)

    def step(v, d):
        return tuple((x + int(i == d)) % side for i, x in enumerate(v))

    edges = {(v, d): (v, step(v, d)) for v, d in product(vertices, directions)}
    plaquettes = [
        ((v, d), (step(v, d), e), (step(v, e), d), (v, e))
        for v in vertices for d in directions for e in range(d + 1, 3)
    ]
    colors = defaultdict(set)
    for edge in edges:
        v, d = edge
        colors[d, sum(v) % 2].add(edge)
    for p in plaquettes:
        check(all(len(set(p) & col) <= 1 for col in colors.values()), "torus legal conflict colors")
    generator = Random(20261205)
    signs = {e: generator.randrange(2) for e in edges}
    for col in colors.values():
        graph = defaultdict(list)
        for edge, (v, w) in edges.items():
            if edge not in col:
                graph[v].append((w, edge))
                graph[w].append((v, edge))
        parity = {}
        parent = {}
        conflict = None
        components = 0
        for origin in vertices:
            if origin in parity:
                continue
            parity[origin] = 0
            components += 1
            pending = deque([origin])
            while pending:
                current = pending.popleft()
                for neighbor, edge in graph[current]:
                    trial = parity[current] ^ signs[edge]
                    if neighbor not in parity:
                        parity[neighbor] = trial
                        parent[neighbor] = (current, edge)
                        pending.append(neighbor)
                    elif parity[neighbor] != trial and conflict is None:
                        conflict = (current, neighbor, edge)
        rank = len(edges) - len(col) - len(vertices) + components
        check(rank >= F(5, 4) * len(vertices) + 1, "torus complement cycle rank")
        check(conflict is not None, "torus nontrivial center restriction")
        first, second, closing = conflict

        def path_to_root(v):
            path = set()
            while v in parent:
                v, edge = parent[v]
                path.add(edge)
            return path

        cycle = path_to_root(first) ^ path_to_root(second) ^ {closing}
        degrees = Counter(v for e in cycle for v in edges[e])
        check(bool(cycle) and all(n == 2 for n in degrees.values()), "torus witness cycle")
        check(not cycle & col and sum(signs[e] for e in cycle) % 2 == 1,
              "torus witness exterior sign")


def main():
    swap_channel_checks()
    drift_checks()
    bessel_checks()
    binary = binary_control()
    for side in (4, 6, 8):
        torus_control(side)
    print(json.dumps({"passed": sum(checks.values()), "checks": dict(checks),
                      "binary_control": binary,
                      "scope": "Exact rational and finite graph checks. No Wilson chain."},
                     indent=2))


if __name__ == "__main__":
    main()
