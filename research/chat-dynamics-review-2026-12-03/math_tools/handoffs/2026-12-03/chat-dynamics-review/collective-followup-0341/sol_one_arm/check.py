from decimal import Decimal
from fractions import Fraction as Q
from random import Random
import json


def adjoint(a):
    return list(map(list, zip(*a)))


def product(a, b):
    bt = adjoint(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(row_a, row_b)] for row_a, row_b in zip(a, b)]


def scale(a, factor):
    return [[factor * x for x in row] for row in a]


def diagonal(values):
    return [[v if i == j else Q(0) for j in range(len(values))]
            for i, v in enumerate(values)]


def eye(n):
    return diagonal([Q(1)] * n)


def power(matrix, exponent):
    result = eye(len(matrix))
    for _ in range(exponent):
        result = product(result, matrix)
    return result


def inverse(a):
    n = len(a)
    rows = [list(map(Q, a_row)) + e_row for a_row, e_row in zip(a, eye(n))]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def psd(a):
    if a != adjoint(a):
        return False
    rows = [row[:] for row in a]
    for i in range(len(rows)):
        p = rows[i][i]
        if p < 0:
            return False
        if p == 0:
            if any(rows[i][i:]):
                return False
            continue
        for j in range(i + 1, len(rows)):
            for k in range(i + 1, len(rows)):
                rows[j][k] -= rows[j][i] * rows[i][k] / p
    return True


def gram(rows, weights):
    return product(adjoint(rows), product(diagonal(weights), rows))


def bound_from_witness(m, n, s, gamma, r):
    a = add(n, scale(s, (r - 1) * gamma))
    return scale(product(m, product(inverse(a), adjoint(m))), r * gamma)


def harmonic(a, b):
    return 2 * a * b / (a + b)


def event_projection(pi, labels):
    return [[v / sum(p for p, k in zip(pi, labels) if k == labels[i])
             if labels[i] == labels[j] else Q(0) for j, v in enumerate(pi)]
            for i in range(len(labels))]


def checks_for_channel(random, record):
    n = random.randrange(4, 8)
    weights = [random.randint(1, 9) for _ in range(n)]
    pi = [Q(w, sum(weights)) for w in weights]
    factors = [eye(n), event_projection(pi, [0] * n),
               event_projection(pi, [i % 2 for i in range(n)])]
    fractions = [random.randint(1, 7) for _ in range(len(factors))]
    p = scale(eye(n), 0)
    for t, matrix in zip(fractions, factors):
        p = add(p, scale(matrix, Q(t, sum(fractions))))
    rho = product(diagonal(pi), p)
    record(rho == adjoint(rho))
    record(psd(rho))
    record([sum(row) for row in rho] == pi)

    step = random.randrange(1, n)
    plus = [(i + step) % n for i in range(n)]
    minus = [(i - step) % n for i in range(n)]
    midpoint_sq = min(rho[plus[i]][j] * rho[minus[i]][j] / rho[i][j]**2
                      for i in range(n) for j in range(n))
    gamma = midpoint_sq / 4
    a = [(pi[plus[i]] + pi[minus[i]]) / (2 * pi[i]) for i in range(n)]
    h = [sum(harmonic(rho[plus[i]][j], rho[minus[i]][j]) for j in range(n))
         for i in range(n)]
    for i in range(n):
        record(h[i] >= midpoint_sq * pi[i] / a[i])

    b_op = [[Q(int(j == plus[i]) - int(j == minus[i])) for j in range(n)]
            for i in range(n)]
    j_form = gram(b_op, [v / 4 for v in h])
    stat = gram(b_op, [gamma * v / a_i for v, a_i in zip(pi, a)])
    d2 = product(diagonal(pi), add(eye(n), scale(power(p, 2), -1)))
    record(psd(add(d2, scale(j_form, -1))))
    record(psd(add(j_form, scale(stat, -1))))

    w = [[Q(random.randint(-5, 5)) for _ in range(2)] for _ in range(n)]
    z = product(b_op, w)
    m = gram(z, pi)
    n_m = gram(z, [v * a_i for v, a_i in zip(pi, a)])
    h_m = gram(z, [v / a_i for v, a_i in zip(pi, a)])
    n_direct = add(gram([[w[i][k] - w[(i - 2 * step) % n][k] for k in range(2)]
                         for i in range(n)], pi),
                   gram([[w[(i + 2 * step) % n][k] - w[i][k] for k in range(2)]
                         for i in range(n)], pi))
    record(n_m == scale(n_direct, Q(1, 2)))
    if n_m[0][0] * n_m[1][1] == n_m[0][1] ** 2:
        return
    midpoint_bound = bound_from_witness(m, n_m, scale(m, 0), Q(1), Q(1))
    record(psd(add(h_m, scale(midpoint_bound, -1))))

    f_star = product(adjoint(z), product(diagonal(pi), b_op))
    f = product(diagonal([1 / v for v in pi]), adjoint(f_star))
    s = product(f_star, f)
    record(f_star == product(adjoint(f), diagonal(pi)))
    record(psd(add(n_m, scale(s, -gamma))))
    record(f_star == [[pi[i_minus] * z[i_minus][k] - pi[i_plus] * z[i_plus][k]
                       for i_minus, i_plus in zip(minus, plus)] for k in range(2)])
    for r in (Q(1), Q(2), Q(3), Q(5)):
        d_b = product(diagonal(pi), add(eye(n), scale(power(p, int(2 * r)), -1)))
        target = product(adjoint(w), product(d_b, w))
        lb = bound_from_witness(m, n_m, s, gamma, r)
        record(psd(add(target, scale(lb, -1))))
        witness = scale(product(f, product(inverse(n_m), f_star)), gamma)
        direct_k = product(diagonal(pi), product(scale(witness, r), inverse(
            add(eye(n), scale(witness, r - 1)))))
        record(product(adjoint(w), product(direct_k, w)) == lb)
        record(psd(add(d_b, scale(direct_k, -1))))

    # Embed the two columns in a rank-deficient table. The support identity
    # uses rational, independent (generally nonorthonormal) columns.
    embedding = [[Q(1), Q(0), Q(1)], [Q(0), Q(1), Q(2)]]
    e_t = adjoint(embedding)
    n_big = product(e_t, product(n_m, embedding))
    m_big = product(e_t, product(m, embedding))
    u = [[row[0], row[1]] for row in n_big]
    n_pinv = product(u, product(inverse(product(adjoint(u), product(n_big, u))), adjoint(u)))
    record(product(n_big, product(n_pinv, n_big)) == n_big)
    record(product(n_pinv, product(n_big, n_pinv)) == n_pinv)
    record(psd(add(product(e_t, product(h_m, embedding)),
                   scale(product(m_big, product(n_pinv, m_big)), -1))))


def binary_controls(record):
    for b in range(2, 40):
        for rate in [b, b * b]:
            lam = 1 - Q(1, rate)
            p = [(1 + lam) / 2, (1 - lam) / 2]
            q = p[::-1]
            kappa = sum(x * y / Q(1, 2) for x, y in zip(p, q))
            record(kappa == 1 - lam**2)
            loss = 1 - lam**b
            rational = (b * kappa / 2) / (1 + (Q(b, 2) - 1) * kappa)
            record(loss >= rational)
            if rate == b * b:
                record(loss <= Q(1, b))
    # Positive projected toy transfer and its unprojected auxiliary sector.
    for lam in (Q(1, 7), Q(3, 5), Q(9, 10)):
        states = [(-1, -1), (-1, 1), (1, -1), (1, 1)]
        trans = [[(1 + lam * a * c) * (1 + lam * b * d) / 4
                  for c, d in states] for a, b in states]
        proj = [[Q(int(a * b == c * d), 2) for c, d in states] for a, b in states]
        w = [[Q(a * b)] for a, b in states]
        record(product(proj, trans) == product(trans, proj))
        record(product(trans, w) == scale(w, lam**2))
        for t in (1, 2, 4):
            aux = power(trans, t)
            removed = add(aux, scale(product(aux, proj), -1))
            record(sum(removed[j][j] for j in range(4)) == 2 * lam**t)


def rare_bin_controls(record):
    for n in range(5, 65):
        eps = Q(1, n)
        p = [1 - eps - eps**2, eps, eps**2]
        q = p[::-1]
        # In the middle bin the two probabilities coincide. Its exact
        # harmonic weight is eps, versus a global affinity-square bound 9 eps².
        record(harmonic(p[1], q[1]) == eps)
        record(sum(harmonic(x, y) for x, y in zip(p, q)) <= eps + 4 * eps**2)
        record(all(p[i] * q[i] <= eps**2 for i in range(3)))


def rare_source_controls(record):
    results = []
    for width in (3, 5, 7, 9, 11):
        n = (width**2 - 1) // 2
        radius = n + 1 + width
        distances = [min(i, 2 * radius - i) for i in range(2 * radius)]
        levels = [n**2 - j*j if j <= n + 1 else -(radius - j)**2 for j in distances]
        weights = [Q(2)**j for j in levels]
        normalization = sum(weights)
        p = sum(w for w, dist in zip(weights, distances) if dist >= n + 1) / normalization
        shift_detect = [int((distances[(i + 1) % len(weights)] >= n + 1)
                            != (distances[i - 1] >= n + 1)) for i in range(len(weights))]
        record(sum(shift_detect) == 4)
        for i in range(len(weights)):
            record(levels[i - 1] + levels[(i + 1) % len(weights)] - 2 * levels[i] >= -2)
        m = sum(w * d for w, d in zip(weights, shift_detect)) / (normalization*p*(1-p))
        j = sum(harmonic(weights[i - 1], weights[(i + 1) % len(weights)]) * d
                for i, d in enumerate(shift_detect)) / (4*normalization*p*(1-p))
        rare_weight = 2 * (1 + Q(2)**(-width**2)) / normalization
        record(m >= Q(2, 3))
        record(j <= 4 * Q(2)**(-(width-1)**2))
        record(rare_weight < Q(1, 4))
        results.append({"rare_well_width": width, "unweighted_source_variation": float(m),
                        "harmonic_source_loss": float(j),
                        "source_event_probability": format(
                            Decimal(rare_weight.numerator) / Decimal(rare_weight.denominator), ".12e")})
    return results


def color_and_jensen_controls(record):
    cross = [
        [[Q(0), Q(0), Q(0)], [Q(0), Q(0), Q(-2)], [Q(0), Q(2), Q(0)]],
        [[Q(0), Q(0), Q(2)], [Q(0), Q(0), Q(0)], [Q(-2), Q(0), Q(0)]],
        [[Q(0), Q(-2), Q(0)], [Q(2), Q(0), Q(0)], [Q(0), Q(0), Q(0)]],
    ]
    for matrix in cross:
        record(matrix == scale(adjoint(matrix), -1))
        sq = product(matrix, matrix)
        record(sum(sq[i][i] for i in range(3)) == -8)
    casimir = -sum(sum(product(a, a)[i][i] for i in range(3)) for a in cross) / 3
    record(casimir == 8)
    # pi > 3 from the inscribed hexagon already verifies the slope threshold.
    record(Q(11, 24) * casimir / 9 < Q(1, 2))
    def k2(x):
        return 2 * x / (1 + x)
    record((k2(Q(0)) + k2(Q(1))) / 2 == Q(1, 2) < k2(Q(1, 2)) == Q(2, 3))


def main():
    counts = {}
    def counter(group):
        counts[group] = 0
        def record(condition):
            assert condition, (group, counts[group])
            counts[group] += 1
        return record

    random = Random(123615039)
    channel = counter("positive_channels_and_matrix_witness")
    for _ in range(60):
        checks_for_channel(random, channel)
    binary_controls(counter("binary_and_gauge_projection"))
    rare_bin_controls(counter("harmonic_rare_bins"))
    rare_source = rare_source_controls(counter("rare_source_midpoint_counterexamples"))
    color_and_jensen_controls(counter("defining_su2_casimir_and_compression"))
    print(json.dumps({"exact_rational_counts": counts, "total": sum(counts.values()),
                      "failures": 0, "rare_source_values_rounded_for_display": rare_source,
                      "wilson_production_or_sampling": False}, indent=2))


if __name__ == "__main__":
    main()
