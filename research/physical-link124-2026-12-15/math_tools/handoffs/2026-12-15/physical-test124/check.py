"""Finite checks for AX4–25. Run with a stock Python interpreter and -B."""

from cmath import exp as complex_exp
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import exp, fsum, isclose, log, pi, prod


def close(x, y, tolerance=3e-10):
    if not isclose(x, y, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError((x, y))


def below(x, y, tolerance=3e-10):
    if x > y + tolerance:
        raise AssertionError((x, y))


def entropy(weights):
    scale = fsum(weights)
    return log(scale) - fsum(x * log(x) for x in weights if x) / scale


def entropy_reader(records):
    """records = [(tuple of coordinates, nonnegative weight), ...]."""
    @lru_cache(maxsize=None)
    def measure(ordered):
        marginal = Counter()
        for row, weight in records:
            marginal[tuple(row[j] for j in ordered)] += weight
        return entropy(marginal.values())

    def h(indices, given=()):
        indices = set(indices)
        given = set(given)
        return measure(tuple(sorted(indices | given))) - measure(tuple(sorted(given)))

    def mi(left, right, given=()):
        return h(left, given) - h(left, set(given) | set(right))

    def tc(indices, given=()):
        return fsum(h([j], given) for j in indices) - h(indices, given)

    return h, mi, tc


def matrix_product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def check_bands():
    """Compute every two-band mutual information by literal path enumeration."""
    count = 0
    for w, length in (([[5, 1, 2], [1, 6, 1], [2, 1, 8]], 8), ([[7, 2], [2, 3]], 10)):
        size = len(w)
        letters = range(size)
        power = [[[int(i == j) for j in letters] for i in letters]]
        for _ in range(2 * length):
            power.append(matrix_product(power[-1], w))
        trace = [sum(table[i][i] for i in letters) for table in power]
        paths = [
            (path, prod(w[path[i - 1]][path[i]] for i in range(length)))
            for path in product(letters, repeat=length)
        ]
        assert sum(v for _, v in paths) == trace[length]
        _, mi, _ = entropy_reader(paths)
        ell = {}
        for s in range(1, length):
            def density(t, i, j):
                return power[t][i][j] * power[length - t][j][i] / trace[length]
            ell[s] = fsum(density(s, i, j) * log(power[s][i][j])
                          for i, j in product(letters, repeat=2))
            for t in range(1, length):
                ratio = fsum(density(t, i, j) * power[s][i][j] / power[t][i][j]
                             for i, j in product(letters, repeat=2))
                close(ratio, trace[length + s - t] / trace[length])
        for i, j, r in combinations(range(1, length), 3):
            exact = mi(range(i + 1), range(j, r + 1))
            log_kernel = (log(trace[length]) + ell[j - i] + ell[length - r]
                          - ell[length - i] - ell[length - (r - j)])
            close(exact, log_kernel)
            count += 1
    return count


def inverse(word):
    return [(a, marker, b, -shift) for a, marker, b, shift in reversed(word)]


def commutator(u, v):
    # Store in algebraic order; application runs from right to left.
    return u + v + inverse(u) + inverse(v)


def corner_word(order, z, h, hp, k):
    a, b, c, d = order

    def move(p, increment, q, delta):
        return [(p, (z[p] + increment) % k, q, delta)]

    j = commutator(move(b, 0, c, 1),
                   commutator(move(c, -1, d, 1), move(d, -1, a, h)))
    w = commutator(move(a, 0, c, -1),
                   commutator(move(c, 1, d, -1), move(d, 1, b, hp)))
    return commutator(j, w)


def add_on_axis(x, axis, increment, k):
    v = list(x)
    v[axis] = (v[axis] + increment) % k
    return tuple(v)


def check_permutations():
    calls = points = 0
    for k in (3, 4, 5, 6, 8):
        positions = tuple(product(range(k), repeat=4))
        for serial, order in enumerate(permutations(range(4))):
            a, b = order[:2]
            z = tuple((2 * serial + 3 * j + 1) % k for j in range(4))
            steps = (list(product(range(1, k), repeat=2)) if k <= 5
                     else [(1, k - 1), (k // 2, k // 2)])
            for h, hp in steps:
                v = add_on_axis(z, a, h, k)
                w = add_on_axis(z, b, hp, k)
                required = {z: v, v: w, w: z}
                word = corner_word(order, z, h, hp, k)
                assert len(word) == 40
                for x in positions:
                    y = list(x)
                    for p, c, q, delta in reversed(word):
                        if y[p] == c:
                            y[q] = (y[q] + delta) % k
                    assert tuple(y) == required.get(x, x)
                calls += 1
                points += len(positions)
    # The connected 3-uniform hypergraph used in the finite generation proof.
    vertices = list(product(range(3), repeat=4))
    triples = set()
    for z in vertices:
        for a, b in combinations(range(4), 2):
            for h, hp in product((1, 2), repeat=2):
                triples.add(frozenset((z, add_on_axis(z, a, h, 3),
                                       add_on_axis(z, b, hp, 3))))
    reached = set(next(iter(triples)))
    while len(reached) < len(vertices):
        edge = next(e for e in triples if reached & e and e - reached)
        reached.update(edge)
    assert len(reached) == 81
    return calls, points, len(triples)


def character(u, x):
    return 1 - 2 * ((u & x).bit_count() % 2)


def check_entropy_cover():
    # Three rows, each row a correlated pair. A hidden mask is independent
    # of each single output. Conditioning on the mask reveals pair dependence.
    rows = 3
    n = 2 * rows
    labels = range(1, 4)
    entries = []
    for y in product(range(4), repeat=n):
        marker = sum(y) % 3
        for u in labels:
            weight = prod(2 + character(u, y[j] ^ y[j + 1]) for j in range(0, n, 2))
            entries.append((y + (u, marker), weight))
    h, mi, tc = entropy_reader(entries)
    u = [n]
    s = [n + 1]
    all_indices = tuple(range(n))
    parts = [list(combinations(all_indices, m)) for m in range(n + 1)]
    table = {a: tc(a) for level in parts for a in level}
    t = [fsum(table[a] for a in level) / len(level) for level in parts]
    eta = max(max(table[a] for a in level) - min(table[a] for a in level)
              for level in parts)
    slopes = [t[i] - t[i - 1] for i in range(1, n + 1)]
    assert all(x <= y + 1e-10 for x, y in zip(slopes, slopes[1:]))
    m = n - 2
    for j in all_indices:
        outside = tuple(v for v in all_indices if v // 2 != j // 2)
        close(mi([j], outside, u), 0)
        below(slopes[m] - 2 * eta, mi([j], u))
    full_cost = tc(all_indices, u)
    assert full_cost > 0.3
    for subset in table:
        size = len(subset)
        value = tc(subset, u) + mi(s, subset, u)
        close(value, fsum(h([j], u) for j in subset) - h(subset, u + s))
        below(value * n, size * (full_cost + mi(s, all_indices, u)))
        if size == m:
            below(tc(subset, u), h(u) + (2 * size + 1) * eta)
        if size < m:
            residual = h(u, subset)
            outside = [i for i in all_indices if i not in subset]
            for selected in combinations(outside, m - size):
                below(tc(selected, u), residual + (2 * len(selected) + 4) * eta)
            below((m - size) * full_cost / n,
                  residual + (2 * (m - size) + 4) * eta)
    # AX8 with a randomized residual flag depending on the observations.
    flagged = []
    for row, amount in entries:
        x = (row[0] + row[2] + row[5] + row[n]) % 5
        flagged.extend([(row + (1,), amount * x), (row + (0,), amount * (7 - x))])
    side = [n + 2]
    h2, mi2, tc2 = entropy_reader(flagged)
    rare = [(row, weight) for row, weight in flagged if row[-1] and weight]
    delta = sum(weight for _, weight in rare) / sum(weight for _, weight in flagged)
    _, mi_rare, tc_rare = entropy_reader(rare)
    split = [((0, 1), (2, 3, 4, 5)), ((2, 3), (4, 5)),
             ((0,), (1,)), ((2,), (3,)), ((4,), (5,))]
    summed = 0
    for left, right in split:
        bound = delta * log(len(labels)) + mi2(left, right, u) + h2(side)
        below(delta * mi_rare(left, right), bound)
        summed += bound
    below(delta * tc_rare(all_indices), summed)
    close(tc2(all_indices) - tc2(all_indices, side),
          sum(mi2([j], side) for j in all_indices) - mi2(all_indices, side))
    return len(entries), len(table), full_cost


def check_actual_reports():
    # A complete six-spin ring. Both reports arise from exact conditional
    # heat baths, not by drawing independent idealized labels.
    length = 6
    states = list(product((0, 1), repeat=length))
    n = len(states)
    kernel = [[5, 2], [2, 4]]
    weights = [prod(kernel[x[i - 1]][x[i]] for i in range(length)) for x in states]
    law = [v / sum(weights) for v in weights]
    c, cp = (0, 1), (3, 4)
    u = [0]

    def conditional_update(indices):
        names = [tuple(x[j] for j in indices) for x in states]
        normalizer = Counter()
        for name, value in zip(names, law):
            normalizer[name] += value
        return [[value / normalizer[g] if h == g else 0.0
                 for h, value in zip(names, law)] for g in names]

    p, pp = conditional_update(c), conditional_update(cp)
    forward = matrix_product(p, pp)
    reverse = matrix_product(pp, p)
    pairs = []
    for i, j in product(range(n), repeat=2):
        amount = law[i] * forward[i][j]
        close(amount, law[j] * reverse[j][i])
        pairs.append((states[i] + states[j], amount))
    h, mi, tc = entropy_reader(pairs)
    w = list(range(length))
    f = list(range(length, 2 * length))
    close(mi(w, f), mi(c, cp))
    close(mi(w, f, u), mi(c, cp, u))
    close(h(u, f), h(u, cp))
    defect = mi(w, f, u) + h(u, f)
    for m in range(length + 1):
        for indices in combinations(w, m):
            below(abs(mi(indices, f) - mi(indices, u)), defect)
            below(abs(mi(w, f, indices) - h(u, indices)), defect)
            below(tc(indices, f), tc(indices, u) + m * h(u, f) + mi(w, f, u))
    # Direct expectation in AX19, including a report-dependent statistic.
    tests = 3
    second = 0.0
    product_moment = 0.0
    for j, report in enumerate(states):
        reverse_row = reverse[j]
        p1 = [sum(v * x[r] for v, x in zip(reverse_row, states)) for r in w]
        product_row = [prod(p1[r] if x[r] else 1 - p1[r] for r in w)
                       for x in states]
        readings = [(sum(x), sum(a != b for a, b in zip(x, report)),
                     sum(a != b for a, b in zip(x, (0, 1, 0, 1, 0, 1)))) for x in states]
        for a, b in product(range(n), repeat=2):
            value = max(abs(v - v1) for v, v1 in zip(readings[a], readings[b])) / length
            second += law[j] * reverse_row[a] * reverse_row[b] * value ** 2
            product_moment += (law[j] * product_row[a] * product_row[b]
                               * exp(length * value ** 2 / 2))
    below(product_moment, 1 + 2 * tests)
    below(length * second / 2, 2 * tc(w, f) + log(product_moment))
    return len(pairs), second, product_moment


def check_walsh():
    # Hidden shares. A missing site removes all information about the sum.
    shares = Counter()
    for row in product(range(4), repeat=5):
        u = 0
        for x in row:
            u ^= x
        for j in range(5):
            shares[(u, j, row[:j] + row[j + 1:])] += 1
    assert len(shares) == 4 * 5 * 4 ** 4 and set(shares.values()) == {1}

    checked = 0
    for p, count in ((2, 4), (3, 3), (4, 2)):
        size = 2 ** p
        masks = range(1, size)
        for theta in (0.15, 0.35, 0.7):
            # Each XOR difference is uniform under the independent reference.
            values = [sum(prod(1 + theta * character(u, v) for v in delta)
                          for u in masks) / len(masks)
                      for delta in product(range(size), repeat=count)]
            close(fsum(values) / len(values), 1)
            chi2 = fsum((v - 1) ** 2 for v in values) / len(values)
            close(chi2, ((1 + theta ** 2) ** count - 1) / len(masks))
            below(fsum(v * log(v) for v in values) / len(values), chi2)
            for u in masks:
                pairs = [((x, y), 1 + theta * character(u, x ^ y))
                         for x, y in product(range(size), repeat=2)]
                _, mi, _ = entropy_reader(pairs)
                truth = ((1 + theta) * log(1 + theta)
                         + (1 - theta) * log(1 - theta)) / 2
                close(mi([0], [1]), truth)
                below(theta ** 2 / 2, truth)
                close((sum(abs(value - 1) for _, value in pairs) / (2 * size ** 2)) ** 2,
                      theta ** 2 / 4)
                checked += 1
    return len(shares), checked


def check_fixed_observations():
    # The latent Bernoulli parameter is shared. A single resampling freezes
    # the label and two coordinates. Only the other positions are refreshed.
    n = 8
    frequencies = [[complex_exp(2j * pi * k * j / n) for j in range(n)]
                   for k in range(1, n)]
    weights = [0.25, 0.75]
    variances = [0.0] * (n - 1)
    cross = 0.0
    difference = 0.0
    for p in weights:
        for y in product((0, 1), repeat=n):
            amount = p ** sum(y) * (1 - p) ** (n - sum(y)) / len(weights)
            cross += amount * (y[0] - p) * (y[3] - p)
            for k, wave in enumerate(frequencies):
                power = abs(sum(a * b for a, b in zip(wave, y)) / n) ** 2
                variances[k] += amount * power
            for z in product((0, 1), repeat=n - 2):
                conditional = p ** sum(z) * (1 - p) ** (n - 2 - sum(z))
                tv = abs((sum(y[2:]) - sum(z)) / n)
                difference += amount * conditional * tv ** 2
    close(cross, 0)
    for power in variances:
        close(power, 3 / (16 * n))
    close(difference, 2 * (n - 2) * 3 / (16 * n ** 2))
    below(difference, 1 / n)

    # Every binary pattern with nine ones occurs equally often under an
    # even permutation: transposing two ones toggles parity on every fiber.
    n = 18
    counts = Counter()
    for occupied in combinations(range(n), n // 2):
        score = sum(1 if j < n // 2 else -1 for j in occupied)
        counts[score] += 1
    samples = sum(counts.values())
    for r in range(n // 2 + 1):
        t = r / n
        tail = sum(c for score, c in counts.items() if abs(score) >= r) / samples
        below(tail, 4 * exp(-n * t * t / 2))
    for scale in (-15, -2, 2, 15):
        mgf = fsum(c * exp(scale * score / n) for score, c in counts.items()) / samples
        below(mgf, exp(scale ** 2 / (2 * n)))
    return len(frequencies), difference, samples


def main():
    print("AX4 closed paths and two bands", check_bands())
    print("AX6 words, points, triples", check_permutations())
    print("AX8–13 rows, subsets, conditional total correlation", check_entropy_cover())
    print("AX14–19 pairs, mean square and moment", check_actual_reports())
    print("AX20–21 omitted-share and paired-channel checks", check_walsh())
    print("AX22–25 nonzero frequencies, histogram TV², balanced patterns", check_fixed_observations())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

