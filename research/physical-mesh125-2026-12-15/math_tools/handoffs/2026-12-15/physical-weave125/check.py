"""Finite checks for the seam cuts, moment identities and likelihood tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cosh, exp, fsum, isclose, log, prod, sinh, sqrt
from random import Random


def close(a, b, tol=2.0e-9):
    if not isclose(a, b, abs_tol=tol, rel_tol=tol):
        raise AssertionError((a, b))


def below(a, b, tol=2.0e-9):
    if a - b > tol * (1 + abs(a) + abs(b)):
        raise AssertionError((a, b))


def lifts():
    # u=x-t mod 16, v=u+2t mod 384. Reflection uses q-t.
    count = 0
    for k in (4, 8, 12, 24, 32):
        step = F(16, k)
        for h in (F(8), F(8) + step / 2):
            for i in range(k):
                x = i * step
                for mirrored in (False, True):
                    sign = -1 if mirrored else 1
                    for shift in (16, 32):
                        t0 = 16 if not mirrored else -h - 16
                        t1 = t0 + sign * shift
                        u = (x - t0) % 16
                        assert u == (x - t1) % 16 == (x + h * mirrored) % 16
                        assert ((u + 2 * t1) - (u + 2 * t0)) % 384 == (2 * sign * shift) % 384
                        for t in (t0, t1):
                            assert ((t + h / 2) % 192 < 96) == (not mirrored)
                            assert min((t + h / 2) % 96, (-t - h / 2) % 96) > 1
                        count += 1
    order = []
    for letter, offset in (("A", 0), ("B", 8)):
        for r, (t, x) in enumerate(((18, 2), (50, 4))):
            for mirrored in (False, True):
                sign = -1 if mirrored else 1
                u = (x + offset - sign * t) % 16
                assert u == (x + offset - sign * (t + 16)) % 16
                order.append((u, (letter, r), mirrored))
    order.sort()
    assert [v[0] for v in order] == list(range(0, 16, 2))
    names = [v[1] for v in order]
    assert all(a != b for a, b in zip(names, names[1:] + names[:1]))
    return count, names


def slot_distances(names):
    seen = {}
    distance = len(names)
    for i, x in enumerate(names):
        if x in seen:
            gap = i - seen[x]
            distance = min(distance, gap, len(names) - gap)
        seen[x] = i
    return distance


def grids():
    count = 0
    for k in (4, 8, 12, 16):
        for size in range(2, k + 1):
            for subset in combinations(range(k), size):
                if size == 2 and subset[1] - subset[0] == k // 2:
                    continue
                # Units of half a mesh spacing.
                centers = [(2 * j, j) for j in subset]
                centers += [((2 * j + k + 1) % (2 * k), j) for j in subset]
                centers.sort()
                assert len(set(t[0] for t in centers)) == 2 * size
                names = [t[1] for t in centers]
                assert slot_distances(names) >= max(2, size - 1)
                count += 1
    return count


def alive_words(size):
    # Each seam is after its vertex. 1 is Q and 0 is E.
    def extend(part):
        if len(part) == size:
            if part[-1] or part[0]:
                yield tuple(part)
            return
        for x in (0, 1):
            if not x and part and not part[-1]:
                continue
            yield from extend(part + [x])

    yield from extend([])


def cut_runs(word, max_size):
    n = len(word)
    index = word.index(1)
    end = index + n
    runs = []
    while index < end:
        stop = min(end, index + max_size)
        while not word[stop % n]:
            stop -= 1
        assert stop > index
        runs.append(tuple(i % n for i in range(index + 1, stop + 1)))
        index = stop
    assert sorted(i for segment in runs for i in segment) == list(range(n))
    return runs


def check_cuts():
    count = max_cuts = 0
    for n in range(2, 12):
        for word in alive_words(2 * n):
            runs = cut_runs(word, max(2, n - 1))
            assert 2 <= len(runs) <= 7
            max_cuts = max(max_cuts, len(runs))
            assert all(len(run) <= max(2, n - 1) for run in runs)
            count += 1
    return count, max_cuts


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def chain(factors):
    result = factors[0]
    for other in factors[1:]:
        result = mm(result, other)
    return result


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def hs(a):
    return sqrt(sum(x * x for row in a for x in row))


def check_finner(seed=125):
    rng = Random(seed)
    count = 0
    for n in range(2, 8):
        names = list(range(n)) * 2
        for rep, word in enumerate(alive_words(2 * n)):
            if rep > 40:
                break
            runs = cut_runs(word, max(2, n - 1))
            factors = []
            for run in runs:
                scope = tuple(names[j] for j in run)
                assert len(scope) == len(set(scope))
                values = {x: rng.randint(1, 13)
                          for x in product((0, 1), repeat=len(run))}
                factors.append((scope, values))
            assert all(sum(j in scope for scope, _ in factors) == 2 for j in range(n))
            left = fsum(sqrt(prod(v[tuple(z[j] for j in scope)] for scope, v in factors))
                        for z in product((0, 1), repeat=n))
            right = sqrt(prod(sum(v.values()) for _, v in factors))
            below(left, right)
            count += 1
    # With a self-loop instead of a variable shared by two factors the
    # asserted bound would say 2 <= sqrt(2). This must not be allowed.
    assert sum(sqrt(v) for v in (1, 1)) > sqrt(2)
    return count


def check_trace(names):
    # The gap kernel is the square of a strictly positive step. E and Q
    # are exact projections onto even and odd translation characters.
    step = ((5, 1), (1, 5))
    swap = ((0, 1), (1, 0))
    gap = mm(step, step)
    e = ((F(1, 2), F(1, 2)), (F(1, 2), F(1, 2)))
    q = ((F(1, 2), F(-1, 2)), (F(-1, 2), F(1, 2)))
    split = [mm(gap, proj) for proj in (e, q)]
    half = mm(step, q)
    assert mm(half, half) == split[1]
    slots = []
    rng = Random(862)
    for _ in names:
        # Report value zero has this nonnegative subkernel of gap.
        part = tuple(tuple(rng.randint(1, int(x) - 1) for x in row) for row in gap)
        moved = chain([swap, part, swap])
        diff = tuple(tuple(int(a - b) for a, b in zip(row, row2)) for row, row2 in zip(part, moved))
        assert chain([e, diff, e]) == ((0, 0), (0, 0))
        slots.append((diff, tuple(tuple(-x for x in row) for row in diff)))
    indices = sorted(set(names))
    checked = 0
    all_words = list(alive_words(len(names)))
    for z in product((0, 1), repeat=len(indices)):
        values = dict(zip(indices, z))
        gs = [slots[i][values[name]] for i, name in enumerate(names)]
        reference = tr(chain([f for g in gs for f in (g, gap)] + [swap]))
        total = 0
        for word in all_words:
            factors = []
            for j, g in enumerate(gs):
                factors.extend([g, split[word[j]]])
            term = tr(chain(factors + [swap]))
            total += term
            runs = cut_runs(word, 2)
            mats = []
            for run in runs:
                assert len({names[i] for i in run}) == len(run)
                arc = [half]
                for j in run:
                    arc.append(gs[j])
                    if j == len(names) - 1:
                        arc.append(swap)
                    if j != run[-1]:
                        arc.append(split[word[j]])
                arc.append(half)
                mats.append(chain(arc))
            assert term == tr(chain(mats))
            below(abs(float(term)), prod(hs(a) for a in mats))
            checked += 1
        assert total == reference
    return checked


def moments():
    count = 0
    seed = Random(513)
    for n in range(2, 6):
        letters = list(product((0, 1), repeat=n))
        law = {z: seed.randint(1, 7) for z in letters}
        normalizer = sum(law.values())
        marginals = {}
        for size in range(n + 1):
            for subset in combinations(range(n), size):
                marg = Counter()
                for z, value in law.items():
                    marg[tuple(z[i] for i in subset)] += value
                marginals[subset] = marg

        anchored, binary = Counter(), Counter()
        for e in letters:
            sign = (-1) ** sum(e)
            groups = [tuple(i for i, value in enumerate(e) if not value),
                      tuple(i for i, value in enumerate(e) if i and value),
                      (0,) if e[0] else ()]
            assert (not sum(e)) == any(len(g) == n for g in groups)
            for z in letters:
                anchored[z] += sign * prod(marginals[g][tuple(z[i] for i in g)] for g in groups)
                two = [groups[0], tuple(i for i, value in enumerate(e) if value)]
                binary[z] += sign * prod(marginals[g][tuple(z[i] for i in g)] for g in two)
        if n % 2:
            assert all(v == 0 for v in binary.values())
        if n == 2:
            for z in letters:
                diff = law[z] * normalizer - marginals[(0,)][z[:1]] * marginals[(1,)][z[1:]]
                assert binary[z] == 2 * diff
                assert anchored[z] == normalizer * diff
            # Products of the two independent rows have exactly WV16's norm.
            close(sum(abs(x * y) for x, y in product(binary.values(), repeat=2)) ** 2,
                  16 * (sum(abs(x) for x in binary.values()) / 2) ** 4)
        direct = Counter()
        # With binary outputs a row differs from its independently shifted
        # counterpart at all coordinates or the centered tensor is zero.
        for x, y, w in product(letters, repeat=3):
            other = w[:1] + y[1:]
            if any(a == b for a, b in zip(x, other)):
                continue
            weight = law[x] * law[y] * law[w]
            for z in letters:
                direct[z] += weight * prod((v == a) - (v == b)
                                           for a, b, v in zip(x, other, z))
        assert all(direct[z] == anchored[z] for z in letters)
        count += len(letters)
    # Even perfect independence on every proper subset need not bound the
    # centered interaction at the last order.
    n = 6
    even = [x for x in product((0, 1), repeat=n) if sum(x) % 2 == 0]
    assert all(len({x[:i] + x[i + 1:] for x in even}) == 2 ** (n - 1)
               for i in range(n))
    return count


def ent(law, indices):
    rows = Counter()
    for x, p in law.items():
        rows[tuple(x[i] for i in indices)] += p
    return -fsum(v * log(v) for v in rows.values() if v > 0)


def conditional_tc(law, n):
    return (fsum(ent(law, [0, i]) for i in range(1, n + 1))
            - (n - 1) * ent(law, [0]) - ent(law, range(n + 1)))


def check_linear_cancellation():
    # Each block K_s = cosh(s theta) I + sinh(s theta) swap is positive.
    # The full trace is m cosh(s theta) with m eigenvalues +/- theta.
    d, s, t = 4.0, 0.5, 2.0
    count = 0
    for m in (64, 256, 1024, 4096, 16384, 65536):
        theta = 1 / sqrt(m)
        z = m * cosh(d * theta)
        diffs = []
        raw = []
        for lam in (-theta, theta):
            raw.append(exp(s * lam) - exp(t * lam))
            diffs.append(raw[-1] + exp((d - s) * lam) - exp((d - t) * lam))
        # Without the complementary times the trace norm grows as sqrt(m).
        assert m * fsum(map(abs, raw)) / 2 >= sqrt(m)
        below(m * fsum(map(abs, diffs)) / 2, 4)
        below(abs(z - m), 9)

        def row(j):
            return (m * cosh(j * theta) * cosh((d - j) * theta) / z,
                    m * sinh(j * theta) * sinh((d - j) * theta) / z)

        ps, pt = row(s), row(t)
        close(sum(ps), 1)
        close(sum(pt), 1)
        tv = sum(abs(a - b) for a, b in zip(ps, pt)) / 2
        below(m * tv, 3)
        count += 1
    return count


def check_residual():
    n = 6
    states = list(product((0, 1), repeat=n))
    p = {}
    for u in range(3):
        for row in states:
            bias = (u + 1) / 5
            # Add a small signed high-order interaction, preserving marginals.
            p[(u,) + row] = (bias ** sum(row) * (1 - bias) ** (n - sum(row))
                             + 0.00001 * (-1) ** sum(row)) / 3
    q = {}
    for (u, *row), value in p.items():
        assert value > 0
        bias = (u + 1) / 5
        q[(u,) + tuple(row)] = bias ** sum(row) * (1 - bias) ** (n - sum(row)) / 3
    close(sum(p.values()), 1)
    close(sum(q.values()), 1)
    close(conditional_tc(q, n), 0)
    delta = sum(max(v - q[x], 0) for x, v in p.items())
    residual = {x: max(v - q[x], 0) / delta for x, v in p.items()}
    common = {x: min(v, q[x]) / (1 - delta) for x, v in p.items()}
    h = -delta * log(delta) - (1 - delta) * log(1 - delta)
    below((1 - delta) * conditional_tc(common, n), h)
    below(conditional_tc(p, n), (n + 1) * h + delta * conditional_tc(residual, n))
    raw = (fsum(ent(residual, [i]) for i in range(1, n + 1))
           - ent(residual, range(1, n + 1)))
    below(conditional_tc(residual, n), raw + log(3))
    return len(p), delta


def affinity(p, q):
    return sqrt(p * q) + sqrt((1 - p) * (1 - q))


def check_clipping():
    n = 10
    first = [0.13, 0.38, 0.65, 0.92]
    second = [0.12, 0.42, 0.68, 0.87]
    m = len(first)
    rows = range(m)
    r = {(u, v): (0.94 * (u == v) + 0.06 / m) / m for u, v in product(rows, repeat=2)}

    def data(p, s):
        return comb(n, s) * p ** s * (1 - p) ** (n - s)

    observed = {(u, v, s): r[u, v] * data((first[u] + second[v]) / 2, s)
                for u, v in product(rows, repeat=2) for s in range(n + 1)}
    marg1, marg2 = Counter(), Counter()
    for (u, v, s), value in observed.items():
        marg1[u, s] += value
        marg2[v, s] += value
    keep1 = {(u, s): min(1, data(first[u], s) / m / p) for (u, s), p in marg1.items()}
    keep2 = {(v, s): min(1, data(second[v], s) / m / p) for (v, s), p in marg2.items()}
    err = (sum(p * (1 - keep1[z]) for z, p in marg1.items())
           + sum(p * (1 - keep2[z]) for z, p in marg2.items()))
    good = Counter()
    for (u, v, s), p in observed.items():
        good[u, v] += p * keep1[u, s] * keep2[v, s]
    below(1 - sum(good.values()), err)
    for (u, v), v0 in good.items():
        below(v0, affinity(first[u], second[v]) ** n / m)
    for t in (0.25, 1, 2, 3, 4, 5):
        bad = sum(p for (u, v), p in r.items()
                  if -n * log(affinity(first[u], second[v])) > log(1 / (m * p)) + t)
        below(bad, exp(-t) + err)
    return len(observed), err


def check_lists():
    count = 0
    for m in (7, 13, 24):
        rates = [((v // 2) + 1) / (m // 2 + 2) for v in range(m)]
        for n in (3, 9, 32):
            power = [[affinity(p, q) ** n for q in rates] for p in rates]
            gamma = fsum(map(fsum, power)) / m ** 2
            acc = [0.0] * (m + 1)
            for s in range(n + 1):
                likelihood = [p ** s * (1 - p) ** (n - s) for p in rates]
                order = sorted(range(m), key=lambda j: (-likelihood[j], j))
                for k in range(1, m + 1):
                    miss = sum(likelihood[j] for j in order[k:]) * comb(n, s) / m
                    acc[k] += miss
                # Check the two-source affinity with actual binomial outcomes.
                for i, j in product(range(m), repeat=2):
                    power[i][j] -= comb(n, s) * sqrt(likelihood[i] * likelihood[j])
            assert max(abs(z) for row in power for z in row) < 1e-12
            for k in range(1, m + 1):
                below(acc[k], m * gamma / k)
                count += 1
    return count


def check_small_balls():
    """Check WV34 with independent Bernoulli rows and F equal to their mean."""
    n = 256
    rates = [i / 13 for i in range(1, 13)]
    m = len(rates)
    laws = [[comb(n, s) * p ** s * (1 - p) ** (n - s)
             for s in range(n + 1)] for p in rates]
    for p, row in zip(rates, laws):
        close(fsum(row), 1)
        close(fsum(s / n * a for s, a in enumerate(row)), p)
        close(fsum((s / n - p) ** 2 * a for s, a in enumerate(row)),
              p * (1 - p) / n)
    marginal = [fsum(row[s] for row in laws) / m for s in range(n + 1)]
    gamma = fsum(affinity(p, q) ** n
                 for p, q in product(rates, repeat=2)) / m ** 2
    count = 0
    for d in (0.25, 1.0, 2.0, 2 * sqrt(2), 2 * sqrt(3)):
        near = fsum(2 * (1 - affinity(p, q)) <= d ** 2 / n
                    for p, q in product(rates, repeat=2)) / m ** 2
        below(gamma, near + exp(-d ** 2 / 2))
        for r in (1.5, 2, 3):
            radius = int((d + 2 * r) * sqrt(n))
            hit = fsum(marginal[i] * marginal[j] for i in range(n + 1)
                       for j in range(max(i - radius, 0), min(i + radius, n) + 1))
            assert 0 < hit < 1
            below((1 - 2 / r ** 2) * near, hit)
            below(gamma, exp(-d ** 2 / 2) + hit / (1 - 2 / r ** 2))
            count += 1
    return count, gamma


def main():
    n, order = lifts()
    print("WV5–7 actual lifts", n)
    print("WV9–11 Finner sums, trace terms", check_finner(),
          check_trace(order) + check_trace([0, 1, 2] * 2))
    print("WV13–16 centered cells", moments())
    print("WV3 grids, cyclic words and maximum cuts", grids(), check_cuts())
    print("WV18 linear cancellation", check_linear_cancellation())
    print("WV19 residual table, TV", check_residual())
    print("WV20 clipped cells, mass budget", check_clipping())
    print("WV30–31 candidate-list tests", check_lists())
    print("WV33–35 small-ball comparisons, gamma", check_small_balls())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

