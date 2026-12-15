"""Exact finite checks for SELECTION.md. Standard library, deterministic, stdout only."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def experiment(n):
    # Each cell has a wall bit, an endpoint bit and a middle bit.
    cells = tuple(product((0, 1), repeat=3))
    return tuple(product(cells, repeat=n))


def bridge(w, e, m, d):
    return d - 1 if m == w ^ e else 1


def read(x, mask, kind):
    inside = [c for j, c in enumerate(x) if mask >> j & 1]
    rest = tuple(c for j, c in enumerate(x) if not (mask >> j & 1))
    w, e, m = zip(*inside)
    summary = (0, sum(map(sum, rest)) % 2, rest)[kind]
    return (w, rest), (w, summary), e, m


def predictive(weights, readings, given):
    """The conditional mass of the actual middle bits in every sample."""
    margins, joint = Counter(), Counter()
    for x, mass in weights.items():
        key = given(*readings[x])
        margins[key] += mass
        joint[key, readings[x][-1]] += mass

    def probability(x):
        key = given(*readings[x])
        m = readings[x][-1]
        if not margins[key]:
            return F(1, 2**len(m))
        return F(joint[key, m], margins[key])

    return probability


def check_selection():
    tables = entries = changed = changed_both = 0
    for n in (2, 3):
        samples = experiment(n)
        d = 32
        base = {x: (1 + 4 * (x[0][0] == x[1][1]))
                * prod(bridge(*c, d) for c in x) for x in samples}
        mass = sum(base.values())
        plans = list(product(range(1, 2**n), range(3)))
        costs = [3 * n * comb(n, mask.bit_count()) for mask, _ in plans]
        assert sum(F(1, c) for c in costs) == 1
        for noise in (0, 1):
            # A genuine selection based on the complete field. Zero noise
            # tests the support conventions for H_s.
            scale = 32768 + noise * len(plans)
            selected_mass = numerator_tail = denominator_tail = drop = 0
            negative = {x: False for x in samples}
            for s, (mask, kind) in enumerate(plans):
                readings = {x: read(x, mask, kind) for x in samples}
                size = mask.bit_count()
                sel = {x: base[x] * (noise + 32768 * (j % len(plans) == s))
                       for j, x in enumerate(samples)}
                row = sum(sel.values())
                assert row > 0
                p0 = predictive(base, readings, lambda b, v, e, m: b)
                k0 = predictive(base, readings, lambda b, v, e, m: (b, e))
                p1 = predictive(sel, readings, lambda b, v, e, m: b)
                pc = predictive(sel, readings, lambda b, v, e, m: v)
                kc = predictive(sel, readings, lambda b, v, e, m: (v, e))
                raw = first = second = lower = upper = 0
                for x, a in base.items():
                    kernel = F(prod(bridge(*x[j], d) for j in range(n)
                                    if mask >> j & 1), d**size)
                    assert kernel == k0(x)
                    prior = kernel / p0(x)
                    negative[x] |= prior * 4**size < 1
                    raw += a * pc(x) / p0(x)
                    h = sel[x]
                    if not h:
                        continue
                    ratio = p1(x) / p0(x)
                    num = kc(x) / kernel
                    coarse = p1(x) / pc(x)
                    actual = kc(x) / pc(x)
                    assert actual / prior == num * coarse / ratio
                    # Jensen checks via ratios, without evaluating logarithms.
                    first += h / num
                    second += h / coarse
                    lower += h / ratio
                    likelihood = F(h * mass, a * row)
                    upper += h * ratio / likelihood
                    assert likelihood <= F(scale * mass, row)
                    numerator_tail += h * (4 * num < 1)
                    denominator_tail += h * (pc(x) > 4 * costs[s] * p0(x))
                    drop += h * (actual * 16 * costs[s] < prior)
                    changed += num != 1
                    changed_both += num != 1 and ratio != 1
                    entries += 1
                assert max(first, second, lower, upper) <= row
                assert raw <= mass
                selected_mass += row
                tables += 1
            assert selected_mass == scale * mass
            assert 4 * max(numerator_tail, denominator_tail) <= selected_mass
            assert drop <= numerator_tail + denominator_tail
            assert F(sum(base[x] for x in samples if negative[x]), mass) <= F(5, 4)**n - 1
    assert 0 < changed_both <= changed < entries
    print("GS1-5  selector tables, supported entries, changed numerator, both changed",
          tables, entries, changed, changed_both)


def check_side_message():
    sizes = (2, 3, 4, 8, 16, 31, 64)
    drops = 0
    for q in sizes:
        d = q*q - q + 1
        joint = {(e, m): d if e == m else 1 for e, m in product(range(q), repeat=2)}
        total = sum(joint.values())
        assert total == q**3
        for s in range(q):
            event = {(e, m): a for (e, m), a in joint.items() if m == s}
            mass = sum(event.values())
            assert F(mass, total) == F(1, q)
            sel_m, sel_e = Counter(), Counter()
            for (e, m), a in event.items():
                sel_m[m] += a
                sel_e[e] += a
            for (e, m), a in event.items():
                assert F(a, sel_e[e]) == F(sel_m[m], mass) == 1
                assert F(sel_m[m], mass) / F(sum(joint[j, m] for j in range(q)), total) == q
        # I = (d/q**2) log d - log q, tested after exponentiation.
        assert d**d * 2**(q*q) >= q**(2*q*q - q)
        # With a binary report 1{M=0}, equal code costs log(2) and v=log(4),
        # an actual loss event in GS5 survives for q=64.
        lost = 0
        for report in (False, True):
            event = {(e, m): a for (e, m), a in joint.items() if (m == 0) == report}
            marginal_m, marginal_e = Counter(), Counter()
            for (e, m), a in event.items():
                marginal_m[m] += a
                marginal_e[e] += a
            selected_mass = sum(event.values())
            for (e, m), a in event.items():
                prior = F(a, q)
                actual = F(a, marginal_e[e]) / F(marginal_m[m], selected_mass)
                if 32 * actual < prior:
                    lost += a
                    drops += 1
        assert 2 * lost <= total
    assert drops > 0
    print("GS4-5  sizes of positive side-message examples, binary-report loss hits",
          len(sizes), drops)


def check_posterior():
    size = 16
    labels = range(size)
    weights = {u: 1 + (u % 2) for u in labels}
    p = {u: F(w, sum(weights.values())) for u, w in weights.items()}
    q = {u: p[u] * F(1 + (u % 3), 3) for u in labels}
    assert min(p.values()) >= F(1, 2*size)
    entries = large = small = 0
    for w in (0, 1):
        wall = {u: F(127 if w == u % 2 else 1, 128) for u in labels}
        rw = sum(p[u] * wall[u] for u in labels)
        for cut in (2, 4, 8):
            rare = [u for u in labels if wall[u] * cut < rw]
            assert sum(q[u] * wall[u] for u in rare) <= rw / cut
            small += len(rare)
        for m in labels:
            # Marginalize the endpoint, keeping the same positive internal law.
            cond = {u: F(sum((127 if e == u else 1)
                             * (255 if m == (w + e) % size else 1)
                             for e in labels), (126 + size) * (254 + size))
                    for u in labels}
            rwm = sum(p[u] * wall[u] * cond[u] for u in labels)
            post = {u: p[u] * wall[u] * cond[u] / rwm for u in labels}
            assert sum(post.values()) == 1
            for u in labels:
                assert cond[u] / (rwm / rw) == (post[u] / p[u]) / (wall[u] / rw)
                entries += 1
            for cut in (2, 4, 8):
                high = [u for u in labels if post[u] > p[u] * cut]
                assert cut * len(high) <= 2 * size
                large += len(high)
    assert min(large, small) > 0
    print("GS8    Bayes identities, high and low posterior hits", entries, large, small)


def check_repeated_counts():
    """Bias the selected law towards seeing failures in its repeated grids."""
    rows = ((1, 2, 3, 1), (4, 3, 4, 1), (16, 5, 9, 7), (400, 700, 5, 3))
    den = 1024
    priors = (F(1, 2), F(1, 3), F(1, 8), F(1, 24))
    assert sum(priors) == 1
    trials = biased = active = 0
    for copies, cutoff, factor in product((1, 4, 9, 20), (F(1, 32), F(1, 8)), (3, 8)):
        row_error = count_error = fee = 0
        for p, row in zip(priors, rows):
            t = F(sum(row), den)
            one_grid = 1 - prod(1 - F(a, den) for a in row)
            assert min(t, 1) <= 2 * one_grid
            counts = [1]
            for a in row * copies:
                updated = [0] * (len(counts) + 1)
                for j, mass in enumerate(counts):
                    updated[j] += (den - a) * mass
                    updated[j + 1] += a * mass
                counts = updated
            total = den**(copies * len(row))
            assert sum(counts) == total
            assert F(counts[0], total) == (1 - one_grid)**copies
            assert F(sum(j * mass for j, mass in enumerate(counts)), total) == copies * t
            # gamma is bounded by the product law before conditioning.
            gamma = [p * F(mass, total) * (1 if j else F(1, 8))
                     for j, mass in enumerate(counts)]
            q = sum(gamma)
            assert q <= p
            assert sum(j * a for j, a in enumerate(gamma)) > q * copies * t
            biased += 1
            fee += q * min(1, t)
            if t > cutoff:
                row_error += q
            else:
                count_error += sum(a for j, a in enumerate(gamma)
                                   if j > factor * copies * cutoff)
        assert row_error <= fee / cutoff
        assert count_error <= F(1, factor)
        active += fee / cutoff + F(1, factor) < 1
        trials += 1
    assert min(active, biased) > 0
    print("GS6,9  count tests, nonvacuous estimates, biased conditional rows",
          trials, active, biased)


def check_grid_ratios():
    n, d, cut = 3, 256, 16
    samples = experiment(n)
    reference = {x: prod((63 if e else 1) * bridge(w, e, m, d) for w, e, m in x)
                 * (1 + (x[0][0] == x[-1][1])) for x in samples}
    selected = {x: reference[x] * (10**8 if all(m == 0 for w, e, m in x) else 1)
                for x in samples}
    mass = sum(selected.values())
    union_bound = (1 + F(1, cut))**n - 1
    tables = entries = denominator_hits = numerator_hits = good = 0
    for kind in (0, 1, 2):
        bad_num = set()
        for u in (0, 1):
            ideal = {x: prod((63 if e == u else 1) * bridge(w, e, m, d)
                             for w, e, m in x) for x in samples}
            total = sum(ideal.values())
            assert total == (2 * 64 * d)**n
            bad_den = set()
            for mask in range(1, 2**n):
                size = mask.bit_count()
                grade = cut**size
                readings = {x: read(x, mask, kind) for x in samples}
                psi = predictive(selected, readings, lambda b, v, e, m: v)
                num = predictive(selected, readings, lambda b, v, e, m: (v, e))
                truth = predictive(ideal, readings, lambda b, v, e, m: v)
                den_mean = num_mean = 0
                for x in samples:
                    inside = [c for j, c in enumerate(x) if mask >> j & 1]
                    kernels = [F(bridge(*c, d), d) for c in inside]
                    local = [F(63 * bridge(w, u, m, d) + bridge(w, 1 - u, m, d),
                               64 * d) for w, e, m in inside]
                    kernel, phi = prod(kernels), prod(local)
                    assert truth(x) == phi
                    den_mean += ideal[x] * psi(x) / phi
                    num_mean += selected[x] * kernel / num(x)
                    if psi(x) > grade * phi:
                        bad_den.add(x)
                    if kernel > grade * num(x):
                        bad_num.add(x)
                    # A finite version of GS12 with good local threshold 3/2.
                    ratios = [k / p for k, p in zip(kernels, local)]
                    if min(ratios) * cut >= 1 and psi(x) <= grade * phi:
                        exceptions = sum(r < F(3, 2) for r in ratios)
                        bound = F(3, 2)**(size - exceptions) / cut**(size + exceptions)
                        assert kernel / psi(x) >= bound
                        if kernel <= grade * num(x):
                            assert num(x) / psi(x) >= bound / grade
                            good += 1
                    entries += 1
                assert den_mean == total and num_mean == mass
                tables += 1
            assert sum(ideal[x] for x in bad_den) <= union_bound * total
            denominator_hits += len(bad_den)
        assert sum(selected[x] for x in bad_num) <= union_bound * mass
        numerator_hits += len(bad_num)
    assert min(good, denominator_hits, numerator_hits) > 0
    print("GS11-13  tables, samples, denominator and numerator union hits, kept tests",
          tables, entries, denominator_hits, numerator_hits, good)


def check_open_chain():
    """P(s) = x**s I + (1 - x**s) vv*, with v_j proportional to j."""
    paths = words = strict = 0
    for rank in range(1, 5):
        states = range(1, rank + 1)
        norm = sum(j*j for j in states)
        duration = 8 * norm
        x = F(duration - 1, duration)

        def transition(s, a, b):
            return x**s * (a == b) + (1 - x**s) * F(a*b, norm)

        for i in states:
            denom = transition(duration, i, i)
            omega = x**(8 * (norm - i*i)) / denom
            previous = 1
            for k in (1, 2, 4):
                t = duration // (2*k)
                gap = {(a, b): transition(t, a, b) for a, b in product(states, repeat=2)}
                zero = {(a, b): v * F(1 + (a*b + k) % 5, 7) for (a, b), v in gap.items()}
                one = {key: v - zero[key] for key, v in gap.items()}
                same = gap[i, i]**(2*k) / denom
                assert x**duration <= omega <= same <= previous
                assert (omega == same == 1) == (rank == 1)
                previous = same
                paths += 1
                total = retained = 0
                for word in product((0, 1), repeat=k):
                    row = {j: int(j == i) for j in states}
                    product_prob = 1
                    for bit in word:
                        reading = (zero, one)[bit]
                        product_prob *= reading[i, i] / gap[i, i]
                        for kernel in (reading, gap):
                            row = {b: sum(row[a] * kernel[a, b] for a in states)
                                   for b in states}
                    prob = row[i] / denom
                    assert prob >= same * product_prob
                    strict += prob > same * product_prob
                    total += prob
                    retained += same * product_prob
                    words += 1
                assert total == 1 and retained == same
    assert 0 < strict < words
    print("GS16-18  open-chain weights, words, strict inequalities", paths, words, strict)


def check_occupation():
    """Enumerate returning paths. Separate matching endpoints from one-time occupancy."""
    path_count = rows = averages = improvements = 0
    for rank in range(1, 5):
        states = range(1, rank + 1)
        norm = sum(j*j for j in states)
        duration = 12 * norm

        def transition(s, a, b):
            power = F(duration - 1, duration)**s
            return power * (a == b) + (1 - power) * F(a*b, norm)

        trace = sum(transition(duration, i, i) for i in states)
        pi = {i: transition(duration, i, i) / trace for i in states}
        subsets = [tuple(a for a in states if mask >> (a - 1) & 1)
                   for mask in range(1 << rank)]
        for k in (1, 2, 3):
            t = duration // (2*k)
            # Use a common denominator for integer path enumeration.
            den = norm * duration**t
            step = {(a, b): transition(t, a, b) * den for a, b in product(states, repeat=2)}
            assert all(x.denominator == 1 for x in step.values())
            step = {pair: x.numerator for pair, x in step.items()}
            diag = {a: transition(t, a, a) for a in states}
            counted, left = Counter(), Counter()
            for i in states:
                total = 0
                for inside in product(states, repeat=2*k - 1):
                    path = (i, *inside, i)
                    weight = prod(step[a, b] for a, b in zip(path, path[1:]))
                    total += weight
                    for j in range(0, 2*k, 2):
                        left[i, path[j]] += weight
                        if path[j] == path[j + 1]:
                            counted[i, path[j]] += weight
                    path_count += 1
                assert F(total, den**(2*k)) == transition(duration, i, i)
                for a in states:
                    counted[i, a] = F(counted[i, a], total * k)
                    left[i, a] = F(left[i, a], total * k)
                    assert 0 <= counted[i, a] <= left[i, a]
                    direct = sum(transition(j*t, i, a) * diag[a]
                                 * transition(duration - (j + 1)*t, a, i)
                                 for j in range(0, 2*k, 2))
                    assert counted[i, a] == direct / (k * transition(duration, i, i))
                for chosen in subsets:
                    same = F(step[i, i]**(2*k), total) if i in chosen else 0
                    g = sum(counted[i, a] for a in chosen)
                    assert same <= g <= 1
                    improvements += g > same
                    rows += 1
            for chosen in subsets:
                weighted = sum(pi[i] * counted[i, a] for i in states for a in chosen)
                occupancy = sum(pi[i] * left[i, a] for i in states for a in chosen)
                expected = sum(diag[a] * transition(duration - t, a, a)
                               for a in chosen) / trace
                assert weighted == expected <= occupancy == sum(pi[a] for a in chosen)
                averages += 1
    assert 0 < improvements < rows
    print("GS21-24  paths, state/subset rows, strict improvements, weighted checks",
          path_count, rows, improvements, averages)


def check_four_arcs():
    """Four read arcs, each followed by a two-step gap, with exact endpoint norms."""
    trials = entries = strict = 0
    kernels = (
        (((9, 12), (12, 35)), (15, 37)),
        (((23, 10, 10), (10, 23, 10), (10, 10, 23)), (27, 27, 27)),
    )
    for unit, g in kernels:
        states = range(len(g))

        def multiply(a, b):
            return tuple(tuple(sum(a[i][h] * b[h][j] for h in states)
                               for j in states) for i in states)

        def trace(a):
            return sum(a[i][i] for i in states)

        powers = [tuple(tuple(int(i == j) for j in states) for i in states)]
        for _ in range(28):
            powers.append(multiply(powers[-1], unit))
        gap = powers[2]
        assert all(gap[i][i] == g[i]**2 for i in states)
        assert all(gap[i][j] <= g[i] * g[j] for i in states for j in states)
        # Scaling S_1 by tr(S_1)/tr(S_2) yields F(1) = F(2) = X.
        # In all normalized probabilities these scalar powers cancel.
        scale = F(trace(unit), trace(gap))
        x = scale * trace(unit)
        assert x == scale**2 * trace(gap)
        for length in (1, 3, 5):
            arc = powers[length]
            z = sum(g[i] * arc[i][j] * g[j] for i in states for j in states)
            circle = trace(powers[4*(length + 2)])
            assert F(z**4, circle) <= x**4
            true, prior = {}, {}
            for a in product(states, repeat=8):
                p = prod(arc[a[j]][a[j+1]] for j in range(0, 8, 2))
                true[a] = p * prod(gap[a[j]][a[(j+1) % 8]] for j in range(1, 8, 2))
                prior[a] = p * prod(g[j] for j in a)
                assert true[a] <= prior[a]
                strict += true[a] < prior[a]
                entries += 1
            assert sum(true.values()) == circle and sum(prior.values()) == z**4
            # Predict the four left ends from the four right ends.
            readings = {a: (None, a[1::2], None, a[::2]) for a in true}
            psi = predictive(true, readings, lambda b, v, e, m: v)
            phi = predictive(prior, readings, lambda b, v, e, m: v)
            ratios = {a: psi(a) / phi(a) for a in true}
            assert sum(prior[a] * ratios[a] for a in prior) == z**4
            mean = sum(true[a] * ratios[a] for a in true) / circle
            assert 1 < mean <= F(z**4, circle) <= x**4
            trials += 1
    assert 0 < strict < entries
    print("GS25-27  four-arc laws, endpoint configurations, strict dominations",
          trials, entries, strict)


if __name__ == "__main__":
    check_selection()
    check_side_message()
    check_posterior()
    check_repeated_counts()
    check_grid_ratios()
    check_open_chain()
    check_occupation()
    check_four_arcs()
