"""Exact finite checks for NEUTRAL.md. Run python3 -I -B neutral.py.

All inputs are generated below. These checks cover cochains, grouped
measures and the scalar projection estimates. They assume no field limit.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


def seam_checks():
    """Test the lifted potential and the compensation on a sheared cut."""
    periods = edges = crossings = 0
    for diagonal, shift, mask in product((False, True), (0, 2, 4), range(8)):
        steps = ((1, -1, 0), (1, 1, 0), (0, 0, 1)) if diagonal else (
            (1, 0, 0), (0, 1, 0), (0, 0, 1))
        ep, eq, er = ((mask >> k) & 1 for k in range(3))
        width, depth = 6, 4
        common = {}
        for length in (6, 8, 10):
            def potential(u, v, w):
                m = u // length
                return (ep*m + eq*((v-shift*m)//width) + er*(w//depth)) % 2

            def other_cut(u, v, w):
                m = (u+2) // length
                return (ep*m + eq*((v+2-shift*m)//width) + er*((w+1)//depth)) % 2

            def gauge(u, v, w):
                # The two lifts have the same periods. Their difference
                # descends to a vertex function on the actual quotient.
                return potential(u, v, w) ^ other_cut(u, v, w)

            periods += 1
            for u, v, w in product(range(length), range(width), range(depth)):
                if diagonal and (u-v) % 2:
                    continue
                base = potential(u, v, w)
                assert potential(u+length, v+shift, w) ^ base == ep
                assert potential(u, v+width, w) ^ base == eq
                assert potential(u, v, w+depth) ^ base == er
                assert gauge(u+length, v+shift, w) == gauge(u, v, w)
                for du, dv, dw in steps:
                    uu, vv, ww = u+du, v+dv, w+dw
                    true = base ^ potential(uu, vv, ww)
                    static = eq*(vv//width - v//width) + er*(ww//depth - w//depth)
                    correction = 0
                    if uu == length:
                        crossings += 1
                        correction = ep + eq*((vv-shift)//width - vv//width)
                    assert true == (static + correction) % 2
                    other = other_cut(u, v, w) ^ other_cut(uu, vv, ww)
                    assert other ^ gauge(u, v, w) ^ gauge(uu, vv, ww) == true
                    if 1 <= u and uu <= 4:
                        key = (u, v, w, du, dv, dw)
                        assert common.setdefault(key, true) == true
                    edges += 1
    return periods, edges, crossings


def tv(p, q):
    return sum(abs(a-b) for a, b in zip(p, q)) / 2


def grouped_measures():
    """Compare actual restricted rows before and after the two repairs."""
    labels = set(range(32))
    repaired = labels - {31}
    octets = [tuple(range(8)), tuple(range(8, 16))]
    leftover = {16, 17}
    fixed = set(range(18, 31))
    pairs = [(i, i+1) for i in range(18, 26, 2)]
    fourth = fixed - set().union(*pairs)
    checks = crossed_eight = crossed_two = 0

    for seed in range(48):
        target = [(i//8 if i < 16 else i//2) % 4 for i in range(32)]
        for j, block in enumerate(octets + pairs):
            if (seed >> j) & 1:
                i = block[-1]
                target[i] = (target[i] + 1 + seed % 3) % 4
        weights = [100 + (seed*i + 3*i) % 11 for i in range(32)]
        rows = []
        for i, c in enumerate(target):
            peak = (c + int((i + seed) % 13 == 0)) % 4
            noise = Q(1 + (i + seed) % 7, 16)
            rows.append(tuple((1-noise)*int(y == peak) + noise/4 for y in range(4)))

        coarse = [tuple(a+b for a, b in zip(p[::2], p[1::2])) for p in rows]
        levels = ((rows, target), (coarse, [x//2 for x in target]))
        mismatch = [[1-p[phi[i]] for i, p in enumerate(laws)]
                    for laws, phi in levels]

        def crossing(block):
            diameter = max(tv(rows[i], rows[j]) for i, j in product(block, repeat=2))
            for (laws, phi), err in zip(levels, mismatch):
                for i, j in product(block, repeat=2):
                    assert tv(laws[i], laws[j]) <= diameter
                    if phi[i] != phi[j]:
                        assert 1 <= err[i] + err[j] + diameter
                        return True
            return False

        bad8 = [d for d in octets if crossing(d)]
        bad2 = [d for d in pairs if crossing(d)]
        crossed_eight += len(bad8)
        crossed_two += len(bad2)
        new0 = repaired - leftover - set().union(*bad8)
        new4 = fourth.union(*bad2)
        assert new4 <= fixed <= new0
        old_sets = (labels, fixed, fourth)
        new_sets = (new0, fixed, new4)
        # Start from a single fine law for each rank. The ordinary prior is
        # the one used by the group templates, with total mass len(labels).
        scale = Q(len(labels), sum(weights))
        fine_laws = []
        for level, old in enumerate(old_sets):
            if level == 0:
                actual = [scale*sum(weights[i]*rows[i][y] for i in old)
                          for y in range(4)]
            else:
                actual = [sum(rows[i][y] for i in old)
                          + Q(1 + (y + level + seed) % 3, 23) for y in range(4)]
            fine_laws.append(actual)
        coarse_laws = [[p[0]+p[1], p[2]+p[3]] for p in fine_laws]
        counts = []
        for (laws, phi), err, measures in zip(levels, mismatch, (fine_laws, coarse_laws)):
            values = range(len(laws[0]))
            template = {}
            for c in values:
                members = [i for i in labels if phi[i] == c]
                mass = sum(weights[i] for i in members)
                template[c] = tuple(
                    sum(weights[i]*laws[i][y] for i in members)/mass
                    for y in values) if mass else laws[0]
            sizes = [Counter(phi[i] for i in group) for group in new_sets]
            for c in values:
                k, r, b = (table[c] for table in sizes)
                assert k >= r >= b and (k-r) % 8 == 0 and (r-b) % 2 == 0
            counts.append(sizes)
            for old, new, size, actual in zip(old_sets, new_sets, sizes, measures):
                base = [sum(laws[i][y] for i in old) for y in values]
                lhs = sum(abs(int(y == c)*actual[y]-size[c]*template[c][y])
                          for y, c in product(values, repeat=2))
                bound = sum(abs(a-b) for a, b in zip(actual, base)) + len(old ^ new)
                bound += 2*sum(err[i] + tv(laws[i], template[phi[i]]) for i in old)
                assert lhs <= bound
                checks += 1
        for fine, coarse_counts in zip(*counts):
            for c in range(2):
                assert coarse_counts[c] == fine[2*c] + fine[2*c+1]
    assert crossed_eight and crossed_two
    return checks, crossed_eight, crossed_two


def orbit_profiles(free, seven, single, g, keep, interleave):
    """Diagonalize each compression of the true eight-element group average."""
    # One regular orbit, or seven pairs labelled by the seven characters,
    # each contribute one to every nontrivial character multiplicity.
    orbits = [(8, False)] * free
    for _ in range(seven):
        orbits.extend((2, (a & g).bit_count() % 2 == 0) for a in range(1, 8))
    orbits.extend([(1, True)] * single)
    h = sum(size for size, _ in orbits)
    fixed = [j for j, (size, yes) in enumerate(orbits) if yes for _ in range(size)]
    moved = [j for j, (size, yes) in enumerate(orbits) if not yes for _ in range(size)]
    if interleave:
        def weave(seq):
            seen = Counter()

            def counts_so_far(j):
                seen[j] += 1
                return seen[j]

            return sorted(seq, key=counts_so_far)

        fixed, moved = weave(fixed), weave(moved)
    A = len(fixed)
    B = keep
    assert h-A == 8*(free+seven) and A >= B and (A-B) % 2 == 0
    blocks = [moved[j:j+8] for j in range(0, len(moved), 8)]
    blocks += [fixed[j:j+2] for j in range(0, A-B, 2)]
    blocks += [[j] for j in fixed[A-B:]]
    assert 8*len(blocks) == h + 3*A + 4*B
    assert 8*len(orbits) == h + 7*A
    trace = Q(0)
    second = []
    for block in blocks:
        # A block taking k points from an orbit of size m gets a k-by-k
        # constant matrix with entries 1/m. Its sole positive root is k/m.
        roots = sorted((Q(k, orbits[j][0]) for j, k in Counter(block).items()),
                       reverse=True)
        w = roots[1] if len(roots) > 1 else Q(0)
        assert sum(roots) <= 1 + 7*w
        trace += sum(roots)
        second.append(w)
    assert trace == len(orbits)
    assert 2*(trace-len(blocks)) == A-B
    assert 14*sum(second) >= A-B
    return second


def select(second, costs, diameters):
    """Use squared singular values and squared errors, with rational cutoffs."""
    M = sum(second)
    B = sum(diameters)
    E = sum(costs)
    first = [i for i, d in enumerate(diameters) if d*M <= 4*B]
    assert sum(second[i] for i in first) >= 3*M/4
    assert M*sum(diameters[i]**2 for i in first) <= 4*B**2
    cutoff = 4*(E/M + 4*(B/M)**2)
    good = [i for i in first if second[i] > 0
            and costs[i] + diameters[i]**2 <= second[i]*cutoff]
    assert sum(second[i] for i in good) >= M/2
    assert all((costs[i] + diameters[i]**2)/second[i] <= cutoff for i in good)
    return len(first) < len(second), any(second[i] > 0 and i not in good for i in first)


def count_and_select():
    cases = trials = trimmed = reweighted = 0
    for free, seven, single in product(range(3), range(3), (0, 1, 4, 12)):
        A = 6*seven + single
        for g, keep, weave in product(range(1, 8), range(A % 2, A+1, 2), (False, True)):
            second = orbit_profiles(free, seven, single, g, keep, weave)
            cases += 1
            if not sum(second):
                continue
            n = len(second)
            pivot = next(i for i, w in enumerate(second) if w)
            zero = [Q(0)] * n
            spike = [Q(int(i == pivot)) for i in range(n)]
            costs = [Q((i+1)**2 % 23, 37) for i in range(n)]
            diam = [Q((5*i + 3) % 19, 29) for i in range(n)]
            for e, d in ((zero, zero), (zero, spike), (spike, zero), (costs, diam)):
                cut, lost = select(second, e, d)
                trimmed += cut
                reweighted += lost
                trials += 1
    assert trimmed and reweighted
    # One free orbit can collapse to one direction. In the seven-pair
    # example all deleted fixed pairs collapse, while an octet has rank four.
    assert orbit_profiles(1, 0, 0, 1, 0, False) == [0]
    assert orbit_profiles(0, 1, 0, 1, 0, False) == [1, 0, 0, 0]
    return cases, trials, trimmed, reweighted


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def projection_checks():
    """Three independent swaps, with a narrow window mixing two orbits."""
    basis = [tuple(Q(int(i == j)) for i in range(6)) for j in range(6)]
    u = tuple(map(Q, (1, 1, 0, 0, 0, 0)))
    v = tuple(map(Q, (0, 0, 3, 3, 4, 4)))

    def neutral(x):
        return tuple((x[i]+x[i ^ 1])/2 for i in range(6))

    def narrow(x):
        a, b = dot(x, u)/dot(u, u), dot(x, v)/dot(v, v)
        return tuple(a*p+b*q for p, q in zip(u, v))

    checks = leakage = inverse = 0
    for x in basis + [u, v]:
        dx, px = narrow(x), neutral(x)
        gap = subtract(px, dx)
        assert narrow(px) == neutral(dx) == narrow(dx) == dx
        # The actual spectral operator in this example is lambda = D - I.
        assert dot(gap, gap) <= dot(subtract(dx, x), subtract(dx, x))
        for a, b, c, sigma in product((Q(-1), Q(-1, 2), Q(0), Q(1)), repeat=4):
            def residual(z):
                return tuple((t-sigma)*r for t, r in zip((a, a, b, b, c, c), z))

            y = residual(dx)
            r = residual(x)
            assert y == subtract(neutral(r), residual(gap))
            assert dot(y, y) <= 2*dot(r, r) + 8*dot(gap, gap)
            # Even a strictly neutral input can leak to other energies.
            leakage += int(x == v and y != narrow(y))
            checks += 1
            if x == v:
                # For V=(e_0,e_2) the columns of D V are orthogonal, with
                # squared lengths 1/2 and 9/50. The two outputs stay disjoint.
                yu, yv = residual(u), residual(v)
                wide = max(dot(yu, yu)/dot(u, u), dot(yv, yv)/dot(v, v))
                y0, y2 = (residual(narrow(basis[j])) for j in (0, 2))
                assert Q(9, 50)*wide <= max(dot(y0, y0), dot(y2, y2))
                inverse += 1
    assert leakage > 0
    return checks, leakage, inverse


def main():
    print("seam (layouts, edges, crossings)", seam_checks())
    print("rows (bounds, split octets, split pairs)", grouped_measures())
    print("neutral (tables, selections, trim, second cut)", count_and_select())
    print("projection (tests, nonzero leakage for v, inverse)", projection_checks())


if __name__ == "__main__":
    main()
