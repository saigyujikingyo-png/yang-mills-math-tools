"""Small exact checks for SO1–9 and the irregular-grid argument. No writes."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


def wall_chains():
    # Bits 0..7 are two private four-cycles, 8 is H, 9 is a noisy W.
    H, W, all_private = 1 << 8, 1 << 9, (1 << 8) - 1
    column = [15, 240]
    group = [85, 170]
    original, filtered = {}, {}
    for state in range(1 << 10):
        h = int(bool(state & H))
        weight = 1
        for u, i in product(range(2), range(4)):
            j, k = 4*u + i, 4*u + (i+1) % 4
            if (state >> j ^ state >> k) & 1 == 0:
                weight *= 2 + (h ^ u ^ (i % 2))
        noisy = int(bool(state & W)) ^ ((state & 19).bit_count() % 2)
        original[state] = weight * (1 if noisy else 3)
        if (state & 37).bit_count() != 1:
            filtered[state] = original[state]
    assert 3 * sum(filtered.values()) >= sum(original.values())

    @lru_cache(None)
    def marginal(p, mask):
        ans = {}
        for state, weight in (filtered if p else original).items():
            x = state & mask
            ans[x] = ans.get(x, 0) + weight
        return ans

    changed, free, paid, strict = 0, 0, 0, 0
    for state in filtered:
        def ratio(a, d, c=0, p=True):
            def mass(mask):
                return marginal(p, mask)[state & mask]
            return F(mass(a | d | c)*mass(c), mass(a | c)*mass(d | c))

        def delta(a, c, d):
            value = ratio(W, a, c) / ratio(W, a, c | d)
            assert value == ratio(a, d, c) / ratio(a, d, c | W)
            return value

        lhs = ratio(W, H | group[0]) * ratio(W, H | group[1])
        base = ratio(W, H) * ratio(W, H | all_private)
        for first in product(range(2), repeat=2):
            cost = F(1)
            for u in range(2):
                prev = column[0] if u else 0
                for i in range(2):
                    part = column[u] & group[i]
                    c = H | (group[i] & prev)
                    d = prev & ~c
                    assert ratio(part, d, c, False) == 1
                    overhead = delta(part, c, d)
                    changed += overhead != 1
                    cost *= overhead
                for i in (first[u], 1-first[u]):
                    c = H | prev
                    d = 0 if i == first[u] else column[u] & group[first[u]]
                    for j in range(i, 4, 2):
                        a = 1 << (4*u+j)
                        b = column[u] & group[1-i]
                        change = delta(a, c, d)
                        assert ratio(a, (c | d) & ~(H | b), H | b, False) == 1
                        if i == first[u]:
                            assert change == 1
                            free += 1
                        else:
                            assert ratio(a, d, c, False) == (
                                ratio(a, b, H, False) / ratio(a, c & ~H, H, False)
                            )
                            paid += 1
                            strict += change > 1
                        cost *= change
                        c |= a
            assert lhs == base * cost
    assert changed and 0 < strict < paid and free == paid
    print("SO1 schedules", 4 * len(filtered), "free", free, "charged", paid,
          "positive changes", strict, "nonzero column corrections", changed)


def channels():
    h = F(3, 4)
    assert (4*h/(h*h), 4*h*h/(h*h), 2*h/(h*h)) == (F(16, 3), 4, F(8, 3))
    # Erasure channel. Information is measured in units of the prior entropy.
    count = 0
    for p in (F(i, 8) for i in range(9)):
        for depth in range(1, 8):
            v = [1-(1-p)**(2**j) for j in range(depth+1)]
            increments = [y-x for x, y in zip(v, v[1:])]
            assert min(increments) <= F(1, depth)
            for x, y in zip(v, v[1:]):
                assert 2*x-y == x*x and x-x*x == y-x
                count += 1
    # A, B are fair independent bits and C is the label. A template swallowing
    # C hides it, whereas either genuine complement still determines it.
    rows = list(product(range(2), repeat=3))
    def reveals(indices):
        table = {}
        for a, b, label in rows:
            key = tuple((a, b, label)[i] for i in indices)
            table.setdefault(key, set()).add(label)
        return all(len(labels) == 1 for labels in table.values())
    assert reveals([0, 2]) and reveals([1, 2])
    assert not reveals([0]) and not reveals([1])
    print("SO4 coefficients, SO5 erasure pairs", count, "SO7 wrong inclusion rejected")


def scalar():
    grid = [F(i, 4) for i in range(5)]
    count = 0
    for costs in product(grid, repeat=4):
        sorted_costs = sorted(costs)
        bound = min([F(1)] + [sum(sorted_costs[:l])/(l-1) for l in range(2, 5)])
        assert bound == min([F(1)] + [
            sum(part)/(l-1) for l in range(2, 5) for part in combinations(costs, l)])
        for g in grid + [bound]:
            assert (sum(max(g-c, 0) for c in costs) <= g) == (g <= bound)
            if bound > g:
                assert sum(c <= g/2 for c in costs) <= 1
            count += 1
    # Three two-wall sets in a triangle. Each physical wall costs 1/6.
    sets = ((0, 1), (1, 2), (0, 2))
    weights = (F(1, 2),) * 3
    c, g = F(1, 6), F(1, 2)
    assert all(sum(w for a, w in zip(sets, weights) if v in a) == 1 for v in range(3))
    assert all(g == c + len(a)*F(1, 6) for a in sets)
    assert sum(weights)*c/(sum(weights)-1) == g > 3*c/2
    sharp = 0
    for t in range(1, 10):
        tau = F(t, 20)
        for j in range(2*t+1, 21):
            deficit = F(j, 20)
            p = (deficit-2*tau)/(4*(1-tau))
            assert 0 < p < F(1, 2)
            assert 4*(p+(F(1, 2)-p)*tau) == deficit
            sharp += 1
    print("SO8 scalar comparisons", count, "shared triangle OK, SO9 sharp examples", sharp)


def gaps(sites, period):
    x = sorted(sites)
    return [b-a for a, b in zip(x, x[1:] + [x[0]+period])]


def irregular():
    checked, short = 0, 0
    # Total circumference n, maximum allowed gap d, test radius at most r.
    # Shape ratios are arbitrary. Small discrete circles probe cyclic closure.
    for n, d, r in ((12, 5, 1), (14, 8, 2), (15, 9, 2)):
        assert 4*r <= d < n
        for mask in range(1, 1 << n, 2):
            cold = [i for i in range(n) if mask & 1 << i]
            if max(gaps(cold, n)) >= d-2*r:
                continue
            paid = []
            for x in cold:
                if all(min((x-y) % n, (y-x) % n) >= r for y in paid):
                    paid.append(x)
            assert max(gaps(paid, n)) < d
            while True:
                gs = gaps(paid, n)
                j = next((j for j in range(len(gs)) if gs[j-1]+gs[j] < d), None)
                if j is None:
                    break
                paid.pop(j)
            gs = gaps(paid, n)
            assert min(gs) >= r and max(gs) < d and d*len(gs) <= 2*n
            anchors = set()
            for x, gap in zip(paid, gs):
                if gap >= 2*r:
                    anchors.update(((x+r) % n, (x+gap-r) % n))
                else:
                    short += 1
            assert max(gaps(anchors, n)) < d
            assert min(gaps(anchors.union(paid), n)) > 0
            assert all(min((x-y) % n, (y-x) % n) >= r for x in paid for y in anchors)
            checked += 1
    assert short
    print("irregular closed meshes", checked, "short paid gaps", short)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    wall_chains()
    channels()
    scalar()
    irregular()
