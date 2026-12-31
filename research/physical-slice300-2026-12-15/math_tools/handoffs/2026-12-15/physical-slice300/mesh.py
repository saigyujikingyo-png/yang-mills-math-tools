"""Integer checks of the sharp mesh bound, using a separate one-lap path test."""
from bisect import bisect_left, bisect_right
from fractions import Fraction
from itertools import pairwise
from random import Random


def gaps(a, period):
    return tuple(y - x for x, y in pairwise((*a, a[0] + period)))


def one_lap(a, period, r, w):
    """DAG reachability on the lift. The least selected point must be < w."""
    for i, start in enumerate(a):
        if start >= w:
            break
        reached = [start]
        for end in (*a[i + 1:], *(x + period for x in a[:i + 1])):
            j = bisect_left(reached, end - w)
            if j < len(reached) and reached[j] <= end - r:
                reached.append(end)
        if reached[-1] == start + period:
            return True
    return False


def select(a, period, r, w):
    """Construct a mesh or return None, assuming max gap <= w - r + 1 ticks."""
    distances = gaps(a, period)
    assert max(distances) <= w - r + 1
    if max(distances) >= r:
        i = (distances.index(max(distances)) + 1) % len(a)
        chosen = [a[i]]
        for x in (*a[i + 1:], *(u + period for u in a[:i + 1])):
            if x - chosen[-1] >= r:
                chosen.append(x)
        assert chosen[-1] == a[i] + period
        return tuple(x % period for x in chosen[:-1])

    # Greedily merge consecutive gaps while the sum stays strictly below r.
    b = [a[0]]
    for prev, end in pairwise((*a, a[0] + period)):
        if end - b[-1] >= r:
            b.append(prev)
    if b[1] + period - b[-1] < r:
        b.pop(0)
    n = len(b)

    def at(i):
        return b[i % n] + (i // n) * period

    assert all(at(i + 1) - at(i) < r <= at(i + 2) - at(i) for i in range(n))
    if n % 2 == 0:
        return b[::2]

    def bridge(i, stride, x, y):
        rest = (at(j) for j in range(i + stride + 2, i + n, 2))
        return tuple(z % period for z in (x, y, *rest))

    for i in range(n):
        if at(i + 3) - at(i) <= w:
            return bridge(i, 3, at(i), at(i + 3))

    left, right = [0] * n, [0] * n
    for x in a:
        i = bisect_right(b, x) - 1
        if x == at(i):
            continue
        if x - at(i - 1) < r:
            right[i % n] = max(right[i % n], x - at(i))
        elif at(i + 2) - x < r:
            j = (i + 1) % n
            left[j] = max(left[j], at(i + 1) - x)
        else:
            return (*bridge(i - 1, 3, at(i - 1), at(i + 2)), x)

    for i in range(n):
        x, y = at(i) - left[i], at(i + 1) + right[(i + 1) % n]
        if y - x >= r:
            return bridge(i, 1, x, y)
        x, y = at(i) + right[i], at(i + 3) - left[(i + 3) % n]
        if y - x <= w:
            return bridge(i, 3, x, y)
    return None


def obstructions(period, r, w):
    """Yield (least failing gap, odd cluster count), with 0 for a local failure."""
    yield w - r + 2, 0
    m = period // w
    for n in range(2 * m + 1, 3 * m, 2):
        if n * (r - 1) >= period and n * (w + 1) <= 3 * period:
            yield max((2 * period + n - 1) // n - r + 1,
                      w + 1 - (2 * period) // n), n


def witness(period, r, d, n):
    if n == 0:
        if r == 1:
            return (0, *range(d, period))
        return (0, d, d + r - 1, *range(2 * d + r - 1, period))
    centers = tuple(i * period // n for i in range(n + 1))
    if d > period // n:
        return centers[:-1]
    return tuple(x for u, v in pairwise(centers) for x in range(u, v - d + 1))


def real_bound(m, radius):
    w = Fraction(1, m)
    return min([w - radius] + [
        max(Fraction(2, n) - radius, w - Fraction(2, n))
        for n in range(2 * m + 1, 3 * m, 2) if n * radius > 1
    ])


def check_case(a, period, r, w, first_bad):
    g = max(gaps(a, period))
    exists = one_lap(a, period, r, w)
    assert exists or g >= first_bad, (a, period, r, w, first_bad)
    if g <= w - r + 1:
        chosen = select(a, period, r, w)
        assert (chosen is not None) == exists, (a, period, r, w)
        if chosen is not None:
            assert set(chosen) <= set(a)
            assert all(r <= h <= w for h in gaps(sorted(chosen), period))
    return exists


def main():
    exhaustive = 0
    for period, w, r in [(16, 4, 1), (16, 4, 2), (16, 2, 1), (16, 1, 1)]:
        first_bad, _ = min(obstructions(period, r, w))
        least = period
        for mask in range(1, 1 << period, 2):  # rotate one point to 0
            a = tuple(i for i in range(period) if mask >> i & 1)
            if not check_case(a, period, r, w, first_bad):
                least = min(least, max(gaps(a, period)))
            exhaustive += 1
        assert least == first_bad

    # All subsets of eleven extra points around a critical odd cycle.
    centers = tuple(i * 64 // 11 for i in range(11))
    first_bad, n = min(obstructions(64, 8, 16))
    assert (first_bad, n) == (6, 11)
    counts = [0, 0]
    for mask in range(1 << 11):
        a = tuple(sorted((*centers, *(x + 1 for i, x in enumerate(centers)
                                      if mask >> i & 1))))
        counts[check_case(a, 64, 8, 16, first_bad)] += 1
    assert min(counts) > 0

    rng, perturb = Random(300), Random(12345)
    rotated = [0, 0]
    examples = random_cases = 0
    for m in (4, 8, 16):
        for w in (1, 2, 4, 8, 16, 32, 64):
            period = m * w
            for r in range(1, max(1, w // 2) + 1):
                first_bad, _ = min(obstructions(period, r, w))
                radius = min(Fraction(r, period), Fraction(1, 2 * m))
                assert real_bound(m, radius) < Fraction(first_bad, period)
                for d, n in obstructions(period, r, w):
                    a = witness(period, r, d, n)
                    assert max(gaps(a, period)) == d
                    assert not check_case(a, period, r, w, first_bad)
                    examples += 1
                    if n:
                        for trial in range(40):
                            shift = perturb.randrange(period)
                            points = {(x + shift) % period for x in a}
                            if trial % 3 == 0:
                                points.remove(perturb.choice(sorted(points)))
                            points.update(perturb.sample(range(period), trial % 4))
                            changed = tuple(sorted(points))
                            rotated[check_case(changed, period, r, w, first_bad)] += 1
                for _ in range(10):
                    size = rng.randint(1, min(period, 6 * m))
                    a = tuple(sorted(rng.sample(range(period), size)))
                    check_case(a, period, r, w, first_bad)
                    random_cases += 1

    assert real_bound(4, Fraction(1, 11)) == Fraction(7, 44)
    assert real_bound(4, Fraction(1, 8)) == Fraction(3, 44)
    print(f"exhaustive={exhaustive} odd_cycle_fail/pass={counts} "
          f"witnesses={examples} random={random_cases} OK")
    print(f"rotated_and_perturbed_fail/pass={rotated} OK")


if __name__ == "__main__":
    main()
