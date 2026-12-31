"""Finite combinatorial checks for P6--P8, no samples from the Wilson law."""
from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random


def levels(R):
    return [1 << j for j in range(1, R.bit_length())]


def route(R, sample):
    current = [0, 0, 0]
    pieces = []
    for d in levels(R):
        for axis, terminal in enumerate(sample):
            nxt = d * terminal // R
            pieces.append((axis, nxt - current[axis], d))
            current[axis] = nxt
    return pieces


def walk(point, pieces):
    point = list(point)
    for axis, length, _ in pieces:
        sign = 1 if length >= 0 else -1
        for _ in range(abs(length)):
            if sign < 0:
                point[axis] -= 1
            yield (tuple(point), axis)
            if sign > 0:
                point[axis] += 1


def sorted_route(items):
    key = {1: 0, 2: 1, 0: 2}
    items = items.copy()
    swaps = []
    for pos in range(1, len(items)):
        j = pos
        while j and key[items[j - 1][0]] > key[items[j][0]]:
            left, right = items[j - 1], items[j]
            swaps.append((left, right))
            items[j - 1], items[j] = right, left
            j -= 1
    return items, swaps


def check_paths(R, b):
    choices = range(R // 2, R)
    samples = len(choices) ** 3
    total = Counter()
    segment_usage = {(d, axis): Counter() for d in levels(R) for axis in range(3)}
    control = Counter()
    swap_count = 0
    for xyz in product(choices, repeat=3):
        x, y, z = xyz
        pieces = route(R, xyz)
        ordered, swaps = sorted_route(pieces)
        swap_count += len(swaps)
        assert all(left[1] * right[1] <= left[2] * right[2] for left, right in swaps)
        p = [0, 0, 0]
        for axis, length, d in pieces:
            assert 0 < length <= d
            segment_usage[d, axis].update(walk(p, [(axis, length, d)]))
            p[axis] += length
        assert tuple(p) == xyz
        assert b > 2 * x
        mirrored = [(axis, size if axis == 0 else -size, d)
                    for axis, size, d in reversed(pieces)]
        full = [*pieces, (0, b - 2 * x, 0), *mirrored]
        edges = list(walk((0, 0, 0), full))
        assert len(edges) == b + 2 * y + 2 * z == len(set(edges))
        assert all(0 <= p[0] <= b and 0 <= p[1] < R and 0 <= p[2] < R for p, _ in edges)
        total.update(edges)
        # The sorted left endpoint is y, z, x. Mirror and reverse it on the right.
        sorted_mirror = [(a, n if a == 0 else -n, d) for a, n, d in reversed(ordered)]
        restored = [*ordered, (0, b - 2 * x, 0), *sorted_mirror]
        ordinary = [(1, y, 0), (2, z, 0), (0, b, 0), (2, -z, 0), (1, -y, 0)]
        assert list(walk((0, 0, 0), restored)) == list(walk((0, 0, 0), ordinary))
        control.update(walk((0, 0, 0), ordinary[:2]))
    for (d, _), edges in segment_usage.items():
        assert max(edges.values()) * d**2 <= 16 * samples
        assert sum(edges.values()) <= d * samples
        assert sum(n * n for n in edges.values()) * d <= 16 * samples**2
    assert all(control[((0, j, 0), 1)] == samples for j in range(R // 2))
    mass = Fraction(sum(n * n for n in total.values()), samples**2)
    assert mass <= 100 * (1 + Fraction(b, R**2))
    return samples, swap_count, mass


# Products on Q_8, embedded as integral quaternions to keep the path averages exact.
def mul(a, b):
    r, i, j, k = a
    s, x, y, z = b
    return (r*s-i*x-j*y-k*z, r*x+i*s+j*z-k*y, r*y-i*z+j*s+k*x, r*z+i*y-j*x+k*s)


def conj(q):
    return q[0], -q[1], -q[2], -q[3]


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def check_connections(R, b):
    rng = Random(287 + R)
    field = {}
    choices = range(R // 2, R)
    checks = 0
    nonzero = 0

    def line(start, parts):
        p = list(start)
        q = (1, 0, 0, 0)
        for axis, n, _ in parts:
            for edge in walk(p, [(axis, n, 0)]):
                if edge not in field:
                    j, sign = rng.randrange(4), rng.choice((-1, 1))
                    field[edge] = tuple(sign * int(i == j) for i in range(4))
                q = mul(q, field[edge] if n > 0 else conj(field[edge]))
            p[axis] += n
        return q

    def move(p, axis, n):
        out = list(p)
        out[axis] += n
        return out

    for orientation in (-1, 1):
        left = (0, 0, 0, 0)
        right = (b, 0, 0, 0)
        scales = [1, 1, 1, 1]
        updates = [(axis, 2*d) for d in [1] + levels(R)[:-1] for axis in (1, 2, 3)]
        for axis, new in [*updates, (3, 0)]:
            other = [a for a in (1, 2, 3) if a != axis]
            sign = orientation if axis == 3 else 1
            for o in choices:
                t, tt = sign * (scales[axis] * o // R), sign * (new * o // R)
                a, c = move(left, axis, t), move(right, axis, t)
                al, ar = line(left, [(axis, t, 0)]), line(right, [(axis, t, 0)])
                dl, dr = line(a, [(axis, tt-t, 0)]), line(c, [(axis, tt-t, 0)])
                full_diff = inner_diff = (0, 0, 0, 0)
                for pair in product(choices, repeat=2):
                    parts = [(ax, (orientation if ax == 3 else 1) * (scales[ax]*s//R), 0)
                             for ax, s in zip(other, pair)]
                    middle = [*parts, (0, b, 0), *((ax, -n, 0) for ax, n, _ in reversed(parts))]
                    old = line(left, [(axis, t, 0), *middle, (axis, -t, 0)])
                    nxt = line(left, [(axis, tt, 0), *middle, (axis, -tt, 0)])
                    full_diff = add(full_diff, difference(nxt, old))
                    inside = mul(mul(dl, line(move(left, axis, tt), middle)), conj(dr))
                    inner_diff = add(inner_diff, difference(inside, line(a, middle)))
                assert mul(mul(al, inner_diff), conj(ar)) == full_diff
                assert sum(x*x for x in full_diff) == sum(x*x for x in inner_diff)
                checks += 1
                nonzero += any(full_diff)
            scales[axis] = new
    return checks, nonzero


if __name__ == "__main__":
    for radius in (2, 4, 8, 16):
        for length in (radius**2, 3*radius**2+1):
            count, swaps, mass = check_paths(radius, length)
            print(f"R={radius} b={length} paths={count} swaps={swaps} squared_occupancy={mass}")
    for radius in (2, 4, 8):
        checks, nonzero = check_connections(radius, radius**2 + 3)
        print(f"R={radius} Q8_connection_checks={checks} nonzero={nonzero}")
