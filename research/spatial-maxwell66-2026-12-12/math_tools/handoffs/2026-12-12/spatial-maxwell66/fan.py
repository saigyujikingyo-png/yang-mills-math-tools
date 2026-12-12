"""Exact edge occupation checks for PERIMETER, using only the standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json


def segment(start, end):
    point = list(start)
    axis, = [i for i, (x, y) in enumerate(zip(start, end)) if x != y]
    sign = 1 if start[axis] < end[axis] else -1
    for _ in range(abs(start[axis] - end[axis])):
        old = tuple(point)
        point[axis] += sign
        yield axis, min(old, tuple(point))


def bend(t, y, z, pivot):
    out = []
    start = (t // 2, y // 2, z // 2)
    for end in ((pivot, y // 2, z // 2), (pivot, y, z // 2),
                (pivot, y, z), (t, y, z)):
        if end != start:
            out.extend(segment(start, end))
        start = end
    assert len(set(out)) == len(out) <= 3 * t
    return out


def layer(t):
    hits = Counter()
    total = (t - t // 2) * t * t
    for y, z, pivot in product(range(t), range(t), range(t // 2, t)):
        hits.update(bend(t, y, z, pivot))
    for (axis, pos), count in hits.items():
        assert t // 2 <= pos[0] < t
        assert count * t * t <= (5, 4, 2)[axis] * total
    assert sum(hits.values()) == (t - t // 2) * total + (t - max(1, t // 2)) * total
    energy = Fraction(sum(c * c for c in hits.values()), total ** 2)
    assert energy <= Fraction(15, t)
    return len(hits), total, energy


def completed(r, u, y, z, j, k):
    scales = [2**a for a in range(r.bit_length())]
    loc = []
    for t, pivot in zip(scales, j, strict=True):
        loc.extend(bend(t, t * y // r, t * z // r, pivot))
    loc.extend(segment((r, y, z), (u - r, y, z)))
    for t, pivot in zip(scales, k, strict=True):
        for axis, (x, a, b) in bend(t, t * y // r, t * z // r, pivot):
            loc.append((axis, (u - x - int(axis == 0), a, b)))
    assert len(loc) == len(set(loc)) == u + 2 * (y + z)
    # Directed incidence in the frame from left to right.
    balance = Counter()
    for axis, pos in loc:
        end = list(pos)
        end[axis] += 1
        orientation = -1 if pos[0] > u - r and axis else 1
        balance[pos] -= orientation
        balance[tuple(end)] += orientation
    assert {x: v for x, v in balance.items() if v} == {(0, 0, 0): -1, (u, 0, 0): 1}
    return loc


def check():
    tot = 0
    e = Fraction(0)
    output = []
    for t in (1, 2, 4, 8, 16, 32):
        edges, cases, dt = layer(t)
        e += dt
        tot += cases
        assert e <= 16
        output.append([t, edges, cases, str(dt)])
    full = 0
    for r in (1, 2, 4, 8):
        u = 4*r + 1
        pivots = list(product(*(range(t // 2, t) for t in (1 << k for k in range(r.bit_length())))))
        counter = Counter()
        n = 0
        for y, z, j, k in product(range(r), range(r), pivots, pivots):
            counter.update(completed(r, u, y, z, j, k))
            n += 1
        energy = Fraction(sum(c*c for c in counter.values()), n*n)
        exact = 2 * sum(Fraction(d[3]) for d in output if d[0] <= r) + Fraction(u-2*r, r*r)
        assert exact == energy <= 32 + Fraction(u - 2*r, r*r)
        full += n
    return dict(layers=output, layer_cases=tot, both_ends=full, half_energy=str(e))


if __name__ == '__main__':
    print(json.dumps(check(), sort_keys=True))
