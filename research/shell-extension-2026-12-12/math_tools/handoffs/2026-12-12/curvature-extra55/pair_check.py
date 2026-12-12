"""Exact Bianchi certificates for PAIR.md. Standard library only."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run this check with assertions enabled.")


def step(x, i, sign=1):
    return tuple(v + sign*(k == i) for k, v in enumerate(x))


def cubes(p):
    x, i, j = p
    for k in range(4):
        if k in (i, j):
            continue
        for s in (-1, 1):
            v = x if s == 1 else step(x, k, -1)
            faces = [(step(x, k, s), i, j)]
            for a, b in ((i, j), (j, i)):
                for z in (v, step(v, b)):
                    faces.append((z, *sorted((a, k))))
            assert p not in faces and len(set(faces)) == 5
            yield faces


def scheme(roots):
    seen = set(roots)
    active = seen
    layers = []
    for _ in range(2):
        rows = [(p, *others) for p in sorted(active)
                for others in cubes(p) if not seen.intersection(others)]
        active = {q for row in rows for q in row[1:]}
        seen = seen | active
        layers.append(rows)
    return layers


ORIGIN = (0,)*4
P = (ORIGIN, 0, 3)
DELTA = Q(1, 100)
PI_LOW = Q(314159, 100000)
PI_UP = Q(314160, 100000)
THETA = PI_LOW-DELTA
CENTRAL = 2 - DELTA**2/2
LIMIT = 12*PI_UP**2/11


def pi_bounds(n):
    return 4*sum((-1)**j*(Q(1, 2)**(2*j+1) + Q(1, 3)**(2*j+1))/(2*j+1)
                 for j in range(n))


@lru_cache(None)
def g(y):
    assert 0 <= y <= Q(7, 10)
    assert y*PI_UP - 2 <= y*y/2
    return (sum(Q(comb(2*n, n), 4**n * (2*n+1) * (2*n+2))*y**(2*n+2)
                for n in range(8)) + y**18/(17*18*(1-y*y)))


def nonincident():
    for t in (Q(1, 2),):
        far = 2*CENTRAL + 8*THETA*t - 40*g(t)
        assert far > Q(1078, 100)
    endpoints = {ORIGIN, step(ORIGIN, 0)}
    count = 0
    bound = far
    for v in product(range(-2, 3), repeat=3):
        x = (*v, 0)
        for i in range(3):
            if endpoints.intersection((x, step(x, i))):
                continue
            count += 1
            primary, second = scheme({P, (x, i, 3)})
            occur = Counter(q for row in primary for q in row[1:])
            paid = Counter()
            coefficient = 0
            for row in primary:
                t = Q(7, 20) if any(occur[q] > 1 for q in row[1:]) else Q(7, 10)
                coefficient += t
                for q in row[1:]:
                    paid[q] += t
            initial = paid.copy()
            for q, *others in second:
                if occur[q] != 1:
                    continue
                unit = initial[q]/8
                paid[q] -= unit
                for face in others:
                    paid[face] += unit
            value = 2*CENTRAL + THETA*coefficient - sum(g(y) for y in paid.values())
            bound = min(bound, value)
    assert count == 364
    assert bound > Q(1078, 100) > LIMIT
    print(f"Nonincident: {count} near placements and the far class, S > 10.78.")


def group_table(roots, first_count, secondary_count):
    primary, second = scheme(roots)
    occur = Counter(q for row in primary for q in row[1:])
    shared = {q for q, n in occur.items() if n > 1}
    assert all(occur[q] == 2 for q in shared)
    assert len(shared) == 6-len(roots)
    assert all(sum(q in shared for q in row[1:]) == 1 for row in primary)
    assert all(row[0] not in shared for row in second)
    all_second = Counter(q for row in second for q in row[1:])
    for common in shared:
        first = {q for row in primary if common in row for q in row[1:] if q != common}
        assert len(first) == 8
        assert Counter(sum(row[0] == q for row in second) for q in first) == first_count
        new = Counter(all_second[q] for row in second if row[0] in first for q in row[1:])
        assert new == secondary_count

    def cost(t):
        total = sum(c*g(t*(1-Q(n, 9))) for n, c in first_count.items())
        return total + sum(c*g(n*t/9)/n for n, c in secondary_count.items())

    weights = [(t, cost(t)) for t in (Q(n, 10) for n in range(8))]
    for j in range(1571):
        x = Q(j, 500)
        low_action = sum((-1)**(k+1)*x**(2*k)/factorial(2*k) for k in range(1, 9))
        lower = low_action + max(2*t*(THETA-x-Q(1, 500))-charge for t, charge in weights)
        assert lower > Q(17, 10)
    lower = len(roots)*CENTRAL + len(shared)*Q(17, 10)
    assert lower > Q(1078, 100) > LIMIT
    print(f"{len(roots)} roots, {len(shared)} groups, 1571 angle intervals, S > 10.78.")


if __name__ == "__main__":
    assert PI_LOW < pi_bounds(16) < pi_bounds(17) < PI_UP
    nonincident()
    group_table({P, (step(ORIGIN, 0), 0, 3)}, {1: 6, 3: 2}, {1: 40, 2: 14, 4: 6})
    group_table({(ORIGIN, i, 3) for i in range(3)}, {1: 4, 2: 4}, {1: 44, 2: 16})
