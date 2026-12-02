"""Exact cube character integral and digital spherical-cap checks."""

import itertools
import json
from fractions import Fraction
from math import isqrt, prod
from random import Random


def quaternion_group():
    # 0..3 = 1,i,j,k, then their negatives. Each coordinate has variance 1/4.
    units = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    def multiply(a, b):
        p = units[a % 4][b % 4] * (-1 if (a >= 4) != (b >= 4) else 1)
        return abs(p)-1 + (4 if p < 0 else 0)
    return [[multiply(a, b) for b in range(8)] for a in range(8)]


def cube_integral():
    group = quaternion_group()
    inv = [row.index(0) for row in group]
    edges = [(v, a) for v in range(8) for a in range(3) if not v & (1 << a)]
    tree = {(v & (v-1), (v & -v).bit_length()-1) for v in range(1, 8)}
    free = [edges.index(edge) for edge in edges if edge not in tree]
    assert len(tree) == 7 and len(free) == 5
    faces = []
    for u, v in itertools.combinations(range(3), 2):
        for origin in range(8):
            if not origin & ((1 << u) | (1 << v)):
                faces.append(tuple(edges.index(e) for e in [
                    (origin, u), (origin ^ (1 << u), v),
                    (origin ^ (1 << v), u), (origin, v)]))
    total = 0
    links = [0]*12
    tr = [1, 0, 0, 0, -1, 0, 0, 0]
    for values in itertools.product(range(8), repeat=5):
        for index, value in zip(free, values, strict=True):
            links[index] = value
        def face_trace(face):
            a, b, c, d = (links[i] for i in face)
            return tr[group[group[group[a][b]][inv[c]]][inv[d]]]
        total += prod(face_trace(face) for face in faces)
    result = Fraction(total, 8**5)
    assert result == Fraction(1, 1024)
    return str(result)


def cap_check(radius, h):
    divisor = 32 * (1 + isqrt(h))   # 32 ceil(sqrt(1+h)) for integer h
    d2 = divisor**2
    assert radius >= 10*d2
    first_t = (radius*(d2-2) + d2-1)//d2
    last_t = radius*(d2-1)//d2
    last_i = radius//(12*divisor)  # i,j run through 3 times these indices
    count = (last_t-first_t+1)*(last_i+1)**2
    rng = Random(405006 + h)
    samples = list(itertools.product((first_t, last_t), (0, last_i), (0, last_i)))
    samples.extend((rng.randint(first_t, last_t), rng.randint(0, last_i), rng.randint(0, last_i))
                   for _ in range(1000))
    for t, u, v in samples:
        i, j = 3*u, 3*v
        k4 = (2*radius+1)**2 - 4*(t*t+i*i+j*j)
        k = isqrt(k4)//2
        k += (2*k+1)**2 < k4
        for shift in (0, h):
            lower = 4*(radius+shift)**2
            upper = 4*(radius+shift+1)**2
            for di, dj in ((1,0), (2,1), (1,2), (0,1)):
                norm4 = (2*(t+shift))**2 + (2*i+di)**2 + (2*j+dj)**2 + (2*k)**2
                assert lower <= norm4 < upper
    return {"r":radius, "width":h, "pairs":count, "paired_locations_checked":len(samples)}


if __name__ == "__main__":
    print(json.dumps({"cube_half_trace_integral":cube_integral(),
                      "caps":[cap_check(r,h) for r,h in [(400000,1),(1000000,4),(2000000,16)]]},
                     indent=2))
