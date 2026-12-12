"""Integer checks for STAR.md and the exponents and identities of TAIL.md."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations
from random import Random

if not __debug__:
    raise SystemExit("Run this check with assertions enabled.")

# Each quaternion is represented by twice its real components.
ONE = (2, 0, 0, 0)
ZERO = (0, 0, 0, 0)
HURWITZ = list(product([-1, 1], repeat=4)) + [
    tuple(sign*2 if j == i else 0 for j in range(4))
    for sign in (-1, 1) for i in range(4)
]


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sq(a):
    return dot(a, a)


def bar(q):
    return q[0], -q[1], -q[2], -q[3]


@lru_cache(None)
def mul(x, y):
    a, b, c, d = x
    w, h, j, k = y
    raw = (a*w-b*h-c*j-d*k, a*h+b*w+c*k-d*j,
           a*j-b*k+c*w+d*h, a*k+b*j-c*h+d*w)
    assert all(z % 2 == 0 for z in raw)
    return tuple(z//2 for z in raw)


def prod3(a, b, c):
    return mul(mul(a, b), c)


N = 3
PTS = tuple(product(range(N), repeat=4))
I = (1, 2, 3, 4)
SIGNS = tuple(product((-1, 1), repeat=4))
AXES = tuple(sign * i for i in I for sign in (-1, 1))
RNG = Random(547133)
ULINKS = {(v, i): RNG.choice(HURWITZ) for v in PTS for i in I}


@lru_cache(None)
def shift(v, i):
    axis, sign = abs(i)-1, (1 if i > 0 else -1)
    return tuple((a+sign) % N if j == axis else a for j, a in enumerate(v))


@lru_cache(None)
def link(v, i):
    return ULINKS[v, i] if i > 0 else bar(ULINKS[shift(v, i), -i])


@lru_cache(None)
def path(v, i, j):
    return mul(link(v, i), link(shift(v, i), j))


@lru_cache(None)
def curv(v, i, j):
    return minus(path(v, i, j), path(v, j, i))


@lru_cache(None)
def entry(v, i, j):
    if abs(i) == abs(j):
        return ZERO
    return minus(ONE, mul(path(v, i, j), bar(path(v, j, i))))


def triangle(v, i, j, k):
    # Return four times the real part, to match dot() and sq().
    return 2 * prod3(entry(v, i, j), entry(v, j, k), entry(v, k, i))[0]


def exact_star():
    row_sq = tr3 = 0
    for v in PTS:
        for i in AXES:
            row = ZERO
            for j in AXES:
                q = entry(v, i, j)
                assert bar(q) == entry(v, j, i)
                assert 4*q[0] == sq(q)
                row = plus(row, q)
            row_sq += sq(row)
        tr3 += sum(triangle(v, i, j, k) for i, j, k in permutations(AXES, 3))
    total_d = total_w = 0
    for signs in SIGNS:
        frame = tuple(a*b for a, b in zip(I, signs))
        d = w = 0
        for x in PTS:
            for j0, j in enumerate(frame):
                for k in frame[j0+1:]:
                    y = shift(shift(x, j), k)
                    for i in frame:
                        d += sq(minus(mul(link(x, i), curv(shift(x, i), j, k)),
                                      mul(curv(x, j, k), link(y, i))))
            for i, j, k in permutations(frame, 3):
                xj, xk, xm = shift(x, j), shift(x, k), shift(x, -i)
                xjm = shift(xj, -i)
                a = minus(mul(link(x, j), bar(link(xjm, i))),
                          mul(bar(link(xm, i)), link(xm, j)))
                b = minus(mul(bar(link(xk, i)), link(xk, j)),
                          mul(link(shift(xk, i), j), bar(link(shift(xk, j), i))))
                first = dot(curv(x, j, k), mul(a, curv(xjm, i, k)))
                last = dot(curv(x, j, k), mul(curv(x, i, k), b))
                assert first == triangle(xj, k, -j, -i)
                assert last == triangle(xk, j, -k, i)
                w += first + last
        assert 2*(d+w) == row_sq
        total_d += d
        total_w += w
    assert total_w == 4*tr3
    assert total_d == 4*(2*row_sq - tr3)
    print(f"STAR: 62208 signed triangle terms checked; "
          f"4 Dbar = {Q(total_d, 16)} = {Q(2*row_sq-tr3, 4)}.")


def tail():
    for j in range(1, 40):
        p = 4 - Q(1, 2+j)
        assert 2 < p < 4 and 1 + (p - 2)/2 < 2
        assert 4 - 2*p < 0 and 6 - 2*p < 0 and 7 - 2*p < 0
    for x, y, z in product(range(1, 22), repeat=3):
        # Capping the weight does not spoil the maximum point estimate.
        assert Q(min(x, z), min(y, z)) <= max(1, Q(x, y))
    for _ in range(400):
        g0, g1, x, y = (RNG.choice(HURWITZ) for _ in range(4))
        k = mul(g0, bar(g1))
        kk = mul(mul(g0, x), bar(mul(g1, y)))
        assert sq(minus(k, kk)) == sq(minus(x, y))
    print("TAIL: 39 exponents, 9261 capped ratios, 400 seam-frame differences checked.")


if __name__ == "__main__":
    exact_star()
    tail()
