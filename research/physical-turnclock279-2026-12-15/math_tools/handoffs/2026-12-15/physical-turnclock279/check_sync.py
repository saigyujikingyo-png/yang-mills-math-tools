"""Exact offline checks for the finite identities in SYNC.md."""
from fractions import Fraction as F
from itertools import product
from math import prod


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def kron(x, y):
    return tuple(a * b for a in x for b in y)


def path_mass(A, a, allowed, n):
    v = tuple(x * b for x, b in zip(a, allowed))
    for _ in range(n):
        v = tuple(x * b for x, b in zip(mv(A, v), allowed))
    return dot(a, v)


def test_hit():
    U = ((F(4, 5), F(1, 5)), (F(1, 5), F(4, 5)))
    UU = tuple(kron(x, y) for x in U for y in U)
    count = 0
    for q in (F(1, 2), F(2, 3), F(3, 4), F(4, 5)):
        aa = [x for x in product(range(1, 7), repeat=2)
              if all(q * b <= a for a, b in zip(x, mv(U, x)))]
        for x, y in product(aa, repeat=2):
            for A, a, b, discount in ((U, x, y, q),
                                       (UU, kron(x, x), kron(y, y), q * q)):
                allowed = [u > v for u, v in zip(a, b)]
                if not any(allowed) or all(allowed):
                    continue
                for n in (1, 3, 5):
                    hit = path_mass(A, a, [True] * len(a), n) - path_mass(A, a, allowed, n)
                    assert hit * discount ** n <= dot(a, b)
                    count += 1
    return count


def trace2(M):
    return sum(M[i][j] * M[j][i] for i, j in product(range(2), repeat=2))


def test_blocks():
    # Each block is eight transitions. The anchor pair is (2,6).
    # Three shifts are checked at positions (1,5), (2,6), (3,7).
    W = ((4, 1), (1, 3))

    def weight(path):
        return prod(W[x][y] for x, y in zip(path, path[1:]))

    count = 0
    for h, b in (((1, 0, 1), (1, 0, 0)),
                 ((1, 0, 0), (1, 1, 0)),
                 ((0, 1, 1), (0, 0, 1))):
        mats = [[[0, 0], [0, 0]] for _ in range(6)]

        def flags(p):
            old = bool(h[p[2] + p[6]])
            new = [bool(b[p[j] + p[j + 4]]) for j in (1, 2, 3)]
            down = old and not all(new)
            up = not old and any(new)
            return old, old and not down, old or up, down, up, down or up

        for p in product(range(2), repeat=9):
            w = weight(p)
            for M, use in zip(mats, flags(p)):
                if use:
                    M[p[0]][p[8]] += w
        for M in mats:
            assert M[0][1] == M[1][0]
        exact = [0] * len(mats)
        forward = reverse = old_total = 0
        phi = (2, 3)
        open_mass = 0
        for p in product(range(2), repeat=16):
            p2 = p + p
            weight0 = weight(p2[:17])
            mask1 = flags(p2[:9])
            mask2 = flags(p2[8:17])
            for j in range(len(mats)):
                if mask1[j] and mask2[j]:
                    exact[j] += weight0
            old = all(h[p2[j] + p2[j + 4]] for j in (2, 6, 10, 14))
            new_even = all(b[p2[j] + p2[j + 4]] for j in (1, 2, 3, 9, 10, 11))
            any_all = any(all(b[p2[j + t] + p2[j + t + 4]]
                              for j in (2, 6, 10, 14)) for t in (-1, 0, 1))
            if old:
                old_total += weight0
            if old and not new_even:
                assert mask1[0] and mask2[0] and not (mask1[1] and mask2[1])
                forward += weight0
            if any_all and not old:
                assert mask1[2] and mask2[2]
                reverse += weight0
            if mask1[4] and mask2[4]:
                for end in (0, 1):
                    open_mass += phi[p[0]] * weight(p + (end,)) * phi[end]
            count += 1
        assert exact == [trace2(M) for M in mats]
        assert forward <= exact[0] - exact[1]
        assert reverse <= exact[2] - old_total
        assert open_mass == dot(mv(mats[4], phi), mv(mats[4], phi))
    return count


if __name__ == '__main__':
    print('rational first-hit bounds', test_hit())
    print('weighted ring paths', test_blocks())
