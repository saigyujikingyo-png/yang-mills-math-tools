"""Exact 2x1 and 1x2 block tests, independent of Cusp394's code."""
from fractions import Fraction
from itertools import product
from math import prod

pairs = list(product(range(2), repeat=2))


def data(values):
    a, b, c, d, e, f = values
    table = ((a, b, c), (b, d, e), (c, e, f))

    def site(l, r, lo, hi):
        return table[l+r][lo+hi]

    # X = (A left, A right). H = (A bottom left, A top right).
    A = {(x, h, i): sum(site(x[0], m, h[0], i[0])*site(m, x[1], i[1], h[1])
                         for m in (0, 1))
         for x, h, i in product(pairs, repeat=3)}
    B = {(h, x, j): sum(site(x[1], j[0], h[1], m)*site(j[1], x[0], m, h[0])
                         for m in (0, 1))
         for h, x, j in product(pairs, repeat=3)}
    return site, A, B


def rectangular_power(arr):
    return sum(sum(arr[x, h, i]*arr[y, h, i] for h, i in product(pairs, repeat=2))**2
               for x, y in product(pairs, repeat=2))


def open_checks(M, value, bound):
    # Real symmetric tests with the second pair of indices diagonal.
    opened = {(i, k, j): sum(M[h, m, i, j]*M[m, h, k[::-1], j[::-1]]
                             for h, m in product(pairs, repeat=2))
              for i, k, j in product(pairs, repeat=3)}
    assert sum(abs(opened[i, i, j]) for i, j in product(pairs, repeat=2)) <= bound
    small, large = 0, 0
    for j in pairs:
        scores = [Fraction(0)]
        for q in product((-1, 0, 1), repeat=4):
            if q <= (0, 0, 0, 0):
                continue
            norm = sum(v*v for v in q)
            scores.append(Fraction(sum(q[a]*q[b]*opened[pairs[a], pairs[b], j]
                                       for a, b in product(range(4), repeat=2)), norm))
        small += min(scores)
        large += max(scores)
    # All independent choices across the four j values satisfy D2.
    assert value-bound <= 2*small <= 2*large <= value+bound


def one_order(A, B, bound=None):
    M = {(h, k, i, j): sum(B[h, x, j]*A[x, k, i] for x in pairs)
         for h, k, i, j in product(pairs, repeat=4)}
    real = sum(v*M[k, h, i[::-1], j[::-1]] for (h, k, i, j), v in M.items())
    if bound is not None:
        open_checks(M, real, bound)
    return real, sum(v*v for v in M.values())


def direct(site):
    # The period matrix [[3,1],[1,3]] has quotient Z/8 with class x-3y.
    return sum(prod(site(H[(p-1) % 8], H[p], V[(p+3) % 8], V[p]) for p in range(8))
               for H, V in product(product((0, 1), repeat=8), repeat=2))


if __name__ == '__main__':
    invalid = 0
    count = 0
    for values in product(range(3), repeat=6):
        site, A, B = data(values)
        p, q = rectangular_power(A), rectangular_power(B)
        value, ba = one_order(A, B, p)
        other, ab = one_order(B, A)
        assert value == other and abs(value) <= min(ab, ba)
        assert value*value <= p*q and p == q
        count += 1
        if min(ab, ba)**2 > p*q:
            invalid += 1
        if values == (0, 0, 0, 1, 0, 2):
            assert direct(site) == value
            assert (p, q, value, ba, ab) == (576, 576, 516, 656, 656)
            print('P2 Q2 Z BA AB', p, q, value, ba, ab)
    print('isotropic tensors, failures in both unweighted orders', count, invalid)
    print('independent rank-one or zero projector choices', count*41**4)
