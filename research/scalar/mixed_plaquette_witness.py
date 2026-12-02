"""Enumerate actual periodic cubic Wilson loops and certify the omitted witness fraction."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product


def shifted(vertex, offset, side):
    return tuple((a + b) % side for a, b in zip(vertex, offset))


def bond(i, j):
    return (i, j) if i < j else (j, i)


def cycles_at_zero(side, max_size=6):
    root = (0, 0, 0)
    chosen = {root}
    path = [root]
    cycles = {length: set() for length in range(4, max_size + 1)}
    steps = [tuple(sign if i == axis else 0 for i in range(3))
             for axis, sign in product(range(3), (-1, 1))]

    def traverse():
        for step in steps:
            y = shifted(path[-1], step, side)
            if y == root:
                if len(path) in cycles:
                    edges = frozenset(bond(x, z) for x, z in zip(path, path[1:] + [root]))
                    cycles[len(path)].add(edges)
            elif len(path) < max_size and y not in chosen:
                remaining = max_size - len(path)
                if sum(min(a, side - a) for a in y) > remaining:
                    continue
                chosen.add(y)
                path.append(y)
                traverse()
                path.pop()
                chosen.remove(y)
    traverse()
    return cycles


def haar_norm(loops, side, length, displacement=1):
    offsets = [(0, 0, 0), (displacement, 0, 0), (0, displacement, 0),
               (displacement, displacement, 0)]
    signs = 1, -1, -1, 1
    value = 0
    for loop in loops:
        translated = [frozenset(bond(shifted(a, offset, side), shifted(b, offset, side))
                                for a, b in loop) for offset in offsets]
        value += sum(signs[i] * signs[j] for i, j in product(range(4), repeat=2)
                     if translated[i] == translated[j])
    return F(side ** 3 * value, 16 * length)


def certificate(side, n, beta, k4, km, height):
    volume = side ** 3
    r0 = beta / 4
    t2 = (beta / 2) ** 2
    # Bessel series: r0*exp(-t²) <= I2/I1 <= r0*exp(t²).
    rlo, rhi = r0 * (1 - t2), r0 / (1 - t2)
    em = (1 + 16 * (k4 + km)) * (12 * volume * beta) ** (height + 1)
    # Both Haar squared norms >= 1 for these boxes; sqrt(2) <= 2.
    dr, dd = 2 * em / rlo ** height, 2 * em / rlo ** 4
    change = 24 * (n + 2) * volume * beta
    assert 0 <= max(dr, dd, change) < 1
    # Divide (3) by the exact leading fraction (km/k4)*r^(2m-8).
    low = ((1 - change) * (1 - dr) ** 2 /
           ((1 + dd) ** 2 * (1 + km / k4 * rhi ** (2 * height - 8))))
    high = (1 + dr) ** 2 / ((1 - change) * (1 - dd) ** 2)
    return low, high


def show(frac):
    with localcontext() as ctx:
        ctx.prec = 4
        return Decimal(frac.numerator) / Decimal(frac.denominator)


def main():
    for side, height, expected in ((5, 5, F(1, 15)), (6, 6, F(133, 18)), (7, 6, F(22, 3))):
        loops = cycles_at_zero(side)
        k4 = haar_norm(loops[4], side, 4)
        km = haar_norm(loops[height], side, height)
        assert k4 == F(3 * side ** 3, 4)
        assert km / k4 == expected
        for displacement in (2, side - 1):
            assert haar_norm(loops[4], side, 4, displacement) == k4
            assert haar_norm(loops[height], side, height, displacement) == km
        counts = [F(side ** 3 * len(loops[l]), l) for l in (4, 5, 6)]
        assert all(c.denominator == 1 for c in counts)
        lo, hi = certificate(side, 6, F(1, 10 ** 50), k4, km, height)
        assert 1 - F(1, 10 ** 14) < lo <= hi < 1 + F(1, 10 ** 14)
        print(f"L={side}, simple loops length 4/5/6={','.join(str(x) for x in counts)};"
              f" omitted coefficient={expected}; relative interval-minus-one [{show(lo-1):.3E}, {show(hi-1):.3E}]")


if __name__ == "__main__":
    main()
