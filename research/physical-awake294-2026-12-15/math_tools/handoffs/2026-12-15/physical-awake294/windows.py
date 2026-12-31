"""Finite checks for Window W10, Heat H8 and the six-cycle comparison."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


def based_cycles(dim, length):
    root = (0,) * dim
    path = [root]
    occupied = {root}

    def extend(steps_left):
        for axis, sign in product(range(dim), (-1, 1)):
            old = path[-1]
            new = old[:axis] + (old[axis] + sign,) + old[axis + 1:]
            if steps_left == 1:
                if new == root:
                    yield tuple(path)
                continue
            if new in occupied or sum(map(abs, new)) > steps_left - 1:
                continue
            path.append(new)
            occupied.add(new)
            yield from extend(steps_left - 1)
            occupied.remove(new)
            path.pop()

    yield from extend(length)


def classify(loop):
    coords = tuple(zip(*loop))
    spans = sorted(max(x) - min(x) for x in coords if max(x) > min(x))
    if spans == [1, 1]:
        return "square"
    if spans == [1, 2]:
        return "rectangle"
    assert spans == [1, 1, 1]
    u, v = set(product(*(set(x) for x in coords))) - set(loop)
    dist = sum(abs(a - b) for a, b in zip(u, v))
    return {1: "chair", 3: "opposite"}[dist]


def check_cycles():
    for dim in (2, 3, 4):
        counts = {}
        for length in (4, 5, 6, 7):
            raw = Counter(map(classify, based_cycles(dim, length)))
            for name, value in raw.items():
                # Each unoriented translated template gives 2k based walks.
                assert value % (2 * length) == 0
                counts[name] = value // (2 * length)
        expected = Counter(square=comb(dim, 2), rectangle=2 * comb(dim, 2),
                           chair=12 * comb(dim, 3), opposite=4 * comb(dim, 3))
        assert counts == dict(+expected)
        print(f"d={dim}  {counts}")


# Each listed 4-vector is a quaternion numerator. All the identities below
# are multilinear, so common norm denominators cancel from both sides.
units = [tuple(sign * int(axis == i) for i in range(4))
         for axis, sign in product(range(4), (-1, 1))]


def mul(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def star(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def word(seq):
    ans = (1, 0, 0, 0)
    for q in seq:
        ans = mul(ans, q)
    return ans


def matrix_product(left, right):
    cols = list(zip(*right))
    return [[sum(a * b for a, b in zip(row, col)) for col in cols]
            for row in left]


def check_characters():
    # Signed coordinate units integrate every quadratic exactly as S^3 Haar.
    for i, j in product(range(4), repeat=2):
        assert sum(q[i] * q[j] for q in units) == 2 * int(i == j)
    actual = [(1, 2, -1, 2), (3, -5, 2, 1), (4, -1, 2, 6),
              (2, 4, 3, -2), (-2, 7, 1, 3), (1, -3, -7, -1)]
    centers = [(4, -1, 1, 2), (1, 3, 1, 7), (1, -4, 2, -3),
               (3, -1, -2, -1), (7, 1, 3, 4), (1, 3, 7, -2)]
    for length in (4, 6):
        weights = [[int(i == j) for j in range(8)] for i in range(8)]
        for y, u in zip(actual[:length], centers[:length]):
            factor = [[4 * word([star(a), y, b, star(u)])[0]
                       for b in units] for a in units]
            weights = matrix_product(weights, factor)
        lhs = Fraction(sum(weights[i][i] for i in range(8)), 8 ** length)
        rhs = 4 * word(actual[:length])[0] * word(centers[:length])[0]
        assert lhs == rhs != 0
        print(f"{length}-cycle, frame integral numerator = {rhs}")
    a, b = word(actual[:3]), word(actual[3:])
    lhs = Fraction(sum(mul(y, a)[0] * mul(star(y), b)[0] for y in units), 8)
    assert lhs == Fraction(mul(a, b)[0], 4) != 0
    print(f"shared-edge integral numerator = {lhs}")


def check_powers():
    higher = Fraction(8, 3)
    assert min(4 * higher, 6 * higher, 6 + higher, 8, 4 + 4) == 8
    assert (2 * 4, 2 * 6, 2 * 8) == (8, 12, 16)
    assert Fraction(1, 12) * 4 - Fraction(5, 12) == -Fraction(1, 12)
    assert Fraction(1, 12) * 5 - Fraction(3, 2) == -Fraction(13, 12)
    print("powers checked: I, J and the squared remainder have weights 8, 12, 16")


if __name__ == "__main__":
    check_cycles()
    check_characters()
    check_powers()
