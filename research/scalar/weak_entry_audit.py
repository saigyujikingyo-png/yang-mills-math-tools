"""Exact finite checks for three inferences in the weak-coupling comparison."""

from fractions import Fraction
from itertools import product
from math import comb, log, log1p


def check_covariance_and_order():
    moment = [1]
    for odd in (1, 3, 5):
        moment.append(odd * moment[-1])
    correction = moment[1] * moment[2] - moment[3]
    assert correction == -12
    print(f"Gaussian variance {moment[1]}, first quartic variation {correction}")

    rates = (Fraction(1, 2), Fraction(3, 4))
    for rate in rates:
        diagonal, opposite = (1 + rate) / 2, (1 - rate) / 2
        assert diagonal + opposite == 1 and opposite > 0
        assert diagonal - opposite == rate  # action on the antisymmetric vector
    assert rates[1] - rates[0] == Fraction(1, 4)
    print(f"transfer eigenvalue on the vacuum complement: {rates[0]} then {rates[1]}")


def connected(vertices):
    reached = {(0, 0)}
    pending = list(reached)
    while pending:
        x, y = pending.pop()
        for point in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
            if point in vertices and point not in reached:
                reached.add(point)
                pending.append(point)
    return reached == vertices


def check_shapes(n):
    grid = set(product(range(2 * n + 1), repeat=2))
    optional = sorted((x, y) for x, y in grid if x % 2 and y % 2)
    skeleton = grid.difference(optional)
    count = 0
    for mask in product((False, True), repeat=len(optional)):
        shape = skeleton.union(p for p, included in zip(optional, mask) if included)
        assert connected(shape) and (2 * n, 2 * n) in shape
        # Both extreme corners occur in [0,2n]^2, so its ambient L1 diameter is 4n.
        count += 1
    assert count == 2 ** (n * n)
    print(f"diameter {4*n}: {count} connected shapes containing the origin in this family")


def check_stars():
    eta = Fraction(1, 50)
    for sites in (4, 9, 16):
        absolute_sum = sum(comb(sites, selected) * eta**selected for selected in range(sites + 1))
        assert absolute_sum == (1 + eta)**sites
    for n in (4, 64, 256):
        log_sum = log(float(eta)) - 4 * (n - 1) + n * n * log1p(float(eta))
        print(f"square {n}x{n}: log of absolute star sum {log_sum:.3f}")
    assert log_sum > 0


if __name__ == "__main__":
    check_covariance_and_order()
    for width in (1, 2, 3):
        check_shapes(width)
    check_stars()
