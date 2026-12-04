"""Certify a two-by-two curvature-energy response on the infinite four-dimensional lattice."""
from functools import cache
from fractions import Fraction
from math import comb


@cache
def plane_paths(n, x, y):
    u, v = n + x + y, n + x - y
    if u % 2 or not (0 <= u <= 2 * n and 0 <= v <= 2 * n):
        return 0
    return comb(n, u // 2) * comb(n, v // 2)


def shifted(point, changes):
    out = list(point)
    for axis, step in changes:
        out[axis] += step
    return tuple(out)


def response_intervals(steps):
    if steps <= 0 or steps % 2:
        raise ValueError("the remainder majorant requires an even positive step count")
    binoms = [[comb(n, k) for k in range(n + 1)] for n in range(steps + 1)]
    divisor = 8 ** steps

    def paths(n, point):
        x, y, z, t = point
        if (n - sum(point)) % 2:
            return 0
        return sum(binoms[n][k] * plane_paths(k, x, y) * plane_paths(n - k, z, t)
                   for k in range((x + y) % 2, n + 1, 2))

    @cache
    def green_numerator(point):
        accum = 0
        for n in range(steps):
            accum = 8 * accum + paths(n, point)
        return accum

    def green(point):
        return green_numerator(tuple(sorted(map(abs, point))))

    def second(point, i, k):
        return (green(shifted(point, [(i, 1), (k, -1)]))
                - green(shifted(point, [(i, 1)]))
                - green(shifted(point, [(k, -1)])) + green(point))

    tail = paths(steps, (0, 0, 0, 0))

    def square_interval(numer):
        # All four curl multipliers have absolute value <= 1.
        return max(abs(numer) - tail, 0) ** 2, (abs(numer) + tail) ** 2

    @cache
    def phi(x, y, z, t):
        p = (x, y, z, t)
        diagonal = [square_interval(second(p, i, i) + second(p, 2, 2)) for i in (0, 1)]
        off = [square_interval(second(p, i, k)) for i, k in [(0, 1), (1, 0)]]
        lower = sum(v[0] for v in diagonal) - sum(v[1] for v in off)
        upper = sum(v[1] for v in diagonal) - sum(v[0] for v in off)
        return Fraction(3 * lower, 2 * divisor ** 2), Fraction(3 * upper, 2 * divisor ** 2)

    def response(x, y, t):
        at_zero = phi(x, y, 0, t)
        at_one = phi(x, y, 1, t)
        return at_zero[0] - at_one[1], at_zero[1] - at_one[0]

    matrix = [[response(x, y, t) for t in (1, 2)] for x, y in [(0, 0), (1, 0)]]
    w0 = phi(0, 0, 0, 0)
    w1 = phi(1, 0, 0, 0)
    witness = [[w0, w1], [w1, w0]]
    source = [[tuple(2 * x for x in response(0, 0, i + j)) for j in (1, 2)] for i in (1, 2)]
    return matrix, witness, source, Fraction(tail, divisor)


def product(a, b):
    values = [x * y for x in a for y in b]
    return min(values), max(values)


def negate(a):
    return -a[1], -a[0]


def det_interval(matrix):
    direct = product(matrix[0][0], matrix[1][1])
    cross = product(matrix[0][1], matrix[1][0])
    return direct[0] - cross[1], direct[1] - cross[0]


def relative_lower(matrix, witness, source):
    def adjoint(gram):
        return [[gram[1][1], negate(gram[0][1])], [negate(gram[1][0]), gram[0][0]]]

    adj_source = adjoint(source)
    adj_witness = adjoint(witness)
    trace_upper = 0
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for ell in range(2):
                    term = product(adj_source[i][j], matrix[k][j])
                    term = product(term, adj_witness[k][ell])
                    trace_upper += product(term, matrix[ell][i])[1]
    determinant = det_interval(matrix)
    assert determinant[0] > 0 and trace_upper > 0
    return determinant[0] ** 2 / trace_upper


def main():
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=256)
    args = parser.parse_args()
    matrix, witness, source, tail = response_intervals(args.steps)
    determinant = det_interval(matrix)
    print("number of exact walk steps", args.steps)
    print("single covariance tail", float(tail))
    for row in matrix:
        print("energy response intervals", [[float(x) for x in item] for item in row])
    print("determinant enclosure", [float(x) for x in determinant])
    for name, gram in [("witness", witness), ("source", source)]:
        for row in gram:
            print(name, [[float(x) for x in item] for item in row])
    frobenius2 = sum(max(abs(x) for x in item) ** 2 for row in matrix for item in row)
    trace_w = witness[0][0][1] + witness[1][1][1]
    trace_d = source[0][0][1] + source[1][1][1]
    if args.steps == 256:
        assert determinant[0] > Fraction(38561, 10 ** 11)
        assert determinant[1] < Fraction(40049, 10 ** 11)
        assert trace_w > 0 and trace_d > 0
    if determinant[0] > 0 and trace_w > 0 and trace_d > 0:
        crude_relative = determinant[0] ** 2 / (frobenius2 * trace_w * trace_d)
        print("relative lower bound from traces", float(crude_relative))
        sharp_relative = relative_lower(matrix, witness, source)
        print("relative lower bound from adjugates", float(sharp_relative))
        if args.steps == 256:
            assert sharp_relative > Fraction(153868, 100000000)


if __name__ == "__main__":
    main()
