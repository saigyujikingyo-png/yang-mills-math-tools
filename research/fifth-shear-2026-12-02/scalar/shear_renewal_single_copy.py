"""Single-copy bordered inertia, a calibrated two-copy row, and atomic controls."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import factorial, prod


def bordered_pencil(q, moments):
    """Return the (d+2)-square pencil from s_0 through s_(2d+1)."""
    if len(moments) < 2 or len(moments) % 2 or moments[0] <= 0:
        raise ValueError("need s_0 through s_(2d+1), with positive s_0")
    size = len(moments) // 2
    border = list(moments[:size])
    matrix = [
        [moments[i+j+1] - q*moments[i+j] for j in range(size)] + [border[i]]
        for i in range(size)
    ]
    return matrix + [border + [F(0)]]


def exterior_row(q, mean, coefficients):
    """Sparse pair-moment row for (q+mean-X-Y)(f(X)-f(Y))²/2."""
    row = defaultdict(F)
    for i, a in enumerate(coefficients):
        for j, b in enumerate(coefficients):
            for left, right, sign in ((i+j, 0, 1), (0, i+j, 1), (i, j, -2)):
                for dx, dy, weight in ((0, 0, q+mean), (1, 0, -1), (0, 1, -1)):
                    pair = tuple(sorted((left+dx, right+dy)))
                    row[pair] += F(sign, 2)*a*b*weight
    return {pair: weight for pair, weight in sorted(row.items()) if weight}


def raw_pair(row, stride=1, buffer=1, difference=1):
    """Apply the common buffered second time difference to each of the two moments."""
    raw = defaultdict(F)
    for pair, weight in row.items():
        for shifts in product(range(3), repeat=2):
            times = tuple(sorted(buffer+t*stride+i*difference for t, i in zip(pair, shifts)))
            raw[times] += weight * (-2)**shifts.count(1)
    return {times: weight for times, weight in sorted(raw.items()) if weight}


def pair_value(row, moments):
    return sum(weight*moments[i]*moments[j] for (i, j), weight in row.items())


def check_representations():
    from scalar.shear_renewal_transfer import compression_row

    points = (F(1, 8), F(3, 8), F(7, 8))
    masses = (F(2, 5), F(4, 3), F(3, 7))
    raw_moments = [sum(w*x**n for x, w in zip(points, masses)) for n in range(39)]
    stride, buffer, difference = 2, 1, 3
    moments = [
        raw_moments[buffer+n*stride] - 2*raw_moments[buffer+n*stride+difference]
        + raw_moments[buffer+n*stride+2*difference]
        for n in range(13)
    ]
    mean = moments[1] / moments[0]
    comparisons = 0
    for q in (F(1, 3), F(1, 2), F(4, 5)):
        for f in ((3,), (0, 1), (2, -1, 3), (3, 0, 1, -2)):
            two = exterior_row(q, mean, f)
            three = compression_row(q, f)
            triple_value = sum(w*moments[i]*moments[j]*moments[k]
                               for (i, j, k), w in three.items())
            assert moments[0]*pair_value(two, moments) == triple_value
            assert pair_value(raw_pair(two, stride, buffer, difference), raw_moments) == pair_value(two, moments)
            comparisons += 1

        for degree in range(1, 6):
            matrix = bordered_pencil(q, moments[:2*degree+2])
            zero = [F(0)] * (degree+2)
            unit = [1] + zero[1:]
            last = zero[:-1] + [1]
            basis = []
            for i in range(1, degree+1):
                v = zero.copy()
                v[0], v[i] = -moments[i]/moments[0], 1
                v[-1] = -(matrix[i][0]+v[0]*matrix[0][0])/moments[0]
                basis.append(v)
            basis.extend((unit, last))
            transformed = [
                [sum(a*matrix[i][j]*b for i, a in enumerate(u) for j, b in enumerate(v))
                 for v in basis] for u in basis
            ]
            assert transformed[-2][-2:] == [moments[1]-q*moments[0], moments[0]]
            assert transformed[-1][-2:] == [moments[0], 0]
            for i in range(degree):
                assert transformed[i][-2:] == [0, 0]
                for j in range(degree):
                    means = (moments[i+1]/moments[0], moments[j+1]/moments[0])
                    expected = (matrix[i+1][j+1] - means[0]*matrix[0][j+1]
                                - means[1]*matrix[i+1][0] + prod(means)*matrix[0][0])
                    assert transformed[i][j] == expected
            comparisons += 1
    return comparisons


def check_finite_degree():
    q, sigma, t = F(1, 2), F(1, 3), F(1, 16)
    upper = 1 - sigma*(1-q)/(1-t)
    first = upper+t-q
    off_square = (q-t)*(upper-q)
    assert first*q-off_square == t*upper
    assert (1-first)*(1-q)-off_square == sigma*(1-q)

    for m in range(1, 9):
        base = [F(m+j, 8*m) for j in range(m+1)]
        bound = (m+1) * F((14*m)**m, factorial(m))**2
        for power in (m+1, 2*m+10):
            y = 1 - F(1, 2**power)
            weight = min(1/(1+4*bound), (1-y)**6)
            values = [prod((y-other)/(x-other) for other in base if x != other) for x in base]
            assert (m+1) * sum(v**2 for v in values) <= bound
            # The degree-m form is a rank-one debit from a strictly positive diagonal.
            debit = weight*(y-q)*(m+1)/(1-weight) * sum(v**2/(q-x) for x, v in zip(base, values))
            assert debit < 1
            next_degree = weight*(1-weight)*((q-F(3, 16))*weight - (y-q)*(1-weight))
            assert next_degree < 0
    for power in range(2, 12):
        delta = F(1, 2**power)
        weight = delta**5
        high = 1-delta
        low = 1 - (1-weight)/(F(3, 2)-weight/delta)
        assert 0 < low < q < high
        assert (1-weight)/(1-low)+weight/delta == F(3, 2)
        assert (1-weight)/(1-low)**5 + weight/delta**5 <= 33
        assert (1-weight)*high+weight*low > q
    return dict(strictly_positive_sharp_example=str(upper), exact_next_degree_examples=16)


def atomic_index_cap(degree):
    """Integer ceiling log_2(m²+5m+3), additionally bounded by matrix size."""
    if degree < 0:
        raise ValueError("degree must be nonnegative")
    if degree == 0:
        return 1
    target = degree**2 + 5*degree + 3
    return min(degree+1, (target-1).bit_length())


def check_atomic():
    # Bound inverse fifth moment using -log(x) >= 1-x. The tail halves supergeometrically.
    inverse_five_high = sum(F(2)**(5*(j+1)-2**j) for j in range(1, 5))
    inverse_five_high += F(1, 4)/(1-F(1, 2**27))
    assert F(4, 3)**5 + inverse_five_high < 6917
    for degree in (*range(1, 129), 1000, 10000, 1000000):
        j = (degree**2+5*degree+2).bit_length()
        # log2 R_m <= 2m²+10m+1 and log2 high tail <= 1-2^(j+1).
        assert 2*degree**2 + 10*degree + 2 - 2**(j+1) <= -4
    assert F(63, 2**5-1) == F(63, 31)
    assert 1 - F(31, 63) == F(32, 63)
    return dict(inverse_fifth_moment_below=6917,
                positive_inertia_caps={m: atomic_index_cap(m) for m in (100, 1000, 10000, 1000000)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action")
    pencil = commands.add_parser("pencil")
    pencil.add_argument("--q", type=F, required=True)
    pencil.add_argument("--moments", nargs="+", type=F, required=True)
    pair = commands.add_parser("exterior")
    pair.add_argument("--q", type=F, required=True)
    pair.add_argument("--mean", type=F, required=True)
    pair.add_argument("--poly", nargs="+", type=F, required=True)
    pair.add_argument("--raw", action="store_true")
    pair.add_argument("--stride", type=int, default=1)
    pair.add_argument("--buffer", type=int, default=1)
    pair.add_argument("--difference", type=int, default=1)
    args = parser.parse_args()
    if args.action is None:
        print(json.dumps(dict(representation_comparisons=check_representations(),
                              finite=check_finite_degree(), atomic=check_atomic()), indent=2))
        return
    if not 0 <= args.q < 1:
        parser.error("need 0 <= q < 1")
    if args.action == "pencil":
        try:
            matrix = bordered_pencil(args.q, args.moments)
        except ValueError as error:
            parser.error(str(error))
        for line in matrix:
            print(*line)
    else:
        if not 0 <= args.mean <= 1 or min(args.stride, args.difference) < 1 or args.buffer < 0:
            parser.error("need a mean in [0,1], positive time increments and nonnegative buffer")
        row = exterior_row(args.q, args.mean, args.poly)
        if args.raw:
            row = raw_pair(row, args.stride, args.buffer, args.difference)
        for times, weight in row.items():
            print(*times, weight)


if __name__ == "__main__":
    main()
