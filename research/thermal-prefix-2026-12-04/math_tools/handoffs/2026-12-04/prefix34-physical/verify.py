"""Exact checks for the finite-circle and mesoscopic estimates, with optional source hashes."""
import argparse
import hashlib
from fractions import Fraction as Q
from pathlib import Path


def mmul(left, right):
    columns = list(zip(*right))
    return [[sum(x * y for x, y in zip(row, column)) for column in columns]
            for row in left]


def diagonal(values):
    return [[x if i == j else Q(0) for j in range(len(values))]
            for i, x in enumerate(values)]


def power(matrix, exponent):
    result = diagonal([Q(1)] * len(matrix))
    base = matrix
    while exponent:
        if exponent % 2:
            result = mmul(result, base)
        exponent //= 2
        if exponent:
            base = mmul(base, base)
    return result


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def check_circle():
    # Eigenvalues of P are squares, making even the half-time factors rational.
    roots = [Q(1), Q(3, 4), Q(2, 5)]
    def evolve(half_steps):
        return diagonal([root ** half_steps for root in roots])
    count = 0
    slack_cases = 0
    for end in (4, 5, 8, 10, 14, 17):
        ground_prob = 1 / trace(evolve(2 * end))
        purity = trace(evolve(4 * end)) * ground_prob**2
        assert ground_prob**2 <= purity <= ground_prob
        for m in range(1, min(4, end // 2) + 1):
            gap, slack = divmod(end, 2 * m)
            for d in (Q(-2, 3), Q(0), Q(5, 4)):
                for z in (Q(-1, 2), Q(2, 3)):
                    observable = [[0, 1, z], [1, d, 1], [z, 1, -d]]
                    a = mmul(mmul(evolve(gap), observable), evolve(gap))
                    total = power(a, 2 * m)
                    weighted_trace = trace(mmul(evolve(2 * slack), total))
                    chain = power(mmul(observable, evolve(2 * gap)), 2 * m - 1)
                    chain = mmul(chain, mmul(observable, evolve(2 * (gap + slack))))
                    assert trace(chain) == weighted_trace
                    assert mmul(a, a)[0][0] == mmul(
                        mmul(observable, evolve(2 * gap)), observable)[0][0]
                    assert weighted_trace >= total[0][0] >= mmul(a, a)[0][0]**m
                    count += 1
                    slack_cases += bool(slack)
    return count, slack_cases


def check_colors_and_powers():
    # The four conjugations by unit quaternions have these signs on su(2).
    rotations = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    assert all(sum(column) == 0 for column in zip(*rotations))
    for d, expected in ((1, Q(1, 8)), (3, Q(33, 8))):
        assert 1 - 3 + 2 * (d + Q(1, 16)) == expected
    for first in range(6):
        for second in range(6):
            for third in range(6):
                degree = 2 * first + 3 * second + 4 * third
                if degree <= 3:
                    assert first + second + third <= 1 and third == 0


def average_lags(eigenvalue, width):
    return sum(eigenvalue ** abs(i-j) for i in range(width)
               for j in range(width)) / width


def check_blocks():
    rho = Q(1, 3)
    comparisons = 0
    for side in (4, 6, 8, 12):
        volume = side**3
        slow = 1-Q(1, side)
        loss = 1-rho**2+side*(1-slow**2)
        assert Q(1, 81) <= loss <= 104
        # K_B(t) = rho^t + b/L^2 s^t; the source is already multiplied by beta.
        for b in sorted({1, 8, side**2, volume}):
            assert b <= volume
            for width in (1, 2, 3, 5):
                ordinary = average_lags(rho, width) + Q(b, side**2)*average_lags(slow, width)
                assert ordinary <= (1+rho)/(1-rho) + Q(b*width, side**2)
                for q in (0, 1, 4, 9):
                    n = q+2*(width-1)
                    ref = sum(rho**(q+i+j) for i in range(width)
                              for j in range(width)) / width
                    extra = Q(b, width*side**2)*sum(
                        slow**(q+i+j) for i in range(width) for j in range(width))
                    zero = Q(b*width, volume) * (rho**n + side*slow**n)
                    assert ref+extra >= zero
                    assert ordinary >= zero
                    assert Q(b*width, side**2)*slow**n <= extra <= Q(b*width, side**2)
                    comparisons += 1
    return comparisons


def check_spectator():
    # n=L; the vacuum signal stays above a constant, despite many thermal spectators.
    for side in (8, 16, 32, 64, 128, 256):
        s = 1-Q(1, side)
        p0 = 1/(1+(2**side+1)*s**side)
        assert s**side > Q(1, 4)
        assert p0 < Q(4, 2**side)
        assert 1 < side*(1-s*s) < 2
        for m in (1, 2, 3):
            # With 2m successive interchange operators, each active state has
            # M^{2m}=L^m. Each P weight along the two alternating paths is <=1.
            gap, rem = divmod(side, 2*m)
            numerator = side**m * (s**(m*gap) + s**(m*gap+rem))
            assert p0*numerator <= 2*side**m*p0


def check_sources(checkout):
    expected = Path(__file__).with_name("sources.sha256").read_text().splitlines()
    for record in expected:
        digest, path = record.split()
        actual = hashlib.sha256((checkout / path).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"Source fingerprint differs for {path}")
    return len(expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="checkout of the pinned October source")
    args = parser.parse_args()
    check_colors_and_powers()
    count, slack_cases = check_circle()
    blocks = check_blocks()
    check_spectator()
    print(f"PASS: {count} trace comparisons ({slack_cases} with a leftover gap), "
          f"{blocks} mesoscopic comparisons, adjoint averages, cutoff powers and spectator bounds.")
    if args.source:
        print(f"PASS: {check_sources(args.source)} pinned upstream SHA-256 files.")
