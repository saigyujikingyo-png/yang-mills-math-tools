"""Exact finite checks for End.md. Run with python3 -IB endcheck.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, gcd


def combine(*terms):
    """Linear combination of columns given as (coefficient, column) pairs."""
    return tuple(sum(a * col[j] for a, col in terms) for j in range(3))


def determinant(A, B, C):
    return (A[0] * (B[1] * C[2] - B[2] * C[1])
            - B[0] * (A[1] * C[2] - A[2] * C[1])
            + C[0] * (A[1] * B[2] - A[2] * B[1]))


def primitive_pairs():
    for f in (-15, -7, -3, -1, 1, 3, 7, 15):
        for n in range(-2, 4):
            if gcd(f, n) == 1:
                c = pow(n, -1, abs(f)) if abs(f) > 1 else 0
                d = (c * n - 1) // f
                assert c * n - d * f == 1
                yield f, n, c, d


def check_endpoints(counts):
    for (f, n, c, d), H, (tau, v), kind in product(
        primitive_pairs(), (16, 64),
        ((Q(1, 3), -2), (Q(1), 0), (Q(9, 4), 3)), range(5)
    ):
        T = H**4
        Y = tau * T
        x = 1 + Q(v, T)
        r = (Q(1, H), Q(1, 3), Q(1, 2) - Q(1, H),
             Q(1, 2), Q(1, 2) + Q(1, H))[kind]
        eta = (r - n) / f
        t = -f * x / (Y * r)
        X, L = x / r, Y * r * (1 - t**2)
        assert abs(t) < 1 and L > 1 and X >= Q(3, 2)
        E = (x + t * Y * eta, Y * eta + t * x, 0)
        F = (t * Y, Y, 0)
        A = combine((c, E), (d, F))
        C = combine((f, E), (n, F))
        s = A[1]
        assert A == (X, s, 0) and C == (0, L, 0)
        assert combine((-f, A), (c, C)) == F
        theta = s / L
        assert L * (c - f * theta) == Y
        assert -f * X / Y == t and L / (Y * (1 - t**2)) == r
        assert X * L == x * Y * (1 - t**2)
        assert X * L / T == tau * x * (1 - t**2)
        b, Delta = Q(2, 11), Q(3, T)
        assert (b * X * L - (b + Delta) * Y
                == -tau * (T * Delta) + b * tau * v - b * x * Y * t**2)
        for shift in (-3, 2):
            A1 = combine((c + shift * f, E), (d + shift * n, F))
            assert A1[1] / L == theta + shift
            assert ((A1[1] / L + c + shift * f) / 2
                    - (theta + c) / 2).denominator == 1
        counts["endpoints"] += 1
        u = X / 2
        assert max(0, 1 - u) <= 2 * max(0, r - Q(1, 2)) + abs(x - 1)
        counts["below_one"] += int(u < 1)
        for y in (Q(1, 2), Q(3, 4), Q(6, 7), Q(1)):
            G = (0, 0, y)
            W = combine((1, G), (Q(1, 2), F))
            j = (f + 1) // 2
            B = combine((1, W), (j, A))
            P = combine((2, W), (f, A), (-c, C))
            assert determinant((j, 0, 1), (0, 1, 0), (f, -c, 2)) == 1
            assert B == (u, (s + c * L) / 2, y)
            assert P == (0, 0, 2 * y)
            assert B[1] / L == (theta + c) / 2 and B[2] / P[2] == Q(1, 2)
            assert determinant(E, F, G) == determinant(A, C, G) == X * L * y
            assert determinant(E, F, W) == determinant(B, C, P) == u * L * (2 * y)
            assert u * L * (2 * y) == x * Y * (1 - t**2) * y
            counts["recuts"] += 1
            if y >= Q(3, 4):
                step = u / (2 * ceil(Y))
                assert 2 * y >= 1
                assert 2 * step * L * (2 * y) <= x
                for k in (0, 1, 2):
                    assert u + k * step >= min(1, u)
                counts["heat_steps"] += 1
        short, long = sorted((X, L))
        while short >= 4:
            a, w = short, long
            # Half shift with time w. The new spatial column is 2B-C.
            B, C = (w, a / 2, 0), (0, a, 0)
            assert combine((2, B), (-1, C)) == (2 * w, 0, 0)
            short, long = a / 2, 2 * w
            assert 2 <= short <= long and short * long == X * L
            counts["bisections"] += 1
        assert Q(3, 2) <= short < 4
        assert (long / T) * short == X * L / T


def check_recurrence(counts):
    # Positive moments with an exact constant block, plus a signed offset
    # in the scalar to be subtracted. No odd-kernel estimate is simulated.
    plateau = 10**180
    for R, q, offset in product(
        (Q(11, 10), Q(3, 2), Q(2), Q(10)),
        (Q(i, 12) for i in range(1, 121)), (-27, 0, 5, 193)
    ):
        if q > R:
            continue
        roots = (q, q, Q(1, 7), Q(1), R)
        h = plateau + offset
        Z = [plateau + sum(p**j for p in roots) for j in range(5)]
        H = [abs(Z[j] - h) / R**j for j in range(5)]
        d2 = {}
        for j in (1, 2):
            d2[j] = (Z[j] - h) - 2 * (Z[j + 1] - h) + (Z[j + 2] - h)
            assert d2[j] == sum(p**j * (p - 1)**2 for p in roots)
        assert 0 <= d2[2] <= R * d2[1]
        rho = 1 / R
        bound = H[3] + 2 * rho * H[2] + rho**2 * H[1]
        bound += 2 * rho * H[3] + rho**2 * H[2]
        assert H[4] <= bound <= (1 + 6 * rho) * max(H[1:4])
        counts["recurrences"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that the checks are active.")
    counts = Counter()
    check_endpoints(counts)
    check_recurrence(counts)
    assert counts["below_one"] and counts["bisections"]
    print("endcheck OK", " ".join(f"{k}={counts[k]}" for k in sorted(counts)))


if __name__ == "__main__":
    main()
