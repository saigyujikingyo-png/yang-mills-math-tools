"""Exact finite algebra checks for seed27-sources.md. No imports outside stdlib."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt
from itertools import combinations
import json


def moment(heights, j):
    return [[Q(factorial(j), 1) / (a + b) ** (j + 1)
             for b in heights] for a in heights]


def diff(A, B, t):
    return [[x - t * y for x, y in zip(a, b)] for a, b in zip(A, B)]


def inertia(A):
    """Exact symmetric congruences. Return (negative, zero, positive)."""
    A = [r[:] for r in A]
    nneg = npos = 0
    while A:
        n = len(A)
        if A[0][0] == 0:
            if any(A[i][i] for i in range(n)):
                z = next(i for i in range(n) if A[i][i])
                A[0], A[z] = A[z], A[0]
                for row in A:
                    row[0], row[z] = row[z], row[0]
            else:
                edge = next(((i, j) for i in range(n) for j in range(i)
                             if A[i][j]), None)
                if edge is None:
                    return nneg, n, npos
                i, j = edge
                A[i] = [x + y for x, y in zip(A[i], A[j])]
                for row in A:
                    row[i] += row[j]
                continue
        x = A[0][0]
        nneg += x < 0
        npos += x > 0
        A = [[A[i][j] - A[i][0] * A[0][j] / x
              for j in range(1, n)] for i in range(1, n)]
    return nneg, 0, npos


def gamma_checks():
    count = 0
    for k in range(1, 9):
        tables = list(combinations([Q(j, 10) for j in (2, 3, 5, 8, 9, 12, 20)], k))
        tables += [tuple(Q(1) + j * eps for j in range(k))
                   for eps in (Q(1, 100000), Q(1, 13), Q(5, 2))]
        for r in tables:
            m2, m3, m6, m7 = [moment(r, j) for j in (2, 3, 6, 7)]
            assert inertia(m2) == inertia(m6) == (0, 0, k)
            # Eq. (8), dimension at least k/7.
            neg, _, _ = inertia(diff(m3, m2, (k + 2) / (4 * r[-1])))
            assert 7 * (k - neg) >= k
            assert inertia(diff(m7, m6, 5 * (k + 2) / (2 * r[0])))[2] == 0
            # Eq. (10), a direction with mean energy no larger than this.
            assert inertia(diff(m7, m6, 28 / ((k + 7) * r[0])))[2] < k
            count += 1
    return count


def inverse_checks():
    count = 0
    # Effective heights A^2/2, B^2/2. Select pairs such that every
    # square root of a sum of two heights is an integer.
    for A, B in combinations(range(1, 101), 2):
        C = isqrt((A * A + B * B) // 2)
        if A * A + B * B != 2 * C * C:
            continue
        r = (Q(A * A, 2), Q(B * B, 2))
        for a in (Q(1), Q(2), Q(9, 2)):
            u = tuple(x - Q(3, 8) / a for x in r)
            assert min(u) > 0
            # Remove the common sqrt(pi), leaving exact rational matrices.
            d11, d12, d22 = (Q(1, 2 * j**3) for j in (A, C, B))
            c11, c12, c22 = (Q(1, j) for j in (A, C, B))
            det = d11*d22 - d12*d12
            tr = (d22*c11 + d11*c22 - 2*d12*c12) / det
            assert det > 0 and c11*c22 > c12*c12
            assert tr == 4*sum(r) == 4*sum(u) + Q(3)/a
            count += 1
    return count


def combine(p, q, t):
    n = max(len(p), len(q))
    return [(p[j] if j < len(p) else 0) + t * (q[j] if j < len(q) else 0)
            for j in range(n)]


def mul(p, q):
    u = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            u[i + j] += x * y
    return u


def laguerre_checks():
    count = 0
    for alpha in (3, 7):
        prev, cur = [], [1]
        for k in range(1, 65):
            j = k - 1
            step = combine([0] + cur, cur, -(2*j + alpha))
            poly = combine(step, prev, -j*(j + alpha - 1))
            ref = [(-1)**(k-i) * (factorial(k)//factorial(i))
                   * comb(k + alpha - 1, k-i) for i in range(k+1)]
            assert poly == ref
            assert -poly[-2] == k*(k+alpha-1)
            r1 = -Q(poly[1], poly[0])
            r2 = r1*r1 - (2*Q(poly[2], poly[0]) if k > 1 else 0)
            assert r1 == Q(k, alpha)
            assert r2 == Q(k*(k+alpha), alpha**2*(alpha+1))
            for n in range(k):
                row = 2*n + alpha
                if n:
                    row += Q(2*n + alpha - 1, 2)
                if n+1 < k:
                    row += Q(2*n + alpha + 1, 2)
                assert row <= 4*k + 2*alpha - 4
            prev, cur = cur, poly
            count += 1
    return count


def endpoint_checks():
    # Proxy weight xi^3 dxi on [0,1]. This is not a finite-volume lattice fit.
    prev, cur = [1], [1, -2]
    scaled = []
    for n in range(1, 26):
        assert cur[0] == 1 and cur[1] == -2*n*n
        D = [Q(-x, 2*n*n) for x in cur[1:]]
        assert D[0] == 1
        poly = mul(mul(D, D), D)
        assert len(poly) == 3*(n-1)+1
        p2 = mul(poly, poly)
        norm = sum(x / (i+4) for i, x in enumerate(p2))
        loss = sum(x / (i+5) for i, x in enumerate(p2))
        assert norm > 0 and 0 < loss < norm
        scaled.append(n*n * loss / norm)
        prev, cur = cur, combine(mul([2, -4], cur), prev, -1)
    assert min(scaled) > Q(1, 100) and max(scaled) < 10
    return len(scaled), str(scaled[1]), str(scaled[3])


def density_checks():
    num = 0
    for a in (Q(1, 5), Q(1), Q(9, 2), Q(17)):
        for s in (Q(1, 1000), Q(1, 7), Q(3), Q(22), Q(111)):
            R2 = s*(s+2*a)
            for u2 in (Q(j, 29) for j in range(29)):
                t = R2*(1-u2)
                # Derivatives at fixed radial fraction u for W/s^j.
                dr = (s+a)*(1-u2)/(a*a+t)
                assert 3/(s+2*a) - dr >= 0
                assert 3/(s+2*a) - 3/s - dr <= 0
                # Derivative at fixed spatial momentum for rho / reference.
                q = a*a*(s+a)/(t*(a*a+t))
                assert q - 1/(2*s) + 3/(4*a) >= 0
                # Square of the normalized radial density lower bound.
                assert (1-u2)*R2/(s+a)**2 <= t/(a*a+t) <= R2/(s+a)**2
                num += 1
    assert Q(32, 1)*Q(1, 2) == 16
    assert 16*Q(13, 2)*7 == 728
    return num


def angular_and_wall():
    angular = wall = 0
    for k in range(1, 25):
        for j in range(1, k+1):
            counts = [0]*k
            for sector in range(k):
                for t in range(j):
                    counts[(sector+t) % k] += 1
            assert counts == [j]*k
            angular += 1
    for n in range(21):
        x = Q(n, 40)
        for b in (0, 1, 3, 10, 421, None):
            q = Q(1) if b is None else 1-x**(b+1)
            z2 = q*q/(1-x)
            assert Q(1, 2) <= z2 <= 2
            if b is not None:
                y = sum(x**j for j in range(b+1))
                assert z2 == (1-x)*y*y
            else:
                assert z2 >= 1
            wall += 1
    return angular, wall


def main():
    angular, wall = angular_and_wall()
    count, v2, v4 = endpoint_checks()
    print(json.dumps({
        "gamma_tables": gamma_checks(),
        "inverse_half_power_traces": inverse_checks(),
        "laguerre_polynomials": laguerre_checks(),
        "threshold_polynomials": count,
        "proxy_scaled_losses_n2_n4": [v2, v4],
        "density_comparisons": density_checks(),
        "angular_partitions": angular,
        "wall_checks": wall
    }, sort_keys=True))


if __name__ == "__main__":
    main()

