"""Exact finite checks for Shortfilter.md. No external packages or file writes."""
from collections import Counter
from fractions import Fraction as F
from math import comb, gcd
from pathlib import Path
import re

counts = Counter()


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def lin(i, u, j, v):
    return i * u[0] + j * v[0], i * u[1] + j * v[1]


def deform(u, t):
    return u[0] + t * u[1], u[1] + t * u[0]


def bases():
    for q in range(2, 97):
        for p in range(1, q // 2 + 1):
            if gcd(p, q) != 1:
                continue
            f = pow(p, -1, q)
            n = (1 - f * p) // q
            b1, b2 = (f, n), (f - q, n + p)
            assert det(b1, b2) == 1
            assert lin(q - f, b1, f, b2) == (0, 1)
            assert all(i * p + j * q == 1 for i, j in (b1, b2))
            if q == 2:
                assert (b1, b2) == ((1, 0), (-1, 1))
            counts["bases"] += 1
            for e in (0, 1):
                for h in (0, 1):
                    c1, c2 = ((i * e + j * h) % 2 for i, j in (b1, b2))
                    assert h == ((q - f) * c1 + f * c2) % 2
                    assert h <= c1 + c2
                    counts["characters"] += 1
            Y = 1024 * q + 1
            for x, delta in ((F(9, 10), -3), (F(1), 0), (F(11, 10), 3)):
                eta = F(p, q) + F(delta, q * Y)
                E, G = (x, Y * eta), (0, Y)
                B = [lin(i, E, j, G) for i, j in (b1, b2)]
                for idx, (i, j) in enumerate((b1, b2)):
                    r = i * eta + j
                    t = -i * x / (Y * r)
                    X, L = x / r, Y * r * (1 - t * t)
                    A = lin(-1, B[1], 0, B[0]) if idx == 0 else B[0]
                    assert r > 0 and (t < 0) == (idx == 0)
                    assert abs(t) < F(2 * q * q, Y)
                    assert F(3, 2) <= X <= 2 * q
                    assert deform(B[idx], t) == (0, L)
                    assert deform(A, t)[0] == X
                    assert det(deform(A, t), deform(B[idx], t)) == X * L
                    assert X * L == x * Y * (1 - t * t)
                    assert det((L, 0), (L / 2, 1)) == det((L / 2, 1), (0, 2))
                    assert lin(2, (L / 2, 1), -1, (0, 2)) == (L, 0)
                    counts["endpoint transforms"] += 1


def poly_add(a, b):
    out = [F(0)] * max(len(a), len(b))
    for p in (a, b):
        for j, c in enumerate(p):
            out[j] += c
    return out


def poly_scale(a, t):
    return [t * v for v in a]


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if not u:
            continue
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def poly_power(p, n):
    out = [F(1)]
    for _ in range(n):
        out = poly_mul(out, p)
    return out


def value(p, x):
    ans = F(0)
    for c in reversed(p):
        ans = ans * x + c
    return ans


def tail_coeff(n, m):
    # Sum of binomial(n,v) probabilities with number of successes >= m.
    return [F(0) if t < m else F((-1) ** (t - m) * comb(n, t) * comb(t - 1, m - 1))
            for t in range(n + 1)]


def compose(p, q):
    out = [p[-1]]
    for c in reversed(p[:-1]):
        out = poly_add(poly_mul(out, q), [c])
    return out


def spectator_poly():
    huge = 10**500
    h = F(huge) + F(1, 3)
    roots = [(F(1), huge, 1), (F(1, 2), 3, -1), (F(8, 9), 2, 1),
             (F(17, 16), 2, -1), (F(2), 1, 1)]
    for M in (3, 4, 6, 9):
        B = [F(0)] + poly_power([F(M, M - 1), -F(1, M - 1)], M - 1)
        for N in range(1, 5):
            Q = compose(tail_coeff(2 * N - 1, N), B)
            assert not any(Q[:N]) and len(Q) == (2 * N - 1) * M + 1
            assert value(list(map(abs, Q)), F(1, 100)) <= F(1, 4)**N
            for k in range(2 * N + 1):
                d = sum(c * comb(j, k) for j, c in enumerate(Q) if j >= k)
                if k == 2 * N:
                    assert d < 0
                else:
                    assert d == (k == 0)
                counts["spectator Taylor coefficients"] += 1
            for i in range(8 * M + 1):
                v = F(i, 8)
                z = value(B, v)
                actual = value(Q, v)
                expected = sum(comb(2 * N - 1, j) * z**j * (1 - z)**(2 * N - 1 - j)
                               for j in range(N, 2 * N))
                assert actual == expected and 0 <= actual <= 1
                counts["spectator polynomial values"] += 1
            for d in (1, 2, 3):
                R = 8 * d * N * M
                def trace(k):
                    return sum(s * mult * r**k for r, mult, s in roots)
                lhs = trace(R) - h
                rhs = sum(c * (trace(R - j * d) - h)
                          for j, c in enumerate(Q) if c)
                rhs += sum(s * mult * r**R * (1 - value(Q, r**(-d)))
                           for r, mult, s in roots)
                assert min(R - j * d for j, c in enumerate(Q) if c) >= R * 3 // 4
                assert rhs == lhs
                counts["spectator signed traces"] += 1


def thermal_filter():
    huge = 10**500
    h = F(huge) + F(2, 7)
    for n in (8, 9, 15, 16, 29, 32, 64):
        for b in (F(1, 8), F(1, 4), F(1, 2)):
            m = -(-n * b.numerator // (2 * b.denominator))
            Q = tail_coeff(n, m)
            r = b / 256
            for t in (r, b / 32, b / 16):
                norm = value(list(map(abs, Q)), t)
                # 1+e < 4. The last bound uses exp(-bn/4) >= (1-b/4)^n.
                assert norm <= (1 - b / 4)**n
                counts["weighted coefficient bounds"] += 1
            for i in range(33):
                v = F(i, 32)
                assert value(Q, v) == sum(comb(n, j) * v**j * (1 - v)**(n - j)
                                            for j in range(m, n + 1))
                counts["thermal polynomial values"] += 1
            for t0 in (F(1, 2), F(1, 4), F(1, 8)):
                for flip in (-1, 1):
                    # t = exp(beta W), t0 = exp(-beta a), P = (1+z)Y/beta.
                    roots = [(t0, huge, 1), (F(1), 3, -1), (r, 4, flip),
                             (r / 2, 3, -flip), (F(3, 8), 7, 1)]
                    for shift in (-1, 0, 1):
                        P = 16 * n + 1 + shift
                        def H(j):
                            return (sum(s * mult * t**(P - j) for t, mult, s in roots)
                                    - h * t0**(P - j))
                        lhs = sum(s * mult * t**P * value(Q, r / t) for t, mult, s in roots)
                        lhs -= h * t0**P * value(Q, r / t0)
                        rhs = sum(c * r**j * H(j) for j, c in enumerate(Q))
                        assert lhs == rhs
                        counts["scalar identities with large h"] += 1

    # Test (20) with h near a huge but integral center count and unequal offsets.
    for depth in (2, 8, 32, 500):
        N = 10**depth
        roots = [(F(1, N), N + 1), (-F(1, N), N), (F(0), huge)]
        h = F(huge + 2 * N + 1) + F(1, 3)
        for k in range(2, 14):
            p = [F((-1)**i, i + 1) for i in range(k + 1)]
            lhs = sum(n * value(p, t) for t, n in roots) - h * p[0]
            remainder = lhs - p[0] * (sum(n for _, n in roots) - h)
            remainder -= p[1] * sum(n * t for t, n in roots)
            assert abs(remainder) <= sum(map(abs, p[2:])) * sum(n * t**2 for t, n in roots)
            counts["centered Taylor bounds"] += 1


def shifted_grid():
    for Y in (113, 251, 509, 1021):
        H = F(1, 8)
        Q = 20 * Y
        for p, q in ((1, 2), (1, 3), (1, 5), (2, 5), (3, 7)):
            for x, sign in ((F(9, 10), -1), (F(1), 0), (F(11, 10), 1)):
                target = F(Y * p, q) + sign * F(9, 8 * q)
                start = target + x
                assert start - F(Y * p, q) > F(1, 4)
                low, high = start / Y, (start + H) / Y
                pts = []
                for j in range((Y + 4) // 5, Q + 1):
                    i1 = -(-low.numerator * j // low.denominator)
                    i2 = high.numerator * j // high.denominator
                    for i in range(i1, i2 + 1):
                        if gcd(i, j) != 1:
                            continue
                        z = F(Y * i, j) - x
                        assert target <= z <= target + H
                        assert abs(z - F(Y * p, q)) <= F(9, 8 * q) + H
                        pts.append(z)
                pts.sort()
                assert len(pts) >= H * Y
                assert all(b - a >= F(1, 400 * Y) for a, b in zip(pts, pts[1:]))
                n = min(9, Y // 30)
                nodes = [pts[i * len(pts) // n] for i in range(n)]
                assert all(b - a >= H / (800 * n) for a, b in zip(nodes, nodes[1:]))
                counts["shifted Farey nodes"] += len(pts)
                weights = []
                for i, v in enumerate(nodes):
                    w = F(1)
                    for j, vj in enumerate(nodes):
                        if i != j:
                            w *= (target - vj) / (v - vj)
                    weights.append(w)
                for k in range(n):
                    assert sum(w * v**k for w, v in zip(weights, nodes)) == target**k
                    counts["interpolation identities"] += 1


def scales():
    # Dyadic surrogate with ell replaced by log_2(1/s), all constants fixed.
    for p in range(128, 1025, 16):
        s, Y = F(1, 2**p), 2**(2 * p)
        H, zeta = F(1, 2**(3 * p // 4)), F(1, 2**(p // 8))
        A = 512
        n = A * s * Y // p
        L = zeta * n * Y / H
        assert 0 < n <= H * Y / 128
        assert A**2 * H * Y / (4 * p**2) <= L**2 / Y**3 < Y
        assert 5 * s * Y + 10 * n < L**2 / Y**3
        assert 5 * s * Y + (4 - p // 8) * n < 0
        counts["dyadic interpolation scales"] += 1


def references():
    doc = Path(__file__).with_name("Shortfilter.md")
    src = doc.read_text(encoding="utf-8")
    for target in re.findall(r"\]\(([^)]+\.md)\)", src):
        assert (doc.parent / target).resolve().is_file(), target
        counts["local references"] += 1
    tags = list(map(int, re.findall(r"\\tag\{(\d+)\}", src)))
    assert tags == list(range(1, 23)), tags


if __name__ == "__main__":
    bases()
    spectator_poly()
    thermal_filter()
    shifted_grid()
    scales()
    references()
    for name, n in counts.items():
        print(f"{name}: {n:,}")
    print(f"total: {sum(counts.values()):,}")
