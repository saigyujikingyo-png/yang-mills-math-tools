"""Exact checks for the heat polynomial and the leading-column estimates."""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re


def mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def power(a, k):
    p = [F(1)]
    for _ in range(k):
        p = mul(p, a)
    return p


def reciprocal(a):
    return [1 - a[0]] + [-x for x in a[1:]]


def evaluate(a, z):
    p = F(0)
    for c in reversed(a):
        p = z * p + c
    return p


def polynomial(count):
    for R in (2, 3, 4, 6, 9, 13):
        B = [F(0)] + power([F(R, R-1), F(-1, R-1)], R-1)
        for n in range(1, 6):
            Q = [F(0)] * ((2*n-1)*R+1)
            for j in range(n, 2*n):
                part = mul(power(B, j), power(reciprocal(B), 2*n-1-j))
                for k, c in enumerate(part):
                    Q[k] += comb(2*n-1, j) * c
            p = reciprocal(Q)
            assert all(c == 0 for c in Q[:n]) and Q[n] != 0
            assert sum(Q) == 1
            assert evaluate(list(map(abs, Q)), F(1, 100)) <= F(1, 8)**n
            assert 1 + sum(map(abs, Q)) <= 16**(2*n)
            # Taylor coefficients of p(1+x).
            for j in range(2*n+1):
                c = sum(v * comb(k, j) for k, v in enumerate(p) if k >= j)
                assert (c == 0) == (j < 2*n)
                count["Taylor"] += 1
            for j in range(3*R+1):
                z = F(j, 3)
                assert 0 <= evaluate(B, z) <= 1
                assert 0 <= evaluate(Q, z) <= 1
                assert (evaluate(Q, z) == 1) == (z == 1)
                count["interval"] += 1
            # Check heat powers and the common platform on a signed trace.
            for d in (1, 2, 5):
                L = 4 * (len(p)-1)*d
                sigma, h = F(5, 8), 10**500
                rows = [(h, sigma), (3, F(7, 8)), (-2, F(1, 2)), (1, F(5, 9))]
                assert L - (len(p)-1)*d >= 3*L//4
                a = sum(m * (x/sigma)**L * evaluate(p, (sigma/x)**d)
                        for m, x in rows)
                b = sum(v * sum(m * (x/sigma)**(L-k*d) for m, x in rows)
                        for k, v in enumerate(p))
                c = sum(m * (x/sigma)**L * evaluate(p, (sigma/x)**d)
                        for m, x in rows[1:])
                assert a == b == c
                count["heat"] += 1


def schur(count):
    # H has positive real diagonal and tiny symmetric off-diagonal.
    # A is upper triangular. H-A is real skew-symmetric.
    for size in range(2, 20):
        for seed in range(1, 13):
            den = 100*size
            H = [[F(4*size-i, 5*size) if i == j else
                  F(((i+j+1)*seed + i*j) % 7 - 3, den)
                  for j in range(size)] for i in range(size)]
            variance = [sum(H[i][j]**2 for j in range(size) if j != i)
                        for i in range(size)]
            col = [sum(H[j][i]**2 for j in range(i+1, size))
                   for i in range(size)]
            assert H == list(map(list, zip(*H)))
            # The full lower triangular column bound suffices for (F10).
            C = 2*max(col)
            for k in range(1, size + 1):
                assert sum(variance[:k]) <= 2*sum(col[:k]) <= C*k
                count["prefix"] += 1
            for L in (4, 12, 50):
                wt = [H[i][i]**L for i in range(size)]
                for k in (size//2, size):
                    assert sum(w * v for w, v in zip(wt[:k], variance)) <= C*sum(wt[:k])
                    good = sum(w for w, v in zip(wt[:k], variance) if v <= 2*C)
                    assert 2*good >= sum(wt[:k])
                    count["weight"] += 1


def links(count):
    folder = Path(__file__).resolve().parent
    for ref in re.findall(r"\]\(([^)]*)\)", (folder / "Full.md").read_text()):
        assert "://" not in ref and (folder / ref.split("#", 1)[0]).is_file()
        count["links"] += 1


def main():
    counts = Counter()
    for check in (polynomial, schur, links):
        check(counts)
    print("PASS", dict(counts), "total", sum(counts.values()))


if __name__ == "__main__":
    main()
