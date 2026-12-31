#!/usr/bin/env python3
"""Exact finite checks for Coldlaw and Segments. No network or writes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial
from pathlib import Path
import re

checks = Counter()


def check(tag, condition):
    if not condition:
        raise AssertionError(tag)
    checks[tag] += 1


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def product(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def det(rows, variable):
    """Leibniz determinant by column subset DP, in one formal variable."""
    n = len(rows)
    data = {0: [1]}
    for row in range(n):
        new = {}
        for mask, value in data.items():
            for j in range(n):
                if mask & (1 << j):
                    continue
                vec = new.setdefault(mask | (1 << j), [0] * (row + 2))
                sign = (-1) ** ((mask >> (j + 1)).bit_count())
                term = mul(value, [rows[row][j], variable[row][j]])
                for k, x in enumerate(term):
                    vec[k] += sign * x
        data = new
    return data[(1 << n) - 1]


def diagonal(h):
    return [[v if i == j else 0 for j in range(len(h))]
            for i, v in enumerate(h)]


def block(A, labels):
    return [[x if labels[i] == labels[j] else 0 for j, x in enumerate(row)]
            for i, row in enumerate(A)]


def line_key(p, q):
    x, y = p
    a, b = q
    if x == a:
        return ("x", x)
    slope = F(b-y, a-x)
    return ("y", slope, y - slope*x)


def point_value(p, X):
    v, s = p
    z, u, w = X
    return z - v*u - s*w


def adjacent(points, A):
    """Uniform mass on a pair splits in proportion to adjacent lengths."""
    distinct = sorted(set(points))
    weights = defaultdict(F)
    for i, j in combinations(range(len(points)), 2):
        p, q = sorted([points[i], points[j]])
        if p == q:
            continue
        line = line_key(p, q)
        on = [x for x in distinct if p <= x <= q
              and (x == p or line_key(p, x) == line)]
        coord = int(p[0] == q[0])
        for a, b in zip(on, on[1:]):
            weights[a, b] += A[i][j]**2 * F(b[coord] - a[coord],
                                              q[coord] - p[coord])
    return weights


def coeff_pair(h, points, weights):
    """The numerator in S7, also valid at a zero of some h."""
    total = 0
    for (p, q), mass in weights.items():
        i = points.index(p)
        j = points.index(q)
        total -= mass * product(x for k, x in enumerate(h) if k not in (i, j))
    return total


def verify(points, seed):
    n = len(points)
    slopes = [s for v, s in points]
    A = [[5*n+i if i == j else ((i+1)*(j+1)+seed) % 7 - 3
          for j in range(n)] for i in range(n)]
    diff = [(3*i+seed) % 5 for i in range(n)]
    weights = adjacent(points, A)
    lines = {line_key(p, q) for p, q in combinations(set(points), 2)}
    for x in sorted(set(slopes))[:-1]:
        a = sum(m / abs(q[1]-p[1]) for (p, q), m in weights.items()
                if min(p[1], q[1]) <= x < max(p[1], q[1]))
        b = sum(F(A[i][j]**2, abs(slopes[i]-slopes[j]))
                for i, j in combinations(range(n), 2)
                if min(slopes[i], slopes[j]) <= x < max(slopes[i], slopes[j]))
        check("S8", a == b)
    for z in (-3, 0, 2, 5):
        for u in (-2, 0, 1):
            for w in (-1, 0, 3):
                X = (z, u, w)
                h = [point_value(p, X) for p in points]
                d = [z-s*w+a*u for a, s in zip(diff, slopes)]
                for labels, h0, tag in ((slopes, d, "C2"), (points, h, "S2")):
                    full = det(diagonal(h0), A)
                    direct = det(diagonal(h0), block(A, labels))
                    check(tag, full[:2] == direct[:2])
                    k2 = full[2]-direct[2]
                    if tag == "C2":
                        rhs = -sum(A[i][j]**2 *
                                   product(x for k, x in enumerate(h0)
                                           if k not in (i, j))
                                   for i, j in combinations(range(n), 2)
                                   if slopes[i] != slopes[j])
                        check("C10", rhs == k2)
                    else:
                        check("S7", coeff_pair(h, points, weights) == k2)
                for line in lines:
                    XL = (line[1], 1, 0) if line[0] == "x" else (line[2], -line[1], 1)
                    shifted = [point_value(p, XL) for p in points]
                    mask = [i for i, x in enumerate(shifted) if not x]
                    sub = [points[i] for i in mask]
                    hs = [h[i] for i in mask]
                    As = [[A[i][j] for j in mask] for i in mask]
                    ke = det(diagonal(hs), As)[2]-det(diagonal(hs), block(As, sub))[2]
                    wi = {(p, q): x for (p, q), x in weights.items()
                          if p in sub and q in sub}
                    check("S6", coeff_pair(hs, sub, wi) == ke)
                    # S4 via direct evaluation of the shifted characteristic
                    # determinant. The highest normal coefficient is exact.
                    if (z, u, w) in {(0, 0, 0), (2, 1, -1)}:
                        normal = diagonal(shifted)
                        for ep in (-1, 1):
                            rows = [[(h[i] if i == j else 0)+ep*A[i][j]
                                     for j in range(n)] for i in range(n)]
                            poly = det(rows, normal)
                            local = det(diagonal(hs), As)
                            val = sum(x*ep**i for i, x in enumerate(local))
                            coef = product(x for x in shifted if x)*val
                            check("S3", poly[n-len(mask)] == coef and
                                  not any(poly[n-len(mask)+1:]))


def examples():
    # C8, y >= 3. A finite Taylor lower bound proves exp(7/5)>2 sqrt(3).
    lower = sum(F(7, 5)**k / factorial(k) for k in range(5))
    check("C8", lower**2 > 12)
    # At U=2*pi use 3 < pi < 4 and exp(x) <= 1/(1-x) for 0 <= x < 1.
    check("C8", F(1, 13)+F(5, 3) < 2)
    for real, imag in ((3, 0), (F(19, 20), 0), (1, F(1, 2))):
        check("C7", real**2 + imag**2 <= 3*real)
    for v in range(1, 12):
        for alpha in range(1, 10):
            C = F(v*v, 4*alpha)
            check("C9", 2*v*v == 4*C*(2*alpha))
    for path in Path(__file__).parent.glob("*.md"):
        data = path.read_text()
        for opening, closing in ((r"\[", r"\]"), (r"\(", r"\)")):
            check("markdown", data.count(opening) == data.count(closing))
        for link in re.findall(r"\]\(([^()]+\.md)\)", data):
            check("markdown", (path.parent / link).is_file())


if __name__ == "__main__":
    cases = [
        [(-1, -1), (1, -1)],
        [(-2, -2), (0, -2), (0, -2), (1, -2), (3, -2)],
        [(-2, -1), (0, -1), (2, -1), (0, 0), (0, 2), (0, 2)],
        [(-1, 0), (1, 0), (0, 1), (0, 0), (0, 1)],
        [(-1, -1), (-1, -1), (1, -1), (1, 1), (-1, 1), (0, 0)],
        [(-3, 1), (1, 2), (0, 0), (3, 1), (-3, -1), (1, 2), (1, 2)],
    ]
    for seed, points in enumerate(cases):
        verify(points, seed)
    examples()
    print(dict(sorted(checks.items())))
    print(sum(checks.values()), "checks passed")
