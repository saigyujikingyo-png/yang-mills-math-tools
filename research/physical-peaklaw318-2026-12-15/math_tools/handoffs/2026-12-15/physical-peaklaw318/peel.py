"""Finite exact checks for Eliminate.md.  Run with python3 -IB."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
import re


def multiply(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def polynomial(roots):
    a = [Q(1)]
    for q in roots:
        a = multiply(a, [-q, Q(1)])
    return a


def solve(a, b, expected_det):
    f, s = len(a) - 1, len(b) - 1
    d = f + s
    cols = [[Q(0)] * j + b + [Q(0)] * (f - 1 - j) for j in range(f)]
    cols += [[Q(0)] * j + a + [Q(0)] * (s - 1 - j) for j in range(s)]
    cols.append([-v for v in a[:-1]] + [Q(0)] * s)
    mat = [list(row) for row in zip(*cols)]
    det = Q(1)
    for j in range(d):
        i = next(i for i in range(j, d) if mat[i][j])
        mat[j], mat[i] = mat[i], mat[j]
        pivot = mat[j][j]
        det *= pivot
        mat[j] = [v / pivot for v in mat[j]]
        for i in range(d):
            if i != j and mat[i][j]:
                mat[i] = [u - mat[i][j] * v for u, v in zip(mat[i], mat[j])]
    assert abs(det) == expected_det
    c = [row[-1] for row in mat]
    return multiply(b, c[:f])


def shift(p, q, j, t, step):
    return sum(v * q ** (t + step * l) * (t + step * l) ** j
               for l, v in enumerate(p))


def main():
    matrices = recurrences = projections = 0
    for k, m in product((4, 13, 24), (1, 2, 3)):
        eps = Q(1, 2 ** k)
        for fast, slow in product(
            ([eps], [eps, eps], [eps, eps + eps ** 3]),
            ([], [Q(1)], [Q(1, 2), Q(1, 2)], [Q(1), 1 - eps ** 3]),
        ):
            x, y = fast * m, slow * m
            a, b = polynomial(x), polynomial(y)
            p = solve(a, b, prod(abs(u - v) for u in x for v in y))
            matrices += 1
            qmin = min(x + y)
            roots = [qmin / q for q in x + y]
            rev = polynomial(roots)
            assert sum(map(abs, rev)) <= 2 ** len(roots)
            for q in set(x + y):
                for j in range((x + y).count(q)):
                    for t in (1, len(x + y) + 1):
                        assert shift(rev, q / qmin, j, t, -1) == 0
                        recurrences += 1
                        want = q ** t * t ** j if q in x else Q(0)
                        assert shift(p, q, j, t - len(x), 1) == want
                        projections += 1
    path = Path(__file__).with_name("Eliminate.md")
    doc = path.read_text(encoding="utf8")
    links = re.findall(r"\]\(([^)]+\.md)\)", doc)
    assert links and all((path.parent / p).is_file() for p in links)
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count(r"\[") == doc.count(r"\]")
    print(f"{matrices} determinants, {recurrences} backward recurrences, "
          f"{projections} projections, {len(links)} links")


if __name__ == "__main__":
    main()

# Pole order at a collision. For z^d = -b^2 the q-power root sum is
# d*(-b^2)^j at q=d*j and zero at all other positive q. Recompute
# from the monic coefficients at formal parameter w=b^2.
def triple_collision():
    from math import factorial
    checks = 0
    for d in range(1, 13):
        limit = 7
        powers = [[Q(0)] * limit for _ in range((limit-1)*d+1)]
        powers[0][0] = Q(d)
        for q in range(1, len(powers)):
            if q == d:
                powers[q][1] = Q(-d)
            if q > d:
                powers[q][1:] = [-v for v in powers[q-d][:-1]]
            for j in range(limit):
                a = powers[q][j]/factorial(q)
                b = Q(d*(-1)**j, factorial(d*j)) if q == d*j else Q(0)
                assert a == b, (d, q, j, a, b)
                if d == 3 and j == 1 and q == 3:
                    assert a == -Q(1,2)
                checks += 1
    print("colliding-root exponential coefficients", checks)

if __name__ == "__main__":
    triple_collision()
