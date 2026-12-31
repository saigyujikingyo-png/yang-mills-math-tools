"""Projected heat moments, signed interval forms and rational inertia. No external data."""
from fractions import Fraction as F
from math import comb, prod
from itertools import product
from collections import Counter
from random import Random


def add(p, q, a=1):
    return [(p[j] if j < len(p) else 0) + a*(q[j] if j < len(q) else 0)
            for j in range(max(len(p), len(q)))]


def mul(p, q):
    f = [0] * (len(p)+len(q)-1)
    for j, x in enumerate(p):
        for k, y in enumerate(q):
            f[j+k] += x*y
    return f


def cosine(n):
    ans = [[1], [-1, 2]]
    while len(ans) <= n:
        ans.append(add(mul([-2, 4], ans[-1]), ans[-2], -1))
    return ans[:n+1]


def evaluate(p, x):
    val = 0
    for c in reversed(p):
        val = c+x*val
    return val


def interval_form(data, left, right, m, n, noise=F(0)):
    """data[t] contains e^(ut) times the projected moment. noise bounds its absolute error."""
    assert m >= 1 and n >= 0 and F(0) <= noise
    assert 0 < left < right
    ts = cosine(n)
    ab = [-left*right, left+right, -1]
    g = [[F(0)]*(n+1) for _ in range(n+1)]
    maximum = 0
    for i, ti in enumerate(ts):
        for j, tj in enumerate(ts[:i+1]):
            w = mul(mul(ti, tj), ab)
            g[i][j] = g[j][i] = sum(c*data[m+k] for k, c in enumerate(w))
            maximum = max(maximum, sum(map(abs, w)))
    margin = (n+1)*maximum*noise
    return g, margin


def inertia(matrix, margin=F(0)):
    """Return (strictly above margin, equal to margin, below margin) by exact congruence."""
    a = [[F(c) - (i == j)*margin for j, c in enumerate(row)]
         for i, row in enumerate(matrix)]
    assert all(len(row) == len(a) for row in a)
    assert all(x == y for row, col in zip(a, zip(*a)) for x, y in zip(row, col))
    plus = minus = 0
    while a:
        k = next((i for i, row in enumerate(a) if row[i]), None)
        if k is None:
            pair = next(((i, j) for i, row in enumerate(a)
                         for j, c in enumerate(row) if c), None)
            if pair is None:
                return plus, len(a), minus
            i, j = pair
            for col in range(len(a)):
                a[i][col] += a[j][col]
            for row in a:
                row[i] += row[j]
            k = i
        lead = a[k][k]
        assert lead
        plus += int(lead > 0)
        minus += int(lead < 0)
        rest = [i for i in range(len(a)) if i != k]
        a = [[a[i][j] - a[i][k]*a[k][j]/lead for j in rest] for i in rest]
    return plus, 0, minus


def heat(nodes, t):
    return sum((weight*x**t for x, weight in nodes), start=F(0))


def kernel(nodes, n, m, a, b):
    rows = cosine(n)
    v = {x:[evaluate(p, x) for p in rows] for x, _ in nodes}
    return [[sum(weight*x**m*(x-a)*(b-x)*v[x][i]*v[x][j] for x, weight in nodes)
             for j in range(n+1)] for i in range(n+1)]


def isolation(count):
    """Cross-check the step interpolant by a disjoint polynomial-remainder computation."""
    for denominator, multiplicity in product((3, 17, 10**37, 10**61), (1, 2, 4)):
        # Two clusters with repetitions. Invert the left product at the right roots
        # by successive Hermite conditions (implemented by solving a rational system).
        roots = [F(-3, 5), F(-3, 5)+F(1, 3*denominator),
                 F(1, 3), F(1, 3)+F(1, denominator)]
        k = 2*multiplicity
        n = k*len(roots)
        rows = [[F(0) if degree < j else comb(degree, j)*x**(degree-j)
                 for degree in range(n)] + [F(int(j == 0 and x > 0))]
                for x in roots for j in range(k)]
        for i in range(n):
            h = next(j for j in range(i, n) if rows[j][i])
            rows[i], rows[h] = rows[h], rows[i]
            diag = rows[i][i]
            rows[i] = [a/diag for a in rows[i]]
            for j, row in enumerate(rows):
                if j != i and row[i]:
                    rows[j] = [y-row[i]*x for x, y in zip(rows[i], row)]
        poly = [row[-1] for row in rows]
        g = prod(map(abs, roots))
        delta = g/2**(len(roots)+1)
        b = 1+3/delta*(F(2)**len(roots)/g)**k
        for xi in roots+[F(j, 7) for j in range(-41,42)]:
            assert abs(evaluate(poly, xi) - (xi > 0)) <= b*prod(abs(xi-y)**k for y in roots)
            count["step"] += 1


def main():
    count = Counter()
    rng = Random(331099)
    for n, m, pair in product(range(7), [1, 3, 12], [(1, 4), (2, 6), (5, 10), (2, 13)]):
        a, b = (F(t, 8) for t in pair)
        for stride in (1, 2, 3):
            # repeated values, two exact endpoints and a root above one with large weight
            nodes = [(F(i, 8), rng.randrange(1, 4)) for i in range(1, 10, stride)]
            nodes += [(a, 7), (b, 3), (F(15, 8), 10**20), (F(1, 2), 2)]
            data = {t:heat(nodes, t) for t in range(m, m+2*n+3)}
            g, _ = interval_form(data, a, b, m, n)
            assert g == kernel(nodes, n, m, a, b)
            target = len({x for x, _ in nodes if a < x < b})
            outside = len({x for x, _ in nodes if x < a or x > b})
            pos, zero, neg = inertia(g)
            assert pos+neg+zero == n+1
            assert pos <= target and neg <= outside
            if target+outside <= n+1:
                assert (pos, neg) == (target, outside)
                count["full"] += 1
            count["projection"] += 1
            eps = F(1, 10**14)
            noisy = {t:c+rng.randrange(-10, 11)*eps/10 for t,c in data.items()}
            h, margin = interval_form(noisy, a, b, m, n, eps)
            assert max(abs(x-y) for row, col in zip(g, h) for x,y in zip(row,col))*(n+1) <= margin
            assert inertia(h, margin)[0] <= pos
            count["error"] += 1
    # No usable diagonal pivot, including a nullspace.
    assert inertia([[0, 3, 0], [3, 0, 0], [0, 0, 0]]) == (1, 1, 1)
    count["null"] += 1
    for j, p in enumerate(cosine(100)):
        assert sum(map(abs, p)) <= 7**(j+1)
        count["norm"] += 1
    for n in range(2, 62, 2):
        for m in (1, 2, 3, 7, n):
            # Fold angles mod 2*pi by cosine, in units of a quarter of the grid step.
            def classes(N, shift):
                return {min(4*j+shift, 4*(N-j)-shift) for j in range(N)}
            assert len(classes(n, 0)) == n//2 + 1
            assert len(classes(n*m, 1)) == n*m
            count["cosine"] += 1
            # Exact discrete moments of (z + z^{-1})^k. Real part of i^p.
            for k in range(n+1):
                def moment(N, shift):
                    return sum(comb(k, j)*(1,0,-1,0)[((k-2*j)//N*shift)%4]
                               for j in range(k+1) if (k-2*j)%N == 0)
                assert moment(n, 0)-moment(n*m, 1) == 2*(k == n)
                count["aliases"] += 1
    isolation(count)
    assert all(count[key] for key in ("step","projection","error","full"))
    print("read", dict(count), "total", sum(count.values()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
