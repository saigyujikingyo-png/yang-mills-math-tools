"""Exact finite character tests for the quadratic transport. Python 3 only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def add(*polys):
    z = defaultdict(F)
    for p in polys:
        for key, val in p.items():
            z[key] += val
    return {k: v for k, v in z.items() if v}


def scale(p, a):
    return {k: a*v for k, v in p.items() if a*v}


def mul(p, q):
    z = defaultdict(F)
    for x, a in p.items():
        for y, b in q.items():
            z[tuple(sorted(x + y))] += a*b
    return add(z)


def der(p, i):
    return {x[:x.index(i)]+x[x.index(i)+1:]: x.count(i)*v
            for x, v in p.items() if i in x}


def dot(v, w):
    return add(*(mul(a, b) for a, b in zip(v, w)))


def moment(x):
    ans = 1
    for i in set(x):
        n = x.count(i)
        if n % 2:
            return 0
        ans *= prod(range(1, n, 2))
    return ans


def mean(p):
    return sum((v*moment(x) for x, v in p.items()), F(0))


def jacobian(v, indices):
    return {i: {j: der(v[i], j) for j in indices} for i in indices}


def trial(dim, case):
    # Nontrivial real characters of the elementary abelian two-group.
    ids = range(1, 2**dim)
    freq = {i: 1+((i*case+case**2+i.bit_count()) % (1+case % 4)) for i in ids}
    cubes = {e: F((e[0]+2*e[1]+case) % 9-4 or 1, 3+e[2])
             for e in combinations(ids, 3) if e[0] ^ e[1] ^ e[2] == 0}
    poly = add(cubes)
    assert poly
    v = {i: {} for i in ids}
    for e, a in poly.items():
        high = max(freq[j] for j in e)
        legs = [j for j in e if freq[j] == high]
        for j in legs:
            v[j][tuple(k for k in e if k != j)] = a/len(legs)
    a = jacobian(v, ids)
    assert add(*(a[i][i] for i in ids)) == {}
    assert dot([{(i,): 1} for i in ids], v.values()) == poly
    t2 = add(*(mul(a[i][j], a[j][i]) for i, j in product(ids, repeat=2)))
    hs = add(*(mul(a[i][j], a[i][j]) for i, j in product(ids, repeat=2)))
    u = add({(i, i, j, j): F(1, i+j+2) for i, j in combinations(ids, 2)},
            {(i, i): F(1-2*i, 3) for i in ids})
    g = [der(poly, i) for i in ids]
    assert all(mean(p) == 0 for p in g)
    q = add(u, dot(g, v.values()), scale(add(dot(v.values(), v.values()), t2), F(-1, 2)))
    assert 2*mean(add(q, scale(u, -1))) == mean(mul(poly, poly))
    for i, j in product(ids, repeat=2):
        lhs = mean(der(der(q, j), i))
        rhs = mean(der(der(u, j), i)) + mean(mul(der(poly, i), der(poly, j))) - mean(mul(v[i], v[j]))
        assert lhs == rhs
        assert i == j or lhs == 0
    return len(ids)**2, mean(hs) != mean(t2)


def main():
    cases = [trial(k, i) for k in (2, 3) for i in range(1, 19)]
    wrong = sum(int(b) for _, b in cases)
    assert wrong >= 12
    print("exact Wick coefficients", sum(n for n, _ in cases),
          "trial maps", len(cases), "rejected transpose replacements", wrong)


if __name__ == "__main__":
    main()
