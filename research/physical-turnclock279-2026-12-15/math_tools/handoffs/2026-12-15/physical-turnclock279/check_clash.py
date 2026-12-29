"""Exact finite checks for Clash.md. Run with python3 -I -B."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

rng = Random(279)


def check_matching():
    cases = 0
    for n in range(2, 11):
        for M in range(1, min(n, 5) + 1):
            for _ in range(30):
                paths = [
                    (set(rng.sample(range(n), rng.randrange(M + 1))), rng.randrange(1, 10))
                    for _ in range(18)
                ]
                total = sum(w for _, w in paths)
                edges = list(combinations(range(n), 2))
                marginal = [sum(w for a, w in paths if i in a) for i in range(n)]
                # Two arrays. Plain event intersections and integrals of k_i k_j.
                for weighted in (False, True):
                    weights = {
                        (i, j): sum(
                            (F(w, len(a) ** 2) if weighted else w)
                            for a, w in paths if i in a and j in a
                        ) for i, j in edges
                    }
                    rows = [sum(w for e, w in weights.items() if i in e) for i in range(n)]
                    if weighted:
                        assert all(rows[i] <= marginal[i] for i in range(n))
                    else:
                        assert all(rows[i] <= M * marginal[i] for i in range(n))
                    rem = {e: w for e, w in weights.items() if w}
                    winners = []
                    while rem:
                        e = max(rem, key=rem.get)
                        winners.append(e)
                        rem = {f: w for f, w in rem.items() if set(f).isdisjoint(e)}
                    union = sum(w for a, w in paths if any(set(e) <= a for e in winners))
                    score = sum(weights[e] for e in winners)
                    assert 0 <= union <= total
                    assert score <= union * (F(1, 4) if weighted else F(M, 2))
                    assert sum(w*w for w in weights.values()) <= 2 * max(rows) * score
                    cases += 1
    return cases


def check_blocks():
    K = [[F(i, 3) for i in row] for row in ((2, 0, 1), (0, 2, 1), (1, 1, 1))]
    for v, lam in (((1, 1, 1), 1), ((1, -1, 0), F(2, 3)), ((1, 1, -2), 0)):
        assert [sum(a*b for a, b in zip(row, v)) for row in K] == [lam*x for x in v]
    t = K[0][0]
    ell = sum(y*y for y in K[0])
    assert (t, ell, ell/t) == (F(2, 3), F(5, 9), F(5, 6))
    assert (1/t - 1) / 2 == F(1, 4) > t/ell - 1 == F(1, 5)
    cases = 0
    for n in range(2, 13, 2):
        for keep in product((0, 1), repeat=n):
            flow_lost = F(n - sum(keep), 6*n)
            intact = sum(keep[i] * keep[i+1] for i in range(0, n, 2))
            scaled = F(2*n*intact, (2*n)**2)
            assert F(1, 4) - 3*flow_lost <= scaled <= F(1, 4)
            cases += 1
    return cases


def curve(x, s):
    return x*s/(s+x+x*x) if x+s else F(0)


def support(x, a):
    # a = sqrt(s), both rational.
    v = min(x, a)
    s = a*a
    den = s+v+v*v
    return curve(v, s), s*(s-v*v)/den**2, v*v*(1+v)/den**2


def check_concavity():
    cases = 0
    nodes = [F(0), F(1, 10), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(1),
             F(4, 3), F(2), F(3), F(6)]
    points = [(x, a*a, curve(min(x, a), a*a)) for x in nodes for a in nodes]
    for x, a in product(nodes[1:], repeat=2):
        s = a*a
        value, dx, ds = support(x, a)
        assert dx >= 0 and ds >= 0
        assert curve(x, s) <= value < x*s/(x+s)
        for u, r, height in points:
            assert height <= value + dx*(u-x) + ds*(r-s)
            cases += 1
    return cases


def check_budget():
    cases = 0
    for _ in range(200):
        xs = [F(rng.randrange(10), 6) for _ in range(8)]
        zs = [x + F(rng.randrange(11), 5) for x in xs]
        B, d = sum(xs)/8, sum(zs)/8
        assert 0 < B < d
        values = [curve(x, z-x) for x, z in zip(xs, zs)]
        if B*B <= d-B:
            assert sum(values)/8 <= B*(d-B)/(d+B*B)
        else:
            # v <= s/(1+2sqrt(s)) <=> s-v >= 0 and (s-v)^2 >= 4sv^2.
            s, v = d-B, sum(values)/8
            assert s >= v and (s-v)**2 >= 4*s*v*v
        for y in (F(1, 20), F(1, 10), F(1, 5), F(1, 3), F(1, 2), F(1), F(3)):
            bad = [i for i, v in enumerate(values) if v >= y]
            a = sum((xs[i] for i in bad), F(0))/8
            b = min(B, d/(2*(1+y)))
            assert y*len(bad)/8 <= a-(1+y)*a*a/(d-B+a) <= b-(1+y)*b*b/d
            cases += 1
    return cases


if __name__ == "__main__":
    for test in (check_matching, check_blocks, check_concavity, check_budget):
        print(test.__name__, test())
