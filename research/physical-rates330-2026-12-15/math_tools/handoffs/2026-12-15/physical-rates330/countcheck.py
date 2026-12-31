"""Exact tests of coefficient extraction, signed moments and odd-order exceptions."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial


def variations(seq):
    return sum(a != b for a, b in zip(seq, seq[1:]))


def determinant(a):
    d = Q(1)
    m = [[Q(x) for x in row] for row in a]
    for i in range(len(m)):
        j = next((j for j in range(i, len(m)) if m[j][i]), None)
        if j is None:
            return 0
        if i != j:
            m[j], m[i] = m[i], m[j]
            d = -d
        r = m[i][i]
        d *= r
        for j in range(i+1, len(m)):
            a = m[j][i] / r
            m[j] = [u-a*v for u, v in zip(m[j], m[i])]
    return d


def interpolation():
    n = 0
    for k in range(1, 13):
        nodes = [Q(k+i, k) for i in range(1, k+1)]
        for j, y in enumerate(nodes):
            c = [0, Q(1)/y]
            for x in nodes:
                if x == y:
                    continue
                c = [(u-x*v)/(y-x) for u, v in zip([0]+c, c+[0])]
            for i, x in enumerate(nodes):
                assert sum(a*x**b for b, a in enumerate(c)) == int(i == j)
                n += 1
        for m in range(1, k+1):
            # Nonzero coefficients of the shifted binomial cutoff.
            coeff = [sum(comb(k, i)*comb(k-i, j-i)*(-1)**(j-i)
                         for i in range(m, j+1)) for j in range(k+1)]
            assert not any(coeff[:m])
            assert sum(map(abs, coeff)) <= 3**k
            for a in range(17):
                x = Q(a, 16)
                h = sum(c*x**j for j, c in enumerate(coeff))
                assert h == sum(comb(k, i)*x**i*(1-x)**(k-i) for i in range(m, k+1))
                for r in range(1, m+1):
                    assert h*comb(m, r) <= x**r*comb(k, r)
                    n += 1
    return n


def step(seq, keys):
    # Include a zero gap and equal abscissae. Return the mass of each
    # successive sign block multiplied rowwise by the moment index.
    roots = sorted(set(abs(x) for x in seq if x))
    left, sign = 0, 0
    cols = []
    for w in roots:
        m = sum((x > 0)-(x < 0) for x in seq if abs(x) >= w)
        if m:
            p = (m > 0)-(m < 0)
            if p != sign:
                cols.append([p, [0]*len(keys)])
                sign = p
            for i, k in enumerate(keys):
                cols[-1][1][i] += abs(m)*(w**k-left**k)
        left = w
    return cols


def signs():
    cases = minors = 0
    keys = tuple(range(1, 15, 2))
    for j in range(1, 9):
        for seq in combinations_with_replacement((-4,-3,-2,-1,1,2,3,4), j):
            cols = step(seq, keys)
            r = len(cols)
            nb = int(sum((x > 0)-(x < 0) for x in seq) != 0)
            assert 2*r <= j+nb
            moments = [sum(x**k for x in seq) for k in keys]
            assert moments == [sum(s*col[i] for s, col in cols) for i in range(len(keys))]
            if r:
                assert moments.count(0) <= r-1
                for p in product(*[(-1,1) if not x else (1 if x>0 else -1,) for x in moments]):
                    assert variations(p) < r
                if r >= 2 and j in (5,8) and seq[0] < 0 and seq[-1] == 4:
                    for rows in combinations(range(6), r):
                        det = determinant([[col[i] for _, col in cols] for i in rows])
                        assert det > 0
                        minors += 1
            cases += 1
    return cases, minors


def lines():
    checks = 0
    # Exponential-polynomial roots of common scale or two different scales.
    # Each root is +/- (integer coefficient) z^h (1+v z^b).
    # Extract the order at zero symbolically; select only the data whose
    # uncapped first terms satisfy thermally necessary positivity.
    templates = [
        ((1, 0, 1, 0),), ((1, 0, 1, 0), (-1, 0, 1, 0)),
        ((1, 0, 1, 0), (-1, 0, 1, 1)), ((1, 0, 1, 0), (-1, 0, 2, -1)),
        ((1, 0, 1, 0), (-1, 0, 4, -1)), ((2, 0, 1, 0), (-1, 0, 1, 0), (-1, 0, 1, 0))
    ]
    for base, groups in product(templates, range(1, 4)):
        for opt in product([(), (1,), (-1,), (2,), (-2,), (-1,1), (-1,2), (2,-2)], repeat=groups):
            xs = base + tuple((v,h,1,0) for h, vs in enumerate(opt, 1) for v in vs)
            mu, gb = 11, {}
            keys = range(1, 23, 2)
            for h in {x[1] for x in xs}:
                gb[h] = {}
                for k in keys:
                    poly = {}
                    for x, a, b, v in xs:
                        if a == h:
                            for i in range(k+1):
                                c = comb(k,i)*v**i*x**k
                                poly[b*i] = poly.get(b*i, 0)+c
                    gb[h][k] = {e:c for e,c in poly.items() if c}
            b = {h:min([e for poly in ps.values() for e in poly]+[mu]) for h,ps in gb.items()}
            pattern = []
            for k in keys:
                pred = min([b[h]+k*h for h in b]+[mu])
                p = {}
                for h in b:
                    for e, a in gb[h][k].items():
                        p[e+k*h] = p.get(e+k*h, 0)+a
                order = min([e for e in p if p[e]]+[mu])
                assert order >= pred
                if order < mu and p[order] < 0:
                    break
                if pred < mu:
                    pattern.append(order > pred)
            else:
                limit = (len(xs)-1)//2
                assert sum(pattern) <= limit
                for vals in product(*[(-1,1) if flag else (1,) for flag in pattern]):
                    assert variations(vals) <= limit
                checks += 1
    return checks


if __name__ == "__main__":
    vals = (interpolation(), *signs(), lines())
    print("interpolation, lists, minors, envelopes:", vals, "total", sum(vals))
