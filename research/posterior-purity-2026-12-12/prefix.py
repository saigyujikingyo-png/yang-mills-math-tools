"""Exact small positive tables for PREFIX. Python 3.10+, standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod
from random import Random


def root_upper(z):
    n = 10**20
    c = isqrt(z.numerator * n**2 // z.denominator)
    return F(c + (F(c, n) ** 2 < z), n)


def norm(d):
    s = sum(d.values())
    return {k: F(v, s) for k, v in d.items()}


def marginal(p, axes):
    w = {}
    for x, t in p.items():
        y = tuple(x[i] for i in axes)
        w[y] = w.get(y, 0) + t
    return w


def mass2(p, refs):
    return sum(w*w/prod(h[a] for h, a in zip(refs, x)) for x, w in p.items())


def local(p, refs):
    # Upper on exp(2 p c_j) from HS or both one-sided row sums.
    hs = mass2(p, refs)
    bound = hs
    for s in combinations(range(4), 2):
        if 0 not in s:
            continue
        t = tuple(j for j in range(4) if j not in s)

        def ratio(indices):
            m = marginal(p, indices)
            return max(w/prod(refs[i][a] for i, a in zip(indices, x))
                       for x, w in m.items())

        bound = min(bound, ratio(s)*ratio(t))
        # Conjugate M M^T by the left square roots and test positive vectors.
        left, right = [marginal(p, axes) for axes in (s, t)]
        rows = {i: prod(refs[k][a] for k, a in zip(s, i)) for i in left}
        cols = {j: prod(refs[k][a] for k, a in zip(t, j)) for j in right}
        joint = {(tuple(x[k] for k in s), tuple(x[k] for k in t)): w
                 for x, w in p.items()}
        gram = {(i, j): sum(joint.get((i, y), 0)*joint.get((j, y), 0)/cols[y]
                           for y in right)/rows[i] for i in left for j in left}
        v = dict.fromkeys(left, 1)
        for _ in range(3):
            w = {i: sum(gram[i, j]*v[j] for j in left) for i in left}
            bound = min(bound, max(w[i]/v[i] for i in left))
            v = {i: 1 + w[i]*10**15//max(w.values()) for i in left}
    assert 1 <= bound <= hs
    return bound


def tests():
    half = {0: F(1, 2), 1: F(1, 2)}
    alpha = {(0, 0): F(9, 20), (1, 1): F(9, 20),
             (0, 1): F(1, 20), (1, 0): F(1, 20)}
    assert mass2(alpha, [half]*2) == F(41, 25)
    for i in half:
        a = norm({j: alpha[i, j] for j in half})
        assert sum(a[j]**2/a[j] for j in half) == 1
    copies = {(i, j, i, j): F(1, 4) for i, j in alpha}
    assert local(copies, [half]*4) == 1 and mass2(copies, [half]*4) == 4
    for p in (4, 8, 10, 16, 32, 64):
        assert F(2)**(-p)*8**(p//2) == 2**(p//2)
        assert F(1, 2**p) < F(1, 2)
        # Two constant histories. Optimal exponent exp(p Lambda_2).
        assert F(2**p, 2) == 2**(p-1)

    rng = Random(65183265)
    xs = list(product((0, 1), repeat=4))

    def table(keys):
        return norm({x: rng.randint(1, 47) for x in keys})

    sharp = 0
    for z in range(48):
        p0 = table(xs)
        p1 = {x: table(xs) for x in xs}
        q0 = [table(range(2)) for i in range(4)]
        q1 = [{j: table(range(2)) for j in range(2)} for i in range(4)]
        b0 = local(p0, q0)
        b1 = {x: local(p1[x], [q1[i][x[i]] for i in range(4)]) for x in xs}
        sharp += b0 < mass2(p0, q0)
        assert b0 >= 1 and min(b1.values()) >= 1
        bound2 = b0*max(b1.values())
        bound4 = root_upper(b0)*sum(p0[x]*root_upper(b1[x]) for x in xs)
        # Check a common row, nonidentical rows and a rare indicator.
        for mode in range(3):
            f = [table(alpha.keys()) for _ in range(4)]
            if mode == 0:
                f = [f[0]]*4
            if mode == 1:
                f = [{(a, b): int(a == 1 and b == 1) for a, b in alpha}]*4
            v = sum(p0[x]*p1[x][y]*prod(f[i][x[i], y[i]] for i in range(4))
                    for x in xs for y in xs)
            for s, bound in ((2, bound2), (4, bound4**2)):
                cost = prod(sum(q0[i][a]*q1[i][a][b]*f[i][a, b]**s
                                for a, b in alpha) for i in range(4))
                assert v**s <= cost*bound
    print("PREFIX 48 positive two-stage laws, 288 exact product tests,",
          sharp, "first-level strict row improvements, 6 rare thresholds")


if __name__ == "__main__":
    tests()
