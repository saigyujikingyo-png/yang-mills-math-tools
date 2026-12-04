"""Double-link witness and exact radial-variance budget for opposite cube faces."""
from fractions import Fraction as F
from itertools import combinations, product


def shift(u, d, l, step=1):
    return tuple((x + step) % l if i == d else x for i, x in enumerate(u))


def face(u, a, b, l):
    return frozenset(((u, a), (u, b), (shift(u, a, l), b), (shift(u, b, l), a)))


def check(l):
    points = list(product(range(l), repeat=3))
    couples = [(((x, y, 1), 0), ((x, (y + 1) % l, 1), 2))
               for x in range(0, l, 2) for y in range(0, l, 2)]
    selected = {e for pair in couples for e in pair}
    assert len(selected) == 2 * len(couples) == l * l // 2
    for u, axes in product(points, combinations(range(3), 2)):
        assert len(face(u, *axes, l) & selected) <= 1
    # An electric action face uses at most one selected edge on this time slice.
    terms = []
    for u in points:
        if u[2] != 1:
            continue
        for a in (0, 1):
            p, q = face(u, a, 2, l), face(shift(u, 1 - a, l), a, 2, l)
            assert not p & q
            assert all(x[2] in (1, 2) for x, _ in p | q)
            # Independent conditional groups used by the integral estimator.
            for direction in (a, 2):
                group1 = {e for e in p if e[1] == direction}
                group2 = {e for e in q if e[1] != direction}
                assert len(group1) == len(group2) == 2
                assert all(d1 != d2 and x[1-a] != y[1-a]
                           for x, d1 in group1 for y, d2 in group2)
            terms.append((a, p, q))
    for e, f in couples:
        mixed = [(a, p, q) for a, p, q in terms if {e, f} <= p | q]
        assert len(mixed) == 1
        a, p, q = mixed[0]
        assert a == 0 and (p & selected, q & selected) == ({e}, {f})
        assert e[1] == 0 and f[1] == 2 and e[0][1] != f[0][1]
    return len(couples)


def ratio_upper(x):
    r = F(0)
    # Odd convergent of the positive Stieltjes fraction for I2(x)/I1(x).
    for k in range(19, 0, -1):
        r = x / (2 * (k + 1) + x * r)
    return r


def variance_lower():
    kappa = F(7, 1000)
    for i in range(50, 700):
        a, b = F(i, 50), F(i + 1, 50)
        m = ratio_upper(b)
        assert 1 - 3*m/a - m*m > kappa
    assert F(1, 36) > kappa and F(1, 18) > kappa
    return kappa


if __name__ == "__main__":
    k = variance_lower()
    for side in (4, 6, 8, 10):
        print(side, check(side), "orthogonal two-edge components",
              "squared distance at least", k*k/4)
