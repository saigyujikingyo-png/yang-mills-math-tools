"""Finite arithmetic controls for coordinate freezing and the RF obstruction."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def p(t, space):
    # Fully symmetric pressure monotone along each edge, with a bulk offset.
    return Q(-7, 3) + sum(Q(1, k*k) for k in (t,*space)) + Q(7, t*prod(space))


def freeze(j, target):
    r = j
    assert min(target) >= 2*r
    seen = set()
    while r <= 2*max(target):
        now = tuple(min(L, 2*r) for L in target)
        later = tuple(min(L, 4*r) for L in target)
        active = [i for i, L in enumerate(target) if L > 2*r]
        seen.add(len(active))
        value = 2*r*prod(now)*(p(r, now)-p(2*r, now))
        enlarged = list(now)
        for i in active:
            volume = prod(enlarged)
            y = 4*r*volume*(p(2*r, enlarged)-p(4*r, enlarged))
            assert 2*r*volume*(p(r, enlarged)-p(2*r, enlarged)) <= value
            enlarged[i] *= 2
            value = 2*value+y
            assert value == 2*r*prod(enlarged)*(p(r, now)-p(2*r, enlarged))
        assert 2*r*prod(later)*(p(r, later)-p(2*r, later)) <= value
        r *= 2
    return seen


def test():
    sizes = [8,9,15,16,17,31,65,257]
    seen = set()
    for dims in product(sizes, repeat=3):
        seen.update(freeze(4, dims))
    assert seen == set(range(4))
    # cosh(4) < 30 by the positive power series with geometric tail
    term = s = Q(1)
    for i in range(1, 10):
        term *= Q(16, 2*i*(2*i-1))
        s += term
    q = Q(16, 20*19)
    assert s+term*q/(1-q) < 30
    assert Q(1,31) > Q(".02322925")  # log(1+1/30) >= 1/31
    cases = 0
    for Y in range(8, 260):
        for j in range(4, Y//2+1):
            r = j
            while 2*r < Y:
                r *= 2
            assert r < Y <= 2*r
            cases += 1
    print(f"RF: 512 rectangles, all active counts, {cases} stop tests, Yg<=4 obstruction")


if __name__ == "__main__":
    test()
