"""Deterministic finite tests for the entropy and unequal repetition estimates."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, fsum, log

TOL = 5e-11


def geometry():
    eta = Q(3, 16)
    def distance(x, j):
        return min((x - j * eta / 4 - i * eta) % 1 for i in range(16))
    x = Q(127, 128)
    assert all(min(distance(x, j), distance(-x, -j)) == Q(1, 128) < eta / 16
               for j in range(2))
    count = 0
    # Each axis is reduced to one period, with all boundary points and each open cell.
    points = range(64)
    for d in (1, 2, 3):
        masks = [sum(1 << j for j in range(d + 1)
                     if min((p - 16 * j) % 64, (16 * j - p) % 64) < 4)
                 for p in points]
        assert all(mask.bit_count() <= 1 for mask in masks)
        for cells in product(masks, repeat=d):
            bad = 0
            for mask in cells:
                bad |= mask
            assert bad < (1 << (d + 1)) - 1
            count += 1
    return count


def bridge_layout():
    count = 0
    for power in range(6, 13):
        # A unit is 2**power s, all locations here in units of s.
        unit = 2**power
        for a in range(8, unit//8+1):
            points = sorted(4*a*v + 4*j + r*a
                            for v in range(unit//(4*a))
                            for j in range(a//8) for r in range(4))
            assert points[0] == 0 and points[-1] <= unit - 2
            assert all(y-x >= 2 for x,y in zip(points, points[1:]))
            assert unit // 128 <= len(points)//4 <= unit // 32
            count += 1
    return count


def finite_frame():
    # Uniform observations on incident edges give a twofold posterior ambiguity.
    count = 0
    for n in range(6, 15):
        edges = [set(e) for e in combinations(range(n), 2)]
        residual = Q(0)
        for u in edges:
            for v in edges:
                coeff = len(u & v)
                residual += Q(coeff * coeff if coeff != 1 else 0, (n - 1)**2)
                residual += Q(coeff if coeff != 1 else 0, (n - 1)**2)
                count += 1
        assert residual == Q(3*n, n-1)
        # E sum sqrt(posteriors) = sqrt(2) = sqrt(||sum f_i||² / n).
        assert Q(len(edges)*4, n*(n-1)) == 2
    return count


def information(probs, n):
    # The number of successes is a sufficient statistic for the whole binary record.
    terms = []
    for successes in range(n+1):
        weights = [comb(n, successes) * p**successes * (1-p)**(n-successes)
                   for p in probs]
        marginal = fsum(weights) / len(probs)
        terms += [w * log(w / marginal) for w in weights if w]
    return fsum(terms) / len(probs)


def repeated():
    count = 0
    for probs in combinations([0, .09, .32, .51, .57, .8, 1], 3):
        h = log(len(probs))
        u = [information(probs, n) for n in range(129)]
        a = [None] + [y - x for x, y in zip(u, u[1:])]
        assert all(-TOL <= value <= h+TOL for value in u)
        assert all(a[n] >= a[n+1] - TOL for n in range(1, len(u)-1))
        for m in (7, 17, 31, 64):
            for b in range(1, 10):
                for k in range(m+1):
                    assert a[k+1] <= h/(k+1) + TOL
                    assert u[m+k] - u[m] <= k*h/(m+1) + TOL
                    count += 1
                t = ceil(b * log(m+1))
                if t > m:
                    continue
                cut = min(u[k] + b*a[k+1] for k in range(t))
                assert cut*(1-(1-1/b)**t) <= u[t]+TOL
                assert cut - u[t] + u[m+t] - u[m] <= h/m + t*h/(m+1) + TOL
    return count


if __name__ == '__main__':
    print('Grid checks:', geometry())
    print('Uniform time layouts:', bridge_layout())
    print('Nonnegative frame entries:', finite_frame())
    print('Unequal repetition estimates:', repeated())
