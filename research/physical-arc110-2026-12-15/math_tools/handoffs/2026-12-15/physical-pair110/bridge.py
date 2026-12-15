"""Exact finite controls for the WIRE and SWEEPS interfaces. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from math import prod


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def diam(k):
    return max(F(k[i][p]*k[j][q], k[i][q]*k[j][p])
               for i, j, p, q in product(range(2), repeat=4))


def probability_checks():
    # Six sites. Vertex factors are absorbed into the kernel ending there.
    kernels = [[[9, 1], [1, 7]], [[8, 3], [1, 9]], [[13, 1], [2, 11]],
               [[12, 3], [2, 15]], [[8, 2], [2, 9]]]
    n = len(kernels)+1
    states = list(product(range(2), repeat=n))
    weights = {x: (1+2*x[0])*prod(k[x[i]][x[i+1]] for i, k in enumerate(kernels))
               for x in states}
    norm = sum(weights.values())

    def marg(a, b, law):
        totals = {}
        for x, w in law.items():
            k = x[:a], x[b:]
            totals[k] = totals.get(k, 0)+w
        return totals

    largest = F(1)
    for i in range(n-1):
        left, right = marg(i, n, weights), marg(0, i+2, weights)
        both = marg(i, i+2, weights)
        if 0 < i < n-2:
            a, b, c = kernels[i-1:i+2]
            k = matmul(matmul(a, b), c)
            cap = diam(k)
            assert cap <= min(diam(a), diam(b), diam(c))
            # With no intervening endpoints left out, this is an exact check of
            # the two-sided density factorization under the conditional law.
            for (x, y), w in both.items():
                left_part = (1+2*x[0])*prod(kernels[j][z][x[j+1]]
                                             for j, z in enumerate(x[:-1]))
                right_part = prod(kernels[i+2+j][z][y[j+1]]
                                  for j, z in enumerate(y[:-1]))
                assert w == left_part*k[x[-1]][y[0]]*right_part
        else:
            cap = 1
        total = F(0)
        for x in states:
            l, r = x[:i], x[i+2:]
            hybrid = F(left[l, ()]*right[(), r], norm**2)*F(weights[x], both[l, r])
            ratio = hybrid*norm/weights[x]
            assert 0 < ratio <= cap
            total += hybrid
            largest = max(largest, ratio)
        assert total == 1
    assert largest == F(10549948, 6084337) > 1  # Non-product exterior. A bound by 1 would fail.
    print("hybrids   5 cuts x 64 configurations, max density ratio", largest, "> 1")

    # A heat bath is self-adjoint in the equilibrium inner product. The sweep
    # need not be. Verify the reversed product on all weighted delta functions.
    states = list(product(range(2), repeat=3))
    weights = {x: (1+2*x[0])*kernels[0][x[0]][x[1]]*kernels[1][x[1]][x[2]]
               for x in states}
    def bath(i):
        exterior = marg(i, i+1, weights)
        return [[F(weights[y], exterior[x[:i], x[i+1:]]) if
                 (x[:i], x[i+1:]) == (y[:i], y[i+1:]) else F(0)
                 for y in states] for x in states]
    a, b, c = map(bath, range(3))
    sweep, back = matmul(matmul(a, b), c), matmul(matmul(c, b), a)
    assert sweep != back
    lap = matmul(back, sweep)
    assert all(sum(row) == 1 for row in lap)
    for i, x in enumerate(states):
        for j, y in enumerate(states):
            assert weights[x]*sweep[i][j] == weights[y]*back[j][i]
            assert weights[x]*lap[i][j] == weights[y]*lap[j][i]
    print("sweeps    8 x 8 equilibrium adjoint, ordered sweep differs from reverse")


def scalar_checks():
    c_lo, c_hi = 11/(3*F('3.14160')**2), 11/(3*F('3.14159')**2)
    assert 6*c_lo > 2
    assert 5*c_hi < F(19, 10) and F(9, 2)*c_hi < F(7, 4)
    assert 3*c_hi < F(6, 5) and F(3, 2)*c_hi < 1
    assert c_lo*40000/2000 > 7
    assert 4*(1-F(1, 2000)) > F('3.9') and 25*F(2, 2000) < F('.2')**2
    assert 1-(2/F('3.9'))**2 > F('.85')**2
    assert F('3.54')-F('.55')*F('.011')-F('.55')/(1-F('.01')**2) > F('2.98')
    assert 1/(F('2.98')*(1-F('.01')**2)) < F('.35')
    assert 3*F(1, 999) < F(1, 10)
    assert F(3*24*24, 8) == 216
    print("WIRE      exponents, pins, contact and averaging constants passed")


def check():
    scalar_checks()
    probability_checks()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
