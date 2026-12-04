"""Exact checks for the time-table bounds and the energy-cutoff tests."""
from fractions import Fraction as F
from itertools import combinations
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def schur(a, i=0):
    keep = [j for j in range(len(a)) if j != i]
    x = a[i][i]
    assert x
    return [[a[j][k] - a[j][i] * a[i][k] / x for k in keep] for j in keep]


def inertia(a):
    """Congruences only, including a 2 by 2 pivot if the diagonal vanishes."""
    pos = neg = 0
    while a:
        n = len(a)
        assert all(a[i][j] == a[j][i] for i in range(n) for j in range(n))
        pivot = next((i for i in range(n) if a[i][i]), None)
        if pivot is not None:
            pos += a[pivot][pivot] > 0
            neg += a[pivot][pivot] < 0
            a = schur(a, pivot)
            continue
        pair = next(((i, j) for i, j in combinations(range(n), 2) if a[i][j]), None)
        if pair is None:
            break
        i, j = pair
        b = a[i][j]
        rest = [k for k in range(n) if k not in pair]
        a = [[a[k][l] - (a[k][i]*a[j][l]+a[k][j]*a[i][l])/b
              for l in rest] for k in rest]
        pos += 1
        neg += 1
    return pos, neg, len(a)


def det_pos(a):
    d = F(1)
    while a:
        assert a[0][0] > 0
        d *= a[0][0]
        a = schur(a)
    return d


def subtract(a, b, f=F(1)):
    return [[x-f*y for x, y in zip(row, other)] for row, other in zip(a, b)]


def beta_examples():
    alpha, d = F(5, 2), F(1, 4)
    count = 0
    for k in range(1, 6):
        for t in combinations(range(1, 9), k):
            xt = (0,) + t
            base = [[alpha/(alpha+i+j) for j in xt] for i in xt]
            eta = prod((i/(i+alpha))**2 for i in t)
            for shift in (F(1), F(1, 2)):
                gram = [[base[u][v]*shift**(i+j) for v, j in enumerate(xt)]
                        for u, i in enumerate(xt)]
                a = [row[1:] for row in gram[1:]]
                net = schur(gram)
                assert det_pos(net)/det_pos(a) == eta
                assert inertia(subtract(net, a, eta)) == (k-1, 0, 1)
                high = [[gram[u][v]*F(1, 32)*d**(i+j) for v, j in enumerate(xt)]
                        for u, i in enumerate(xt)]
                # d^(5/2) = 1/32.  Conditional centering must use the cut Gram.
                corr = schur(high)
                bound = F(1, 32)**k*d**(2*sum(t))*eta
                assert det_pos(corr)/det_pos(a) == bound
                assert not inertia(subtract(corr, a, bound))[1]
                assert not inertia(subtract(net, corr))[1]
                count += 1
    assert F(64, 3969)*F(1, 4)**11 == F(1, 260112384)
    print("beta-law and shifted high-cut matrices checked", count)


def cutoff():
    nodes = tuple(F(i, 8) for i in (1, 2, 4, 5, 6, 7))
    r = F(1, 2)

    def moment(k, f):
        return [[sum(f(x)*x**(i+j) for x in nodes)/len(nodes)
                 for j in range(k)] for i in range(k)]

    seen = {}
    for k in range(1, 7):
        low = moment(k, lambda x: int(x > r))
        previous = None
        history = []
        for n in range(41):
            c = moment(k, lambda x: x**n*(x-r))
            if previous is not None:
                diff = subtract(c, previous, r)
                assert diff == moment(k, lambda x: x**(n-1)*(x-r)**2)
                assert not inertia(diff)[1]
            history.append(inertia(c)[0])
            assert not inertia(subtract(low, c, 1/(1-r)))[1]
            previous = c
        assert history == sorted(history)
        assert history[-1] == inertia(low)[0] == min(3, k)
        seen[k] = history.index(min(3, k))
    print("first stabilization n for 1..6 columns", list(seen.values()))
    old_target = moment(3, lambda x: F(1))
    penalty = [[x if i*j else F(0) for j, x in enumerate(row)]
               for i, row in enumerate(old_target)]
    eta = F(1, 10**8)
    winners = []
    for n in range(41):
        c = moment(3, lambda x: x**n*(x-r))
        if inertia(subtract(c, penalty, (1-r)*eta)) == (3, 0, 0):
            winners.append(n)
    assert winners
    print("low-band two-column test, eta", eta, "first strict certificate n", winners[0])
    assert inertia([[F(0), F(1)], [F(1), F(0)]]) == (1, 1, 0)


if __name__ == "__main__":
    beta_examples()
    cutoff()
