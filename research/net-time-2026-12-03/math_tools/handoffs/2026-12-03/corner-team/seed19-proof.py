"""Exact checks for the colored auxiliary gas. Python 3, no nonstandard packages."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


def cube():
    """Enumerate injective graph embeddings with the origin fixed, without assuming rigidity."""
    unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]

    @lru_cache(None)
    def nbr(p):
        return {tuple(x + s * y for x, y in zip(p, v)) for s in (-1, 1) for v in unit}

    placed = [(0,) * 4]
    used = set(placed)
    counts = [0, 0]

    def visit(v):
        if v == 16:
            counts[0] += 1
            counts[1] += placed[4] == unit[2] and placed[8] == unit[3]
            return
        pred = [v ^ bit for bit in (1, 2, 4, 8) if v & bit]
        pts = set.intersection(*(nbr(placed[u]) for u in pred)) - used
        for p in pts:
            placed.append(p)
            used.add(p)
            visit(v + 1)
            used.remove(p)
            placed.pop()

    visit(1)
    assert counts == [384, 8]
    print('4D injective embeddings at a fixed origin, before/after marking:', *counts)


def log_jets(p, dp, order):
    """Coefficients of log p and its marker derivative. p(0)=1, dp(0)=0."""
    assert p[0] == 1 and dp[0] == 0
    c, dc = [Q(0)], [Q(0)]
    for k in range(1, order + 1):
        c.append(p[k] - sum(j * c[j] * p[k-j] for j in range(1, k)) / Q(k))
        dc.append(dp[k] - sum(dc[j] * p[k-j] for j in range(1, k)))
    return c, dc


def square(flux):
    """One free unit square. Sum over vacancy or one of four colors with a +/- frame."""
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    edge_bit = {e: 1 << j for j, e in enumerate(edges)}
    scale, order = 8, 5
    # Indexed by T, exact occupied color set, degree, then source derivative.
    tab = [[[[0, 0] for _ in range(5)] for _ in range(16)] for _ in range(16)]
    for state in product(range(-4, 5), repeat=4):
        colors = [abs(x)-1 for x in state]
        k = sum(x != 0 for x in state)
        seen = sum(1 << a for a in set(colors) if a >= 0)
        mark = sum(colors[i] == 0 and colors[i+2] == 2 for i in (0, 1))
        weights = [scale**4] * 16
        for idx, (i, j) in enumerate(edges):
            a, b = sorted((colors[i], colors[j]))
            if a < 0:
                continue
            sign = (1 if state[i] * state[j] > 0 else -1) * (flux if idx == 0 else 1)
            # The diagonal Gram term is the color degree, independent of T.
            bit = edge_bit.get((a, b), 0)
            for T in range(16):
                z = 2 if a == b else int(bool(bit & T))
                weights[T] = (weights[T] // scale) * (scale + z * sign)
        for T, w in enumerate(weights):
            dest = tab[T][seen][k]
            dest[0] += w
            dest[1] += mark * w

    totals = [[Q(0)] * (order + 1) for _ in range(2)]
    omit_edge_filter = Q(0)
    for T in range(16):
        for S in range(16):
            p = [[Q(0)] * (order + 1) for _ in range(2)]
            for mask in range(16):
                if mask & ~S:
                    continue
                for k, coeff in enumerate(tab[T][mask]):
                    for d in (0, 1):
                        p[d][k] += Q(coeff[d], scale**4 * 2**k)
            c, dc = log_jets(*p, order)
            sg = (-1)**(S.bit_count() + T.bit_count())
            if T == 15:
                omit_edge_filter += sg * c[4]
            for d, series in enumerate((c, dc)):
                for k, x in enumerate(series):
                    totals[d][k] += sg * x

    for d, copies in enumerate((8, 2)):
        assert not any(totals[d][:4])
        assert totals[d][4] == Q(copies * flux, scale**4)
        assert totals[d][5] != 0
    assert omit_edge_filter != totals[0][4]
    print('Z2 flux', flux, 't^4 ordinary/marked', totals[0][4], totals[1][4],
          't^5', totals[0][5], totals[1][5], 'without edge filter', omit_edge_filter)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    cube()
    square(1)
    square(-1)
