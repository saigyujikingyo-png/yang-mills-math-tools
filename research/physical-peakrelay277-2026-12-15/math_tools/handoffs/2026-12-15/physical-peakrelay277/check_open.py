"""Closed-loop path checks for OPEN.md. Standard library, offline, no writes."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


def path_check(v, n=4):
    # Actual half-step kernel up to a common calibration. Full visible bridges retained.
    N, H = len(v), sum(x * x for x in v)
    A = tuple(tuple(H * (i == j) + x * y for j, y in enumerate(v))
              for i, x in enumerate(v))
    table = [defaultdict(lambda: [0] * (N + 1)) for _ in range(n)]
    total = pos = count = 0
    for path in product(range(N), repeat=2*n):
        w = 1
        for i, x in enumerate(path):
            w *= A[x][path[i - 1]]
        j = path[0] + 1 if len(set(path[::2])) == 1 else 0
        if v[0] != 1 and j == 1:
            j = 0
        total += w
        pos += w * bool(j)
        count += 1
        for r, tab in enumerate(table):
            tab[path[:2*r + 1]][j] += w
    assert total == H**(2*n) * (N - 1 + 4**n)
    if v[0] == 1:
        def h(q):
            return 1 + F(4**q - 1, N)
        p = h(1)**n / h(n)
        assert p == F(pos, total)
        for r, tab in enumerate(table):
            u = h(1)**r * h(n-r) / h(n)
            bayes, binary, tv = 0, 0, F(0)
            for key, row in tab.items():
                pm, nm = sum(row[1:]), row[0]
                same = len(set(key[::2])) == 1
                assert F(pm, pm+nm) == (p/u if same else 0)
                bayes += sum(row) - max(row)
                binary += min(pm, nm)
                tv += abs(F(pm, pos) - F(nm, total-pos)) / 2
            assert bayes == binary
            assert F(bayes, total) == min(p, u-p)
            assert tv == (1-u)/(1-p)
    else:
        delta = F(N-1, H)
        risk = sum(sum(row) - row[0 if key[0] == 0 else key[0]+1]
                   for key, row in table[0].items())
        exact = (N-1 + delta*(4**n-1) - (N-1)*(1 + 3*delta/(N-1))**n)/(N-1+4**n)
        assert F(risk, total) == exact < delta
    print('exact fine paths', count, 'v proportional to', v)


def scaling(m):
    with localcontext() as ctx:
        ctx.prec = len(str(2**(4*m))) + 56
        N, beta = D(2**(4*m)), D(1)/m

        def h(t):
            return 1 + ((beta*t).exp()-1)/N
        z = h(1)/h(2)
        X = N*z*h(1)
        L, c = X.ln(), beta+z.ln()
        T = D(int(N*m*L))/N
        n = 2 * 2**(int(T).bit_length()-1)
        s = T/n
        p = h(s)**n / h(T)
        assert abs(N*z**T*h(T)/X-2) < 4*L/N
        assert 0 < c < beta and L >= m
        assert abs(z**s*h(s)-1) + abs(z**(2*s)*h(2*s)-1) <= D(1)/(4*n)
        row = []
        for b in [D(0), D(1), D(m), D(2*m), T/2]:
            r = int(b/s)
            u = h(s)**r * h(T-r*s) / h(T)
            risk = min(p, u-p)
            missing_tv = (u-p)/(1-p)
            scale = (c*r*s).exp()
            row.append(2*risk*scale)
            if m >= 16:
                assert abs(2*risk*scale-1) < D('0.00001')
                assert abs(missing_tv*scale-1) < D('0.00001')
        print(m, n, *(f'{x:.12f}' for x in row))


if __name__ == '__main__':
    path_check((1, 1, 1))
    path_check((7, 1, 1))
    for m in [8, 16, 32, 64, 128]:
        scaling(m)
