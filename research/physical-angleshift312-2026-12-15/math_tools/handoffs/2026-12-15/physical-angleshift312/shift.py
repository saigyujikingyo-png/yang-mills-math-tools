"""Exact S1-S7 losses, Gaussian selection and disjoint high counts."""
from fractions import Fraction as F
from random import Random
from itertools import product
from math import ceil, prod
from collections import Counter


def check_rounds():
    count = 0
    for tau, end, start in product([F(2, 3), F(1, 100), F(3, 7)], range(1, 14),
                                   [8907, 10011, 78129, 10**12]):
        # q0 is a genuine integer, not the desired real ratio.
        q0 = ceil(start / tau)
        t = F(start, q0)
        assert tau/2 <= t <= tau
        for i in range(2 * end + 1):
            L = (2**((i+1)//2)) * start
            u = t / 2**(i//2)
            q = L/u
            assert q == q0*2**i and q.denominator == 1
            a = F(1, 1 + i % 2)
            assert 2*a*L/(a*u) == 2*q
            if i % 2 == 0:
                j = i//2
                cap = 2*F(L, start)*(L/u**4 + F(1, start))
                assert cap <= (2*(2/tau)**4+2)*2**(6*j)*start
            if i < 2*end:
                P = 12*end+8-6*i
                assert P >= 14
                # Test only lengths above the explicit joint threshold.
                L0 = max(L, 2**(6*end+2))
                for den, num in [(1,1), (4,3), (10, 7), (128,65)]:
                    assert (2*a)**((P-6)*den) <= L0**(2*den)*2**num
                    count += 1
            count += 1
    return count


def check_selection():
    rng = Random(20261230)
    count = 0
    for r in [8, 9, 11, 12, 15]:
        K = 4**r
        g = 2**r
        for trial in range(121):
            n = rng.randrange(1, min(g, 120))
            start = K+rng.randrange(-g, g)
            grid = rng.randrange(1, max(g//4, 2))
            # Every block is a mark, with possible high multiplicity.
            raw = [(start+rng.randrange(-g,g), rng.randrange(1, 100),
                    rng.choice([1, 2, 1000, K, K**4])) for _ in range(n)]
            orig = Counter()
            for m, price, mult in raw:
                orig[m] += F(mult, price)
            upper = {m: v*F(rng.randrange(1, 21), 10) for m, v in orig.items()}
            W = sum(upper.values())
            occupied = {m//grid for m in orig if orig[m]*K >= W}
            bins = Counter()
            for m, w in upper.items():
                if orig[m]*K >= W:
                    bins[m//grid] += w
            assert bins.keys() == occupied
            assert sum(bins.values()) >= W*(1-F(2*n,K)) >= W*F(3,4)
            assert sum(b*b for b in bins.values())*len(occupied) >= W*W/2
            largest = max(([v for v in occupied if v % 3 == j] for j in range(3)), key=len)
            chosen = sorted(min(m for m in orig if m//grid==v and orig[m]*K >= W)
                            for v in largest)
            assert len(chosen)*3 >= len(occupied)
            assert all(b-a >= grid for a,b in zip(chosen, chosen[1:]))
            count += 1
    return count


def check_six():
    count = 0
    for a, N, delta in product([F(1,10), F(1,3), F(1,2)],range(1,12),range(6)):
        x = F(2+delta,7)
        H = [2+delta]
        P = [F(H[0],3)]
        for i in range(N):
            H.append(1+(delta+3*i)%11)
            P.append(a * H[-1]/H[-2]+x)
            assert H[-1]*a <= H[-2]*P[-1]
        assert 3*prod(P) >= a**N
        count += 1
    return count


def common():
    rng = Random(1013)
    count = 0
    for n, b in product(range(5, 101), range(1, 17)):
        rows = [[rng.randrange(1, 10**7) for _ in range(b)] for _ in range(n)]
        per = [max(range(b), key=row.__getitem__) for row in rows]
        choice, m = Counter(per).most_common(1)[0]
        assert b*m >= n
        assert all(b*row[choice] >= sum(row) for j,row in zip(per,rows) if j == choice)
        count += 1
    return count


def successive():
    # Explicit schedule for every threshold below K.
    count = 0
    for J in range(1, 37):
        K = 2**520
        for i in range(2*J):
            B = F(2**i*K)*(1-F(i,4*J))
            B1 = F(2**(i+1)*K)*(1-F(i+1,4*J))
            assert B-B1/2 == F(2**i*K,4*J)
            assert B1 >= 2**i*K
            if i%2 == 1:
                j = (i+1)//2
                assert B >= 4**(j-1)*K
            count += 1
    return count


if __name__ == '__main__':
    print('round budgets', check_rounds(), 'weighted bins', check_selection(),
          'successive choices', check_six(), 'common selection', common(),
          'threshold schedule', successive())
