"""Check the finite certificate using only integer and rational arithmetic."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path


def inverse(w):
    return w[::-1].swapcase()


def reduce_word(w):
    stack = []
    for a in w:
        if stack and a == stack[-1].swapcase():
            stack.pop()
        else:
            stack.append(a)
    return ''.join(stack)


def orbit(w):
    t = w.translate(str.maketrans('xyXY', 'yxYX'))
    return (w, t, w.swapcase(), t.swapcase())


def key(w):
    r = reduce_word(w)
    return min(orbit(r) + orbit(inverse(r)))


def subst(w):
    return ''.join({'x': 'xy', 'y': 'XY', 'X': 'YX', 'Y': 'yx'}[a] for a in w)


def read_matrix(part, n):
    rows = [list(map(int, row.split())) for row in part.splitlines()]
    assert list(map(len, rows)) == list(range(1, n+1))
    return [[rows[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]


def pivots(M):
    # Schur complements. Positivity of all exact pivots proves M > 0.
    M = [[F(x) for x in row] for row in M]
    while M:
        d = M[0][0]
        assert d > 0
        yield d
        M = [[M[i][j] - M[i][0] * M[0][j] / d
              for j in range(1, len(M))] for i in range(1, len(M))]


def hand():
    p, q, r, t, L = map(F, ('0.5', '0.7094', '0.8311', '0.2688', '0.856'))
    basis = [(1, 1, 1, 1), (1, -1, -1, 1), (1, 1, -1, -1), (1, -1, 1, -1)]
    for i, (a, b, c, d) in enumerate(basis):
        m = (0, 0, 1, 1)[i]
        assert (d, c, b, a) == tuple((1-2*m)*u for u in basis[i])
        assert (a, c, d, b) == basis[(0, 3, 1, 2)[i]]
        w, ww = (p, p, q, r)[i], (p, r, p, q)[i]
        assert 1-ww > 0 and (L*w-(1-2*t)*m)*(1-ww)-t*t > F(1, 30000)
    assert 4*L == F(428, 125)
    print('Hand calculation: permutations and four determinants OK')


def certificate(filename):
    top, words, *parts = Path(__file__).with_name(filename).read_text().strip().split('\n\n')
    line, *entries = top.splitlines()
    a, b = map(int, line.split())
    assert a > b > 0
    reps = words.split()
    weights = [(w, int(p)) for w, p in (row.split() for row in entries)]
    chars = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]
    assert len(parts) == len(chars)
    assert all(set(w) <= set('xyXY') for w in reps + [w for w, p in weights])
    # The orbit average of d(S(w)) equals d evaluated at the substituted pair.
    for w, _ in weights:
        assert sorted(orbit(subst(w))) == sorted(subst(t) for t in orbit(w))
    # Collect a*W - b*W' - b*sum <G_chi, M_chi>.
    D = defaultdict(int)
    upper = 0
    for w, p in weights:
        D[key(w)] += a*p
        D[key(subst(w))] -= b*p
        upper += max(0, p)*len(w)**2
    all_pivots = []
    for chi, part in zip(chars, parts):
        G = read_matrix(part, len(reps))
        all_pivots.extend(pivots(G))
        for i, u in enumerate(reps):
            for j, v in enumerate(reps):
                for s, t in zip(chi, orbit(v)):
                    n = b*G[i][j]*s
                    D[key(u)] -= n
                    D[key(v)] -= n
                    D[key(inverse(u)+t)] += n
    D.pop('', None)
    main = D.pop(key('x'))
    error = sum(max(0, -r)*len(w)**2 for w, r in D.items())
    assert main > error
    assert (a, b, main, error, upper) == (133, 40, 2172926, 56774, 955683820)
    assert len(all_pivots) == 40 and min(all_pivots) > 526
    print(f'{len(weights)} potential terms, {len(reps)} representatives, '
          f'{len(all_pivots)} positive pivots, minimum > {int(min(all_pivots))-1}')
    print(f'lambda={a}/{b}, main={main}, error={error}, '
          f'lower={(main-error)}/{a}, upper={upper}')
    # lambda < phi^(5/2), via a rational lower bound for sqrt(5).
    assert F(223606, 100000)**2 < 5
    l = (1 + F(223606, 100000))/2
    assert F(a,b)**2 < l**5
    assert F(a,b) > F(81, 50)**2 and F(81, 50)**2 > F(81, 50)+1


if __name__ == '__main__':
    certificate('certificate.txt')
    hand()
