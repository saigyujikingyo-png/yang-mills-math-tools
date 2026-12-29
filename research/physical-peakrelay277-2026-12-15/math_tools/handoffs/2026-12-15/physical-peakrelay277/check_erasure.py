"""Finite exact checks for the two forced blocks in ERASURE.md."""
from fractions import Fraction as F
from itertools import product, combinations


def mult(A, B):
    return [[sum(x*y for x, y in zip(row, col))
             for col in zip(*B)] for row in A]


def power(A, n):
    out = [[int(i == j) for j in range(len(A))] for i in range(len(A))]
    for _ in range(n):
        out = mult(out, A)
    return out


def check():
    # Non-uniform rank-one perturbation of the identity, with genuine integer powers.
    U = [[6, 2], [2, 9]]
    M, q = 3, 4
    z = F(9, 8)
    test = [(1, 0), (0, 0), (0, 1)]
    # Make labels symmetric, including non-diagonal tests.
    hits = paths = 0
    for u, label in test:
        u = 2 if u == 0 else 1
        same = lambda a, b: (a == b == 0) if label == 0 else (a != b)
        X = power(U, u)
        Q = [[v * same(i, j) for j, v in enumerate(row)]
             for i, row in enumerate(X)]
        A = mult(Q, power(U, M-u))
        W = power(U, M)
        B = [[(w+(z-1)*a)/z for w, a in zip(wrow, arow)]
             for wrow, arow in zip(W, A)]
        pairs = dict.fromkeys(combinations(range(q), 2), 0)
        for path in product(range(2), repeat=M*q):
            paths += 1
            weight = 1
            for i, x in enumerate(path):
                weight *= U[path[i-1]][x]
            active = [j for j in range(q) if same(path[M*j], path[M*j+u])]
            for pair in combinations(active, 2):
                pairs[pair] += weight * z**(len(active)-q)
        for (i, j), expected in pairs.items():
            l = j-i-1
            C = mult(mult(A, power(B, l)), mult(A, power(B, q-2-l)))
            assert C[0][0]+C[1][1] == expected
            hits += 1
    print('exact block paths', paths, 'forced-pair identities', hits)


if __name__ == '__main__':
    check()
