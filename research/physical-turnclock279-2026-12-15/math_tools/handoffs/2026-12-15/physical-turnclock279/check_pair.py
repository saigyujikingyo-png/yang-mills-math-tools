"""Exact finite tests of Q2 and Q3, including tiny off-diagonal records."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def is_psd(matrix):
    """Rational symmetric Schur elimination, also allowing zero pivots."""
    a = [row[:] for row in matrix]
    for i, row in enumerate(a):
        if row[i] < 0:
            return False
        if row[i] == 0:
            if any(row[i+1:]):
                return False
            continue
        for j in range(i+1, len(a)):
            scale = a[j][i]/row[i]
            for k in range(i+1, len(a)):
                a[j][k] -= scale*row[k]
    return True


def check(m, pi, eps, g):
    # 2m edges. Even edges lie within pairs, odd edges are the gaps.
    # Each edge is marked if at least one refresh happened inside it.
    # Each marked edge independently assigns a state to the following vertex.
    size = len(pi)
    prob = (eps, 1-g)*m
    laws = [defaultdict(F) for _ in range(3)]
    for mask in product((0, 1), repeat=2*m):
        weight = prod(p if marked else 1-p for p, marked in zip(prob, mask))
        if not sum(mask):
            for state in range(size):
                laws[0][((state, state),)*m] += weight
            continue
        part = 1 if all(mask[1::2]) else 2
        for labels in product(range(size), repeat=sum(mask)):
            current = labels[-1]
            path = []
            used = 0
            for marked in mask:
                path.append(current)
                if marked:
                    current = labels[used]
                    used += 1
            key = tuple(zip(path[::2], path[1::2]))
            laws[part][key] += weight*prod(pi[i] for i in labels)
    a, c, e = [sum(law.values()) for law in laws]
    no = ((1-eps)*g)**m
    assert a == size*no and c == (1-g)**m and c+e == 1-no

    alphabet = list(product(range(size), repeat=2))
    tau = {(i, j): eps*pi[i]*pi[j] + (1-eps)*pi[i]*(i == j)
           for i, j in alphabet}
    assert len(laws[1]) == len(alphabet)**m
    assert all(f == c*prod(tau[x] for x in record)
               for record, f in laws[1].items())
    r = {x: sum(f for law in laws for record, f in law.items() if record[0] == x)
         for x in alphabet}
    for j, x in product(range(m), alphabet):
        bad = sum(f for record, f in laws[2].items() if record[j] == x)
        assert bad <= (1-c)*tau[x]/(1-eps)
        if x[0] != x[1]:
            assert bad <= (1-c)*tau[x]
        assert r[x] >= c*tau[x]
        assert r[x] == sum(f for law in laws for record, f in law.items()
                           if record[j] == x)

    coords = list(product(range(m), alphabet))
    dim = len(coords)
    mat = [[F(0)]*dim for _ in coords]
    for law in laws:
        for record, p in law.items():
            indices = [coords.index((j, x)) for j, x in enumerate(record)]
            for i, k in product(indices, repeat=2):
                mat[i][k] += p/(m*m)
    error = F(1, m)+(1-c)/(c*(1-eps))
    lower = [[F(0)]*dim for _ in coords]
    upper = [[F(0)]*dim for _ in coords]
    for i, (_, x) in enumerate(coords):
        for j, (_, y) in enumerate(coords):
            d = no/(m*m) if x == y and x[0] == x[1] else F(0)
            rank_one = c*tau[x]*tau[y]/(m*m)
            lower[i][j] = mat[i][j]-d
            upper[i][j] = (error*r[x]/m if i == j else F(0))+rank_one-lower[i][j]
    assert is_psd(lower) and is_psd(upper)
    return sum(len(law) for law in laws), len(coords), min(r.values())


if __name__ == '__main__':
    cases = records = dims = 0
    smallest = F(1)
    for m, p, eps, g in product((2, 3), (F(1, 2), F(1, 17)),
                                 (F(1, 4), F(1, 71)), (F(1, 6), F(1, 211))):
        count, dim, rare = check(m, (p, 1-p), eps, g)
        records += count
        dims += dim
        smallest = min(smallest, rare)
        cases += 1
    print('Q2,Q3 exact tables, records, total report dimensions, smallest unnormalized mass',
          cases, records, dims, smallest)
