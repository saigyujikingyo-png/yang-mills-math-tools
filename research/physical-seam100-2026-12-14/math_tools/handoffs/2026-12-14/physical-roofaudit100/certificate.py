"""Exact dual identities on the grid 1,q,q^2,infinity."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb


def parse_row(s):
    kind, axes, time = s.split()
    return kind, tuple(int(x) for x in axes), tuple(int(x) for x in time)


SUPPORT = """
P 000 0
P 000 2
C 000 0
P 001 1
S 001 12
P 002 2
R 002 0
S 003 01
P 003 2
C 011 0
C 012 0
P 022 0
S 022 01
C 022 0
P 023 2
P 033 2
P 111 1
S 111 12
R 112 0
S 122 02
S 122 12
P 222 2
R 222 0
S 223 01
P 223 2
S 233 02
S 333 02
""".strip().splitlines()


def identity(q, support=SUPPORT, goal=None):
    if goal is None:
        goal = F(1, 8) if q == 4 else 1 - F(6, q*q)
    keys = list(combinations_with_replacement(range(4), 4))[:-1]
    columns = []
    for s in support:
        kind, axes, time = parse_row(s)
        x = time[0]
        coef = [F(0)] * 4
        if kind == "P":
            assert len(time)==1 and x<3
            coef[x], coef[3] = 1, -q**x
        elif kind == "S":
            x,y = time
            assert 0<=x<y<3
            r = F(q)**(x-y) if 3 in axes else F(1)
            coef[x], coef[y], coef[3] = r, -1, q**y-r*q**x
        else:
            assert kind in ("C","R") and time==(0,)
            if kind=="R":
                assert axes in [(0,0,2),(0,1,2),(1,1,2),(2,2,2)]
            m = -1 if kind=="R" else 1
            coef = [m*q,-m*(q+1),m,0]
        column = [F(0)] * len(keys)
        for i,c in enumerate(coef):
            key=tuple(sorted(axes+(i,)))
            if key != (3,3,3,3):
                column[keys.index(key)] += c
        columns.append(column)
    target = [F(0)]*len(keys)
    for j in range(5):
        key = (0,)*(4-j)+(1,)*j
        target[keys.index(key)] = F(comb(4,j)*(-1)**j*q**(4-j),(q-1)**4)
    target[0] -= goal
    matrix = [list(r) for r in zip(*columns,target)]
    for i in range(len(columns)):
        j = next(j for j in range(i,len(keys)) if matrix[j][i])
        matrix[i],matrix[j]=matrix[j],matrix[i]
        row = matrix[i]
        matrix[i]=[x/row[i] for x in row]
        for j,r in enumerate(matrix):
            if j!=i and r[i]:
                matrix[j]=[x-r[i]*y for x,y in zip(r,matrix[i])]
    coeff=[r[-1] for r in matrix[:len(columns)]]
    assert all(sum(x*y for x,y in zip(coeff,r))==t for r,t in zip(zip(*columns),target))
    assert len(coeff) == 27 and len(target) == 34 and min(coeff) >= 0
    return dict(zip(support,coeff))


if __name__=="__main__":
    for q in range(4,10):
        print("q =",q)
        for row, coefficient in identity(q).items():
            print(" ",row,coefficient)
