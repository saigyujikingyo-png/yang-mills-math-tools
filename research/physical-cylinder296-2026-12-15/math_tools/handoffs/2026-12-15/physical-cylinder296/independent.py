"""Finite checks of the local identities in Independent.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product


def marginal(table, view):
    out = Counter()
    for row, weight in table.items():
        out[view(row)] += weight
    return out


def ratios(table, x, y, z):
    a = marginal(table, lambda row: (z(row), x(row)))
    b = marginal(table, lambda row: (z(row), y(row)))
    c = marginal(table, z)
    d = marginal(table, lambda row: (z(row), x(row), y(row)))
    return {row: F(d[z(row), x(row), y(row)] * c[z(row)],
                   a[z(row), x(row)] * b[z(row), y(row)]) for row in table}


def chain():
    law = {row: (17 * n * n + 31 * n) % 53 + 1
           for n, row in enumerate(product(range(2), repeat=7))}
    x, y, w = lambda row: row[:3], lambda row: row[3:6], lambda row: row[6]
    const = lambda row: ()
    whole = ratios(law, x, y, w)
    parts = Counter({row: F(1) for row in law})
    for p, q in product(range(3), repeat=2):
        step = ratios(law, lambda row: x(row)[p], lambda row: y(row)[q],
                      lambda row: (w(row), x(row)[:p], y(row)[:q]))
        for row in law:
            parts[row] *= step[row]
    assert parts == whole
    uncond = ratios(law, x, y, const)
    joint = ratios(law, lambda row: (x(row), y(row)), w, const)
    first, second = ratios(law, x, w, const), ratios(law, y, w, const)
    for row in law:
        assert whole[row] / uncond[row] == joint[row] / (first[row] * second[row])
    print("Double chain and (2) verified on", len(law), "positive rows")


def power(a, n):
    for _ in range(n):
        a = [[sum(i * j for i, j in zip(row, col)) for col in zip(*a)] for row in a]
    return a


def guards():
    # 32 arcs. O records two guard ends and the central complement point.
    u = [[F(i, 6) for i in row] for row in ((3, 2, 1), (2, 3, 1), (1, 1, 4))]
    q = [[u[i][j] if max(i, j) < 2 else F(0) for j in range(3)] for i in range(3)]
    q4, q8, u8, u32 = power(q, 2), power(q, 3), power(u, 3), power(u, 5)
    z = sum(u32[i][i] for i in range(3))
    law = Counter()
    for v, w, e, x, y in product(range(3), repeat=5):
        comp = u8[e][w] * u8[w][v] - q8[e][w] * q8[w][v]
        assert comp >= 0
        law[v, w, e, x, y] = comp * q4[v][x] * q8[x][y] * q4[y][e] / z
    outside = marginal(law, lambda row: row[:3])
    err = sum(abs(weight - (outside[row[:3]] / 4 if max(row[3:]) < 2 else 0))
              for row, weight in law.items())
    bound = 2 * (2 * F(1, 6)**4 + F(1, 6)**8)
    assert 0 < err <= bound
    print("Guarded product (7) checked exactly on", len(law), "rows,",
          "L1 error", float(err), "bound", float(bound))


def placements(m, label):
    for a, b in product(permutations(range(m)), repeat=2):
        for bits in product(range(2), repeat=m - 1):
            shares = (*bits, (label - sum(bits)) % 2)
            yield tuple((j, a[j], b[j], shares[j]) for j in range(m))


def example():
    m = 4
    sl = [tuple(placements(m, label)) for label in (0, 1)]
    for axis, pos in product(range(3), range(m)):
        views = [Counter(tuple(p for p in row if p[axis] != pos) for row in branch)
                 for branch in sl]
        assert views[0] == views[1]
    for branch in sl:
        occupancy = Counter(row[0][1:3] for row in branch)
        assert len(occupancy) == m*m
        assert {F(n, len(branch))**2 for n in occupancy.values()} == {F(1, m**4)}
    print("M=4 example:", 2*len(sl[0]), "slices,", 3*m,
          "missing layers, target-pair hit probability", F(1, m**4))

    # The smaller M=2 table enumerates the actual conditional ratios as well.
    m = 2
    table = Counter((x, y) for label in (0, 1)
                    for x, y in product(placements(m, label), repeat=2))
    cells = tuple(product(range(m), repeat=2))
    target = (0, 0)
    def moves(j):
        a, b = cells[j]
        return tuple(((u - a) % m, (v - b) % m) for u, v in cells[:j])
    def read(plane, mask):
        return tuple(item for item in plane if item[0] == 0 and item[1:3] in mask)
    def score(row):
        return 2 if all(plane[0][1:3] == target for plane in row) else 1
    for p, q in product(range(len(cells)), repeat=2):
        values = ratios(table, lambda row: read(row[0], (target,)),
                        lambda row: read(row[1], (target,)),
                        lambda row: (row[0][1:], row[1][1:],
                                     read(row[0], moves(p)), read(row[1], moves(q))))
        assert all(value == score(row) for row, value in values.items())
    print("M=2 conditional ratios:", len(table), "rows x", m**4, "shifted templates")


if __name__ == "__main__":
    chain()
    guards()
    example()
