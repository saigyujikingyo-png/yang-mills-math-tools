"""Q8 Wilson square. All finite counts and transfer inequalities are exact."""
from fractions import Fraction
from itertools import product
from math import exp, fsum, log, sqrt

G = range(8)
I = range(5)
REAL = (1, 0, 0, 0, -1, 0, 0, 0)
CLASS = (0, 2, 3, 4, 1, 2, 3, 4)
REPS = (0, 4, 1, 2, 3)
BASE = ((0, 1, 2, 3), (1, 4, 3, 6), (2, 7, 4, 1), (3, 2, 5, 4))
MUL = [[BASE[a % 4][b % 4] ^ ((a ^ b) & 4) for b in G] for a in G]
INV = [a if a % 4 == 0 else a ^ 4 for a in G]
CELLS = ((0, 1, 2), (4, 3, 6), (5, 7))
CELL = [next(j for j, s in enumerate(CELLS) if a in s) for a in G]
COL = (0, 1, 0, 2)
K = 3
STATES = list(product(G, repeat=4))
CODES = list(product(range(3), repeat=4))
assert all(MUL[a][INV[a]] == 0 for a in G)
assert all(MUL[MUL[a][b]][c] == MUL[a][MUL[b][c]] for a, b, c in product(G, repeat=3))


def word(edges):
    h = 0
    for e in edges:
        h = MUL[h][e]
    return h


def power(r, n):
    return word([r] * (n % 4))


def local_estimate(m):
    # Bring all increments to the start of the loop by conjugation.
    checked = 0
    for rs in STATES:
        num = sum(bool(r) for r in rs)
        full = word(rs)
        extrap = [word(power(r, m * K) for e, r in enumerate(rs) if COL[e] == j)
                  for j in range(K)]
        bound = 0
        for e, r in enumerate(rs):
            if r == 0:
                continue
            same = sum(s != 0 and COL[i] == COL[e] for i, s in enumerate(rs))
            bound += (1 - REAL[r]) * abs(m) * (
                num - 1 + abs(m * K - 1) + abs(m) * K * (same - 1))
        for h in G:
            base = (1 - m) * REAL[h] + m * REAL[MUL[full][h]]
            residual = K * base - sum(REAL[MUL[t][h]] for t in extrap)
            assert abs(residual) <= K * bound
            checked += 1
    return checked


def matrix_product(a, b):
    return [[sum(a[i][l] * b[l][j] for l in I) for j in I] for i in I]


def trace(a):
    return sum(a[i][i] for i in I)


def orbit_tables():
    sizes = [0] * 5
    counts = {c: [0] * 5 for c in CODES}
    t = [[0] * 5 for _ in I]
    # beta = 2 log 2. Constant offsets in the action clear denominators.
    magnetic = [2 ** (1 + REAL[g]) for g in REPS]
    electric = [2 ** (2 + 2 * REAL[g]) for g in G]
    for y in STATES:
        j = CLASS[word(y)]
        sizes[j] += 1
        counts[tuple(CELL[e] for e in y)][j] += 1
        for i, g in enumerate(REPS):
            # Fix one row representative (g,1,1,1) and sum over the target orbit.
            weight = electric[MUL[INV[g]][y[0]]]
            for e in y[1:]:
                weight *= electric[e]
            t[i][j] += magnetic[i] * magnetic[j] * weight
    assert sizes == [512, 512, 1024, 1024, 1024]
    assert all(sizes[i] * t[i][j] == sizes[j] * t[j][i] for i, j in product(I, repeat=2))
    channel = [[counts[c][i] * (1024 // sizes[i]) for i in I] for c in CODES]
    assert all(sum(row[i] for row in channel) == 1024 for i in I)
    return sizes, channel, t


def coupling(sizes, j):
    # Haar inputs, then an independent uniform draw in each selected cell.
    sel = [e for e in range(4) if COL[e] == j]
    den = 6 ** len(sel)
    table = [[0] * 5 for _ in I]
    for x in STATES:
        i = CLASS[word(x)]
        opts = [CELLS[CELL[x[e]]] for e in sel]
        for repl in product(*opts):
            out = list(x)
            wt = 1
            for e, y in zip(sel, repl):
                r = MUL[y][INV[x[e]]]
                out[e] = MUL[power(r, 2 * K)][x[e]]
                wt *= 6 // len(CELLS[CELL[x[e]]])
            table[i][CLASS[word(out)]] += wt
    assert all(sum(table[i]) == den * sizes[i] for i in I)
    assert all(sum(table[i][l] for i in I) == den * sizes[l] for l in I)
    return [[Fraction(table[i][l], den * sizes[i]) for l in I] for i in I]


def contraction(a, b, sizes, norm):
    couplings = [coupling(sizes, j) for j in range(K)]
    values = []
    for p, q in product(couplings, repeat=2):
        total = sum(b[i][j] * a[l][r] * sizes[i] * p[i][l] * q[j][r] / sizes[r]
                    for i, j, l, r in product(I, repeat=4))
        assert 0 < total <= norm
        values.append(float(total / norm))
    assert min(values) < 1
    return min(values), max(values)


def information(t, a, b, t6, channel):
    z4, z6 = trace(b), trace(t6)
    p = [[[t[i][l] * t[l][j] * b[j][i] for j in I] for l in I] for i in I]
    qa = [[a[i][j] * a[j][i] for j in I] for i in I]
    pz = [t6[l][l] for l in I]
    assert sum(p[i][l][j] for i, l, j in product(I, repeat=3)) == z6
    assert sum(qa[i][j] for i, j in product(I, repeat=2)) == z4
    assert all(sum(p[i][l][j] for i, j in product(I, repeat=2)) == pz[l] for l in I)
    raw = fsum(p[i][l][j] / z6 * log((p[i][l][j] * z4) / (qa[i][j] * pz[l]))
               for i, l, j in product(I, repeat=3))
    pcden, qaden = z6 * 1024 ** 3, z4 * 1024 ** 2
    zc = [sum(v[l] * pz[l] for l in I) for v in channel]
    sum_p = sum_q = 0
    terms = []
    affinity = [0.0] * len(channel)
    for x, y in product(channel, repeat=2):
        weights = [sum(x[i] * y[j] * p[i][l][j] for i, j in product(I, repeat=2))
                   for l in I]
        qxy = sum(x[i] * y[j] * qa[i][j] for i, j in product(I, repeat=2))
        subtotal = []
        for idx, z in enumerate(channel):
            pp = sum(z[l] * weights[l] for l in I)
            qq = qxy * zc[idx]
            sum_p += pp
            sum_q += qq
            subtotal.append(pp / pcden * log((pp * z4) / qq))
            affinity[idx] += sqrt((pp / pcden) * (qxy / qaden))
        terms.append(fsum(subtotal))
    assert sum_p == pcden and sum_q == pcden * z4
    coded = fsum(terms)
    assert 0 < coded < raw
    # Maximize the affinity over all independent middle-code distributions.
    max_aff = sqrt(fsum(v * v for v in affinity))
    assert 0 < max_aff <= 1 + 1e-13
    return raw, coded, max_aff


def main():
    n = sum(local_estimate(m) for m in (2, -1))
    sizes, channel, t = orbit_tables()
    a = matrix_product(t, t)
    b = matrix_product(a, a)
    t6 = matrix_product(a, b)
    cmin, cmax = contraction(a, b, sizes, trace(t6))
    raw, coded, max_aff = information(t, a, b, t6, channel)
    print(f"exact: {n} plaquette checks, 9 trace bounds, 81^3 joint code masses")
    print(f"trace ratios in [{cmin:.12f}, {cmax:.12f}]")
    print(f"KL raw {raw:.12g}, coded {coded:.12g}, loss {raw-coded:.12g}")
    print(f"max coded affinity over independent middle laws {max_aff:.12g}")
    print(f"unrelated single-edge tilt limit {log(exp(1)-1)-0.5:.12g}")


if __name__ == "__main__":
    main()
