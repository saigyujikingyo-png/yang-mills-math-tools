"""SC1–4 的有限代数测试。用整数保留每个核各自的分母，见同目录 README。"""

from itertools import product
from math import prod


STATES = range(3)
M, R, P, V, N = 3000, 3075, 3039, 2979, 16
B = ((3041, 2, 32), (2, 3041, 32), (32, 32, 3011))


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in STATES) for i in STATES)


def multiply(a, b):
    return matrix(lambda i, j: sum(a[i][h] * b[h][j] for h in STATES))


def trace(a):
    return sum(a[i][i] for i in STATES)


def square_norm(a):
    return sum(x * x for row in a for x in row)


def heads(j):
    # H_{ja} 的分母是 6 R^j，保留常向量及 (1,-1,0)。
    v = (1, -1, 0)
    return matrix(lambda x, y: 2 * R**j + 3 * P**j * v[x] * v[y])


POW = [matrix(lambda x, y: int(x == y))]
for _ in range(2 * N):
    POW.append(multiply(POW[-1], B))

# 标签 i 只在 (i,i) 出现。d_i 的分母为 M^2。
DIST = tuple(abs(B[i][i] - M) * M + abs(POW[2][i][i] - M**2)
             for i in STATES)
I = {j: {i for i in STATES if 4 * j * DIST[i] <= M**2}
     for j in range(1, N + 1)}
K = {2}


def rest(j):
    return matrix(lambda x, y: POW[j][x][y]
                  - (B[x][x]**j if x == y and x in I[j] else 0))


D = {j: rest(j) for j in I}
H = {j: heads(j) for j in I}
ERR = {j: matrix(lambda x, y: abs(H[j][x][y] - 6 * D[j][x][y])) for j in I}
ZH = R**N + P**N
ZP = trace(POW[N]) - B[2][2]**N


def check_seams():
    assert P**2 > M * R > V**2 and P < R
    assert DIST == (371709, 371709, 101169)
    assert I[6] == set(STATES) and I[7] == I[N] == K
    for v, r in (((1, 1, 1), R), ((1, -1, 0), P), ((1, 1, -2), V)):
        assert all(sum(B[x][y] * v[y] for y in STATES) == r * v[x] for x in STATES)
    assert H[4][0][1] < 0 and D[4][0][0] < D[4][0][1]
    splits = 0
    for j in I:
        assert K <= I[j]
        for u in range(1, j):
            v = j - u
            assert multiply(H[u], H[v]) == matrix(lambda x, y: 6 * H[j][x][y])
            split = multiply(D[u], D[v])
            assert all(0 <= split[x][y] <= D[j][x][y] <= POW[j][x][y]
                       for x, y in product(STATES, repeat=2))
            splits += 1
    # 直接枚举开路径，排除逐弧同色，再与闭式相对。
    paths = 0
    for j in range(1, 11):
        raw = [[0] * 3 for _ in STATES]
        for path in product(STATES, repeat=j + 1):
            paths += 1
            if path[0] in I[j] and len(set(path)) == 1:
                continue
            raw[path[0]][path[-1]] += prod(B[x][y] for x, y in zip(path, path[1:]))
        assert tuple(map(tuple, raw)) == D[j]
    return splits, paths


def cross_bound(gaps, arms):
    # 每个差核取逐点绝对值，其余缝以 6 B^j 上控。
    # 总分母 6^k R^N。逐子集分别平方核对单项和多项的 HS 上端。
    total = 0
    for mask in range(1, 1 << len(gaps)):
        single = mask.bit_count() == 1
        expr, bound2 = POW[0], R**(2 * sum(arms))
        for i, (j, b) in enumerate(zip(gaps, arms)):
            if mask & (1 << i):
                factor = ERR[j]
                if single:
                    bound2 = (square_norm(factor) * trace(POW[2 * (N - j)])
                              * 36**(len(gaps) - 1))
                else:
                    bound2 *= square_norm(factor)
            else:
                factor = matrix(lambda x, y: 6 * POW[j][x][y])
                if not single:
                    bound2 *= 36 * R**(2 * j)
            expr = multiply(multiply(expr, factor), POW[b])
        value = trace(expr)
        assert 0 <= value and value**2 <= bound2
        total += value
    return total


def check_records(gaps, arms):
    k = len(gaps)
    assert len(arms) == k and sum(gaps) + sum(arms) == N
    scale = 6**k
    bound = cross_bound(gaps, arms)
    # 每个缝右端保留一片，紧随其后的完整臂再保留 b 个片位。
    offsets, count = [], 0
    for b in arms:
        offsets.append(count)
        count += b + 1
    pairs = [(off - 1, off) for off in offsets]
    links = [(off + l, off + l + 1) for off, b in zip(offsets, arms) for l in range(b)]
    masses = [0] * 5
    dist_d = [0] * 5
    dist_p = [0] * 5
    true_mass = negatives = 0
    for record in product(STATES, repeat=count):
        arm = prod(B[record[l]][record[r]] for l, r in links)
        raw = arm
        tables = [arm] * 5
        for i, (j, (l, r)) in enumerate(zip(gaps, pairs)):
            x, y = record[l], record[r]
            raw *= POW[j][x][y]
            h, d = H[j][x][y], 6 * D[j][x][y]
            for m, term in enumerate((d, h, abs(h), max(0, h), d if i % 2 else abs(h))):
                tables[m] *= term
        if all(x == 2 for x in record):
            raw -= B[2][2]**N
        assert 0 <= tables[0] <= scale * raw
        true_mass += raw
        negatives += tables[1] < 0
        for m, value in enumerate(tables):
            masses[m] += value
            dist_d[m] += abs(value - tables[0])
            dist_p[m] += abs(value * ZP - raw * scale * ZH)
    assert true_mass == ZP and masses[1] == scale * ZH
    assert max(dist_d) <= bound
    assert max(dist_p) <= 2 * (bound + scale * abs(ZH - ZP)) * ZP
    return 3**count, negatives, 2**k - 1


def check_whole_circle():
    # 一条全圈缝细分，积分掉中点时要消去多出的一份分母 6。
    # I(N)=K 给出全圈 D_T 恰好是空号的未归一权。
    split = multiply(D[8], D[8])
    assert trace(D[N]) == ZP
    discrepancy = 0
    for x in STATES:
        h = H[N][x][x]
        assert sum(H[8][x][y] * H[8][y][x] for y in STATES) == 6 * h
        assert 0 <= split[x][x] <= D[N][x][x]
        discrepancy += abs(h - 6 * D[N][x][x])
    assert 6 * discrepancy <= 2 * cross_bound((8, 8), (0, 0)) + 36 * abs(ZP - ZH)


if __name__ == "__main__":
    splits, paths = check_seams()
    check_whole_circle()
    cases = [
        ((9, 4), (1, 2)), ((7, 5), (4, 0)), ((8, 8), (0, 0)),
        ((4, 4, 4), (2, 1, 1)), ((4, 4, 4, 4), (0, 0, 0, 0)),
    ]
    results = [check_records(*case) for case in cases]
    records, negative, terms = map(sum, zip(*results))
    assert negative > 0
    print(f"通过，开路径 {paths} 条，细分 {splits} 种，记录 {records} 格，"
          f"其中带符号表负格 {negative} 个。逐项核对了 {terms} 个非空差核子集。")
