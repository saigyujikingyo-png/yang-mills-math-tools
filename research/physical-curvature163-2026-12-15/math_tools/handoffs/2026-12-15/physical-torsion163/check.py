"""第 163 轮 TU 的有限代数复核。离线执行，无外部文件或第三方包。"""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, pi, prod, sqrt, tanh


def transpose(a):
    return tuple(zip(*a))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def multiply(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def combine(a, b, sign=1):
    return tuple(tuple(x + sign * y for x, y in zip(r, s, strict=True))
                 for r, s in zip(a, b, strict=True))


def scale(a, number):
    return tuple(tuple(number * x for x in row) for row in a)


def diagonal(values):
    return tuple(tuple(v * (i == j) for j in range(len(values)))
                 for i, v in enumerate(values))


def identity(n):
    return diagonal((1,) * n)


def power(a, k):
    out = identity(len(a))
    for _ in range(k):
        out = multiply(out, a)
    return out


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def flatten(a):
    return tuple(x for row in a for x in row)


def mod2(a):
    return tuple(tuple(x % 2 for x in row) for row in a)


def congruence(a, cols):
    return mod2(multiply(multiply(cols, a), transpose(cols)))


def alternating(bits):
    out = [[0] * 4 for _ in range(4)]
    for (i, j), v in zip(combinations(range(4), 2), bits, strict=True):
        out[i][j] = out[j][i] = v
    return tuple(tuple(r) for r in out)


def rank_mod2(a):
    rows = list(a)
    rank = 0
    for k in range(len(a)):
        pivot = next((j for j in range(rank, len(a)) if rows[j][k]), None)
        if pivot is None:
            continue
        rows[pivot], rows[rank] = rows[rank], rows[pivot]
        for j in range(rank + 1, len(a)):
            if rows[j][k]:
                rows[j] = tuple(x ^ y for x, y in zip(rows[j], rows[rank]))
        rank += 1
    return rank


def orbit(start, neighbors):
    seen, stack = {start}, [start]
    while stack:
        for v in neighbors(stack.pop()):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


BITS = tuple(product(range(2), repeat=3))


def check_basis():
    # TU11。先以整数和有理数核查周期本身，再对交错型取模。
    for i, j in product(range(2), repeat=2):
        old = ((1, Q(1, 2), Q(i, 2), Q(j, 2)), *identity(4)[1:])
        cols = ((1, 0, 0, 0), (2, -1, -i, -j), *identity(4)[2:])
        new = multiply(cols, old)
        assert new == (old[0], (2, 0, 0, 0), *old[2:])
        assert multiply(cols, cols) == identity(4)
        for e in BITS:
            e_new = ((e[0] + i * e[1] + j * e[2]) % 2, e[1], e[2])
            assert congruence(alternating((*e, 0, 0, 0)), cols) == alternating(
                (*e_new, 0, 0, 0)
            )

    def neighbors(a):
        for i, j in product(range(4), repeat=2):
            if i == j:
                continue
            cols = list(identity(4))
            cols[i] = tuple(x ^ y for x, y in zip(cols[i], cols[j]))
            yield congruence(a, cols)

    # TU20。对全部 64 张四维图核查轨道与二元秩完全吻合。
    by_rank = {0: set(), 2: set(), 4: set()}
    for bits in product(range(2), repeat=6):
        a = alternating(bits)
        by_rank[rank_mod2(a)].add(a)
    assert tuple(map(len, by_rank.values())) == (1, 35, 28)
    for group in by_rank.values():
        assert orbit(next(iter(group)), neighbors) == group
    print("TU11, TU20  换基 32 例，四维合同轨道 1 / 35 / 28")


def fourier(weights):
    return {e: sum((-1) ** dot(e, a) * weights[a] for a in BITS) for e in BITS}


def check_charges():
    def moves(e):
        for i, j in product((0, 1), range(3)):
            if i != j:
                v = list(e)
                v[i] ^= e[j]
                yield tuple(v)

    groups = [orbit(e, moves) for e in ((0, 0, 0), (0, 1, 0), (0, 0, 1))]
    assert list(map(len, groups)) == [1, 3, 4]
    assert set.union(*groups) == set(BITS)
    for u, w, a in product(range(5), repeat=3):
        n = {c: a if any(c[:2]) else (u, w)[c[2]] for c in BITS}
        values = fourier(n)
        expect = (u + w + 6 * a, u + w - 2 * a, u - w)
        for group, d in zip(groups, expect, strict=True):
            assert {values[e] for e in group} == {d}
        assert fourier(values) == {e: 8 * v for e, v in n.items()}

    # 逆向取独立的整数电迹，检验对六个角色的反演确实等值。
    for raw in product(range(-3, 4), repeat=3):
        t = {e: raw[i] for i, group in enumerate(groups) for e in group}
        back = fourier(t)
        assert len({v for e, v in back.items() if any(e[:2])}) == 1

    for u, w, a, rp, rm, d in product(range(4), repeat=6):
        if rp + rm != u + w - 2 * a or d != u - w:
            continue
        if d == rp == rm == 0:
            assert u == w == a
        if u == w and rp == rm:
            assert d == 0 and rp == w - a

    # TU21。矩形无电与有电的秩决定每个角色的零端计数。
    for a, plus, minus in product(range(3), repeat=3):
        q = {0: 8 * a + plus + minus, 2: plus + minus, 4: plus - minus}
        for mu in BITS:
            t = {e: q[rank_mod2(alternating((*e, *mu)))] for e in BITS}
            axis = mu[::-1]
            for alpha, value in fourier(t).items():
                if not any(mu):
                    n = a + (plus + minus) * (not any(alpha))
                else:
                    n = plus * (not any(alpha)) + minus * (alpha == axis)
                assert value == 8 * n
    print("TU1–3, TU21  轨道大小 1 / 3 / 4，电反演与磁核角色通过")


def tv(p, q):
    return sum(abs(x - y) for x, y in zip(p, q, strict=True)) * Q(1, 2)


def check_tubes():
    for k in range(9):
        p = (Q(k, 8), 1 - Q(k, 8))
        q = p[::-1]
        for n in range(2, 6):
            joint = [sum(prod(law[i] for i in bits) for law in (p, q)) / 2
                     for bits in product((0, 1), repeat=n)]
            independent = [Q(1, 2**n)] * 2**n
            if n == 2:
                flipped = [joint[i ^ 1] for i in range(4)]
                assert tv(joint, independent) == tv(p, q)**2 / 2
                assert tv(joint, flipped) == tv(p, q)**2
            if tv(p, q) == 1:
                assert tv(joint, independent) == 1 - Q(1, 2**(n - 1))
    # 联合特征值的三位均被独立翻动。
    for i in range(3):
        for j in range(3):
            for x in BITS:
                y = list(x)
                y[i] ^= 1
                assert (-1)**y[j] == (-1)**(i == j) * (-1)**x[j]
    print("TU4  含噪两管、2 至 5 管整位及三个独立翻动通过")


def check_filter():
    # TU13。Lagrange 多项式滤去另两根，含一个可任意加大的常数。
    y0, y1, y2 = Q(3, 4), Q(1, 2), Q(4, 5)
    den = (y0 - y1) * (y0 - y2)
    p = (y1 * y2 / den, -(y1 + y2) / den, 1 / den)

    def node(k):
        return 10**15 + 8 * y0**k - 29 * y1**k + 11 * y2**k

    for k in range(1, 9):
        filtered = sum(
            p[r] * (-1)**i * comb(4, i) * node(k + r + i)
            for r, i in product(range(3), range(5))
        )
        assert filtered == 8 * y0**k * (1 - y0)**4
    # TU8 的有限版本。等能压缩的迹缺陷，非投影时严格正。
    for a, b in product((Q(k, 8) for k in range(9)), repeat=2):
        defect = a + b - a**2 - b**2
        assert (defect == 0) == (a in (0, 1) and b in (0, 1))
    # TU23 舍入。允许特征值略大于一。
    for i in range(105):
        t = Q(i, 100)
        assert abs(t - int(t >= Q(1, 2))) <= 2 * abs(t - t**2)
    print("TU8, TU13, TU23  有理四差、事件投影与零端舍入通过")



def shifted(plus, minus, r, k):
    return sum((r - p)**k for p in plus) - sum((r - m)**k for m in minus)


def paired_matrix(bp, bm):
    # 将对称、反对称基合回交换对，额外的正向量对应固定点。
    j = len(bm)
    l = len(bp)
    dense = [[0] * (l + j) for _ in range(l + j)]
    for i, k in product(range(j), repeat=2):
        for a, b in product(range(2), repeat=2):
            dense[i + j * a][k + j * b] = Q(
                bp[i][k] + (-1)**(a + b) * bm[i][k], 2
            )
    for i in range(j, l):
        # 复算实例的固定点与所有交换对解耦。
        assert all(bp[i][k] == bp[k][i] == 0 for k in range(j))
        for k in range(j, l):
            dense[i + j][k + j] = bp[i][k]
    indices = tuple(range(j, 2 * j)) + tuple(range(j)) + tuple(range(2 * j, l + j))
    s = tuple(identity(l + j)[i] for i in indices)
    return tuple(tuple(row) for row in dense), s


def check_examples():
    p_a, m_a = (1, 3, 3, 3), (2, 2, 2)
    p_b, m_b = (1, 7, 7, 7), (2, 4, 8)
    for i in range(1, 101):
        u = Q(i, 100)
        value = sum(u**x for x in p_a) - sum(u**x for x in m_a)
        assert value == u * (Q(1, 4) + 3 * (u - Q(1, 2))**2) > 0
    assert shifted(p_a, m_a, 3, 1) == -1
    assert [shifted(p_b, m_b, 8, k) for k in range(3)] == [1, 0, 0]
    assert Q(6, 7)**3 + Q(4, 7)**3 < 1
    assert all(shifted(p_b, m_b, 8, k) > 0 for k in range(3, 40))
    assert [shifted(p_b[:3], m_b, 8, k) for k in (1, 2)] == [-1, -1]
    for plus, minus in ((p_a, m_a), (p_b, m_b)):
        for zeros in range(8):
            pp = (0,) * zeros + plus + (100, 120, 150)
            mm = (0,) * zeros + minus
            assert sum(pp[:len(mm)]) == 1 + sum(mm)
    # 乙补一个正零后，TU25 可由一张逐项非负的矩阵实现。
    bp = diagonal((8, 7, 1, 1, 1))
    bm = diagonal((6, 4, 0))
    b, s = paired_matrix(bp, bm)
    assert min(flatten(b)) >= 0
    assert multiply(s, b) == multiply(b, s)
    assert multiply(s, s) == identity(8)
    for k in range(9):
        assert trace(multiply(s, power(b, k))) == shifted((0, *p_b), m_b, 8, k)
    print("TU25–28  甲一次 -1，乙未扣前 1 / 0 / 0，扣后一次、二次均为 -1")


def check_dominance():
    # 反向成对的坐标轴测度满足球面收缩，混入另一正交基则可被排除。
    e1, e2 = (1, 0), (0, 1)
    u, v = (Q(3, 5), Q(4, 5)), (-Q(4, 5), Q(3, 5))
    for axes in ((e1, e2), (e1, e2, u, v)):
        points = [tuple(sign * x for x in a) for a in axes for sign in (-1, 1)]
        weight = Q(2, len(points))
        assert scale(multiply(transpose(points), points), weight) == identity(2)
        rows = [weight * sum(abs(dot(x, y)) for y in points) for x in points]
        assert set(rows) == ({1} if len(axes) == 2 else {Q(6, 5)})

    # TU29–31 的非对角算例，两矩阵都严格对角占优且正定。
    ap = ((3, -1, -1), (-1, 4, -1), (-1, -1, 3))
    am = ((4, 1, -1), (1, 4, 0), (-1, 0, 5))
    for a in (ap, am):
        for i in range(3):
            assert a[i][i] > sum(abs(a[i][k]) for k in range(3) if k != i)
    shift = scale(identity(3), trace(am))
    bp = combine(shift, ap, -1)
    bm = combine(shift, am, -1)
    b, s = paired_matrix(bp, bm)
    assert min(flatten(b)) >= 0
    for k in range(9):
        a = power(b, k)
        c_plus = scale(combine(a, multiply(s, a)), Q(1, 2))
        c_minus = scale(combine(a, multiply(s, a), -1), Q(1, 2))
        assert all(x >= abs(y) for x, y in zip(flatten(c_plus), flatten(c_minus)))
        assert trace(multiply(s, a)) == trace(power(bp, k)) - trace(power(bm, k))
        assert trace(multiply(s, a)) >= 0
    print("TU29–31  球面支撑与实置换核逐项支配通过")


def check_controls():
    v1, v3 = (1 / tanh(pi * i / 32) for i in (1, 3))
    for multiplicity in (1, 3):
        affinity = (2 * sqrt(v1 * v3) / (v1 + v3))**(2 * multiplicity)
        assert 0 < affinity < 1
    first, second, third = (Q(7, 5 * j)**3 for j in (1, 2, 3))
    assert first * third / second**2 == Q(64, 27) > 1
    print("物理对照  紧 U(1) 亲和上界与 Maxwell 通量三点因子通过")


def check_two_pairs():
    def equal_diagonal(pair):
        x, y = pair
        mean, off = Q(x + y, 2), Q(x - y, 2)
        return ((mean, off), (off, mean))

    valid = 0
    for p, m in product(combinations_with_replacement(range(7), 2), repeat=2):
        if p[0] > m[0] or sum(p) > sum(m):
            continue
        valid += 1
        build = diagonal if m[1] - m[0] >= p[1] - p[0] else equal_diagonal
        ap, am = build(p), build(m)
        assert all(ap[i][i] <= am[i][i] for i in range(2))
        assert ap[0][1] <= -abs(am[0][1])
        for roots, a in ((p, ap), (m, am)):
            assert trace(a) == sum(roots)
            assert a[0][0] * a[1][1] - a[0][1]**2 == prod(roots)
        full, s = paired_matrix(ap, am)
        assert multiply(s, full) == multiply(full, s)
        assert all(full[i][k] <= 0 for i, k in combinations(range(4), 2))
    print(f"TU29  两份负角色的 {valid} 组小整数构造通过")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("复算需启用 assert，请去掉 -O。")
    check_basis()
    check_charges()
    check_tubes()
    check_filter()
    check_examples()
    check_dominance()
    check_two_pairs()
    check_controls()

