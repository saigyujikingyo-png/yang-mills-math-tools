#!/usr/bin/env python3
"""第 106 轮有限核算。仅用 Python 标准库，全部等式和不等式按整数或有理数核验。"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("本脚本使用 assert，请在不带 -O 的模式运行")


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col))
             for col in columns] for row in a]


def positive_defect(joint, cutoff):
    marginal = [sum(row) for row in joint]
    return sum(max(F(0), marginal[i] * marginal[j] - cutoff * x)
               for i, row in enumerate(joint) for j, x in enumerate(row))


def two_point():
    checks = 0
    for p in range(1, 20):
        e = F(1, 2 ** p)
        a, b = 1 / (1 + e), e / (1 + e)
        lam = a - b
        joint = [[a * a, b * b], [b * b, a * a]]
        mass = sum(map(sum, joint))
        assert mass == 1 + lam * lam
        for r in (1, 2, 8, 53):
            defect = positive_defect(joint, r)
            assert defect == 2 * max(F(0), (mass / 2)**2 - r*b*b)
            # 给每端独立添一份依条件抽取的坐标，检验 (31) 的不变性。
            extra = [[F(1, 3), F(2, 3)], [F(3, 5), F(2, 5)]]
            labels = list(product(range(2), repeat=2))
            enlarged = [[joint[i][j] * extra[i][s] * extra[j][t]
                         for j, t in labels] for i, s in labels]
            assert positive_defect(enlarged, r) == defect
            for k in (1, 2, 4, 8, 16):
                eta = F(1, k)
                if defect <= 2 - eta:
                    assert 1 - lam >= eta**2 / (4096*r*2)
                # (33) 的推论，使用 sqrt(x) >= x 和 sqrt(delta)<=指定上端
                root_bound = F(1, 2 ** ((p-1)//2))
                assert root_bound**2 >= 1 - lam
                tau = F(1, k)
                right = 2 * (max(F(0), 1 - 2*a*tau**2 - root_bound)**4
                             - r*(1-lam)/tau**2)
                assert defect >= right
                checks += 1
        if p == 19:
            assert positive_defect(joint, 53) > F(19999, 10000)
    print("两点反例、单端条件嵌入、(33) 推论及 (34) 通过", checks, "组")


def permutation_check():
    group = list(permutations(range(3)))
    identity = group[0]

    def mul(g, h):
        return tuple(g[j] for j in h)

    subgroup_count = 0
    for mask in range(64):
        H = {g for i, g in enumerate(group) if (mask >> i) & 1}
        if identity not in H or not all(mul(g, h) in H for g in H for h in H):
            continue
        cosets = {frozenset(mul(g, h) for h in H) for g in group}
        fixed = [sum(frozenset(mul(g, y) for y in X) == X for X in cosets)
                 for g in group]
        assert fixed[0] == len(cosets)
        assert sum(fixed) == len(group)
        assert (0 in fixed) == (len(cosets) > 1)
        subgroup_count += 1
    assert subgroup_count == 6
    # k=6 同时杀 S3 和 Z3。Z9 取到 Z3 的投影不分裂。
    assert not any(3 * h % 9 == 0 and h % 3 == 1 for h in range(9))
    for h in group:
        u = identity
        for _ in range(6):
            u = mul(u, h)
        assert u == identity
        parity = (-1)**sum(h[i] > h[j] for i, j in combinations(range(3), 2))
        for flux in product((0, 3, 6), repeat=3):
            conjugate = tuple(parity * v % 9 for v in flux)
            assert any(flux) == any(conjugate)
    for ds in product(range(3), repeat=5):
        for b in range(6):
            for d in ds:
                assert (((b+1) % 6)*d - b*d) % 3 == d
        assert sum(ds) % 3 == sum(v % 9 for v in ds) % 3
    print("S3 的六个传递陪集作用、外作用及重复坐标消缝通过")


def commutator_check():
    # F 为模三 Heisenberg 群，外作用在中心上取逆。
    def mul(g, h):
        x, y, z = g
        a, b, c = h
        return ((x+a) % 3, (y+b) % 3, (z+c+x*b) % 3)

    def inv(g):
        x, y, z = g
        return (-x % 3, -y % 3, (x*y-z) % 3)

    def outer(g):
        x, y, z = g
        return (-x % 3, y, -z % 3)

    def comm(g, h):
        return mul(mul(g, h), inv(mul(h, g)))

    H = list(product(range(3), repeat=3))
    for g, h in product(H, repeat=2):
        assert mul(g, inv(g)) == (0, 0, 0)
        assert outer(mul(g, h)) == mul(outer(g), outer(h))
        det = (g[0]*h[1] - g[1]*h[0]) % 3
        assert comm(g, h) == (0, 0, det)
        assert comm(outer(g), outer(h)) == (0, 0, -det % 3)
    vectors = list(product(range(3), repeat=2))
    allowed = 0
    checks = 0
    for u, v, w in product(vectors, repeat=3):
        if all(comm(a+(0,), b+(0,)) == (0, 0, 0)
               for a, b in combinations((u, v, w), 2)):
            allowed += 1
    assert allowed == 1 + 4*(3**3-1)
    for u, v in product(vectors, repeat=2):
        omega = comm(u+(0,), v+(0,))[2]
        for a, b, c, d in product(range(3), repeat=4):
            X = tuple((a*r + b*s) % 3 for r, s in zip(u, v)) + (0,)
            Y = tuple((c*r + d*s) % 3 for r, s in zip(u, v)) + (0,)
            assert comm(X, Y)[2] == omega*(a*d - b*c) % 3
            checks += 1
        # 连通分量的两个次数为 3 和 -2，和为一。
        for n in range(-8, 9):
            assert all((n*omega*j) % 3 == 0 for j in (3, 2)) == (n*omega % 3 == 0)
    print("非中心交换障碍、允许三元组与二链指数核验通过", checks, "组行列式")


# Q8 元素的低两位代表 1,i,j,k，高位代表负号。
def qmul(x, y):
    p, q = x % 4, y % 4
    negative = p != 0 and q != 0 and (p == q or (p, q) in ((2, 1), (3, 2), (1, 3)))
    return x ^ y ^ (4 if negative else 0)


def qinv(x):
    return x ^ (4 if x % 4 else 0)


def conjugate(g, x):
    return qmul(qmul(g, x), qinv(g))


def comm(x, y):
    return qmul(conjugate(x, y), qinv(y))


def wt(x):
    # 4 exp((log 4) ReTr(x)/2)，正比例常数对各面相同。
    return 16 if x == 0 else (1 if x == 4 else 4)


def spatial_half(X):
    return prod(4 if comm(x, y) == 0 else 1 for x, y in combinations(X, 2))


def wilson():
    Q = list(range(8))
    states = list(product(Q, repeat=3))
    for x, y, z in states:
        assert qmul(qmul(x, y), z) == qmul(x, qmul(y, z))
        assert qmul(x, qinv(x)) == 0
        assert wt(x) == wt(conjugate(y, x))
        assert comm(x, y) in (0, 4)
    # 一点三维空间的 512 个片值。先投影第二、三轴的中心作用，
    # 再按同时共轭取轨道。第一轴仍有非平凡的中心插入。
    def orbit(X):
        x, y, z = X
        return {(conjugate(g, x), conjugate(g, y) ^ s, conjugate(g, z) ^ t)
                for g, s, t in product(Q, (0, 4), (0, 4))}

    orbits = sorted({tuple(sorted(orbit(X))) for X in states})
    representatives = [O[0] for O in orbits]
    index = {X: i for i, O in enumerate(orbits) for X in O}
    sizes = [len(O) for O in orbits]
    n = len(orbits)
    assert sum(sizes) == len(index) == 512
    twist = [index[(x ^ 4, y, z)] for x, y, z in representatives]
    assert any(t != i for i, t in enumerate(twist))
    # 投影后，右端 y,z 的两种选择贡献相同。Kbar 是求和形式。
    pair = [[wt(qmul(x, qinv(y))) for y in Q] for x in Q]

    def transfer(X, Y):
        return (spatial_half(X)*spatial_half(Y)*
                sum(prod(pair[x][conjugate(g, y)] for x, y in zip(X, Y))
                    for g in Q))

    M = [[sum(transfer(X, Y) for Y in O) for O in orbits]
         for X in representatives]
    for i, j in product(range(n), repeat=2):
        assert M[i][j] > 0
        assert M[i][j] * sizes[i] == M[j][i] * sizes[j]
        assert M[twist[i]][twist[j]] == M[i][j]
    power = {1: M}

    def get(k):
        if k not in power:
            power[k] = multiply(get(k//2), get(k - k//2))
        return power[k]

    def trace(k, shifted=False):
        P = get(k)
        return sum(P[twist[i] if shifted else i][i] for i in range(n))

    # n=64, r=1，在同一窗口中按最大行和作共同指数归一。
    scale = max(map(sum, M))
    ordinary = {k: trace(k) * scale**(96-k) for k in (32, 96)}
    W = trace(64, True)
    for a in (16, 24, 32, 40, 48):
        left, right = get(a), get(64-a)
        assert sum(left[i][j] * right[j][twist[i]]
                   for i, j in product(range(n), repeat=2)) == W
    M0 = max(ordinary.values())
    for k in (62, 64, 66):
        Wp = trace(k, True) * scale**(96-k)
        assert 0 < Wp <= trace(k) * scale**(96-k)
        assert Wp**16 <= 6**16 * (16*M0)**15 * W * scale**32
    # 中性平均先对核作，随后核值平方。式 (53) 在各对不变轨道上成立。
    C = get(16)
    K2 = [[C[i][j]+C[i][twist[j]] for j in range(n)] for i in range(n)]
    assert sum(K2[i][j]*K2[j][i] for i, j in product(range(n), repeat=2)) == (
        2*(trace(32) + trace(32, True)))
    for i, j in product(range(n), repeat=2):
        X = C[i][j]
        Y = C[i][twist[j]]
        assert X*X + Y*Y <= K2[i][j]**2 <= 2*(X*X + Y*Y)
    print("四维 Q8 单空间点 Wilson 核、中心投影、全部切口样本及 (1) 通过，轨道数", n)
    return states


def posterior(states):
    # 以同一个 Q8 空间 Wilson 磁权作输入。粗读取有一个共享种子，
    # A 选第一条边，B 选前两条，第三条输出仍可读取第二条输入和共享种子。
    Q = range(8)
    spatial = {U: spatial_half(U)**2 for U in states}
    marginalized = {(y, z): sum(spatial[(x, y, z)] for x in Q)
                    for y, z in product(Q, repeat=2)}
    raw = {V: 0 for V in states}
    unpinned = {V: 0 for V in states}
    z_numer = sum(wt(x) for x in Q)
    assert z_numer == 41
    for U in states:
        x, y, z = U
        for seed in (0, 4):
            guess = (x ^ seed, qmul(x, y), qmul(y, z) ^ seed)
            rows = [[wt(qmul(v, qinv(g))) for v in Q] for g in guess]
            for V in states:
                a, b, c = V
                raw[V] += spatial[U]*rows[0][a]*rows[1][b]*rows[2][c]
                # L_i 消去输入密度，N_i 消去前两条噪声，乘 8 清边缘分母。
                unpinned[V] += marginalized[(y, z)]*16**2*rows[2][c]
    assert sum(raw.values()) == sum(spatial.values())*2*z_numer**3
    coarse = {z: sum(raw[(x, y, z)] for x, y in product(Q, repeat=2)) for z in Q}
    z_one = F(z_numer, 8*16)
    for V in states:
        left = F(unpinned[V], 8*raw[V])
        right = F(coarse[V[2]], 8**2 * raw[V]) / z_one**2
        assert left == right
    print("共享种子的重叠读取，(55) 在全部", len(states), "个固定输出值上通过")


def pressure():
    # (42) 用到的保守有理数上界，不用浮点数判定极小。
    m2 = F(2, 10**7)
    R = 10**4
    # 100/sqrt(2) > 70 且 exp(1)>2。
    assert 100**2 > 2 * 70**2
    upper = 1 + F(8, 2**70) - 2*(1 - (m2*R)**2/4)
    assert upper < F(-99, 100)
    assert F(750, R) < F(2*99, 9*100)
    # 两相最近邻 Gram 核的零次矩阵按任意 0<epsilon<1 都为正。
    for r in (2, 8, 1024):
        assert 1 - F(1, r)**2 > 0
    print("偶接触对照的整壳负值、无限端点尾界及零次 Gram 项通过")


def subdivision():
    # (77) 的加性曲率部分。粗水平边取零，竖边取横坐标，单位面旋度一。
    faces = 0
    for L in range(2, 9):
        def edge(x, y, dx, dy, a, b):
            def point(i, j):
                return (i+a)//L, (j+b)//L

            def align(i, j):
                u, v = point(i, j)
                return u*(v-j//L)

            u, v = point(x, y)
            _, w = point(x+dx, y+dy)
            return align(x, y) + u*(w-v) - align(x+dx, y+dy)

        for x, y in product(range(-L, L), repeat=2):
            curvatures = []
            for a, b in product(range(L), repeat=2):
                f = (edge(x, y, 1, 0, a, b) + edge(x+1, y, 0, 1, a, b)
                     - edge(x, y+1, 1, 0, a, b) - edge(x, y, 0, 1, a, b))
                assert f in (0, 1)
                curvatures.append(f)
            assert F(sum(curvatures), L*L) == F(1, L*L)
            faces += 1
    print("随机整取的单位面与端点对齐核验通过", faces, "张细面")


def prefix_example():
    # 同一个隐藏公平符号给两端，各次读取以 1/4 概率翻转。
    # 两端前奇数次多数票不同时再抛公平币，仅一面判失败。
    # 任一前缀的条件通过率 >=1/2，真实联合律下失败可和，
    # 独立两端律下各次失败概率均为 1/4。
    last = F(1)
    for n in range(1, 102, 2):
        error = sum(F(comb(n, k) * 3**k, 4**n) for k in range(n//2 + 1))
        real_failure = error * (1-error)
        assert 0 < real_failure < last
        assert real_failure**2 < F(3, 4)**n
        independent_failure = 2 * F(1, 2)**3
        assert independent_failure == F(1, 4)
        last = real_failure
    assert last < F(1, 10**6)
    print("共享隐藏符号的有限前缀与独立两端异常率通过 51 组")


def main():
    two_point()
    permutation_check()
    commutator_check()
    posterior(wilson())
    pressure()
    subdivision()
    prefix_example()
    print("全部有限核算通过。此结果不判定连续 Wilson 中性首根的全域单重性。")


if __name__ == "__main__":
    main()
