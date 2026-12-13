#!/usr/bin/env python3
"""有限标号复算，使用计数测度，群积分处按群阶归一。"""

from cmath import exp, pi
from fractions import Fraction as Fr
from itertools import product
from math import isclose, prod, sqrt
from random import Random


def close(left, right):
    assert abs(left - right) <= 1e-9 * max(1, abs(left), abs(right)), (left, right)


def fourth(mat):
    """Schatten 四范数的四次幂，先成行 Gram 矩阵。"""
    return sum(abs(sum(a * b.conjugate() for a, b in zip(x, y))) ** 2
               for x in mat for y in mat)


def check_mirrors():
    grid = {(2*x + y, 2*t + z) for x, t, y, z in product(range(2), repeat=4)}
    assert grid == set(product(range(4), repeat=2))
    # (C1) 有符号带核的反射与空段变化
    roots = [Fr(9, 8), Fr(8, 9), Fr(1, 11), Fr(0)]
    K = [[(-2)**i + (-3)**j for j in range(4)] for i in range(4)]

    def pair(gap):
        return sum(K[i][j]**2 * (x*y)**gap
                   for i, x in enumerate(roots) for j, y in enumerate(roots))

    for short in range(1, 5):
        for long in range(short, 10):
            assert pair(long) <= roots[0]**(2*(long-short)) * pair(short)
    for k0 in range(1, 65):
        q = 4
        while q <= 2*(k0+1):
            q *= 2
        for p in range(q):
            if (p * (q//4)) % q:
                assert len({(p*j) % q for j in range(k0+1)}) == k0+1
    print("C1–C3  十六孔位置、反射迹比较、四分之一平移角色均通过")


def check_fourier():
    # 单格方孔的二维 Z/3 环面。直接枚举八条正边，再比四核拼接。
    n = 3
    w = [7, 2, 2]
    roots = [exp(2j*pi*x/n) for x in range(n)]

    def phase(x):
        return roots[x % n]

    twisted = [0]*n
    for edges in product(range(n), repeat=8):
        def key(x, t, direction):
            return edges[4*direction + 2*(x % 2) + t % 2]

        faces = [(key(x, t, 0) + key(x+1, t, 1)
                  - key(x, t+1, 0) - key(x, t, 1)) % n
                 for x, t in product(range(2), repeat=2)]
        for g in range(n):
            twisted[g] += w[(faces[0]+g) % n] * w[faces[1]] * w[faces[2]] * w[faces[3]]
    for char in range(n):
        Q = [[sum(phase(-g*char) * w[(b0+a1-b1-a0+g) % n] for g in range(n))/n
              for b0, b1 in product(range(n), repeat=2)]
             for a0, a1 in product(range(n), repeat=2)]
        projected = sum(phase(-g*char)*twisted[g] for g in range(n))/n
        close(fourth(Q)/n**8, projected/n**8)

    # 多孔投影及取向。外缝平凡项应等于仅插各孔的项。
    data = [3+4j, 1+7j, -2+1j]
    for chars in ((1,), (1, 2), (2, 1, 1, 2)):
        value = 0j
        for gs in product(range(n), repeat=len(chars)):
            charge = sum(c*g for c, g in zip(chars, gs))
            inside = phase(charge)*data[sum(gs) % n]
            value += phase(-charge)*inside
        close(value/n**len(chars), sum(data)/n)
    print("C4、C9–C10  Z/3 真扭面、四份拼接与多孔 Fourier 正交均通过")


def check_crossing():
    rnd = Random(128938)

    def matrix(m, n, pos=False):
        if pos:
            return [[rnd.randrange(1, 7) for _ in range(n)] for _ in range(m)]
        return [[complex(rnd.randint(-4, 4), rnd.randint(-3, 3))
                 for _ in range(n)] for _ in range(m)]

    for case in range(72):
        a, b, i, j, k, l, r, s = [rnd.randint(1, 3) for _ in range(8)]
        Q, B, C = matrix(a, b), matrix(k, b*j), matrix(l, a*i)
        H = matrix(k*r, l*s, True)
        A = [[0j]*(j*s) for _ in range(i*r)]
        A0 = [[0j]*(j*s) for _ in range(i*r)]
        for u, v in product(range(i), range(j)):
            # 标签决定 Hilbert 空间的基向量和符号，按 (C6) 联合依赖中段。
            left = [rnd.randrange(2) for _ in range(r)]
            right = [rnd.randrange(2) for _ in range(s)]
            signs = [rnd.choice([-1, 1]) for _ in range(r+s)]
            for x, y in product(range(r), range(s)):
                value = sum(Q[f][g]*B[c][g*j+v]*C[d][f*i+u]*H[c*r+x][d*s+y]
                            for f, g, c, d in product(range(a), range(b), range(k), range(l)))
                mask = signs[x]*signs[r+y]*(left[x] == right[y])
                A[u*r+x][v*s+y] = mask * value
                A0[u*r+x][v*s+y] = abs(value)
        baseline = fourth(Q)*fourth(B)*fourth(C)
        assert fourth(A) <= baseline*fourth(H)*(1+1e-10)
        # (C8) 实际选 W 为全一矩阵，同步验任意符号的四范数上端。
        price4 = sum(h**4 for row in H for h in row) * (k*r*l*s)
        assert fourth(A0) <= baseline*price4*(1+1e-10)
        if case == 0:
            close(fourth([[5]]), 5**4)
    print("C5–C8  72 组不等边复核的 Hilbert 内积和任意掩码样本均通过")


def check_obstructions():
    for n in (2, 4, 8, 16):
        S = [[(-1)**((r & s).bit_count()) for s in range(n)] for r in range(n)]
        close(fourth(S), n**3)
        actual = sum(x*x/(sqrt(n)*n) for row in S for x in row)
        close(actual, sqrt(n))
        assert actual > 1
    for p in (2, 3, 5, 7):
        points = [(1, x, y) for x, y in product(range(p), repeat=2)]
        points += [(0, 1, y) for y in range(p)] + [(0, 0, 1)]
        n, d = len(points), p+1
        inc = [[int(sum(a*b for a, b in zip(x, line)) % p == 0)
                for line in points] for x in points]
        assert n == p*p+p+1 and all(sum(row) == d for row in inc)
        assert fourth(inc) == n*(d*d+n-1) < n*d**3
    assert isclose(sum(3**(-j)*(j+3) for j in range(64)), 5.25)
    print("角点消去  Walsh 阻碍、四个射影平面和几何尾和均通过")



def check_gram_and_tiling():
    rng = Random(787)
    K = range(2)
    pairs = list(product(K, repeat=2))

    def mat(rows, columns):
        return [[rng.randint(1, 5) for _ in range(columns)] for _ in range(rows)]

    for _ in range(20):
        X, Y, Z, W = [mat(2, 2) for _ in range(4)]
        H = [[X[k0][l0]*Y[k1][s1]*Z[r1][l1]*W[r0][s0]
              for (l0, l1), (s0, s1) in product(pairs, repeat=2)]
             for (k0, k1), (r0, r1) in product(pairs, repeat=2)]
        close(fourth(H), fourth(X)*fourth(Y)*fourth(Z)*fourth(W))
        B = mat(4, 3)
        lifted = [[sum(B[2*k0+k1][j]*Y[k1][s1] for k1 in K)
                   for j, s1 in product(range(3), K)] for k0 in K]
        assert fourth(lifted) <= fourth(B)*fourth(Y)
        M, N = mat(4, 3), mat(4, 2)
        T = [[sum(M[2*a+c][i]*N[2*c+b][j] for c in K)
              for i, j in product(range(3), K)] for a, b in pairs]
        assert fourth(T) <= fourth(M)*fourth(N)
        U = mat(4, 4)
        features = [[rng.randrange(3) for _ in range(4)] for _ in range(4)]
        vector_U = [[U[x][p] * (features[x][p] == d)
                     for p, d in product(range(4), range(3))] for x in range(4)]
        assert fourth(vector_U) <= fourth(U)
    # 每个格点四份，孔、纵带、整帽在无圈版本分别支付 1/4、1/4、1/2。
    cells = [("gap", "side", "hole", "side")[i % 4] for i in range(16)]
    n = len(cells)
    assert sum(x == y == "hole" for x in cells for y in cells) == 16
    assert sum(x == y == "side" for x in cells for y in cells) == 64
    corner_count = [[0]*n for _ in range(n)]
    for x, t, i, j in product(range(n), range(n), K, K):
        corner_count[(x+i) % n][(t+j) % n] += 1
    assert all(c == 4 for row in corner_count for c in row)
    assert 2*Fr(1, 4) + Fr(1, 2) == 1
    print("C8a–C10  四角乘积、并块 Gram、向量核和完整网格均通过")


def check_trial_decomposition():
    rng = Random(2026)
    for m in (1, 2, 4, 7):
        values = [Fr(rng.randint(-7, 7), 7) for _ in range(m)]
        approx = [Fr(rng.randint(-13, 13), 5) for _ in range(m)]
        remainders = [b-g for b, g in zip(values, approx)]
        expected = prod(values)
        first_success = sum(prod(remainders[:j])*approx[j]*prod(values[j+1:])
                            for j in range(m))
        assert first_success + prod(remainders) == expected
    # 标号链的精确条件拼接，允许同一区间的两个相邻读数共享变量。
    T = [[Fr(3, 4), Fr(1, 4)], [Fr(1, 4), Fr(3, 4)]]
    values = list(product(range(2), repeat=5))
    def gap(x, y, z):
        return (-1)**(x+y+z) * Fr(2+x+2*z, 5)
    direct = sum(Fr(1, 2)*prod(T[x[j]][x[j+1]] for j in range(4)) *
                 prod(gap(*x[j:j+3]) for j in range(3)) for x in values)
    mass = {(x, y): Fr(1, 2)*T[x][y] for x, y in product(range(2), repeat=2)}
    for _ in range(3):
        mass = {(y, z): sum(mass[x, y]*T[y][z]*gap(x, y, z) for x in range(2))
                for y, z in product(range(2), repeat=2)}
    assert sum(mass.values()) == direct
    # 参考为均匀概率的已知 Walsh 奇异展开，截掉小项。
    n = 4
    h = [[(-1)**((r & j).bit_count()) for j in range(n)] for r in range(n)]
    coeff = [Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16)]
    tau = Fr(1, 5)
    R = [[sum(h[x][j]*h[y][j]*s for j, s in enumerate(coeff) if s <= tau)
          for y in range(n)] for x in range(n)]
    for j, s in enumerate(coeff):
        for x in range(n):
            actual = sum(R[x][y]*h[y][j] for y in range(n))/n
            assert actual == (s*h[x][j] if s <= tau else 0)
    assert all(sum(x*x for x in row)/n <= 1 for row in R)
    # 检验被扭切片的密度支配。
    for y in range(2):
        for x in range(2):
            assert T[x][y]**2 <= T[x][x]*T[y][y]
    # (C20) 的参考密度直接复算，底层用计数测度。
    weights = [0.1, 0.4, 0.5]
    laws = [[0.2, 0.5, 0.3], [0.7, 0.2, 0.1], [0.05, 0.1, 0.85]]
    for exponent in (4, 8, 16):
        H = [sum(w * mu[i]**exponent for w, mu in zip(weights, laws))**(1/exponent)
             for i in range(3)]
        C = sum(H)
        nu = [x/C for x in H]
        moment = sum(w*sum(r*(x/r)**exponent for x, r in zip(mu, nu))
                     for w, mu in zip(weights, laws))
        close(moment, C**exponent)
    print("C12–C20  多切口展开、平稳路径衔接、截断行界与单片条件矩均通过")


def check_finite_chain():
    # 故意使用不保持常数的正核，检验 (C21)–(C22) 的边界权和截面归一化。
    T = [[4.0, 1.0, 0.5], [1.0, 3.0, 1.0], [0.5, 1.0, 4.0]]
    states = range(3)

    def dot(left, right):
        return sum(x*y for x, y in zip(left, right))

    def mv(matrix, vector):
        return [dot(row, vector) for row in matrix]

    def advance(vector, steps):
        for _ in range(steps):
            vector = mv(T, vector)
        return vector

    def power(steps):
        return [advance([float(i == j) for j in states], steps) for i in states]

    half = power(2)
    blank = power(4)
    v = [sqrt(blank[x][x]) for x in states]
    h = [[z/v[x] for z in half[x]] for x in states]
    for x, y in product(states, repeat=2):
        close(dot(h[x], h[x]), 1)
        close(v[x]*dot(h[x], h[y])*v[y], blank[x][y])
    open_paths = {}
    for path in product(states, repeat=6):
        weight = v[path[0]]*v[path[-1]]*prod(T[x][y] for x, y in zip(path, path[1:]))
        open_paths[path] = weight
    total = sum(amp*dot(h[path[0]], h[path[-1]]) for path, amp in open_paths.items())
    close(total, sum(power(9)[x][x] for x in states))
    for x in states:
        conditioning = sum(w for path, w in open_paths.items() if path[2] == x)
        for i, j in product(states, repeat=2):
            empirical = sum(w for path, w in open_paths.items()
                            if path[2:5] == (x, i, j))/conditioning
            formula = T[x][i]*T[i][j]*advance(v, 1)[j]/advance(v, 3)[x]
            close(empirical, formula)
    print("C21–C22  有限带实内积、圆迹重组与开链单侧条件律均通过")


if __name__ == "__main__":
    check_mirrors()
    check_fourier()
    check_crossing()
    check_gram_and_tiling()
    check_trial_decomposition()
    check_finite_chain()
    check_obstructions()

