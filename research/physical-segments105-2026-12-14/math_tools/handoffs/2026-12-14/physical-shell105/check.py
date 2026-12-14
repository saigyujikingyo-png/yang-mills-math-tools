"""从项目根以 python3 -B 运行。标准库、无网络、无文件写入。"""

from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import re


# 有限代数对照 G = D_10 × S_3，N = C_5 充当正规子群。
# 这里只检查有限换元。N 不是这个有限群的拓扑单位分支。
perms = list(permutations(range(3)))
elements = list(product(range(5), range(2), range(6)))
one = (0, 0, 0)
P = [g for g in elements if g[0] == 0]
F = [g for g in elements if g[1] == 0]
N = [g for g in F if g[2] == 0]


def mul_pair(g, h):
    a, s, p = g
    b, t, q = h
    r = tuple(perms[p][x] for x in perms[q])
    return ((a + (-1) ** s * b) % 5, s ^ t, perms.index(r))


table = {(g, h): mul_pair(g, h) for g in elements for h in elements}
inv = {g: next(h for h in elements if table[g, h] == one) for g in elements}


def mul(*args):
    out = one
    for g in args:
        out = table[out, g]
    return out


def conjugate(s, g):
    return mul(s, g, inv[s])


def pi(g):
    return (0, g[1], g[2])


def act(s, f):
    return tuple(conjugate(s, g) for g in f)


def orbit(f):
    return {act(s, f) for s in P}


def orbit_checks():
    assert F == [g for g in elements if all(conjugate(g, x) == x for x in N)]
    triples = {f for f in product(F, repeat=3)
               if all(table[g, h] == table[h, g] for g in f for h in f)}
    reps = {min(orbit(f)) for f in triples}
    images = {min(orbit(tuple(map(pi, f)))) for f in reps}
    assert (len(triples), len(reps), len(images)) == (6000, 1323, 21)
    sign_count = 0
    for f in reps:
        stabilizer = {s for s in P if act(s, f) == f}
        sign_count += all(g[1] == 0 for g in stabilizer)
        for a in P:
            # 对照 (B5)、(W5) 的根值与投影后计数，不假定 P 交换。
            via_orbit = sum(act(a, g) == g for g in orbit(f))
            via_frames = sum(conjugate(s, a) in stabilizer for s in P)
            assert via_frames == via_orbit * len(stabilizer)
    assert sign_count == 1302
    print("有序交换三元组 6000，全轨道 1323，分支像 21，符号表示倍数 1302")


def seam_checks():
    # 一张空间轴 × 时间的周期格，细格 18²，粗格 6²，含混合环。
    # 有缺陷的局部盒跨空间缝。其左侧势为一，右侧势为 f。
    f = (1, 0, 1)
    a = (0, 0, 1)
    assert mul(f, a) == mul(a, f)
    labels, shifts, exceptional = {}, {}, set()
    loops = []

    def place(v, w, g, z=one, bad=False):
        labels[v, w] = g
        shifts[v, w] = z
        if bad:
            exceptional.add((v, w))

    for n in [6, 18]:
        for x, t in product(range(n), repeat=2):
            v = (n, x, t)
            vx, vt = (n, (x + 1) % n, t), (n, x, (t + 1) % n)
            z = f if x + 1 == n else one
            w = a if t + 1 == n else one
            bad = v in [(18, 0, 6), (18, 17, 6)]
            place(v, vx, mul(N[(x + 2*t) % 5], z), z)
            place(v, vt, (2, 1, 2) if bad else mul(N[(2*x + t) % 5], w), bad=bad)
            loops.append([v, vx, (n, vx[1], vt[2]), vt, v])
    for x, t in product(range(6), repeat=2):
        v = (6, x, t)
        root = (18, 3*x, 3*t)
        bad = v == (6, 0, 2)
        place(root, v, (3, 1, 2) if bad else N[(x+t) % 5], bad=bad)
        for dx, dt in [(1, 0), (0, 1)]:
            loop = [root, v, (6, (x+dx) % 6, (t+dt) % 6)]
            loop += [(18, (3*x+j*dx) % 18, (3*t+j*dt) % 18)
                     for j in range(3, -1, -1)]
            loops.append(loop)

    def potential(v):
        return f if v[1] == 0 else one

    def transport(field, loop):
        value = one
        for v, w in zip(loop, loop[1:]):
            edge = field[v, w] if (v, w) in field else inv[field[w, v]]
            value = table[value, edge]
        return value

    def class_of(g):
        return min(conjugate(s, g) for s in elements)

    naive = {e: mul(g, inv[shifts[e]]) for e, g in labels.items()}
    patched = dict(naive)
    for e in exceptional:
        v, w = e
        patched[e] = mul(potential(v), labels[e], inv[potential(w)])
        assert mul(inv[potential(v)], patched[e], potential(w)) == labels[e]
    wrong = defects = 0
    for loop in loops:
        base = transport(labels, loop)
        after = transport(patched, loop)
        defects += pi(base) != one
        assert class_of(base) == class_of(after)
        assert (pi(base) == one) == (pi(after) == one)
        wrong += class_of(base) != class_of(transport(naive, loop))
    assert wrong > 0 and defects > 0
    print(f"水平和混合环 {len(loops)}，缺陷 {defects}，无条件右删改错 {wrong} 个共轭类")


def frame_checks():
    halves = [(P[3], P[6]), (P[10], P[2]), (P[7], P[11]), (P[4], P[3])]
    transport = mul(*(g for pair in halves for g in pair))
    shifted = [mul(halves[j][1], halves[(j+1) % len(halves)][0])
               for j in range(len(halves))]
    # 改根只改共轭类，单段交换次序一般会改变答案。
    rooted = mul(*shifted)
    assert rooted == conjugate(inv[halves[0][0]], transport)
    assert any(mul(x, y) != mul(y, x) for x, y in halves)
    for b in P:
        fixed = 0
        for s in P:
            current = s
            stamps = []
            for left, right in halves:
                stamps.append(mul(current, left))
                current = mul(current, left, right)
            if current == mul(b, s):
                fixed += 1
                stamps.append(mul(b, stamps[0]))
                assert [mul(inv[x], y) for x, y in zip(stamps, stamps[1:])] == shifted
        assert fixed == sum(conjugate(inv[s], b) == rooted for s in P)
    print("四段有根运输与十二种群缝计数一致")


def polynomial_checks():
    # (W2) 之后的幂矩滤波，失去一个近重根必须留下可测的误差。
    q = 64
    eps = Fraction(1, 2**100)
    x = [Fraction(1), Fraction(3, 4), Fraction(3, 4) + eps, Fraction(1, 32)]
    y = [1-eps, x[1]-eps, x[1]+2*eps, Fraction(1, 31)]
    coeff = [x[0]*y[0], -x[0]-y[0], Fraction(1)]
    assert sum(map(abs, coeff)) <= 4

    def power_sum(roots):
        return sum(c * sum(z**(q+i) for z in roots) for i, c in enumerate(coeff))

    def polynomial(z):
        return z**q * (z-x[0]) * (z-y[0])

    for col in [x, y]:
        assert sum(map(polynomial, col)) == power_sum(col)
    unit = polynomial(x[1])
    assert abs(power_sum(x)-power_sum(y)) < unit / 2**60
    assert abs(power_sum(x)-power_sum(y[:2]+y[3:])) > unit / 2
    print("有理数幂矩滤波通过，少一个近重根的偏差大于半份")


def path_checks():
    # (P3) 到 (P5) 的两端权。对称 Q 的两个对角平方根刻意取成不同。
    h = [Fraction(4, 5), Fraction(12, 13)]
    Q = [[h[0]**2, Fraction(3, 13)], [Fraction(3, 13), h[1]**2]]
    assert (1-Q[0][0]) * (1-Q[1][1]) == Q[0][1]**2
    paths = list(product(range(2), repeat=3))
    mu = [h[x] * Q[x][y] * h[y]/2 for x, y, seed in paths]
    dim = range(len(paths))

    def passes(w, v):
        return (w, v) != ((1, 0, 1), (0, 1, 0))

    def shift(w, v):
        x, y, seed = w
        i, j, coin = v
        return int(y == i) * Q[i][j] * h[j] / (2 * h[y])

    def square(matrix):
        return [[sum(matrix[i][k]*matrix[k][j] for k in dim)
                 for j in dim] for i in dim]

    T = [[shift(w, v) for v in paths] for w in paths]
    G = [[shift(w, v)*passes(w, v) for v in paths] for w in paths]
    assert any(mu[i]*G[i][j] != mu[j]*G[j][i] for i in dim for j in dim)
    X, Y = square(T), square(G)
    assert all(0 <= Y[i][j] <= X[i][j] <= mu[j] for i in dim for j in dim)
    hs = sum((X[i][j]-Y[i][j])**2 * mu[i]/mu[j] for i in dim for j in dim)
    l1 = sum((X[i][j]-Y[i][j]) * mu[i] for i in dim for j in dim)
    assert 0 < hs <= l1
    traces = [sum(row[i] for i, row in enumerate(square(m))) for m in (X, Y)]
    sums = [Fraction(), Fraction()]
    for x in product(range(2), repeat=4):
        for seeds in product(range(2), repeat=4):
            loop = [(x[i], x[(i+1) % 4], seeds[i]) for i in range(4)]
            weight = Fraction(1)
            for v, w, seed in loop:
                weight *= Q[v][w] / 2
            sums[0] += weight
            if all(passes(loop[i], loop[(i+1) % 4]) for i in range(4)):
                sums[1] += weight
    assert sums == traces
    assert hs**2 <= 4 * sum(t*t for t in h)**2 * (sums[0]-sums[1])
    print("非对称路径核的两端权、四步闭合、平方差界均以有理数核对")


def quaternion_checks():
    # Q8 编为 (中心符号，1/i/j/k)。基指标异或给出分支像。
    units = list(product(range(2), range(4)))

    def prod(a, b):
        s, i = a
        t, j = b
        negative = i == j != 0 or (i, j) in [(2, 1), (3, 2), (1, 3)]
        return s ^ t ^ negative, i ^ j

    def inv_q(a):
        return a[0] ^ (a[1] != 0), a[1]

    def rep(f):
        return min(tuple(prod(prod(a, b), inv_q(a)) for b in f) for a in units)

    labels = {rep(f) for f in product(units, repeat=3)
              if all(prod(a, b) == prod(b, a) for a in f for b in f)}
    images = {tuple(b[1] for b in f) for f in labels}
    assert (len(labels), len(images)) == (92, 22)
    group = list(product(range(2), repeat=3))
    counts = []
    for z in group:
        counts.append(sum(rep(tuple((x ^ w, i) for (x, i), w in zip(f, z))) == f
                          for f in labels))
    for char in group:
        signs = [(-1)**sum(x*y for x, y in zip(char, z)) for z in group]
        total = sum(s*t for s, t in zip(signs, counts))
        zeros = sum(signs)*len(images)
        assert (total, zeros) == ((176, 176) if not any(char) else (80, 0))
    print("Q8 同时共轭商的真实中心置换重数为 22 + 7 × 10")


def links_and_geometry():
    # (B3) 后每层的半径账，不把有限测试当作稀疏性证明。
    count, radius, ratio = 3, 8, 32
    assert count + radius < 14
    assert 14 - ratio < -15
    assert count + radius + ratio < 160 < 1000
    assert 3*4 < 20 and 2+3*4 < 160
    references = set()
    for page in Path(__file__).resolve().parent.glob("*.md"):
        for dest in re.findall(r"\]\(([^)]+)\)", page.read_text(encoding="utf-8")):
            path = dest.split("#", 1)[0]
            assert "://" not in path and not path.startswith("/")
            assert (page.parent / path).is_file(), (page, path)
            references.add(path)
    print(f"尺度指数与 {len(references)} 个不同相对引用路径通过")


if __name__ == "__main__":
    orbit_checks()
    seam_checks()
    frame_checks()
    polynomial_checks()
    path_checks()
    quaternion_checks()
    links_and_geometry()
