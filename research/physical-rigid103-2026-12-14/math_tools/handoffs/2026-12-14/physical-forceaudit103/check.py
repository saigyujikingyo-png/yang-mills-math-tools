"""独立有限复算。仅用标准库，所有等式以有理数或自由群字检查。"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations


def ensure(condition, evidence):
    if not condition:
        raise AssertionError(evidence)


def exponents():
    # h=R^(4/5), epsilon<=C h^(-15/8), T_r 的四矩权取 1/10。
    h, eps, theta = Q(4, 5), Q(15, 8), Q(1, 10)
    ensure(h * eps == Q(3, 2), "h")
    ensure((1 - theta) / 2 + theta / 4 + Q(1, 40) == Q(1, 2), "Hölder")
    shell = max(-Q(7, 10), -Q(1, 5), Q(8, 5) - eps)
    slope = (1 - theta) * shell + theta
    ensure(slope == -Q(2, 25), slope)
    # 末项还带 log(2h)，严格幂余量可吸收它。
    ensure(1 - eps < shell, shell)
    smooth2 = max(-2, -eps - 1, -eps - Q(1, 2), 1 - 2 * eps)
    ensure(Q(1, 2) - 2 * eps < smooth2, "平滑项对数")
    smooth = (1 - theta) * smooth2 + theta * max(-2, 1 - eps)
    ensure(h * smooth == -Q(151, 100), smooth)
    ensure(max(1 + h / 2, 3 + h * smooth) < Q(3, 2), "第一类")
    print("逐壳幂", slope, "平滑尾按 R 的幂", h * smooth)


def cyclic():
    # T 为循环平移。精确检查 (I-zT)(I-zT*) 乘下界之差后的恒等式。
    tests = 0
    for n in range(2, 30):
        for z in [Q(0), Q(1, 3), Q(1, 2), Q(7, 8), Q(999, 1000), Q(1)]:
            row = [2 * (1 + z ** (n - 1)) / (1 + z)]
            row += [z ** (k - 1) + z ** (n - 1 - k) for k in range(1, n)]
            factor = (1 - z * z) * (1 - z ** n) / (1 + z) ** 2
            for k in range(n):
                left = (1 + z * z) * row[k] - z * (row[k - 1] + row[(k + 1) % n])
                right = factor * (2 * (k == 0) + (k == 1) + (k == n - 1))
                ensure(left == right, (n, z, k))
            if z == 1:
                ensure(set(row) == {2}, "重根")
            if n % 2 == 0:
                ensure(sum((-1) ** k * r for k, r in enumerate(row)) == 0, "偶圈最小值")
            tests += 1
    print("循环矩阵精确恒等式", tests, "组，含零根与重根")


def shift(x, i):
    return tuple(u + (j == i) for j, u in enumerate(x))


def inverse(word):
    return [(edge, -sign) for edge, sign in reversed(word)]


def reduced(word):
    stack = []
    for edge, sign in word:
        if stack and stack[-1] == (edge, -sign):
            stack.pop()
        else:
            stack.append((edge, sign))
    return stack


def path(axes, x=(0, 0, 0)):
    word = []
    for i in axes:
        word.append(((x, i), 1))
        x = shift(x, i)
    return word


def face(i, j, x):
    return path([i, j], x) + inverse(path([j, i], x))


def words():
    # 三胞的六次相邻交换，符号取 -d 的标准取向。
    cycle = [(0, 1, 2), (1, 0, 2), (1, 2, 0), (2, 1, 0),
             (2, 0, 1), (0, 2, 1), (0, 1, 2)]
    total, signs = [], []
    for a, b in zip(cycle, cycle[1:]):
        n = next(i for i in range(3) if a[i] != b[i])
        i, j = a[n:n+2]
        x = tuple(int(k in a[:n]) for k in range(3))
        pre = path(a[:n])
        loop = pre + face(i, j, x) + inverse(pre)
        ensure(reduced(loop) == reduced(path(a) + inverse(path(b))), (a, b))
        signs.append((min(i, j), max(i, j), sum(x), 1 if i < j else -1))
        total += loop
    ensure(not reduced(total), "Bianchi")
    expected = [(0, 1, 0, 1), (0, 2, 1, 1), (1, 2, 0, 1),
                (0, 1, 1, -1), (0, 2, 0, -1), (1, 2, 1, -1)]
    ensure(signs == expected, signs)
    # (40) 中的每个前缀均由有界条直段组成。
    max_runs = 0
    for a, b in product(range(1, 10), repeat=2):
        total = []
        for t, k in product(reversed(range(a)), range(b)):
            pre = path([0] * t + [1] * k)
            total = reduced(total + pre + face(0, 1, (t, k, 0)) + inverse(pre))
            steps = [(edge[1], sign) for edge, sign in total]
            runs = 1 + sum(u != v for u, v in zip(steps, steps[1:]))
            max_runs = max(runs, max_runs)
        expected = path([0] * a + [1] * b) + inverse(path([1] * b + [0] * a))
        ensure(total == expected, (a, b))
    ensure(max_runs <= 8, max_runs)
    print("自由群字核对 Bianchi 六面与矩形前缀，最大直段数", max_runs)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2] * y[i-1] - y[i-2] * x[i-1] for i in range(3))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(a, x):
    return tuple(a * v for v in x)


def times(q, r):
    u, v = q[1:], r[1:]
    w = add(add(scale(q[0], v), scale(r[0], u)), cross(u, v))
    return (q[0] * r[0] - dot(u, v),) + w


def inv(q):
    return (q[0],) + scale(-1, q[1:])


def unit(v):
    s = dot(v, v)
    return scale(Q(1, 1+s), (1-s,) + scale(2, v))


def adj(q, x):
    return times(times(q, (0,) + x), inv(q))[1:]


def colors():
    # 两份不同的单位四元数检验逆边在 X 和 Z 两种换角下的等价性。
    x, z = unit((1, 2, -1)), unit((2, 3, 2))
    p = times(z, inv(x))
    rev = times(inv(z), x)
    ensure(rev[1:] == scale(-1, adj(inv(z), p[1:])) ==
           scale(-1, adj(inv(x), p[1:])), "逆边")
    i, j = (0, 1, 0, 0), (0, 0, 1, 0)
    ensure(times(times(inv(j), i), j) == scale(-1, i), "自核漂移")
    rot = unit((1, -3, 1))

    def linear(a, b):
        skew = scale(Q(1, 2), add(adj(rot, b), scale(-1, adj(inv(rot), b))))
        return -2 * dot(a, skew) + 2 * dot(cross(a, b), p[1:])

    x, y = (3, 1, 5), (4, 2, -3)
    ensure(linear(x, y) != 0 and linear(x, y) == -linear(y, x), "颜色交叉")
    for a, b, c, d in product((Q(1, 9), Q(1, 5), Q(2, 7)), repeat=4):
        hu = add(scale(a, x), scale(b, y))
        hv = add(scale(c, x), scale(d, y))
        ensure(linear(hu, hv) == (a*d-b*c) * linear(x, y), "楔积")
    print("四元数逆边、自核漂移、反对称块核对，非零样例", linear(x, y))


def flow():
    # 小图有理数 Poisson，固定汇点电势为零。实际计算保留所有正梯度边。
    vertices = list(product(range(3), repeat=3))
    x, y = (1, 1, 1), (2, 2, 2)
    adjacencies = {u: [v for v in vertices if sum(abs(a-b) for a,b in zip(u, v)) == 1]
                   for u in vertices}
    nodes = [u for u in vertices if u != y]
    mat = [[Q((u == v)*len(adjacencies[u]) - (v in adjacencies[u])) for v in nodes]
           + [Q(u == x)] for u in nodes]
    for i in range(len(nodes)):
        mat[i] = [a / mat[i][i] for a in mat[i]]
        for j in range(len(nodes)):
            if i != j:
                mat[j] = [a-mat[j][i]*b for a,b in zip(mat[j], mat[i])]
    h = dict(zip(nodes, (r[-1] for r in mat)))
    h[y] = Q(0)
    m = {(u, v): h[u]-h[v] for u in vertices for v in adjacencies[u] if h[u] > h[v]}
    energy = h[x]
    ensure(sum(a*a for a in m.values()) == energy, "能量")
    pairs, edges, lengths = Counter(), Counter(), Counter()

    def visit(u, route, probability):
        if u == y:
            ensure(sum(m[e] for e in route) == energy, "逐路势降")
            lengths[len(route)] += probability
            for e in route:
                edges[e] += probability
            for ef in combinations(route, 2):
                pairs[ef] += probability
            return
        children = [(u, v) for v in adjacencies[u] if (u, v) in m]
        mass = sum(m[e] for e in children)
        ensure(mass > 0, "滞点")
        for e in children:
            visit(e[1], route + [e], probability*m[e]/mass)

    visit(x, [], Q(1))
    ensure(sum(lengths.values()) == 1 and edges == m, "流量")
    first = sum(k*a for k,a in lengths.items())
    second = sum(k*k*a for k,a in lengths.items())
    overlap2 = energy + 2*sum(a*a for a in pairs.values())
    ensure(overlap2 <= energy * first, "共有边二矩")
    print("无流盒能量", energy, "路长一、二矩", first, second,
          "共有边二矩", overlap2, "上端", energy * first)


def trace_check():
    # W=AD。用符号混合的非方阵验证 (E) 中两处求和的指标配对。
    a = [[Q((3*i+7*j) % 11-5, 7+i+j) for j in range(5)] for i in range(13)]
    d = [[Q((5*i+3*j) % 7-3, 1+abs(i-j)) for j in range(13)] for i in range(5)]

    def mm(a, b):
        return [[dot(x, y) for y in zip(*b)] for x in a]

    def tr2(a):
        return sum(dot(x, y) for x, y in zip(a, zip(*a)))

    b = mm([[abs(t) for t in r] for r in d], [[abs(t) for t in r] for r in a])
    w = mm(a, d)
    ensure(tr2(w) == tr2(mm(d, a)), "迹循环")
    ensure(abs(tr2(w)) <= tr2(b) <= sum(dot(r,r) for r in b), "交叉上端")
    # 反向模型 W=a d^T，a 为法距倒数，d 为线指示。保留 HS 的对数发散。
    records = []
    for r in [4, 16, 64]:
        hs = 1 + sum(Q(8*j, (1+j)**2) for j in range(1, r+1))
        trace = Q(1, r)
        records.append((r, round(float(hs), 4), float(trace)))
    print("秩一反向模型 (R, HS²/R³, tr(W²)/R³)", records)


if __name__ == "__main__":
    exponents()
    cyclic()
    words()
    colors()
    flow()
    trace_check()
    print("有限等式与反向对照通过。增长尺度结论需用正文统一估计。")
