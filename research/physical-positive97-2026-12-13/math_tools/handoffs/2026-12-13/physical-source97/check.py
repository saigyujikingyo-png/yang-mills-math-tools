#!/usr/bin/env python3
"""本目录离线复算。仅 Python 标准库，不联网，不写文件。请加 -B。"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

from numeric import check_gaussian, check_transfer, check_slope
from extra import more


def need(condition, detail):
    if not condition:
        raise AssertionError(detail)


def constants():
    h = F(3, 16)
    y = (1 + h)**2
    x, z = h * y, h / y**3
    v, K = 2*z/3, x*F(2, 3)**5
    A = 6*K
    for k in range(1, 7):
        s = sum(comb(6-k, j)*h**j/y**k for j in range(int(k == 1), 7-k))
        need(s <= 1, ("edge", k, s))
    need(0 < A < 2 and (1+A/2)/(28*(1-A/2)) < v, "tree")
    need(3*K/(4*y**4) < F(1, 150), "root")
    need(28*F(1, 63) < F(1, 2), "beta=1/64")
    # The two large-L estimates use e^2<8 and log 2<7/10.
    # e<=sum_{k=0}^4 1/k! + (1/120)/(1-1/6) < 11/4.
    need((F(65, 24)+F(1, 100))**2 < 8, "exp 2")
    t = F(7, 10)
    need(1+t+t*t/2+t**3/6 > 2, "log 2")
    need(F(8, 1024)+2*24*t/4096+F(8, 128) < F(1, 8), "intersection tail")
    need(1+16*128 == 2049, "intersection coefficient")
    print(f"有理常数  A={A}  v={v}  首层系数={3*K/(4*y**4)} < 1/150")


def small_graphs():
    # 在五个顶点的全部图上，枚举全部连通生成子图，核对交替和的树上界。
    pairs = tuple(combinations(range(5), 2))
    n = 1 << len(pairs)
    connected = [False]*n
    for mask in range(n):
        vertices = {0}
        for _ in range(4):
            for i, (a, b) in enumerate(pairs):
                if (mask >> i) & 1 and (a in vertices or b in vertices):
                    vertices.update([a, b])
        connected[mask] = len(vertices) == 5
    strict = 0
    for mask in range(n):
        sub = mask
        phi = count = 0
        while sub:
            if connected[sub]:
                size = sub.bit_count()
                phi += (-1)**size
                count += int(size == 4)
            sub = (sub-1) & mask
        need(abs(phi) <= count, ("spanning", mask))
        strict += int(abs(phi) < count)
    need(sum(connected) == 728 and count == 125 and phi == 24, "complete graph")

    # 三方向周期边，核验最短圈及四圈计数。
    side = 5
    vertices = tuple(product(range(side), repeat=3))
    def neighbors(site):
        for axis in range(3):
            for delta in (-1, 1):
                v = list(site)
                v[axis] = (v[axis]+delta) % side
                yield tuple(v)
    adj = {u: set(neighbors(u)) for u in vertices}
    loops = set()
    for a in vertices:
        for b in adj[a]:
            for c in adj[b]-{a}:
                need(a not in adj[c], "triangle")
                for d in (adj[a] & adj[c])-{b}:
                    quad = frozenset([a, b, c, d])
                    sizes = sorted(len(set(t)) for t in zip(*quad))
                    need(sizes == [1, 2, 2], ("nonface", quad))
                    loops.add(quad)
    need(len(loops) == 3*side**3, "cycle count")
    print(f"五顶点图 {n} 张，树界严格 {strict} 张。空间五格周期四圈 {len(loops)} 个")


def multiply(x, y):
    a, b, c, d = x
    w, i, j, k = y
    return (a*w-b*i-c*j-d*k, a*i+b*w+c*k-d*j,
            a*j-b*k+c*w+d*i, a*k+b*j-c*i+d*w)


def conjugate(x):
    a, b, c, d = x
    return (a, -b, -c, -d)


def qprod(*words):
    val = (1, 0, 0, 0)
    for w in words:
        val = multiply(val, w)
    return val


def su2():
    # SU(2) 为单位四元数 S^3。八个有向坐标轴在次数 <=2 上给精确 Haar 平均。
    # 指定一层管，一条时间边只出现两次。
    design = [tuple(s*int(i == j) for i in range(4))
              for j in range(4) for s in (-1, 1)]
    for i in range(4):
        need(sum(a[i] for a in design) == 0, "first moment")
        for j in range(4):
            need(sum(a[i]*a[j] for a in design) == 2*int(i == j), "second moment")
    need(sum((2*a[0])**2 for a in design) == 8, "character square")
    # 全部分母等于五，乘积只操作整数分子。
    words = [(4, 1, 2, -2), (-2, 2, 1, 4), (1, 2, -4, 2), (2, -4, 2, -1),
             (2, 1, 2, 4), (4, -2, 2, -1), (2, 2, -1, 4), (1, 4, -2, 2)]
    for w in words:
        need(qprod(w, conjugate(w)) == (25, 0, 0, 0), ("unit", w))
    need(multiply(*words[:2]) != multiply(*words[1::-1]), "commuting")
    answers = []
    for offset in range(4):
        U = tuple(words[(i+offset) % 8] for i in range(4))
        V = tuple(words[(4+i+offset) % 8] for i in range(4))
        table = [[[qprod(U[i], b, conjugate(V[i]), conjugate(a))[0]
                   for b in design] for a in design] for i in range(4)]
        total, odd = 0, [0]*4
        for g in product(range(8), repeat=4):
            r = [table[i][g[i]][g[(i+1) % 4]] for i in range(4)]
            total += prod(r)
            # 单次改取 c^2-1/4。时间边次数成为三次，中心对称给精确零。
            for i in range(4):
                odd[i] += (4*r[i]**2-625)*prod(r[:i]+r[i+1:])
        need(odd == [0]*4, ("one magnetic correction", odd))
        lhs = F(total, 8**4 * 5**8)
        rhs = F(4*qprod(*U)[0]*qprod(*V)[0], 4**4*5**8)
        need(lhs == rhs and rhs != 0, ("tube", offset, lhs, rhs))
        answers.append(str(lhs))
    print("SU(2) 管的一层，4 组各 4096 次精确积分，首项 " + "  ".join(answers))


def rectangles():
    # 三项合成的 2x2 正表。按 (16) 的内层逐次取最优矩形。
    # 对角单点密度 8/3 合格，跨侧单点密度 8 被截，最后用的是未截表。
    P = (F(3, 8), F(1, 8), F(1, 8), F(3, 8))
    sets = [{0, 1}, {0}, {1}]
    atoms = [tuple(F(int(i in A and j in B), len(A)*len(B))
                   for i, j in product(range(2), repeat=2))
             for A, B in product(sets, repeat=2)]
    L, n = 3, 300
    trimmed = [tuple(a if a <= L*p else F(0) for a, p in zip(q, P)) for q in atoms]
    need(tuple(atoms[0][i]/2+(atoms[4][i]+atoms[8][i])/4 for i in range(4)) == P,
         "D_L upper witness")
    need(all(trimmed[i] == atoms[i] for i in (0, 4, 8)), "D_L=0")
    need(any(x != y for x, y in zip(trimmed, atoms)), "empty clipping")
    eta = F(1, 30)
    need(n*L*eta**2 == 1, "step")
    residual = [F(0)]*4
    mix = [F(0)]*4
    for _ in range(n):
        def score(q):
            return sum(a*b for a, b in zip(q, residual))
        j = max(range(9), key=lambda i: score(trimmed[i]))
        need(score(trimmed[j]) >= score(P), "oracle")
        for i in range(4):
            mix[i] += atoms[j][i]/n
            residual[i] = min(F(1), max(F(0), residual[i]+eta*(1-trimmed[j][i]/P[i])))
    tv = sum(abs(a-b) for a, b in zip(mix, P))/2
    need(sum(mix) == 1 and n*tv**2 <= L, ("rank", tv))

    # 缩小版交集表，仅检验密度、对角量和分解。大规模下端的常数另在 constants 中。
    k, D = 2, 5
    labels = tuple(map(set, combinations(range(D), k)))
    density = [[F(D*len(X & Y), k*k) for Y in labels] for X in labels]
    for i, X in enumerate(labels):
        need(sum(density[i]) == len(labels), "row")
        need(density[i][i] == F(D, k), "diagonal")
        for j, Y in enumerate(labels):
            val = sum(F(D, k)**2 / D for w in range(D) if w in X and w in Y)
            need(val == density[i][j], "latent label")
    # 核 1+cos(s-t)/2 在四等分点上的两种去均值对数符号。
    # 用积的大小判断对数的正负，避免数值舍入。
    d0, d1, d2, d3 = F(3, 2), F(1), F(1, 2), F(1)
    need(d0*d2 < d1*d3 and d0 > d2, "signed log")
    print(f"矩形逐次更新 {n} 步，精确 TV={tv}。交集表 {len(labels)}×{len(labels)}。四点对数异号")


def main():
    constants()
    small_graphs()
    su2()
    rectangles()
    check_transfer()
    check_slope()
    check_gaussian()
    more()
    print("全部离线检查通过。浮点部分只作有限例核验，统一结论见各页证明。")


if __name__ == "__main__":
    main()
