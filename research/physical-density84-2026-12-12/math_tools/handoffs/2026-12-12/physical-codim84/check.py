"""第 84 轮的有限复算。只依赖 Python 标准库，不写缓存或下载数据。"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import factorial, fsum, log, prod
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def subsets(a):
    a = tuple(sorted(a))
    for i in range(len(a) + 1):
        yield from map(frozenset, combinations(a, i))


def connected(vertices, edges):
    reached = {next(iter(vertices))}
    for _ in vertices:
        for i, j in edges:
            if i in reached or j in reached:
                reached.update((i, j))
    return len(reached) == len(vertices)


def marker():
    # 各行给清单、支集额外读点、覆盖额外读点和有符号系数。
    # 点 10,11,12 分别在三个区域内，20,21,22 表示外部读点。
    boxes = ({0, 1}, {2}, {3})
    everything = frozenset(range(3))
    source = (
        ({0}, set(), set(), 3),
        ({1}, set(), set(), -1),
        ({1}, {21}, set(), 3),
        ({0, 1}, {20, 11}, {22}, -1),
        ({2}, {20}, set(), 3),
        ({2}, {12}, {22}, -1),
        ({3}, set(), set(), 5),
        ({3}, {0, 21}, {22}, -1),
        ({1, 3}, {20}, set(), 1),
        ({2, 3}, {21}, set(), 1),
        ({0, 2}, {21, 12}, set(), 1),
        ({0, 1, 2, 3}, {11}, {22}, -1),
    )
    labels = range(len(source))
    inventory = [i for i, _, _, _ in source]
    support = [i | p for i, p, _, _ in source]
    cover = [i | p | h for i, p, h, _ in source]

    def touches(p):
        return frozenset(i for i, f in enumerate(boxes) if p & (f | {10 + i}))

    owners = list(map(touches, inventory))
    nearby = list(map(touches, cover))

    def flags(a):
        return set().union(*(boxes[i] for i in a))

    def weight(l, a):
        if support[l] & flags(a) != inventory[l]:
            return F(0)
        value = source[l][3] * (1 + sum(i + 1 for i in a if 10 + i in support[l]))
        return F(value, 8)

    def partitions(f):
        if not f:
            yield ()
            return
        for l in labels:
            if min(f) in inventory[l] and inventory[l] <= f:
                for rest in partitions(f - inventory[l]):
                    yield (l,) + rest

    def conflicts(ls):
        return [(3 + i, 3 + j) for i, j in combinations(ls, 2) if support[i] & support[j]]

    @cache
    def gas(a, h=frozenset()):
        return sum((prod(weight(l, a) for l in ls) for ls in partitions(flags(a))
                    if not conflicts(ls) and not any(cover[l] & h for l in ls)), F(0))

    def choices(l, a, keep_difference):
        for dep in subsets((a & nearby[l]) - owners[l] if keep_difference else ()):
            u = sum((-1) ** len(dep - d) * weight(l, owners[l] | d) for d in subsets(dep))
            if u:
                yield (u, tuple((3 + l, i) for i in sorted(dep | owners[l])))

    @cache
    def signed_trees(vertices, fixed, optional):
        s = sum((-1) ** len(t) for t in subsets(optional)
                if connected(vertices, fixed + tuple(t)))
        full = fixed + optional
        count = sum(connected(vertices, t) for t in combinations(full, len(vertices) - 1))
        assert abs(s) <= count
        return s

    @cache
    def g(a, h, keep_difference):
        if not a:
            return F(1)
        out = F(0)
        for ls in partitions(flags(a)):
            v = tuple(a) + tuple(3 + l for l in ls) + (-1,)
            optional = tuple(conflicts(ls)) + tuple((3 + l, -1) for l in ls if cover[l] & h)
            for terms in product(*(choices(l, a, keep_difference) for l in ls)):
                fixed = sum((edges for _, edges in terms), ())
                out += prod(u for u, _ in terms) * signed_trees(v, fixed, optional)
        return out

    cases, broken = 0, 0
    for a in subsets(everything):
        for h in subsets({20, 21, 22}):
            def rhs(keep_difference):
                return sum(g(s, h, keep_difference) * gas(a - s) for s in subsets(a))
            assert gas(a, h) == rhs(True)
            cases += 1
            broken += gas(a, h) != rhs(False)
    assert broken
    print(f"G5   {cases} exact marker identities, {signed_trees.cache_info().currsize} graphs,"
          f" {broken} failures if dependencies are dropped")


    @cache
    def replica_parts(a, offset):
        out = []
        for ls in partitions(flags(a)):
            for terms in product(*(choices(l, a, True) for l in ls)):
                fixed = sum((edges for _, edges in terms), ())
                touched = frozenset().union(*(nearby[l] for l in ls))
                out.append((
                    tuple(offset + 3 + l for l in ls),
                    tuple((u+offset, v) for u, v in fixed),
                    tuple((u+offset, v+offset) for u, v in conflicts(ls)),
                    touched,
                    prod(u for u, _ in terms),
                ))
        return out

    @cache
    def connected_pair(a, b, crossing):
        total = F(0)
        assert a or b
        for left, right in product(replica_parts(a, 0), replica_parts(b, len(source))):
            v1, f1, o1, t1, w1 = left
            v2, f2, o2, t2, w2 = right
            if ({0, 2} <= (a | b | t1 | t2)) != crossing:
                continue
            total += w1*w2*signed_trees(tuple(a | b) + v1 + v2, f1 + f2, o1 + o2)
        return total

    @cache
    def noncrossing(a, b):
        if not (a or b):
            return F(1)
        return sum(connected_pair(a & s, b & s, False)*noncrossing(a - s, b - s)
                   for s in subsets(a | b) if min(a | b) in s)

    @cache
    def removed(a, b, k):
        if k == 0:
            return gas(a)*gas(b)
        return sum((connected_pair(a & s, b & s, True) * removed(a-s, b-s, k-1)
                    for s in subsets(a | b) if s), F(0)) / k

    def crossings(a, b):
        return sum((-1)**(k+1)*removed(a,b,k) for k in range(1, 1+len(a | b)))

    cases, nonzero = 0, 0
    for a, b in product(subsets(everything), repeat=2):
        if (a ^ b) != {0, 2}:
            continue
        c, d = a ^ {0}, b ^ {0}
        assert gas(a)*gas(b) == noncrossing(a, b) + crossings(a, b)
        assert noncrossing(a, b) == noncrossing(c, d)
        difference = gas(a)*gas(b) - gas(c)*gas(d)
        assert difference == crossings(a, b) - crossings(c, d)
        cases += 1
        nonzero += difference != 0
    assert nonzero
    print(f"Q3   {cases} exact two-copy identities, {nonzero} nonzero differences")


def deletion():
    # 正负活动并存。先直接枚举所有子集，再独立核对删点递推。
    near = ({1, 3}, {0, 2, 3}, {1, 4}, {0, 1, 5}, {2, 5}, {3, 4})
    all_labels = frozenset(range(len(near)))
    graph = tuple((i, j) for i in all_labels for j in near[i] if i < j)

    def closed(a):
        return set(a).union(*(near[i] for i in a))

    def coeff(a):
        return F((-1) ** (sum(a) + len(a) + sum(i in a and j in a for i, j in graph)),
                 200 ** len(a))

    @cache
    def z(e):
        return sum(map(coeff, subsets(e)))

    cases = 0
    for e in subsets(all_labels):
        assert z(e) > 0
        for i in e:
            rest = z(e - {i})
            assert z(e) == rest + sum(coeff(a) * z(e - closed(a)) for a in subsets(e)
                                      if i in a and connected(a, [(u, v) for u, v in graph
                                                                  if u in a and v in a]))
            assert abs(z(e) - rest) <= rest / 100
            cases += 1
    print(f"U3   {cases} exact signed deletion recurrences")


def su2():
    # 投影 xt 环面。低 16 位为 x 边，高 16 位为 t 边。
    def edge(x, t, direction):
        return 1 << (x % 4 + 4 * (t % 4) + 16 * direction)
    faces = [edge(x, t, 0) ^ edge(x + 1, t, 1) ^ edge(x, t + 1, 0) ^ edge(x, t, 1)
             for x, t in product(range(4), repeat=2)]
    boundary = [0]
    for f in faces:
        boundary += [a ^ f for a in boundary]
    beta = F(1, 2**160)
    p = 6 * 4**4
    assert p * beta < F(1, 2) and 18 * beta < 1
    for u in (1, 2):
        f, count = 4 * u, u
        target = sum(edge(x, t, 0) for x, t in product(range(4), (0, u)))
        sizes = sorted(i.bit_count() for i, b in enumerate(boundary) if b == target)
        assert sizes == [f, 16 - f] and sizes.count(f) == count
        first = count * beta**f / 4 ** (f + 1)
        remainder = 2 * (p * beta) ** (f + 1) / factorial(f + 1)
        assert 2 * remainder < first
        print(f"W2   SU(2) 4^4, u={u}, projected strip areas={sizes},"
              f" remainder / leading term < {float(remainder/first):.5g}")


def ising():
    for r in (4, 8, 16, 64):
        y = F(r*r - 1, r*r + 1)
        for u in range(1, r//2 + 1):
            rho = (y**u + y**(r-u)) / (1 + y**r)
            assert 1 - rho == (1 - y**u) * (1 - y**(r-u)) / (1 + y**r)
            assert 1 - rho <= F(1, r*r)
    # exp(8)>2000, (2l+5)^2 <= 16 l^2 <= 16*4^l, l>=4.
    assert sum(F(8**k, factorial(k)) for k in range(32)) > 2000
    a = F(12, 2000)
    assert 128 * a**4 / (1 - a) < F(1, 8)
    r = 4
    b = F(3, 2000)
    nontrivial = 4 * r*r * b**r / (1 - b)
    assert nontrivial**2 + nontrivial**3 < F(1, 8) and b * F((r+1)**2, r*r) < 1
    print("W3-4 exact correlation and Peierls bounds")


def noisy_line():
    # 行列式估计及平均条件全变差。以 0,1 代表两个自旋。
    p = F(1, 5)
    theta = F(4, 5)
    assert theta*theta == 4*p*(1-p)

    def mul(a, b):
        return [[sum(x*y for x, y in zip(row, column)) for column in zip(*b)] for row in a]

    def det(a):
        return a[0][0]*a[1][1] - a[1][0]*a[0][1]

    def mass(a):
        return sum(map(sum, a))

    def matrices(symbols):
        out = [t]
        power = t
        for symbol in symbols:
            if symbol == "-":
                likelihoods = [(1, 1)]
            elif symbol == "o":
                likelihoods = [(1-p, p), (p, 1-p)]
            else:
                likelihoods = [(1, 0), (0, 1)]
            out = [mul(mul(v, ((a, 0), (0, b))), t) for v in out for a,b in likelihoods]
            power = mul(power, t)
        assert all(det(v) >= 0 for v in out)
        for i, j in product(range(2), repeat=2):
            assert sum(v[i][j] for v in out) == power[i][j]
        if "x" in symbols:
            assert all(det(v) == 0 for v in out)
        return out, (0 if "x" in symbols else theta**symbols.count("o"))

    count = 0
    for flip in (F(1,2), F(1,3), F(1,17), F(1,100000)):
        t = [[1-flip, flip], [flip, 1-flip]]
        choices = ["o", "oo", "o-o", "ooo", "oox", "o-ox"]
        for f, g in product(map(matrices, choices), repeat=2):
            z = F(0)
            tv = F(0)
            for a, b in product(f[0], g[0]):
                ab = [[a[i][j]*b[j][i] for j in (0,1)] for i in (0,1)]
                d = det(ab)
                assert d == det(a)*b[0][0]*b[1][1] + det(b)*a[0][1]*a[1][0] >= 0
                z += mass(ab)
                tv += 2*d/mass(ab)
            assert z >= 1
            assert tv / z <= f[1]+g[1]
            count += 1
    print(f"W5-7 {count} exact masked two-arc determinant bounds")


def z2():
    # 空间格 2*1*1。每个轨道由 x=0 处沿第一方向的边为 +1 的场代表。
    sites, directions = range(2), range(3)

    def shift(x, mu):
        return (1 - x) if mu == 0 else x

    def bit(s, x, mu):
        return (s >> (3*x + mu)) & 1

    @cache
    def mag(s):
        return sum(bit(s, x, mu) ^ bit(s, shift(x, mu), nu)
                   ^ bit(s, shift(x, nu), mu) ^ bit(s, x, nu)
                   for x in sites for mu, nu in combinations(directions, 2))

    def el(a, b, g):
        return sum(bit(a, x, mu) ^ g[shift(x, mu)] ^ bit(b, x, mu) ^ g[x]
                   for x, mu in product(sites, directions))

    @cache
    def gauss(a, b):
        return sum(1 << (24 - mag(a) - mag(b) - 2*el(a, b, g))
                   for g in product((0, 1), repeat=2))

    for a, b in product(range(64), repeat=2):
        assert gauss(a, b) == gauss(a ^ 9, b) == gauss(b, a) > 0

    states = range(32)
    transfer = [[gauss(2*i, 2*j) for j in states] for i in states]
    columns = list(zip(*transfer))
    k = [None, transfer]
    for _ in range(2, 13):
        k.append([[sum(x*y for x, y in zip(row, col)) for col in columns] for row in k[-1]])

    for n in (8, 12):
        diagonal = [k[n][i][i] for i in states]
        z = sum(diagonal)
        # Counter 存精确线性组合 sum_j c_j log(j)。所有系数均乘以 Z。
        def expected_log(s):
            out = Counter()
            for i, j in product(states, repeat=2):
                v = k[s][i][j]
                out[v] += v * k[n-s][j][i]
            assert sum(out.values()) == z
            return out

        def value(expr):
            return fsum(log(x) * (c / z) for x, c in expr.items())

        a = [None] + [expected_log(s) for s in range(1, n)]
        diag_log = Counter()
        for v in diagonal:
            diag_log[v] += v

        def c(s, step):
            out = a[s].copy()
            out.subtract(a[s + step])
            out.subtract(a[n - step])
            out.update(diag_log)
            return out

        def d(s, step):
            out = c(s, step)
            out.subtract(c(s + step, step))
            return out

        def i(s):
            out = a[s].copy()
            out.update(a[n - s])
            out.update({z: z})
            out.subtract(diag_log)
            out.subtract(diag_log)
            return value(out)

        def direct_three(s, step):
            out = Counter()
            total = 0
            for x, u, v in product(states, repeat=3):
                p = k[step][x][u] * k[s][u][v] * k[n-step-s][v][x]
                out[k[s][u][v]] += p
                out[diagonal[x]] += p
                out[k[s+step][x][v]] -= p
                out[k[n-step][u][x]] -= p
                total += p
            assert total == z
            return out

        def direct_four(s, step):
            out = Counter()
            total = 0
            for x, u, v, y in product(states, repeat=4):
                p = k[step][x][u] * k[s][u][v] * k[step][v][y] * k[n-2*step-s][y][x]
                out[k[s][u][v]] += p
                out[k[s+2*step][x][y]] += p
                out[k[s+step][x][v]] -= p
                out[k[s+step][u][y]] -= p
                total += p
            assert total == z
            return out

        tol = 5e-11
        for step in range(1, n-1):
            for s in range(1, n-step):
                assert direct_three(s, step) == c(s, step)
                assert value(c(s, step)) >= -tol
                assert abs(i(s)-i(s+step)-value(c(s,step))+value(c(n-s-step,step))) <= tol
            for delta in range(1, n-step):
                g = [value(c(s, step)) for s in range(delta, n-step, step)]
                assert sum(g) <= i(delta) + tol
                diff = [value(d(s, step)) for s in range(delta, n-2*step, step)]
                assert min(diff, default=0) >= -tol
                assert sum((j+1)*v for j, v in enumerate(diff)) <= i(delta) + tol
        for s, step in ((1, 1), (n//2, 1), (n//2-1, 2)):
            assert direct_four(s, step) == d(s, step)
        print(f"C7-8 Z2 Wilson n={n}, I(1)={i(1):.9f}, I(n/2)={i(n//2):.9f},"
              f" c1(n/2)={value(c(n//2, 1)):.9f}, d1(n/2)={value(d(n//2, 1)):.9f}")


def documents(october):
    count = 0
    for md in sorted(HERE.glob("*.md")):
        body = md.read_text()
        assert body.count(r"\[") == body.count(r"\]"), md.name
        assert body.count(r"\(") == body.count(r"\)"), md.name
        for target in re.findall(r"\]\(([^)]+)\)", body):
            if not target.startswith("https://") and ("/" not in target or target.startswith("..")):
                assert (HERE / target.split("#")[0]).is_file(), (md.name, target)
                count += 1
    print(f"Docs {count} local links")
    if october:
        base = Path(october)
        if (base / "YM").is_dir():
            base /= "YM"
        lines = (HERE.parent / "physical-rg83" / "sources.sha256").read_text().splitlines()
        for line in lines:
            digest, filename = line.split()
            assert sha256((base / filename).read_bytes()).hexdigest() == digest, filename
        print(f"Lean {len(lines)} source hashes match round 83")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--october", help="十月仓库根目录或其中的 YM 目录")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("复算须启用 assert")
    marker()
    deletion()
    su2()
    ising()
    noisy_line()
    z2()
    documents(args.october)
