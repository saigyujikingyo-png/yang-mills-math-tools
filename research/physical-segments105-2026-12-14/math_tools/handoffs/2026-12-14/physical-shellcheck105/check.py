"""第105轮原格分支补证的有限对照。只用标准库，不读写研究数据。"""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
import re


# D8 x D16，Dn 的下标为群阶。每个因子编码为 r^i s^b = i + m*b，m=ord(r)。
def dih(a, b, m):
    return (a + (-1 if a >= m else 1) * b) % m + m * ((a // m) ^ (b // m))


def multiply(g, h):
    return dih(g[0], h[0], 4), dih(g[1], h[1], 8)


G = tuple(product(range(8), range(16)))
unit = (0, 0)
P = tuple(product((0, 4), range(16)))
N = tuple(product(range(4), (0,)))
F = tuple(product(range(4), range(16)))
Z = tuple(product((0, 2), (0, 4)))
times = {(a, b): multiply(a, b) for a in G for b in G}
inv = {a: next(b for b in G if times[a, b] == unit) for a in G}


def mul(*args):
    out = unit
    for x in args:
        out = times[out, x]
    return out


def power(x, n):
    return mul(*([x if n >= 0 else inv[x]] * abs(n)))


def pi(x):
    return (4 * (x[0] // 4), x[1])


def conj(a, b):
    return mul(a, b, inv[a])


def act(a, f):
    return tuple(conj(a, b) for b in f)


def pairmul(x, y):
    return tuple(mul(a, b) for a, b in zip(x, y))


def finite_groups():
    assert set(F) == {a for a in G if all(conj(a, n) == n for n in N)}
    assert set(Z) == {a for a in G if all(conj(a, g) == g for g in G)}
    assert all(pi(mul(g, h)) == mul(pi(g), pi(h)) for g in G for h in G)
    assert all(inv[inv[a]] == a for a in G)
    assert set(P) == {pi(g) for g in G}
    # 第一组有非平凡时空双缝，第二组的 P_f 非正规。
    triples = (((1, 2), (2, 6), (0, 2)),
               ((1, 8), (0, 12), (2, 4)),
               ((1, 0), (3, 0), (2, 0)))
    nonnormal = moved = wrong = all_cases = 0
    for f in triples:
        assert all(times[a, b] == times[b, a] for a in f for b in f)
        orbit = {act(a, f) for a in P}
        H = {a for a in P if act(a, f) == f}
        nonnormal += any(conj(a, h) not in H for a in P for h in H)
        reps = {}
        for z in product(Z, repeat=3):
            target = pairmul(tuple(inv[t] for t in z), f)
            if target not in orbit:
                continue
            coset = {a for a in P if act(a, f) == target}
            rep = min(coset)
            reps[z] = rep
            assert coset == {mul(rep, b) for b in H} == {mul(b, rep) for b in H}
            for a in P:
                count = sum(act(a, h) == pairmul(z, h) for h in orbit)
                group = sum(conj(s, a) in coset for s in P)
                assert count * len(H) == group
                branch = sum(tuple(map(pi, act(a, h))) ==
                             tuple(map(pi, pairmul(z, h))) for h in orbit)
                wrong += branch != count
                moved += (count > 0 and any(pi(x) != unit for x in z))
                all_cases += 1
        for (z, a), (w, b) in product(reps.items(), repeat=2):
            assert mul(inv[reps[pairmul(z, w)]], a, b) in H
    assert nonnormal and moved and wrong
    print(f"陪集投影 {all_cases} 项，非正规稳定子 {nonnormal} 例，"
          f"只查分支像会错 {wrong} 项")


def vertical_extensions():
    # 3 x 2 闭盒有两个内点，以非阿贝尔 P 逐边验证 (4)。
    verts = list(product(range(4), range(3)))
    inside = [(1, 1), (2, 1)]
    skin = [v for v in verts if v not in inside]
    edges = [(v, w) for v in verts for w in verts
             if w == (v[0]+1, v[1]) or w == (v[0], v[1]+1)]
    sigma = {v: P[(9*i+2) % len(P)] for i, v in enumerate(verts)}
    tau = {v: P[(7*i+13) % len(P)] for i, v in enumerate(verts)}
    old = {v: mul(sigma[v], inv[tau[v]]) for v in verts}
    B = {(v, w): mul(tau[v], inv[tau[w]]) for v, w in edges}
    candidates = set()
    failed_fixed = 0
    for ab in product(P, repeat=2):
        rho = dict(sigma)
        rho.update(zip(inside, ab))
        A = {(v, w): mul(rho[v], inv[rho[w]]) for v, w in edges}
        adj = defaultdict(list)
        for (v, w), a in A.items():
            b = B[v, w]
            adj[v].append((w, inv[a], b))
            adj[w].append((v, a, inv[b]))
        p = {skin[0]: old[skin[0]]}
        queue = deque([skin[0]])
        while queue:
            v = queue.popleft()
            for w, left, right in adj[v]:
                target = mul(left, p[v], right)
                if w not in p:
                    queue.append(w)
                assert p.setdefault(w, target) == target
        assert set(p) == set(verts)
        assert all(p[v] == old[v] for v in skin)
        assert all(mul(p[v], B[v, w]) == mul(A[v, w], p[w]) for v, w in edges)
        failed_fixed += any(mul(old[v], B[v, w]) != mul(A[v, w], old[w])
                            for v, w in edges)
        candidates.add(tuple(p[v] for v in inside))
    assert len(candidates) == len(P)**len(inside) == 1024
    assert failed_fixed == len(candidates) - 1
    print(f"水平修补 {len(candidates)} 份各有唯一竖边延拓，"
          f"固定旧竖边会丢失 {failed_fixed} 份")


def seam_on_cover():
    # 空间 x 时间三层，倍率 3。这里 z、pi(z) 均非平凡，a 与 f 不交换。
    f, z, a = (1, 2), (2, 4), (4, 8)
    assert pi(z) != unit and conj(a, mul(z, f)) == f and conj(a, f) != f
    layers = (6, 18, 54)
    raw = {}
    excepts = set()
    loops = []

    def reduce_vertex(v):
        n, x, t = v
        return n, x % n, t % n

    def enter(v, w, usual, error):
        e = reduce_vertex(v), reduce_vertex(w)
        assert e not in raw and e[::-1] not in raw
        n, x, t = v
        raw[e] = mul(((3*t + 5*x + n + 1) % 4, 0), usual)
        if error:
            excepts.add(e)
            raw[e] = mul((5, 9), raw[e])

    for n in layers:
        for x, t in product(range(n), repeat=2):
            v, vx, vt = (n, x, t), (n, x+1, t), (n, x, t+1)
            enter(v, vx, f if x+1 == n else unit,
                  n > 6 and (x, t) in {(n-1, 0), (n-2, 1), (0, n-1)})
            enter(v, vt, a if t+1 == n else unit,
                  n > 6 and (x, t) in {(n-1, n-1), (0, n-1), (1, 0)})
            loops.append([v, vx, (n, x+1, t+1), vt, v])
            if n == layers[-1]:
                continue
            root = (3*n, 3*x, 3*t)
            enter(root, v, unit, (x, t) in {(n-1, n-1), (0, 0)})
            for dx, dt in [(1, 0), (0, 1)]:
                loop = [root, v, (n, x+dx, t+dt)]
                loop.extend((3*n, 3*x+j*dx, 3*t+j*dt) for j in range(3, -1, -1))
                loops.append(loop)

    def crosses(e):
        v, w = e
        return v[0] == w[0] and v[1] == v[0]-1 and w[1] == 0

    def potential(v, ignore_time=False):
        n, x, t = v
        D = f if ignore_time else mul(power(z, t//n), f)
        return power(D, x//n)

    def lifted(v):
        n, x, t = v
        return n, (x+n//2) % n-n//2, (t+n//2) % n-n//2

    fixed, naive, stale = {}, {}, {}
    for e, g in raw.items():
        naive[e] = mul(g, inv[f]) if crosses(e) else g
        fixed[e] = stale[e] = naive[e]
        if e in excepts:
            x, y = map(lifted, e)
            factor = power(z, x[2]//x[0]) if crosses(e) else unit
            fixed[e] = mul(potential(x), factor, g, inv[potential(y)])
            assert mul(inv[factor], inv[potential(x)], fixed[e], potential(y)) == g
            stale[e] = mul(potential(x, True), g, inv[potential(y, True)])

    def transport(field, loop):
        result = unit
        for v, w in zip(loop, loop[1:]):
            e = reduce_vertex(v), reduce_vertex(w)
            backwards = e not in field
            if backwards:
                e = e[::-1]
            value = field[e]
            if field is raw and crosses(e):
                value = mul(power(z, v[2]//v[0]), value)
            result = mul(result, inv[value] if backwards else value)
        return result

    def cls(g):
        return min(conj(s, g) for s in G)

    bad = missed = time_missed = 0
    for loop in loops:
        # 以同一空间提升和任意时间副本验整个环，保留有根共轭等式。
        n, x, t = loop[0]
        sx = int(2*x >= n)
        target = transport(fixed, loop)
        for period in (-2, -1, 0, 1, 2):
            cover = [(k, y-sx*k, u+period*k) for k, y, u in loop]
            before = transport(raw, cover)
            assert target == conj(potential(cover[0]), before)
            assert (pi(target) == unit) == (pi(before) == unit)
        bad += pi(target) != unit
        missed += cls(transport(naive, loop)) != cls(target)
        time_missed += transport(stale, loop) != target
    assert bad and missed and time_missed
    assert len(loops) == 6**2 + 18**2 + 54**2 + 2*(6**2 + 18**2)
    # 改根时若仍要求顶层规变取一，底层的 a 会被共同共轭。
    v = (0, 1)
    assert conj(v, a) != a
    assert mul(inv[v], v) == unit
    print(f"三层共 {len(loops)} 个水平与混合环，五份时间提升，分支缺陷 {bad} 个")
    print(f"无条件右删改错 {missed} 个共轭类，忽略跨时间换元改错 {time_missed} 个根值")


def quotient_paths():
    # D16 的非正规 H，右乘记录的下一种子带不对称相邻限制。
    group = tuple(range(16))
    H = (0, 4, 8, 12)
    rep = 2
    letters = (0, 1, 7, 8)
    weights = {0: 4, 1: 1, 7: 1, 8: 2}

    def m(a, b):
        return dih(a, b, 8)

    def coset(x):
        return min(m(h, x) for h in H)

    assert rep not in H and m(rep, rep) in H
    assert {m(h, rep) for h in H} == {m(rep, h) for h in H}
    assert {m(h, 1) for h in H} != {m(1, h) for h in H}

    def traces(reduce, twists):
        points = sorted({reduce(g) for g in group})
        out = Counter()
        for x, a in product(points, letters):
            state = {(x, a): 1}
            for length in range(1, 9):
                nxt = Counter()
                for (v, old), mass in state.items():
                    y = reduce(m(v, old))
                    for new in letters:
                        if (old, new) != (1, 8):
                            nxt[y, new] += mass * weights[new]
                state = nxt
                if length in (4, 6, 8):
                    for h in twists:
                        out[length, h] += state[reduce(m(h, x)), a]
        return out

    full = traces(lambda x: x, group)
    quotient = traces(coset, (0, rep))
    for length in (4, 6, 8):
        for z in (0, rep):
            assert quotient[length, z] * len(H) == sum(full[length, m(z, b)] for b in H)
        for sign in (-1, 1):
            lhs = Fr(quotient[length, 0] + sign * quotient[length, rep], 2)
            rhs = Fr(sum(full[length, b] + sign * full[length, m(rep, b)] for b in H),
                     2 * len(H))
            assert lhs == rhs and lhs.denominator == 1
    assert quotient[8, 0] > quotient[8, rep] > 0
    print("非对称相邻限制的 4、6、8 步闭迹和两个电型投影均精确相等")


def group_averages():
    # 对称非负的右卷积，允许有负特征值。仅对偶数幂检查两种上、下界。
    a = (4, 10)
    b = (0, 1)
    step = Counter([unit, a, a, a, b, inv[b]])
    assert all(step[x] == step[inv[x]] for x in P)
    H = [x for x in P if conj(x, (0, 8)) == (0, 8)]
    assert len(H) == 8
    walks = {unit: 1}
    for length in range(1, 19):
        new = Counter()
        for x, n in walks.items():
            for y, weight in step.items():
                new[mul(x, y)] += n * weight
        walks = new
        if length % 2:
            continue

        def average(K):
            num = sum(walks[conj(inv[s], t)] for s in P for t in K)
            return Fr(num, sum(step.values())**length * len(K))

        assert average(P) == 1
        assert average(P) <= average(H) <= Fr(len(P), len(H)) * average(P)

    # C2 上的换位矩阵有非负核，但三次幂不保证投影下界。
    symmetric_eig, odd_eig = 1, -1
    assert symmetric_eig**3 + odd_eig**3 < symmetric_eig**3
    # 反对称投影正半定，但核有负项，二次幂不保证群平均上界。
    symmetric_eig, odd_eig = 0, 1
    assert symmetric_eig**2 + odd_eig**2 > 2*symmetric_eig**2
    print("偶次幂群平均双界和缺少偶性、缺少逐核非负性的两例均通过")


def non_involutive_seam():
    # 三阶中心使 z 与 z^{-1} 可分。有限 Heisenberg 群中的定向检查。
    group = tuple(product(range(3), repeat=3))
    e = (0, 0, 0)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def m(a, b):
        return ((a[0]+b[0]) % 3, (a[1]+b[1]) % 3,
                (a[2]+b[2]+a[0]*b[1]) % 3)

    def c(a, b):
        return m(m(a, b), m(a, a))

    assert all(m(m(a, a), a) == e for a in group)
    assert all(m(a, z) == m(z, a) for a in group)
    assert c(y, m(z, x)) == x and c(y, x) == m(m(z, z), x)
    H = {b for b in group if c(b, x) == x}
    correct = {b for b in group if c(b, m(z, x)) == x}
    wrong = {b for b in group if c(b, x) == m(z, x)}
    assert correct == {m(y, b) for b in H}
    assert wrong == {m(m(y, y), b) for b in H}
    assert not correct.intersection(wrong)
    orbit = {c(s, x) for s in group}
    count = sum(c(y, m(z, v)) == v for v in orbit)
    assert sum(c(s, y) in correct for s in group) == count*len(H) == 27
    assert sum(c(s, y) in wrong for s in group) == 0
    # 在整个时间覆盖上仿照 (7)，换成反向的中心因子则失败。
    D = x
    for _ in range(6):
        assert c(y, m(z, D)) == D and c(y, m(m(z, z), D)) != D
        D = m(z, D)
    # (18a) 的一个轨道，两个 C3 的作用互为逆。用 1+w+w^2=0 精确计角色。
    for k, r in product(range(3), repeat=2):
        coeffs = Counter()
        for p, q in product(range(3), repeat=2):
            yp, zq = (0, p, 0), (0, 0, q)
            fixed = sum(m(zq, c(yp, v)) == v for v in orbit)
            coeffs[(r*q-k*p) % 3] += fixed
        assert coeffs[1] == coeffs[2]
        assert coeffs[0] - coeffs[1] == 9*int(k == r)
    print("三阶中心电缝的正确投影计数为 3，反向会得到 0")


def character_trace_bound():
    # 两个互换标签 R0,R1，加一个固定标签 R2。
    # R0,R1 各为 (1-t) 乘一个单点投影，R2 = t*换位 ⊕ d，含负根。
    d = Fr(4, 5)
    for t in (Fr(1, 9), Fr(1, 2**10), Fr(1, 2**27)):
        for L in (4, 8, 12, 32):
            ordinary = 1 + (1-2*t)**L + d**L
            eta = ordinary - (2*(1-t)**L + 2*t**L + d**L)
            assert eta > 0
            b = (1-t)**L + t**L
            pairs = [(1+d**L, b+d**L), ((1-2*t)**L, b)]
            assert sum(x-y for x, y in pairs) == eta
            for x, y0 in pairs:
                assert (x-y0)**2 <= 8*ordinary*eta
    print("含负根与非自由轨道的逐电型半时长界 (32) 通过 24 项有理数检查")


def su4_counts():
    triples = tuple(product(range(4), repeat=3))
    center = tuple(product(range(2), repeat=3))

    def action(x, s, z):
        return tuple((s*t+2*w) % 4 for t, w in zip(x, z))

    def character(label, z):
        return (-1)**sum(a*b for a, b in zip(label, z))

    def orbit(x):
        return min(x, action(x, -1, (0, 0, 0)))

    orbits = {orbit(x) for x in triples}
    representatives = {min(orbit(action(x, 1, z)) for z in center) for x in orbits}
    assert len(orbits) == 36 and len(representatives) == 8
    result = {}
    for label in center:
        counts = []
        for sign in (1, -1):
            def alpha(s):
                return sign if s == -1 else 1

            from_stabilizers = 0
            for f in representatives:
                normalizer = [(s, z) for s in (1, -1) for z in center
                              if action(f, s, z) == f]
                from_stabilizers += all(alpha(s) == character(label, z)
                                        for s, z in normalizer)
            # 直接从 C4^3 上 P x Z 的置换表示取字符内积。
            full = sum(character(label, z) * alpha(s)
                       * sum(action(x, s, z) == x for x in triples)
                       for s in (1, -1) for z in center)
            assert full == 16 * from_stabilizers
            counts.append(from_stabilizers)
        result[label] = tuple(counts)
    assert result[0, 0, 0] == (8, 0)
    assert all(x == (4, 4) for z, x in result.items() if any(z))
    assert tuple(map(sum, zip(*result.values()))) == (36, 28)
    print("SU(4) ⋊ C2 的 (+,−) 组，平凡电型 (8,0)，其余各 (4,4)，合计 (36,28)")


def moment_and_scales():
    delta = Fr(1, 2**64)
    base = Fr(3, 4)
    for q in range(64, 74):
        discrepancy = (base+delta)**q + (base-delta)**q - 2*base**q
        assert 0 < discrepancy < q*(q-1)*delta**2 < Fr(1, 2**114)
    assert delta > Fr(1, 2**114)
    count, ball, block, child = 3, 8, 32, 14
    assert 2 < count and ball+count < child
    assert child-block < -15 and ball+count+block < 160 < 1000
    assert 3+2 < ball and 3*4 < 20 and 2+3*4 < 160
    print("近重根扰动为 2^-64，十个幂迹的差均小于 2^-114。跨层半径指数通过")


def references():
    here = Path(__file__).resolve().parent
    links = set()
    for page in here.glob("*.md"):
        for url in re.findall(r"\]\(([^)\s]+)\)", page.read_text(encoding="utf-8")):
            rel = url.split("#", 1)[0]
            assert "://" not in url and not rel.startswith("/"), url
            if rel:
                assert (here / rel).is_file(), (page, rel)
                links.add(rel)
    print(f"相对链接 {len(links)} 个文件均存在")


if __name__ == "__main__":
    parser = ArgumentParser(description="第105轮原格分支有限对照")
    parser.add_argument("--links", action="store_true", help="另查研究目录内的相对链接")
    args = parser.parse_args()
    finite_groups()
    vertical_extensions()
    seam_on_cover()
    non_involutive_seam()
    quotient_paths()
    group_averages()
    character_trace_bound()
    su4_counts()
    moment_and_scales()
    if args.links:
        references()
