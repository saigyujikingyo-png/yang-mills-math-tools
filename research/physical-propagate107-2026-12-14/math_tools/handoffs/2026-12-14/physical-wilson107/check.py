"""第 107 轮，纯标准库、确定性、只读。用 -I -B 运行。"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def neg(x):
    return tuple(-a for a in x)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


I = (1, 0, 0, 0)
J = (0, 1, 0, 0)
K = (0, 0, 1, 0)
T = (0, 0, 0, 1)
Q = [I, J, K, T, neg(I), neg(J), neg(K), neg(T)]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def dist2(u, v):
    return sum((a-b)**2 for a, b in zip(u, v))


def loop(a):
    return mul(mul(mul(a[0], a[1]), inv(a[2])), inv(a[3]))


def conjugate(q, x):
    return mul(mul(q, x), inv(q))


def frame(p, q):
    # 正交列不归一。归一化不影响本次等变性和零集核验。
    u = (0,) + tuple(p[0]*x for x in p[1:])
    v = (0,) + tuple(q[0]*x for x in q[1:])
    w = tuple(dot(u, u)*y-dot(u, v)*x for x, y in zip(u, v))
    return u, w, mul(u, w)


def algebra():
    p = tuple(F(x, 2) for x in (1, 1, 1, 1))
    q = tuple(F(x, 2) for x in (1, 1, -1, -1))
    basis = frame(p, q)
    assert all(dot(b, b) > 0 for b in basis)
    assert all(dot(basis[i], basis[j]) == 0 for i in range(3) for j in range(i))
    for g in Q + [p, q]:
        for a, b in product((1, -1), repeat=2):
            pp, qq = conjugate(g, p), conjugate(g, q)
            assert frame(pp if a > 0 else neg(pp), qq if b > 0 else neg(qq)) == (
                tuple(conjugate(g, v) for v in basis))
    # 基本表示有更紧的 12 delta^2。反号面可留线性项。
    for n in (32, 128, 1024):
        r = (F(n*n-1, n*n+1), F(2*n, n*n+1), 0, 0)
        d2 = dist2(I, r)
        a = [p, q, I, K]
        b = [mul(u, conjugate(g, r)) for u, g in zip(a, (I, q, p, J))]
        assert all(dist2(x, y) == d2 for x, y in zip(a, b))
        z = []
        for bits in product((0, 1), repeat=4):
            x = [b[i] if h else a[i] for i, h in enumerate(bits)]
            y = [a[i] if h else b[i] for i, h in enumerate(bits)]
            z.append(loop(x)[0]+loop(y)[0])
        assert 0 < max(z)-min(z) <= 12*d2
        x, y = [I, J, I, I], [r, neg(J), I, I]
        before = loop(x)[0]+loop(y)[0]
        x[0], y[0] = y[0], x[0]
        after = loop(x)[0]+loop(y)[0]
        assert before-after == 2*r[1] > 12*d2
    assert mul(mul(J, K), mul(inv(J), inv(K))) == neg(I)
    assert 640**2*48*2**2 < 2**28
    print("frame and signed plaquette tests OK")


class Band:
    """F2 上开带，时间为轴 0。仅生成测试支撑邻域。"""

    def __init__(self, n, m):
        self.n, self.m = n, m

    def shift(self, x, j, step=1):
        y = list(x)
        y[j] += step
        if j:
            y[j] %= self.n
        return tuple(y)

    def d(self, signs):
        ans = set()
        for x, i in signs:
            for j in range(4):
                if i == j:
                    continue
                r, s = sorted((i, j))
                if j or x[0] < self.m:
                    ans ^= {(x, r, s)}
                if j or x[0] > 0:
                    ans ^= {(self.shift(x, j, -1), r, s)}
        return ans

    def face_units(self, f):
        x, i, j = f
        return {self.unit(e) for e in (
            (x, i), (x, j), (self.shift(x, i), j), (self.shift(x, j), i))}

    def unit(self, e):
        x, i = e
        if i and x[i] % 2 == 0:
            return (x[0], 4, tuple(x[k]//2 for k in range(1, 4)))
        return (x[0], i, x)

    def cubes(self, f):
        x, i, j = f
        ans = set()
        for k in range(4):
            if k in (i, j):
                continue
            dirs = tuple(sorted((i, j, k)))
            if k or x[0] < self.m:
                ans.add((x, dirs))
            if k or x[0] > 0:
                ans.add((self.shift(x, k, -1), dirs))
        return ans

    def components(self, faces, activation=False):
        left = set(faces)
        neighbors = {f: self.cubes(f) for f in left}
        if activation:
            for f in left:
                neighbors[f] |= self.face_units(f)
        out = []
        while left:
            group = {left.pop()}
            frontier = set(group)
            while frontier:
                a = frontier.pop()
                extra = {b for b in left if neighbors[a] & neighbors[b]}
                left -= extra
                group |= extra
                frontier |= extra
            out.append(group)
        return out

    def touches(self, group, t):
        return any(time == t and kind != 0 for face in group
                   for time, kind, _ in self.face_units(face))

    def primitive(self, group):
        reverse = self.touches(group, 0)
        assert not (reverse and self.touches(group, self.m))
        result = set()
        for x, i, j in group:
            if i:
                continue
            interval = range(x[0]+1) if reverse else range(x[0]+1, self.m+1)
            for t in interval:
                result ^= {((t,) + x[1:], j)}
        assert self.d(result) == group
        return result

    def periods(self, signs, t=0):
        ans = []
        assert not any(x[0] == t and i for x, i, j in self.d(signs))
        for j in (1, 2, 3):
            count = 0
            x = (t, 0, 0, 0)
            for _ in range(self.n):
                count += (x, j) in signs
                x = self.shift(x, j)
            ans.append(count % 2)
        return tuple(ans)

    def decode(self, signs):
        # 全一参考箱，s*=1 极小。其它情况可把变量重写成 s/s*。
        fixed = set(signs)
        for group in self.components(self.d(signs)):
            assert len(group) < self.m
            fixed ^= self.primitive(group)
        assert not self.d(fixed)
        assert self.periods(fixed) == self.periods(fixed, self.m)
        return self.periods(fixed)

    def seam(self, i):
        return {(x, i) for x in product(range(self.m+1), *([range(self.n)]*3))
                if x[i] == self.n-1}

    def swap(self, a, b, extra):
        ha, hb = self.d(a), self.d(b)
        selected = set()
        for group in self.components(ha | hb | extra, activation=True):
            if self.touches(group, self.m):
                if self.touches(group, 0):
                    return None
                selected |= group
        theta = set()
        for h in (ha, hb):
            for group in self.components(h):
                if group & selected:
                    assert group <= selected
                    theta ^= self.primitive(group)
        c, d = a ^ theta, b ^ theta
        assert self.d(c) == ((ha - selected) | (hb & selected))
        assert self.d(d) == ((hb - selected) | (ha & selected))
        assert self.periods(theta) == (0, 0, 0)
        assert self.periods(theta ^ a ^ b, self.m) == tuple(
            x ^ y for x, y in zip(self.decode(a), self.decode(b)))
        assert self.decode(c) == self.decode(a)
        assert self.decode(d) == self.decode(b)
        return c, d


def cochains():
    box = Band(10, 9)
    a = {((9, 1, 2, 3), 1), ((0, 2, 6, 7), 2), ((6, 1, 2, 3), 0)}
    b = {((9, 6, 6, 6), 2), ((0, 6, 1, 1), 3), ((4, 4, 8, 2), 0)}
    extra = {((t, 1, 2, 3), 0, 1) for t in range(6, 9)}
    assert box.decode(a) == box.decode(b) == (0, 0, 0)
    c, d = box.swap(a, b, extra)
    assert (a, b) != (c, d)
    assert box.swap(c, d, extra) == (a, b)
    for i in (1, 2, 3):
        z = box.seam(i)
        assert not box.d(z)
        assert box.decode(a ^ z) != box.decode(b)
        c1, d1 = box.swap(a ^ z, b, extra)
        assert c1 == c ^ z and d1 == d
        assert box.periods(c1 ^ b, box.m)[i-1] == 1
        assert box.swap(a ^ z, b ^ z, extra) == (c ^ z, d ^ z)
    through = {((t, 1, 2, 3), 0, 1) for t in range(box.m)}
    assert box.swap(a, b, through) is None
    for length in range(2, 17):
        # 每个 a_j 出边改取 b_(j-1) 的旧出边，b_j 反之。
        orig = {(t, j): (1-t, j) for j in range(length) for t in (0, 1)}
        other = {(t, j): (1-t, (j+2*t-1) % length)
                 for j in range(length) for t in (0, 1)}
        links = {key: orig[other[key]] for key in orig}
        for t in (0, 1):
            start = x = (t, 0)
            seen = set()
            while x not in seen:
                seen.add(x)
                x = links[x]
            assert x == start and seen == {(t, j) for j in range(length)}
    print("open-band F2 correction, re-pairing, and winding obstruction OK")


def prefix_test():
    # 2x2x2 开方盒的八个三胞，36 面，按坐标和打散方向。
    cubes = list(product(range(2), repeat=3))
    incidence = {}
    for j, x in enumerate(cubes):
        for axis in range(3):
            for step in (0, 1):
                y = list(x)
                y[axis] += step
                face = tuple(y), axis
                incidence[face] = incidence.get(face, 0) | (1 << j)
    order = sorted(incidence, key=lambda p: (sum(p[0]), p[1], p[0]))
    columns = [incidence[p] for p in order]
    n = len(columns)
    assert n == 36
    columns = list(reversed(columns))  # 位号大者较早，整数次序给字典序。
    covers = [sum((1 << k) for k, col in enumerate(columns) if col & (1 << j))
              for j in range(8)]
    assert all(s.bit_count() == 6 for s in covers)
    neighbors = [sum(1 << k for k, d in enumerate(columns) if c & d)
                 for c in columns]

    def rank(s):
        return s.bit_count(), s

    # 每轮精确寻优，无预设连通性。前缀上的全 syndrome 按最优代表合并。
    old, dp = [0]*256, {0: 0}
    occupied = changes = largest = 0
    for i in reversed(range(n)):
        p = 1 << i
        occupied |= p
        for y, word in list(dp.items()):
            z, candidate = y ^ columns[i], word | p
            if z not in dp or rank(candidate) < rank(dp[z]):
                dp[z] = candidate
        visible = sum(1 << j for j, c in enumerate(covers) if not c & ~occupied)
        projected = {}
        for y, word in dp.items():
            key = y & visible
            if key not in projected or rank(word) < rank(projected[key]):
                projected[key] = word
        for y in range(256):
            word = projected[y & visible]
            delta = ((word & ~p) ^ old[y]) | p
            if delta != p:
                changes += 1
            cluster = p
            while True:
                more = cluster
                for k in range(i, n):
                    if (cluster >> k) & 1:
                        more |= neighbors[k] & delta
                if more == cluster:
                    break
                cluster = more
            assert cluster == delta
            # 全 syndrome 均有权至多 k 的见证。取 b0=10k+1，避免密度事件。
            f_size = y.bit_count()
            assert delta.bit_count() <= max(1, 10*f_size+1)
            largest = max(largest, delta.bit_count())
            old[y] = word
    assert len(dp) == 256 and changes > 0 and largest > 1
    assert all(word == dp[y] for y, word in enumerate(old))
    print(f"prefix optimum: {256*n} states, {changes} nontrivial changes, "
          f"largest connected update {largest}")


def matrix_product(a, b):
    # 去掉首项为零的块，所有运算保持整数。
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            if any(row) else [0]*len(b[0]) for row in a]


def inner(a, b):
    return sum(x*y for i, j in zip(a, b) for x, y in zip(i, j))


def wilson():
    # 一个空间顶点，三条绕圈，Q_8 基本表示。每面权 f=2^(1+Re g)。
    n = 64
    configs = list(product(range(4), repeat=3))
    mag = [2**sum(mul(Q[x[i]], Q[x[j]]) == mul(Q[x[j]], Q[x[i]])
                  for i in range(3) for j in range(i)) for x in configs]
    # 三根电面的求和与差。以全时间键 Q_8 求和作 Gauss 平均。
    elem = {}
    for x, y, h in product(range(4), range(4), range(8)):
        z = mul(Q[x], conjugate(Q[h], inv(Q[y])))[0]
        u, v = 2**(1+z), 2**(1-z)
        elem[x, y, h] = (u+v, u-v)
    blocks = []
    for bits in product(range(2), repeat=3):
        rows = []
        for i, x in enumerate(configs):
            row = []
            for j, y in enumerate(configs):
                value = sum(elem[x[0], y[0], h][bits[0]]
                            * elem[x[1], y[1], h][bits[1]]
                            * elem[x[2], y[2], h][bits[2]] for h in range(8))
                row.append(mag[i]*mag[j]*value)
            rows.append(row)
        assert rows == [list(col) for col in zip(*rows)]
        blocks.append(rows)
    # 独立整和，抽取直接 Gauss 核，核对八份中心 Fourier 块。
    for i, j in ((0, 0), (7, 7), (32, 37), (25, 43), (63, 63)):
        for z0 in range(8):
            val = 0
            for h in Q:
                term = mag[i]*mag[j]
                for r in range(3):
                    x = Q[configs[i][r]]
                    y = Q[configs[j][r]+4*((z0 >> (2-r)) & 1)]
                    term *= 2**(1+mul(x, conjugate(h, inv(y)))[0])
                val += term
            fourier = sum((-1)**((z0 & z).bit_count())*w[i][j]
                          for z, w in enumerate(blocks))
            assert fourier == 8*val
    numer1 = [[0]*n for _ in range(n)]
    numer2 = [[0]*n for _ in range(n)]
    z2 = z4 = z33 = z64 = 0
    for k, w in enumerate(blocks):
        w2 = matrix_product(w, w)
        w32 = w2
        for _ in range(4):
            w32 = matrix_product(w32, w32)
        z2 += inner(w, w)
        z4 += inner(w2, w2)
        z33 += inner(w, w32)
        z64 += inner(w32, w32)
        if k == 0:
            assert all(a > 0 for row in w for a in row)
            neutral = (z2, z4, z33, z64)
            a = [[isqrt(x*x) for x in row] for row in w]
            b = [[isqrt(x*x) for x in row] for row in w32]
            a2 = matrix_product(a, a)
            assert inner(a2, a2) == z4 and inner(a, b) == z33
            # 一电步完整带，圆长 4 与 8。S_ij = sqrt(W_ij (W^3)_ij)。
            w3 = matrix_product(w2, w)
            scale = 2**32
            hi = [[isqrt(u*v*scale*scale)+1 for u, v in zip(r, s)]
                  for r, s in zip(w, w3)]
            wh = matrix_product(w, hi)
            assert inner(wh, list(zip(*wh))) < inner(w3, w3)*scale**2
        for i in range(n):
            for j in range(n):
                numer1[i][j] += w[i][j]**2
                numer2[i][j] += w32[i][j]**2
    assert sum(map(sum, numer1)) == z2 and sum(map(sum, numer2)) == z64
    # 逐格读相对的三位，真普通核为非负整数，平凡块可由其和恢复。
    signs = [[(-1)**((chi & z).bit_count()) for chi in range(8)] for z in range(8)]
    for i in range(n):
        for j in range(n):
            entries = [sum(w[i][j]*sign for w, sign in zip(blocks, row)) for row in signs]
            assert min(entries) > 0 and all(u % 8 == 0 for u in entries)
            assert sum(entries) == 8*blocks[0][i][j]
            assert sum(u*u for u in entries) == 8*numer1[i][j]
    # 普通只读伴随类时，未除 Z 的两片圆概率由 Parseval 给出。
    # 向下取平方根，严格比较 Tr A^4 及两个圆的亲和度。
    scale = 2**32
    low1, low2 = ([[isqrt(u*scale**2) for u in row] for row in num]
                  for num in (numer1, numer2))
    m = matrix_product(low1, low1)
    h_lower = inner(m, m)
    f_lower = inner(low1, low2)
    assert 2*h_lower > 3*z4*scale**4
    assert 100*f_lower > 111*z33*scale**2
    assert z2*z2 > z4 and z33*z33 < z2*z64
    assert F(neutral[1], neutral[0]**2) > F(z4, z2*z2)
    print("Q8 shape 1^3 exact Fourier and vacuum-cancelling checks OK")
    print(f"neutral purity {neutral[1]/neutral[0]**2:.9f}, ordinary {z4/z2**2:.9f}")
    print(f"omitting centre labels, H relative excess lower bound "
          f"{(h_lower-z4*scale**4)/(z4*scale**4):.6g} relative (rounded)")
    print(f"omitting centre labels, F relative excess lower bound "
          f"{(f_lower-z33*scale**2)/(z33*scale**2):.6g} relative (rounded)")


def bounded_tests():
    # q = raw^2/Z。仅测三份记录律的归一与验收方向，无 Wilson 动力学输入。
    raw = {(a, b, z): (1+2*a+2*b+3*a*b+z*z) % 7
           for a, b, z in product(range(2), range(2), range(8))}
    total = sum(v*v for v in raw.values())
    c = [[sum(raw[a, b, z] for z in range(8)) for b in range(2)] for a in range(2)]
    r = F(inner(c, c), 8*total)
    c2 = matrix_product(c, c)
    n4 = F(inner(c2, c2), 64*total**2)
    num = den = tp = tq = ts = score = 0
    buckets = {}
    for a, b, u, v in product(range(2), repeat=4):
        for i, j, k, l in product(range(8), repeat=4):
            x = raw[a, b, i]*raw[u, v, k]
            y = raw[b, u, j]*raw[v, a, l]
            z = raw[a, b, j]*raw[u, v, l]
            num += x*y
            den += x*z
            tp += x*x
            tq += y*y
            ts += z*z
            # 一次最有利的反标号保测更新，成功总质量 min(P,Q)。
            score += min(x*x, y*y)
            buckets[x, z] = buckets.get((x, z), 0) + 1
    base = 64*total**2
    assert tp == tq == ts == base
    assert F(num, base) == n4 and F(den, base) == r*r
    assert score <= num and F(1, 8) <= r <= 1
    for cap in (1, 2, 5, 25, 100):
        val = F(0)
        for (x, z), count in buckets.items():
            trial = F(cap) if x == 0 else max(F(1, cap), min(F(cap), F(z, x)))
            val += count*(x*x*trial+z*z/trial)/2
        assert den <= val <= den + F(base, cap)
        assert score-F(29, 49)*val <= num-F(29, 49)*den
    print("three-bit Fourier weights and bounded tests: 65536 records OK")


def shift_test():
    # 精确的有限秩平移模型，八个半移，零点能量由首根 27 给出。
    roots = [3**(3-j.bit_count()) for j in range(8)]
    order = (5, 1, 2, 7, 4, 0, 3, 6)
    w = [[2**(3-(i ^ j).bit_count()) for j in order] for i in order]
    raw = inner(w, w)
    shifts = []
    for g in range(8):
        moved = [[2**(3-(i ^ j ^ g).bit_count()) for j in order] for i in order]
        hit = inner(w, moved)
        moment = sum((-1)**((g & j).bit_count())*r*r for j, r in enumerate(roots))
        assert hit == moment > 0
        shifts.append(hit)
    w2 = matrix_product(w, w)
    purity = F(inner(w2, w2), raw*raw)
    odd = 1-F(sum(shifts), 8*raw)
    assert odd == 1-F(roots[0]**2, raw)
    assert F(raw-roots[0]**2, roots[0]**2) <= odd/purity
    w32 = w2
    for _ in range(4):
        w32 = matrix_product(w32, w32)
    f2 = F(inner(w, w32)**2, raw*inner(w32, w32))
    assert f2 == F(sum(r**33 for r in roots)**2, raw*sum(r**64 for r in roots))
    assert purity <= f2 < 1
    print("eight translations, mass of odd modes and 32-fold overlap OK")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请勿用 -O，复算使用断言。")
    algebra()
    cochains()
    prefix_test()
    wilson()
    bounded_tests()
    shift_test()

