"""DO 第 152 轮。离线有限检验。无需读取历史文件或场样本。"""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
import numpy as np

assert __debug__, "请勿关闭断言"


def rank2(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length()
            if bit in pivots:
                row ^= pivots[bit]
            else:
                pivots[bit] = row
                break
    return len(pivots)


def extension(i, erase=False):
    # 改用开胞中点的半格单位。横向按周期，时间只取短段。
    xs = {0, 16}
    for j in range(i):
        for d in ((-3, 3) if j == i-1 else (-3, -2, -1, 1, 2, 3)):
            xs.add((8*j+d) % 32)
    x = sorted(xs)
    blocks = [list(range(-3, 4)), x, x, x]
    sizes = list(map(len, blocks))

    def shift(v, d):
        u = list(v)
        u[d] = (v[d]+1) % sizes[d]
        return tuple(u)

    def member(v, dirs):
        y = []
        for d, seq in enumerate(blocks):
            a = seq[v[d]]
            b = a
            if d in dirs:
                b = seq[v[d]+1] if v[d]+1 < len(seq) else seq[0]+32
            y.append(a+b)
        ds = [min(abs((p-16*j+32) % 64-32) for p in y[1:]) for j in range(i)]
        given = (not erase) and max(ds) <= 6
        m = max([abs(y[0])] + ds[:-1])
        return (given, given or 2 <= m <= 4, given or m <= 4)

    vertices = list(product(*map(range, sizes)))
    loc = {v: j for j, v in enumerate(vertices)}
    edges = [[], []]
    fixed = []
    for v in vertices:
        for d in range(4):
            if d == 0 and v[0] == sizes[0]-1:
                continue
            given, k, t = member(v, (d,))
            if given:
                fixed.append((v, d))
            else:
                if k:
                    edges[0].append((v, d))
                if t:
                    edges[1].append((v, d))
    idx = {e: j for j, e in enumerate(edges[0])}
    for e in edges[1]:
        if e not in idx:
            idx[e] = len(idx)
    n = len(edges[0])
    faces = [[], []]
    for v in vertices:
        for d, j in combinations(range(4), 2):
            if d == 0 and v[0] == sizes[0]-1:
                continue
            given, k, t = member(v, (d, j))
            if given or not t:
                continue
            rim = ((v, d), (v, j), (shift(v, d), j), (shift(v, j), d))
            row = sum(1 << idx[e] for e in rim if e in idx)
            assert all(e in idx or member(e[0], (e[1],))[0] for e in rim)
            faces[1].append(row)
            if k:
                assert row.bit_length() <= n
                faces[0].append(row)
    ranks = [rank2(f) for f in faces]
    extra = rank2(row >> n for row in faces[1])

    def vertex_rank(es):
        return rank2((1 << loc[v]) ^ (1 << loc[shift(v, d)]) for v, d in es)
    rd = vertex_rank(fixed)
    dims = [len(es)-r-vertex_rank(es+fixed)+rd for es, r in zip(edges, ranks)]
    return (*dims, ranks[1]-extra-ranks[0], *map(len, edges), *ranks, extra)


def topological_checks():
    for i, dim in enumerate([0, 0, 7, 0], 1):
        row = extension(i)
        assert row[:3] == (dim, dim, 0)
        print("ME10", i, row)
    assert extension(1, True)[2] == 3
    # 同一（非独立）七位平移，名单取并。
    orbits = [{(a ^ j, b ^ j) for j in range(128)}
              for a, b in [(0, 0), (5, 11), (81, 27)]]
    assert all(len(o) == 128 and len({a ^ b for a, b in o}) == 1 for o in orbits)
    # 外侧乘子改变右侧频率，给接口后的左条件期望仍有不变性。
    vals = list(product(range(2), repeat=2))
    h = {}
    for y in vals:
        mass = {(a, b): (5 if a == y[0] else 1)*(3 if b == y[1] else 1)
                for a, b in vals}
        h[y] = F(sum(p*(a^b) for (a, b), p in mass.items()), sum(mass.values()))
    assert all(h[x] == h[1-x[0], 1-x[1]] for x in vals) and len(set(h.values())) == 2
    # 右侧乘子会改变同一个对角轨道内的实际频率。
    freq = {(0, 0): 1, (1, 1): 5}
    assert [F(freq[k], sum(freq.values())) for k in freq] == [F(1, 6), F(5, 6)]
    print("ME11–12", h)


def bridge_check():
    # z 整壁，a,b 内桥，u 外部材料。先列概率，再在整壁换权。
    old, new, tilted = {}, {}, {}
    laws = [[F(1, 3), F(1, 2), F(1, 6)], [F(1, 5), F(2, 5), F(2, 5)]]
    for z, a, b, u in product(range(3), range(2), range(2), range(2)):
        ptr = (z, a, b, u)
        def w(x, y):
            return (3+z*x)*(2+(y == x))*(1+z*y)
        kin = F(w(a, b), sum(w(x, y) for x, y in product(range(2), repeat=2)))
        old[ptr] = laws[0][z]*kin*F(1+u*(z+1), z+3)
        new[ptr] = laws[1][z]*kin*F(1+(1-u)*(z+2), z+4)
        tilted[ptr] = old[ptr]*laws[1][z]/laws[0][z]
    def marg(p, n):
        return {key[:n]: sum(v for j, v in p.items() if j[:n] == key[:n]) for key in p}
    def tv(a, b):
        return sum(abs(a[k]-b[k]) for k in a)/2
    assert all(sum(p.values()) == 1 for p in (old, new, tilted))
    assert tv(old, tilted) == tv(marg(old, 1), marg(new, 1))
    assert marg(tilted, 3) == marg(new, 3)
    assert tv(new, tilted) > 0
    print("ME27g", tv(old, tilted), tv(tilted, new))


def crossing(i, wrong=False, touching=False):
    # 三维笛卡儿积同时枚举每种坐标状态。
    n, gap, r, m, count = 176, 44, 21, 4, 4
    cc = gap*(i-1)
    seq = list(range(cc+r, cc+n-r+1))
    old = list(range(0, cc, gap))
    starts = [1+5*j for j in range(count)]
    mandatory = [{(a+sg*w) % n for a in old for sg in (-1, 1)} for w in starts]
    excluded = set.union(*mandatory)
    grids = [fixed | {v % n for v in seq[1:-1] if v % n not in excluded and v % 8 == s}
             for s, fixed in enumerate(mandatory)]
    assert sum(map(len, grids)) == len(set.union(*grids))
    times = [3+(m*j if touching else j) for j in range(count)]
    if wrong:
        times.reverse()
    # 对时间正盖，臂取全壁作为空间纵管删边以前的上端。
    pos = np.array(seq, dtype=np.int16)
    ds = [np.abs((pos-a+n//2) % n-n//2) for a in old]
    shape = (len(seq),)*3
    masks = np.zeros(shape, dtype=np.int8)
    for a in ds:
        masks = np.maximum(masks, np.minimum(np.minimum(a[:, None, None],
                                                      a[None, :, None]), a[None, None, :]))
    result = []
    for spatial in [False, True]:  # 空间轴等价，核其一并乘三
        d0 = masks[:-1] if spatial else masks
        d1 = masks[1:] if spatial else masks
        xmin, xmax = np.minimum(d0, d1), np.maximum(d0, d1)
        allarms, allcaps = [], []
        for w, grid in zip(starts, grids):
            plane = np.array([v % n in grid for v in seq], dtype=bool)
            tang = plane[None, :, None] | plane[None, None, :]
            if not spatial:
                tang = tang | plane[:, None, None]
            arms = (xmin >= w) & (xmax <= w+m)
            caps = (xmax <= w) & tang
            # 一根横边若仅以一个端点碰给定墙，仍是未给边。
            for arr in (arms, caps):
                arr[:, [0, -1], :] = False
                arr[:, :, [0, -1]] = False
                if not spatial:
                    arr[[0, -1], :, :] = False
            allarms.append(arms)
            allcaps.append(caps)
        total = Counter()
        for t in range(min(times)-1, max(times)+m+1):
            code = np.zeros_like(xmin)
            fired = np.zeros_like(xmin)
            dt = int(not spatial)
            for j, t0 in enumerate(times):
                if t+dt <= t0:
                    fired += allarms[j]
                    code += allarms[j] | allcaps[j] if t == t0 else allarms[j]
                elif t0 <= t and t+dt <= t0+m:
                    code += allcaps[j]
            if not wrong:
                assert np.count_nonzero((code >= 2) & (fired != 0)) == 0
                assert code.max() <= (2 if spatial else 3)
            total.update({j: int(np.count_nonzero(code >= j))*(3 if spatial else 1)
                          for j in range(2, 5)})
        result.append(tuple(total[j] for j in range(2, 5)))
    return result


def corner_check():
    # 交棱模型。时间轴为 0，空间外法线为 1，两个横向管壁都固定。
    n = 5
    verts = list(product(range(-2, n+2), range(-3, 4), range(4), range(4)))
    vset = set(verts)
    def inc(x, d):
        return tuple(v+int(i == d) for i, v in enumerate(x))
    def edge(x, d, stop):
        z = inc(x, d)
        if z[0] <= 0 and x[1] >= 0:
            return 'W'
        if 0 <= x[0] and z[0] <= n and z[1] <= 0:
            if any(x[j] == z[j] and x[j] in ((-3, 0) if j == 1 else (0, 3))
                   for j in (1, 2, 3)):
                return 'W'
            return 'L' if x[0] <= stop else 'R'
        if z[0] <= 0 and z[1] <= 0:
            return 'L'
        return 'R'
    seen = stops = gaps = 0
    for stop in range(1, n-1):
        for v, (i, j) in product(verts, combinations(range(4), 2)):
            if inc(inc(v, i), j) not in vset:
                continue
            types = {edge(w, d, stop) for w, d in ((v, i), (v, j), (inc(v, i), j), (inc(v, j), i))}
            seen += 1
            if {'L', 'R'} <= types:
                stops += 1
                assert i == 0 and v[0] == stop and v[1] <= 0
            if v[0] >= 0 and v[1] >= 0:
                gaps += 1
                assert 'L' not in types
    print("corner", seen, stops, gaps)


def geometry_checks():
    topological_checks()
    bridge_check()
    for ii in range(1, 5):
        nums = crossing(ii)
        assert nums[0][1] > 0 and nums[1][0] > 0
        print("caps", ii, nums)
    for ii in range(1, 5):
        nums = crossing(ii, touching=True)
        assert nums[0][0] == nums[1][1] == 0 and nums[1][0] > 0
        print("touch", ii, nums[1][0])
    bad = crossing(3, True)
    print("wrong order", bad)
    assert bad[1][1] > 0
    corner_check()


def qmul(x, y):
    return np.r_[x[0]*y[0]-x[1:]@y[1:],
                 x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:], y[1:])]


def inv(x):
    return np.r_[x[0], -x[1:]]


def qprod(xs):
    a = np.array([1., 0., 0., 0.])
    for x in xs:
        a = qmul(a, x)
    return a


def group_checks():
    rng = np.random.default_rng(152)
    def quat():
        v = rng.normal(size=4)
        return v/np.linalg.norm(v)
    def move(xs, n, v, t):
        step = np.r_[np.cos(t/n), v*np.sin(t/n)]
        pre = np.array([1., 0., 0., 0.])
        out = []
        for x in xs:
            out.append(qprod([inv(pre), step, pre, x]))
            pre = qmul(pre, x)
        return np.array(out)
    # 面内同时出现多根受移原边，有向逆边不事先线性化。
    max_err = 0
    for n, _ in product((1, 2, 3, 5, 11, 23), range(10)):
        z = np.array([quat() for _ in range(n)])
        v = rng.normal(size=3)
        v = v/np.linalg.norm(v)
        angle = rng.uniform(.02, np.pi)
        tagged = int(min(n, 4))
        other = [quat() for _ in range(4-tagged)]
        def face(xs):
            word = list(xs[:tagged])+other
            return qprod([x if j < 2 else inv(x) for j, x in enumerate(word)])[0]
        left, right = (move(z, n, v, sign*angle) for sign in (-1, 1))
        shift = np.r_[np.cos(angle), v*np.sin(angle)]
        max_err = max(max_err, np.linalg.norm(qprod(right)-qmul(shift, qprod(z))),
                      np.linalg.norm(move(right, n, v, -angle)-z))
        assert abs(face(left)+face(right)-2*face(z)) <= (tagged*angle/n)**2+1e-12
    assert max_err < 1e-11
    print("SU(2)", max_err)


def retraction_checks():
    # 整数格反射兼有向上集合内的短路。
    m = 5
    vs = list(product(range(-m, m+1), repeat=4))
    def rho(v):
        return max(map(abs, v))
    stats = []
    for k in (1, 2, 3):
        def r(v):
            s = -2*min(0, max(v[:k]))
            return tuple(z+s*(i < k) for i, z in enumerate(v))
        im = {x: r(x) for x in vs}
        assert max(Counter(im.values()).values()) <= 2
        steps = 0
        for x, y in im.items():
            assert max(y[:k]) >= 0 and r(y) == y
            assert rho(x) <= 3*rho(y) and rho(y) <= rho(x)
            for d in range(4):
                if x[d] == m:
                    continue
                z = im[tuple(u+int(j == d) for j, u in enumerate(x))]
                assert max(abs(a-b) for a, b in zip(y, z)) <= 3
                assert sum(abs(a-b) for a, b in zip(y, z)) <= 12
                steps += 1
        stats.append(steps)
    print("retractions", stats)


def gaussian_checks():
    n = 4
    vertices = list(product(range(n), repeat=4))
    def inc(v, i):
        return tuple(x+int(i == j) for j, x in enumerate(v))
    edges = [(v, i) for v in vertices for i in range(4) if v[i] < n-1]
    idx = {e: j for j, e in enumerate(edges)}
    faces = [(v, i, j) for v in vertices for i, j in combinations(range(4), 2)
             if v[i] < n-1 and v[j] < n-1]
    mats = np.zeros((len(faces), len(edges)))
    for s, (v, i, j) in enumerate(faces):
        mats[s, [idx[v, i], idx[inc(v, i), j]]] = 1.
        mats[s, [idx[v, j], idx[inc(v, j), i]]] = -1.
    probes = [faces.index(((1, 2, 2, 1), 0, 3)), faces.index(((1, 2, 1, 1), 0, 2))]
    def cov(k, wall, boundary):
        def fixed(v, i):
            w = inc(v, i)
            if boundary and any(j != i and x in (0, n-1) for j, x in enumerate(v)):
                return True
            if k == 0:
                return False
            d0, d1 = min(v[:k]), min(w[:k])
            return (d0 == d1 == 1) if wall else d1 <= 1
        # 固定边两端的势相同。以商图生成森林消去纯梯度零模。
        parent = {x: x for x in vertices}
        def root(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        def join(x, y):
            a, b = root(x), root(y)
            parent[b] = a
            return a != b
        for v, i in edges:
            if fixed(v, i):
                join(v, inc(v, i))
        cols = [idx[v, i] for v, i in edges if not fixed(v, i) and not join(v, inc(v, i))]
        m = mats[:, cols]
        h = m[probes]
        return h@np.linalg.solve(m.T@m, h.T)
    vals = []
    for k in (0, 1, 2, 3):
        aa = cov(k, False, False)
        ab = cov(k, False, True)
        assert np.linalg.eigvalsh(aa-ab).min() >= -1e-11
        assert np.linalg.eigvalsh(ab).min() > 0
        assert np.max(abs(cov(k, True, False)-aa)) < 1e-10
        assert np.max(abs(cov(k, True, True)-ab)) < 1e-10
        vals.append(round(1.5*(np.linalg.slogdet(aa)[1]-np.linalg.slogdet(ab)[1]), 8))
    assert min(vals) > 0
    print("C/W Gaussian CMI", vals)


def two_wings():
    # 真号、两翼及共同独立位。枚举误差的有理数列和非退化谱。
    n = 9
    delta = F(1, 257)
    def joint(g, x, y, shared):
        def kernel(a):
            return (1-delta)*(a == g)+delta/n
        return kernel(x)*kernel(y)/n/2
    tab = {key: joint(*key) for key in product(range(n), range(n), range(n), range(2))}
    assert sum(tab.values()) == 1 and min(tab.values()) > 0
    assert all(sum(p for (g, x, y, z), p in tab.items() if g == i and z == j) == F(1, 2*n)
               for i, j in product(range(n), range(2)))
    b = np.array([[float(n*sum(tab[g, x, y, z] for g, z in product(range(n), range(2))))
                   for x in range(n)] for y in range(n)])
    assert np.max(abs(np.linalg.eigvalsh(b)[:-1]-float((1-delta)**2))) < 1e-12
    print("wings", (1-delta)**2)


def conditional_rank_check():
    # G 经较慢的一次随机化得到 H 的来源。两翼都是后续较小噪声的读数。
    # 用精确条件均值核对 DO8a 的两个不同尺度及 DO10 的矩阵选择。
    n, h = 8, 3
    lam = F(1, 10000)
    gains = []
    for m in [1, 7, 53, 401]:
        # H | Z 是 G 的条件概率向量。输出可读 Z 的两份有噪拷贝。
        def tr(z):
            return np.eye(n)*(1-z)+np.ones((n, n))*z/n
        noise = float(lam/m)
        H = tr(float(lam))
        wing = tr(noise)
        pw = wing@H
        p = np.eye(n)/n
        loss0 = p-H.T@p@H
        loss1 = 2*(H.T@p@H-pw.T@p@pw)
        r = 1-h/n
        cutoff = 200*noise
        assert np.trace(loss0+loss1/cutoff) < r/8
        eig = np.linalg.eigvalsh(p-8*(loss0+loss1/cutoff))
        assert np.count_nonzero(eig > 0) > h
        vals = np.linalg.eigvalsh(wing.T@wing)
        assert np.count_nonzero(vals >= 1-cutoff) > h
        assert abs(vals[0]-float((1-lam/m)**2)) < 1e-13
        gains.append(round(1-vals[0], 11))
    print("DO10 losses", gains)



def tiling_checks():
    # 甲为立方格室。乙的 x 切点随 y 改变，y 切点随 z 改变。
    # 检查无公共分界基本面时，DO7c 把二部图中的圈变成实际共读圈。
    n = 24
    def shift(a, j, t):
        return tuple(x+t*(i == j) for i,x in enumerate(a))
    def sides(x, normal):
        a,b = sorted(set(range(3))-{normal})
        return {(x,a), (x,b), (shift(x,b,1),a), (shift(x,a,1),b)}
    def labels(a):
        x,y,z = a
        return (tuple(v//5 for v in a),
                ((x-2-((y+3)//5 % 2))//5, (y-2-((z+3)//5 % 2))//5, (z-3)//5))
    obs = [set(), set()]
    cubes = {a: labels(a) for a in product(range(n), repeat=3)}
    pieces = {}
    for a, pair in cubes.items():
        pieces.setdefault(pair, set()).add(a)
        for j in range(3):
            b = shift(a, j, 1)
            if b not in cubes:
                continue
            changes = [i for i in range(2) if cubes[b][i] != pair[i]]
            assert len(changes) <= 1
            if changes:
                obs[changes[0]].update(sides(b, j))
    shared = obs[0] & obs[1]
    totals = [sum(d == j for a,d in shared) for j in range(3)]
    assert min(totals) > 0
    examples = set()
    for a in product(range(7, n-6), repeat=3):
        pairs = {cubes[tuple(x-y for x,y in zip(a,b))] for b in product(range(2), repeat=3)}
        # 先剔掉一边，再找连接两端的二部图路径。
        for pair in pairs:
            seen = {(0, pair[0])}
            while True:
                size = len(seen)
                for x,y in pairs-{pair}:
                    if (0,x) in seen or (1,y) in seen:
                        seen.update(((0,x), (1,y)))
                if len(seen) == size:
                    break
            if (1,pair[1]) in seen:
                examples.add(pair)
    assert examples
    lens = []
    for pair in examples:
        border = [set(), set()]
        for a in pieces[pair]:
            for j,t in product(range(3), (-1,1)):
                b = shift(a,j,t)
                if cubes[b] == pair:
                    continue
                i = 0 if cubes[b][0] != pair[0] else 1
                border[i] ^= sides(max(a,b),j)
        assert border[0] == border[1] and border[0] and border[0] <= shared
        odd = set()
        for a,j in border[0]:
            odd ^= {a, shift(a,j,1)}
        assert not odd
        lens.append(len(border[0]))
    print("DO7b-c tiling", totals, len(examples), min(lens), max(lens))


def pinned_rank_checks():
    # 遍历 5 个点的每张图及每个钉集，用相对关联矩阵的秩独立复算 DO28。
    n = 5
    pairs = list(combinations(range(n), 2))
    checked = tight = 0
    for bits in range(1 << len(pairs)):
        E = {frozenset(ab) for j, ab in enumerate(pairs) if (bits >> j) & 1}
        for code in range(1 << n):
            pins = {v for v in range(n) if (code >> v) & 1}
            def nullity(edges):
                return len(edges) - rank2(sum(1 << v for v in edge-pins) for edge in edges)
            r = nullity(E)
            adj = {v: set() for v in range(n)}
            for u, v in E:
                adj[u].add(v)
                adj[v].add(u)
            todo = set(range(n))
            nstar = 0
            while todo:
                comp = {todo.pop()}
                front = list(comp)
                while front:
                    u = front.pop()
                    new = adj[u] & todo
                    todo -= new
                    comp.update(new)
                    front.extend(new)
                nstar += not (comp & pins)
            assert r == len(E) - (n-len(pins)) + nstar
            while True:
                leaf = next((v for v in adj if v not in pins and len(adj[v]) == 1), None)
                if leaf is None:
                    break
                adj[adj[leaf].pop()].remove(leaf)
            active = {frozenset((x,y)) for x in adj for y in adj[x]}
            assert nullity(active) == r
            ends = {v for v in adj if v in pins or len(adj[v]) > 2}
            paths = []
            while active:
                u = next((v for e in active for v in e & ends), None)
                if u is None:
                    u = next(iter(next(iter(active))))
                x, k = u, 0
                while True:
                    e = next(frozenset((x,y)) for y in adj[x] if frozenset((x,y)) in active)
                    active.remove(e)
                    x, = e-{x}
                    k += 1
                    if x == u or x in ends:
                        break
                paths.append(k)
            assert sum(paths) == sum(map(len, adj.values()))//2
            assert len(paths) <= max(0, 3*r-1)
            tight += r > 0 and len(paths) == 3*r-1
            checked += 1
    assert checked == 32768 and tight > 0
    print("DO28 graphs", checked, "tight", tight)


def posterior_checks():
    # 以独立构造的有理数似然核检查 DO30，含有条件通过事件。
    # 每个似然相对于均匀参考在 [1/3, 3] 内。
    n, j = 7, 5
    K = [[F(1, 3*j) + F(1, 3)*int(z in (i % j, (i*i+1) % j))
          for z in range(j)] for i in range(n)]
    assert all(sum(row) == 1 for row in K)
    assert all(F(1,3*j) <= v <= F(3,j) for row in K for v in row)
    ratios = []
    for q in range(1, 1 << n):
        active = [i for i in range(n) if (q >> i) & 1]
        if len(active) < 2:
            continue
        base = [F(2*i+1, sum(2*k+1 for k in active)) for i in active]
        A = np.diag([float(x) for x in base])-np.outer(list(map(float, base)), list(map(float, base)))
        for z in range(j):
            w = [p*K[i][z] for i,p in zip(active,base)]
            post = [p/sum(w) for p in w]
            ratios.append(min(y/x for x,y in zip(base, post)))
            a = list(map(float, post))
            B = np.diag(a)-np.outer(a,a)
            assert np.linalg.eigvalsh(B-A/9).min() >= -1e-12
    assert min(ratios) >= F(1,9)
    print("DO30 posteriors", len(ratios), "minimum", min(ratios))


def adaptive_checks():
    # 按给定读值挑地址，枚举所有原场。和按该地址的固定联合表逐点相等。
    n = 6
    vals = list(product(range(3), repeat=n))
    def route(x):
        i = 1+x[0]
        j = 4+(x[0]+x[i]) % 2
        return x[0], x[i], x[j]
    def addr(y):
        return 0, 1+y[0], 4+(y[0]+y[1]) % 2
    tested = 0
    for z in [0,1]:
        joint = {x: 1+(sum(a*(i+1+z) for i,a in enumerate(x)) % 7) for x in vals}
        tab = Counter()
        for x,w in joint.items():
            tab[route(x)] += w
        assert len(tab) == 27
        for y,p in tab.items():
            ix = addr(y)
            assert p == sum(w for x,w in joint.items() if tuple(x[j] for j in ix) == y)
            tested += 1
    from numpy.polynomial.legendre import leggauss, legvander
    u, w = leggauss(32)
    ts = np.linspace(-1,1,101)
    for d in [1,4,9,15]:
        # 区间长度 1/4，dx = du/8。
        K = (legvander(ts,d)*(4*(2*np.arange(d+1)+1))) @ legvander(u,d).T
        assert np.max(abs(K)) <= 4*(d+1)**2+1e-12
        assert np.max(abs(K @ (legvander(u,d)*w[:,None]/8)-legvander(ts,d))) < 1e-11
    print("DO33-34 paths", tested, "Legendre degrees", (1,4,9,15))


if __name__ == "__main__":
    geometry_checks()
    tiling_checks()
    conditional_rank_check()
    pinned_rank_checks()
    posterior_checks()
    group_checks()
    retraction_checks()
    gaussian_checks()
    two_wings()
    adaptive_checks()
