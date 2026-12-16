"""第145轮。标准库确定性反查，浮点只用于小表。"""
import itertools as it
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from random import Random

assert __debug__
rng = Random(14512367)


def ints(n, low=1, high=20):
    return [rng.randint(low, high) for _ in range(n)]


def table(w, h):
    return [ints(w) for _ in range(h)]


def prod(x, y):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*y)]
            for row in x]


def transpose(x):
    return list(map(list, zip(*x)))


def project(p, mask):
    q = Counter()
    for state, w in p.items():
        q[tuple(state[i] for i in mask)] += w
    return q


def normalize(p):
    mass = sum(p.values())
    return Counter({i: F(v, mass) for i, v in p.items()})


def tv(p, q):
    return sum(abs(p[k]-q[k]) for k in p.keys() | q.keys())/2


def reordering():
    count = 0
    for n in range(2, 12):
        for _ in range(4):
            target = [ints(4, 0, 15) for j in range(n)]
            actual = [list(row) for row in target]
            for _ in range(n//2):
                actual[rng.randrange(n)][rng.randrange(4)] = rng.randrange(16)
            for col in zip(*actual):
                assert len(col) == n
            ordered = []
            bad = 0
            for i in range(4):
                a = [row[i] for row in actual]
                rng.shuffle(a)
                buckets = defaultdict(list)
                for j, u in enumerate(a):
                    buckets[u].append(j)
                mapping = [-1]*n
                for j, row in enumerate(target):
                    if buckets[row[i]]:
                        mapping[j] = buckets[row[i]].pop()
                missing = list(it.chain.from_iterable(buckets.values()))
                bad += len(missing)
                assert 2*len(missing) == sum(abs(a.count(d)-sum(row[i] == d for row in target))
                                            for d in range(16))
                for j in range(n):
                    if mapping[j] < 0:
                        mapping[j] = missing.pop()
                assert sorted(mapping) == list(range(n))
                ordered.append([a[j] for j in mapping])
            loss = [max(0, 21-sum(row)) for row in zip(*ordered)]
            omega = .19
            avg = sum(math.exp(omega*x) for x in loss)/n
            before = sum(math.exp(omega*max(0, 21-sum(row))) for row in target)/n
            assert avg <= before+bad*math.exp(omega*21)/n+1e-10
            for mask in range(1, 2**n):
                sub = [v for i, v in enumerate(loss) if (mask >> i) & 1]
                assert sum(sub) <= len(sub)/omega*math.log(avg*n/len(sub))+1e-10
                count += 1
    print("SP7–9 配行后全子批", count)


def overlap():
    # 每次按四个墙分别指定秩，m'、e' 各多一位。取模/平方以后才忘掉。
    checks = wins = 0
    for d in (3, 5, 11, 27):
        for repeat in range(9):
            p = Counter()
            for w, i, j in it.product(range(4), range(d), range(d)):
                p[w, i, j] = rng.randint(3, 39)+(i == j)*d**3
            pw = project(p, [0])
            pm, pe = project(p, [0, 1]), project(p, [0, 2])
            for power in (1, 2):
                ranks = ints(4, 1, 3)
                q = Counter()
                for w, r in enumerate(ranks):
                    rr = lambda: [complex(rng.randint(-8, 8), rng.randint(-6, 6))
                                  for _ in range(r)]
                    left, right = [rr() for _ in range(2*d)], [rr() for _ in range(2*d)]
                    for i, j in it.product(range(2*d), repeat=2):
                        amp = sum(u*v for u, v in zip(left[i], right[j]))
                        q[w, i//2, j//2] += abs(amp)**power
                for threshold in range(1, d+2):
                    hit, true = 0., 0
                    for key, v in p.items():
                        w, i, j = key
                        if v*pw[(w,)] > ranks[w]*threshold*pm[w, i]*pe[w, j]:
                            hit += math.sqrt(v*q[key])
                            true += v
                    assert hit**2*threshold <= sum(q.values())*sum(p.values())*(1+2e-12)
                    wins += true > 0
                    checks += 1
    for d in range(2, 25):
        # 对角复制的联合展平恰 d 个不同的非零单项，每个单室相同
        p = {tuple([v]*8): 1 for v in range(d)}
        assert len(project(p, [0, 3])) == len(project(p, [0, 2, 4, 6])) == d
        assert d**4 > d
    # 先忘掉会发生相消，导致不同的共同重叠
    q = Counter({(0, 0): 1, (0, 1): -1})
    assert project(q, [0])[0] == 0 and sum(abs(v) for v in q.values()) == 2
    assert wins > 500
    print("SP10–14 复列绝对值与辅助纯化", checks, "非空高分事件", wins)

def placements():
    rho = 8
    def dist(x, y):
        return abs((x-y+256) % 512-256)
    cnt = 0
    for k in range(5, 21):
        u = 2**k
        n = 2**(4*k-10)
        assert (16*u//64)**4 == 4*n
        assert F(n, 8*(16*u)**4) == F(1, 2**29)
    pts = range(0, 512, 32)
    for _ in range(600):
        x = ints(rng.randrange(2, 60), 0, 511)
        diameter = max(dist(v, u) for v in x for u in x)
        lengths = []
        for j in pts:
            vals = [min(rho, dist(v, j)) for v in x]
            lengths.append(max(vals)-min(vals))
        hits = sum(any(dist(v, j) < rho for v in x) for j in pts)
        assert sum(lengths) <= hits*min(diameter, rho)
        dists = [min(rho, min(dist(v, j) for j in pts)) for v in x]
        assert max(dists)-min(dists) <= min(diameter, rho)
        assert sum(lengths) <= sum(dist(u, v) for u, v in zip(x, x[1:]))
        cnt += 1
    print("SP15–19 共享割、普通网长和联合割", cnt)


def tree_changes():
    # 反序首次越界检验。原律沿路径投影，每一层的局部律有自己的归一。
    cnt = bad = 0
    for _ in range(40):
        n = 7
        p = normalize({i: w for i, w in enumerate(ints(2**n, 1, 120))})
        q = p
        z = p
        ever = set()
        mass = F()
        depth = F()
        for j in range(1, n+1):
            def marginal(mu):
                h = Counter()
                for k, v in mu.items():
                    h[k >> 1] += v
                return h
            z = marginal(z)
            q_prev = marginal(q)
            target = rng.randrange(len(z))
            q0 = q_prev.copy()
            q0[target] /= 10
            q = normalize(q0)
            mass += 2*tv(q, q_prev)
            ever.update(k for k in p if 2*q[k >> j] < z[k >> j])
            depth += sum(w for k, w in p.items() if 2*q[k >> j] < z[k >> j])
            exc = sum(p[k] for k in ever)
            assert exc <= 2*mass
            bad += depth > exc
            cnt += 1
    print("SP20–21 本地换周期反序检验", cnt, "重复越界", bad)
    assert bad > 0


def positive():
    # 非恒首根的实正整数核，两带的间隔与补弧同时变化。
    cnt = 0
    for d in range(2, 6):
        a = table(d, d)
        k = prod(a, transpose(a))
        pows = [k]
        for _ in range(16):
            pows.append(prod(k, pows[-1]))
        for r, t, g, h in it.product(range(1, 4), range(1, 4), range(1, 5), range(2, 6)):
            total = r+t+g+h
            z = sum(pows[total-1][i][i] for i in range(d))
            u, v, f, b = [pows[i-1] for i in (r, t, g, h)]
            f2, b2 = [pows[i-1] for i in (g+1, h-1)]
            weight = norm = change = 0
            row = [[u[i][j]*math.sqrt(b[i][i]*f[j][j]) for j in range(d)] for i in range(d)]
            col = [[v[i][j]*math.sqrt(f[i][i]*b[j][j]) for j in range(d)] for i in range(d)]
            for i, j, l, m in it.product(range(d), repeat=4):
                x = u[i][j]*f[j][l]*v[l][m]*b[m][i]
                y = u[i][j]*f2[j][l]*v[l][m]*b2[m][i]
                assert x*x <= u[i][j]**2*v[l][m]**2*b[i][i]*f[j][j]*f[l][l]*b[m][m]
                weight += x
                change += abs(x-y)
                norm += row[i][j]*col[l][m]
            assert weight == z and z <= norm*(1+1e-11)
            op = lambda a: max(sum(w) for w in a)
            hs = lambda a: math.sqrt(sum(x*x for r in a for x in r))
            diff = lambda a, b: [[u-v for u, v in zip(r, s)] for r, s in zip(a, b)]
            assert change <= op(u)*op(v)*(hs(diff(f, f2))*hs(b)+hs(f2)*hs(diff(b, b2)))+1e-10
            cnt += 1
    print("SP22–24 两带支配与一格双弧移动", cnt)


def split_tree():
    # 连续分数，逐保留块核和独立单叶核并用。四份叶二元，q 给全 E 后的 P(M|E) 分离。
    cnt = 0
    pairs = list(it.product(range(2), repeat=2))
    for _ in range(15):
        cond = [list(map(lambda x: F(x, 40), ints(2, 3, 36))) for i in range(4)]
        pm = [F(rng.randint(1, 39), 40) for i in range(4)]
        single = [(1-x)*k[0]+x*k[1] for x, k in zip(pm, cond)]
        left = normalize({p: w for p, w in zip(pairs, ints(4))})
        pe = {}
        for e in it.product(range(2), repeat=4):
            pe[e] = left[e[:2]]*math.prod(pm[j] if e[j] else 1-pm[j] for j in (2, 3))
        phi = normalize(dict(zip(pe, ints(16))))
        val = F()
        for e, weight in pe.items():
            for m, y in phi.items():
                rates = [cond[i][e[i]] if m[i] else 1-cond[i][e[i]] for i in range(4)]
                denom = [single[i] if m[i] else 1-single[i] for i in range(4)]
                score = math.prod(max(F(1), rates[i]/denom[i]) for i in (2, 3))
                val += weight*math.prod(rates)*score*y/math.prod(rates)
                cnt += 1
        assert 1 <= val <= 4
    print("SP26–28 联合分母与整块保留", cnt)

def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def geom():
    def real_vec():
        a = [rng.random()*2-1 for j in range(4)]
        n = math.hypot(*a)
        return tuple(x/n for x in a)
    one = (1, 0, 0, 0)
    def unit(x):
        return math.dist(x, one)
    checks = 0
    for beta in (.1, 1, 2.299188, 2.510363, 10, 100, 1e3):
        delta = 1/(8*math.sqrt(1+beta))
        for _ in range(80):
            x = [real_vec() for j in range(3)]
            a = mul(mul(x[0], x[1]), x[2])
            x.append(real_vec() if _ % 2 == 1 else (a[0], -a[1], -a[2], -a[3]))
            u = mul(a, x[-1])
            z = beta*unit(u)**2/2
            w = 0
            prev = 2
            for j in range(14):
                h = delta*2**(-j)
                q = one
                for v in x:
                    trunc = [h*math.floor(c/h) for c in v]
                    q = mul(q, trunc)
                assert math.dist(q, u) <= 16*h
                prev = min(prev, unit(q)+16*h)
                price = beta*prev**2/2
                assert price >= z-1e-11
                m = math.exp(z-price)
                assert w <= m+1e-12 and m <= 1+1e-11
                assert 1-m <= 2**(-j)*8*(1+math.sqrt(z))
                w = m
                checks += 1
    print("FN1–3、7 四元数面价增量", checks)


def discrete():
    # 两张共边面的有理微模型，每个 xi=(粗号,未报码)，底均匀。
    # 面权为 1 + [四粗号奇偶] + [四整号之和为 0 模 3]。
    # 每条边的记录包含所在各面的层号，粗->细。J=0,1,2 三层。
    sites = ((0, 1, 2, 3), (3, 4, 5, 6))
    def inc(v, f):
        return (1, sum(v[q]//2 for q in f) % 2, int(sum(v[q] for q in f) % 3 == 0))
    def report(v, j):
        def edge(i):
            seq = tuple(j[b] for b, f in enumerate(sites) if i in f)
            return (seq, v[i]//(2**(2-max(seq))))
        return tuple(edge(i) for i in range(7))
    out = Counter()
    mass = 0
    for v in it.product(range(4), repeat=7):
        vals = [inc(v, f) for f in sites]
        mass += math.prod(sum(z) for z in vals)
        for z in it.product(range(3), repeat=2):
            if vals[0][z[0]]*vals[1][z[1]]:
                out[report(v, z)] += 1
    assert sum(out.values()) == mass
    for code, w in out.items():
        assert w == math.prod(2**(2-max(seq)) for seq, _ in code)
    def check_cond(q):
        left = project(q, (0, 1, 2, 3))
        right = project(q, (3, 4, 5, 6))
        wall = project(q, (3,))
        return sum(m*wall[(code[3],)] != left[code[:4]]*right[code[3:]] for code, m in q.items())
    assert check_cond(out) == 0
    bad = Counter()
    collapsed = Counter()
    for code, w in out.items():
        reduced = code[:3]+(((max(code[3][0]),), code[3][1]),)+code[4:]
        bad[reduced] += w
        clipped = tuple(x if max(x[0]) < 2 else None for x in code)
        collapsed[clipped] += w
    violations = check_cond(bad)
    assert violations > 0 and check_cond(collapsed) > 0
    n = 0
    for mask in [(0, 1, 2, 3, 4, 5, 6), (3,), (5, 6), (1, 2, 3)]:
        a, b = project(out, mask), project(collapsed, mask)
        for code in b:
            if None not in code:
                assert a[code] == b[code]
                n += 1
    print("FN4–9 完整记录", len(out), "成功边缘", n, "只存最大层号的条件反例", violations)


if __name__ == "__main__":
    reordering()
    overlap()
    placements()
    tree_changes()
    positive()
    split_tree()
    geom()
    discrete()
    print("SP 与 FN 有限反查通过")
