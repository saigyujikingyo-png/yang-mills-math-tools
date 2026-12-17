"""FL 的独立小格检查，只用标准库。"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, exp, isclose, log, pi, sqrt
from pathlib import Path
import cmath
import re


def verify_text():
    src = Path(__file__).resolve().parent / "README.md"
    md = src.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{FL([0-9]+)\}", md)
    assert list(map(int, tags)) == list(range(1, len(tags) + 1))
    assert len(tags) == 57
    links = re.findall(r"\]\(([^()]+\.md)(?:#[^()]*)?\)", md)
    for path in links:
        assert (src.parent / path).is_file(), path
    print(f"式号 FL1–{len(tags)}，本地链接 {len(links)} 处")


def verify_exponents():
    for alpha in [Q(0), Q(1, 4), Q(1, 2), Q(13, 20), Q(2, 3)]:
        g = (4 + alpha) / 7
        assert 3*g == 4*(1-g) + alpha
        assert 3*g <= 2 and (3*g == 2) == (alpha == Q(2, 3))
    for t in (1, 2, 3, 5, 13):
        eigen = [Q(3, 4), Q(1, 3), Q(1, 17)]
        def z(n):
            return sum(s**n for s in eigen)
        theta = z(4*t) / z(2*t)
        la = max(eigen)
        assert 1 <= la**(2*t)/theta <= z(2*t)/la**(2*t)
    for a, pieces, blocks, bits in product((1, 2, 7), (1, 2, 5), (1, 3, 9), (6, 13)):
        h = Q(1, 2**bits)
        r = (3*a*h)**pieces
        assert h*(2*a+h) <= 3*a*h <= 1
        assert (a*a+r)**blocks-a**(2*blocks) <= (2*a*a)**blocks*r
    # FL12 的余步和四次换轴，每次保留 8 条完整短弧。
    for length in ((1000, 2031, 1109, 1097), (80, 99, 89, 83)):
        side = 80
        d = Q(11)
        for j, n in enumerate(length):
            q = 2*(n//(side//4))
            assert q >= 8 and Q(8, q) <= Q(5*side, 4*n)
            future = Q(1)
            for other in length[j+1:]:
                future *= Q(other, side)
            d = Q(8, q)*d + future
        assert d <= (1 + Q(5, 4) + Q(5, 4)**2 + Q(5, 4)**3
                     + 11*Q(5, 4)**4)
    for m in (9, 20, 40):
        q0, p0 = exp(-m)/m, 1/m
        kl = p0*m+(1-p0)*log((1-p0)/(1-q0))
        assert 0 < kl <= 1 and p0**2/q0 > exp(m)/m * .99999
    print("AX3 的四轴余步缩放、AX31–35 标尺与误差、FL2 位费和稀点例通过")


def marginal(table, indices):
    out = defaultdict(Q)
    for key, weight in table.items():
        out[tuple(key[i] for i in indices)] += weight
    return dict(out)


def kl(p, q):
    return sum(float(p[x])*log(p[x]/q[x]) for x in p if p[x])


def entropy(p):
    return -sum(float(v)*log(v) for v in p.values() if v)


def tiny_ring(length):
    # 两层有限玩具。上层二自旋一胞，同一个种子同时影响相邻两条粗边。
    m = length // 2
    rows = {}
    for f in product((0, 1), repeat=length):
        w = 2**sum(f[i] == f[i-1] for i in range(length))
        for seed in product((0, 1), repeat=m):
            b = tuple(4*f[2*i]+2*f[2*i+1]+seed[i] for i in range(m))
            p = tuple(f[2*i] ^ f[2*i+1] ^ seed[i] ^ seed[(i+1)%m] for i in range(m))
            for v in product((0, 1), repeat=m):
                rows[v+b] = w*3**sum(x == y for x, y in zip(v, p))
    norm = sum(rows.values())
    return {k: Q(w, norm) for k, w in rows.items()}


def verify_proposal():
    p, ref = tiny_ring(6), tiny_ring(4)
    # 实际记录由底层 V 和整胞构成。每一批使用同一小圆的真实条件。
    proposal = {v: Q(1, 8) for v in product((0, 1), repeat=3)}
    true_v = marginal(p, (0, 1, 2))
    total = kl(true_v, proposal)
    deposits = []
    for j in range(3):
        idx = (j, (j-1) % 3) + ((3+j-1,) if j else ())
        small = (0, 1) + ((3,) if j else ())
        joint = marginal(ref, small+(2,))
        cond = marginal(ref, small)
        pu = marginal(p, idx+(3+j,))
        px = marginal(p, idx)
        pp = marginal(p, tuple(range(3+j)))
        ppj = marginal(p, tuple(range(4+j)))
        information = entropy(pu)-entropy(px)-entropy(ppj)+entropy(pp)
        drift = kl(pu, joint)-kl(px, cond)
        assert information > -1e-10 and drift > -1e-10
        total += information + drift
        deposits.append(information + drift)
        new_rows = {}
        for past, w in proposal.items():
            x = tuple(past[i] for i in idx)
            for u in range(8):
                new_rows[past+(u,)] = w*joint[x+(u,)]/cond[x]
        proposal = new_rows
    assert sum(proposal.values()) == 1
    exact = kl(p, proposal)
    assert abs(total-exact) < 1e-10 and min(deposits) >= -1e-10
    # FL22 的条件拼接方向，补边时不能随意把分母当成常数。
    base = {k: w*(2 if k[2] == 0 else 1) for k, w in ref.items()}
    den = sum(base.values())
    alt = {k: w/den for k, w in base.items()}
    j = (0, 1, 3)
    ro, ao = marginal(ref, j), marginal(alt, j)
    outer = marginal(p, (2, 1, 4))
    lhs = sum(float(outer[x])*log(ro[x]/ao[x]) for x in outer)
    def mixed_expectation(mid, marginal_mid):
        res = 0.0
        for k in mid:
            x = tuple(k[i] for i in j)
            res += float(outer[x]*mid[k]/marginal_mid[x])*log(ref[k]/alt[k])
        return res
    assert mixed_expectation(alt, ao) < lhs < mixed_expectation(ref, ro)
    # 截断的尾质量和均值，按正向 KL 支付。
    for cap in (2, 3, 4, 9, 21):
        loss = sum((max(Q(0), p[x]-cap*proposal[x]) for x in p), Q(0))
        assert float(loss) <= (exact+exp(-1))/log(cap)
    print(f"有限双层环 {len(p)} 项，FL18 的正向散度 {exact:.10f}，条件拼接方向通过")


def verify_marks():
    # 非零磁图的补偿角色，余类保留半整数位移与电标记。
    lengths = (4, 3, 2)
    mu = (2, 5, 2)
    def bit(a, b):
        return (a & b).bit_count() % 2
    def phase(c, e, shift):
        a, n = c
        angle = sum(Q((2*r+bit(a, row))*t, 2*l)
                    for r, row, t, l in zip(n, mu, shift, lengths))
        return (-1)**bit(a, e)*cmath.exp(2j*pi*float(angle))
    coords = list(product(*(range(l) for l in lengths)))
    labels = [(a, n) for a in range(8) for n in coords]
    table = {labels[0]: [Q(1, 2), Q(1, 9)],
             labels[31]: [Q(1, 8), Q(1, 8)], labels[-1]: [Q(1, 24)]}
    for c in labels:
        for i in range(3):
            shift = tuple(int(i == j)*l for j, l in enumerate(lengths))
            assert abs(phase(c, 0, shift)-phase(c, mu[i], (0, 0, 0))) < 1e-12
    mat = [[phase(c, e, h) for e, h in labels] for c in labels]
    for r in (1, 2, 3, 8):
        col = [float(sum(w**r for w in table.get(c, []))) for c in labels]
        traces = [sum(x*y for x, y in zip(row, col)) for row in zip(*mat)]
        fac = len(labels)
        for i, row in enumerate(mat):
            assert abs(sum(x.conjugate()*y for x, y in zip(row, traces))/fac-col[i]) < 1e-12
    # 按余类保序的阈值积分及 Bernstein 误差。
    for p, q in [([.7, .16, .14], [.6, .2, .1, .09]),
                 ([.9, .05, .05], [.9, .049, .049]),
                 ([.5, .5], [.4, .15, .08, .01, .01])]:
        cuts = sorted(set(p+q+[0., 1.]))
        def f(v):
            res = 0.
            for left, right in zip(cuts, cuts[1:]):
                c = sum(x > left for x in p)-sum(x > left for x in q)
                res += max(0., min(right, v)-left)*((c > 0)-(c < 0))
            return res
        distance = sum(abs(x-y) for x, y in zip(p+[0]*len(q), q+[0]*len(p)))
        assert abs(distance-sum(map(f, p))+sum(map(f, q))) < 1e-12
        for degree in (1, 2, 7, 20):
            for i in range(31):
                t = i/30
                b = sum(f(j/degree)*comb(degree, j)*t**j*(1-t)**(degree-j)
                        for j in range(degree+1))
                assert abs(b-f(t)) <= sqrt(t/degree)+1e-12
        for r in (2, 4, 7, 13):
            den = sum(t**r for t in p)**(1/(r-1))
            assert den <= max(p)+1e-12
            assert max(p[1:]) / max(p) <= sum(t**r for t in p[1:])**(1/r)/den+1e-12
    print(f"磁图 {len(labels)} 个余类的四个幂和、FL28 与 FL30 通过")


def verify_arc_transport():
    # 正转移首根为 3，另一根为 1。长圆留三步空档，九份弧的测试各不相同。
    def ring(n):
        z = 3**n+1
        return {v: Q(2**sum(v[i] == v[i-1] for i in range(n)), z)
                for v in product((0, 1), repeat=n)}
    p, short = ring(12), ring(8)
    arcs = (0, 1, 2, 4, 5, 6, 7, 9, 10)
    def tilt(v):
        return 1 + v[3] + v[4]*v[8] + sum((i+1)*v[i]*(1-v[i+1]) for i in arcs)
    z = sum(w*tilt(v) for v, w in p.items())
    nu = {v: w*tilt(v)/z for v, w in p.items()}
    ref = marginal(short, (0, 1))
    marginals = [marginal(nu, (i, i+1)) for i in arcs]
    d = sum(kl(m, ref) for m in marginals)
    assert len(set(m[0, 1] for m in marginals)) > 1
    assert d <= 8*kl(nu, p) + len(arcs)*log(1+3**-8)
    def f(i, a, b):
        return Q(5 + (i+1)*a + (2+i%3)*b, 9)
    def weight(v):
        val = Q(1)
        for i in arcs:
            val *= f(i, v[i], v[i+1])
        return val
    lhs = sum(mass*weight(v) for v, mass in p.items())**8
    rhs = Q(1)
    for i in arcs:
        rhs *= (1+Q(1, 3**8))*sum(ref[a, b]*f(i, a, b)**8 for a, b in ref)
    assert lhs <= rhs
    # FL45 的全局倾斜，两个同色中心在参考下给定其余自旋就独立。
    centers = (2, 6)
    exterior = tuple(i for i in range(12) if i not in centers)
    hc = entropy(nu)-entropy(marginal(nu, exterior))
    hlocal = sum(entropy(marginal(nu, (i-1, i, i+1))) -
                 entropy(marginal(nu, (i-1, i+1))) for i in centers)
    assert -1e-10 <= hlocal-hc <= kl(nu, p)+1e-10
    print("FL43 九份异质弧的有理矩、非对称倾斜与 FL45 同色分离通过")


# 一份三维空间每轴各一格、时间 k=4 的四维真 Wilson 例。
# 单项式用重复的实坐标号作幂次，四元数编号依次 4*i+[0,1,2,3]。
ONE = {(): Q(1)}


def add(*polys):
    r = defaultdict(Q)
    for p in polys:
        for a, b in p.items():
            r[a] += b
    return {a: b for a, b in r.items() if b}


def mul(p, q):
    r = defaultdict(Q)
    for a, b in p.items():
        for c, d in q.items():
            r[tuple(sorted(a+c))] += b*d
    return {a: b for a, b in r.items() if b}


def scalar(v, p):
    return {a: v*b for a, b in p.items() if v*b}


def variable(i, j):
    return {(4*i+j,): Q(1)}


def inner(i, j):
    return add(*(mul(variable(i, a), variable(j, a)) for a in range(1, 4)))


def commutator(i, j):
    vij = inner(i, j)
    return add(ONE, scalar(-2, mul(inner(i, i), inner(j, j))),
               scalar(2, mul(vij, vij)))


@lru_cache(None)
def even_moment(a):
    counts = [0]*12
    for x in a:
        counts[x] += 1
    if any(c % 2 for c in counts):
        return Q(0)
    num, den = 1, 1
    for start in range(0, 12, 4):
        cs = counts[start:start+4]
        for c in cs:
            for i in range(1, c, 2):
                num *= i
        for i in range(4, 4+sum(cs), 2):
            den *= i
    return Q(num, den)


def integrate(p):
    return sum((b*even_moment(a) for a, b in p.items()), Q(0))


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col) if x and y) for col in cols] for row in a]


def power(a, n):
    if n == 1:
        return a
    z = power(a, n//2)
    z = mm(z, z)
    return mm(z, a) if n % 2 else z


def gram_table(beta, mu):
    flags = list(combinations(range(3), 2))
    mag = add(*(scalar((-1)**((mu >> l) & 1), commutator(i, j))
                for l, (i, j) in enumerate(flags)))
    mag2 = add(ONE, scalar(beta, mag), scalar(beta**2/2, mul(mag, mag)))
    coords = [variable(i, 0) for i in range(3)]
    # 高斯投影以后的二次电核，xy 与 v·w 项都要计入。
    basis = [(0, Q(1), ONE)] + [(1 << i, beta, coords[i]) for i in range(3)]
    for i in range(3):
        for j in range(i+1):
            mask = (1 << i) ^ (1 << j)
            coef = beta**2/(2 if i == j else 1)
            basis.extend([(mask, coef, mul(coords[i], coords[j])),
                          (mask, coef/3, inner(i, j))])
    matrix = [[Q(0)]*len(basis) for _ in basis]
    for i, (s, c, u) in enumerate(basis):
        for j, (t, d, v) in enumerate(basis[:i+1]):
            if s == t:
                z = integrate(mul(mag2, mul(u, v)))
                matrix[i][j], matrix[j][i] = c*z, d*z
    return [s for s, _, _ in basis], matrix


def verify_wilson():
    beta = Q(1, 100)
    assert integrate(commutator(0, 1)) == Q(1, 4)
    # 控制每步真实指数权与二次核的谱误差。全程是有理数。
    h = 3*beta
    eps = h**3/(6*(1-2*h))
    tau = h**3/(6*(1-h)**2)
    assert eps < Q(1, 200000) and tau < Q(1, 200000)
    values = []
    for mu in range(8):
        masks, a = gram_table(beta, mu)
        f = {k: power(a, k) for k in (4, 8, 12)}
        def trace(k, e):
            return sum((-1)**((s & e).bit_count() % 2)*f[k][i][i]
                       for i, s in enumerate(masks))
        for k in f:
            lines = [trace(k, e) for e in range(8)]
            assert all(0 < z <= lines[0] for z in lines)
            for label in range(8):
                d = sum((-1)**((label & e).bit_count() % 2)*z for e, z in enumerate(lines))/8
                assert d == sum(f[k][i][i] for i, s in enumerate(masks) if s == label)
        gamma = trace(12, 0)/trace(4, 0)**3
        t2 = trace(8, 0)/trace(4, 0)**2
        assert t2**2 < gamma < t2 < 1
        # 平凡块所有元素严格为正，Collatz 的上下端。
        ix = [i for i, m in enumerate(masks) if not m]
        g = [[a[i][j] for j in ix] for i in ix]
        assert all(x > 0 for row in g for x in row)
        w = [Q(1)]*len(g)
        for _ in range(5):
            nxt = [sum(c*t for c, t in zip(row, w)) for row in g]
            ratios = [x/y for x, y in zip(nxt, w)]
            w = nxt
        lo, hi = min(ratios), max(ratios)
        low0, up0 = lo/(1+eps), hi/(1-eps) + tau
        e1 = [a[j][j] for j in (1, 2, 3)]
        assert all(masks.count(1 << j) == 1 for j in range(3))
        assert lo > max(e1) and min(e1) > beta**2/(16*(1-h))
        # 第五根起，二次电核有 9 份非零上端，其余总尾迹由 tau 支付。
        other = beta**2/(16*(1-h)**2) + tau
        assert min(e1)/(1+eps) > other
        def weight_bounds(r):
            lower = sum((x/((1+eps)*up0))**r for x in e1)
            upper = (sum((x/(1-eps)+tau)**r for x in e1)+9*other**r+tau**r)/low0**r
            return lower, upper
        lo4, hi4 = weight_bounds(4)
        lo8, hi8 = weight_bounds(8)
        lo12, hi12 = weight_bounds(12)
        gmin, gmax = (1+lo12)/(1+hi4)**3, (1+hi12)/(1+lo4)**3
        t2min, t2max = (1+lo8)/(1+hi4)**2, (1+hi8)/(1+lo4)**2
        assert 0 < gmin < gamma < gmax < 1
        assert 0 < t2min < t2 < t2max < 1
        assert gmin > t2max**2
        vmin = (gmin-t2max**2)/t2max**3
        vmax = (gmax-t2min**2)/t2min**3
        values.append((1-gmax, 1-gmin, vmin, vmax))
        if mu == 0:
            assert Q(35856, 10**14) < 1-gmax < 1-gmin < Q(36133, 10**14)
            assert Q(11677, 10**14) < vmin < vmax < Q(12320, 10**14)
            print(f"四维真 Wilson β=1/100，(4,1,1,1)，二次模型 1−T₃ 为 {float(1-gamma):.10e}")
            print(f"普通真 1−T₃ 区间两端约 {float(1-gmax):.10e} 与 {float(1-gmin):.10e}")
            print(f"普通真 V₀ 区间两端约 {float(vmin):.10e} 与 {float(vmax):.10e}")
    print("八份静态磁背景的内归一真区间和二次模型的 64 份电磁闭合通过")
    return values


def verify_nested():
    for depth in (1, 2, 3, 5, 12, 70):
        g = [1-Q(3*a, 3*depth+4) for a in range(depth+1)]
        assert 3*g[-1] == Q(12, 3*depth+4)
        assert all(4*(x-y) == 3*g[-1] for x, y in zip(g, g[1:]))
    for fixed in (0, 1):
        # 祖先 fixed 已知，余下两项先抽 b 再抽 c。
        def prob(coin, b, c):
            p = Q(1+fixed+3*coin, 7)
            q = Q(1+b+2*fixed+coin, 6)
            return (p if b else 1-p)*(q if c else 1-q)
        def weight(b, c):
            return 1+fixed+2*b+4*c+3*b*c
        z = sum(weight(b, c) for b, c in product((0, 1), repeat=2))
        wrong = Q(0)
        for coin in (0, 1):
            check = Q(0)
            for b, c in product((0, 1), repeat=2):
                v = prob(coin, b, c)
                check += v*weight(b, c)/v
                for extra in (0, 1):
                    wrong += v*weight(b, c)/prob(extra, b, c)/4
            assert check == z
        assert wrong != z
    print("FL51 的六组深度、FL53–57 跳过已知父坐标与随机建议的均值通过")


def verify_physics():
    # P3 的极端线性组合，B(v)=b/v，逐边放大费用。
    for y, z, x, m in product((2, 3), (2, 8), (2, 4, 15), (11, 100)):
        c = 1-Q(1, y*y)-Q(1, z*z)
        assert c > 0
        q = 1-c
        A = lambda v: q*v + c/v
        assert x*A(1)-A(x) == c*(x-Q(1, x))
        assert 3*A(1)-A(3) == Q(8, 3)*c
        x0 = Q(2)
        bill = x0 + (m-x0) + Q(m, y)*(m-y) + Q(m*m, y*z)*(m-z)
        assert bill == Q(m**3, y*z)
    for gamma in (1., .3, .025):
        m = 2**22 * exp(1/3)/sqrt(gamma)
        threshold = 4*gamma**1.5/(3*exp(1)*2**66)
        assert isclose(m**3/4*threshold, 1/3)
        assert isclose(-log(gamma)/2+1/3, log(m/2**22))
    t0 = log(2)/32
    for x in (1, 2, 50, 100000):
        r = exp(-2*pi*t0/x)
        assert r > .5 and 0 < (1-r)**3/(1-r**3) < 1
    print("FL33–36 的常数、线性初值和 Maxwell 单光子反查通过")


if __name__ == "__main__":
    verify_text()
    verify_exponents()
    verify_proposal()
    verify_marks()
    verify_arc_transport()
    verify_wilson()
    verify_physics()
    verify_nested()
