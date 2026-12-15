"""第 121 轮，只用标准库。有限等式不代替 Wilson 长程上界。"""
from fractions import Fraction as F
from itertools import product
from math import cos, fsum, isclose, log, sin, sqrt
from random import Random


def close(a, b, eps=1e-11):
    assert isclose(a, b, rel_tol=eps, abs_tol=eps), (a, b)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def trans(x):
    return list(zip(*x))


def mm(x, y):
    yt = trans(y)
    return [[dot(row, col) for col in yt] for row in x]


def rows(x):
    return list(map(sum, x))


def hs2(x):
    return sum(dot(row, row) for row in x)


def entropy(v):
    return -fsum(x*log(x) for x in v if x)


def mi(x):
    total = sum(rows(x))
    p = [[v/total for v in row] for row in x]
    return entropy(rows(p))+entropy(rows(trans(p)))-entropy(v for row in p for v in row)


def aggregate(p, first, second):
    out = [[0 for _ in range(max(second)+1)] for _ in range(max(first)+1)]
    for i, u in enumerate(first):
        for j, v in enumerate(second):
            out[u][v] += p[i][j]
    return out


def singular_values(x):
    """对小的实矩阵用对称 Jacobi 旋转。"""
    a = mm(x, trans(x))
    n = len(a)
    for _ in range(80):
        residual = 0.
        for i in range(n):
            for j in range(i):
                b = a[i][j]
                residual = max(residual, abs(b))
                if abs(b) < 1e-15:
                    continue
                d = (a[j][j]-a[i][i])/(2*b)
                t = (1 if d >= 0 else -1)/(abs(d)+sqrt(1+d*d))
                c = 1/sqrt(1+t*t)
                s = t*c
                a[i][i] -= t*b
                a[j][j] += t*b
                a[i][j] = a[j][i] = 0.
                for k in range(n):
                    if k in (i, j):
                        continue
                    u, v = a[k][i], a[k][j]
                    a[i][k] = a[k][i] = c*u-s*v
                    a[j][k] = a[k][j] = s*u+c*v
        if residual < 1e-14:
            break
    assert residual < 1e-12
    return sorted((sqrt(max(a[i][i], 0.)) for i in range(n)), reverse=True)


def correlation(x):
    r, c = rows(x), rows(trans(x))
    return [[u/sqrt(r[i]*c[j]) for j, u in enumerate(row)] for i, row in enumerate(x)]


def nuclear_blocks():
    rng = Random(12120261215)
    sides = range(16)
    y = [i >> 1 for i in sides]
    w = [i % 8 for i in sides]
    for trial in range(48):
        v = [[rng.randrange(1, 10) for _ in range(7)] for _ in sides]
        s = mm(v, trans(v))
        for i in sides:
            s[i][i] += i+trial+1
        trace = sum(s[i][i] for i in sides)
        p = [[a*a for a in row] for row in s]
        z = hs2(s)
        numerator = 0
        information = jensen = 0.
        for u, v in product(range(8), repeat=2):
            block = [[s[2*u+a][v+8*b] for b in range(2)] for a in range(2)]
            norm2 = hs2(block)
            det = block[0][0]*block[1][1]-block[0][1]*block[1][0]
            nuclear2 = norm2+2*abs(det)
            assert nuclear2 >= (block[0][0]+block[1][1])**2
            conditional = mi([[a*a for a in row] for row in block])
            assert conditional <= log(nuclear2/norm2)+1e-12
            information += norm2/z*conditional
            jensen += norm2/z*log(nuclear2/norm2)
            numerator += nuclear2
        remaining = (mi(p)-mi(aggregate(p, y, sides))-mi(aggregate(p, sides, w))
                     +mi(aggregate(p, y, w)))
        close(remaining, information)
        assert information <= mi(p)+1e-12
        assert information <= jensen+1e-12 and jensen <= log(numerator/z)+1e-12
        assert numerator <= trace*trace
    print("N7–N9    48 组正定整数核，每组 64 个互补冻结块通过")


def posterior_bounds():
    rng = Random(2026121501)
    for m in (3, 7, 16, 31, 73):
        h = [[rng.randint(1, 3) for _ in range(5)] for _ in range(m)]
        f = [[y/sum(row) for y in row] for row in h]
        marginal = [sum(row[i] for row in f)/m for i in range(5)]
        cutoff = 3
        kept = aff_sum = xi2 = 0.
        for i, j in product(range(5), repeat=2):
            d = [row[i]*row[j]/m for row in f]
            ref = marginal[i]*marginal[j]
            good = [v for v, row in zip(d, f)
                    if row[i] <= cutoff*marginal[i] and row[j] <= cutoff*marginal[j]]
            assert all(x <= cutoff**2*ref/m+1e-15 for x in good)
            kept += sum(good)
            aff_sum += sum(sqrt(v*ref) for v in good)
            xi2 += sum(sqrt(v) for v in d)**2/m
        assert kept*sqrt(m)/cutoff <= aff_sum+1e-12 <= sqrt(m*xi2)+2e-12
        assert xi2 <= 1+1e-12
    print("N5、N9    5 组条件独立标签表的后验裁剪与平方根下端通过")



def torus_slits():
    """8×6 周期格。每条等值邻边付 4，时间端的空间权一边一半。"""
    rng = Random(12126)
    states = list(product((0, 1), repeat=6))
    indices = {s: i for i, s in enumerate(states)}
    pair = list(product((0, 1), repeat=2))
    cut = list(product(pair, repeat=2))

    def h(s):
        return sum(a == b for a, b in zip(s, s[1:]+s[:1]))

    def elementary(x, y):
        return 1 << (h(x)+h(y)+2*sum(a == b for a, b in zip(x, y)))

    step = [[elementary(x, y) for y in states] for x in states]
    transfer = mm(step, step)

    def t(x, y):
        return transfer[indices[x]][indices[y]]

    def half(x, y, direction, boundary):
        i = 0 if direction == "left" else 3
        value = 0
        for center in (0, 1):
            bits = boundary[:1]+(center,)+boundary[1:]
            eq = (bits[0] == center)+(center == bits[2])
            for j, b in enumerate(bits):
                eq += (x[i+j-1] == b)+(y[i+j-1] == b)
            value += 4**eq
        return value

    def core(left, right):
        return 4**((left[1] == right[0])+(left[0] == right[1]))

    k = [[core(l[0], r[0])*core(l[1], r[1]) for r in cut] for l in cut]
    least = 1.
    for _ in range(24):
        raw = [list(rng.choice(states)) for _ in range(4)]

        def group(first, active, u):
            out = []
            for j, bit in enumerate(u):
                x = raw[first+j].copy()
                x[active] = bit
                out.append(tuple(x))
            return out

        a = [group(0, 0, u) for u in pair]
        b = [group(2, 3, u) for u in pair]
        direct = [[t(s, x)*t(x, y)*t(y, z)*t(z, s) for y, z in b] for s, x in a]
        # 两条跨组桥分别接 X1–X2 与 X0–X3。每个侧传递只用一侧活动位。
        y, z = b[0]
        left = [[t(s, x)*2**(h(s)+h(x))*half(x, y, "left", c[0])*
                 half(s, z, "left", c[1]) for c in cut] for s, x in a]
        s, x = a[0]
        right = [[t(y, z)*2**(h(y)+h(z))*half(x, y, "right", c[0])*
                  half(s, z, "right", c[1]) for c in cut] for y, z in b]
        assert direct == mm(mm(left, k), trans(right))
        l, r = rows(trans(left)), rows(trans(right))
        slab = [[l[i]*v*r[j] for j, v in enumerate(row)] for i, row in enumerate(k)]
        assert sum(rows(slab)) == sum(rows(direct))
        for _ in range(64):
            i, j, a1, b1 = [rng.randrange(len(cut)) for _ in range(4)]
            ratio = F(slab[i][b1]*slab[a1][j], slab[i][j]*slab[a1][b1])
            local = 1
            for gap, slot in product((0, 1), repeat=2):
                def edge(u, v):
                    return 4**(cut[u][gap][slot] == cut[v][gap][1-slot])
                local *= F(edge(i, b1)*edge(a1, j), edge(i, j)*edge(a1, b1))
            assert ratio == local
        normal = correlation(slab)
        kl, kr = [dot(row, r) for row in k], [dot(row, l) for row in trans(k)]
        for i, j in product(range(len(k)), repeat=2):
            close(normal[i][j], k[i][j]*sqrt((l[i]*r[j])/(kl[i]*kr[j])))
        s1, s2 = singular_values(correlation(direct)), singular_values(normal)
        close(s1[0], 1)
        close(s2[0], 1)
        assert all(u <= v+3e-8 for u, v in zip(s1, s2))
        assert mi(direct) <= mi(slab)+1e-12
        for i, j, a1, b1 in product(range(4), repeat=4):
            x0, x1 = a[i]
            y0, y1 = b[j]
            u0, u1 = a[a1]
            v0, v1 = b[b1]
            ratio = F(direct[i][b1]*direct[a1][j], direct[i][j]*direct[a1][b1])
            bridge = F(t(x1, v0)*t(u1, y0)*t(x0, v1)*t(u0, y1),
                       t(x1, y0)*t(u1, v0)*t(x0, y1)*t(u0, v1))
            assert ratio == bridge
            least = min(least, float(ratio))
    print(f"N11、N16–N18、N25    24 组 8×6 周期格，6144 次时间交换，"
          f"1536 次空间交换，最小时间似然比 {least:.7g}")



def su2_bridge():
    # 单根 Haar 键与两条固定旁路。取两条非共面的群测地线作插值。
    def endpoints(r, s):
        u, v = .2+1.4*r, -.9+1.8*s
        x = (cos(u), sin(u), 0., 0.)
        y = (.8*cos(v), .6*sin(v), .6*cos(v), .8*sin(v))
        dx = (-1.4*sin(u), 1.4*cos(u), 0., 0.)
        dy = (-1.44*sin(v), 1.08*cos(v), -1.08*sin(v), 1.44*cos(v))
        return x, y, dx, dy

    def logz_derivatives(z):
        # Z(z)=sum z^j/(4^j j! (j+1)!)，自变量为外向量长度平方。
        f = df = ddf = 0.
        term = 1.
        for j in range(80):
            f += term
            df += term/(4*(j+2))
            ddf += term/(16*(j+2)*(j+3))
            term *= z/(4*(j+1)*(j+2))
            if term < 1e-20:
                break
        return log(f), df/f, ddf/f-(df/f)**2

    def values(r, s, beta):
        x, y, dx, dy = endpoints(r, s)
        h = [beta*(a+b) for a, b in zip(x, y)]
        f, df, ddf = logz_derivatives(dot(h, h))
        cov = 2*beta*beta*dot(dx, dy)*df+4*beta*beta*dot(h, dx)*dot(h, dy)*ddf
        return f, cov, h

    def log_aff(first, second):
        f, _, x = first
        g, _, y = second
        z = [(a+b)/2 for a, b in zip(x, y)]
        return logz_derivatives(dot(z, z))[0]-(f+g)/2

    def simpson(beta, n):
        weight = [1]+[2+2*(j % 2) for j in range(1, n)]+[1]
        return fsum(weight[i]*weight[j]*values(i/n, j/n, beta)[1]
                    for i, j in product(range(n+1), repeat=2))/(3*n)**2

    errors = []
    for beta in (.125, .5, 1., 2., 4., 8.):
        a, b, c, d = [values(r, s, beta) for r, s in product(range(2), repeat=2)]
        delta = a[0]+d[0]-b[0]-c[0]
        close(log_aff(a, d), log_aff(b, c)-delta/2)
        integral = (16*simpson(beta, 72)-simpson(beta, 36))/15
        close(delta, integral, 5e-8)
        errors.append(abs(integral-delta))
    print(f"N14–N15    6 组 SU(2) Haar 单键，混合响应最大误差 {max(errors):.3g}")


def flux():
    # 采用有理数时钟 a0=exp(−λ×一个面面积)，独立核对字符积分。
    for n in (2, 3, 5, 7):
        clock = F(6*n**4-1, 6*n**4)

        def weight(x, cells=1):
            return 1+(n*(x % n == 0)-1)*clock**cells

        # 宽三格的带给定两条行后只需三根竖边。
        for dx in product(range(n), repeat=3):
            total = 0
            # 整行平移固定第一根竖边为零，精确积分其余两根。
            for u, v in product(range(n), repeat=2):
                total += weight(dx[0]+u)*weight(dx[1]+v-u)*weight(dx[2]-v)
            assert total/(n*n) == weight(sum(dx), 3)

        def t(x):
            return weight(x, 3)

        # 两步传递。
        for j in range(n):
            assert sum(t(i)*t(j-i) for i in range(n))/n == weight(j, 6)
        z = sum(weight(i, 6)**2 for i in range(n))/n
        assert z == weight(0, 12)
        e = 1-weight(0, 6)**2/(n*z)
        assert e > 0 and float(e) < 4*n**(-9)
        core = [[float(weight(i-j, 6))/n for j in range(n)] for i in range(n)]
        expected = float(weight(0, 6))
        for shift in range(n):
            shifted = core[shift:]+core[:shift]
            close(sum(singular_values(shifted)), expected)
        pi = [[v*v for v in row] for row in core]
        cs = singular_values(correlation(pi))
        close(cs[0], 1.)
        assert cs[-1] >= 1-3*float(e)-1e-12
        for j in (1, n, n*n):
            tv = (1-1/n)*cs[-1]**(2*j)
            assert tv >= 1-1/n-6*j*float(e)-1e-12

        # 两行各留一条活边，直接枚举两个活动和与共同环流的条件信息。
        joint = [[weight(i-j, 6)**2 for j in range(n)] for i in range(n)]
        j_total = sum(rows(joint))
        h_label = entropy(float(x/j_total) for row in joint for x in row)
        pairs = list(product(range(n), repeat=2))
        activity = [[joint[(u+x) % n][(v+y) % n] for x, y in pairs] for u, v in pairs]
        close(mi(activity), 2*log(n)-h_label)
        # 两副本四行均匀环流、两副本环流不同的事件。
        prob = F(n*(n-1), n**8)*t(0)**8/(z*z)
        ratio = (t(1)/t(0))**4
        assert prob*ratio <= e*e
        assert prob > 1-F(1, n)-8*e
    print("N12、N19、N21、N24    4 组紧有限边群，精确字符积分与交换通过")


def candidate_affinity():
    rng = Random(12132)
    # 八个中心号由三个二元坐标给出，候选为两个不同的坐标投影。
    states = list(product(range(8), repeat=2))
    for noise in (0., .0001, .01, .2, 1.):
        # 状态 (g,u) 共享字母 g，有同一候选看不到的独立掩码 u。
        # 两候选分别读 u 和 g XOR u。观测中片的粗化只保留 u。
        f = [rng.randint(1, 9) for _ in range(8)]
        norm = sqrt(dot(f, f))
        f = [u/norm for u in f]
        base = [[f[x]*f[y]/sqrt(8) if g == k else 0. for k, y in states]
                for g, x in states]
        amp = [[v+noise/(1+(x-y)**2)/(1+(g ^ k))
                for v, (k, y) in zip(row, states)] for row, (g, x) in zip(base, states)]
        scale = sqrt(hs2(amp))
        amp = [[u/scale for u in row] for row in amp]
        perturb = sqrt(sum((a-b)**2 for r1, r2 in zip(base, amp) for a, b in zip(r1, r2)))
        product_amp = mm(amp, trans(amp))
        groups = [[i for i, (g, u) in enumerate(states) if u == a] for a in range(8)]
        groups2 = [[i for i, (g, u) in enumerate(states) if (g ^ u) == a] for a in range(8)]
        # 直接按联合密度计算 Bayes 代价、两个亲和度和各块迹范数。
        full = coarse = total = r = ro = 0.
        for left, right in product(groups, groups2):
            block = [[product_amp[i][j] for j in right] for i in left]
            trnorm = sum(singular_values(block))
            p = [sum(amp[i][j]**2 for i in left) for j in range(len(states))]
            q = [sum(amp[i][j]**2 for i in right) for j in range(len(states))]
            covered = [sum(p[i] for i in g) for g in groups]
            covered_q = [sum(q[i] for i in g) for g in groups]
            # W 的所有值在同一中心轨道中。只报中片的 u 后，W 不再改进似然。
            for label, group in enumerate(groups):
                common = sum(amp[i][j]**2 for i in range(64) for j in group)/8
                close(covered_q[label], common)
            a = sum(sqrt(x*y) for x, y in zip(p, q))
            ao = sum(sqrt(x*y) for x, y in zip(covered, covered_q))
            assert trnorm <= a+1e-8 and a <= ao+1e-12
            full += a*a
            coarse += ao*ao
            total += trnorm**2
            r += sum(min(x*sum(q), y*sum(p)) for x, y in zip(p, q))/2
            ro += sum(min(x*sum(q), y*sum(p)) for x, y in zip(covered, covered_q))/2
        assert 2*r <= sqrt(full)+1e-10 and full <= 4*r+1e-10
        assert sqrt(full) <= sqrt(total)+4*perturb+1e-10
        assert sqrt(coarse) <= 8*sqrt(full)+1e-10
        assert r <= ro+1e-11 and ro <= 4*sqrt(full)+1e-10
        if noise == 0:
            close(full, total)
    print("N28–N32    5 组含八重中心号的候选表，平方根扰动和两种来源误判率通过")


def boundary_frames():
    # 节点 0 为法向，其余 1,2 和 3,4 为两对切向。
    edges = [(i, j) for i in range(5) for j in range(i+1, 5)
             if (i, j) not in ((1, 2), (3, 4))]

    def partitions(v):
        if len(v) == 5:
            yield v
        else:
            for i in range(max(v)+2):
                yield from partitions(v+(i,))

    count, least = 0, 24
    for part in partitions((0,)):
        a = max(part)+1
        if a == 1:
            continue
        for colors in product((0, 1), repeat=a-1):
            signs = (0,)+colors
            comp = list(range(a))
            e = es = 0
            for i, j in edges:
                x, y = part[i], part[j]
                if x == y:
                    continue
                e += 1
                if signs[x] == signs[y]:
                    es += 1
                else:
                    p, q = comp[x], comp[y]
                    comp = [p if u == q else u for u in comp]
            c = len(set(comp))
            loss = e+es-2*a-c+3
            assert loss >= 1
            count += 1
            least = min(least, loss)
    # 直接在开放 4×5×5 片上消去平坦二元号。
    vertices = list(product(range(4), range(5), range(5)))
    links = [(v, a) for v in vertices for a in range(3) if a or v[0] < 3]
    number = {e: i for i, e in enumerate(links)}

    def step(v, a):
        w = list(v)
        w[a] = (w[a]+1) % (5 if a else 4)
        return tuple(w)

    pivots = {}
    for v, a in links:
        for b in range(a+1, 3):
            sides = [(v, a), (step(v, a), b), (step(v, b), a), (v, b)]
            row = sum(1 << number[e] for e in sides)
            while row:
                k = row.bit_length()
                if k in pivots:
                    row ^= pivots[k]
                else:
                    pivots[k] = row
                    break
    assert len(links)-len(pivots)-len(vertices)+1 == 2
    print(f"N33–N34    {count} 份五方向分组与符号，最小余维下界 {least}，开弧平坦号商维数 2")


if __name__ == "__main__":
    posterior_bounds()
    nuclear_blocks()
    torus_slits()
    su2_bridge()
    flux()
    candidate_affinity()
    boundary_frames()

