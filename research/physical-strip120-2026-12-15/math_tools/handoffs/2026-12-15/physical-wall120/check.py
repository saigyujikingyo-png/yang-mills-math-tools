"""第 120 轮审计。仅标准库，有限代数和标量算例不验证 Wilson 长程假设。"""
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, exp, fsum, isclose, log, sqrt
from random import Random


def close(a, b, eps=2e-12):
    assert isclose(a, b, rel_tol=eps, abs_tol=eps), (a, b)


def tr(a):
    return list(zip(*a))


def matmul(a, b):
    bt = tr(b)
    return [[sum(i*j for i, j in zip(row, col)) for col in bt] for row in a]


def inner(a, b):
    return sum(x*y for u, v in zip(a, b) for x, y in zip(u, v))


def squared(a):
    return inner(a, a)


def diff2(a, b):
    return sum((x-y)**2 for u, v in zip(a, b) for x, y in zip(u, v))


def trace4(a, b, m, n):
    """全边界枚举。参数按左上、右上、左下、右下排列。"""
    z = 0
    for i, k, j, l in product(map_range(a), map_range(m),
                              map_range(a[0]), map_range(b[0])):
        z += a[i][j]*b[i][l]*m[k][j]*n[k][l]
    return z


def map_range(a):
    return range(len(a))


def four_quadrants():
    rng = Random(20261215120)
    for _ in range(64):
        h, w, g, v = [rng.randint(2, 5) for _ in range(4)]

        def table(a, b):
            return [[rng.randrange(1, 10) for _ in range(b)] for _ in range(a)]

        a, b, m, n = table(h, w), table(h, v), table(g, w), table(g, v)
        z = trace4(a, a, a, a)
        z10, z01, z11 = trace4(a, a, m, m), trace4(a, b, a, b), trace4(a, b, m, n)
        t, x = matmul(tr(a), a), matmul(a, tr(a))
        t1, x1 = matmul(tr(m), m), matmul(b, tr(b))
        assert squared(t) == squared(x) == z
        assert inner(t, t1) == z10 and inner(x, x1) == z01
        ta, tb = matmul(tr(a), b), matmul(tr(m), n)
        xa, xb = matmul(a, tr(m)), matmul(b, tr(n))
        assert inner(ta, tb) == z11 == inner(xa, xb)
        assert diff2(ta, tb) == z01+trace4(m, n, m, n)-2*z11
        assert diff2(xa, xb) == z10+trace4(b, b, n, n)-2*z11
        rst = [F(0)]*7
        for i, j in product(range(h), range(w)):
            rt = rx = F(0)
            for l, k in product(range(w), range(h)):
                f = F(a[i][j]*a[i][l]*a[k][j]*a[k][l], z)
                p = F(z*t1[j][l], z10*t[j][l])
                q = F(z*x1[i][k], z01*x[i][k])
                rt += f*p
                rx += f*q
                for e, r in enumerate((p, q, p*p, q*q, p*q, (p-q)**2,
                                       ((p+q)/2-1)**2)):
                    rst[e] += f*r
            # 只读一象限时，两份保留律按原场补桥的边缘。
            assert rt == F(a[i][j]*matmul(a, t1)[i][j], z10)
            assert rx == F(a[i][j]*matmul(x1, a)[i][j], z01)
        assert rst[:2] == [1, 1]
        assert rst[2] == F(z*squared(t1), z10**2)
        assert rst[3] == F(z*squared(x1), z01**2)
        assert rst[5] == rst[2]+rst[3]-2*rst[4]
        assert rst[6] == (rst[2]+rst[3]+2*rst[4])/4-1
    print("P3、P8 的矩恒等式，P15–P16    64 组四象限逐项枚举通过")


def projective_example():
    for prime in (2, 3, 5, 7, 11):
        vec = [(1, i, j) for i in range(prime) for j in range(prime)]
        vec.extend((0, 1, i) for i in range(prime))
        vec.append((0, 0, 1))
        n, d = len(vec), prime+1

        def incident(x, y):
            return sum(a*b for a, b in zip(x, y)) % prime == 0

        neighbors = [{j for j, y in enumerate(vec) if incident(x, y)} for x in vec]
        assert n == prime**2+prime+1
        for i, j in product(range(n), repeat=2):
            assert len(neighbors[i] & neighbors[j]) == (d if i == j else 1)
        mass = [0]*4
        for i in range(n):
            for j in neighbors[i]:
                post = [0]*4
                for k, l in product(neighbors[j], neighbors[i]):
                    if l in neighbors[k]:
                        index = 2*int(l == j)+int(i == k)
                        post[index] += 1
                        mass[index] += 1
                assert post == [0, d-1, d-1, 1]
        z = sum(mass)
        assert z == n*(d*d+n-1)
        p, delta = F(mass[3]+mass[2], z), F(mass[1]+mass[2], z)
        assert p == F(d, 2*d-1) and delta == F(2*d-2, 2*d-1)
        rt, rx = [F(x, z)/p for x in (0, 0, mass[2], mass[3])], [
            F(x, z)/p for x in (0, mass[1], 0, mass[3])]
        best = sum(map(max, rt, rx))/2
        assert best == F(1, 2)+delta/(4*p)
        mi = fsum(float(a)*log(float(2*a/(a+b)))/2
                  for u, v in ((rt, rx), (rx, rt)) for a, b in zip(u, v) if a)
        close(mi, float(delta/(2*p))*log(2))
        # G1=dI/sqrt(Z), G0=(ones-I)/sqrt(Z)
        trace_norm = 2*d*(n-1)/z
        w = float(1-p)
        f1, f0 = 1/sqrt(n), sqrt((n-1)/n)
        kl1, kl0 = log(n), log(n/(n-1))
        affinity = sqrt(float(p*(1-p)))*f1*f0
        close(affinity, trace_norm/2)
        assert w*f1*f0 <= affinity <= trace_norm
        icond = float(p)*kl1+w*kl0
        assert icond >= 2*w*log(w/trace_norm)
        iunc = icond+float(p)*log(float(p))+w*log(w)
        assert iunc >= 2*w*log(w/trace_norm)-log(2)
    print(f"P9、P17–P20    5 组射影平面，末组 N={n}，错位率 {delta}，"
          f"乘积迹范数 {trace_norm:.7f}")


def polynomials():
    roots = (F(1), F(3, 4), F(3, 4), F(1, 2))
    coeff = [F(1)]
    for x in roots:
        coeff = [a-b/x for a, b in zip(coeff+[F(0)], [F(0)]+coeff)]
    coeff = [1-coeff[0]]+[-a for a in coeff[1:]]

    def evaluate(z):
        return sum(a*z**j for j, a in enumerate(coeff))

    assert coeff[0] == 0 and all(evaluate(x) == 1 for x in roots)
    assert all(0 <= evaluate(F(j, 40)) <= 1 for j in range(21))
    assert sum(map(abs, coeff)) <= (2/min(roots))**len(roots)
    # P22 只测振幅多项式的紧区间与系数。尾矩另用谱割线。
    B, lo, hi, j0 = 4, F(6, 5), 3, 7
    d0 = ceil(log(32)*(B/hi)**j0)
    cost = (1+(lo/B)**j0)**d0-1
    err = (1-F(hi, B)**j0)**d0
    assert max(cost, err) <= F(1, 32)
    for k in range(1, 52, 2):
        bound = fsum(comb(k, m)*float(cost)**m*(1+float(cost))**(k-m)
                     for m in range(k//2+1, k+1))
        tail = fsum(comb(k, m)*float(err)**m*(1-float(err))**(k-m)
                    for m in range(k//2+1, k+1))
        assert max(bound, tail) <= .45**k
    print(f"P17、P22    重根和 26 组奇数次放大通过，D0={d0}")



def spin_torus():
    """6×4 周期 Ising 正权。每条相同自旋邻边付 4，每条切口边各半付 2。"""
    def transfers(w, n):
        mask = (1 << w)-1

        def rotated(a):
            return ((a << 1) & mask) | (a >> (w-1))

        horizontal = [w-(i ^ rotated(i)).bit_count() for i in range(mask+1)]
        weight = [[horizontal[i]+horizontal[j]+2*(w-(i^j).bit_count())
                   for j in range(mask+1)] for i in range(mask+1)]
        a = [[1 << k for k in row] for row in weight]
        powers = [None, a]
        for _ in range(2, n+1):
            powers.append(matmul(powers[-1], a))

        def partition(l):
            z = sum(powers[l][i][i] for i in map_range(a))
            dz = l*sum(weight[i][j]*a[i][j]*powers[l-1][j][i]
                       for i, j in product(map_range(a), repeat=2))
            # 变量为单条相同边对数权，每个边界因子带 1/2。
            return z, F(dz, 2*z)

        return powers, partition

    tv, zt = transfers(4, 7)
    xv, zx = transfers(6, 8)
    z, d0 = zt(6)
    z10, dt = zt(4)
    z01, dx = zx(8)
    assert (z, d0) == zx(4)
    # r=2/3, q=2。两方向改动后均保留原象限。
    r, q = F(2, 3), F(2)
    assert 1/(2*r)+1/(2*q) == 1
    original = d0/24
    shifted = dt/(2*r)+dx/(2*q)-d0
    s, d = 3, 2

    def integer(bits):
        return sum(b << j for j, b in enumerate(bits))

    def bits(n):
        return list(product((0, 1), repeat=n))

    def quadrant(corner, i, j):
        a, b, c, e = corner
        total = weighted = 0
        for u, v in bits(2):
            field = ((a, j[0], b), (i[0], u, i[2]), (i[1], v, i[3]), (c, j[1], e))
            exponent = sum((1 if t in (0, s) else 2)*(row[x] == row[x+1])
                           for t, row in enumerate(field) for x in range(d))
            exponent += sum((1 if x in (0, d) else 2)*(field[t][x] == field[t+1][x])
                            for t in range(s) for x in range(d+1))
            total += 1 << exponent
            weighted += ((u == v)+(u == i[2])) << exponent
        return total, weighted

    def t_abs(corner, j, l):
        a, b, c, e = corner
        return integer((a, j[0], b, l[0])), integer((c, j[1], e, l[1]))

    def x_abs(corner, i, k):
        a, b, c, e = corner
        return (integer((a, i[0], i[1], c, k[1], k[0])),
                integer((b, i[2], i[3], e, k[3], k[2])))

    ni, nj = bits(4), bits(2)
    total = value = 0
    mean_t, mean_x = F(0), F(0)
    vframe, vtheta, vcond = [], [], []
    for corner in bits(4):
        data = [[quadrant(corner, i, j) for j in nj] for i in ni]
        a = [[w[0] for w in row] for row in data]
        gram_t, gram_x = matmul(tr(a), a), matmul(a, tr(a))
        rho_t, rho_x = {}, {}
        for j, l in product(map_range(nj), repeat=2):
            u, v = t_abs(corner, nj[j], nj[l])
            assert gram_t[j][l] == tv[s][u][v]
            rho_t[j, l] = F(z*tv[1][u][v], z10*tv[s][u][v])
        for i, k in product(map_range(ni), repeat=2):
            u, v = x_abs(corner, ni[i], ni[k])
            assert gram_x[i][k] == xv[d][u][v]
            rho_x[i, k] = F(z*xv[6][u][v], z01*xv[d][u][v])
        for i, j in product(map_range(ni), map_range(nj)):
            mass, star = data[i][j]
            local = F(star, mass)
            frame = avg = 0
            for k, l in product(map_range(ni), map_range(nj)):
                rest = a[i][l]*a[k][l]*a[k][j]
                w = mass*rest
                rt, rx = rho_t[j, l], rho_x[i, k]
                total += w
                value += star*rest
                mean_t += rt*(star*rest)
                mean_x += rx*(star*rest)
                frame += w
                theta = (rt+rx)/2-1
                avg += w*float(theta)
                vtheta.append((w/z)*float(theta)**2)
            vframe.append((frame/z)*float(local-original)**2)
            vcond.append(avg**2/(frame*z))
    assert z == total
    assert F(value, z) == original
    assert mean_t/z == dt/(r*24) and mean_x/z == dx/(q*24)
    assert shifted == 24*((mean_t+mean_x)/(2*z)-original)
    bound = 24*sqrt(fsum(vframe)*fsum(vcond))
    assert abs(float(shifted)) <= bound and fsum(vcond) <= fsum(vtheta)
    # 交比在实际格数下的纯体积项。数值另由不同宽度的原迹直接求。
    _, zw5 = transfers(5, 7)
    z11 = zw5(7)[0]
    z10a = zt(7)[0]
    z01a = zx(5)[0]
    assert z01a == zw5(6)[0]
    cross = log(z11*z/(z10a*z01a))
    for pressure in (-3.25, 0.0, 1.75):
        corrected = (log(z11)-35*pressure+log(z)-24*pressure
                     -log(z10a)+28*pressure-log(z01a)+30*pressure)
        close(corrected, cross-pressure)
    print(f"P3、P12、P15、P28、P31    65536 组原边界，三盒导数 {float(shifted):.9f}，"
          f"框条件上界 {bound:.9f}")


def hidden_label():
    for h in (3, 5, 8, 11):
        full = list(product(range(h), repeat=3))
        memory = {}
        for label, y, yfar in full:
            w, wfar = (y+label) % h, (yfar+label) % h
            assert (w-y) % h == (wfar-yfar) % h == label
            key = (y, yfar)
            memory.setdefault(key, set()).add(label)
        assert all(len(letters) == h for letters in memory.values())
        assert len(memory) == h*h
        for size in range(1, h):
            hit = sum((label-y) % h < size for label, y, _ in full)
            assert F(hit, len(full)) == F(size, h)
    print("P23、P24、P27    4 组共享标签与独立掩码，有限名单和条件信息等式通过")



def scalar_crossing():
    """校准双首根的标量压力。只核对系数与符号，不作为四方向谱实现。"""
    q = 1.04
    r = q/(2*q-1)

    def terms(x, y=0):
        e = exp(y)
        return [(e*(a-b*e*x), -b*e*e, e*(a-2*b*e*x))
                for a, b in ((9., 2.), (12.5, 3.))]

    def pressure(s, x, logh, y=0):
        data = terms(x, y)
        shift = max([logh]+[s*a for a, _, _ in data])
        weights = [exp(s*a-shift) for a, _, _ in data]
        z = exp(logh-shift)+sum(weights)
        d = [sum(w*row[k] for w, row in zip(weights, data))/z for k in range(3)]
        return shift+log(z), d[0], s*d[1], s*d[2]

    def logp(s, x, logh, y=0):
        p1, p2, pt = [pressure(u, x, logh, y) for u in (1., 2., s)]
        val, dx, dy = [(2-s)*p1[i]+(s-1)*p2[i]-pt[i] for i in (0, 2, 3)]
        return val, p2[0]-p1[0]-pt[1], dx, dy

    def center(x, logh):
        lo, hi = 2., 2*logh
        for _ in range(72):
            m = (lo+hi)/2
            if logp(m, x, logh)[0] > -log(2):
                lo = m
            else:
                hi = m
        return (lo+hi)/2

    def level(s, logh, y):
        lo, hi = 3.0, 4.0
        for _ in range(72):
            m = (lo+hi)/2
            if logp(s, m, logh, y)[0] < -log(2):
                lo = m
            else:
                hi = m
        return (lo+hi)/2

    n = 0
    cross_err = []
    for logh in (240., 480., 960., 1920.):
        for x in (3.25, 3.49, 3.5, 3.501, 3.75):
            s = center(x, logh)
            val, dt, dx, dy = logp(s, x, logh)
            close(val, -log(2))
            velocity = -dy/dx
            step = 1e-7
            numerical = (level(s, logh, step)-level(s, logh, -step))/(2*step)
            close(velocity, numerical, 2e-6)
            ep = s**(-.5)
            a = max(term[0] for term in terms(x))

            def secant(u):
                return (max(t[0] for t in terms(x+u))-a)/u

            left, right = secant(-ep), secant(ep)
            midpoint = (right+left)/2
            width = right-left
            assert width >= -1e-11
            residual = width+log(2+s)*ep
            assert abs(2*dx/s+midpoint) <= residual
            assert abs(2*dy/s+a+x*midpoint) <= 5*residual
            assert abs(velocity+(a+x*midpoint)/midpoint) <= residual
            assert abs(dt+a/2) <= 2/s
            cross = (pressure(r*s, x, logh)[0]/(2*r)
                     + pressure(s, q*x, logh)[0]/(2*q)-pressure(s, x, logh)[0])
            cross_err.append(abs(cross-val))
            assert abs(cross-val) <= 2*exp(-(1-r)*logh)+1e-10
            n += 1
    # P34 的第一项和第二项均可由不同标量端点机制主导。
    ratio = 1+log(7)
    for s in (60, 120, 240):
        for rise in (-1., 0., .5, 1., 2., 5.):
            for rs, re in product(range(1, 8), repeat=2):
                t_drop = -rise+ratio-log(rs/re)
                assert t_drop >= 1/3 or rise >= 1/3
                drop = t_drop/s
                assert drop >= 1/(3*s) or exp(rise) >= exp(1/3)
    print(f"P29、P34–P36    {n} 处含根碰撞，交叉压力最大误差 {max(cross_err):.3g}")



def octahedral_frames():
    def partitions(seq):
        if len(seq) == 6:
            yield seq
        else:
            for j in range(max(seq)+2):
                yield from partitions(seq+(j,))

    edges = [(i, j) for i in range(6) for j in range(i+1, 6) if i//2 != j//2]
    count = 0
    least = 36
    for part in partitions((0,)):
        a = max(part)+1
        if a == 1:
            continue
        for signs in product((0, 1), repeat=a-1):
            sign = (0,)+signs
            comp = list(range(a))
            es = eo = 0
            for i, j in edges:
                u, v = part[i], part[j]
                if u == v:
                    continue
                if sign[u] == sign[v]:
                    es += 1
                else:
                    eo += 1
                    x, y = comp[u], comp[v]
                    comp = [x if t == y else t for t in comp]
            c = len(set(comp))
            assert es+eo >= 2*a and es >= c-1
            lost = 2*es+eo-3*(a-1)+a-c
            assert lost >= 2
            least = min(least, lost)
            count += 1
    print(f"P46    六方向 {count} 组非平凡分组与符号，最小余维下界 {least}")


def su2_spatial_torus():
    rng = Random(12020261215)
    side = 5
    vertices = list(product(range(side), repeat=3))
    edges = [(v, axis) for v in vertices for axis in range(3)]
    number = {edge: i for i, edge in enumerate(edges)}

    def step(v, a, s=1):
        w = list(v)
        w[a] = (w[a]+s) % side
        return tuple(w)

    def mul(u, v):
        a, b, c, d = u
        e, f, g, h = v
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)

    def inv(u):
        a, b, c, d = u
        return (a, -b, -c, -d)

    def unit():
        x = [rng.gauss(0, 1) for _ in range(4)]
        r = sqrt(sum(a*a for a in x))
        return tuple(a/r for a in x)

    def rank_mod2(rows):
        pivots = {}
        for row in rows:
            while row:
                k = row.bit_length()
                if k in pivots:
                    row ^= pivots[k]
                else:
                    pivots[k] = row
                    break
        return len(pivots)

    field = {e: unit() for e in edges}
    faces = []
    for v, a in edges:
        for b in range(a+1, 3):
            f = [(v, a), (step(v, a), b), (step(v, b), a), (v, b)]
            faces.append(sum(1 << number[e] for e in f))
    rank = rank_mod2(faces)
    assert len(edges)-rank-(len(vertices)-1) == 3
    count = 0
    for v, a in edges:
        w = step(v, a)
        staples = []
        for b in range(3):
            if b == a:
                continue
            for s in (1, -1):
                u, z = step(v, b, s), step(w, b, s)
                x = field[v, b] if s > 0 else inv(field[u, b])
                y = inv(field[w, b]) if s > 0 else field[z, b]
                staples.append(mul(mul(x, field[u, a]), y))
        p = [mul(t, inv(field[v, a])) for t in staples]
        for i in range(4):
            for j in range(i):
                six = mul(staples[i], inv(staples[j]))[0]
                close(six, sum(x*y for x, y in zip(p[i], p[j])))
                count += 1
        v1, v2, v3 = [z[1:] for z in p[:3]]
        det = sum(v1[i]*(v2[(i+1) % 3]*v3[(i+2) % 3]-v2[(i+2) % 3]*v3[(i+1) % 3])
                  for i in range(3))
        assert abs(det) > 1e-10
    print(f"P45、P47    5³ 空间格 {count} 只六步环，平坦边号商维数 3")


def conditional_entropy():
    rng = Random(12037)
    for _ in range(24):
        # 位置依次为标签、共同间隔、三条左带、三条右带。
        data = {w: rng.randrange(1, 80) for w in product((0, 1), repeat=8)}
        z = sum(data.values())

        def h(*columns):
            masses = {}
            for w, weight in data.items():
                word = tuple(w[i] for i in columns)
                masses[word] = masses.get(word, 0)+weight
            return sum(-p/z*log(p/z) for p in masses.values())

        def hu(*idx):
            return h(1, *idx)-h(1)

        x, y = (2, 3, 4), (5, 6, 7)
        tx = sum(hu(i) for i in x)-hu(*x)
        ty = sum(hu(j) for j in y)-hu(*y)
        left = hu(*x)+hu(*y)-hu(*x, *y)
        mid = sum(hu(i)+hu(j)-hu(i, j) for i, j in zip(x, y))-tx-ty
        right = hu(0)-2*(tx+ty)-sum(hu(0, i, j)-hu(i, j) for i, j in zip(x, y))
        assert left+1e-11 >= mid and mid+1e-11 >= right
    print("P42    24 份条件联合表的两步链式不等式通过")


if __name__ == "__main__":
    four_quadrants()
    projective_example()
    polynomials()
    spin_torus()
    hidden_label()
    scalar_crossing()
    conditional_entropy()
    octahedral_frames()
    su2_spatial_torus()

