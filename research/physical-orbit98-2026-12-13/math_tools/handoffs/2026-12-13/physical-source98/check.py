"""只读标准库。整数与 Fraction 复核有限算例。标有数值的行另用浮点。"""
from fractions import Fraction as F
from itertools import product
from math import cos, cosh, exp, fsum, isclose, log, pi
from random import Random


def require(x):
    if not x:
        raise ArithmeticError("有限复核失败")


def near(a, b):
    require(isclose(a, b, abs_tol=5e-11, rel_tol=5e-11))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def entropy_information(table):
    row, col = list(map(sum, table)), list(map(sum, zip(*table)))
    return fsum(float(p)*log(p/(row[x]*col[y])) for x, u in enumerate(table)
                for y, p in enumerate(u) if p)


def circles():
    # 两个同一行和的正定核，非平凡谱和状态权均不要求简并。
    n_pairs = n_mid = n_mirror = 0
    for mat in ([[6, 1, 2], [1, 5, 3], [2, 3, 4]],
                [[8, 1, 1, 2], [1, 6, 3, 2], [1, 3, 7, 1], [2, 2, 1, 7]]):
        d = len(mat)
        s = sum(mat[0])
        require(all(sum(row) == s for row in mat))
        # 正定用顺序 Schur 补。
        a = [[F(x) for x in row] for row in mat]
        while a:
            u = a[0][0]
            require(u > 0)
            a = [[a[i][j]-a[i][0]*a[0][j]/u for j in range(1, len(a))]
                 for i in range(1, len(a))]
        idx = range(d)
        base = [[F(x, s) for x in row] for row in mat]
        t = [[[F(i == j) for i in idx] for j in idx]]
        for _ in range(48):
            t.append(mul(t[-1], base))
        k = [sum(row[i] for i, row in enumerate(m)) for m in t]
        for size in (12, 16, 20, 24):
            p = [t[size][x][x]/k[size] for x in idx]
            h, info = {}, {}
            for b in range(1, size):
                table = [[t[b][x][y]*t[size-b][x][y]/k[size] for y in idx] for x in idx]
                require(list(map(sum, table)) == p)
                h[b] = fsum(float(table[x][y])*log(t[b][x][y]**2/(p[x]*p[y]))/2
                            for x, y in product(idx, repeat=2))
                info[b] = entropy_information(table)
            h[size] = log(k[size])
            if size >= 16:
                for b in range(1, size//16+1):
                    for w in range(size//16+1):
                        gap = log(k[size//16]/k[size])
                        c = 16*(b+w)*gap/size
                        e = 16*w*gap/size
                        j = size//4
                        both = h[size]+h[j-w]+h[j-b-w]-h[size//2]-h[size-b-2*w]
                        one = h[size]+h[j-w]+h[j]-h[size//2]-h[size-w]
                        other = h[size]+h[j+b]+h[j-b-w]-h[size//2]-h[size-w]
                        extra = h[size-b-2*w]-h[size-b]-2*(h[size-w]-h[size])
                        require(-1e-11 <= both-one <= c+1e-11)
                        require(-1e-11 <= both-other <= c+1e-11)
                        require(-1e-11 <= extra <= e+1e-11)
                        for s0 in (.1, .5, .9, 1):
                            require((1-1/s0)*(both-log(k[size])) <= 1e-11)
            for b in range(1, size//2+1):
                q = [[t[b][x][y]**2/k[2*b] for y in idx] for x in idx]
                qc = [[t[size-b][x][y]**2/k[2*(size-b)] for y in idx] for x in idx]
                table = [[t[b][x][y]*t[size-b][x][y]/k[size] for y in idx] for x in idx]
                kl = []
                for ref in (q, qc):
                    kl.append(fsum(float(table[x][y])*log(table[x][y]/ref[x][y])
                                   for x, y in product(idx, repeat=2)))
                near(sum(kl), log(k[2*b]*k[2*(size-b)]/k[size]**2))
                near(info[b]+kl[0], log(k[2*b])+2*(h[size-b]-log(k[size])))
                require(info[b]+kl[0] >= log(k[2*b])-1e-12)
                if size >= 3*b:
                    loss = 2*b*log(k[2*b]/k[size])/(size-2*b)
                    require(info[b]+kl[0] <= log(k[2*b])+loss+1e-11)
                for x, y in product(idx, repeat=2):
                    require(table[x][y]**2 * k[size]**2 == q[x][y]*qc[x][y]*k[2*b]*k[2*(size-b)])
                    n_pairs += 1
                if b == 1:
                    continue
                u, v = b//2, b-b//2
                w, z = (size-b)//2, size-b-(size-b)//2
                joint = [[t[u][x][a]*t[v][a][y]*t[w][y][c]*t[z][c][x]/k[size]
                          for a, c in product(idx, repeat=2)] for x, y in product(idx, repeat=2)]
                near(entropy_information(joint), log(k[size])+h[u]+h[v]+h[w]+h[z]-
                     h[b]-h[size-b]-h[v+w]-h[u+z])
                for col in zip(*joint):
                    for x, y in product(idx, repeat=2):
                        require(col[0]*col[d*x+y] == col[d*x]*col[y])
                        n_mid += 1
            r = size//4
            for b in range(1, r):
                # 盖片在 -r 和 r，原片在 0,b，镜像读数在 2r,2r-b。
                marginal = {}
                for x, y in product(idx, repeat=2):
                    marginal[x, y] = t[b][x][y]*t[size-b][y][x]/k[size]
                left = right = F(0)
                for x, y in product(idx, repeat=2):
                    j = (x, y)
                    for a, c in product(idx, repeat=2):
                        pz = t[2*r][a][c]**2/k[size]
                        given = t[r][a][x]*t[b][x][y]*t[r-b][y][c]/t[2*r][a][c]
                        left += pz*(given-marginal[j])**2/marginal[j]
                    right += t[b][x][y]**2*t[2*r-2*b][y][y]*t[2*r][x][x]/(k[size]*marginal[j])
                    n_mirror += 1
                require(1+left == right)
                # 改一圈的余段，按整数矩阵检验 (52) 的平方项。
                length = size+1
                hs = sum((t[size-b][x][y]/k[size]-
                          t[length-b][x][y]/k[length])**2 for x, y in product(idx, repeat=2))
                require(hs == k[2*size-2*b]/k[size]**2+k[2*length-2*b]/k[length]**2-
                        2*k[size+length-2*b]/(k[size]*k[length]))
    print("圆核与镜像，精确逐点、条件独立、镜像项", n_pairs, n_mid, n_mirror)
    print("数值复核通过，互信息及三种对数恒等式")


def shift(z, i):
    return tuple(x+int(i == j) for j, x in enumerate(z))


def grid_edges(h):
    axes = range(len(h))
    for z in product(*(range(n) for n in h)):
        for i in axes:
            if z[i]+1 < h[i]:
                yield (z, i)


def boundary(z, i, h):
    return any(j != i and (x == 0 or x == h[j]-1) for j, x in enumerate(z))


def hodge():
    # 三维真实格微分，直接按四条边组装，与可分离谱计数对比。
    grids = edges = tested = 0
    for lens in product((2, 3, 4), repeat=3):
        for fixed in (False, True):
            dims = [n+int(fixed) for n in lens]
            a = {e: {} for e in grid_edges(dims) if not fixed or not boundary(*e, dims)}
            for z, i in grid_edges(dims):
                for j in range(i+1, 3):
                    if z[j]+1 == dims[j]:
                        continue
                    contour = [((z, i), 1), ((shift(z, i), j), 1),
                               ((shift(z, j), i), -1), ((z, j), -1)]
                    for e, sign in contour:
                        if e in a:
                            for f, u in contour:
                                if f in a:
                                    a[e][f] = a[e].get(f, 0)+sign*u
            nonzero = []
            for k in product(*(range(n) for n in lens)):
                # 用整数对表示 a+b sqrt(2)。
                x = y = 0
                for j, n in zip(k, lens):
                    if n == 2:
                        x += 2*j
                    if n == 3:
                        x += (0, 1, 3)[j]
                    if n == 4:
                        x += 2*int(j != 0)
                        y += (0, -1, 0, 1)[j]
                count = max(0, 2-k.count(0))
                nonzero.extend([(x, y)]*count)
            gradients = 1
            for n in lens:
                gradients *= n-1 if fixed else n
            gradients -= int(not fixed)
            require(len(nonzero)+gradients == len(a))
            mat = {e: {e: 1} for e in a}
            vals = [(1, 0)]*len(nonzero)
            for power in range(1, 6):
                new = {}
                for e, row in mat.items():
                    m = {}
                    for f, v in row.items():
                        for g, u in a[f].items():
                            m[g] = m.get(g, 0)+u*v
                    new[e] = {g: u for g, u in m.items() if u}
                mat = new
                vals = [(x*p+2*y*q, y*p+x*q) for (x, y), (p, q) in zip(vals, nonzero)]
                require(sum(q for p, q in vals) == 0)
                require(sum(p for p, q in vals) == sum(row.get(e, 0) for e, row in mat.items()))
                tested += 1
            grids += 1
            edges += len(a)
    print("精确格旋度，自由与相对边界盒、边、谱矩", grids, edges, tested)


def quaternion(a, b):
    sign = 1 if a*b > 0 else -1
    i, j = abs(a), abs(b)
    if min(i, j) == 1:
        return sign*(i+j-1)
    if i == j:
        return -sign
    return sign*(9-i-j)*(1 if (i, j) in ((2, 3), (3, 4), (4, 2)) else -1)


def inv(a):
    return a if abs(a) == 1 else -a


def word(items):
    out = 1
    for x in items:
        out = quaternion(out, x)
    return out


def face(u, z, i, j):
    return word([u[z, i], u[shift(z, i), j], inv(u[shift(z, j), i]), inv(u[z, j])])


def gauge():
    # Q8 只对照原非交换链接的坐标变化、单面价及边界固定，不给连续极限。
    r = Random(980041)
    cells = faces = 0
    for dims in ((4, 3, 5, 4), (5, 4, 5, 3), (6, 4, 4, 4)):
        links = list(grid_edges(dims))
        for _ in range(8):
            u = {e: r.choice((1, 2, 3, 4, -1, -2, -3, -4)) for e in links}
            frame = {}
            for v in product(*(range(n) for n in dims)):
                order = (1, 2, 3, 0) if v[0] != dims[0]-1 else (1, 2, 0, 3)
                z = (0,)*4
                chain = []
                for i in order:
                    for _ in range(v[i]):
                        if any(v[j] in (0, dims[j]-1) for j in range(4)):
                            require(boundary(z, i, dims))
                        chain.append(u[z, i])
                        z = shift(z, i)
                require(z == v)
                frame[v] = word(chain)
            g = {(v, i): word((frame[v], u[v, i], inv(frame[shift(v, i)]))) for v, i in links}
            for v, i in links:
                require(word((inv(frame[v]), g[v, i], frame[shift(v, i)])) == u[v, i])
                if i == 0 and v[0] < dims[0]-2:
                    require(g[v, i] == 1)
                for j in range(i+1, 4):
                    if v[j]+1 == dims[j]:
                        continue
                    a, b = face(u, v, i, j), face(g, v, i, j)
                    require(word((frame[v], a, inv(frame[v]))) == b)
                    require((1 if a == 1 else -1 if a == -1 else 0) ==
                            (1 if b == 1 else -1 if b == -1 else 0))
                    faces += 1
            cells += 1
    print("精确 Q8 树规，四维盒、面", cells, faces)


def bridges_and_modes():
    bridges = twists = 0
    for gap, side in product(range(1, 10), range(1, 7)):
        for z in (F(3, 2), F(2), F(11, 7)):
            n = 2*side+gap
            det = [F(1), z+1/z]
            for _ in range(2, n):
                det.append((z+1/z)*det[-1]-det[-2])
            # 三对角逆阵的 Cramer 主子式。
            rho = det[side-1]/det[side+gap-1]
            require(rho == (z**side-z**(-side))/(z**(side+gap)-z**(-side-gap)))
            bridges += 1
    for q, w, th in product(range(3, 20), (.21, .53, .84, 1.17), (0, .72, 1.39, pi)):
        v = fsum(log(2*cosh(w)-2*cos((2*pi*j+th)/q)) for j in range(q))
        actual = q*w+log(1-2*exp(-q*w)*cos(th)+exp(-2*q*w))
        near(v, actual)
        require(actual+1e-10 >= q*w+2*log(1-exp(-q*w)))
        twists += 1
    print("精确切开桥相关、数值扭转行列式", bridges, twists)


def gaussian():
    count = tests = 0
    for p, q in product(range(1, 32), range(1, 30)):
        r, s = F(p, 32), F(q, 30)
        t = min(r, s)
        v = (1-r)/(1-t)
        require(1-v+v*t == r)
        plus, minus = (1+r)/(v*(1+t)), (1-r)/(v*(1-t))
        w = min(F(1), r/s)
        require(1-plus+t*plus/s == w)
        require(1-minus-t*minus/s == -w)
        require((1+r)/(1-r) / ((1+t)/(1-t)) == 1/(1-2*(1-v)/(1+r)))
        # 零温与两倍时距高斯的两项 KL 首系数。
        short_sum, short_diff = (1+r)/(1-r), (1-r)/(1+r)
        ratios = [(1+r)/short_sum, (1-r)/short_diff]
        require(sum(ratios) == 2 and ratios[0]*ratios[1] == 1-r*r)
        count += 1
    for m in (8, 12, 18, 26, 40):
        for k in range(1, m+1):
            omega = 2*pi*k
            def cov(t, u):
                return (exp(-omega*u)+exp(-omega*(t-u)))/(1-exp(-omega*t))
            plus = cov(1, 0)+cov(1, 1/m)
            minus = cov(1, 0)-cov(1, 1/m)
            total = 0.0
            for period in (2/m, 2-2/m):
                a, b = cov(period, 0), cov(period, period/2)
                c, d = plus/(a+b), minus/(a-b)
                total += (c+d-2-log(c*d))/2
            expected = -log(1-exp(-omega*2/m))-log(1-exp(-omega*(2-2/m)))+2*log(1-exp(-omega))
            near(total, expected)
            u = cov(1, 0)
            w = cov(1, 1/m)
            x = cov(1, .5)
            y = cov(1, .5-1/m)
            z = cov(1, .5-2/m)
            require(x*z+1e-14 >= y*y)
            # 交叉协方差通过两个镜面 t=±1/4 因式分解。
            f, g = cov(1, .25), cov(1, .25)
            l, h = cov(1, .25+1/m), cov(1, .25-1/m)
            def predicted(a, b, c, d):
                return (u*(a*c+b*d)-x*(a*d+b*c))/(u*u-x*x)
            near(predicted(f, g, f, g), x)
            near(predicted(f, g, l, h), y)
            near(predicted(l, h, l, h), z)
            require(u > w)
            tests += 1
    print("精确高斯支撑直线、数值三圆和双镜", count, tests)


def constants():
    # Machin 展开用交错级数的下一项。积分常数再用正级数尾独立对照。
    def atan_range(q):
        n = 20
        x = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
        return x, x+F(1, (2*n+1)*q**(2*n+1))
    a, b = atan_range(5)
    c, d = atan_range(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    n = 400
    z = sum(F(1, j**4) for j in range(1, n+1))
    require(z < lo**4/90 < hi**4/90 < z+F(1, 3*n**3))
    require(F(13707783, 10**9) < lo**2/720 < hi**2/720 < F(13707784, 10**9))
    for j in range(1, n+1):
        # 一维割缝的齐次半阶平方范数
        if j == 1:
            h = F(0)
            energy = F(0)
        h += F(1, j)
        energy += F(1, 2*j)
        require(energy/h**2 == 1/(2*h))
    print("精确单色系数区间 0.013707783 < π²/720 < 0.013707784，割缝次数", n)
    # 反例。互信息与对径散度不能在任意半群中平分。
    # 完全保留两状态时，互信息为 log(2)，而两只圆给同一对径律。
    # 取严格正的重置摄动，两个正特征值，检验同一失败。
    a = F(9999, 10000)
    def corr(size, gap):
        return (a**gap+a**(size-gap))/(1+a**size)
    p = (1+corr(20, 2))/2
    q = (1+corr(4, 2))/2
    info = float(p)*log(2*p)+float(1-p)*log(2*(1-p))
    kl = float(p)*log(p/q)+float(1-p)*log((1-p)/(1-q))
    require(info > .69 and kl < 1e-5)
    print("数值正核反向例 I 和 D", "%.10g" % info, "%.10g" % kl)


if __name__ == "__main__":
    circles()
    hodge()
    gauge()
    bridges_and_modes()
    gaussian()
    constants()
