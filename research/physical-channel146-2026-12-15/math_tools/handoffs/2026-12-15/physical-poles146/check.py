"""第 146 轮独立有限核查。只用标准库，不访问目录、外部数据和网络。"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial, log, prod, sqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def product_vector(a, x):
    return [dot(row, x) for row in a]


def quadratic(a, x):
    return dot(x, product_vector(a, x))


def rotate(x, k):
    return x[k:] + x[:k]


def spin_cut(u, v, a, b, swapped=False):
    """一处读数同时依赖本片和下一片。x 和 y 的物理方向不随切法改变。"""
    states = list(product((-1, 1), repeat=v))
    index = {s: i for i, s in enumerate(states)}
    intra = [b**sum(x == y for x, y in zip(s, rotate(s, 1))) for s in states]
    matrix = [[intra[i] * intra[j] * a**(2 * sum(x == y for x, y in zip(s, t)))
               for j, t in enumerate(states)] for i, s in enumerate(states)]
    tail = matrix
    for _ in range(u - 2):
        tail = multiply(tail, matrix)
    traced = [sum(tail[i][index[rotate(s, d)]]
                  for i, s in enumerate(states)) for d in range(v)]
    nonzero = traced[0] - Q(sum(traced), v)
    assert nonzero >= 0
    out = []
    for d in (0, v // 2):
        z = [0] * 4
        for i, s in enumerate(states):
            last = index[rotate(s, d)]
            for j, t in enumerate(states):
                x, y = (s[1], t[0]) if swapped else (t[0], s[1])
                tests = (1, int(x == 1 and y == -1), s[0]*x,
                         int(s[0] == x) - int(s[0] == y))
                for k, value in enumerate(tests):
                    z[k] += value * matrix[i][j] * tail[j][last]
        out.append(tuple(z))
    half_loss = traced[0] - traced[v // 2]
    assert 0 <= half_loss <= 2 * nonzero
    for plain, twisted in zip(*out):
        assert abs(plain - twisted) <= max(map(sum, matrix)) * half_loss
    return out


def spin_sum(u, v, a, b, twisted):
    """直接按原顶点和每条正边枚举，与转移实现相互独立。"""
    z = [0] * 4
    for spins in product((-1, 1), repeat=u*v):
        nx = ny = 0
        for t, y in product(range(u), range(v)):
            spin = spins[t*v + y]
            shift = v//2 if twisted and t == u - 1 else 0
            nx += spin == spins[((t+1) % u)*v + (y + shift) % v]
            ny += spin == spins[t*v + (y+1) % v]
        weight = a**(2*nx) * b**(2*ny)
        o, x, y = spins[0], spins[v], spins[1]
        z[0] += weight
        z[1] += weight * (x == 1 and y == -1)
        z[2] += weight * o*x
        z[3] += weight * ((o == x) - (o == y))
    return tuple(z)


def check_seams():
    n = 0
    for u, v in [(2, 4), (2, 6), (3, 4)]:
        for a, b in [(1, 3), (2, 3), (3, 2), (2, 2)]:
            left = spin_cut(u, v, a, b)
            right = spin_cut(v//2, 2*u, b, a, True)
            assert left[1] == right[1] == spin_sum(u, v, a, b, True)
            assert left[0] == spin_sum(u, v, a, b, False)
            n += 4
    return n


def check_shapes():
    n = 0
    for k in range(2, 85):
        for j in range(k-2, k+1):
            r = 2**(5*k + 1)
            t = 8**j * r
            sides = [r, r, t]
            for _ in range(2*j):
                s, w, longest = sorted(sides)
                assert r <= s <= w <= 2*s and w <= longest <= t
                ratio = Q(2*longest-s, s)
                assert Q(s, ratio) >= Q(r*r, 2*t)
                assert s * ratio <= 2*t
                sides = [2*s, w, longest//2]
                assert prod(sides) == t*r*r
            assert sides == [2**j * r] * 3
            n += 1
    return n


D2 = (8, -9, 1)
D3 = (-512, 584, -73, 1)
N = Q(441, 8)


def stencil(c, x):
    return sum(v*x**(8**i) for i, v in enumerate(c))


def check_differences():
    n = 0
    for j, c in [(2, D2), (3, D3)]:
        nodes = [8**i for i in range(j+1)]
        weights = [Q(1, prod(x-y for y in nodes if x != y)) for x in nodes]
        assert tuple(int(z/weights[-1]) for z in weights) == c
        assert all(dot(c, [x**p for x in nodes]) == 0 for p in range(j))
        lead = Q(dot(c, [x**j for x in nodes]), factorial(j))
        if j == 2:
            assert lead == N * 2**6 / 2 == 1764
        else:
            assert lead > 0
        for a, b in product(range(1, 11), repeat=2):
            x = Q(a, b)
            y = stencil(c, x)
            sign = (y > 0) - (y < 0)
            assert sign == (((a > b) - (a < b)) ** j)
            if j == 3:
                assert y == stencil(D2, x**8) - 64 * stencil(D2, x)
            if x <= 1:
                for d in range(8):
                    assert abs(stencil(c, x**8)) <= x**d * 8**j * abs(y)
                    n += 1
    with localcontext() as ctx:
        ctx.prec = 85
        for a, i in product((1024, 2048, 8192, 65536), range(-12, 7)):
            y = Decimal(2)**i
            u = y / a
            left = stencil(D3, u.exp())
            right = stencil(D2, y.exp())
            assert 0 <= left*a**3*1764 <= int(lead)*right
            n += 1
    for peak in range(1, 25):
        vals = [Q((j+2)**peak - 7*j, j+1) for j in range(31)]
        d = [dot(D2, vals[j:j+3]) / (N*64**(j+1)) for j in range(29)]
        thirds = [Q(dot(D3, vals[j:j+4]), 64**j) for j in range(28)]
        assert sum(thirds) == N * 4**6 * (d[-1] - d[0])
        assert sum(map(abs, thirds)) == 2*sum(max(x, 0) for x in thirds)-sum(thirds)
        for j in range(29):
            assert vals[j+2] - vals[j+1] == 8*(vals[j+1]-vals[j])+N*64**(j+1)*d[j]
        n += 1
    return n


def check_centering():
    n = 0
    # 三组的极限质量各固定。条件二阶矩与加热权可独立变化。
    with localcontext() as ctx:
        ctx.prec = 65
        for x, y, d in product(range(1, 6), range(1, 6), (1, 4, 9)):
            s = Decimal(1) / d
            groups = [
                {0: Q(1, 3)}, {-x: Q(1, 6), x: Q(1, 6)},
                {-2*y: Q(1, 9), y: Q(2, 9)},
            ]
            p, weights, moments = [], [], []
            for row in groups:
                assert sum(v * z for z, v in row.items()) == 0
                p.append(sum(row.values()))
                weights.append(sum((s*z).exp()*v.numerator/v.denominator
                                   for z, v in row.items()))
                moments.append(sum(z*z*v for z, v in row.items()))
            total = sum(weights)
            assert all(t >= Decimal(1)/3 for t in weights)
            assert moments == [0, Q(x*x, 3), Q(2*y*y, 3)]
            gap = sum(abs(v/total - Decimal(1)/3) for v in weights) / 2
            assert (1-1/total)/3 - Decimal('1e-55') <= gap <= 1-1/total
            n += 1
    return n


def check_pressure():
    # 直接从 P25 允许的有限耦合重算 PO18，两侧均值各自为零。
    n = 0
    samples = [(*x, -sum(x), 0) for x in product(range(-3, 4), repeat=2)]
    for r, x, y in product((Q(3, 2), Q(2), Q(5, 2)), samples, samples):
        d = max(max(x), max(y), 1)
        if not all(d-u <= r*(d-v) and d-v <= r*(d-u) for u, v in zip(x, y)):
            continue
        m = len(x)
        p = Q(sum(u != 0 for u in x), m)
        pos = Q(sum(max(u, 0) for u in x), m)
        v2 = Q(dot(x, x), m)
        assert 4*pos**2 <= p*v2 and pos <= p*max(x)
        assert v2 <= r*Q(sum(abs(u*v) for u, v in zip(x, y)), m) + (r-1/r)*d*pos
        n += 1
    return n


def check_partition():
    n = 0
    # 在有理半径的连续均匀分布上取断点，遍历全部中心排列。
    for points in [(0, 0, 3, 5, 7), (0, 2, 4, 5, 11), (1, 4, 9, 10, 13)]:
        m = len(points)
        harmonic = sum(Q(1, i) for i in range(1, m+1))
        for d in (1, 2, 4, 5):
            cut = [[0]*m for _ in range(m)]
            for perm in permutations(range(m)):
                for r in range(d, 2*d):
                    owner = [next(j for j in perm if abs(x-points[j]) <= r) for x in points]
                    for i, j in product(range(m), repeat=2):
                        if owner[i] == owner[j]:
                            assert abs(points[i]-points[j]) <= 4*d
                        else:
                            cut[i][j] += 1
            for i, j in product(range(m), repeat=2):
                assert Q(cut[i][j], factorial(m)) <= harmonic * abs(points[i]-points[j])
                n += 1
    return n


def check_swaps():
    n = 0
    vec = [(1, 0), (0, 2), (1, -1), (0, 0)]
    for m in range(2, 6):
        for row in product(vec, repeat=m):
            energy = sum(dot(x, x) for x in row)
            diff2 = []
            for eps in product((-1, 1), repeat=m):
                z = [dot(eps, x) for x in zip(*row)]
                diff2.append(dot(z, z))
            for q in (1, 3, 5):
                pairing = prod(range(1, 2*q, 2))
                left = sum(x**q for x in diff2)
                assert left <= 2**m * pairing * energy**q
                assert energy**q <= m**(q-1) * sum(dot(x, x)**q for x in row)
                n += 1
    # 检查 PO19c 在取期望以前的奇次符号和补集费用。
    for v, w in product(product(range(-2, 3), repeat=2), repeat=2):
        z = [x-y for x, y in zip(v, w)]
        for q in (1, 3, 5, 7):
            assert dot(v, v)**q <= 2**q * dot(v, w)**q + (4**q + 12**q) * dot(z, z)**q
            n += 1
    for beta in (1/3, 1/10, 1/50, 1/200):
        q = next(j for j in range(1, 101, 2) if 4*j*beta > 1)
        for k in range(1, 10001):
            log_a = log(prod(range(1, 2*q, 2))) - 4*k*q*log(2)
            if -beta*log_a > (k+1)*log(2):
                break
        else:
            raise AssertionError("无有效固定分支")
        assert log_a < 0
        n += 1
    return n


def check_positive_columns():
    # 实正交列取二维旋转的直和。用带符号的插入同时比较柱范数和交叉项。
    n = 0
    for size, angle, z in product((2, 4, 6), (0, 1, 2, 3), (1, 2, 3)):
        c, s = (25-angle*angle)/(25+angle*angle), 10*angle/(25+angle*angle)
        col = [[0.0]*size for _ in range(size)]
        for j in range(0, size, 2):
            col[j][j], col[j][j+1] = c, s
            col[j+1][j], col[j+1][j+1] = -s, c
        assert all(abs(dot(a, b) - (i == j)) < 1e-13
                   for i, a in enumerate(col) for j, b in enumerate(col))
        abscols = [[abs(x) for x in v] for v in col]
        g = [sqrt(dot(a, a)) for a in transpose(abscols)]
        heat = [[Q((5-z)*(i == j)*size + z, 5*size) for j in range(size)]
                for i in range(size)]
        e = diag = dist = 0.0
        for i, a in enumerate(abscols):
            kernel = [[x*(i == min(j, k)) for j, x in enumerate(row)]
                      for k, row in enumerate(heat)]
            bad = [x if x <= g[j]/sqrt(2) else 0 for j, x in enumerate(a)]
            e += dot(bad, bad)
            diag += quadratic(kernel, a)
            dist += sum((x-a[j]*a[k])**2 for k, row in enumerate(kernel)
                        for j, x in enumerate(row))
        h2 = sum(x*x for row in heat for x in row)
        assert abs(2*diag-(h2+size-dist)) < 1e-12
        assert size + 1e-12 >= quadratic(heat, g) >= diag + (sqrt(2)-1)*(e-sqrt(e*dist))-1e-12
        n += 1
    for size, z in product((2, 3, 4, 5), (1, 3, 4)):
        # W 以 5*size 为公共分母，最大特征值为 1。
        scale = 5*size
        w = [[(5-z)*size*(i == j)+z for j in range(size)] for i in range(size)]
        w2 = multiply(w, w)
        theta = scale**2 - min(w2[i][i] for i in range(size))
        for mask in product((-1, 0, 1), repeat=size):
            t = [[w[i][j]*(mask[(i+2*j) % size] - mask[0])
                  for j in range(size)] for i in range(size)]
            gram = multiply(transpose(t), t)
            diag = max(gram[i][i] for i in range(size))
            for i, j in product(range(size), repeat=2):
                assert abs(gram[i][j]) <= 4*w2[i][j]
            for x in product((-1, 0, 1), repeat=size):
                assert quadratic(gram, x) <= (diag+4*theta)*dot(x, x)
                n += 1
    # 三位中心每一个正列的中性质量至少八分之一，单点列恰好取等。
    for x in product((0, 1), repeat=8):
        avg = Q(sum(dot(x, [x[i ^ b] for i in range(8)]) for b in range(8)), 8)
        assert avg == Q(sum(x)**2, 8) >= Q(dot(x, x), 8)
        n += 1
    return n


def check_cm():
    """用零点保留的质量加若干对称双点，直接重算各组差分。"""
    n = 0
    for x, y in product(range(1, 6), repeat=2):
        rows = [(x, y), (y, x)]
        active = Q(0)
        for row in rows:
            p = Q(1, 3)
            a, c = [], []
            for t in range(1, 16):
                terms = [(z, p*Q(j+1, j+2)**t/2) for j, z in enumerate(row)]
                assert sum(v for _, v in terms) <= p
                a.append(sum(v*(2**z+Q(1, 2**z)-2)/2 for z, v in terms))
                c.append(sum(v*z*z/2 for z, v in terms))
            active += max(2*v/max(row)**2 for v in c)
            for seq in (a, c):
                while seq:
                    assert min(seq) >= 0
                    seq = [u-v for u, v in zip(seq, seq[1:])]
                    n += 1
        assert active <= Q(2, 3)
    return n


def check_short_heat():
    # 有理谱 W 的本征列为 (1,1) 和 (1,-1) 归一化。遮罩无须对称。
    def heat(t):
        return [[(3**t+1)//2, (3**t-1)//2], [(3**t-1)//2, (3**t+1)//2]]

    def inner(a, b):
        return sum(dot(x, y) for x, y in zip(a, b))

    n = 0
    for d, a in product((1, 2, 3), range(1, 6)):
        u = 4*a + 2*d
        for mask in product((0, Q(1, 3), 1), repeat=4):
            k = [[x * mask[2*i+j] for j, x in enumerate(row)]
                 for i, row in enumerate(heat(d))]
            sandwich = multiply(multiply(heat(a), k), heat(a))
            diag = sum(Q(quadratic(k, (1, sign)), 2)**2 * val**(u-2*d)
                       for sign, val in ((1, 3), (-1, 1)))
            assert diag <= inner(sandwich, sandwich) <= inner(k, heat(u-d))
            assert inner(sandwich, heat(2*a+d)) == inner(k, heat(u-d))
            n += 1
    # x=e^(z/8)，检验两个半轴上各自最坏的 u/R。
    for j in range(1, 101):
        x = Q(j, 50)
        y = stencil(D2, x**8)
        if x <= 1:
            assert y*y/x**8 <= 10**6*stencil(D2, x)
        else:
            assert y*y <= 10**6*stencil(D2, x**64)
        n += 1
    return n


def check_fixed_tails():
    n = 0
    for m, a in product((64, 144, 256, 400, 1024), (Q(1, 2), Q(1), Q(3, 2))):
        q = int(a*a*m/16)
        exact = Q(sum(comb(m, k) for k in range(m+1) if abs(4*k-2*m) > a*m),
                  2**m)
        assert q >= 1 and exact <= (8*q/(a*a*m))**q <= Q(1, 2**q)
        n += 1
    for v, w in product(product(range(-3, 4), repeat=2), repeat=2):
        delta = [x-y for x, y in zip(v, w)]
        for a in (1, 2, 4):
            if 16*dot(delta, delta) > a*a:
                continue
            b = dot(v, w) if 4*min(dot(v, v), dot(w, w)) > a*a else 0
            assert b >= 0
            if dot(v, v) > a*a:
                assert 4*b >= 3*a*a
            n += 1
    return n


def check_conditional_entropy():
    def entropy(row):
        return -sum(x*log(x) for x in row if x)

    n = 0
    rows = [(Q(i, 2), Q(j, 2), Q(2-i-j, 2)) for i in range(3)
            for j in range(3-i)]
    for table in product(rows, repeat=4):
        d = max(sum(abs(a-b) for a, b in zip(row, col))/2
                for row, col in product(table, repeat=2))
        for prior in ((1, 1, 1, 1), (1, 2, 3, 5), (0, 0, 1, 7)):
            p = [Q(x, sum(prior)) for x in prior]
            out = [dot(p, r) for r in transpose(table)]
            mi = entropy(out) - dot(p, map(entropy, table))
            assert -1e-13 <= mi <= d*entropy(p)+1e-13
            n += 1
    return n


def check_posterior_votes():
    # 后验阈值用分数断点逐段精确求长，字母依出现顺序判定。
    n = 0
    values = [tuple(Q(v, 8) for v in (i, j, 8-i-j))
              for i in range(9) for j in range(9-i)]

    def choose(a, t):
        m = max(a)
        return next(i for i, x in enumerate(a) if x >= t*m)

    for a, b in product(values, repeat=2):
        m1, m2 = max(a), max(b)
        r = 1/min(m1, m2)
        assert 1-m1 <= 1-dot(a, a) <= 2*(1-m1)
        diff = [abs(x-y) for x, y in zip(a, b)]
        gap = max(diff)
        assert abs(m1-m2) <= gap
        norm = [abs(x/m1-y/m2) for x, y in zip(a, b)]
        assert max(norm) <= 2*r*gap
        points = {Q(1, 2), Q(3, 4)}
        for row in (a, b):
            for x in row:
                u = x/max(row)
                if Q(1, 2) < u < Q(3, 4):
                    points.add(u)
        points = sorted(points)
        err = 0
        for left, right in zip(points, points[1:]):
            t = (left+right)/2
            i, j = choose(a, t), choose(b, t)
            assert 2*r*a[i] >= 1 and 2*r*b[j] >= 1
            if i != j:
                if min(m1, m2) >= Q(3, 4):
                    assert gap >= Q(1, 2)
                err += 4*(right-left)
        assert err <= 32*r*r*gap
        n += 1

    for gamma in (Q(1, 100), Q(1, 10), Q(1, 2), Q(3)):
        q = next(k for k in range(1, 100) if 3*k*gamma/2 > 1)
        xi = Q(1, 7*q)
        assert 2*xi + xi/(2*q) + (1+xi)*(1-Q(1, 2*q)) < 1
        for i in range(1, 4096):
            log_a = log(prod(range(1, 2*q, 2))) - 3*i*q*log(2)
            if -gamma*log_a/2 > (i+1)*log(2):
                break
        else:
            raise AssertionError("空间平均没有有效分支")
        n += 1
    return n


def check_bands():
    n = 0
    for b in (2, 4, 8, 16):
        # s_*=1/8。按 b 进制将另三轴的层号错开到时间轴。
        d0 = 7 + 4*(b.bit_length()-1)
        width = Q(1, 8*2**d0*2*b)
        grid = [Q(4*(x*b**3) + i, 32*b**4)
                for x, i in product(range(b), range(b**3))]
        assert max(grid)-min(grid) < Q(1, 8)
        assert min(y-x for x, y in zip(grid, grid[1:]))-width >= Q(1, 64*b**4)
        assert 2*len(grid)*width < 1
        n += 1
    for r, i in product(range(1, 24), range(17)):
        e = Q(i, 16)
        s = 2*r-1
        miss = sum(comb(s, j)*e**j*(1-e)**(s-j) for j in range(r, s+1))
        assert miss <= comb(s, r)*e**r
        n += 1
    return n


def check_peak():
    n = 0
    # 每个可见字母上的 11,10,01,00。两种 1 的边缘相同。
    for row in product(range(4), repeat=8):
        a, b, c, d, e, f, diffuse, cold = row
        table = [(a, b, b, c), (d, e, e, f), (diffuse, 0, 0, 0), (0, 0, 0, cold)]
        hot = [x + y for x, y, _, _ in table]
        extra = [u + v for _, _, u, v in table]
        miss = sum(y + u for _, y, u, _ in table)
        overlap = sum(min(x, y) for x, y in zip(hot[:2], extra[:2]))
        assert miss <= 2*overlap <= 2*(sum(hot)-diffuse)
        n += 1
    return n


if __name__ == "__main__":
    assert __debug__
    for name, check in [
        ("局部半周缝", check_seams),
        ("长盒整步路径", check_shapes),
        ("二三阶差与移位", check_differences),
        ("中心子测度", check_centering),
        ("逐组的完全单调差分", check_cm),
        ("两形状压强", check_pressure),
        ("条件律的随机分组", check_partition),
        ("子盒换位与奇次反射", check_swaps),
        ("固定门槛与镜反截断", check_fixed_tails),
        ("补事件的短时平方", check_short_heat),
        ("有界行直径与条件熵", check_conditional_entropy),
        ("后验向量与相对门槛", check_posterior_votes),
        ("横带间距与多数票上端", check_bands),
        ("正核、交叉项与中心平均", check_positive_columns),
        ("正峰两墙", check_peak),
    ]:
        print(name, check())
    print("PO7–28 的有限核查通过")

