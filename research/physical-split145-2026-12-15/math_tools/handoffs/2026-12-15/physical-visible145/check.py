"""第 145 轮有限复算。只读程序本身，仅用标准库。"""
from fractions import Fraction as Q
from itertools import product
from math import (comb, cosh, exp, expm1, isqrt, log, prod, sinh, sqrt)


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def mul(a, b):
    bt = list(zip(*b))
    return [[dot(x, y) for y in bt] for x in a]


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def matrix_sum(a, b, scale=1):
    return [[x + scale * y for x, y in zip(r, s)] for r, s in zip(a, b)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def root_above(x):
    """正有理数开方向上取到 10^-16。"""
    u = 10 ** 16
    n = isqrt(int(x * u * u))
    assert Q(n, u) ** 2 <= x < Q(n + 1, u) ** 2
    return Q(n + 1, u)


def close(x, y):
    assert abs(x - y) <= 2e-10 * (1 + abs(x) + abs(y)), (x, y)


def check_votes():
    count = 0
    for n in range(4, 20):
        table = []
        for i in range(n + 1):
            for j in range(n + 1 - i):
                a = (i, j, n - i - j)
                win = next((k for k in range(3) if 4 * a[k] > 3 * n), None)
                table.append((a, win))
        for (a, x), (b, y) in product(table, repeat=2):
            if x is not None and y is not None and x != y:
                assert 4 * sum((s - t)**2 for s, t in zip(a, b)) > n * n
                count += 1
    return count


def spin_transfer(n, cross, along):
    """周长 n 的二态原格转移。跨片同号权 cross，片内同号权 along^2。"""
    s = list(product([0, 1], repeat=n))
    d = [along ** sum(a[i] == a[i - 1] for i in range(n)) for a in s]
    t = [[u * v * cross ** sum(i == j for i, j in zip(a, b))
          for b, v in zip(s, d)] for a, u in zip(s, d)]
    powers = [identity(len(t)), t]
    for _ in range(3):
        powers.append(mul(powers[-1], t))
    return s, powers


def check_cuts():
    """真正的二维周期积分。交换两个方向同时交换原耦合。"""
    count = 0
    reflections = 0
    for x, y in [(2, 3), (3, 2)]:
        # 法向 a 周期 6。两个报告在 a 方向离 3。
        # 将 b 作时间后，片上 a 坐标是 0,3。
        sa, b = spin_transfer(6, y*y, x)
        lsets = {(p, q): [i for i, u in enumerate(sa)
                          if (u[0], u[3]) == (p, q)]
                 for p, q in product([0, 1], repeat=2)}
        op_b = max(map(sum, b[1]))
        for nb, gap in [(5, 2), (6, 3), (7, 3)]:
            sb, a = spin_transfer(nb, x*x, y)
            sets = [[i for i, u in enumerate(sb) if u[0] == u[gap] == p]
                    for p in [0, 1]]
            # W2 的反射奇函数。半程核为 T M T^2 - T^2 M T。
            if nb <= 6:
                ins = [[val * sb[j][0] for j, val in enumerate(row)]
                       for row in a[1]]
                left = mul(ins, a[2])
                signed = [[left[i][j] - left[j][i] for j in range(len(sb))]
                          for i in range(len(sb))]
                norm = sum(dot(r, r) for r in signed)
                assert norm > 0 and norm == -tr(mul(signed, signed))
                reflections += 1
            mismatch = 0
            squared_mass = 0
            for p, q in product([0, 1], repeat=2):
                # K_p=T M_p T，补弧各 1。圆周长 6。
                first = sum(a[3][i][j]**2 for i in sets[p] for j in sets[q])
                group = lsets[p, q]
                # L=T N_pq T，补弧 gap-2 和 nb-gap-2。
                second = sum(b[gap][i][j] * b[nb-gap][j][i]
                             for i in group for j in group)
                trace_l = sum(b[2][i][i] for i in group)
                hs_l = sum(b[2][i][j]**2 for i in group for j in group)
                assert first == second > 0
                assert second <= op_b**(nb-4) * hs_l
                assert hs_l <= trace_l**2
                if p != q:
                    mismatch += trace_l
                    squared_mass += first
                count += 1
            assert mismatch == sum(b[2][i][i] for i, u in enumerate(sa)
                                   if u[0] != u[3])
            assert squared_mass <= op_b**(nb-4) * mismatch**2
            # 检查换轴之前的完整普通迹。
            assert sum(dot(row, row) for row in a[3]) == sum(
                dot(row, other) for row, other in zip(b[gap], b[nb-gap]))
    return count, reflections


def partitions(n):
    """逐个生成 n 点的全部无序非空分组。"""
    def visit(k, parts):
        if k == n:
            yield parts
            return
        for i in range(len(parts)):
            yield from visit(k+1, parts[:i] + [parts[i]+[k]] + parts[i+1:])
        yield from visit(k+1, parts+[[k]])
    return visit(0, [])


def check_stencil():
    """W7、W8、W13。在真实正核上逐项用有理数验方向。"""
    n = 4
    count = 0
    for values in [(102, 90, 81, 74), (100, 98, 82, 81), (110, 85, 84, 71)]:
        eig = [Q(v, 100) for v in values]
        h = [[Q((-1)**((i & j).bit_count()), 2) for j in range(n)]
             for i in range(n)]

        def spectral(f):
            return [[sum(h[i][k]*h[j][k]*f(eig[k]) for k in range(n))
                     for j in range(n)] for i in range(n)]

        w = spectral(lambda z: z)
        assert min(map(min, w)) > 0
        powers = [identity(n)]
        for _ in range(28):
            powers.append(mul(w, powers[-1]))
        f = mul(powers[4], matrix_sum(matrix_sum(
            powers[2], powers[1], -2), powers[0]))
        assert f == spectral(lambda z: z**4 * (z-1)**2)
        comp = mul(mul(powers[4], f), powers[4])
        for parts in partitions(n):
            # K_b = W^4 M_b W^4。各块的 HS 范数可在 M_b 上算。
            r = []
            for k, group in enumerate(parts):
                r.append(sum(comp[i][i] for i in group) + sum(
                    root_above(sum(comp[i][j]**2 for i in group for j in other))
                    for m, other in enumerate(parts) if k != m))
            for mask in range(1, 1 << len(parts)):
                active = [k for k in range(len(parts)) if mask & (1 << k)]
                ids = [i for k in active for i in parts[k]]
                delta = max(r[k] for k in active)
                ksum = [[sum(powers[4][i][z] * powers[4][z][j] for z in ids)
                         for j in range(n)] for i in range(n)]
                assert tr(mul(ksum, mul(f, f))) <= delta * tr(f)
                def curve(t):
                    return sum(powers[t][i][i] for i in ids)
                for t in (16, 17, 23):
                    second = curve(t+2) - 2*curve(t+1) + curve(t)
                    third = curve(t+3) - 3*curve(t+2) + 3*curve(t+1) - curve(t)
                    fourth = sum((-1)**j * comb(4, j) * curve(t+j)
                                 for j in range(5))
                    assert 0 <= second
                    assert third**2 <= second * fourth
                    assert fourth <= max(eig)**(t-16) * delta * tr(f)
                    count += 1
                miss = matrix_sum(powers[8], ksum, -1)
                hs = sum(dot(row, row) for row in miss)
                diag_diff = sum((z**8 * (1-Q(len(ids), n)))**2 for z in eig)
                assert diag_diff <= hs <= tr(powers[16]) - curve(16)
    return count


def check_grid():
    """七点检验和四轴二阶差的三角权。"""
    pts = [2**i for i in range(7)]
    l = [prod(Q(x, abs(y-x)) for x in pts if x != y) for y in pts]
    assert sum(l) == Q(12155, 1519) < 9
    assert sum(a/(x*x) for a, x in zip(l, pts)) == Q(26864981, 6221824) < 5
    count = 0
    for r in (1, 2, 4, 64, 4096):
        q = [x*r for x in pts]
        weights = [prod(Q(1-x, y-x) for x in q if x != y) for y in q]
        assert all(abs(w) <= u for w, u in zip(weights, l))
        for a, b, c in product(range(3), repeat=3):
            assert sum(w*x**(a+b+c) for w, x in zip(weights, q)) == 1
            count += 1
    for m in range(3, 600):
        co = [Q((m-1)*(m-2), 2), -m*(m-2), Q(m*(m-1), 2)]
        assert sum(map(abs, co)) <= 3*m*m
        assert 4*comb(m, 3)*(1+3*m*m+9*m**4) <= 10*m**7
        for j in range(3):
            assert sum(v * t**j for t, v in enumerate(co)) == m**j
        count += 1
    def f(n):
        return (n*n + n**4 + n%5) % 821
    for r in range(1, 70):
        x = 17*r
        rhs = sum((r-abs(r-1-j)) * (f(x+j+2)-2*f(x+j+1)+f(x+j))
                  for j in range(2*r-1))
        assert f(x+2*r)-2*f(x+r)+f(x) == rhs
        count += 1
    return count


def entropy(weights):
    return -sum(x*log(x) for x in weights if x > 0)


def check_entropy():
    count = 0
    for n in (7, 31, 103):
        for alpha in (0, .5, 1, 2):
            p = [(i+1)**(-alpha) for i in range(n)]
            p = [u/sum(p) for u in p]
            lam = [1-i/(n*n) for i in range(n)]
            theta = sum(u**n for u in lam)
            for r in (1, 2, 5, n-1, n):
                rem = p[r:]
                total = sum(rem)
                d = sum(x*(1-y) for x, y in zip(rem, lam))
                assert entropy(rem) <= total*log(theta+len(rem)*exp(-n)) + (
                    entropy([total]) + 2*n*d + 1e-12)
                assert entropy(p) <= total*log(theta) + log(r+1) + (
                    1/exp(1) + 2*n*d + 1e-12)
                for xi in (.03, .1, .4, .9):
                    assert (1-xi)*log(n)*sum(p[:r]) <= (
                        log(n)-entropy(p)+log(1+r*n**(-xi))+1e-12)
                    count += 1
    return count


def check_pressure():
    count = 0
    for r in (Q(1, 20), Q(1, 4), Q(2, 3), Q(7, 8)):
        for denominator in (4, 16, 64):
            b = Q(1, denominator)
            u = [b*i/4 for i in range(-8, 9)]
            k = [Q((i*31+4) % 23, 23) for i in range(len(u))]
            for cap in (1, 4, 16, 64):
                # 连续有界的截断，零点不以零作分母。
                val = sum(v*v*min(cap, 1/(v/b)**2 if v else cap) for v in u)
                rhs = b*b*sum(s < r for s in k) + cap*sum(
                    v*v*s for v, s in zip(u, k))/r
                assert val <= rhs
                assert (1-r)**2 * sum(s < r for s in k) <= sum((1-s)**2 for s in k)
                count += 1
    return count


def check_order():
    """W20a 沿两个方向的同序比较，保留压强末项。"""
    count = 0
    for r, y in product([Q(5, 4), Q(7, 3), Q(9, 8), Q(8)], [Q(0), Q(1, 25)]):
        # b=1，y=(z+z'-2tau)*Q/b，允许为正。
        margin = (r-1)*(1+y)
        for i, j in product(range(-20, 41), repeat=2):
            f, g = Q(i, 16), Q(j, 16)
            if f <= r*g + margin and g <= r*f + (r-1):
                e = max(0, abs(f)-r*abs(g))
                assert e <= min(abs(f), margin)
                count += 1
    # z'=1+s，化成无相消的商，再核对 s=0 的常数。
    for shift in [Q(0)] + [Q(1, 2**i) for i in range(1, 51)]:
        value = (5 + 9*shift + 3*shift**2) / (4*(1+shift)**3)
        if shift:
            r = 1+4*shift/3
            assert value == (1-r/(1+shift)**3)/(r-1)
        else:
            assert 2*value**2 == Q(25, 8)
        count += 1
    return count


def check_growth():
    """W20b–d 的两次延长和从有限长度到无限端的余项。"""
    count = 0
    for d in range(3, 13):
        e = Q(1, 2*d**3)
        roots = [1-e, 1+e, Q(1)]
        for weights in ([1, 1, 1], [Q(3, 7), Q(1, 3), Q(4, 9)]):
            # F(s,t) 的每次延长都沿另一条实整数幂和进行。
            def curve(s, t):
                return sum(w*a**(s*t) for a, w in zip(roots, weights))
            for t in [1, 2, d]:
                grid = [curve(s, t) for s in range(1, d+3)]
                diffs = [z-2*y+x for x, y, z in zip(grid, grid[1:], grid[2:])]
                early = grid[0] + (d-1)*(grid[1]-grid[0])
                final = early + sum((d-2-i)*diffs[i] for i in range(d-2))
                assert final == grid[d-1]
                assert max(diffs) <= 2*sum(
                    w*a**t*(a**t-1)**2 for a, w in zip(roots, weights))
                count += 1
        # 一条满足固定旁观边 s D(s) 非增的有限谱顶曲线。
        for k in range(2, 8):
            def rate(x, y):
                return Q(1, 10) + Q(1, x**k) + Q(1, y**k) + Q(1, (x*y)**k)
            assert rate(d, d) <= Q(1, 10) + 2*rate(1, 1)/d**2
            count += 1
    return count


def check_one_axis():
    count = 0
    for n in (16, 64, 256, 1024, 4096, 65536, 1048576):
        for u in (4, 5, 6):
            t = 8+u
            e = 1/sqrt(n)
            diag = cosh(t*e)
            off = sinh(t*e)
            g = exp(t*e)*expm1(t*n**(-3))/n
            a, b = diag+g, off+g
            zz = a*a + b*b + (n-2)*g*g
            close(zz, cosh(2*t*e)+exp(2*t*e)*expm1(2*t*n**(-3))/n)
            close(n*a, exp(t*(e+n**(-3))) + (n//2-1)*exp(t*e) + n//2*exp(-t*e))
            assert n*(b+(n-2)*g) >= t*sqrt(n)*(1-1e-13)
            if n >= 1024:
                assert n*(b*b+(n-2)*g*g) <= 2*t*t
                assert n*(a-1) <= t*t
            # 对径条件核在两种非恒定空间上的两个真实特征值。
            pair = (a*a+b*b-2*g*g)/zz
            odd = (a*a-b*b)/zz
            assert 0 <= odd <= pair <= 1 + 1e-13
            if n >= 1024:
                p = max(1, n//(4*t*t))
                theta = 1 + (n//2-1)*pair**(2*p) + n//2*odd**(2*p)
                assert theta > n/2
                # p=N 时也保留整个交换偶子空间的固定比例。
                theta = 1 + (n//2-1)*pair**(2*n) + n//2*odd**(2*n)
                assert theta > .49*n
            count += 1
    return count


def check_peak():
    """W22 的谱端截取算术。仅检查迹，不假装构造两方向 Wilson 模型。"""
    count = 0
    for a in (.23, .6, 1.1):
        for j in (20, 40, 80, 120):
            x = 2**j
            t = log(x)/a
            k = x**(-.4)
            # 一高正根，两条小斜率及其余平台，移动短边后正根下降。
            for u, v in ((a, k), (.6*a, 1.)):
                z = (x-2) + 2*cosh(t/sqrt(x)) + exp(t*u)
                picked = (x-2) + 2*cosh(t/sqrt(x)) + v*exp(t*u)
                assert 0 < picked <= z
                assert abs(picked/x-1) <= 2*x**(-.4) + 1e-12
                goal = 2 if u == a else 1
                assert abs(z/x-goal) <= 2*x**(-.4)+1e-12
                count += 1
            # 冷态和普通态的二元相对熵。
            p = 1/j
            q = 1-k
            d = q*log(q/p)+(1-q)*log((1-q)/(1-p))
            assert d >= q*log(1/p)-log(2)
    return count


if __name__ == "__main__":
    print("线平均异号", check_votes())
    print("二维真换轴与反射奇核", check_cuts())
    print("正核分组、谱差及迹界", check_stencil())
    print("七点插值及三角差", check_grid())
    print("最大原子与幂和", check_entropy())
    print("压强截取", check_pressure())
    print("双向同序及显式压强系数", check_order())
    print("两次延长与有限边余项", check_growth())
    print("单轴严格正半群", check_one_axis())
    print("正峰端点截取", check_peak())
    print("W2–W24 的有限核查通过")
