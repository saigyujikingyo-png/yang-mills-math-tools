"""从项目根用 python3 -B math_tools/handoffs/2026-12-13/physical-alias91/check.py 复算。

只用标准库。周期换基、有限高斯配分、单位平均和反向例全部按整数或有理数算。
不读兄弟目录的程序或输入，不写文件。
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, floor, gcd, prod

PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def units(q):
    return [x for x in range(q) if gcd(x, q) == 1]


def mobius(q):
    d, sign = 2, 1
    while d*d <= q:
        if q % d == 0:
            q //= d
            sign *= -1
            if q % d == 0:
                return 0
        d += 1
    return sign if q == 1 else -sign


@lru_cache(maxsize=None)
def ramanujan(q, l):
    # 枚举全部 d 后用排容删除非单位。每条完整小圆的字符和均为整数。
    value = sum(mobius(q//a)*a for a in range(1, q+1) if q % a == l % a == 0)
    return F(value, len(units(q)))


def add(s, u, t, v):
    return tuple(s*x+t*y for x, y in zip(u, v))


def verify_periods():
    trials = 0
    for p in PRIMES:
        for q in (p, 2*p, 4*p):
            assert {pow(d, -1, q) for d in units(q)} == set(units(q))
            for d in units(q):
                r = pow(d, -1, q)
                k = (r*d-1)//q
                assert r*d-k*q == 1
                for h in (F(0), F(2, 17), -F(1, 1024), F(31, 13)):
                    # A5 保留整根 L，不把它在 x 上的分量先取模。
                    u = F(1, 2*p)
                    c = 2*p*h
                    V, Y = (F(1, q), c/q, d*u), (0, 0, q*u)
                    L, T = add(q, V, -d, Y), add(r, V, -k, Y)
                    assert L == (1, c, 0) and T == (F(r, q), r*c/q, u)
                    assert add(-k, L, d, T) == V and add(-r, L, q, T) == Y
                    trials += 1
                for j in (-p*p-1, -2, 0, 1, p**3+2):
                    # (74) 同一新角。q=4p 是同构的额外检查。
                    assert F((q//p)*j*d*r, q) % 1 == F(j, p) % 1
                    trials += 1
        for l in range(-4*p, 4*p+1):
            cp = F(p*int(l % p == 0)-1, p-1)
            assert ramanujan(p, l) == cp
            assert ramanujan(2*p, l) == (-1)**(l % 2)*cp
            assert ramanujan(4*p, l) == (1, 0, -1, 0)[l % 4]*cp
            c2 = ramanujan(2*p, l)
            # B6 的两个单侧上端逐项成立。
            assert c2-cp <= F(2, p-1)*(l % 2) <= F(2, p-2)*(1-c2)
            trials += 1
        assert ramanujan(2*p, p)-ramanujan(p, p) == -2
        assert ramanujan(2*p, 1)-ramanujan(p, 1) == F(2, p-1)
    return trials


def determinant(matrix):
    """Bareiss 消元。这里的矩阵正定，每个主子式均严格正。"""
    a = [row[:] for row in matrix]
    prev, n = 1, len(a)
    for k in range(n-1):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1, n):
            for j in range(k+1, n):
                num = a[i][j]*pivot - a[i][k]*a[k][j]
                a[i][j], rem = divmod(num, prev)
                assert rem == 0
            a[i][k] = 0
        prev = pivot
    assert a[-1][-1] > 0
    return a[-1][-1]


def gaussian_trace(dim, reduce_site):
    """复标量场，质量平方为 1，每条正向格边加 |φ_i−φ_j|²。"""
    sites = list(product(*(range(n) for n in dim)))
    index = {v: i for i, v in enumerate(sites)}
    a = [[int(i == j) for i in range(len(sites))] for j in range(len(sites))]
    for i, v in enumerate(sites):
        for axis in range(3):
            w = list(v)
            w[axis] += 1
            j = index[reduce_site(*w)]
            a[i][i] += 1
            a[j][j] += 1
            a[i][j] -= 1
            a[j][i] -= 1
    return F(1, determinant(a))


@lru_cache(maxsize=None)
def old_trace(p, width, q, sx, sy):
    # 原 t 长 2p/q，y 长 q，旧时间缝按格点计数。
    t0 = 2*p//q

    def reduce_site(t, x, y):
        r, t = divmod(t, t0)
        return t, (x-r*sx) % width, (y-r*sy) % q

    return gaussian_trace((t0, width, q), reduce_site)


@lru_cache(maxsize=None)
def new_trace(p, width, k, r):
    # 新时间 y 长 1，斜空间的 L 是 (2p,2pk,0)，新时间缝为 rL/(2p)。
    def reduce_site(t, x, y):
        t, x = t-r*y, x-r*k*y
        s, t = divmod(t, 2*p)
        return t, (x-2*p*k*s) % width, 0

    return gaussian_trace((2*p, width, 1), reduce_site)


def verify_gaussian():
    checks, strict = 0, 0
    for p, width in ((3, 4), (3, 7), (5, 4), (5, 5)):
        unshifted = old_trace(p, width, 2*p, 0, 0)
        for k in range(width):
            # L_x/(2p)=k 格，允许 L_x/width 非整数。
            z = [new_trace(p, width, k, r) for r in range(2*p)]
            assert z[0] <= unshifted
            averages = []
            for q in (2*p, p):
                vals = []
                for d in units(q):
                    r = pow(d, -1, q)
                    orig = old_trace(p, width, q, 2*p*k//q, d)
                    assert orig == z[(2*p//q)*r]
                    vals.append(orig)
                    checks += 1
                averages.append(sum(vals)/len(vals))
            a, b = averages
            odd = (z[0]-z[p])/2
            odd_at_p = sum((-1)**r*v for r, v in enumerate(z))/(2*p)
            assert odd >= odd_at_p >= 0
            assert a-b == F(2, p-1)*(odd-p*odd_at_p)
            assert a-b <= 2*odd/(p-1) <= 2*(unshifted-a)/(p-2)
            strict += int(z[0] < unshifted)
        if width % p == 0:
            # B8 中两张不同矩形的全部缝，并对 b,d 作共同平均。
            before, after = 0, 0
            for b in range(p):
                for d in units(p):
                    r = pow(d, -1, p)
                    v = old_trace(p, width, p, b*width//p, d)
                    w = old_trace(p, width, 2*p, b*r*width//p, 2*r)
                    assert v == w
                    before += v
                    after += w
                    checks += 1
            assert before == after > 0
    assert strict > 0
    return checks, strict


def verify_ramanujan_projection():
    checks = 0
    for p in PRIMES:
        for x, y in product(range(p), repeat=2):
            avg = sum(ramanujan(p, (y+j*x) % p) for j in range(p))/p
            assert avg == int(x == 0)*ramanujan(p, y)
            checks += 1
    return checks


def trace_table(kind, p):
    out = {}
    for n in product(range(p), repeat=3):
        nonzero = sum(x != 0 for x in n)
        if kind == 'axes':
            out[n] = 3 if nonzero == 0 else int(nonzero == 1)
        else:
            out[n] = (p-1)**2 if nonzero == 0 else int(nonzero == 3)
    return out


def verify_modular():
    # 单位平均后取实部。整数系数沿每个非零余数恰好相同，无浮点误差。
    tests = 0
    for p in (3, 5, 7, 11):
        for kind in ('axes', 'full'):
            w = trace_table(kind, p)
            z = sum(w.values())
            for j in range(p):
                coeff = Counter()
                h = oblique = total = 0
                for (a, b, c), mass in w.items():
                    if a != 0:
                        total += mass
                        h += mass*int(b == 0)
                        oblique += mass*int((b-j*a) % p == 0)
                        coeff[(a*j) % p] += mass*(p*int(b == 0)-1)
                assert len({coeff[r] for r in range(1, p)}) == 1
                assert p*oblique == total+coeff[0]-coeff[1]
                assert oblique <= h+F(2*z, p)
                if j == 0 and kind == 'axes':
                    assert oblique == p-1 < p*w[1, 0, 0] <= 2*oblique
                if j and kind == 'full':
                    assert h == 0 and p*oblique == z
                tests += 1
            for a, b in product(range(p), repeat=2):
                if (a, b) == (0, 0):
                    continue
                line = sum(w[d*a % p, d*b % p, c]
                           for d in range(1, p) for c in range(p))
                for c in range(p):
                    assert p*w[a, b, c] <= 2*line
                    tests += 1
    return tests


def endpoint_coefficients(p):
    # COUNTERS 的稀疏大原子模型。存储 pW 的根单位和系数，未代入复数。
    omega = list(product((-1, 1), repeat=3))
    coeff = {}
    for v in product(range(p), repeat=3):
        C = Counter({0: 24 + p*int(all(x in (1, p-1) for x in v))
                     + 32*p*int(v == (0, 0, 0))})
        for j in range(3):
            for a in omega:
                for d in units(p):
                    if all(d*v[k] % p == a[k] % p for k in range(3) if k != j):
                        C[(a[j]*pow(d, -1, p)-d*v[j]) % p] += 1
        assert all(C[k] == C[-k % p] for k in range(p))
        lower = C[0]-sum(C[k] for k in range(1, p))
        assert lower >= p*int(v == (1, 1, 1))
        coeff[v] = C
    return coeff


def verify_endpoint():
    tests = 0
    for p in (3, 5, 7):
        coeff = endpoint_coefficients(p)
        # pF 与投影前的齐次轨道逐系数比较，使用 1+ζ+...+ζ^(p−1)=0。
        for b in product(range(p), repeat=3):
            result = Counter()
            for v, c in coeff.items():
                phase = sum(x*y for x, y in zip(b, v))
                for k, w in c.items():
                    result[(k+phase) % p] += w
            u = (1,)+b
            result[0] -= 32*p+24*p**3*int(not any(b))
            for j, x in enumerate(u):
                if x:
                    v = [u[l]*pow(x, -1, p) for l in range(4) if l != j]
                    for a in product((-1, 1), repeat=3):
                        result[sum(c*d for c, d in zip(v, a)) % p] -= p
            assert len({result[k] for k in range(p)}) == 1
            tests += 1
    return tests


def interpolant_weights(nodes):
    return [prod(F(y, y-x) for y in nodes if y != x) for x in nodes]


def verify_stress():
    # 在所有被测素数上混叠，或对每个素数单独更改 L。
    hidden = prod(PRIMES)
    assert all(hidden % p == 0 and ramanujan(p, hidden) == 1 for p in PRIMES)
    assert all((1+(p-1)*1) % p == 0 for p in PRIMES)
    # 有号和为零并不蕴含绝对差小。
    a, h = (9, 1), (1, 9)
    assert sum(a) == sum(h) and sum(abs(x-y) for x, y in zip(a, h)) == 16
    # 去掉粗整数上端后，全体近整数检验都可同时为零。
    den = range(16, 33)
    giant = prod(q*q-1 for q in den)
    assert all(giant % (q*q-1) == 0 for q in den)
    # 单步和大步长四阶差分，核实函数的下端及三次多项式的消去。
    for h in (1, 2, 4, 8):
        coef = [(-1)**j*comb(4, j) for j in range(5)]
        pts = [128+j*h for j in range(5)]
        delta = sum(F(c, x*x-1) for x, c in zip(pts, coef))
        assert delta >= F(120*h**4, max(pts)**6)
        assert all(sum(c*x**k for c, x in zip(coef, pts)) == 0 for k in range(4))
    # 外推时节点只在窄簇内会急剧放大误差。
    nodes = list(range(12, 24))
    cluster = list(range(1200, 1212))
    a = interpolant_weights(nodes)
    b = interpolant_weights(cluster)
    assert sum(a) == sum(b) == 1
    assert sum(map(abs, b)) > 10**18*sum(map(abs, a))
    # 在二进制各位取零的反面测试。单个起始角不能代替全部角。
    p = 101
    assert F(2*10, (2*p)**2) < F(1, 1000)
    assert F((p-1)//2, p) > F(1, 4)
    # 1...2^J 的有限几何质量，精确差分仅留下首尾，且非零总权为 J。
    for J in (5, 17, 61):
        c = Counter({1 << j: 1 for j in range(J)})
        d = Counter({2*n: w for n, w in c.items()})
        assert sum(abs(c[n]-d[n]) for n in c.keys() | d.keys()) == 2
        assert sum(c.values()) == J
    # 严格幂次只需对 2−ρ 的线性系数作有理数检查。
    assert 2-F(288, 4096) > 0
    assert F(1, 2)-F(128, 4096) > F(1, 4)
    assert 1-F(3, 10) == F(7, 10)
    assert F(2, 1024) < F(1, 256) < F(1, 64)
    assert F(128, 256) == F(1, 2)
    return len(str(giant)), floor(sum(map(abs, b))/sum(map(abs, a)))


def verify_fixed_slice():
    """D2–D5 的换基、相位差商和多项式插值，按共同周长 2 计算。"""
    checks = 0
    for q in (24, 64, 80, 127):
        for n in (1, 2, q//8):
            for w in (F(0), F(1, 31), F(1, 16), F(1, 2**41)):
                phi = F(1, 2*q)/(1-w)-F(1, q)
                grid = []
                for j in range(n+1):
                    t, lam = F(1, q+j), F(j, q)
                    h = t+2*phi
                    x = (q+j)*(t+h)
                    u = t+h
                    assert x-(q+j)*(h-t) == 2
                    assert t*x == u and h-t == 2*phi
                    assert F(7, 8) <= x <= F(16, 15)
                    assert F(7, 9) <= q*u <= F(16, 15)
                    assert h/x == (1-1/x)/(q+j)
                    # 差商不用数值微分。
                    z = w+F(1, 10**9)
                    a, b = 1-lam+2*lam*w, 1-lam+2*lam*z
                    assert x == a/(1-w)
                    other = (1-(1-z)/b)/(q+j)
                    assert (other-h/x)/(z-w) == 1/(q*a*b)
                    if j:
                        assert 4*j/a**3 >= 4
                    else:
                        assert h/x == w/q
                    grid.append(u)
                    checks += 1
                factors = interpolant_weights([grid[0]-g for g in grid[1:]])
                for j, f in enumerate(factors, 1):
                    assert f == (-1)**(j-1)*comb(n, j)*(1+F(j, q))**(n-1)
                for k in range(n+1):
                    error = grid[0]**k-sum(a*x**k for a, x in zip(factors, grid[1:]))
                    assert error == (prod(grid[0]-x for x in grid[1:]) if k == n else 0)
                    checks += 1
                assert (4*q)**n*error <= F(8, q)**n*factorial(n)
    assert F(7, 9)-F(1, 4) > F(1, 2)
    assert F(3, 2*1024) < F(1, 65*8)
    assert F(7, 1024) < F(1, 128)
    return checks


def verify_prime_windows():
    """有限区间实际枚举。短区间定理的证明在 PRIMES.md。"""
    top = 2**20
    is_prime = bytearray(b'\x01')*(top+1)
    is_prime[:2] = b'\x00\x00'
    for i in range(2, 2**10+1):
        if is_prime[i]:
            is_prime[i*i::i] = bytes(1+(top-i*i)//i)

    def exp_negative(x, degree):
        # 0<=x<=0.8，奇阶给下端，偶阶给上端。
        return sum((-x)**k/factorial(k) for k in range(degree+1))

    counts = []
    for r in (F(1, 10), F(1, 60), F(1, 300)):
        for center, lo, hi in ((top//2, 4, 2), (top, 8, 6)):
            left = floor(center*exp_negative(lo*r, 12))+1
            right = floor(center*exp_negative(hi*r, 13))
            counts.append(sum(is_prime[left:right+1]))
        assert exp_negative(8*r, 13) > F(2, 5)
        assert exp_negative(2*r, 12)*(1+r) < 1
    assert min(counts) > 100
    assert F(3*12+1, 4) < 12-2
    assert 3*(10+2) == 36
    return counts


if __name__ == '__main__':
    print("周期基、单位字符和单侧界", verify_periods())
    print("有限复高斯配分恒等式和严格去缝例", *verify_gaussian())
    print("整块零项的模投影", verify_ramanujan_projection())
    print("模线两端", verify_modular())
    print("临界模型的齐次 Fourier 轨道", verify_endpoint())
    print("混叠整数的位数和外推放大倍数下整", *verify_stress())
    print("固定斜空间的换基、差商和插值", verify_fixed_slice())
    print("两轮短素数窗口的有限枚举", *verify_prime_windows())
