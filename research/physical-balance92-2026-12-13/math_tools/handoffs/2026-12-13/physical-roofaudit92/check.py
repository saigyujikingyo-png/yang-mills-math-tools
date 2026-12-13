"""独立核验第 92 轮条件定理的有限计算。仅读，标准库，禁用浮点判定。"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import ceil, comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RHO = Q("1.7972103521")
MU = Q("4e-13")
GAMMA = Q(1, 3) - Q("1e-13")
EPS = Q("1e-16")
SIGMA = EPS * (1 - 3 * GAMMA)
THETA = SIGMA / 10
ALPHA = (None, Q(1), Q(99, 100), GAMMA)


def fixed(n, places):
    """固定小数位。调用方先用严格整数包围。"""
    unit = 10**places
    return f"{n // unit}.{n % unit:0{places}d}"


def threshold():
    """用 I(a,b) 的算术几何平均恒等式消去 π。"""
    scale = 10**92
    a_lo = isqrt(2 * scale**2)
    a_hi = a_lo + 1
    b_lo = b_hi = scale
    assert a_lo**2 < 2 * scale**2 < a_hi**2
    for _ in range(7):
        u, v = a_lo * b_lo, a_hi * b_hi
        low, high = isqrt(u), isqrt(v) + 1
        assert low**2 <= u <= v < high**2
        a_lo, a_hi = (a_lo + b_lo) // 2, (a_hi + b_hi + 1) // 2
        b_lo, b_hi = low, high
    lo = Q(3 * min(a_lo, b_lo), 2 * scale)
    hi = Q(3 * max(a_hi, b_hi), 2 * scale)
    n = lo * 10**60 // 1
    assert n < lo * 10**60 <= hi * 10**60 < n + 1
    assert Q("1.79721035210338831115988373842048") < lo
    assert hi < Q("1.79721035210338831115988373842049")
    assert lo - RHO > Q("3.388e-12") and hi - RHO < Q("3.389e-12")
    print("ρ* 严格下端", fixed(n, 60))
    print("ρ* 严格上端", fixed(n + 1, 60))
    return lo, hi


def budgets(lo, hi):
    """κ 和端部截断只取有理数。A 的上界和 d 的上界同时取最差值。"""
    assert Q("0.3333") < GAMMA < Q(1, 3)
    assert 0 < EPS < min(Q("1e-9"), MU / 2000)
    assert SIGMA == Q("3e-29") and THETA == Q("3e-30")
    assert 225 * EPS < 1 - 300 * EPS
    assert 325 * EPS < 1 and 225 * EPS < Q(1, 2)
    assert 2 * THETA < MU and RHO < lo < hi < Q("1.798")
    # π > 3 即可给 |A'| < 13。
    assert 2 * (Q(25, 6)**2 + 2) / 3 < 13
    p = RHO + MU
    kappa = cut = Q("1e-14")
    k, truncation = 1 + kappa, Q("1e-28")
    inner = k - Q("1e-31")
    tilt = Q("1e-32")
    err, zeta, gain = Q("1e-31"), Q("1e-33"), Q("1e-27")
    eta = THETA / 400
    assert 1 < inner < k and 25 * kappa < 1
    assert 4 * zeta < err / 4
    for j in (2, 3):
        alpha = ALPHA[j]
        r = alpha / (1 + alpha)
        b = j - RHO - 2 * MU
        s = p / b + MU
        d = 1 + s + MU
        an = Q(50, 49) if j == 2 else 3 / lo + 13 * (Q(1, 4) - r)
        assert Q("0.24") < r < Q(1, 2) and 1 / alpha < 4
        assert (j == 3 and r < Q(1, 4)) or (j == 2 and r > Q("0.49"))
        assert 0 < b and 1 < p / b < s and 1 + s < d < min(10, 2 * s)
        assert b * d < 4 and b * gain / 4 > 100 * eta < THETA / 2
        assert gain < (d - 1 - s) / 2
        assert j * (1 - 300 * EPS) - p - b == MU - 300 * j * EPS > 0
        assert 1 + j * alpha - (j - 1) * ALPHA[j - 1] > 0
        assert 2 * p / alpha < 100
        assert 2 * an < 5  # π < 4 给 J < 2A。
        assert 1 < an <= Q(25, 12)
        # 对 d 的导数非正，故把 d 直接置为最大值。
        assert (1 - truncation) * k * (1 - an * kappa / (1 - cut)) < 1
        margin = d - (d - 1) * an
        surplus = ((1 - truncation) * (d * k - 1)
                   * (1 - an * kappa / (1 - cut)) - (d - 1))
        assert margin > (Q("0.819") if j == 2 else Q("2.18e-12"))
        assert surplus > Q("2.1e-26") > 4 * gain
        # 右弧余量。K^(1/r) < K^5，dK-1 > 1/10。
        assert tilt * s * k**5 < truncation / 40
        assert d * (k - inner) < truncation / 40
        assert err + tilt * s * k**5 + d * (k - inner) < truncation / 10
        print(f"j={j} 余量乘 10^15 下整", margin * 10**15 // 1,
              "检验净增益乘 10^28 下整", surplus * 10**28 // 1)
    repeats = ceil((RHO - 1) / THETA)
    assert (repeats - 1) * THETA < RHO - 1 <= repeats * THETA
    assert (1 + SIGMA / 2) * (1 - THETA) > 1 + 2 * THETA
    print("δ 降到零的次数上界", repeats)
    # d 临界支配所有 d 更小的外部预算，不能以单次大跳越过。
    for rho in (Q("1.797210352104"), Q("1.798")):
        d = 3 / (3 - rho)
        assert d - (d - 1) * 3 / hi < 0 and rho > hi


def roof(v, v0, alpha):
    if v <= v0:
        return alpha * v, alpha
    if v <= 2 * v0:
        return (alpha * v + (2 - alpha) * (v - v0)**2 / (2 * v0),
                alpha + (2 - alpha) * (v - v0) / v0)
    return (3 * alpha / 2 + 1) * v0 + 2 * (v - 2 * v0), Q(2)


def log_time(w, v0, alpha, diameter):
    f, derivative = roof(sum(w), v0, alpha)
    f += sum((x - y)**2 / diameter for i, x in enumerate(w) for y in w[:i])
    return f, derivative + 2 * sum(w[0] - x for x in w[1:]) / diameter


def geometry():
    """对称后令第一边最长，其余边取全部整数差。含并列、端点及跨接点样例。"""
    diameter, count, local = Q(8), 0, 0
    for j in (2, 3):
        alpha = ALPHA[j]
        before = local
        v0 = Q(300 if j == 2 else 60)
        for top in range(int(5 * v0 / j + diameter) + 1):
            for rest in product(range(int(diameter) + 1), repeat=j - 1):
                w = [Q(top)] + [Q(top - gap) for gap in rest]
                v = sum(w)
                if min(w) < 0 or v > 5 * v0:
                    continue
                value, derivative = log_time(w, v0, alpha, diameter)
                assert value >= alpha * v and derivative >= alpha
                assert v < 3 * v0 or value >= v
                if max(rest) >= 3 * diameter / 4:
                    assert derivative >= alpha + Q(3, 2)
                count += 1
                if top <= 2 * diameter or v >= 3 * v0 or derivative > Q("1.01"):
                    continue
                for h in (Q(-1), Q(-1, 2), Q(1, 2), Q(1)):
                    changed = [w[0] + h] + w[1:]
                    assert min(changed) >= 0 and sum(changed) <= 5 * v0
                    assert max(changed) - min(changed) <= diameter
                    trial, _ = log_time(changed, v0, alpha, diameter)
                    assert 0 <= trial - value - derivative * h <= (1/v0 + 2/diameter)*h**2
                    local += 1
        assert local > before
    print("形状与双向变动样例", count, local)


def seams():
    """旧周期乘 q，新时间乘模逆，各列均以本轴周期量纲表示。"""
    bases, projections = 0, 0
    for j in (2, 3):
        for q in (2, 3, 5, 7, 11):
            rows = list(product(range(q), repeat=j))[1:]
            for row in rows:
                for axis, a in enumerate(row):
                    if not a:
                        continue
                    inv = pow(a, -1, q)
                    quotient, residue = divmod(inv * a, q)
                    assert residue == 1 and -inv * a + quotient * q == -1
                    # 行列式为 -1，其余留在旧空间的坐标列为单位阵。
                    old = [Q(1)] + [Q(e, q) for e in row]
                    pure = [q * x - y for x, y in zip(old, (0,) + row)]
                    assert pure == [q] + [0] * j
                    new = [inv*x - (inv*x // 1) for x in old[1:]]
                    assert new[axis] == Q(1, q)
                    assert all(new[i] == Q((inv * row[i]) % q, q) for i in range(j))
                    # 新时间是 X_axis/q，新短边的缝为 inv/q。
                    assert Q(inv, q) * pure[0] == inv
                    bases += 1
            # 非平凡余类上，去掉零角后各相位计数相差一个单位。
            for target in rows:
                counts = [0] * q
                for row in rows:
                    counts[sum(x*y for x, y in zip(row, target)) % q] += 1
                assert counts[0] + 1 == q**(j-1)
                assert counts[1:] == [q**(j-1)] * (q - 1)
                projections += 1
    print("换基及非零 Fourier 余类样例", bases, projections)


def cmul(z, w):
    x, y = z
    u, v = w
    return x * u - y * v, x * v + y * u


def cpow(z, n):
    out = (1, 0)
    for _ in range(n):
        out = cmul(out, z)
    return out


def rotations():
    """取 z/s=(u+iv)^(1+c)，相位校正后 S_h/s=u^(1+c)。"""
    count = negative = 0
    for c in (1, 2, 3):
        for u in range(2, 26):
            for v in range(1, 50):
                # 每个中间幂都在上半平面，保证未越主辐角。
                if any(cpow((u, v), k)[1] <= 0 for k in range(1, c + 2)):
                    continue
                z = cpow((u, v), c + 1)
                rotated = cmul(z, cpow((u, -v), c))
                norm = u*u + v*v
                assert rotated == (norm**c * u, norm**c * v)
                assert Q(rotated[0] * u**c, norm**c) == u**(1+c)
                count += 1
                negative += int(z[0] < 0)
    assert cpow((2, 1), 4) == (-7, 24) and negative > 0
    print("转动样例及原实部为负的样例", count, negative)


def controls():
    # T1–T3 的局部退化表。m=t^(4·10^30)，B=m t^12，P=Q=m t^9。
    scale = 4 * 10**30
    assert THETA * scale == 12 and 100 * (THETA / 400) * scale == 3
    for t in range(2, 21):
        assert Q(t**9, t**12) == Q(1, t**3)
        assert Q(t**9, t**12) > Q(1, t**12)
    for k in range(1, 1000):
        assert 0 < isqrt(k) <= 3*k < 12*k
    # 单个反演式不足。a=α=1，exp(ℓ)=2，λ=-1，s=2，无第二列。
    lam, s = -1, 2
    laplace = Q(2)**(lam-s) / (s-lam)
    assert 2**s * laplace == Q(1, 6)
    assert 2**s * laplace + Q(2)**lam / (lam-s) == 0
    for bound in (Q(1, 2), Q(1), Q(4, 3), Q("1.999999999999")):
        for x in (Q(-1000), Q(-1), Q(0), Q(1, 4), bound):
            factor = (x-bound) / ((x-s)*(s-bound))
            assert factor == 1/(x-s) + 1/(s-bound) >= 0
            assert (factor == 0) == (x == bound)
    # 末步 h 的两个可选值。只需 log 2 > 2/3。
    assert Q(112, 2**15) < 7 * Q(2, 3) / 2**10
    assert Q(112, 2**20) < Q(7, 23*2**11) < Q(1, 2**12)
    assert Q(112, 128) < 1 and 0 < THETA < Q(1, 128)
    assert Q(112, 2**27) < Q(1, 2**20)
    for exponent in range(23, 1025):
        assert exponent - 16 >= max(7, Q(7, 23)*exponent)
    assert Q(16, 2**15) > Q(3, 2**19)
    # 第 88 轮递推的指数余量。
    for j in range(60):
        start = 2 * (16 * 2**j + 6*j + 96)
        stop = 16 * 2**(j+1) + 6*(j+1) + 96
        assert start - 3 * (29 + 2*j) == stop + 3
        assert start <= 224 * 2**j
    print("弱局部输入、第二反演抵消、终点尾和及固定秩递推均已核对")


def fixed_slice():
    """独立检查同一斜空间、相位曲线和外推矩。"""
    cases = 0
    for q, n in ((64, 8), (81, 10), (152, 19)):
        for w in (Q(0), Q(1, 64), Q(1, 23), Q(1, 16)):
            phi = 1 / (2 * q * (1 - w)) - Q(1, q)
            values = []
            for j in range(n + 1):
                t = Q(1, q + j)
                h = t + 2 * phi
                u = t + h
                x = (q + j) * u
                assert x - (q + j) * (h - t) == 2
                assert Q(7, 8) <= x <= Q(16, 15)
                assert Q(7, 9) <= u * q <= Q(16, 15)
                assert h / x == t * (1 - 1 / x)
                assert x == (1 - Q(j, q) + 2 * j * w / q) / (1 - w)
                if j == 0:
                    assert h / x == w / q
                values.append(u)
            weights = [(-1)**(j-1)*comb(n, j)*(1 + Q(j, q))**(n-1)
                       for j in range(1, n+1)]
            for degree in range(n):
                assert sum(a * x**degree for a, x in
                           zip(weights, values[1:])) == values[0]**degree
                cases += 1
    for p in (3, 5, 7, 11, 97):
        for degree in range(2*p):
            char = Q(p*(degree % p == 0) - 1, p-1)
            diff = ((-1)**degree - 1) * char
            assert diff <= Q(2, p-1)
            if degree == p:
                assert diff == -2
    print("斜空间外推矩样例", cases, "已核对单位字符单侧方向")


def hermite():
    """重复节点直接在 Newton 表内用相应的导数值。"""
    cases = 0
    for power, nodes in ((12, [Q(3, 4), Q(7, 8), Q(1)]),
                         (20, [Q(7, 8)] * 3),
                         (20, [Q(7, 8), Q(7, 8) + Q(1, 10**9), Q(1)])):
        z = [x for x in nodes for _ in range(2)]
        col = [x**(-power) for x in z]
        coeff = [col[0]]
        for order in range(1, len(z)):
            col = [((col[i+1] - col[i]) / (z[i+order] - z[i])
                    if z[i+order] != z[i] else
                    (-1)**order * comb(power + order - 1, order)
                    * z[i]**(-power-order)) for i in range(len(z)-order)]
            coeff.append(col[0])
        for x in z + [Q(i, 128) for i in range(129)]:
            y = coeff[-1]
            for i in reversed(range(len(z)-1)):
                y = y * (x-z[i]) + coeff[i]
            if x in nodes:
                assert x**power * y == 1
            assert x**power * y <= 1
            if x <= z[0]:
                assert y >= z[0]**(-power)
            cases += 1
    print("重复及近邻节点的 Hermite 下插值样例", cases)


def phase_rank():
    """有限原盒的有号跃迁。能量用 log 2 的整数倍，权均为分数。"""
    energies = [0, 1, 5, 12]
    g, g1, u, t, w, period = 4, Q(5, 2), 2, 4, 1, 20
    n = 5
    z = sum(Q(2)**(-period*e) for e in energies)
    half = sum(Q(2)**(-(period//2)*e) for e in energies)
    base = high = initial = low = backward = total = Q(0)
    matrix = [[Q(0) for _ in range(n)] for _ in range(n)]
    for p, ep in enumerate(energies):
        for q, eq in enumerate(energies):
            a = Q(2)**(-(period - 2*w - u)*ep - u*eq) / z
            b = a * Q(2)**(-t*(eq-ep))
            vec = [Q(int(i == 2*p+q)) if p < 2 and q < 2
                   else Q((-1)**(i+p)*(1+(i+q) % 3), 4) for i in range(n)]
            norm = sum(v*v for v in vec)
            base += a*norm
            total += b*norm
            if eq < ep:
                backward += b*norm
            if eq-ep >= g1:
                high += b*norm
            elif ep >= g-g1:
                initial += b*norm
            else:
                assert ep < g and eq < g
                low += b*norm
                for i, j in product(range(n), repeat=2):
                    matrix[i][j] += b*vec[i]*vec[j]
    assert total == high + initial + low and backward > 0
    assert high <= base * Q(2)**(-int(g1*t))
    # 行列均至多有四项且每项模不超过一，故 M=4 即可。
    exponent = (period//2 - 2*w - u - t)*(g-g1)
    assert exponent.denominator == 1
    assert initial <= n*4**2*half*Q(2)**(-int(exponent))
    rank = sum(matrix[i][i] > 0 for i in range(n))
    assert all(matrix[i][j] == 0 for i, j in product(range(n), repeat=2) if i != j)
    assert rank == sum(e < g for e in energies)**2 == 4 and n > rank
    print("两时距原盒样例的矩阵阶数、低窗有序对秩", n, rank)


def prime_shears():
    """模逆送横坐标 A 为 dA，纵频 d 为倒数。用整数多项式检验范数。"""
    for delta in (Q(3, 2), Q(1), Q(1, 2), Q(1, 40), Q(1, 10**20)):
        b = min(delta/8, Q(1, 16))
        eps = b/80
        assert -1 + 4*b + 3*eps < -Q(1, 2)
        assert (delta-3*b)/3 >= 5*b/3
        assert (b-eps)/2 > b/3 and b/3 > 6*eps
    shifts = (3, 6, 9, 12, 15, 18)
    fourier = norms = images = 0
    for q in (3, 5, 7, 11):
        rows = {}
        for x, y in product(range(q), repeat=2):
            # 纵向位置均为二次齐次式，叠加一份依赖横坐标的行常数。
            row = [1+(x+2*y) % q] * q
            row[(x**2+y**2) % q] += 2
            row[(x**2+3*x*y+2*y**2) % q] += 3 + (x == 0)
            rows[x, y] = row
        for (x, y), row in rows.items():
            for d in range(1, q):
                inv = pow(d, -1, q)
                right = rows[d*x % q, d*y % q]
                # 恒等式按 e_q(1) 的系数编码，允许多一整圈常数。
                diff = [row[i*inv % q] - right[i*d % q] for i in range(q)]
                assert len(set(diff)) == 1
                fourier += 1
        for h in shifts:
            norm = 0
            polynomial = [0] * q
            for (x, _), row in rows.items():
                norm += sum((row[(z + h*x) % q] - row[z])**2 for z in range(q))
                a = q*sum(c*c for c in row) - sum(row)**2
                assert a >= 0
                polynomial[0] += 2*a
                polynomial[h*x % q] -= a
                polynomial[-h*x % q] -= a
            polynomial[0] -= q*norm
            assert len(set(polynomial)) == 1
            norms += 1
    for radius, q in ((1, 43), (2, 83), (4, 157)):
        assert 19 * radius < (q - 1) // 2
        seen = [set() for _ in range(3)]
        for xyz in product(range(-radius, radius+1), repeat=3):
            if xyz == (0, 0, 0):
                continue
            k = max(range(3), key=lambda a: abs(xyz[a]))
            j = (k+1) % 3
            for h in shifts:
                coords = list(xyz)
                coords[j] += h*coords[k]
                assert h-1 <= Q(coords[j], coords[k]) <= h+1
                target = tuple(v % q for v in coords)
                assert target not in seen[k]
                seen[k].add(target)
                images += 1
    print("压缩与剪切样例的模逆行数、范数、互不相交像", fourier, norms, images)


def verify_manifest(path, root, upstream=False):
    def read(p):
        return {name: digest for digest, name in
                (line.split(maxsplit=1) for line in p.read_text().splitlines() if line)}
    expected = read(path)
    original = read(root / "SOURCES.sha256") if upstream else {}
    for name, digest in expected.items():
        data = (root / name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"文件版本不符 {name}")
        if upstream and original.get(name) != digest:
            raise ValueError(f"上游指纹不符 {name}")
    print(path.name, "已核对", len(expected))


def main():
    if not __debug__:
        raise RuntimeError("请禁用 Python 的 -O 选项以执行全部断言")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--october", type=Path, help="本地固定提交的根目录，须有 YM/ 及 SOURCES.sha256")
    parser.add_argument("--papers", action="store_true", help="核对项目内审计所读稿件指纹")
    args = parser.parse_args()
    lo, hi = threshold()
    budgets(lo, hi)
    geometry()
    seams()
    rotations()
    controls()
    fixed_slice()
    hermite()
    phase_rank()
    prime_shears()
    if args.papers:
        verify_manifest(HERE / "papers.sha256", HERE.parents[3])
    if args.october:
        verify_manifest(HERE / "sources.sha256", args.october, upstream=True)


if __name__ == "__main__":
    main()
