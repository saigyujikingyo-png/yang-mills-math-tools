"""第 89 轮物理热迹与整数动量的有限复算，只依赖 Python 标准库。"""

from collections import Counter
from fractions import Fraction as R
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, prod


def require(condition, message="复算条件失败"):
    if not condition:
        raise ArithmeticError(message)


def units(q):
    return [a for a in range(1, q + 1) if gcd(a, q) == 1]


def determinant(columns):
    n = len(columns)
    total = 0
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        total += (-1) ** inv * prod(columns[i][p[i]] for i in range(n))
    return total


def torus_basis():
    """时间、x、y、z 顺序。用整数列张成两个周期格。"""
    tested = 0
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 12, 15, 23):
        for a, b, c in product(units(q), (0, 1, q - 1), (0, 2, -3)):
            inv = pow(a, -1, q)
            y = (0, 0, q, 0)
            x = (0, q, 0, 0)
            z = (0, 0, 0, q)
            old = [(1, b, a, c), x, y, z]
            new = [(inv, b * inv % q, 1, c * inv % q), x, (q, 0, 0, 0), z]
            require(abs(determinant(old)) == abs(determinant(new)) == q**3)
            for vector in new:
                require(all((v - vector[0] * u) % q == 0 for v, u in zip(vector, old[0])))
            tested += 1
    return tested


def z2_wilson(q, shift):
    """四维 Z2 Wilson 小环面，时间 1，y 边 q，x,z 皆为 1。

    每个正面权 3，负面权 1。此处返回未除 Haar 的全积分整数。
    x,z 是自环，xz 面恒为正。xy、xt 和 zy、zt 各给一份 Ising 和。
    剩余 ty 面用周期二维 Z2 极值约束的秩计数。
    """
    ising = 0
    mask = (1 << q) - 1
    for word in range(1 << q):
        def defects(step):
            step %= q
            moved = ((word << step) | (word >> (q - step))) & mask
            return (moved ^ word).bit_count()
        ising += 3 ** (2 * q - defects(1) - defects(shift))
    plaquette = (1 << q) * (4**q + 2**q)
    return 3**q * ising**2 * plaquette


def direct_gauge_sum(q, shift):
    """直接枚举全部 4q 条边，用 q=2,3 校验上面的精确消元。"""
    shifts = (shift, 0, 1, 0)
    faces = []
    for k, (a, b) in product(range(q), combinations(range(4), 2)):
        face = 0
        for offset, direction in ((0, a), (shifts[a], b), (shifts[b], a), (0, b)):
            face ^= 1 << (4 * ((k + offset) % q) + direction)
        faces.append(face)
    return sum(3 ** (6 * q - sum((word & f).bit_count() % 2 for f in faces))
               for word in range(1 << (4 * q)))


def finite_models():
    for q in (2, 3):
        for a in range(q):
            require(z2_wilson(q, a) == direct_gauge_sum(q, a))
    for q in (5, 7, 8, 11, 13):
        values = {a: z2_wilson(q, a) for a in range(q)}
        for a in units(q):
            require(values[a] == values[pow(a, -1, q)])
        require(all(values[a] < values[0] for a in units(q)))
    # 真正带三向缝的离散标量谱。各轴 2cos(2πk/q) 的项用整数代表。
    def spectrum(q, b, a, c):
        counts = Counter()
        for x, y, z in product(range(q), repeat=3):
            t = -(x * b + y * a + z * c) % q
            counts[tuple(sorted(min(k, q - k) for k in (t, x, y, z)))] += 1
        return counts
    for q in (5, 7, 9, 11, 13):
        for a in units(q):
            h = pow(a, -1, q)
            require(spectrum(q, 2, a, -3) == spectrum(q, h * 2 % q, h, -3 * h % q))


def cyclotomic_projection():
    """以 ζ 的系数比较投影式 (4)。相差全一向量时在素阶根处仍相等。"""
    tested = 0
    for q in (2, 3, 5, 7, 11, 13, 17, 19):
        # 置 u0=1。q δ(ui=±uj) 对全部坐标对求和，额外加 2q δ(ui=0)。
        # 得到的每轴热权为 2+2cos(2πd/q)，另有非负对角线热权。
        table = Counter()
        for k in range(q):
            for x in range(3):
                u = [0, 0, 0]
                u[x] = k
                for exponent in (0, 0, k, -k):
                    table[tuple(u), exponent % q] += 1
            for x, y in combinations(range(3), 2):
                for sign in (-1, 1):
                    u = [0, 0, 0]
                    u[x], u[y] = k, sign * k % q
                    table[tuple(u), 0] += 1
        def transform(a):
            result = Counter()
            for ((r, d, v), j), amount in table.items():
                result[r, v, (a * d + j) % q] += amount
            return result
        for a in units(q):
            left = transform(a)
            right = transform(pow(a, -1, q))
            for r, v in product(range(q), repeat=2):
                diff = {left[r, v, e] - right[a*r % q, a*v % q, e] for e in range(q)}
                require(len(diff) == 1)
                tested += 1

        # 三条坐标线给出的反向检验，排除只靠一次换轴强写 q^3。
        axis = Counter()
        for k, i in product(range(q), range(3)):
            p = [0, 0, 0]
            p[i] = k
            axis[tuple(p)] += 1
        require(sum(axis.values()) == 3 * q)
        for (r, d, v), weight in axis.items():
            if r or v:
                plane = sum(w for (x, _, z), w in axis.items()
                            if (x or z) and (r*z-v*x) % q == 0)
                require(q * weight <= 2 * plane)
        if q >= 3:
            require(q**3 > 2 * sum(axis.values()))
    return tested


def diagonal_arithmetic():
    for q in (8, 11, 23, 128, 1024, 4099, 65537):
        values = []
        for l in (-1, 0, 1):
            t, x = R(1, q + l), 1 - R(l, q)
            h = -R(l, q * (q + l))
            u = t + h
            require(h / x == -R(l, q*q-l*l))
            require(h-t == -R(1, q))
            require((x-(q+l)*u, x-(q+l)*(h-t)) == (0, 2))
            require(t*x == u)
            values.append((t*q, x, u*q))
        for lo, center, hi in zip(*values):
            require(abs(lo + hi - 2*center) * q**2 < 5)
        # 固定普通空间长度的第二条斜缝，与前面固定斜空间长度区分。
        for l in (0, -1, 1, q//8, -(q//8)):
            U, u = R(1, q), R(l, q)
            v = u/(1-u*u)
            t, h = U/(1-u*u), -U*v
            diag_t, diag_x = U/(1+u), 2/(1-u)
            require(t+h == diag_t and h-t == -U/(1-u))
            require((q+l)*diag_t == 1 and 1-(q+l)*(h-t) == diag_x)
            require((h-t)/diag_x == -U/2 and diag_t*diag_x/2 == t)
            require((2*t/U-1)**2 == 1+4*v*v)
            require(diag_x/(2*q) == U/(1-u) and 2*q*diag_t == 2/(1+u))
    # 四阶差分消去三次整数多项式，检验 f(x)=(x²-1)^(-1) 的两端。
    for m in (2**14, 2**16, 2**20, 2**30, 2**46):
        start = m // 128
        for h in (1, m // 1024):
            nodes = [start + j*h for j in range(5)]
            require(nodes[-1] <= m // 64)
            def delta(f):
                return sum((-1)**j*comb(4, j)*f(x) for j, x in enumerate(nodes))
            require(delta(lambda x: x**3 + x**2 + x + 1) == 0)
            diff = delta(lambda x: R(1, x*x - 1))
            require(diff >= R(120*h**4, nodes[-1]**6))
            require(diff <= R(200*h**4, start**6))


def mobius_sums():
    # 归一 Ramanujan 和是有理数。递推按根的真实阶分组。
    def mu(n):
        value = 1
        p = 2
        while p*p <= n:
            if n % p == 0:
                n //= p
                if n % p == 0:
                    return 0
                value = -value
            p += 1
        return -value if n > 1 else value
    def ramanujan(a, n):
        return sum(d*mu(a//d) for d in range(1, a+1)
                   if a % d == 0 and n % d == 0)
    total = 0
    for a in range(1, 101):
        total += len(units(a))
        require(8*total >= a*a)
        for n in (-21, -5, 0, 2, 13, 30, 47, a):
            value = sum(ramanujan(d, n) for d in range(1, a+1) if a % d == 0)
            require(value == (a if n % a == 0 else 0))
    for e, prime, d in product(range(1, 9), (5, 7, 11), (-3, 1, 4)):
        if e % prime == 0:
            continue
        a = e*prime
        for x, y, z in product(range(-2, 3), repeat=3):
            n = y-d*prime*x + 3*z
            upper = 1 if (y+3*z) % prime == 0 else R(1, prime-1)
            require(abs(R(ramanujan(a, n), len(units(a)))) <= upper)


def plane_geometry():
    # 两种实际分母，第二个时间缝的新分子为 a 的逆。
    tested = 0
    for a in range(2, 18):
        for ell, b in product(units(a), (-5, -1, 0, 3)):
            q = 1009*a - pow(ell, -1, a)
            inv = (1+ell*q)//a
            require(0 < inv < q and inv*a % q == 1)
            require(inv*a*b % q == b % q)
            require(R(inv, q) == R(ell, a) + R(1, a*q))
            for ny in range(-3, 4):
                nx = -a*b*ny
                require(ell * nx % a == 0)
                require(R(inv*nx+b*ny, q).denominator == 1)
                tested += 1
    return tested


def constants():
    # 有理上下界只依赖正项级数和标准初等不等式。
    def exp_lower(x, n=20):
        return sum(x**i / factorial(i) for i in range(n+1))
    require(exp_lower(R(69, 100)) + R(1, 10**15) < 2)
    require(exp_lower(R(7, 10)) > 2)
    require(exp_lower(R(7, 20)) + R(1, 10**15) < R(10, 7))
    require(exp_lower(R(10)) > 16**2*11)
    require(exp_lower(R(8)) > 2002)
    require(exp_lower(R(1, 2)) > R(13, 8))
    require((1-R(8, 13))**2 > R(1, 7))
    # θ(N)-θ(N/8) 的常数，N≥2^14 时对数余项比递减。
    require(R(5, 8)*R(69, 100)-R(14*7, 10*128)-R(15*7, 10*2**14) > R(1, 4))
    require(20+6+5400 < R(32766, 4))
    require(R(8*3, 4096) < R(1, 21))
    require(2**22 // (2*8**3) == 4096)
    require(32766//8 > 8*300 and 112*R(9, 4) == 252)
    require(300*(1-R(1, 4096))-2 > 252)
    require(R(7, 20)*4095-2 > 252)
    require(R(24, 2**22) == R(3, 2**19))
    rho, r = R(21, 20), R(11, 10)
    c = 1 / (rho - 1/rho)
    require(c == R(420, 41))
    require(R(2, 3)*r**-3 > R(1, 2))
    require(R(8, 9)*(r**-2+1+r**2) < 3)
    require(4*rho**3 + 1 + rho + rho**2 <= 8)
    require(1/(1+R(1, 64))**2 - R(1, 64) >= R(9, 10))
    require(R(9, 10) - 8*rho/64 > R(1, 2))
    require(2*(1+8*rho) <= 20)
    require(20*c*(1+c+c**2) < 2**15)
    require(2*R(1+4*R(7, 5)) / (R(7, 5)-R(5, 7)) < 21)
    require(2**(23*3)*2**15*R(1, 2**85) == R(1, 2))
    require(2**(23*3)*21*R(1, 2**75) < R(1, 2))
    # 固定长时刻的有序尾和递推。
    require(2**36 // 16**3 >= 2**20 + 1)
    require((2**20 // 16 - 1)*R(1, 2) - 2 > 3*1000)
    require(1200 + 2*(2+8) + 1 < 2000)
    require(1200 - 1 - 1 > 1000)
    require(16*2*R(1, 2**20) == R(1, 2**15))
    require(256 < 1024 and 256 < 2**16 // 4)
    # 末端空间倍率 D 的选择与最终回传。
    for C, eps in product((1, 2, 7, R(1001, 10)), (R(1), R(1, 9), R(1, 2**20))):
        L = R(4096*C)
        D = isqrt(int(1024*L/eps)) + 2
        require(D**4 >= 8*L and D**2 >= 1024*L/eps)
        require(eps*D/8 > 64*L/D)
        require(L/2 > 112*4*C + C)
        require(2*L/D**4 <= R(1, 4))


def pressure_and_transport():
    # 分数热权的总平方和上端，包含连续亏量与表中真实整数重数。
    for nums in product(range(6), repeat=5):
        weights = [R(d, 5) for d in nums]
        k = sum(weights)
        f = k - int(k)
        require(sum(z*(1-z) for z in weights) >= f*(1-f))
    # 对 ρ∈{x^(-1/5), x^(-1/8)}，截断端吸收 x^(-1)ρ^(-3)。
    for z in (2, 4, 8, 16):
        x = z**40
        for rho in (R(1, z**8), R(1, z**5)):
            require(1/(x*rho**3) <= rho**2)
    # e^(2t+w) h(t,we^(2t)) 被 (93) 的一阶算子作用后只剩 h_t。
    # 以 h=t^i z^j 以及 z=w e^(2t) 直接逐点核对，略去共同指数。
    for i, j in product(range(5), repeat=2):
        for t, w in product((R(1, 4), R(-1, 7), R(1)), (R(1, 9), R(1), R(7))):
            f = t**i * w**j
            dt = i*f/t + (2+2*j)*f
            dw = f + j*f/w
            require(dt-2*w*dw+(2*w-2)*f == i*f/t)
    # 极限分布 e^(-w)dw 的单项式矩递推。
    for j in range(15):
        require(2*factorial(j+1) == (2*j+2)*factorial(j))


def main():
    basis = torus_basis()
    finite_models()
    rows = cyclotomic_projection()
    diagonal_arithmetic()
    mobius_sums()
    planes = plane_geometry()
    constants()
    pressure_and_transport()
    print(f"通过有限复算。周期基 {basis} 组，离散投影 {rows} 行，余缝消除 {planes} 组。")
    print("Z2 小环面、标量谱、斜轴、四阶差分、整除和与常数通过。")
    print("本脚本不检验连续谱极限或十月 Wilson 运行的动力学上端。")


if __name__ == "__main__":
    main()
