"""第 112 轮光锥薄层独核。全部等式用整数或有理数复算，不写文件。"""

from fractions import Fraction as Q
from math import gcd, lcm


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


def mobius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
        p += 1
    return -sign if n > 1 else sign


def ramanujan(d, m):
    return sum(r * mobius(d // r) for r in divisors(gcd(d, m)))


def light_variables():
    count = 0
    for j in range(1, 12):
        u = Q(j, 5)
        for k in range(10):
            v = Q(k, 7)
            # L7，p 可以是负数。a=0 时只核对正半轴换元。
            p, rho, a = u - v, u + v, 4 * u * v
            assert rho**2 == p**2 + a
            jacobian = 1 + a / (4 * u**2)
            assert (rho + p**2 / rho) * jacobian == 2 * (u**2 + v**2) / u
            if v:
                assert (v**2 / u) * (u / v) == v
            for b in range(2, 14):
                # S/x=b，P=b u，v=b(E-P)/2。L2、L8 及 LA5。
                gamma = Q(b * b + 1, 2 * b)
                momentum = b * u
                energy = momentum + 2 * v / b
                excess = energy - momentum
                mass = energy**2 - momentum**2
                assert mass == 4 * u * v + 4 * v**2 / b**2
                assert gamma * excess + momentum / b == u + v + v / b**2
                w = energy / b
                assert w**2 == u**2 + mass / b**2
                assert b * excess / 2 == mass / (2 * (w + u)) == v
                heat = Q(5, 8)
                assert (energy + 2 / (heat * b)) / b == w + 2 / (heat * b**2)
                count += 1
    return count


def rotation_and_kernel():
    count = 0
    for d in range(1, 19):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            b = 0 if d == 1 else pow(a, -1, d)
            ell = (1 - a * b) // d
            assert a * b + d * ell == 1
            for t in (Q(1, 3), Q(2), Q(11, 4)):
                for j in range(-6, 7):
                    y, length = Q(j, 5), Q(701, 3)
                    alpha = Q(a, d) + y / length
                    v0, v1 = d * t, d * length * alpha - a * length
                    w0, w1 = b * t, b * length * alpha + ell * length
                    radius2 = t**2 + y**2
                    assert v0**2 + v1**2 == d**2 * radius2
                    assert v0 * w1 - v1 * w0 == t * length
                    assert v0 * w0 + v1 * w1 == b * d * radius2 + length * y
                    # 对质量零，正负半轴上的一阶与零阶 Laplace 积分。
                    h0 = 4 * ((t**2 - y**2) / radius2**2 + 1 / radius2)
                    assert h0 == 8 * t**2 / radius2**2
                    assert 8 * (d * t) ** 2 / (d**2 * radius2) ** 2 / d**2 == h0 / d**4
                    # LA3 反演的最后一步，用任意非负质量的有理曲线点。
                    p = y
                    rho = abs(p) + t
                    mass = rho**2 - (p / d) ** 2
                    assert (d * rho) ** 2 == p**2 + d**2 * mass
                    assert (rho + 1 / (d * t)) / d**3 == (d * rho + 1 / t) / d**4
                    count += 1
    return count


def arithmetic():
    nmax = 48
    table = {d: [ramanujan(d, m) for m in range(d)] for d in range(1, nmax + 1)}
    inverted = averaged = phases = 0
    for d, values in table.items():
        assert max(abs(u) for u in values) <= d
        assert sum(values) == int(d == 1)
        for m in range(-nmax, nmax + 1):
            # LA4，以 S_d 的系数比较。h=0 时也没有遗漏任何 d。
            coefficient = sum(
                Q(mobius(d // r), r**3 * (d // r) ** 4)
                for r in divisors(d) if m % r == 0
            )
            assert Q(values[m % d], d**4) == coefficient
            inverted += 1
        for q in range(1, 25):
            period = lcm(d, q)
            bins = [0] * q
            for m in range(period):
                bins[m % q] += values[m % d]
            common = gcd(q, d)
            for j in range(q):
                expect = Q(values[j % d], q) if q % d == 0 else 0
                assert Q(bins[j], period) == expect
                # LA6，令原始质量为单位点，比较 S_d 项的两条展开。
                left = sum(table[r][j % r] for r in divisors(common))
                assert left == (common if j % common == 0 else 0)
                averaged += 1
            # LA7，逐个单位频率检查精确抵消的个数。
            for k in range(q):
                if gcd(k, q) == 1:
                    hits = sum(
                        (a * q + k * d) % (d * q) == 0
                        for a in range(d) if gcd(a, d) == 1
                    )
                    assert hits == int(d == q)
                    phases += 1
    correct = tuple((1 + Q(table[2][j], 16)) / 2 for j in (0, 1))
    wrong = tuple((1 + Q(table[2][j], 8)) / 2 for j in (0, 1))
    assert correct == (Q(17, 32), Q(15, 32))
    assert wrong == (Q(9, 16), Q(7, 16))
    assert correct != wrong and correct != (Q(1, 2),) * 2
    return inverted, averaged, phases


if __name__ == "__main__":
    print("光锥换元", light_variables())
    print("有理角换轴与核", rotation_and_kernel())
    print("除数反演、余类均值、单位频率", *arithmetic())
    print("零质量偶奇权 17/32、15/32，两个反向对照均已区分。")
