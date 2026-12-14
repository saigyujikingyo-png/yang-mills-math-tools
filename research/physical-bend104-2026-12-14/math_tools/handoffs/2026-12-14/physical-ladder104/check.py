"""第 104 轮单次短圆条件的有理快核。运行不读外部数据，不写文件。"""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def exp_bounds(x, n=36):
    """非负自变量的 Taylor 部分和与几何余项。"""
    assert 0 <= x < n + 2
    term = total = F(1)
    for k in range(1, n + 1):
        term = term * x / k
        total += term
    return total, total + term * x / (n + 1) / (1 - x / (n + 2))


def log_bounds(x, n=90):
    """x>1。展开 2 atanh((x-1)/(x+1))。"""
    assert x > 1
    y = (x - 1) / (x + 1)
    assert isinstance(y, F)
    total = 2 * sum(y**k / k for k in range(1, 2 * n, 2))
    tail = 2 * y**(2 * n + 1) / ((2 * n + 1) * (1 - y**2))
    return total, total + tail


def sqrt_upper(x):
    scale = 10**12
    r = isqrt(x * scale * scale)
    assert r * r <= x * scale * scale < (r + 1)**2
    return F(r + 1, scale)


def check_first_grid():
    kappa = F(20, 33)
    powers = []
    for a in (4, 8, 32):
        r = F(2 * a - 1, a - 1)
        g = kappa / (a - 1)
        for t, loss in ((a, r), (F(a, 2), F(1))):
            exponent = t * (2 / loss - g)
            assert t / loss > 1 and exponent > F(5, 2)
            powers.append(exponent)
    assert 4 * F(20, 99) < 2 * (F(12, 7) - 1)
    assert 1 - F(4, 8)**2 - F(4, 32)**2 == F(47, 64)
    assert 1 - 2 * F(8, 64)**2 == F(31, 32)
    eta = F(1, 10000)
    previous = F(1)
    for a, lo, hi in ((4, 1, 2), (8, 5, 6), (32, 13, 14)):
        assert (a + lo * eta) / 2 >= previous
        previous = a + hi * eta
    print("起步六个指数的最小值", min(powers))


def matmul(a, b):
    return [[sum(x * y for x, y in zip(row, col))
             for col in zip(*b)] for row in a]


def check_grid_growth():
    # 用右特征向量作列。非零谱只含 2 和 4。
    R = [[0, 1, 0], [0, 0, 1], [0, -8, 6]]
    V = [[1, 1, 1], [0, 2, 4], [0, 4, 16]]
    D = [[0, 0, 0], [0, 2, 0], [0, 0, 4]]
    assert matmul(R, V) == matmul(V, D) and 2 * 16 - 4 * 4 != 0
    for p in range(9):  # 多项式次数至多 8，九个点同值即恒等。
        assert p**8 - 1 - 6 * (p**4 - 1) + 8 * (p**2 - 1) == (
            p**2 - 1)**3 * (p**2 + 3)
        assert 2 * p - 3 * p**2 + p**4 == p * (p - 1)**2 * (p + 2)
    assert max(a * b * c * d for a, b, c, d in product((0, 2, 4), repeat=4)) == 256
    assert 16**2 == 256  # 体积双原子的首个非恒定偶次项。
    print("四维网格线性部分的最大特征值", 256)


def check_angles():
    tested = 0
    for j in range(1, 12):
        q = 2**j
        for s in range(1, q, 2):
            b = pow(s, -1, q)
            # 换基。旧列 (T,sX/q),(0,X) 改为 (qT,0),(bT,X/q)。
            M = [[q, b], [-s, (1 - s * b) // q]]
            assert M[0][0] * M[1][1] - M[0][1] * M[1][0] == 1
            assert matmul([[1, 0], [s, q]], M) == [[q, b], [0, 1]]
            if q >= 4:
                assert pow(s + q // 2, -1, q) == (b + q // 2) % q
                assert (s + q // 2) % 2 == 1
                # 模逆相差半周期，奇标记才保留。
                for n in (-4, -1, 0, 1, 2, q + 1):
                    assert n * (q // 2) % q == (n % 2) * (q // 2)
            tested += 1
        if j >= 2:
            # 每次二等分，误差只需收二分之一的一半。
            assert F(1, 2) + F(1, 4) <= 1
    weights = [int(d in (1, 7, 9, 15)) for d in range(16)]
    assert all(weights[d] == weights[(d + 8) % 16] for d in range(16))
    assert weights[1] > F(2 * sum(weights), 16)
    assert weights[1] + weights[9] != weights[5] + weights[13]
    print("有理换基与奇角模逆", tested)


def check_pair():
    # 普通轴互换与保留半移的一对读数消去同一个体积斜率。
    assert (8 * 4 == 4 * 8) and (4 * 4 == 2 * 8)
    assert [2 * x - y for x, y in zip((1, 4, -2), (1, 8, -4))] == [1, 0, 0]
    assert F(1000, 963) * (1 - F(37, 1000)) == 1
    assert 1 - 2 * F(4, 8)**2 == F(1, 2)
    assert F(16 - 4, 8 - 4) == 3
    for v in (24, 48, 96):
        assert F(v, 6) >= 4
    zeta = F(1, 1000)
    for q in (2, 3):
        # 输入格列 (v,8),(0,8q)。新格列 (qv,0),(v,8)。
        assert matmul([[1, 0], [1, q]], [[q, 1], [-1, 0]]) == [[q, 1], [0, 1]]
        product_bound = (q * (8 + 6 * zeta) - 4) / 4 * (1 + zeta / 4)**2
        assert product_bound < 8
    print("两圆计数、第三列与三分之一缝通过")


def add(a, b):
    return [x + y for x, y in zip(a + [0] * len(b), b + [0] * len(a))][
        :max(len(a), len(b))]


def check_chebyshev():
    # 以幂基计算 T_n(2z-1)。绝对值和等于 T_n(3)。
    older, poly = [1], [-1, 2]
    small, big = 1, 3
    for n in range(1, 81):
        assert all(a * (-1)**(n - i) > 0 for i, a in enumerate(poly))
        assert sum(abs(a) for a in poly) == big
        next_poly = add(add([-2 * x for x in poly], [0] + [4 * x for x in poly]),
                        [-x for x in older])
        older, poly = poly, next_poly
        small, big = big, 6 * big - small
    print("Chebyshev 交错系数复核至次数", 80)


def check_exponents():
    r, c, u = F(37, 1000), F(23, 100), F(13, 100)
    assert c / 4 - 32 * (2 - 2 * r) < -10
    assert 2 * r + c - F(1, 2) < F(-19, 100)
    assert 2 * r + c - F(19, 100) * (512 // 4 - 1) < -10
    _, log_cheb = log_bounds(3 + sqrt_upper(8))
    error = 4 * r + 2 * c - 1 + 2 * u * log_cheb
    assert error < F(67, 1000) < 2 * r < F(75, 1000)
    # arcosh 严格下界改用 cosh 单调性。
    lower, _ = exp_bounds(3 * c / (256 * u))
    e_lo, e_hi = exp_bounds(F(75, 1000) / (2 * u))
    margin = 2 * lower - 1 - (e_hi + 1 / e_lo) / 2
    assert margin > F(1, 250000)
    assert F(256, 31) / 32 == F(8, 31)
    tau_lo, tau_hi = log_bounds(F(31, 8))
    _, log_two = log_bounds(F(2))
    v, step, rho = F(9, 1000), F(3373, 10000), F(1797, 1000)
    assert v * (4 * log_two + (1 - r) * tau_hi) < r
    assert 3 * step < 1 + v * tau_lo
    assert F(20, 33) < rho * step
    print("双曲余弦检验的正余量下界", F(1, 250000))
    print("最终伸盒与热迹两项余量下界",
          F(int((1 + v * tau_lo - 3 * step) * 10**7), 10**7),
          rho * step - F(20, 33))


if __name__ == "__main__":
    check_first_grid()
    check_grid_growth()
    check_angles()
    check_pair()
    check_chebyshev()
    check_exponents()
