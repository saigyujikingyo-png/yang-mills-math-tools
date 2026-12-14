"""第 104 轮短圆独立复算。纯标准库，只在内存中运算。"""

from fractions import Fraction as F
from math import factorial


def atan_bounds(x):
    """0 < x < 1，交错级数的连续两个部分和。"""
    assert 0 < x < 1
    s = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(8))
    return s, s + x**17/17


def preliminary():
    # Machin 恒等式由正切倍角公式复核。
    t = F(1, 5)
    for _ in range(2):
        t = 2*t / (1-t*t)
    assert 0 < t and (t - F(1, 239))/(1+t/239) == 1
    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    assert F("3.14") < 16*a-4*d < 16*b-4*c < F(22, 7)
    # exp(.695)>2，故 2 log 2<1.39。
    assert sum(F(".695")**k/factorial(k) for k in range(6)) > 2
    for kappa, threshold in ((F(20, 33), F(5, 2)), (F(3, 4), 2)):
        costs = []
        for a in (4, 8, 32):
            for t, ratio in ((a, F(2*a-1, a-1)), (F(a, 2), F(1))):
                assert t/ratio > 1
                costs.append(t*(2/ratio-kappa/(a-1)))
        assert min(costs) > threshold
        if kappa == F(3, 4):
            assert min(costs) == F(17, 7)
    assert F(1)-2*F(1, 8)**2 == F(31, 32)
    print("起步、圆周率界和压强常数通过")


def residues():
    # 对每层及每个 2-adic 阶检查置换、符号和换轴的模逆差。
    checked = 0
    for j in range(2, 12):
        k = 2**j
        for h in range(j-1):
            step = k // 2**(h+1)
            assert step % 2 == 0
            for d in range(2**h, k, 2**(h+1)):
                assert (d*step) % k == k//2
            for l in range(1, k, 2):
                new_l = (l+step) % k
                assert new_l % 2 == 1
                diff = (pow(new_l, -1, k) - pow(l, -1, k)) % k
                assert diff % step == 0
                if h == 0:
                    assert diff == k//2
                assert (diff * 2**(h+1)) % k == 0
                checked += 1
    weights = [int(i in (1, 7, 9, 15)) for i in range(16)]
    assert weights[:8] == weights[8:]
    assert weights[1] > F(2*sum(weights), 16)
    assert weights[1]+weights[9] != weights[5]+weights[13]
    print("余类模逆与反向例通过", checked)


def cosh_bounds(x, n=15):
    assert 0 < x < 3
    lower = sum(x**(2*j)/factorial(2*j) for j in range(n))
    tail = x**(2*n)/factorial(2*n)/(1-x*x/((2*n+1)*(2*n+2)))
    return lower, lower + tail


def original_and_pair():
    r = F(".037")
    c = F(".23")
    u = F(".13")
    assert 2*r+c-F(1, 2) == F("-.196")
    assert 2*r+c-F(".19")*127 < -10
    assert 4*r+2*c-1 == F("-.392")
    # cosh(log(3+sqrt(8)))=3。
    assert cosh_bounds(F("1.764"))[0] > 3
    assert 4*r+2*c-1+2*u*F("1.764") < F(".067") < 2*r < F(".075")
    x = 3*c/(256*u)
    assert 2*sum(x**j/factorial(j) for j in range(6))-1 > cosh_bounds(F(".075")/(2*u))[1]
    # 新误差幂，直接取有限分母和有限的直线横坐标。
    S, q = F("2.001"), 64
    for d, r, beta, power in (
        (F(1, 32), F(".05"), F(".899"), F(20, 19)),
        (F(1, 60), F(".037"), F(".925"), F(1000, 963)),
    ):
        assert beta < 1-2*r and power*(1-r) == 1
        # cos(theta) >= 1 - theta^2/2，取 theta=pi*r/beta。
        gap = d*(1-F(1, q*q))/S - (F(22, 7)*r/beta)**2/2
        assert gap > F(1, 5000)
        c = ((1-2*r)/(S-1) + 1-2*r)/2
        assert (S-1)*c > 1-2*r and 2*r+c < 1
        print("两圆参数", d, power, "余弦余量大于", F(1, 5000))


def stages(use_integral):
    y, z = F(0), F(1)
    rho = F("1.797")
    if use_integral:
        n, h, power = 58, F(".3935"), F("2.83")
    else:
        n, h, power = 24, F(".354"), F("3.15")
    assert 2/power < F(3, 4)
    for j in range(1, n+1):
        p = F(j, 100)
        d = F("3.14")/p-F("5.4") if use_integral else 1/p-F("4.001")
        assert d > 0
        if use_integral:
            assert p*(4+d+F("1.39")) < F("3.14")
        else:
            assert p*(4+d) < 1
        step = (p*z-2*(z-1+4*y))/(2*(4+d)-p*d)
        assert step > 0 and 2*(z-1+4*y) < p*z
        y, z = y+step, z+d*step
        assert 2*(z-1+4*y) == p*z
        assert 4*y < 1 and z > 1
    if use_integral:
        assert y < F(".041") and z > F("1.181")
    else:
        assert y < F(".017") and z > F("1.063")
    assert z-3*h > F(1, 2000)
    assert rho*h-2/power > F(1, 3000)
    print("分段数", n, "热秩负幂", power,
          "末端 y,z 的百万分位下取整", int(10**6*y), int(10**6*z),
          "末端热秩余量", rho*h-2/power)


if __name__ == "__main__":
    preliminary()
    residues()
    original_and_pair()
    stages(False)
    stages(True)
