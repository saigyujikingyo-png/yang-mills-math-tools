"""第 93 轮 physical-cold93 数值证书。只用 Python 标准库，离线复算。"""
from fractions import Fraction as R
from pathlib import Path
from bernstein import verify
from power import validate
from boxes import verify_boxes, verify_short_boxes, verify_raw, verify_control, verify_projection
from math import isqrt, factorial


def atan_interval(t, n):
    assert 0 < t <= 1 and n % 2 == 0
    lo = sum((-1) ** j * t ** (2 * j + 1) / (2 * j + 1) for j in range(n))
    return lo, lo + t ** (2 * n + 1) / (2 * n + 1)


def pi_interval():
    a, b = atan_interval(R(1, 5), 16)
    c, d = atan_interval(R(1, 239), 6)
    lower, upper = 16 * a - 4 * d, 16 * b - 4 * c
    lo, hi = R("3.14159265358979"), R("3.14159265358980")
    assert lo <= lower <= upper <= hi
    return lo, hi


def sin_interval(t):
    assert 0 <= t <= 1
    lo = sum((-1) ** j * t ** (2 * j + 1) / factorial(2 * j + 1) for j in range(16))
    return lo, lo + t ** 33 / factorial(33)


def step_value(j, n):
    s = R(2 * j + 1, 2 * n) ** 2
    w = s ** 2 / 2 - s ** 4 / 24 + s ** 6 / 720 - s ** 8 / 40320
    assert 0 < w < 1
    t = min(R(1), 9 * w / (R(".925") * (4 - 3 * w)))
    scale = 10 ** 5
    a = isqrt(isqrt(scale ** 4 * t.numerator // t.denominator))
    assert 0 < a <= scale and R(a, scale) ** 4 <= t < R(a + 1, scale) ** 4
    return R(a, scale)


def contour(n=256):
    pi_lo, pi_hi = pi_interval()
    d = k_lo = k_hi = b_lo = b_hi = R(0)
    v_min = R(1)
    # v_j 的三次倒数有许多不同分母，逐项按 10^(-18) 向外舍入。
    h = 10 ** 18
    for j in range(n):
        a, b = R(j, n) ** 2, R(j + 1, n) ** 2
        v = step_value(j, n)
        v_min = min(v_min, v)
        sa, sb = sin_interval(a), sin_interval(b)
        c_lo, c_hi = sb[0] - sa[1], sb[1] - sa[0]
        assert 0 < c_lo <= c_hi < b - a
        d += (b - a) * (1 - v)
        k_lo += c_lo * (1 - v)
        k_hi += c_hi * (1 - v)
        b_lo += R((h * (b - a - c_hi) * (v ** -3 - 1)) // 1, h)
        b_hi += R(1 + (h * (b - a - c_lo) * (v ** -3 - 1)) // 1, h)
    r0, r1 = 1 - d / pi_lo, 1 - d / pi_hi
    k0, k1 = k_lo / pi_hi, k_hi / pi_lo
    beta0, beta1 = 3 + 3 * b_lo / pi_hi, 3 + 3 * b_hi / pi_lo
    assert 0 < 3 * k0 <= 3 * k1 < r0 <= r1 < 1
    alpha0, alpha1 = 1 - (r1 - 3 * k0) / 4, 1 - (r0 - 3 * k1) / 4
    q0, q1 = beta0 / alpha1, beta1 / alpha0
    for name, lo, hi in (
            ("r", r0, r1), ("k", k0, k1), ("beta", beta0, beta1),
            ("alpha", alpha0, alpha1), ("q", q0, q1), ("1/q", 1 / q1, 1 / q0)):
        assert lo <= hi and hi - lo < R(1, 10 ** 12)
        print(f"{name} ~ {float(lo):.13f}")
    print("min(v) =", v_min)
    assert q1 < R("3.69971") and 1 / q1 > R(".27029")
    assert 1 / q1 - R(1, 4) > R(".02029")
    eta0_lo=r0**4/3
    a0=(r0-3*k1)/beta1
    a1=(r1-3*k0)/beta0
    assert R(".20836")<a0<=a1<R(".20838")
    assert eta0_lo>R(".2267") and 1-a1/eta0_lo>R(".081")
    print(f"variance discount ~ {float(a0):.13f}")
    return q1


def local():
    # t <= .1, d=t/(2*pi). z=d-k <= d*t^2/6.
    _, pi_hi = pi_interval()
    t = R(1, 10)
    assert 4 - 45 * t ** 2 / 6 >= R("3.925")
    assert 48 * t * (2 * pi_hi) / 6 <= 7
    assert 990 * 4 + 7 <= 4000
    margin = R("3.925") - R(7, 2)
    assert 4000 / margin < 10 ** 4 and 4 * 10 ** 4 / margin < 10 ** 5
    # integral_0^2 1/(3exp(2s)-3+exp(-2s)) ds > 2/7.
    pi_lo, _ = pi_interval()
    assert R(7, 4) ** 2 > 3 and sum(R(4 ** j, factorial(j)) for j in range(10)) > 50
    assert pi_lo / (6 * R(7, 4)) - R(1, 100) > R(2, 7)
    print("local: eta and 100000/eta certified")


def area():
    # (t-1)*exp(2t)-(t+1) 在 1 以后严格递增。
    t0,t1=R("1.19967864"),R("1.19967865")
    def exp_ball(x):
        assert 0<x<3
        total=sum(x**j/factorial(j) for j in range(33))
        return total,total+2*x**33/factorial(33)
    assert (t0-1)*exp_ball(2*t0)[1]<t0+1
    assert (t1-1)*exp_ball(2*t1)[0]>t1+1
    p0,p1=pi_interval()
    assert R("5.16659")<4+8*t0*t0/p1**2<4+8*t1*t1/p0**2<R("5.16660")
    assert 2401*81**3==189**4 and R(7,3)**2>R("5.16660")
    assert R(5,2)*(1-R(27,200)*R("5.16660"))>R(".756")
    assert 10*(1-R("5.16660")/120)>R("9.569")
    print("area: gamma in (5.16659,5.16660), raw lower coefficients .756 and 9.569")


if __name__ == "__main__":
    upper = contour()
    local()
    area()
    validate(pi_interval(),sin_interval)
    verify_boxes()
    verify_short_boxes()
    verify_raw()
    verify_control()
    verify_projection()
    value = verify(Path(__file__).with_name("weights.json"))
    assert value>R(".783413078101")
    print("OK")
