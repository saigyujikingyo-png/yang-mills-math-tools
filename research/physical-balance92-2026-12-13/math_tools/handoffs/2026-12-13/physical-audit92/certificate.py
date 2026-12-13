"""只用有理数和整数开方证明积分判据。无外部输入。"""

from fractions import Fraction as F
from math import isqrt

D = (F(52, 100), F(265, 100))
C = (F(14, 10), F(367, 100))
ZETA = 1 - sum(d / c / (1 + c) for d, c in zip(D, C))
Q = 1 << 128


def lower_root(x, fourth=False):
    """返回不超过平方根或四次根的二进有理数。"""
    assert x >= 0
    shift = 512 if fourth else 256
    a = isqrt((x.numerator << shift) // x.denominator)
    return F(isqrt(a) if fourth else a, Q)


def curve(u):
    """返回 S 和 T/u。"""
    s = F(1)
    h = ZETA
    for d, c in zip(D, C):
        t = d * u * u / (c * c + u * u)
        s += t
        h += t / c
    return s, h


def area(a, b):
    """给出一个小段的积分下端，最终分母统一为 2^128。"""
    assert 0 < a < b <= 2 * a
    m = (a + b) / 2
    v = ((b - a) / 2) ** 2
    beta = 2 / m + m / (1 + m * m)
    assert beta * (b - a) < 2
    s, h = curve(m)
    # 角度不必最优，只取一个合法的有理斜率。
    t = F(int(Q * m * h / (2 * s + lower_root(4 * s * s + 3 * m * m * h * h))), Q)
    assert 0 <= t < 1
    sa, ha = curve(a)
    sb, hb = curve(b)
    lo = sa + a * t * ha
    hi = sb + b * t * hb
    # [a,b] 上以 (1-beta*(u-m))/(b-a) 为概率密度。
    e1 = m - beta * v / 3
    e2 = m * m + v / 3 - 2 * m * beta * v / 3
    e3 = m**3 + m * v - beta * (m * m * v + v * v / 5)
    den = b * b - a * a
    z = (e2 - a * a) / den
    uz = (e3 - a * a * e1) / den
    avg = sa + (sb - sa) * z + t * (ha * e1 + (hb - ha) * uz)
    assert lo <= avg <= hi and hi > lo
    w = (avg - lo) / (hi - lo)
    f0 = lower_root(lo / (1 + t * t)**2, True)
    f1 = lower_root(hi / (1 + t * t)**2, True)
    gain = (1 - w) * f0 + w * f1 - 1
    if gain <= 0:
        return 0
    lower = (b - a) * lower_root(1 / (1 + m * m)) * gain / (m * m)
    return (lower.numerator << 128) // lower.denominator


def integral(n):
    """细分每个二进段，两个无穷端的正量直接放弃。"""
    total = 0
    count = 0
    for j in range(-32, 19):
        # 越远的二进段允许越粗。
        extra = max(0, abs(j) - 1)
        k = max(1, n >> (extra // (2 if j >= 0 else 3)))
        a = F(2)**j
        h = a / k
        for i in range(k):
            total += area(a + i * h, a + (i + 1) * h)
        count += k
    return F(total, Q), count


def atan_inv(k, n):
    return sum((-1)**i * F(1, k**(2*i + 1) * (2*i + 1)) for i in range(n))


def pi_bounds():
    lo = 16 * atan_inv(5, 16) - 4 * atan_inv(239, 5)
    hi = 16 * atan_inv(5, 17) - 4 * atan_inv(239, 4)
    assert F('3.14159265358979') < lo < hi < F('3.14159265358980')
    return lo, hi


def floor_text(y, digits=12):
    u = y.numerator * 10**digits // y.denominator
    return f"{u // 10**digits}.{u % 10**digits:0{digits}d}"


def bound(n):
    lo, hi = pi_bounds()
    val, count = integral(n)
    rho = 3 * (val + lo * ZETA / 8)
    print(f"细分 {count} 段，正积分下界 {floor_text(val)}，临界幂下界 {floor_text(rho)}")
    return rho


if __name__ == "__main__":
    bound(2048)
