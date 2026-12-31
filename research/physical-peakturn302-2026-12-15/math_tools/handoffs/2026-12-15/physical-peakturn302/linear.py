"""有理数复算。只读，不生成文件。小数只用于显示。"""

from fractions import Fraction as F
from functools import reduce
from math import comb, factorial, isqrt


def multiply(p, q):
    result = [F(0)] * (len(p) + len(q) - 1)
    for i, c in enumerate(p):
        for j, d in enumerate(q):
            result[i + j] += c * d
    return result


def product(polynomials):
    return reduce(multiply, polynomials, [F(1)])


def evaluate(p, t):
    return sum((c * t**i for i, c in enumerate(p)), F(0))


def shifted_coefficient(p, center, j):
    return sum(c * comb(i, j) * center ** (i - j)
               for i, c in enumerate(p) if i >= j)


def check_multiplier(k):
    # b=1。过渡多项式为 R(t)=int_t^1 (1-u^2)^k du / int_{-1}^1 ...。
    r = [F(0)] * (2 * k + 2)
    norm = sum(F(2 * (-1)**j * comb(k, j), 2 * j + 1)
               for j in range(k + 1))
    r[0] = F(1, 2)
    for j in range(k + 1):
        r[2 * j + 1] = F((-1)**(j + 1) * comb(k, j), 2 * j + 1) / norm
    assert evaluate(r, 1) == 0 and evaluate(r, -1) == 1
    assert sum(c * F(2, i + 1) for i, c in enumerate(r) if i % 2 == 0) == 1
    for endpoint in (-1, 1):
        for j in range(1, k + 1):
            assert shifted_coefficient(r, endpoint, j) == 0
        assert shifted_coefficient(r, endpoint, k + 1) == (
            F(-(-2 * endpoint)**k, k + 1) / norm
        )


def moments(k, degree):
    # W(x)=sinc(a*x/k)^(16k)。对 16k 个均匀变量和的密度在零点求导。
    # 返回 int x^j W(x) dx / (2*pi)。奇矩为零。
    n = 16 * k
    delta = F(1, 128 * k)
    assert 8 * k * delta == F(1, 16)
    assert degree < n - 1
    values = [F(0)] * (degree + 1)
    for j in range(0, degree + 1, 2):
        exponent = n - 1 - j
        top = sum((-1)**l * comb(n, l) * (n - 2 * l)**exponent
                  for l in range(n // 2))
        values[j] = F((-1)**(j // 2) * top, 2**n * factorial(exponent)) / delta**(j + 1)
        assert values[j] > 0
    return values


def check_intervals(k, roots, starts, lead=1):
    assert len(roots) < k and len(starts) < k and len(set(starts)) == len(starts)
    p = product([[F(lead)]] + [[-r, F(1)] for r in roots])
    intervals = []
    test_points = []
    for start in starts:
        cuts = sorted({F(start), F(start + 1)}
                      | {r for r in roots if start < r < start + 1})
        test_points.extend(cuts)
        for lo, hi in zip(cuts, cuts[1:]):
            center, radius = (lo + hi) / 2, (hi - lo) / 2
            test_points.append(center)
            if evaluate(p, center) > 0:
                intervals.append((center, radius))
    assert len(intervals) <= 2 * k
    factors = [[-center / k, F(1, k)] for center, _ in intervals]
    h_poly = product([[((c * c - r * r) / k**2), -2 * c / k**2, F(1, k**2)]
                      for c, r in intervals])
    for t in test_points:
        # 全部可能的变号点都在 cuts，逐开子段取内点，另查端点。
        assert evaluate(p, t) * evaluate(h_poly, t) <= 0
    moment = moments(k, 6 * k)

    def integrate(poly):
        return sum(c * moment[i] for i, c in enumerate(poly))

    g_poly = multiply(p, product(factors))
    g_norm = integrate(multiply(g_poly, g_poly))
    h_times_p = integrate(multiply(multiply(p, p), h_poly))
    loss = F(0)
    for i, (_, radius) in enumerate(intervals):
        partial = multiply(p, product(factors[:i] + factors[i + 1:]))
        loss += radius**2 / k**2 * integrate(multiply(partial, partial))
    assert g_norm > 0
    assert 0 <= loss <= (F(2, 31) + F(33, 256)) * g_norm
    assert h_times_p >= g_norm - loss > g_norm / 2
    print(f"k={k:2d}  roots={len(roots):2d}  cells={len(starts):2d}  "
          f"pieces={len(intervals):2d}  loss/norm={float(loss/g_norm):.9g}  "
          f"integral/norm={float(h_times_p/g_norm):.12f}")


def check_binomial(n):
    # X=8^n, b=log(4), mu=-b*j，活动部分在 x=1 的概率为 C(n,j)/2^(n+1)。
    ell = n.bit_length() - 1
    assert 2**ell == n and isqrt(n)**2 == n
    scales = sorted({isqrt(n), isqrt(n * ell - 1) + 1,
                     isqrt(n * n // (16 * ell)), n // 8})
    checked = 0
    for d in scales:
        assert isqrt(n) <= d <= n // 8
        j0 = n // 2 + d
        weight = comb(n, j0)
        power = (16 * d * d + n - 1) // n
        for j in range(j0, j0 + d + 1):
            assert weight * (4 * isqrt(n)) * 2**power >= 2**(n + 1)
            assert weight * 2**(2 * d * d // n) <= 2**(n + 1)
            copies = weight << (2 * (n + j))
            assert copies >= 2**(4 * n + d)
            weight, remainder = divmod(weight * (n - j), j + 1)
            assert remainder == 0
            checked += 1
    print(f"n={n:5d}  distances={scales}  windows_checked={checked}")


def main():
    if not __debug__:
        raise RuntimeError("请保留 Python 的断言")
    for k in range(1, 33):
        check_multiplier(k)
    for k in range(1, 1025):
        assert (16 * k)**(k - 1) <= 128**k * factorial(k - 1)
    assert F(2, 31) + F(33, 256) < F(1, 2)
    print("32 组乘子折点和 1024 组外推常数通过")
    check_intervals(2, [], [-1])
    check_intervals(3, [], [-1, 0], lead=-1)
    check_intervals(4, [F(-1, 4), F(1, 8), F(1, 4)], [-1, 0, 1])
    check_intervals(6, [F(0), F(1, 65536), F(1, 65536), F(1, 32768), F(3)],
                    [-1, 0, 1, 2, 3], lead=-1)
    check_intervals(9, [F(1) + F(i, 10**6) for i in range(1, 9)], range(-3, 5))
    check_intervals(12, [F(i, 3) for i in range(-5, 6)],
                    [-200, -18, -2, -1, 0, 1, 2, 3, 17, 33, 1000])
    for n in (1024, 4096, 16384):
        check_binomial(n)
    print("全部整数和有理数断言通过")


if __name__ == "__main__":
    main()
