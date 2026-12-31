"""只读有限复算。所有断言用整数或有理数，表中小数只作显示。"""

from fractions import Fraction as F
from math import comb, factorial, isqrt


def integral_even(coeff):
    return sum(c * F(2, i + 1) for i, c in enumerate(coeff) if i % 2 == 0)


def shifted_one_minus(coeff):
    """多项式 p(v) 换成 p(1-v)。"""
    return [
        sum(c * comb(i, j) for i, c in enumerate(coeff) if i >= j) * (-1) ** j
        for j in range(len(coeff))
    ]


def check_kernel(k):
    # rho=1 的代数重标度，不用该半径作实频估计。
    beta = F(factorial(k) ** 2, factorial(2 * k + 1))
    assert beta >= F(3, 16) ** k / 2
    r = [F(1)] + [F(0)] * (2 * k + 1)
    for j in range(k + 1):
        r[k + j + 1] = F((-1) ** (j + 1) * comb(k, j), k + j + 1) / beta
    assert sum(r) == 0
    assert sum(c * F(1, 2) ** i for i, c in enumerate(r)) == F(1, 2)
    b = [F(0)] * (4 * k + 3)
    b[::2] = r
    norm = 1 / integral_even(b)
    assert F(1, 2) <= norm <= 2
    b = [norm * v for v in b]
    assert integral_even(b) == 1
    c = shifted_one_minus(b)
    assert not any(c[: k + 1])
    assert c[k + 1] == norm * 2 ** (k + 1) / ((k + 1) * beta)
    # B(2-s) = s integral_0^1 b(1-sx)b(1-s(1-x)) dx
    conv = [F(0)] * (2 * len(b))
    square = [F(0)] * (2 * len(b) - 1)
    for i in range(len(b)):
        for j in range(len(b)):
            conv[i + j + 1] += c[i] * c[j] * F(
                1, (i + j + 1) * comb(i + j, i)
            )
            square[i + j] += b[i] * b[j]
    assert not any(conv[: 2 * k + 3])
    assert conv[2 * k + 3] > 0
    assert sum(a * 2**i for i, a in enumerate(conv)) == integral_even(square)
    assert sum(a * F(2 ** (i + 2), i + 1) for i, a in enumerate(conv)) == 1
    # B^+(z)-B^-(z)=conv(2-z)-conv(2+z)，核查中间竖段的消失阶。
    for j in range(1, 2 * k + 4, 2):
        jump = -2 * sum(
            a * comb(i, j) * 2 ** (i - j) for i, a in enumerate(conv) if i >= j
        )
        assert (jump == 0) == (j < 2 * k + 3)


def check_interpolation():
    for k in range(1, 513):
        assert (8 * k) ** (k - 1) <= 64**k * factorial(k - 1)
        assert (4 * k) ** (k - 1) <= 32**k * factorial(k - 1)


def check_cycle():
    # 两阶 Duhamel 权在交换两标后相加，得到对数均值。
    # 以 p_i=z^i, p_j=z^j 的形式，比对 log z 的前 25 个系数。
    for i in range(-4, 5):
        for j in range(-4, 5):
            for d in range(25):
                a = sum(
                    comb(d, l) * i ** (d - l) * (j - i) ** l * F(1, l + 1)
                    for l in range(d + 1)
                )
                b = sum(
                    comb(d, l)
                    * (i ** (d - l) * (j - i) ** l + j ** (d - l) * (i - j) ** l)
                    * F(1, l + 2)
                    for l in range(d + 1)
                )
                assert a == b


def check_multiscale():
    eps = F(1, 64)
    cutoff = 2**14
    checked = 0
    for k in [1, 2, 3, 7, 17, 101] + [2**i for i in range(32)]:
        m = (2 * cutoff * k + 7).bit_length()
        q = [int(eps * 2**j / (m + 1)) for j in range(m + 1)]
        assert sum(F(2 * n, 2**j) for j, n in enumerate(q)) <= 2 * eps
        for j, n in enumerate(q):
            # 在 [2^j,2^(j+1)] 的右端验证 q_j 的线性下界。
            assert n >= eps * 2 ** (j + 1) / (2 * (m + 1)) - 1
            checked += 1
    return checked


def check_growth():
    # 网格上的确定性核查。对每个基点，给出各截断的最大模与投影密度。
    # 选有实根、复根及重根的三组情形，绝对值平方均为有理数。
    data = [
        [(a, 0) for a in range(-32, 33, 4)],
        [(a, abs(a) % 5 + 1) for a in range(-35, 36, 7)],
        [(-7, 3)] * 4 + [(0, 0)] * 6 + [(1, 2), (11, 12), (29, 0)],
    ]
    checked = 0
    for roots in data:
        for w in range(-49, 50, 2):
            if any(w == a for a, _ in roots):
                continue
            terms = []
            for a, b in roots:
                r2 = (w - a) ** 2 + b**2
                terms.append((abs(w - a), F(w - a, r2), F(-b, r2)))
            density = max(
                F(sum(d <= dist for d, _, _ in terms), 2 * dist) for dist, _, _ in terms
            )
            # R8 数值版的截断系数。不代替 R7 的连续弱型证明。
            for d in {0} | {t[0] for t in terms}:
                re = sum(u for radius, u, _ in terms if radius > d)
                im = sum(v for radius, _, v in terms if radius > d)
                assert re**2 + im**2 <= (16 * density) ** 2
                checked += 1
    return checked


def check_spectra(n):
    d = (n - 1).bit_length()
    x, base = 8**n, 4**n
    # f=ceil(2*4^n sqrt(d/n)/(n+1))，全程使用平方和整除。
    num, den = 4 * base**2 * d, n * (n + 1) ** 2
    f = isqrt((num - 1) // den) + 1
    assert (f - 1) ** 2 * den < num <= f**2 * den
    eps_num = (n + 1) * f
    assert 0 < eps_num < base
    main = base - eps_num
    # 前缀和可在每个格直接恢复平移二项分布的全部副本。
    prefix = [0]
    weight = 1
    for j in range(n + 1):
        prefix.append(prefix[-1] + weight)
        weight = weight * (n - j) // (j + 1)
    assert prefix[-1] == 2**n

    def cumulative(j):
        return prefix[min(n + 1, max(0, j + 1))]

    # p(J)=mass/(2X)，活动均值的两倍为 n+3n*eps。
    threshold = (n * base + 3 * n * eps_num + 2 * base - 1) // (2 * base)
    total = first = second = far = largest = remote_cells = 0
    plain_count = plain_total = plain_first = plain_second = 0
    for j in range(3 * n + 1):
        central = cumulative(j) - cumulative(j - 1)
        shifted = cumulative(j - n) - cumulative(j - 2 * n - 1)
        mass = main * central + f * shifted
        copies = mass << (2 * j)
        assert copies >= 0 and copies >> (2 * j) == mass
        total += mass
        first += j * mass
        second += j * j * mass
        if j >= threshold:
            far += mass
            largest = max(largest, mass)
        if 3 * n <= 2 * j <= 5 * n:
            assert j >= threshold and 2 * mass >= f * 2**n
            remote_cells += 1

        # 对照一。取 j-n/2>=sqrt(nd)/8，p_j>=sqrt(d)/n^(3/2)。
        if j <= n:
            plain = base * central
            plain_total += plain
            plain_first += j * plain
            plain_second += j * j * plain
            if plain**2 * n**3 >= 4 * x**2 * d:
                assert (2 * j - n) ** 2 <= 4 * n * d
                if 2 * j > n and 16 * (2 * j - n) ** 2 >= n * d:
                    plain_count += 1
    assert total == plain_total == x
    assert 2 * first * base == n * x * (base + 3 * eps_num)
    assert 2 * plain_first == n * x
    assert 4 * plain_second == n * (n + 1) * x
    assert remote_cells == n + 1
    assert 32 * plain_count**2 >= n * d
    # 方差增量。H 在给定非零后为 {n,...,2n} 上均匀。
    epsilon = F(eps_num, base)
    extra_variance = (
        epsilon * F(n * (n + 2), 12)
        + epsilon * (1 - epsilon) * F(9 * n**2, 4)
    )
    assert F(second, x) - F(first, x) ** 2 == F(n, 4) + extra_variance
    assert 2 * far >= eps_num * 2**n
    if threshold <= n:
        assert far >= eps_num * 2**n
    assert (far - eps_num * 2**n) * n**18 <= x
    assert 0 <= (largest - f * 2**n) * n**18 <= x
    print(
        f"{n:5d}  {plain_count:4d}  {float(epsilon):.8f}  "
        f"{far / (2*x):.8f}  {largest / (2*x):.10f}  {remote_cells:5d}"
    )


def main():
    if not __debug__:
        raise RuntimeError("请保留 Python 的断言，勿用 -O")
    for k in range(1, 19):
        check_kernel(k)
    check_interpolation()
    check_cycle()
    print("核 18 组，插值常数 1024 组，二阶循环系数 2025 组，全部通过")
    print(f"多尺度因子 {check_multiscale()} 组，根和截断 {check_growth()} 组，全部通过")
    print("    n  一窗数     epsilon    二尾概率      二最大格    远端格数")
    for n in (256, 512, 1024, 2048, 4096, 8192):
        check_spectra(n)
    print("六档整数重数、矩与尾界全部通过")


if __name__ == "__main__":
    main()
