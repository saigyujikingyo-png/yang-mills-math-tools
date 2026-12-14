"""只用整数和有理数复核第 107 轮的有限代数与有限模型。"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, prod


def determinant(matrix):
    """Bareiss 消元。此处只用于正定的整数矩阵。"""
    rows = [list(row) for row in matrix]
    size = len(rows)
    divisor = 1
    for k in range(size - 1):
        pivot = rows[k][k]
        assert pivot > 0
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                value = rows[i][j] * pivot - rows[i][k] * rows[k][j]
                rows[i][j], remainder = divmod(value, divisor)
                assert remainder == 0
        divisor = pivot
    assert rows[-1][-1] > 0
    return rows[-1][-1]


@lru_cache(None)
def gauss(lengths, seam, offsets):
    """两个质量一的实标量。接缝只在一根轴上，偏移按格步计。"""
    size = prod(lengths)
    assert offsets[seam] == 0
    points = list(product(*(range(a) for a in lengths)))
    index = {p: i for i, p in enumerate(points)}
    rows = [[int(i == j) for j in range(size)] for i in range(size)]
    for i, point in enumerate(points):
        for axis in range(4):
            r = list(point)
            r[axis] += 1
            if r[axis] == lengths[axis] and axis == seam:
                r = [a - b for a, b in zip(r, offsets)]
            j = index[tuple(a % b for a, b in zip(r, lengths))]
            rows[i][i] += 1
            rows[j][j] += 1
            rows[i][j] -= 1
            rows[j][i] -= 1
    return Q(1, determinant(rows))


def half_shift(shape, mask):
    """mask 最低位指第一根空间轴。"""
    offsets = [0] * 4
    for i in range(3):
        if mask & (1 << i):
            assert shape[i + 1] % 2 == 0
            offsets[i + 1] = shape[i + 1] // 2
    return gauss(shape, 0, tuple(offsets))


def test_geometry():
    """(6)、(17)、(18) 和 §6 的带旁观标记意图。"""
    tilted = halves = 0
    for t, y, z, dy, dz in (
        (2, 2, 2, 1, 0),
        (2, 2, 2, 1, 1),
        (2, 3, 2, 1, 1),
        (1, 4, 3, 1, 2),
    ):
        values = []
        for x in range(1, 6):
            original = gauss((t, x, y, z), 0, (0, 0, dy, dz))
            switched = gauss((x, t, y, z), 1, (0, 0, dy, dz))
            plain = gauss((x, t, y, z), 0, (0, 0, 0, 0))
            assert Q(0) < original == switched < plain
            values.append(switched)
            tilted += 1
        factor = prod(v.denominator for v in values)
        # x=1,...,5 的 3 阶 Hankel 阵。乘公共整数后用正主元消元。
        hankel = [[int(factor * values[i + j]) for j in range(3)]
                  for i in range(3)]
        assert determinant(hankel) > 0
    for t, x, y, z in ((1, 4, 2, 2), (1, 6, 2, 2), (2, 2, 2, 4)):
        source = (t, x, y, z)
        target = (x // 2, 2 * t, y, z)
        a = [half_shift(source, k) for k in range(8)]
        b = [half_shift(target, k) for k in range(8)]
        assert a[0] - b[0] == (a[0] - a[1]) - (b[0] - b[1])
        assert b[0] == half_shift((2 * t, x // 2, y, z), 0)
        assert a[0] != b[0]  # 两张普通表一般不等。
        for k in range(1, 8, 2):
            assert a[k] == b[k]
        def sector(values, mask):
            return sum((-1) ** ((k & mask).bit_count()) * v
                       for k, v in enumerate(values)) / 8
        for mask in range(8):
            assert sector(a, mask) > 0 and sector(b, mask) > 0
        for mask in (2, 4, 6):
            assert (sector(a, mask) - sector(a, mask + 1)
                    == sector(b, mask) - sector(b, mask + 1))
            halves += 1
    return tilted, halves


def multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] += u * v
    return out


def evaluate(poly, x):
    total = Q(0)
    for c in reversed(poly):
        total = total * x + c
    return total


def test_bernstein():
    """(11)–(12) 的幂系数、两端及反向试验。"""
    checks = reversed_signs = coarse_fails = 0
    for n, lo, hi in ((48, 6, 35), (64, 8, 48), (80, 10, 59), (96, 12, 72)):
        r = [0] * (n + 1)
        for k in range(lo, hi + 1):
            for j in range(n - k + 1):
                r[k + j] += comb(n, k) * comb(n - k, j) * (-1) ** j
        p = multiply(r, r)
        gamma = Q(1, 128)
        p0 = Q(lo, n)
        assert 4 * gamma < p0 / 2
        weight = sum(abs(c) * gamma ** j for j, c in enumerate(p))
        majorant = sum(comb(n, k) * gamma ** k * (1 + gamma) ** (n - k)
                       for k in range(lo, n + 1))
        assert weight <= majorant ** 2 < (1 + p0) ** (-n)
        assert all(c == 0 for c in p[:2 * lo])
        assert evaluate(p, 1) == 0 and sum(j * c for j, c in enumerate(p)) == 0
        crude = sum(abs(c) for c in p) * gamma ** (2 * lo)
        coarse_fails += int(crude > 1)
        for y in (Q(0), Q(1, 64), Q(1, 3), Q(1, 2), Q(15, 16), Q(1), Q(10001, 10000)):
            direct = sum(comb(n, k) * y ** k * (1 - y) ** (n - k)
                         for k in range(lo, hi + 1))
            factored = (1 - y) * sum(
                Q(n, n - k) * comb(n - 1, k) * y ** k * (1 - y) ** (n - 1 - k)
                for k in range(lo, hi + 1))
            assert evaluate(r, y) == direct == factored
            assert evaluate(p, y) == direct ** 2 >= 0
            if y <= 1:
                assert 0 <= direct <= 1
            if Q(1, 3) <= y <= Q(1, 2):
                assert direct ** 2 > Q(99, 100)
            if y > 1:
                reversed_signs += int(direct < 0)
            checks += 1
    assert coarse_fails > 0 and reversed_signs > 0
    # d 固定，theta*d=(k+4)*log(2) 时可令 b0/d=k/(k+4) 任意接近一。
    for k in (4, 24, 128, 1024, 8192):
        assert 4 * Q(1, 2 ** (k + 4)) < Q(1, 2 ** k) / 2
    # q^{7/8} 支付 q^{3/4}。每四次逆步的外扩宽度减半。
    assert 1 - 2 * Q(1, 16) == Q(7, 8) > Q(3, 4)
    assert 16 ** 4 == 2 ** 16
    return checks, coarse_fails, reversed_signs


def test_extrapolation():
    """在等距格上逐个基向量检验 (23)，包括重复底数。"""
    tests = 0
    for degree, count, scale in product((1, 2, 5, 9), (0, 1, 2, 5, 8), (2, 3, 7)):
        bases = (Q(1, 256), Q(1, 3), Q(1, 3), Q(2, 5),
                 Q(3, 4), Q(9, 10), Q(100, 101), Q(1))[:count]
        rank = degree + count
        m = rank * scale + 1
        # 递推求 u_m 对前 rank 个数的精确系数。
        denom = [Q(1)]
        for base in (Q(1),) * degree + bases:
            denom = multiply(denom, (1, -base))
        weights = [[Q(i == j) for j in range(rank)] for i in range(rank)]
        for i in range(rank, m + 1):
            weights.append([-sum(denom[z] * weights[i - z][j]
                                 for z in range(1, rank + 1)) for j in range(rank)])
        coeffs = weights[-1]
        assert sum(map(abs, coeffs)) <= rank * 2 ** rank * comb(m + rank - 1, rank - 1)
        for power in range(degree):
            assert sum(c * j ** power for j, c in enumerate(coeffs)) == m ** power
            tests += 1
        for base in bases:
            assert sum(c * base ** j for j, c in enumerate(coeffs)) == base ** m
            tests += 1
    return tests


def test_minima():
    """用全部 127 种最低扇区集合核对 (27)–(29)。"""
    cases = comparisons = 0
    for mask in range(1, 1 << 7):
        classes = [i for i in range(1, 8) if mask & (1 << (i - 1))]
        gains = []
        for j in range(3):
            if any(i & ~(1 << j) for i in classes):
                # (27) 给对数差至少 0。若唯一单奇且伸长旁观轴，(28) 还给 1。
                gains.append(int(len(classes) == 1 and classes[0].bit_count() == 1))
            else:
                assert classes == [1 << j]
                gains.append(-1)
        for den in range(2, 13):
            for i, j in product(range(den // 2 + 1), repeat=2):
                k = den - i - j
                if 0 <= 2 * k <= den:
                    assert sum(p * g for p, g in zip((i, j, k), gains)) >= 0
                    cases += 1
    for r, low, high in product((Q(1, 2), Q(2, 3), Q(3, 4)), (1, 2), (3, 4)):
        for i, j in product(range(1, 48), repeat=2):
            a, b = Q(i, 8), Q(j, 8)
            if (r * low <= a <= low / r and r * high <= b <= high / r
                    and min(r * low, b) == min(r * high, a)):
                assert a == r * low
                comparisons += 1
    assert comparisons > 0
    for a in map(Q, (2, 3, 4, 5)):
        # 旧平台例 d_{ij}=x_k/(x_i*x_j), d_i=min_j d_{ij}。
        def costs(x):
            y, z = a, Q(1)
            xy, xz, yz = z / (x * y), y / (x * z), x / (y * z)
            return min(xy, xz, yz), min(xy, yz)
        assert costs(1)[0] == 1 / a
        assert costs(a)[1] == 1 / a ** 2 < costs(1)[0]
    return cases, comparisons


def main():
    print("tilted_and_joint", *test_geometry())
    print("bernstein_values_coarse_failures_negative_unsquared", *test_bernstein())
    print("extrapolation_basis_vectors", test_extrapolation())
    print("weighted_minima_strict_pairs", *test_minima())
    print("all exact checks passed")


if __name__ == "__main__":
    main()
