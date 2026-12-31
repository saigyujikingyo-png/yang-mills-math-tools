"""复核 Resid.md 的有限整数恒等式与分组。仅需 Python 标准库。"""

from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, isqrt, lcm, prod


def primes_to(n):
    ps = []
    for v in range(2, n + 1):
        if all(v % p for p in ps if p <= isqrt(v)):
            ps.append(v)
    return ps


def verify_lcm():
    # log U(n) 的上、下界所用的整除性。用有理数界 2<e<3 检查 (R3)。
    u = [1]
    checks = 0
    primes = primes_to(2048)
    for n in range(1, 2049):
        u.append(lcm(u[-1], n))
        b = comb(n, n // 2)
        assert u[n] % b == 0 and b % (u[n] // u[(n + 1) // 2]) == 0
        assert (n + 1) * u[n] >= 2**n and u[n] <= 2 ** (3 * n)
        checks += 2
        if n >= 64:
            P = prod(p for p in primes if n < 16 * p <= 16 * n)
            assert 3**n <= P**4 and P <= 2 ** (3 * n)
            checks += 1
    return checks


def verify_residues():
    checks = 0
    # 小例中直接列出各 j/q 的约分分母，逐个验证没有不可用小分母。
    # 大例用所有约分分母均为 q 的非平凡约数。
    common = False
    for D, multiplier, J in [(2, 2, 53), (3, 2, 127), (5, 2, 2048), (5, 4, 2048)]:
        R = factorial(D)
        Q = (multiplier * R + 2) * J + 3
        d = 1 + ((Q // J - 1) // R) * R
        assert d * J <= Q < (d + R) * J and Q <= 2 * d * J and d % R == 1
        for p in primes_to(J):
            if 16 * p <= J:
                continue
            q = d * p
            assert p > D
            common |= d % p == 0
            assert Q < 32 * q and q <= Q
            assert all(q % e != 0 for e in range(2, D + 1))
            checks += 1
            if q < 1024:
                for j in range(1, q):
                    assert D < q // gcd(j, q) <= Q
                    checks += 1
                for a in range(d):
                    rows = {a + j * d for j in range(p)}
                    assert rows == {r for r in range(q) if r % d == a}
                    assert len(rows) == p and (0 in rows) == (a == 0)
                    checks += 1
    assert common
    return checks


def verify_kernel():
    # 归一 Dirichlet 和乘积的 Laurent 系数及 Chebyshev 幂基界。
    checks = 0
    for a, b, u, v in product(range(2, 7), range(2, 5), range(1, 4), range(1, 3)):
        coef = [1]
        total = 1
        for m, ell in [(a, u), (b, v)]:
            for _ in range(2 * ell):
                out = [0] * (len(coef) + m - 1)
                for j, x in enumerate(coef):
                    for i in range(m):
                        out[j + i] += x
                coef = out
                total *= m
        degree = (a - 1) * u + (b - 1) * v
        assert len(coef) == 2 * degree + 1 and coef == coef[::-1]
        assert all(x >= 0 for x in coef) and sum(coef) == total
        P = [coef[degree]] + [0] * degree
        prev, cur = [1], [0, 1]
        for j in range(1, degree + 1):
            for r, x in enumerate(cur):
                P[r] += 2 * coef[degree + j] * x
            nxt = [0] + [2 * x for x in cur]
            for r, x in enumerate(prev):
                nxt[r] -= x
            prev, cur = cur, nxt
        assert sum(P) == total and sum(map(abs, P)) <= 3**degree * total
        checks += 1
    return checks


def verify_sample():
    # 枚举所有抽样结果，组内整组选中的母函数在同一 p 下分解。
    # 各个模数共用原集合。
    checks = 0
    n, rho, z = 12, Fraction(2, 5), Fraction(1, 3)
    for p in [3, 4, 5]:
        groups = [set(range(j, n, p)) for j in range(p)]
        rhs = prod(1 - (1 - z) * rho ** len(group) for group in groups)
        lhs = 0
        for mask in range(1 << n):
            sample = {i for i in range(n) if (mask >> i) & 1}
            x = sum(group <= sample for group in groups)
            lhs += rho ** len(sample) * (1 - rho) ** (n - len(sample)) * z**x
        assert lhs == rhs
        checks += 1
    return checks


def verify_sums():
    # 用均匀实权加微扰，所有 p 共享同一纵整数集。
    # 对每个 p 取前 M 个组，完整枚举所有计数向量。
    checks = 0
    for ps, M in [((3, 5, 7), 2), ((5, 7, 11), 4), ((3, 5, 7, 11), 2)]:
        P = prod(ps)
        assert M < min(ps)
        S = sorted({k for k in range(P) if any(k % p < M for p in ps)})
        # 每份权为 1/P + (-1)^k/(10*P^3)。
        scale = 10 * P**3
        u = [scale // P + (-1)**k for k in S]
        seen_m, seen_r = set(), set()
        for c in product(range(M + 1), repeat=len(ps)):
            m = tuple(sum(k % p < a for p, a in zip(ps, c)) for k in S)
            r = sum((P // p) * a for p, a in zip(ps, c))
            val = sum(x * y for x, y in zip(m, u))
            assert max(m) <= len(ps) and m not in seen_m and r not in seen_r
            assert 2 * abs(val * P - r * scale) < scale
            assert all((r - a * (P // p)) % p == 0 for p, a in zip(ps, c))
            seen_m.add(m)
            seen_r.add(r)
            checks += 1
        assert len(seen_m) == (M + 1) ** len(ps)
    return checks


if __name__ == "__main__":
    results = {
        "最小公倍数与素数积": verify_lcm(),
        "模数与可用余类": verify_residues(),
        "核多项式": verify_kernel(),
        "同模抽样母函数": verify_sample(),
        "跨模计数向量": verify_sums(),
    }
    for group, count in results.items():
        print(group, count)
    print("合计", sum(results.values()))
